from __future__ import annotations

import logging
from contextlib import contextmanager, nullcontext
from pathlib import Path
from urllib.parse import urlsplit
from typing import Iterable, Any

from django.contrib import messages
from django.contrib.auth.decorators import login_required
from django.conf import settings
from django.contrib.auth.mixins import LoginRequiredMixin, UserPassesTestMixin
from django.db import transaction
from django.db.models import Count, Q
from django.http import (
    FileResponse,
    Http404,
    HttpRequest,
    HttpResponse,
    HttpResponseBadRequest,
    HttpResponseForbidden,
    JsonResponse,
)
from django.shortcuts import get_object_or_404, redirect, render
from django.template.loader import render_to_string
from django.urls import reverse, reverse_lazy
from django.views import View
from django.views.generic import TemplateView
from django.views.decorators.clickjacking import xframe_options_sameorigin

from django.apps import apps

from django.core.exceptions import PermissionDenied

from accounts.models import AccessProfile
from accounts.services import audit, can_use_synthetic_research, rate_limit
from mmportal.governance import EpistemicLabel, governance_metadata
from twin_engine.run_manifest import canonical_sha256, file_sha256

Regimen = apps.get_model("clinic", "Regimen")

from . import explain, forms, models, optim
from .models_simulation import SimulationTimedOut
from .pharmaco import registry as pharmaco_registry
from .permissions import is_editor
from .presets import PRESETS


embed_debug_logger = logging.getLogger("embed_debug")
logger = logging.getLogger(__name__)


class SimulationSlotBusy(Exception):
    pass


@contextmanager
def synthetic_simulation_slot():
    """One solver per dedicated media volume, with automatic release on process exit."""
    from fcntl import LOCK_EX, LOCK_NB, flock

    root = Path(settings.MEDIA_ROOT)
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".simulation.lock").open("a") as lock:
        try:
            flock(lock, LOCK_EX | LOCK_NB)
        except BlockingIOError:
            raise SimulationSlotBusy from None
        yield


class EditorRequiredMixin(UserPassesTestMixin):
    """Mixin ensuring the current user can manage simulator data."""

    raise_exception = True

    def test_func(self) -> bool:
        return is_editor(self.request.user)


class RegimenListView(LoginRequiredMixin, TemplateView):
    template_name = "simulator/regimen_list.html"

    def get_queryset(self):
        queryset = Regimen.objects.all()
        query = self.request.GET.get("q", "").strip()
        if query:
            queryset = queryset.filter(
                Q(name__icontains=query) | Q(components__icontains=query) | Q(notes__icontains=query)
            )
        line = self.request.GET.get("line", "").strip()
        if line:
            queryset = queryset.filter(line__iexact=line)
        intent = self.request.GET.get("intent", "").strip()
        if intent:
            queryset = queryset.filter(intent__iexact=intent)
        return queryset.order_by("name")

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        queryset = self.get_queryset()
        context.update(
            {
                "regimens": queryset,
                "filter_query": self.request.GET.get("q", "").strip(),
                "filter_line": self.request.GET.get("line", "").strip(),
                "filter_intent": self.request.GET.get("intent", "").strip(),
                "line_choices": _distinct_values(Regimen.objects.exclude(line=""), "line"),
                "intent_choices": _distinct_values(Regimen.objects.exclude(intent=""), "intent"),
                "is_editor": is_editor(self.request.user),
            }
        )
        return context


class RegimenCreateView(LoginRequiredMixin, EditorRequiredMixin, TemplateView):
    template_name = "simulator/regimen_form.html"
    form_class = forms.RegimenForm

    def get(self, request: HttpRequest, *args, **kwargs) -> HttpResponse:
        form = self.form_class()
        return render(request, self.template_name, {"form": form, "is_create": True})

    def post(self, request: HttpRequest, *args, **kwargs) -> HttpResponse:
        form = self.form_class(request.POST)
        if form.is_valid():
            regimen = form.save()
            messages.success(request, f"Regimen “{regimen.name}” created.")
            return redirect(reverse("simulator:regimen_list"))
        return render(request, self.template_name, {"form": form, "is_create": True})


class RegimenUpdateView(LoginRequiredMixin, EditorRequiredMixin, TemplateView):
    template_name = "simulator/regimen_form.html"
    form_class = forms.RegimenForm

    def dispatch(self, request: HttpRequest, *args, **kwargs):
        self.regimen = get_object_or_404(Regimen, pk=kwargs["pk"])
        return super().dispatch(request, *args, **kwargs)

    def get(self, request: HttpRequest, *args, **kwargs) -> HttpResponse:
        form = self.form_class(instance=self.regimen)
        return render(
            request,
            self.template_name,
            {"form": form, "regimen": self.regimen, "is_create": False},
        )

    def post(self, request: HttpRequest, *args, **kwargs) -> HttpResponse:
        form = self.form_class(request.POST, instance=self.regimen)
        if form.is_valid():
            regimen = form.save()
            messages.success(request, f"Regimen “{regimen.name}” updated.")
            return redirect(reverse("simulator:regimen_list"))
        return render(
            request,
            self.template_name,
            {"form": form, "regimen": self.regimen, "is_create": False},
        )


class RegimenDeleteView(LoginRequiredMixin, EditorRequiredMixin, View):
    template_name = "simulator/regimen_confirm_delete.html"
    success_url = reverse_lazy("simulator:regimen_list")

    def dispatch(self, request: HttpRequest, *args, **kwargs):
        self.regimen = get_object_or_404(Regimen, pk=kwargs["pk"])
        return super().dispatch(request, *args, **kwargs)

    def get(self, request: HttpRequest, *args, **kwargs) -> HttpResponse:
        return render(request, self.template_name, {"regimen": self.regimen})

    def post(self, request: HttpRequest, *args, **kwargs) -> HttpResponse:
        name = self.regimen.name
        self.regimen.delete()
        messages.success(request, f"Regimen “{name}” deleted.")
        if request.headers.get("HX-Request"):
            response = HttpResponse()
            response["HX-Redirect"] = str(self.success_url)
            return response
        return redirect(self.success_url)


class ScenarioManageListView(LoginRequiredMixin, EditorRequiredMixin, TemplateView):
    template_name = "simulator/scenario_manage_list.html"

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        scenarios = (
            models.Scenario.objects.all()
            .prefetch_related("recommended_regimens")
            .annotate(attempt_count=Count("attempts"))
            .order_by("title")
        )
        context.update(
            {
                "scenarios": scenarios,
                "total_attempts": models.SimulationAttempt.objects.count(),
            }
        )
        return context


class ScenarioCreateView(LoginRequiredMixin, EditorRequiredMixin, TemplateView):
    template_name = "simulator/scenario_form.html"
    form_class = forms.ScenarioForm

    def get(self, request: HttpRequest, *args, **kwargs) -> HttpResponse:
        form = self.form_class()
        return render(request, self.template_name, {"form": form, "is_create": True})

    def post(self, request: HttpRequest, *args, **kwargs) -> HttpResponse:
        form = self.form_class(request.POST)
        if form.is_valid():
            scenario = form.save()
            messages.success(request, f"Scenario “{scenario.title}” created.")
            return redirect(reverse("simulator:scenario_manage_list"))
        return render(request, self.template_name, {"form": form, "is_create": True})


class ScenarioUpdateView(LoginRequiredMixin, EditorRequiredMixin, TemplateView):
    template_name = "simulator/scenario_form.html"
    form_class = forms.ScenarioForm

    def dispatch(self, request: HttpRequest, *args, **kwargs):
        self.scenario = get_object_or_404(models.Scenario, pk=kwargs["pk"])
        return super().dispatch(request, *args, **kwargs)

    def get(self, request: HttpRequest, *args, **kwargs) -> HttpResponse:
        form = self.form_class(instance=self.scenario)
        return render(
            request,
            self.template_name,
            {"form": form, "scenario": self.scenario, "is_create": False},
        )

    def post(self, request: HttpRequest, *args, **kwargs) -> HttpResponse:
        form = self.form_class(request.POST, instance=self.scenario)
        if form.is_valid():
            scenario = form.save()
            messages.success(request, f"Scenario “{scenario.title}” updated.")
            return redirect(reverse("simulator:scenario_manage_list"))
        return render(
            request,
            self.template_name,
            {"form": form, "scenario": self.scenario, "is_create": False},
        )


@login_required
def duplicate_scenario(request: HttpRequest, pk: int) -> HttpResponse:
    if not is_editor(request.user):
        raise PermissionDenied
    if request.method != "POST":
        return HttpResponseBadRequest("Invalid request method.")
    scenario = get_object_or_404(models.Scenario, pk=pk)
    with transaction.atomic():
        duplicate = models.Scenario.objects.create(
            title=f"{scenario.title} (copy)",
            clinical_stage=scenario.clinical_stage,
            summary=scenario.summary,
            risk_stratification=scenario.risk_stratification,
            lab_snapshot=scenario.lab_snapshot,
            guideline_notes=scenario.guideline_notes,
            expected_response=scenario.expected_response,
            active=scenario.active,
        )
        duplicate.recommended_regimens.set(scenario.recommended_regimens.all())
    messages.success(request, f"Scenario duplicated as “{duplicate.title}”.")
    return redirect(reverse("simulator:scenario_edit", args=[duplicate.pk]))


@login_required
def add_regimen_to_scenario(request: HttpRequest, pk: int) -> HttpResponse:
    if not is_editor(request.user):
        raise PermissionDenied
    if request.method != "POST":
        return HttpResponseBadRequest("Invalid request method.")
    scenario = get_object_or_404(models.Scenario, pk=pk)
    regimen_ids = request.POST.getlist("regimen_id")
    if not regimen_ids:
        return JsonResponse({"error": "Select a regimen to add."}, status=400)
    regimens = Regimen.objects.filter(pk__in=regimen_ids)
    if not regimens:
        return JsonResponse({"error": "Select a valid regimen."}, status=400)
    scenario.recommended_regimens.add(*regimens)
    return _render_guideline_update(request, scenario)


@login_required
def remove_regimen_from_scenario(request: HttpRequest, pk: int) -> HttpResponse:
    if not is_editor(request.user):
        raise PermissionDenied
    if request.method != "POST":
        return HttpResponseBadRequest("Invalid request method.")
    scenario = get_object_or_404(models.Scenario, pk=pk)
    regimen_id = request.POST.get("regimen_id")
    try:
        regimen = scenario.recommended_regimens.get(pk=int(regimen_id))
    except (Regimen.DoesNotExist, TypeError, ValueError):
        return JsonResponse({"error": "Regimen not linked to this scenario."}, status=400)
    scenario.recommended_regimens.remove(regimen)
    return _render_guideline_update(request, scenario)


def _render_guideline_update(request: HttpRequest, scenario: models.Scenario) -> HttpResponse:
    regimens = scenario.recommended_regimens.order_by("name")
    available = Regimen.objects.exclude(pk__in=regimens.values_list("pk", flat=True)).order_by("name")
    html = render_to_string(
        "simulator/_guideline_regimens_update.html",
        {
            "scenario": scenario,
            "regimens": regimens,
            "available_regimens": available,
        },
        request=request,
    )
    return HttpResponse(html)


def _distinct_values(queryset: Iterable[Any], field: str) -> list[str]:
    values = (
        queryset.order_by(field)
        .values_list(field, flat=True)
        .distinct()
    )
    return [value for value in values if value]


def _preset_descriptions() -> dict[str, dict[str, str]]:
    return {
        key: {
            "en": preset.get("description_en", ""),
            "it": preset.get("description_it", ""),
        }
        for key, preset in PRESETS.items()
    }


@login_required
def simulate_scenario(request: HttpRequest, pk: int) -> HttpResponse:
    if request.method != "POST":
        return HttpResponseBadRequest("Invalid request method.")
    scenario = get_object_or_404(models.Scenario, pk=pk, active=True)
    form = forms.SimulationParameterForm(request.POST, user=request.user)

    def _profile_with_ranges(drug: str):
        profile = pharmaco_registry.get_drug_profile(drug)
        if not profile:
            return None
        profile_copy = dict(profile)
        dose = profile_copy.get("dose_range", {})
        span = f"{dose.get('min')}–{dose.get('max')} {profile_copy.get('unit', '')}".strip()
        profile_copy["range_en"] = f"Allowed: {span}"
        profile_copy["range_it"] = f"Consentito: {span}"
        return profile_copy

    drug_profiles = {
        "lenalidomide": _profile_with_ranges("lenalidomide"),
        "bortezomib": _profile_with_ranges("bortezomib"),
        "daratumumab": _profile_with_ranges("daratumumab"),
        "carfilzomib": _profile_with_ranges("carfilzomib"),
    }
    if not form.is_valid():
        html = render_to_string(
            "simulator/_simulation_form.html",
            {
                "form": form,
                "scenario": scenario,
                "warnings": getattr(form, "warnings", []),
                "drug_profiles": drug_profiles,
                "helptext_it": forms.SIMULATION_FORM_HELP_TEXT_IT,
                "helptext_en": forms.SIMULATION_FORM_HELP_TEXT_EN,
                "is_editor": is_editor(request.user),
                "preset_descriptions": _preset_descriptions(),
            },
            request=request,
        )
        response = HttpResponse(html, status=400)
        response["HX-Retarget"] = "#simulation-form-container"
        response["HX-Reswap"] = "outerHTML"
        return response

    parameter_warnings = list(getattr(form, "warnings", []))
    synthetic_only = getattr(settings, "SYNTHETIC_RESEARCH_ONLY", False)
    try:
        with synthetic_simulation_slot() if synthetic_only else nullcontext():
            if synthetic_only and not rate_limit("synthetic-run", request, str(request.user.pk)):
                return JsonResponse({"error": "simulation_rate_limit"}, status=429)
            attempt = models.SimulationAttempt.objects.create(
                scenario=scenario,
                user=request.user,
                parameters=form.cleaned_data,
                cohort_size=form.cleaned_data.get("cohort_size", 1),
                seed=form.cleaned_data.get("seed"),
            )
            try:
                attempt.run_model()
            except Exception as exc:
                if not synthetic_only:
                    attempt.delete()
                    return JsonResponse({"error": f"Simulation solver failed: {exc}"}, status=400)
                code = "simulation_timeout" if isinstance(exc, SimulationTimedOut) else "simulation_failed"
                attempt.results = {}
                attempt.results_summary = {}
                attempt.artifacts = {"status": "FAILED", "error": code}
                attempt.save(update_fields=["artifacts", "results", "results_summary"])
                audit("synthetic_run_failed", request.access_profile, request.user, code=code)
                logger.warning("synthetic_solver_failed attempt_id=%s error_type=%s", attempt.pk, type(exc).__name__)
                return JsonResponse({"error": code}, status=504 if code == "simulation_timeout" else 400)
    except SimulationSlotBusy:
        return JsonResponse({"error": "simulation_busy"}, status=503, headers={"Retry-After": "5"})
    if synthetic_only:
        current = AccessProfile.objects.select_related("user").filter(user=request.user).first()
        if not can_use_synthetic_research(current) or request.session.get("access_version") != current.session_version:
            raise PermissionDenied

    summary_warnings: list[str] = []
    healthy_loss = attempt.results_summary.get("healthy_loss")
    tumor_reduction = attempt.results_summary.get("tumor_reduction")
    if healthy_loss is not None:
        if healthy_loss > 0.3:
            summary_warnings.append(
                "Simulated healthy-cell impact exceeded 30%, so this run is flagged as a higher-impact constraint under the current model."
            )
        elif healthy_loss > 0.2:
            summary_warnings.append(
                "Simulated healthy-cell impact exceeded 20%, so this run sits in a higher-impact zone under the current model."
            )
    if tumor_reduction is not None and tumor_reduction < 0:
        summary_warnings.append(
            "The model produced tumor regrowth under the current parameter set. Use another configuration to compare simulated outputs."
        )

    context = {
        "scenario": scenario,
        "attempt": attempt,
        "summary": attempt.results_summary,
        "results": attempt.results,
        "warnings": parameter_warnings + summary_warnings,
        "kpi": explain.KPI,
    }
    html = render_to_string("simulator/_simulation_results.html", context, request=request)
    return HttpResponse(html)


def _attempt_artifact_path(attempt, kind: str) -> Path:
    """Resolve only the selected run's artifact inside the private media root."""
    artifacts = attempt.artifacts or {}
    value = artifacts.get(kind) if isinstance(artifacts, dict) else None
    if not isinstance(value, str) or not value:
        raise Http404("Artifact unavailable")
    parts = urlsplit(value)
    if parts.scheme or parts.netloc or parts.query or parts.fragment:
        raise Http404("Artifact unavailable")
    media_url = settings.MEDIA_URL or "/media/"
    if value.startswith(media_url):
        relative = value[len(media_url):]
    else:
        relative = value.lstrip("/").removeprefix("media/")
    root = Path(settings.MEDIA_ROOT).resolve()
    path = (root / relative).resolve()
    if getattr(settings, "SYNTHETIC_RESEARCH_ONLY", False):
        expected = {
            "csv": root / "sim_data" / f"attempt_{attempt.pk}.csv",
            "plot": root / "sim_plots" / f"attempt_{attempt.pk}.html",
        }
        if path != expected.get(kind):
            raise Http404("Artifact unavailable")
    if not path.is_relative_to(root) or not path.is_file():
        raise Http404("Artifact unavailable")
    manifest = artifacts.get("manifest")
    if getattr(settings, "SYNTHETIC_RESEARCH_ONLY", False) and manifest is not None:
        hashes = manifest.get("file_sha256") if isinstance(manifest, dict) else None
        if not isinstance(hashes, dict) or file_sha256(path) != hashes.get(kind):
            raise Http404("Artifact unavailable")
    return path


def _synthetic_provenance(attempt):
    manifest = attempt.artifacts.get("manifest")
    if isinstance(manifest, dict) and (
        canonical_sha256(attempt.parameters) == manifest.get("input_sha256")
        and canonical_sha256(attempt.results_summary) == manifest.get("summary_sha256")
    ):
        return manifest
    return {"status": "UNAVAILABLE", "uncertainty": "NOT_ESTIMATED"}


@login_required
def export_attempt(request: HttpRequest, pk: int) -> HttpResponse:
    synthetic_only = getattr(settings, "SYNTHETIC_RESEARCH_ONLY", False)
    queryset = models.SimulationAttempt.objects.all()
    if synthetic_only:
        queryset = queryset.filter(user=request.user).exclude(results_summary={})
    attempt = get_object_or_404(queryset, pk=pk)
    if getattr(request, "access_profile", None) and not (request.access_profile.is_owner and request.user.is_staff) and attempt.user_id != request.user.pk:
        return HttpResponseForbidden("Not allowed")
    if attempt.user_id and attempt.user_id != request.user.id and not is_editor(request.user):
        return HttpResponseForbidden("Not allowed")
    if synthetic_only and request.GET.get("format") == "report":
        earlier = queryset.filter(scenario_id=attempt.scenario_id, submitted__lt=attempt.submitted)
        previous = earlier.first()
        return render(request, "simulator/synthetic_report.html", {
            "attempt": attempt,
            "summary": attempt.results_summary,
            "provenance": _synthetic_provenance(attempt),
            "previous": previous,
            "previous_provenance": _synthetic_provenance(previous) if previous else None,
        })
    if request.GET.get("format") == "csv":
        path = _attempt_artifact_path(attempt, "csv")
        response = FileResponse(path.open("rb"), as_attachment=True, filename=f"simulation-{attempt.pk}.csv", content_type="text/csv")
        response["Cache-Control"] = "no-store, private"
        if synthetic_only:
            response["Link"] = f'<{reverse("simulator:attempt_export", args=[pk])}>; rel="describedby"'
        return response
    payload = {
        "governance": governance_metadata(
            epistemic_label=EpistemicLabel.SIMULATED,
            output_kind="simulation_attempt_export",
        ),
        "id": attempt.pk,
        "scenario": attempt.scenario_id,
        "submitted": attempt.submitted.isoformat() if attempt.submitted else None,
        "parameters": attempt.parameters,
        "results_summary": attempt.results_summary,
        "results": attempt.results,
        "artifacts": attempt.artifacts,
        "seed": attempt.seed,
    }
    if synthetic_only:
        # Return application routes protected by ownership, never direct media paths.
        downloads = {}
        for kind, url in {
            "csv": reverse("simulator:attempt_export", args=[pk]) + "?format=csv",
            "plot": reverse("simulator:attempt_plot_embed", args=[pk]),
        }.items():
            try:
                _attempt_artifact_path(attempt, kind)
            except Http404:
                continue
            downloads[kind] = url
        payload["results"] = downloads
        payload["artifacts"] = downloads
        payload["provenance"] = _synthetic_provenance(attempt)
        payload["governance"]["model_version"] = payload["provenance"].get("source_sha", "UNAVAILABLE")
    return JsonResponse(payload)


@login_required
@xframe_options_sameorigin
def attempt_plot_embed(request: HttpRequest, pk: int) -> HttpResponse:
    """Serve a simulation plot as an iframe-friendly HTML document.

    This endpoint wraps the saved Plotly HTML artifact and injects Plotly.js inline
    (via the installed python package) so embedding works even when the CDN is blocked.
    It also forces a stable height so the plot doesn't collapse to 0px in iframes.
    """

    queryset = models.SimulationAttempt.objects.all()
    if getattr(settings, "SYNTHETIC_RESEARCH_ONLY", False):
        queryset = queryset.filter(user=request.user).exclude(results_summary={})
    attempt = get_object_or_404(queryset, pk=pk)
    if getattr(request, "access_profile", None) and not (request.access_profile.is_owner and request.user.is_staff) and attempt.user_id != request.user.pk:
        return HttpResponseForbidden("Not allowed")
    if attempt.user_id and attempt.user_id != request.user.id and not is_editor(request.user):
        return HttpResponseForbidden("Not allowed")

    abs_resolved = _attempt_artifact_path(attempt, "plot")

    plot_html = abs_resolved.read_text(encoding="utf-8", errors="replace")
    lower = plot_html.lower()
    body_html = plot_html
    if "<body" in lower and "</body>" in lower:
        start = lower.find("<body")
        start = lower.find(">", start)
        if start != -1:
            start += 1
            end = lower.rfind("</body>")
            if end != -1 and end > start:
                body_html = plot_html[start:end]

    try:
        import plotly.io as pio

        plotly_js = pio.get_plotlyjs()
    except Exception as exc:
        embed_debug_logger.info(
            "attempt_plot_embed attempt_id=%s error=%r",
            attempt.id,
            repr(exc),
        )
        plotly_js = ""

    html = (
        "<!doctype html>\n"
        "<html><head><meta charset='utf-8'>"
        "<meta name='viewport' content='width=device-width, initial-scale=1'>"
        "<title>Simulation plot</title>"
        "<style>html,body{height:100%;margin:0;}#embed-root{height:100vh;width:100%;}"
        "#embed-root .plotly-graph-div{height:100% !important;width:100% !important;}</style>"
        + (f"<script>{plotly_js}</script>" if plotly_js else "")
        + "</head><body>"
        "<div id='embed-root'>"
        + body_html
        + "</div>"
        "<script>(function(){\n"
        "  try {\n"
        "    var els = document.getElementsByClassName('plotly-graph-div');\n"
        "    for (var i=0;i<els.length;i++){ els[i].style.height='100%'; els[i].style.width='100%'; }\n"
        "  } catch(e) {}\n"
        "})();</script>"
        "</body></html>"
    )

    resp = HttpResponse(html, content_type="text/html")
    # Avoid 304 caches keeping an old, CDN-based plot around.
    resp["Cache-Control"] = "no-store"
    return resp


# ────────────────────────────────────────────────────────────────────────────────
# Experiments / Optimization Lab Views
# ────────────────────────────────────────────────────────────────────────────────


class ExperimentsView(LoginRequiredMixin, EditorRequiredMixin, TemplateView):
    """
    Research-grade optimization lab.
    
    Provides interface for multi-objective optimization experiments:
    - Select scenario
    - Configure trials count
    - Run Optuna MOTPE sampler
    - View Pareto frontier results
    """
    template_name = "simulator/experiments.html"
    
    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        context["scenarios"] = models.Scenario.objects.all().order_by("title")
        return context


@login_required
def run_experiment(request: HttpRequest, pk: int) -> HttpResponse:
    """
    Run multi-objective optimization experiment.
    
    POST params:
        - n_trials: int (default 100) - number of Optuna trials
    
    Returns:
        HTMX partial: _pareto_panel.html with Pareto frontier table
    """
    if not is_editor(request.user):
        raise PermissionDenied("Editor access required")
    
    if request.method != "POST":
        return HttpResponseBadRequest("POST required")
    
    scenario = get_object_or_404(models.Scenario, pk=pk)
    
    # Extract trial count from form
    try:
        n_trials = int(request.POST.get("n_trials", 100))
        if n_trials < 10:
            n_trials = 10
        elif n_trials > 500:
            n_trials = 500
    except (ValueError, TypeError):
        n_trials = 100
    
    # Run optimization
    result = optim.run_study(
        scenario=scenario,
        user_id=request.user.id,
        n_trials=n_trials,
        seed=42
    )
    
    # Prepare context for Pareto panel
    context = {
        "scenario": scenario,
        "result": result,
        "pareto_solutions": result.get("pareto", []),
    }
    
    html = render_to_string("simulator/_pareto_panel.html", context, request=request)
    return HttpResponse(html)
