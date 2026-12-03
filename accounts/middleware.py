from django.conf import settings
from django.contrib.auth import logout
from django.http import HttpResponse
from django.shortcuts import redirect, render
from django.utils.deprecation import MiddlewareMixin

from .models import AccessProfile
from .services import can_use_synthetic_research, usable

LEARNING_NAMESPACES = {"simulator", "simulator_alias", "learn"}
PUBLIC_HELP = {"api_help_item", "api_help_search", "api_glossary", "api_drugs"}
CLINICAL_QUERY_KEYS = {"patient_id", "assessment_id", "twin_assessment_id"}
LEARNING_METHODS = {
    "scenario_list": {"GET", "HEAD"},
    "getting_started": {"GET", "HEAD"},
    "algorithm_transparency": {"GET", "HEAD"},
    "scenario_detail": {"GET", "HEAD"},
    "scenario_simulate": {"POST"},
    "attempt_export": {"GET", "HEAD"},
    "attempt_plot_embed": {"GET", "HEAD"},
}
RESEARCH_ROUTES = {"scenario_detail", "scenario_simulate", "attempt_export", "attempt_plot_embed"}


class ProductAccessMiddleware(MiddlewareMixin):
    def process_view(self, request, view_func, args, kwargs):
        request.synthetic_research_only = getattr(settings, "SYNTHETIC_RESEARCH_ONLY", False)
        profile = (
            AccessProfile.objects.select_related("user").filter(user=request.user).first()
            if request.user.is_authenticated
            else None
        )
        request.access_profile = profile
        match = request.resolver_match
        if profile:
            legacy_owner_session = (
                profile.is_owner
                and profile.user.is_staff
                and request.session.get("_auth_user_backend") == "django.contrib.auth.backends.ModelBackend"
            )
            if not usable(profile) or (
                not legacy_owner_session and request.session.get("access_version") != profile.session_version
            ):
                logout(request)
                request.access_profile = None
                profile = None
                if match.namespace != "accounts" and not request.synthetic_research_only:
                    return redirect("accounts:login")
        if match.namespace == "accounts":
            try:
                if int(request.META.get("CONTENT_LENGTH", 0) or 0) > 16384:
                    return HttpResponse("Request too large. Attachments are not accepted.", status=413)
            except ValueError:
                return HttpResponse("Invalid request.", status=400)
            return None
        if request.synthetic_research_only:
            return self.synthetic_access(request, match, profile)
        if not profile:
            return None  # Existing production users and public routes retain their established behavior.
        if profile.is_owner and request.user.is_staff:
            if match.namespace == "admin":
                from .security import mfa_current

                if not mfa_current(request):
                    return redirect("accounts:security")
            return None
        if request.path == "/":
            return redirect("simulator:getting_started")
        if match.namespace == "docs_viewer":
            return None
        if match.namespace in LEARNING_NAMESPACES and match.url_name in LEARNING_METHODS:
            if CLINICAL_QUERY_KEYS.intersection(request.GET):
                return HttpResponse("Patient context is not available for this account.", status=403)
            return None
        if match.url_name in PUBLIC_HELP and request.method in {"GET", "HEAD"}:
            return None
        return render(request, "accounts/restricted.html", status=403)

    @staticmethod
    def synthetic_access(request, match, profile):
        read_only = request.method in {"GET", "HEAD"}
        if read_only and match.view_name == "home":
            return redirect("simulator:getting_started" if profile else "docs_viewer:index")
        if read_only and (match.namespace == "docs_viewer" or match.view_name in PUBLIC_HELP | {"healthz"}):
            return None
        if match.namespace in LEARNING_NAMESPACES and match.url_name in LEARNING_METHODS:
            if request.method not in LEARNING_METHODS[match.url_name]:
                return HttpResponse(
                    status=405, headers={"Allow": ", ".join(sorted(LEARNING_METHODS[match.url_name]))}
                )
            if not CLINICAL_QUERY_KEYS.intersection(request.GET):
                if match.url_name not in RESEARCH_ROUTES or can_use_synthetic_research(profile):
                    return None
                if not request.user.is_authenticated:
                    return redirect("accounts:login")
                return render(request, "accounts/restricted.html", status=403)
        # Same response for every excluded resource, regardless of its existence.
        return render(request, "accounts/restricted.html", status=404)

    def process_response(self, request, response):
        match = getattr(request, "resolver_match", None)
        synthetic_only = getattr(settings, "SYNTHETIC_RESEARCH_ONLY", False)
        if (
            synthetic_only
            or getattr(request, "access_profile", None)
            or (match and match.namespace == "accounts")
        ):
            response["Cache-Control"] = "no-store, private"
            response["Referrer-Policy"] = "same-origin"
        if synthetic_only:
            response.setdefault(
                "Content-Security-Policy",
                "base-uri 'self'; object-src 'none'; frame-ancestors 'self'; form-action 'self'",
            )
        return response
