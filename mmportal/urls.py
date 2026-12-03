"""mmportal URL configuration."""

from __future__ import annotations

from django.conf import settings
from django.conf.urls.static import static
from django.contrib import admin
from django.http import JsonResponse
from django.urls import include, path

from mmportal import views as portal_views
from simulator.api import drugs, glossary
from simulator.api_design import design_report
from simulator.api_help import help_item, help_search
from simulator.api_ux import audit as ux_audit

urlpatterns = [
    path("", include("accounts.urls")),
    path("admin/", admin.site.urls),
    path("", portal_views.home, name="home"),
    path("", include(("clinic.urls", "clinic"), namespace="clinic")),
    # Canonical chemtools URLs
    path("chemtools/", include(("chemtools.urls", "chemtools"), namespace="chemtools")),
    # Backward-compatible alias
    path("chem/", include("chemtools.urls")),
    path("sim/", include(("simulator.urls", "simulator"), namespace="simulator")),
    path("simulator/", include(("simulator.urls", "simulator"), namespace="simulator_alias")),
    path("learn/", include(("simulator.urls", "learn"), namespace="learn")),
    path("research/", include(("twin_engine.urls", "twin_engine"), namespace="twin_engine")),
    path("docs/", include(("docs_viewer.urls", "docs_viewer"), namespace="docs_viewer")),
    path("api/", include("clinic.api")),
    path("api/glossary/", glossary, name="api_glossary"),
    path("api/drugs/", drugs, name="api_drugs"),
    path("api/help/search/", help_search, name="api_help_search"),
    path("api/help/<slug:slug>/", help_item, name="api_help_item"),
    path("api/ux/audit/", ux_audit, name="api_ux_audit"),
    path("api/design-report/", design_report, name="api_design_report"),
    path("api/chem/", include("chemtools.api")),
    path("healthz/", lambda request: JsonResponse({"ok": True}), name="healthz"),
]

if settings.DEBUG and not getattr(settings, "SYNTHETIC_RESEARCH_ONLY", False):
    urlpatterns += static(settings.MEDIA_URL, document_root=settings.MEDIA_ROOT)
