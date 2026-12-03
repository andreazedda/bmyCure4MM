"""Check ChemTools contrast and the shared language preference in Chromium."""

import os
from pathlib import Path
from urllib.parse import urlsplit

from django.conf import settings
from django.contrib.auth import get_user_model
from django.contrib.staticfiles.testing import StaticLiveServerTestCase
from django.urls import reverse
from playwright.sync_api import expect, sync_playwright

from chemtools.models import ChemJob


class ChemToolsLanguageJourney(StaticLiveServerTestCase):
    def test_title_and_language_survive_polling_navigation_and_reload(self):
        user = get_user_model().objects.create_user("chem-browser")
        self.client.force_login(user)
        failed = ChemJob.objects.create(
            user=user,
            kind=ChemJob.BIND,
            log="INFO: setup finished\n---\nERROR: tool failed",
            progress_message="Failed",
        )
        running = ChemJob.objects.create(user=user, kind=ChemJob.BIND)
        home = self.live_server_url + reverse("chemtools:tools_home")
        detail = self.live_server_url + reverse("chemtools:job_detail", args=[failed.pk])
        poll = reverse("chemtools:job_status", args=[running.pk])
        name = settings.SESSION_COOKIE_NAME

        with sync_playwright() as playwright, playwright.chromium.launch() as browser:
            context = browser.new_context(viewport={"width": 1440, "height": 960})
            context.add_cookies([{"name": name, "value": self.client.cookies[name].value, "url": home}])
            page = context.new_page()
            page.route(
                lambda url: urlsplit(url).path == poll,
                lambda route: route.fulfill(json={
                    "status": "Queued", "status_it": "In coda", "variant": "secondary",
                    "progress_percent": 30, "progress_message": "Downloading PDB structure 5LF3...",
                    "progress_message_it": "Download della struttura PDB 5LF3…",
                    "has_html": False, "has_csv": False, "thumbnail_url": None,
                }),
            )
            page.goto(home)
            title = page.locator("#algorithmTitle")
            expect(title.locator(".t-en")).to_be_visible()
            color = title.evaluate("el => getComputedStyle(el).color.match(/\\d+/g).map(Number)")
            self.assertTrue(all(channel < 65 for channel in color), color)
            page.get_by_role("button", name="IT", exact=True).click()
            expect(title.locator(".t-it")).to_contain_text("Algoritmo terapeutico del mieloma multiplo")
            expect(title.locator(".t-en")).to_be_hidden()
            expect(page.get_by_role("button", name="Visualizza algoritmo")).to_be_visible()
            expect(page.locator(f'tr[data-job-id="{failed.pk}"] [data-cell="status"] .t-it')).to_have_text("Non riuscita")
            expect(page.locator(f'tr[data-job-id="{running.pk}"] [data-progress-message] .t-it')).to_have_text(
                "Download della struttura PDB 5LF3…", timeout=12000
            )
            page.reload()
            expect(page.locator("html")).to_have_attribute("lang", "it")
            expect(title.locator(".t-it")).to_be_visible()
            if directory := os.environ.get("BMY_AUDIT_CAPTURE_DIR"):
                page.set_viewport_size({"width": 390, "height": 844})
                title.locator("../..").screenshot(path=str(Path(directory) / "chem-algorithm-it-mobile.png"))
            # A fresh context with only cookies verifies the fallback without localStorage.
            reopened = browser.new_context()
            reopened.add_cookies(context.cookies())
            result = reopened.new_page()
            result.goto(detail)
            expect(result.locator("html")).to_have_attribute("lang", "it")
            expect(result.locator("h1 .t-it").first).to_contain_text("Visualizzatore del legame")
            result.goto(self.live_server_url + reverse("chemtools:binding_viz"))
            expect(result.get_by_role("button", name="Avvia l’analisi")).to_be_visible()
            expect(result.get_by_label("Codice del ligando")).to_be_visible()
            result.get_by_role("button", name="EN", exact=True).click()
            result.goto(home)
            expect(result.locator("#algorithmTitle .t-en")).to_be_visible()
