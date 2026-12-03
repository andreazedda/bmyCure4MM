import re
from datetime import date
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from django.conf import settings
from django.contrib.auth import get_user_model
from django.core.exceptions import ValidationError
from django.core.management import CommandError, call_command
from django.test import Client, TestCase, override_settings

from accounts import services
from accounts.models import SYNTHETIC_RESEARCH_GROUP, AccessProfile, AuditEvent
from clinic.models import Assessment, Patient
from simulator.models import Scenario, SimulationAttempt
from simulator.views_manage import synthetic_simulation_slot
from twin_engine.research_dataset_import import DatasetImportError, import_dataset, load_dataset_bundle

from .helpers import TEST_SETTINGS, LifecycleMixin, token_for


@override_settings(**TEST_SETTINGS, SYNTHETIC_RESEARCH_ONLY=True)
class SyntheticResearchTests(LifecycleMixin, TestCase):
    def setUp(self):
        self.initialize()
        self.researcher = self.make_member()
        with override_settings(SYNTHETIC_RESEARCH_ONLY=False):
            self.member = self.make_member("member@example.test")
        self.legacy = get_user_model().objects.create_user("legacy")
        self.scenario = Scenario.objects.create(title="Invented scenario", active=True)
        self.patient = Patient.objects.create(
            mrn="PRIVATE-TEST-SENTINEL",
            first_name="Invented",
            last_name="Fixture",
            sex="F",
            birth_date=date(1970, 1, 1),
            diagnosis_date=date(2020, 1, 1),
            owner=self.legacy,
        )
        self.assessment = Assessment.objects.create(patient=self.patient, date=date(2025, 1, 1))

    def test_only_approval_grants_nonstaff_research(self):
        identity = services.request_access(
            {
                "email": "declared@example.test",
                "nickname": "declared",
                "reason": "Invented example",
                "professional_role": "Researcher",
                "affiliation": "Example institution",
            }
        )
        services.confirm_capability(token_for(identity, "verify"), "verify")
        identity.refresh_from_db()
        self.assertIsNone(identity.user)
        self.assertFalse(services.can_use_synthetic_research(identity))
        services.decide_request(self.owner.user, identity.pk, approve=True)
        identity.refresh_from_db()
        self.assertFalse(services.can_use_synthetic_research(identity))
        self.assertTrue(
            AuditEvent.objects.filter(action="synthetic_research_granted", identity=identity).exists()
        )
        services.confirm_capability(token_for(identity, "activate"), "activate", self.password)
        identity.refresh_from_db()
        self.assertTrue(services.can_use_synthetic_research(identity))
        self.assertFalse(identity.user.is_staff or identity.user.is_superuser)
        self.assertEqual(
            list(identity.user.groups.values_list("name", flat=True)), [SYNTHETIC_RESEARCH_GROUP]
        )
        self.assertFalse(identity.user.user_permissions.exists())

    def test_roles_cannot_route_around_clinical_boundary(self):
        legacy = Client()
        legacy.force_login(self.legacy)
        member = Client()
        self.sign_in(self.member, member)
        researcher = Client()
        self.sign_in(self.researcher, researcher)
        owner = Client()
        self.sign_in(self.owner, owner)
        restricted = (
            "/patients/",
            "/patients/new/",
            f"/patients/{self.patient.pk}/edit/",
            f"/api/patients/{self.patient.pk}/prognosis/",
            "/api/assessments/",
            "/research/",
            f"/research/patients/{self.patient.pk}/counterfactual/1/",
            "/research/developer/",
            "/api/chem/jobs/",
            "/chemtools/job/1/enriched-data.json",
            "/chem/job/1/status.json",
            "/api/design-report/",
            "/admin/",
            "/media/sim_data/private.json",
        )
        for client in (Client(), legacy, member, researcher, owner):
            for url in restricted:
                with self.subTest(path=url, authenticated=bool(client.session.get("_auth_user_id"))):
                    self.assertEqual(client.get(url).status_code, 404)
            for prefix in ("sim", "simulator", "learn"):
                self.assertEqual(client.get(f"/{prefix}/cohort/export/unknown/").status_code, 404)
                self.assertEqual(client.post(f"/{prefix}/cohort/run/", {}).status_code, 404)
                self.assertEqual(client.post(f"/{prefix}/experiments/run/1/", {}).status_code, 404)
                self.assertEqual(client.get(f"/{prefix}/api/twin/preview/").status_code, 404)
                self.assertEqual(
                    client.get(f"/{prefix}/algorithm/?patient_id={self.patient.pk}").status_code, 404
                )
                self.assertEqual(
                    client.get(f"/{prefix}/?twin_assessment_id={self.assessment.pk}").status_code, 404
                )
            self.assertEqual(client.post("/api/patients/", {"mrn": "REJECTED-PATIENT"}).status_code, 404)
            for template in ("/patients/{}/", "/api/patients/{}/"):
                present = client.get(template.format(self.patient.pk))
                missing = client.get(template.format(self.patient.pk + 100))
                self.assertEqual(present.status_code, missing.status_code)
                csrf_field = rb'(name="csrfmiddlewaretoken" value=")[A-Za-z0-9]+"'
                self.assertEqual(
                    re.sub(csrf_field, rb'\1[masked]"', present.content),
                    re.sub(csrf_field, rb'\1[masked]"', missing.content),
                )
                self.assertEqual(present.headers["Cache-Control"], "no-store, private")
                self.assertNotContains(present, self.patient.mrn, status_code=404)
        self.assertFalse(Patient.objects.filter(mrn="REJECTED-PATIENT").exists())
        self.assertEqual(member.get(f"/sim/{self.scenario.pk}/").status_code, 403)
        self.assertEqual(legacy.get(f"/sim/{self.scenario.pk}/").status_code, 403)
        self.assertEqual(owner.get(f"/sim/{self.scenario.pk}/").status_code, 403)
        self.assertEqual(researcher.get(f"/sim/{self.scenario.pk}/").status_code, 200)
        self.assertNotContains(owner.get("/sim/"), "Existing clinical research workspace")

    def test_artifacts_belong_to_run_and_revocation_applies_to_bookmarks(self):
        foreign = self.make_member("other-researcher@example.test")
        self.sign_in(self.researcher)
        own_attempt = SimulationAttempt.objects.create(
            scenario=self.scenario, user=self.researcher.user, results_summary={"tumor_reduction": 0.2}
        )
        other_attempt = SimulationAttempt.objects.create(
            scenario=self.scenario, user=foreign.user, results_summary={"tumor_reduction": 0.3}
        )
        with TemporaryDirectory() as tmp, override_settings(MEDIA_ROOT=tmp):
            root = Path(tmp)
            data = root / "sim_data"
            data.mkdir()
            own_csv = data / f"attempt_{own_attempt.pk}.csv"
            own_csv.write_text("time,cells\n0,100\n", encoding="utf-8")
            sentinel = root / "private-report.json"
            sentinel.write_text('{"patient":"SYNTHETIC-PRIVATE"}', encoding="utf-8")
            own_attempt.artifacts = {"csv": f"{settings.MEDIA_URL}sim_data/{own_csv.name}"}
            own_attempt.save(update_fields=["artifacts"])
            for namespace in ("sim", "simulator", "learn"):
                own_url = f"/{namespace}/attempts/{own_attempt.pk}/export/"
                response = self.client.get(own_url)
                self.assertEqual(response.status_code, 200)
                self.assertNotContains(response, "/media/")
                csv = self.client.get(own_url + "?format=csv")
                self.assertEqual(b"".join(csv.streaming_content), b"time,cells\n0,100\n")
                self.assertEqual(
                    self.client.get(f"/{namespace}/attempts/{other_attempt.pk}/export/").status_code, 404
                )
                self.assertEqual(
                    self.client.get(f"/{namespace}/attempts/{other_attempt.pk}/plot/embed/").status_code, 404
                )
                self.assertEqual(
                    self.client.get(
                        f"/{namespace}/attempts/{other_attempt.pk}/export/?format=report"
                    ).status_code,
                    404,
                )
            own_attempt.artifacts = {"csv": f"{settings.MEDIA_URL}{sentinel.name}"}
            own_attempt.save(update_fields=["artifacts"])
            self.assertEqual(self.client.get(own_url + "?format=csv").status_code, 404)
            self.assertNotContains(self.client.get(own_url), sentinel.name)
            report = self.client.get(own_url + "?format=report")
            self.assertContains(report, "SIMULATED · E1")
            self.assertNotContains(report, ">research-twin-v1<")
            self.assertNotContains(report, "0.300")
            self.assertEqual(self.client.get(settings.MEDIA_URL + sentinel.name).status_code, 404)
        services.change_access(self.owner.user, self.researcher.pk, AccessProfile.AccessState.REVOKED)
        self.assertEqual(self.client.get(own_url).status_code, 302)
        self.assertFalse(self.researcher.user.groups.filter(name=SYNTHETIC_RESEARCH_GROUP).exists())

    def test_public_help_targets_and_operational_ledger(self):
        page = self.client.get("/sim/")
        for slug, lang in (
            ("en/synthetic_research_access.md", "en"),
            ("it/accesso_ricerca_sintetica.md", "it"),
        ):
            url = f"/docs/view/docs/{slug}"
            self.assertContains(page, url)
            doc = self.client.get(url)
            self.assertContains(doc, f'lang="{lang}"')
            self.assertContains(doc, 'href="/sim/"')
        self.assertEqual(self.client.get("/docs/raw/docs/execution/RESUME.md").status_code, 404)

    def test_candidate_runs_single_trajectory_with_quota_and_no_patient_input(self):
        self.sign_in(self.researcher)
        data = {
            "baseline_tumor_cells": 1e9,
            "baseline_healthy_cells": 5e11,
            "lenalidomide_dose": 25,
            "bortezomib_dose": 1.3,
            "daratumumab_dose": 16,
            "time_horizon": 30,
            "tumor_growth_rate": 0.023,
            "healthy_growth_rate": 0.015,
            "interaction_strength": 0.05,
        }
        url = f"/sim/scenarios/{self.scenario.pk}/simulate/"
        with TemporaryDirectory() as tmp, override_settings(MEDIA_ROOT=tmp):
            self.assertEqual(self.client.post(url, data | {"cohort_size": "50"}).status_code, 400)
            self.assertEqual(
                self.client.post(url, data | {"twin_assessment_id": self.assessment.pk}).status_code, 400
            )
            self.assertEqual(
                self.client.post(f"/sim/{self.scenario.pk}/", {"notes": "blocked"}).status_code, 405
            )
            self.assertFalse(SimulationAttempt.objects.exists())
            with synthetic_simulation_slot():
                self.assertEqual(self.client.post(url, data).status_code, 503)
            self.assertFalse(SimulationAttempt.objects.exists())
            self.assertContains(self.client.post(url, data), "Simulated outputs")
            attempt = SimulationAttempt.objects.get()
            self.assertEqual(attempt.cohort_size, 1)
            self.assertIn("tumor_reduction", attempt.results_summary)
            export = f"/sim/attempts/{attempt.pk}/export/"
            payload = self.client.get(export).json()
            self.assertEqual(payload["governance"]["epistemic_label"], "SIMULATED")
            self.assertEqual(payload["provenance"]["uncertainty"], "NOT_ESTIMATED")
            self.assertEqual(
                payload["provenance"]["model_entry_point"], "simulator.models_simulation.MathematicalModel"
            )
            csv = self.client.get(export + "?format=csv")
            self.assertEqual(csv.headers["Link"], f'<{export}>; rel="describedby"')
            self.assertIn(b"time", b"".join(csv.streaming_content))
            (Path(tmp) / "sim_data" / f"attempt_{attempt.pk}.csv").write_text("altered", encoding="utf-8")
            self.assertEqual(self.client.get(export + "?format=csv").status_code, 404)
            self.assertNotIn("csv", self.client.get(export).json()["artifacts"])
            for _ in range(9):
                self.assertTrue(
                    services.rate_limit(
                        "synthetic-run", self.client.get("/sim/").wsgi_request, str(self.researcher.user_id)
                    )
                )
            self.assertEqual(self.client.post(url, data).status_code, 429)
            self.assertEqual(SimulationAttempt.objects.count(), 1)

            with (
                override_settings(SYNTHETIC_SOLVER_TIMEOUT_SECONDS=0),
                patch("simulator.views_manage.rate_limit", return_value=True),
            ):
                response = self.client.post(url, data)
            self.assertEqual(response.status_code, 504)
            self.assertEqual(response.json(), {"error": "simulation_timeout"})
            failed = SimulationAttempt.objects.exclude(pk=attempt.pk).get()
            self.assertEqual(failed.artifacts["status"], "FAILED")
            self.assertEqual(self.client.get(f"/sim/attempts/{failed.pk}/export/").status_code, 404)

    def test_database_check_stops_on_clinical_fixture(self):
        with self.assertRaisesMessage(CommandError, "R0 database contains clinical records."):
            call_command("verify_r0_state")

    def test_clinical_commands_and_importer_stop_before_input_access(self):
        for command in ("import_research_dataset", "backfill_research_structured_data"):
            with self.assertRaisesMessage(CommandError, "Clinical operations are unavailable"):
                call_command(command, patient_id=self.patient.pk, dataset="unused.json", dry_run=True)
        with self.assertRaisesMessage(CommandError, "Clinical operations are unavailable"):
            call_command("seed_demo")
        with self.assertRaisesMessage(DatasetImportError, "Clinical operations are unavailable"):
            load_dataset_bundle("unused.json")
        with self.assertRaisesMessage(DatasetImportError, "Clinical operations are unavailable"):
            import_dataset(self.patient, {}, dry_run=False)
        self.assertEqual(Patient.objects.count(), 1)

    @override_settings(SYNTHETIC_RESEARCH_PAUSED=True)
    def test_incident_pause_keeps_reviewer_console_and_public_docs_available(self):
        researcher = Client()
        self.sign_in(self.researcher, researcher)
        owner = Client()
        self.sign_in(self.owner, owner)
        self.assertEqual(researcher.get(f"/sim/{self.scenario.pk}/").status_code, 403)
        self.assertEqual(researcher.get("/sim/attempts/1/export/?format=csv").status_code, 403)
        self.assertEqual(researcher.get("/docs/").status_code, 200)
        self.assertEqual(owner.get("/manage/access-requests/").status_code, 200)

    @override_settings(DEBUG=False, PUBLIC_BASE_URL="http://127.0.0.1:8766")
    def test_only_local_fixture_mail_links_may_use_http(self):
        with override_settings(EMAIL_BACKEND="django.core.mail.backends.filebased.EmailBackend"):
            self.assertEqual(services.public_base(), "http://127.0.0.1:8766")
            with override_settings(PUBLIC_BASE_URL="http://research.example.test"):
                with self.assertRaisesMessage(ValidationError, "PUBLIC_BASE_URL requires HTTPS"):
                    services.public_base()
        with override_settings(EMAIL_BACKEND="django.core.mail.backends.smtp.EmailBackend"):
            with self.assertRaisesMessage(ValidationError, "PUBLIC_BASE_URL requires HTTPS"):
                services.public_base()
