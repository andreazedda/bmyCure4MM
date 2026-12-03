"""Run only in a dedicated local R0 fixture container with a file mailbox."""

# Django must populate its app registry before model imports in this standalone script.
# ruff: noqa: E402

import csv
import json
import os
import re
import secrets
from concurrent.futures import ThreadPoolExecutor
from http.cookiejar import CookieJar
from io import StringIO
from pathlib import Path
from threading import Barrier
from time import perf_counter
from urllib.error import HTTPError
from urllib.parse import urlencode, urlsplit
from urllib.request import HTTPCookieProcessor, Request, build_opener

import django

django.setup()
from django.conf import settings

from accounts import services
from accounts.models import AccessPolicy, Notification
from accounts.notifications import dispatch_notification
from simulator.models import Scenario, SimulationAttempt
from simulator.views_manage import synthetic_simulation_slot

if (
    not getattr(settings, "SYNTHETIC_RESEARCH_ONLY", False)
    or settings.EMAIL_BACKEND != "django.core.mail.backends.filebased.EmailBackend"
):
    raise SystemExit("A dedicated synthetic runtime with a local file mailbox is required.")
if settings.PLATFORM_OWNER_EMAIL != "owner@example.test":
    raise SystemExit("Use the disposable Compose fixture owner.")


def token_for(identity, purpose):
    item = Notification.objects.filter(identity=identity, kind=purpose).latest("created_at")
    value = services.cipher().decrypt(item.encrypted_payload.encode()).decode()
    return re.search(r"#token=([A-Za-z0-9_-]+)", value).group(1)


def drain_mail():
    while dispatch_notification():
        pass


def prepare_researcher(index, owner):
    email = f"probe-{test_id}-{index}@example.test"
    identity = services.request_access(
        {"email": email, "nickname": f"Research fixture {index}", "reason": "Synthetic resource check"}
    )
    token = token_for(identity, "verify")
    drain_mail()
    services.confirm_capability(token, "verify")
    services.decide_request(owner.user, identity.pk, approve=True)
    identity.refresh_from_db()
    token = token_for(identity, "activate")
    drain_mail()
    services.confirm_capability(token, "activate", password)
    return email


origin = os.environ.get("BMY_R0_PROBE_ORIGIN", "http://127.0.0.1:8001")
if urlsplit(origin).hostname != "127.0.0.1":
    raise SystemExit("The fixture probe accepts only a loopback origin.")
test_id = secrets.token_hex(4)
password = secrets.token_urlsafe(27)
scenario_id = Scenario.objects.get(active=True).pk
owner, created = services.bootstrap_owner()
if created:
    token = token_for(owner, "owner")
    drain_mail()
    services.confirm_capability(token, "owner", password)
    owner.refresh_from_db()


def auth(email):
    jar = CookieJar()
    opener = build_opener(HTTPCookieProcessor(jar))
    login_url = origin + "/accounts/login/"
    with opener.open(login_url, timeout=30):
        pass
    csrftoken = next(item.value for item in jar if item.name == "csrftoken")
    login = Request(
        login_url,
        data=urlencode({"email": email, "password": password, "csrfmiddlewaretoken": csrftoken}).encode(),
        headers={"Origin": origin},
    )
    with opener.open(login, timeout=30) as reply:
        assert reply.url.endswith("/sim/getting-started/")
    csrf_cookie = next(item for item in jar if item.name == "csrftoken")
    if urlsplit(origin).scheme == "https":
        assert csrf_cookie.secure
        assert next(item for item in jar if item.name == settings.SESSION_COOKIE_NAME).secure
    return opener, csrf_cookie.value, jar


def request_run(session, length, barrier=None):
    opener, token, _ = session
    url = origin + f"/sim/scenarios/{scenario_id}/simulate/"
    payload = {
        "csrfmiddlewaretoken": token,
        "baseline_tumor_cells": "1000000000",
        "baseline_healthy_cells": "500000000000",
        "lenalidomide_dose": "25",
        "bortezomib_dose": "1.3",
        "daratumumab_dose": "16",
        "time_horizon": str(length),
        "tumor_growth_rate": "0.023",
        "healthy_growth_rate": "0.015",
        "interaction_strength": "0.05",
    }
    if barrier:
        barrier.wait()
    start = perf_counter()
    try:
        with opener.open(
            Request(url, data=urlencode(payload).encode(), headers={"Origin": origin}), timeout=45
        ) as reply:
            assert b"Simulated outputs" in reply.read()
            return reply.status, perf_counter() - start
    except HTTPError as exc:
        return exc.code, perf_counter() - start


initial_policy = AccessPolicy.objects.values("requests_open", "activations_open").get()
AccessPolicy.objects.update(requests_open=True, activations_open=True)
try:
    emails = [prepare_researcher(index, owner) for index in range(2)]
    sessions = [auth(email) for email in emails]
    with synthetic_simulation_slot():
        status, _ = request_run(sessions[1], 365)
        assert status == 503
    print("R0_SHARED_VOLUME_SLOT=PASS")
    barrier = Barrier(2)
    with ThreadPoolExecutor(2) as pool:
        futures = [pool.submit(request_run, session, 365, barrier) for session in sessions]
        outcomes = [result.result() for result in futures]
    statuses = {status for status, _ in outcomes}
    assert 200 in statuses and statuses <= {200, 503}, outcomes
    for length in (7, 30, 60, 365):
        status, elapsed = request_run(sessions[0], length)
        assert status == 200, (length, status)
        print(f"R0_CONTAINER_HORIZON={length} status={status} seconds={elapsed:.3f}")
    print(f"R0_CONTAINER_CONCURRENCY={','.join(f'{status}/{elapsed:.3f}s' for status, elapsed in outcomes)}")
    delivered = Notification.objects.filter(state="sent").count()
    assert delivered >= 5 and any(Path(settings.EMAIL_FILE_PATH).iterdir())
    print(f"R0_FILE_MAIL=PASS count={delivered}")
    attempt = SimulationAttempt.objects.filter(user__email=emails[0]).exclude(results_summary={}).first()
    report_url = origin + f"/sim/attempts/{attempt.pk}/export/?format=report"
    with sessions[0][0].open(report_url, timeout=30) as reply:
        report = reply.read()
        assert b"Synthetic simulation report" in report
        source = os.environ.get("BMY_SOURCE_SHA")
        if source:
            assert source.encode() in report
    try:
        sessions[1][0].open(report_url, timeout=30).close()
    except HTTPError as exc:
        assert exc.code == 404
    else:
        raise AssertionError("A second researcher opened the report.")
    print("R0_OWNER_REPORT=PASS")
    csv_url = origin + f"/sim/attempts/{attempt.pk}/export/?format=csv"
    with sessions[0][0].open(csv_url, timeout=30) as reply:
        assert reply.headers.get_content_type() == "text/csv"
        assert "attachment" in reply.headers["Content-Disposition"]
        rows = csv.DictReader(StringIO(reply.read().decode()))
        assert "time" in rows.fieldnames and next(rows)["time"] is not None
    try:
        sessions[1][0].open(csv_url, timeout=30).close()
    except HTTPError as exc:
        assert exc.code == 404
    else:
        raise AssertionError("A second researcher opened the CSV.")
    print("R0_OWNER_CSV=PASS")
    if browser_state := os.environ.get("BMY_R0_BROWSER_STATE"):
        if browser_state != "/tmp/r0-browser-state.json":
            raise SystemExit("Use the disposable browser handoff path.")
        name = settings.SESSION_COOKIE_NAME
        cookie = next(item for item in sessions[0][2] if item.name == name)
        with os.fdopen(os.open(browser_state, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600), "w") as output:
            json.dump(
                {"report": urlsplit(report_url).path + "?format=report", "session": cookie.value}, output
            )
    print(f"R0_DATABASE_RUNS={SimulationAttempt.objects.exclude(results_summary={}).count()}")
finally:
    AccessPolicy.objects.update(**initial_policy)
