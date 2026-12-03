"""Exercise the isolated Clusterlab pilot and its synthetic mailbox in Chromium."""

import argparse
import io
import ipaddress
import json
import os
import secrets
import subprocess
from pathlib import Path
from urllib.parse import urljoin, urlsplit

import pyotp
import zxingcpp
from PIL import Image
from playwright.sync_api import expect, sync_playwright

HOST = "bmycure4mm-r0.clusterlab.uk"
ORIGIN = f"https://{HOST}"
OWNER = "owner@example.test"


def pilot_python(code):
    guard = """
from django.conf import settings
assert settings.SYNTHETIC_RESEARCH_ONLY
assert settings.PLATFORM_OWNER_EMAIL == 'owner@example.test'
assert settings.EMAIL_BACKEND.endswith('.filebased.EmailBackend')
from accounts.models import AccessPolicy
"""
    return subprocess.check_output(
        ["kubectl", "-n", "bmycure4mm-r0", "exec", "-i", "deployment/r0", "-c", "web", "--", "python", "-"],
        input="import django\ndjango.setup()\n" + guard + code,
        text=True,
        timeout=30,
    ).strip()


def mail_link(address, path):
    code = f"""
from email import policy
from email.parser import BytesParser
import re
from pathlib import Path
from accounts.notifications import dispatch_notification
while dispatch_notification():
    pass
for mailbox in sorted(Path(settings.EMAIL_FILE_PATH).iterdir(), reverse=True):
    for raw in reversed(mailbox.read_bytes().split(b'\\n' + b'-' * 79 + b'\\n')):
        message = BytesParser(policy=policy.default).parsebytes(raw.strip())
        if {address!r} not in message.get_all('To', []):
            continue
        content = message.get_body(preferencelist=('plain',))
        if content:
            link = re.search(re.escape({ORIGIN + path!r}) + r'#token=[A-Za-z0-9_-]+', content.get_content())
            if link:
                print(link.group())
                raise SystemExit
raise SystemExit('Expected synthetic mail was not found')
"""
    return pilot_python(code)


def set_password(page, url, password):
    page.goto(url)
    expect(page.locator('input[name="token"]')).not_to_have_value("")
    assert "#" not in page.url
    page.get_by_label("Password", exact=True).fill(password)
    page.get_by_label("Password confirm", exact=True).fill(password)
    form_path = urlsplit(url).path
    with page.expect_response(
        lambda response: response.request.method == "POST" and urlsplit(response.url).path == form_path
    ) as submitted:
        page.get_by_role("button", name="Save password").click()
    assert submitted.value.status == 302, (
        f"Password form posted HTTP {submitted.value.status}; page title {page.title()!r}"
    )
    expect(page.get_by_role("heading", name="Sign in", exact=True)).to_be_visible()


def login(page, email, password):
    page.goto(ORIGIN + "/accounts/login/")
    page.get_by_label("Email", exact=True).fill(email)
    page.get_by_label("Password", exact=True).fill(password)
    page.get_by_role("button", name="Sign in", exact=True).click()
    assert any(cookie["name"] == "sessionid" and cookie["secure"] for cookie in page.context.cookies())


def logout(page):
    toggle = page.get_by_role("button", name="Toggle navigation")
    if toggle.is_visible():
        toggle.click()
    page.locator("#userMenu").click()
    page.get_by_role("button", name="Log out", exact=True).click()
    assert not any(cookie["name"] == "sessionid" for cookie in page.context.cookies())


def guide(browser):
    page = browser.new_page(viewport={"width": 1280, "height": 900})
    page.goto(ORIGIN + "/sim/")
    page.get_by_text("What is synthetic research access?", exact=True).locator("..").focus()
    page.keyboard.press("Enter")
    page.get_by_role("link", name="Read the access guide").click()
    expect(page.get_by_role("heading", name="Synthetic research access").last).to_be_visible()
    expect(page.locator(".mermaid svg")).to_be_visible()
    for width in (320, 390, 768, 1280):
        page.set_viewport_size({"width": width, "height": 900})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    page.get_by_role("link", name="Italiano", exact=True).click()
    expect(page.get_by_role("heading", name="Accesso alla ricerca sintetica").last).to_be_visible()
    page.get_by_role("link", name="equazioni, unità e ipotesi dei modelli").click()
    expect(page.locator(".doc-content mjx-container").first).to_be_visible()
    page.close()
    print("R0_TARGET_GUIDE_EN_IT_MATH_MERMAID_REFLOW=PASS", flush=True)


def run_scenario(page, dose, horizon=30):
    page.goto(ORIGIN + "/learn/")
    page.get_by_role("link", name="Synthetic model exploration", exact=False).click()
    field = page.locator('[name="lenalidomide_dose"]')
    if not field.is_visible():
        toggle = page.get_by_role("link", name="Open simulation form", exact=True)
        toggle.click()
        expect(field).to_be_visible(timeout=7000)
    expect(page.locator('[name="twin_assessment_id"]')).to_have_count(0)
    field.fill(str(dose))
    page.locator('[name="time_horizon"]').fill(str(horizon))
    with page.expect_response(lambda r: "/simulate/" in r.url and r.request.method == "POST") as response:
        page.get_by_role("button", name="Run simulation", exact=True).click()
    assert response.value.status == 200
    links = {
        kind: urljoin(ORIGIN, page.get_by_role("link", name=label).get_attribute("href"))
        for kind, label in (
            ("plot", "View plot"),
            ("csv", "Download CSV"),
            ("report", "Open printable report"),
        )
    }
    return links, response.value.request.timing


def browser_get(page, url):
    # Chromium uses the private resolver rule. The Playwright API client uses the system resolver.
    return page.evaluate(
        """async url => {
            const response = await fetch(url, {redirect: 'manual', cache: 'no-store'});
            return {status: response.status, type: response.headers.get('content-type'), text: await response.text()};
        }""",
        url,
    )


def artifacts(page, links, source):
    plot = page.context.new_page()
    assert plot.goto(links["plot"]).status == 200
    expect(plot.locator(".plotly-graph-div")).to_be_visible()
    plot.close()
    report = page.context.new_page()
    assert report.goto(links["report"]).status == 200
    expect(report.get_by_role("heading", name="Synthetic simulation report")).to_be_visible()
    expect(report.locator("body")).to_contain_text(source)
    assert report.pdf(format="A4").startswith(b"%PDF-")
    report.close()
    response = browser_get(page, links["csv"])
    assert response["status"] == 200 and "text/csv" in response["type"]
    return response["text"]


def private_lifecycle(browser, args):
    # This admission window is only safe on the private forward before DNS exposure.
    assert subprocess.check_output(["dig", "+short", HOST], text=True, timeout=7).strip() == ""
    owner = browser.new_context().new_page()
    password = secrets.token_urlsafe(27)
    participant_password = secrets.token_urlsafe(27)
    run_id = secrets.token_hex(4)
    pilot_python("from accounts.services import bootstrap_owner\nbootstrap_owner()\n")
    if args.recover_fixture_owner:
        pilot_python(
            "from django.core.management import call_command\n"
            "from accounts.models import AccessProfile\n"
            "from accounts.services import change_access\n"
            "owner = AccessProfile.objects.get(is_owner=True)\n"
            "for previous in AccessProfile.objects.filter(email__startswith='target-', email__endswith='@example.test', access_state='ACTIVE'):\n"
            "    change_access(owner.user, previous.pk, AccessProfile.AccessState.REVOKED)\n"
            "call_command('recover_platform_owner', revoke_and_reissue=True, reset_authenticator=True)\n"
        )
    set_password(owner, mail_link(OWNER, "/owner/activate/"), password)
    login(owner, OWNER, password)
    owner.goto(ORIGIN + "/manage/access-requests/")
    qr = owner.get_by_alt_text("Authenticator setup QR code")
    expect(qr).to_be_visible()
    (decoded,) = zxingcpp.read_barcodes(Image.open(io.BytesIO(qr.screenshot())))
    owner.get_by_label("Code", exact=True).fill(pyotp.parse_uri(decoded.text).now())
    owner.get_by_role("button", name="Confirm authenticator code").click()
    expect(owner.get_by_role("heading", name="Access requests", exact=True)).to_be_visible()
    pilot_python(
        "assert AccessPolicy.objects.filter(requests_open=False, activations_open=False).update(requests_open=True, activations_open=True) == 1\n"
    )
    participants = []
    try:
        for index, width in enumerate((1440, 390)):
            email = f"target-{run_id}-{index}@example.test"
            page = browser.new_context(viewport={"width": width, "height": 900}).new_page()
            page.goto(ORIGIN + "/access/request/")
            page.keyboard.press("Tab")
            expect(page.locator(".skip-link")).to_be_focused()
            page.keyboard.press("Enter")
            expect(page.locator("#main-content")).to_be_focused()
            assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
            page.get_by_label("Email", exact=True).fill(email)
            page.get_by_label("Nickname", exact=True).fill(f"Synthetic target probe {index}")
            page.get_by_label("Reason", exact=True).fill("Synthetic Kubernetes acceptance fixture")
            page.locator('input[name="acknowledgement"]').check()
            page.get_by_role("button", name="Send verification email").click()
            expect(page.get_by_role("heading", name="Check your email")).to_be_visible()
            page.goto(mail_link(email, "/access/verify/"))
            page.get_by_role("button", name="Confirm email").click()
            expect(page.get_by_text("Waiting for review", exact=True)).to_be_visible()
            owner.reload()
            owner.locator("article[data-access-request]").filter(has_text=email).get_by_role(
                "button", name="Approve", exact=True
            ).click()
            set_password(page, mail_link(email, "/access/activate/"), participant_password)
            login(page, email, participant_password)
            expect(page).to_have_url(ORIGIN + "/sim/getting-started/")
            participants.append((page, email))
    finally:
        pilot_python("assert AccessPolicy.objects.update(requests_open=False, activations_open=False) == 1\n")
    first, second = (participant[0] for participant in participants)
    first_links, first_timing = run_scenario(first, 20)
    first_csv = artifacts(first, first_links, args.source)
    second_links, second_timing = run_scenario(first, 25)
    assert artifacts(first, second_links, args.source) != first_csv
    assert all(browser_get(second, url)["status"] == 404 for url in first_links.values())
    owner.reload()
    owner.locator("article[data-access-request]").filter(has_text=participants[1][1]).get_by_role(
        "button", name="Revoke", exact=True
    ).click()
    assert browser_get(second, ORIGIN + "/sim/getting-started/")["status"] in {0, 403}
    logout(first)
    with os.fdopen(os.open(args.handoff, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600), "w") as stream:
        json.dump({"email": participants[0][1], "password": participant_password}, stream)
    print("R0_TARGET_LIFECYCLE_TLS_MAIL_MFA_REVOCATION=PASS", flush=True)
    print(
        f"R0_TARGET_ARTIFACT_ISOLATION=PASS run_ms={first_timing['responseEnd']:.0f},{second_timing['responseEnd']:.0f}",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True)
    parser.add_argument("--handoff", type=Path, required=True)
    parser.add_argument("--private-port", type=int)
    parser.add_argument("--origin-spki")
    parser.add_argument(
        "--public-ip",
        type=ipaddress.IPv4Address,
        help="Use an authoritative IPv4 answer during local DNS propagation.",
    )
    parser.add_argument(
        "--recover-fixture-owner",
        action="store_true",
        help="Recover the private synthetic owner after a failed fixture run.",
    )
    parser.add_argument(
        "--recover-fixture-participant",
        action="store_true",
        help="Reset the password of the latest active synthetic probe participant.",
    )
    args = parser.parse_args()
    if bool(args.private_port) != bool(args.origin_spki):
        parser.error("The private forward requires the R0 certificate SPKI.")
    if args.private_port and args.public_ip:
        parser.error("Choose the private forward or public DNS override.")
    if args.recover_fixture_owner and not args.private_port:
        parser.error("Synthetic owner recovery requires the private forward before DNS exposure.")
    flags = []
    if args.private_port:
        flags = [
            f"--host-resolver-rules=MAP {HOST} 127.0.0.1:{args.private_port}",
            f"--ignore-certificate-errors-spki-list={args.origin_spki}",
        ]
    elif args.public_ip:
        flags = [f"--host-resolver-rules=MAP {HOST} {args.public_ip}"]
    with sync_playwright() as playwright, playwright.chromium.launch(args=flags) as browser:
        if args.private_port:
            private_lifecycle(browser, args)
        else:
            page = browser.new_context().new_page()
            if args.recover_fixture_participant:
                email = pilot_python(
                    "from accounts.models import AccessProfile\n"
                    "from accounts.services import issue_capability\n"
                    "assert AccessPolicy.objects.values_list('requests_open', 'activations_open').get() == (False, False)\n"
                    "profile = AccessProfile.objects.filter(email__startswith='target-', email__endswith='@example.test', access_state='ACTIVE', is_owner=False).latest('created_at')\n"
                    "issue_capability(profile, 'reset')\nprint(profile.email)\n"
                )
                password = secrets.token_urlsafe(27)
                set_password(page, mail_link(email, "/password/reset/confirm/"), password)
                with os.fdopen(
                    os.open(args.handoff, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600), "w"
                ) as stream:
                    json.dump({"email": email, "password": password}, stream)
            creds = json.loads(args.handoff.read_text())
            login(page, creds["email"], creds["password"])
            links, timings = run_scenario(page, 25, horizon=365)
            artifacts(page, links, args.source)
            logout(page)
            print(
                f"R0_TARGET_EDGE_AUTHENTICATED_REPORT=PASS horizon=365 run_ms={timings['responseEnd']:.0f}",
                flush=True,
            )
        guide(browser)


if __name__ == "__main__":
    main()
