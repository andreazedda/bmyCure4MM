"""Read-only checks on an explicitly selected, previously authorized R0 target."""

import argparse
import json
import re
import subprocess
from urllib.error import HTTPError
from urllib.request import urlopen

from render import DNS, NAMESPACE


def read(context, namespace, *args):
    command = ["kubectl", "--context", context, "--request-timeout=12s"]
    if namespace:
        command.extend(["-n", namespace])
    return json.loads(subprocess.check_output([*command, "get", *args, "-o", "json"], text=True))


def require(condition, label):
    if not condition:
        raise SystemExit(f"R0_TARGET_READ_ONLY=FAIL check={label}")


def image_digest(image):
    return image.split("@")[-1].removeprefix("docker-pullable://").removeprefix("containerd://")


def bound_volumes(context, namespace):
    claims = read(context, namespace, "pvc")["items"]
    volumes = {}
    for claim in claims:
        if claim["status"]["phase"] != "Bound":
            continue
        name = claim["metadata"]["name"]
        info = read(context, None, "pv", claim["spec"]["volumeName"])["spec"]
        ref = info["claimRef"]
        require(
            (ref["namespace"], ref["name"], ref["uid"]) == (namespace, name, claim["metadata"]["uid"]),
            "bound-claim",
        )
        if "csi" in info:
            backing = ("csi", info["csi"]["driver"], info["csi"]["volumeHandle"])
        elif "nfs" in info:
            backing = ("nfs", info["nfs"]["server"], info["nfs"]["path"])
        else:
            backing = ("other",)
        volumes[name] = (claim["spec"]["volumeName"], backing)
    return volumes


def http_status(url):
    try:
        with urlopen(url, timeout=10) as response:
            require(response.geturl() == url, "unexpected-redirect")
            return response.status
    except HTTPError as exc:
        require(exc.geturl() == url, "unexpected-redirect")
        exc.close()
        return exc.code


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--context", required=True, help="Approved kubectl context")
    parser.add_argument("--clinical-namespace", default="bmycure4mm")
    parser.add_argument("--host", required=True, help="Authorized pilot hostname")
    parser.add_argument("--tunnel", action="store_true", help="Verify the dedicated Clusterlab HTTPS edge.")
    parser.add_argument("--source-sha", required=True)
    parser.add_argument("--app-digest", required=True, help="Verified application manifest digest")
    parser.add_argument("--proxy-digest", required=True, help="Verified proxy manifest digest")
    args = parser.parse_args()
    require(bool(re.fullmatch(DNS, args.host)) and "." in args.host, "hostname")
    require(bool(re.fullmatch(r"[a-f0-9]{40}", args.source_sha)), "sha")
    require(
        all(re.fullmatch(r"sha256:[a-f0-9]{64}", value) for value in (args.app_digest, args.proxy_digest)),
        "digest",
    )
    require(args.clinical_namespace != NAMESPACE, "clinical-namespace")

    deployment = read(args.context, NAMESPACE, "deployment", "r0")
    require(deployment["metadata"]["annotations"]["bmycure.example/source-sha"] == args.source_sha, "source")
    require(
        deployment["status"].get("observedGeneration") == deployment["metadata"]["generation"],
        "deployment-generation",
    )
    require(deployment["status"].get("readyReplicas") == 1, "readiness")
    pods = read(args.context, NAMESPACE, "pods", "-l", "app.kubernetes.io/name=bmycure4mm-r0")["items"]
    require(len(pods) == 1, "single-pod")
    pod = pods[0]
    all_statuses = pod["status"]["initContainerStatuses"] + pod["status"]["containerStatuses"]
    expected_images = {
        "initialize": args.app_digest,
        "web": args.app_digest,
        "maintenance": args.app_digest,
        "proxy": args.proxy_digest,
    }
    require(
        {status["name"]: image_digest(status["imageID"]) for status in all_statuses} == expected_images,
        "running-images",
    )
    require(all(status["ready"] for status in pod["status"]["containerStatuses"]), "containers-ready")

    pilot = bound_volumes(args.context, NAMESPACE)
    clinical = bound_volumes(args.context, args.clinical_namespace)
    require(set(pilot) == {"r0-synthetic-state", "r0-synthetic-backup"}, "pilot-claims")
    require(all(backing[0] == "csi" for _, backing in pilot.values()), "pilot-csi")
    require(len({backing for _, backing in pilot.values()}) == 2, "independent-pilot-volumes")
    require(
        not ({pv for pv, _ in pilot.values()} & {pv for pv, _ in clinical.values()})
        and not ({storage for _, storage in pilot.values()} & {storage for _, storage in clinical.values()}),
        "disjoint-clinical-storage",
    )

    if args.tunnel:
        edge = read(args.context, NAMESPACE, "deployment", "r0-tunnel")
        config = read(args.context, NAMESPACE, "configmap", "r0-tunnel-config")["data"]["config.yml"]
        service = read(args.context, NAMESPACE, "service", "r0")["spec"]
        require(edge["status"].get("readyReplicas") == 1, "tunnel-readiness")
        require(
            f"hostname: {args.host}\n" in config and f"originServerName: {args.host}\n" in config,
            "tunnel-host",
        )
        require("caPool:" in config and "noTLSVerify:" not in config, "tunnel-origin-verification")
        require(service["type"] == "ClusterIP" and service["ports"][0]["port"] == 443, "private-origin")
    else:
        ingress = read(args.context, NAMESPACE, "ingress", "r0")
        require(
            args.host in {rule["host"] for rule in ingress["spec"]["rules"]}
            and args.host in {host for tls in ingress["spec"]["tls"] for host in tls["hosts"]},
            "ingress-host",
        )
    origin = f"https://{args.host}"
    require(http_status(origin + "/healthz/") == 200, "https-health")
    for path in ("/patients/", "/api/patients/", "/research/", "/media/", "/api/design-report/"):
        require(http_status(origin + path) == 404, f"anonymous-denial-{path}")
    with urlopen(origin + "/accounts/login/", timeout=10) as response:
        require(response.status == 200 and response.geturl() == origin + "/accounts/login/", "https-login")
        require(bool(response.headers.get("Strict-Transport-Security")), "hsts")
        require(bool(response.headers.get("Content-Security-Policy")), "csp")
        require(
            any(
                cookie.startswith("csrftoken=") and "; Secure" in cookie
                for cookie in response.headers.get_all("Set-Cookie", [])
            ),
            "secure-csrf-cookie",
        )
    print(f"R0_TARGET_READ_ONLY=PASS source={args.source_sha} image={args.app_digest}")


if __name__ == "__main__":
    main()
