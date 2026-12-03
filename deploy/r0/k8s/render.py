"""Render the dedicated R0 Kubernetes bundle to stdout without contacting an API server."""

import argparse
import hashlib
import ipaddress
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
NAMESPACE = "bmycure4mm-r0"
LABEL = r"[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?"
DNS = rf"{LABEL}(?:\.{LABEL})*"
IMAGE = r"[a-z0-9][a-z0-9./:_-]*@sha256:[a-f0-9]{64}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("app-image", "proxy-image", "source-sha", "host", "storage-class", "backup-storage-class", "smtp-ipv4"):
        parser.add_argument(f"--{name}", required=True)
    parser.add_argument("--ingress-namespace", default="kube-system")
    parser.add_argument("--enable-research", action="store_true", help="Render an active pilot after approval.")
    args = parser.parse_args()
    patterns = {
        "app_image": IMAGE,
        "proxy_image": IMAGE,
        "source_sha": r"[a-f0-9]{40}",
        "host": DNS,
        "storage_class": DNS,
        "backup_storage_class": DNS,
        "ingress_namespace": LABEL,
    }
    for key, pattern in patterns.items():
        value = getattr(args, key)
        if len(value) > 253 or not re.fullmatch(pattern, value):
            parser.error(f"Invalid {key.replace('_', '-')}")
    if "." not in args.host or re.fullmatch(r"[0-9.]+", args.host):
        parser.error("Use a dedicated DNS hostname.")
    try:
        smtp = ipaddress.IPv4Address(args.smtp_ipv4)
        if smtp.is_multicast or smtp.is_loopback or smtp.is_unspecified or smtp.is_link_local:
            raise ValueError
    except ValueError:
        parser.error("Supply the routable IPv4 address of the dedicated SMTP relay.")

    config = {
        "nginx.conf": (HERE / "nginx.conf").read_text(),
        "r0_smtp_settings.py": (HERE / "r0_smtp_settings.py").read_text(),
        "backup.py": (HERE / "backup.py").read_text(),
    }
    config_hash = hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest()[:16]
    config_name = f"r0-config-{config_hash}"
    mapping = {
        "APP_IMAGE": args.app_image,
        "PROXY_IMAGE": args.proxy_image,
        "SOURCE_SHA": args.source_sha,
        "HOST": args.host,
        "STORAGE_CLASS": args.storage_class,
        "BACKUP_STORAGE_CLASS": args.backup_storage_class,
        "SMTP_IPV4": str(smtp),
        "INGRESS_NAMESPACE": args.ingress_namespace,
        "CONFIG_NAME": config_name,
        "RESEARCH_PAUSED": "0" if args.enable_research else "1",
    }
    template = (HERE / "manifests.yaml").read_text()
    for chunk in template.strip().split("\n---\n"):
        rendered = re.sub(r"@([A-Z0-9_]+)@", lambda match: mapping[match[1]], chunk)
        if "\nkind: Namespace\n" not in rendered:
            rendered = rendered.replace("\nmetadata:\n", f"\nmetadata:\n  namespace: {NAMESPACE}\n", 1)
        print(f"---\n{rendered}")
    print("---")
    print(json.dumps({
        "apiVersion": "v1",
        "kind": "ConfigMap",
        "metadata": {"name": config_name, "namespace": NAMESPACE},
        "immutable": True,
        "data": config,
    }))


if __name__ == "__main__":
    main()
