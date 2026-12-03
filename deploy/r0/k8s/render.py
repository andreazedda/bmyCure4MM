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
    for name in ("app-image", "proxy-image", "source-sha", "host", "storage-class", "backup-storage-class"):
        parser.add_argument(f"--{name}", required=True)
    mail = parser.add_mutually_exclusive_group(required=True)
    mail.add_argument("--smtp-ipv4")
    mail.add_argument(
        "--fixture-mail", action="store_true", help="Deliver only to the isolated synthetic mailbox."
    )
    parser.add_argument("--ingress-class", choices=("traefik", "nginx", "tunnel"), default="traefik")
    parser.add_argument("--ingress-namespace", default="kube-system")
    parser.add_argument(
        "--storage-node", action="append", default=[], help="Eligible node with the selected CSI driver."
    )
    parser.add_argument(
        "--enable-research", action="store_true", help="Render an active pilot after approval."
    )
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
    if any(not re.fullmatch(DNS, node) for node in args.storage_node):
        parser.error("Storage nodes must be Kubernetes hostnames.")
    tunnel = args.ingress_class == "tunnel"
    smtp = None
    if args.smtp_ipv4:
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
    if tunnel:
        config["nginx.conf"] = config["nginx.conf"].replace(
            "        listen 8080;",
            "        listen 8080;\n"
            "        listen 8443 ssl;\n"
            "        ssl_certificate /r0-tls/tls.crt;\n"
            "        ssl_certificate_key /r0-tls/tls.key;\n"
            "        ssl_protocols TLSv1.2 TLSv1.3;\n"
            "        if ($http_x_forwarded_proto = http) { return 308 https://$host$request_uri; }",
        )
    config_hash = hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest()[:16]
    config_name = f"r0-config-{config_hash}"
    mapping = {
        "APP_IMAGE": args.app_image,
        "PROXY_IMAGE": args.proxy_image,
        "SOURCE_SHA": args.source_sha,
        "HOST": args.host,
        "STORAGE_CLASS": args.storage_class,
        "BACKUP_STORAGE_CLASS": args.backup_storage_class,
        "MAIL_EGRESS": f'''  egress:
    - to:
        - namespaceSelector:
            matchLabels:
              kubernetes.io/metadata.name: kube-system
          podSelector:
            matchLabels: {{k8s-app: kube-dns}}
      ports: [{{protocol: UDP, port: 53}}, {{protocol: TCP, port: 53}}]
    - to:
        - ipBlock:
            cidr: "{smtp}/32"
      ports: [{{protocol: TCP, port: 587}}]'''
        if smtp
        else "  egress: []",
        "MAIL_SETTINGS": "r0_smtp_settings" if smtp else "mmportal.settings_r0",
        "SMTP_SECRET_ENV": """            - name: EMAIL_HOST
              valueFrom: {secretKeyRef: {name: r0-smtp, key: host}}
            - name: EMAIL_HOST_USER
              valueFrom: {secretKeyRef: {name: r0-smtp, key: username}}
            - name: EMAIL_HOST_PASSWORD
              valueFrom: {secretKeyRef: {name: r0-smtp, key: password}}"""
        if smtp
        else "",
        "INGRESS_NAMESPACE": NAMESPACE if tunnel else args.ingress_namespace,
        "INGRESS_CLASS": args.ingress_class,
        "INGRESS_POD_NAME": {"tunnel": "r0-tunnel", "nginx": "ingress-nginx", "traefik": "traefik"}[
            args.ingress_class
        ],
        "INGRESS_PORT": "8443" if tunnel else "8080",
        "PROXY_TLS_PORT": "            - {name: https, containerPort: 8443}" if tunnel else "",
        "PROXY_TLS_MOUNT": "            - {name: tls, mountPath: /r0-tls, readOnly: true}" if tunnel else "",
        "PROXY_TLS_VOLUME": "        - {name: tls, secret: {secretName: r0-ingress-tls, defaultMode: 288}}"
        if tunnel
        else "",
        "SERVICE_PORT": "{name: https, port: 443, targetPort: https}"
        if tunnel
        else "{name: http, port: 80, targetPort: http}",
        "STORAGE_AFFINITY": f"""      affinity:
        nodeAffinity:
          requiredDuringSchedulingIgnoredDuringExecution:
            nodeSelectorTerms:
              - matchExpressions:
                  - key: kubernetes.io/hostname
                    operator: In
                    values: {json.dumps(sorted(set(args.storage_node)))}"""
        if args.storage_node
        else "",
        "INGRESS_ANNOTATIONS": '''    nginx.ingress.kubernetes.io/ssl-redirect: "true"
    nginx.ingress.kubernetes.io/enable-access-log: "false"
    nginx.ingress.kubernetes.io/proxy-read-timeout: "45"'''
        if args.ingress_class == "nginx"
        else '''    traefik.ingress.kubernetes.io/router.entrypoints: websecure
    traefik.ingress.kubernetes.io/router.tls: "true"''',
        "CONFIG_NAME": config_name,
        "RESEARCH_PAUSED": "0" if args.enable_research else "1",
    }
    template = (HERE / "manifests.yaml").read_text()
    for chunk in template.strip().split("\n---\n"):
        if tunnel and "\nkind: Ingress\n" in chunk:
            continue
        rendered = re.sub(r"@([A-Z0-9_]+)@", lambda match: mapping[match[1]], chunk)
        if "\nkind: Namespace\n" not in rendered:
            rendered = rendered.replace("\nmetadata:\n", f"\nmetadata:\n  namespace: {NAMESPACE}\n", 1)
        print(f"---\n{rendered}")
    print("---")
    print(
        json.dumps(
            {
                "apiVersion": "v1",
                "kind": "ConfigMap",
                "metadata": {"name": config_name, "namespace": NAMESPACE},
                "immutable": True,
                "data": config,
            }
        )
    )


if __name__ == "__main__":
    main()
