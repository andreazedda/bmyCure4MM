"""Offline R0 bundle and dedicated SQLite snapshot invariants."""

import runpy
import sqlite3
import subprocess
import sys
import time
from contextlib import closing
from pathlib import Path

import pytest
import yaml

K8S = Path(__file__).resolve().parents[1] / "deploy/r0/k8s"
INPUTS = [
    "--source-sha",
    "a" * 40,
    "--app-image",
    "registry.example.test/r0@sha256:" + "b" * 64,
    "--proxy-image",
    "registry.example.test/nginx@sha256:" + "c" * 64,
    "--host",
    "pilot.example.test",
    "--storage-class",
    "synthetic-csi",
    "--backup-storage-class",
    "synthetic-backup-csi",
    "--smtp-ipv4",
    "192.0.2.42",
]


def render(*overrides):
    return subprocess.run(
        [sys.executable, str(K8S / "render.py"), *INPUTS, *overrides],
        text=True,
        capture_output=True,
        check=False,
    )


def test_staging_bundle_is_closed_and_uses_dedicated_resources():
    result = render()
    assert result.returncode == 0, result.stderr
    resources = {(doc["kind"], doc["metadata"]["name"]): doc for doc in yaml.safe_load_all(result.stdout)}
    assert all(
        doc["metadata"]["namespace"] == "bmycure4mm-r0"
        for (kind, _), doc in resources.items()
        if kind != "Namespace"
    )
    assert all(kind != "Secret" for kind, _ in resources)
    claims = {name: doc["spec"] for (kind, name), doc in resources.items() if kind == "PersistentVolumeClaim"}
    assert set(claims) == {"r0-synthetic-state", "r0-synthetic-backup"}
    assert all(spec["accessModes"] == ["ReadWriteOncePod"] for spec in claims.values())
    assert all("volumeName" not in spec and "dataSource" not in spec for spec in claims.values())
    deployment = resources["Deployment", "r0"]["spec"]
    assert deployment["replicas"] == 1 and deployment["strategy"]["type"] == "Recreate"
    pod = deployment["template"]["spec"]
    assert pod["automountServiceAccountToken"] is False
    assert {
        v["persistentVolumeClaim"]["claimName"] for v in pod["volumes"] if "persistentVolumeClaim" in v
    } == set(claims)
    web, proxy, maintenance = pod["containers"]
    env = {item["name"]: item.get("value") for item in web["env"]}
    assert env["BMY_R0_PAUSE_RESEARCH"] == "1"
    assert env["DJANGO_SESSION_COOKIE_SECURE"] == env["DJANGO_CSRF_COOKIE_SECURE"] == "1"
    assert env["DJANGO_CSRF_TRUSTED_ORIGINS"] == "https://pilot.example.test"
    assert env["PLATFORM_OWNER_USERNAME"] and env["PLATFORM_OWNER_DISPLAY_NAME"]
    assert proxy["readinessProbe"]["httpGet"]["httpHeaders"] == [
        {"name": "Host", "value": "pilot.example.test"}
    ]
    assert {m["name"] for m in proxy["volumeMounts"]}.isdisjoint({"state", "backup"})
    assert {"name": "backup", "mountPath": "/var/lib/bmy-r0-backup"} in maintenance["volumeMounts"]
    assert all(
        c["securityContext"]["readOnlyRootFilesystem"] for c in pod["initContainers"] + pod["containers"]
    )
    network = resources["NetworkPolicy", "r0-ingress-and-mail"]["spec"]
    assert len(network["ingress"][0]["from"]) == 1
    assert set(network["ingress"][0]["from"][0]) == {"namespaceSelector", "podSelector"}
    assert network["egress"][1]["to"] == [{"ipBlock": {"cidr": "192.0.2.42/32"}}]
    ingress = resources["Ingress", "r0"]
    assert ingress["spec"]["tls"] == [{"hosts": ["pilot.example.test"], "secretName": "r0-ingress-tls"}]
    assert (
        ingress["metadata"]["annotations"]["traefik.ingress.kubernetes.io/router.entrypoints"] == "websecure"
    )


@pytest.mark.parametrize(
    "arguments",
    [("--app-image", "example.test/r0:latest"), ("--host", "127.0.0.1"), ("--smtp-ipv4", "127.0.0.1")],
)
def test_renderer_refuses_unpinned_or_ambiguous_values(arguments):
    assert render(*arguments).returncode == 2


def test_clusterlab_tunnel_terminates_tls_without_shared_ingress_or_mail_egress():
    result = subprocess.run(
        [sys.executable, str(K8S / "render.py"), *INPUTS[:-2], "--fixture-mail", "--ingress-class", "tunnel"],
        text=True,
        capture_output=True,
        check=True,
    )
    resources = {(doc["kind"], doc["metadata"]["name"]): doc for doc in yaml.safe_load_all(result.stdout)}
    assert ("Ingress", "r0") not in resources
    assert resources["Service", "r0"]["spec"]["ports"] == [
        {"name": "https", "port": 443, "targetPort": "https"}
    ]
    network = resources["NetworkPolicy", "r0-ingress-and-mail"]["spec"]
    assert network["egress"] == []
    (ingress,) = network["ingress"]
    (peer,) = ingress["from"]
    assert peer["namespaceSelector"]["matchLabels"]["kubernetes.io/metadata.name"] == "bmycure4mm-r0"
    assert peer["podSelector"]["matchLabels"]["app.kubernetes.io/name"] == "r0-tunnel"
    assert ingress["ports"] == [{"protocol": "TCP", "port": 8443}]
    pod = resources["Deployment", "r0"]["spec"]["template"]["spec"]
    web, proxy, maintenance = pod["containers"]
    assert "/r0-tls" in [mount["mountPath"] for mount in proxy["volumeMounts"]]
    assert all(
        "/r0-tls" not in [mount["mountPath"] for mount in container["volumeMounts"]]
        for container in (web, maintenance)
    )
    assert all("r0-smtp" not in repr(item) for item in maintenance["env"])


def test_snapshot_retention_and_non_overwriting_restore(tmp_path):
    module = runpy.run_path(str(K8S / "backup.py"))
    state, backup, restored = (tmp_path / name for name in ("state", "backup", "restore"))
    for directory in (state, backup, restored):
        directory.mkdir()
    with closing(sqlite3.connect(state / "db.sqlite3")) as db:
        db.execute("CREATE TABLE clinic_patient(id INTEGER PRIMARY KEY)")
        db.execute("CREATE TABLE fixture(value TEXT)")
        db.execute("INSERT INTO fixture VALUES ('synthetic')")
        db.commit()

    now = time.time()
    module["create"](state, backup, now)
    (snapshot,) = module["snapshots"](backup)
    module["create"](state, backup, now)
    assert module["snapshots"](backup) == [snapshot]
    module["restore"](backup, restored, snapshot.name)
    with closing(sqlite3.connect(restored / "db.sqlite3")) as db:
        assert db.execute("SELECT value FROM fixture").fetchone() == ("synthetic",)
    with pytest.raises(ValueError, match="fresh"):
        module["restore"](backup, restored, snapshot.name)
    with pytest.raises(ValueError, match="by name"):
        module["restore"](backup, restored, "../" + snapshot.name)
    (backup / "unmanaged").touch()
    module["create"](state, backup, now + module["RETENTION"] + 30)
    assert not snapshot.exists() and (backup / "unmanaged").exists()


def test_snapshot_rejects_nonempty_clinical_table(tmp_path):
    module = runpy.run_path(str(K8S / "backup.py"))
    state, backup = tmp_path / "source", tmp_path / "backup"
    state.mkdir()
    backup.mkdir()
    with closing(sqlite3.connect(state / "db.sqlite3")) as db:
        db.execute("CREATE TABLE clinic_patient(id INTEGER PRIMARY KEY)")
        db.execute("INSERT INTO clinic_patient VALUES (1)")
        db.commit()
    with pytest.raises(ValueError, match="clinical rows"):
        module["create"](state, backup, time.time())
    assert list(backup.iterdir()) == []


def test_offline_bundle_restores_database_and_media_and_rejects_damage(tmp_path):
    module = runpy.run_path(str(K8S / "backup.py"))
    state, backup, restored, damaged = (tmp_path / name for name in ("state", "backup", "restore", "damaged"))
    for folder in (state, backup, restored, damaged, state / "media"):
        folder.mkdir()
    with closing(sqlite3.connect(state / "db.sqlite3")) as db:
        db.execute("CREATE TABLE clinic_patient(id INTEGER PRIMARY KEY)")
        db.execute("CREATE TABLE fixture(value TEXT)")
        db.execute("INSERT INTO fixture VALUES ('synthetic')")
        db.commit()
    (state / "media" / "trajectory.csv").write_text("time,value\n0,1\n")
    snapshot = module["create_bundle"](state, backup, time.time())
    module["restore_bundle"](backup, restored, snapshot)
    assert module["manifest"](restored) == module["manifest"](backup / snapshot)
    (backup / snapshot / "media" / "trajectory.csv").write_text("damaged")
    with pytest.raises(ValueError, match="checksum"):
        module["restore_bundle"](backup, damaged, snapshot)
    assert list(damaged.iterdir()) == []


def test_target_readback_refuses_incorrect_pod_image(monkeypatch, capsys):
    monkeypatch.syspath_prepend(str(K8S))
    program = runpy.run_path(str(K8S / "check_target.py"))["main"]
    app_digest, proxy_digest = "sha256:" + "a" * 64, "sha256:" + "b" * 64
    source = "c" * 40
    namespace = "bmycure4mm-r0"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "check_target",
            "--context",
            "isolated",
            "--host",
            "pilot.example.test",
            "--source-sha",
            source,
            "--app-digest",
            app_digest,
            "--proxy-digest",
            proxy_digest,
        ],
    )
    status = {
        "initContainerStatuses": [{"name": "initialize", "imageID": app_digest}],
        "containerStatuses": [
            {"name": "web", "imageID": app_digest, "ready": True},
            {"name": "maintenance", "imageID": proxy_digest, "ready": True},
            {"name": "proxy", "imageID": proxy_digest, "ready": True},
        ],
    }

    def read(context, scope, kind, *_):
        assert context == "isolated" and scope == namespace
        if kind == "deployment":
            return {
                "metadata": {"annotations": {"bmycure.example/source-sha": source}, "generation": 5},
                "status": {"observedGeneration": 5, "readyReplicas": 1},
            }
        assert kind == "pods"
        return {"items": [{"status": status}]}

    monkeypatch.setitem(program.__globals__, "read", read)
    with pytest.raises(SystemExit, match="running-images"):
        program()
    assert "PASS" not in capsys.readouterr().out
