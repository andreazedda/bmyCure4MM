"""Rotate checked SQLite snapshots on the separate synthetic backup volume."""

import argparse
import hashlib
import json
import os
import re
import shutil
import sqlite3
import tempfile
import time
from contextlib import closing
from datetime import datetime, timezone
from pathlib import Path

STATE = Path("/var/lib/bmy-r0")
BACKUPS = Path("/var/lib/bmy-r0-backup")
SNAPSHOT = re.compile(r"r0-[0-9]{8}T[0-9]{12}Z\.sqlite3")
BUNDLE = re.compile(r"r0-state-[0-9]{8}T[0-9]{12}Z")
INTERVAL = 6 * 60 * 60
RETENTION = 7 * 24 * 60 * 60


def check(db):
    if db.execute("PRAGMA quick_check").fetchall() != [("ok",)]:
        raise ValueError("R0 SQLite quick_check failed.")
    if db.execute("PRAGMA foreign_key_check").fetchone():
        raise ValueError("R0 SQLite foreign-key check failed.")
    if db.execute("SELECT EXISTS(SELECT 1 FROM clinic_patient)").fetchone()[0]:
        raise ValueError("R0 SQLite contains clinical rows.")


def open_snapshot(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError("The source must be a regular R0 SQLite file.")
    return closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True, timeout=5))


def verified_copy(source, destination):
    if destination.exists() or destination.is_symlink():
        raise ValueError("Destination already exists.")
    descriptor, name = tempfile.mkstemp(prefix=".r0-copy-", dir=destination.parent)
    os.close(descriptor)
    temporary = Path(name)
    try:
        with open_snapshot(source) as origin, closing(sqlite3.connect(temporary)) as target:
            origin.backup(target)
            check(target)
        with temporary.open("rb") as file:
            os.fsync(file.fileno())
        # Publish only a checked, complete file. Linking also rejects a concurrent overwrite.
        os.link(temporary, destination)
        descriptor = os.open(destination.parent, os.O_RDONLY)
        try:
            os.fsync(descriptor)
        finally:
            os.close(descriptor)
    finally:
        temporary.unlink(missing_ok=True)


def snapshots(backup_dir):
    return [
        item
        for item in backup_dir.iterdir()
        if SNAPSHOT.fullmatch(item.name) and not item.is_symlink() and item.is_file()
    ]


def create(state_dir, backup_dir, now):
    saved = snapshots(backup_dir)
    if saved and now - max(item.stat().st_mtime for item in saved) < INTERVAL:
        return
    stamp = datetime.fromtimestamp(now, tz=timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    destination = backup_dir / f"r0-{stamp}.sqlite3"
    verified_copy(state_dir / "db.sqlite3", destination)
    print(f"R0_BACKUP=PASS snapshot={destination.name}")
    for item in saved:
        if now - item.stat().st_mtime > RETENTION:
            item.unlink()


def require_empty(state_dir):
    if any(item.name != "lost+found" for item in state_dir.iterdir()):
        raise ValueError("Restore requires a fresh, empty synthetic state volume.")


def restore(backup_dir, state_dir, snapshot):
    if not SNAPSHOT.fullmatch(snapshot):
        raise ValueError("Select an R0 snapshot by name.")
    require_empty(state_dir)
    verified_copy(backup_dir / snapshot, state_dir / "db.sqlite3")
    print("R0_OFFLINE_RESTORE=PASS")


def manifest(directory):
    media = directory / "media"
    files = [directory / "db.sqlite3", media, *sorted(media.rglob("*"))]
    hashes = {}
    for path in files:
        if path.is_symlink() or not (path.is_dir() or path.is_file()):
            raise ValueError("Expected regular SQLite and media files in the synthetic bundle.")
        if path.is_file():
            with path.open("rb") as stream:
                hashes[str(path.relative_to(directory))] = hashlib.file_digest(stream, "sha256").hexdigest()
    return hashes


def create_bundle(state_dir, backup_dir, now):
    """Run while no application pod mounts the synthetic state PVC."""
    stamp = datetime.fromtimestamp(now, tz=timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    target = backup_dir / f"r0-state-{stamp}"
    with tempfile.TemporaryDirectory(prefix=".r0-bundle-", dir=backup_dir) as temporary:
        staging = Path(temporary)
        verified_copy(state_dir / "db.sqlite3", staging / "db.sqlite3")
        media = state_dir / "media"
        if media.is_symlink():
            raise ValueError("The synthetic media root cannot be a symbolic link.")
        if media.exists():
            shutil.copytree(media, staging / "media", symlinks=True)
        else:
            (staging / "media").mkdir()
        hashes = manifest(staging)
        (staging / "manifest.json").write_text(json.dumps(hashes, sort_keys=True), encoding="utf-8")
        staging.rename(target)
    print(f"R0_STATE_BACKUP=PASS snapshot={target.name} files={len(hashes)}")
    return target.name


def restore_bundle(backup_dir, state_dir, snapshot):
    if not BUNDLE.fullmatch(snapshot):
        raise ValueError("Select an R0 state bundle by name.")
    require_empty(state_dir)
    source = backup_dir / snapshot
    index = source / "manifest.json"
    if source.is_symlink() or index.is_symlink() or not index.is_file():
        raise ValueError("The R0 state bundle must be a regular directory with a manifest.")
    hashes = json.loads(index.read_text(encoding="utf-8"))
    if manifest(source) != hashes:
        raise ValueError("R0 state bundle checksum mismatch.")
    with tempfile.TemporaryDirectory(prefix=".r0-restore-", dir=state_dir) as temporary:
        staging = Path(temporary)
        shutil.copyfile(source / "db.sqlite3", staging / "db.sqlite3")
        shutil.copytree(source / "media", staging / "media", symlinks=True)
        if manifest(staging) != hashes:
            raise ValueError("Restored synthetic files do not match the bundle manifest.")
        with open_snapshot(staging / "db.sqlite3") as database:
            check(database)
        media = state_dir / "media"
        (staging / "media").rename(media)
        try:
            os.link(staging / "db.sqlite3", state_dir / "db.sqlite3")
        except OSError:
            media.rename(staging / "media")
            raise
    print(f"R0_STATE_RESTORE=PASS files={len(hashes)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("create")
    restore_parser = commands.add_parser("restore")
    restore_parser.add_argument("snapshot")
    commands.add_parser("create-bundle", help="Copy SQLite and media while the synthetic state is offline.")
    bundle_parser = commands.add_parser("restore-bundle")
    bundle_parser.add_argument("snapshot")
    args = parser.parse_args()
    try:
        if args.command == "create":
            create(STATE, BACKUPS, time.time())
        elif args.command == "restore":
            restore(BACKUPS, STATE, args.snapshot)
        elif args.command == "create-bundle":
            create_bundle(STATE, BACKUPS, time.time())
        else:
            restore_bundle(BACKUPS, STATE, args.snapshot)
    except (ValueError, sqlite3.Error, OSError):
        raise SystemExit("R0 SQLite snapshot or restore check failed.") from None


if __name__ == "__main__":
    main()
