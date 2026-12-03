"""Rotate checked SQLite snapshots on the separate synthetic backup volume."""

import argparse
import os
import re
import sqlite3
import tempfile
import time
from contextlib import closing
from datetime import datetime, timezone
from pathlib import Path

STATE = Path("/var/lib/bmy-r0")
BACKUPS = Path("/var/lib/bmy-r0-backup")
SNAPSHOT = re.compile(r"r0-[0-9]{8}T[0-9]{12}Z\.sqlite3")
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
        item for item in backup_dir.iterdir()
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


def restore(backup_dir, state_dir, snapshot):
    if not SNAPSHOT.fullmatch(snapshot):
        raise ValueError("Select an R0 snapshot by name.")
    if any(item.name != "lost+found" for item in state_dir.iterdir()):
        raise ValueError("Restore requires a fresh, empty synthetic state volume.")
    verified_copy(backup_dir / snapshot, state_dir / "db.sqlite3")
    print("R0_OFFLINE_RESTORE=PASS")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("create")
    restore_parser = commands.add_parser("restore")
    restore_parser.add_argument("snapshot")
    args = parser.parse_args()
    try:
        if args.command == "create":
            create(STATE, BACKUPS, time.time())
        else:
            restore(BACKUPS, STATE, args.snapshot)
    except (ValueError, sqlite3.Error, OSError):
        raise SystemExit("R0 SQLite snapshot or restore check failed.") from None


if __name__ == "__main__":
    main()
