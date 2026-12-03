"""Verify the synthetic database and optionally rehearse an isolated restore."""

import sqlite3
from contextlib import closing

from django.conf import settings
from django.core.management.base import BaseCommand, CommandError
from django.db import connection

from clinic.models import Patient


class Command(BaseCommand):
    help = "Check dedicated R0 SQLite state for clinical rows and optionally verify an in-memory restore."

    def add_arguments(self, parser):
        parser.add_argument("--allow-empty", action="store_true", help="Allow a new, unmigrated database.")
        parser.add_argument("--restore-check", action="store_true", help="Rehearse restoration in memory.")

    def handle(self, *args, **options):
        if not getattr(settings, "SYNTHETIC_RESEARCH_ONLY", False) or connection.vendor != "sqlite":
            raise CommandError("This check requires the dedicated R0 SQLite settings.")
        tables = connection.introspection.table_names()
        if not tables and options["allow_empty"] and not options["restore_check"]:
            self.stdout.write("R0_DATABASE=EMPTY")
            return
        if Patient._meta.db_table not in tables:
            raise CommandError("R0 database schema is incomplete.")
        if Patient.objects.exists():
            raise CommandError("R0 database contains clinical records. Use a fresh synthetic volume.")
        self.stdout.write("R0_DATABASE=NO_PATIENT_ROWS")
        if options["restore_check"]:
            with closing(sqlite3.connect(":memory:")) as restored:
                connection.connection.backup(restored)
                if restored.execute("PRAGMA quick_check").fetchall() != [("ok",)]:
                    raise CommandError("R0 backup failed the integrity check.")
                if restored.execute("PRAGMA foreign_key_check").fetchone():
                    raise CommandError("R0 backup contains an invalid foreign key.")
            self.stdout.write("R0_RESTORE=PASS")
