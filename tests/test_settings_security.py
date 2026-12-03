"""Exercise production settings imports in fresh processes."""

import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase


class SecretKeySecurityTests(TestCase):
    def load_settings(self, key: str | None) -> subprocess.CompletedProcess[str]:
        with TemporaryDirectory() as state:
            env = os.environ | {
                "DJANGO_DEBUG": "0",
                "DJANGO_SQLITE_PATH": str(Path(state) / "db.sqlite3"),
                "DJANGO_MEDIA_ROOT": str(Path(state) / "media"),
                "DJANGO_LOGS_ROOT": str(Path(state) / "logs"),
            }
            if key is None:
                env.pop("DJANGO_SECRET_KEY", None)
            else:
                env["DJANGO_SECRET_KEY"] = key
            return subprocess.run(
                [
                    sys.executable,
                    "-c",
                    "import os; from mmportal import settings; "
                    "assert not settings.DEBUG; assert settings.SECRET_KEY == os.environ['DJANGO_SECRET_KEY']",
                ],
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )

    def assert_rejected(self, key: str | None, reason: str) -> None:
        result = self.load_settings(key)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("ImproperlyConfigured", result.stderr)
        self.assertIn(reason, result.stderr)

    def test_missing_secret_key_raises_error(self):
        self.assert_rejected(None, "DJANGO_SECRET_KEY environment variable is required")
        self.assert_rejected(None, "get_random_secret_key")

    def test_insecure_secret_keys_raise_error(self):
        for key in (
            "django-insecure-test-key",
            "django-insecure-please-change-me",
            "your-secret-key-here-change-me-in-production",
            "change-me",
            "changeme",
        ):
            with self.subTest(key=key):
                self.assert_rejected(key, "insecure or default value")

    def test_valid_secret_key_succeeds(self):
        result = self.load_settings("test-fixture-strong-key-7c81f0a2dd36")
        self.assertEqual(result.returncode, 0, result.stderr)
