#!/bin/sh
# Verify a fresh synthetic SQLite runtime and a restore without reading any workspace state.
set -eu

BMY_R0_STATE_ROOT=$(mktemp -d "${TMPDIR:-/tmp}/bmy-r0-check.XXXXXXXX")
trap 'rm -rf -- "$BMY_R0_STATE_ROOT"' EXIT
export BMY_R0_STATE_ROOT
export DJANGO_SETTINGS_MODULE=mmportal.settings_r0
DJANGO_SECRET_KEY=$(python -c 'from django.core.management.utils import get_random_secret_key; print(get_random_secret_key())')
export DJANGO_SECRET_KEY

# These names must be replaced by the R0 settings before Django opens any files.
export DJANGO_SQLITE_PATH="$BMY_R0_STATE_ROOT/incorrect.sqlite3"
export DJANGO_MEDIA_ROOT="$BMY_R0_STATE_ROOT/incorrect-media"
export DJANGO_LOGS_ROOT="$BMY_R0_STATE_ROOT/incorrect-logs"
export CELERY_BROKER_URL=redis://isolation.invalid:6379/0
export CELERY_RESULT_BACKEND=redis://isolation.invalid:6379/0

python -m django verify_r0_state --allow-empty
python -m django migrate --noinput --verbosity 0
python -m django ensure_learning_example
python -m django verify_r0_state --restore-check
python -m django makemigrations --check --dry-run

python - <<'PY'
from pathlib import Path
import os

import django
from django.conf import settings

django.setup()
from simulator.models import Scenario

root = Path(os.environ["BMY_R0_STATE_ROOT"]).resolve()
assert Path(settings.DATABASES["default"]["NAME"]) == root / "db.sqlite3"
assert settings.MEDIA_ROOT == root / "media"
assert settings.LOGS_DIR == root / "logs"
assert settings.EMAIL_FILE_PATH == root / "mail"
assert settings.CELERY_BROKER_URL == "memory://"
assert settings.CELERY_RESULT_BACKEND == "cache+memory://"
assert not settings.DEBUG and not settings.ACCOUNT_EMAIL_TASKS_ENABLED
assert Scenario.objects.filter(active=True).count() == 1
assert not any(root.glob("incorrect*"))
print("R0_RUNTIME_ISOLATION=PASS")
PY
