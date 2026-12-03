"""Dedicated synthetic runtime. Start it with a new, private state volume."""

import os
from copy import deepcopy
from pathlib import Path

from django.core.exceptions import ImproperlyConfigured

state_root_env = os.environ.get("BMY_R0_STATE_ROOT")
if not state_root_env or not Path(state_root_env).is_absolute():
    raise ImproperlyConfigured("BMY_R0_STATE_ROOT must identify an absolute path on a dedicated volume.")

state_root = Path(state_root_env).resolve()
source_root = Path(__file__).resolve().parent.parent
if (
    state_root == Path("/")
    or state_root.is_relative_to(source_root)
    or source_root.is_relative_to(state_root)
):
    raise ImproperlyConfigured("R0 state must be separate from the source checkout.")

for setting, relative in {
    "DJANGO_SQLITE_PATH": "db.sqlite3",
    "DJANGO_MEDIA_ROOT": "media",
    "DJANGO_LOGS_ROOT": "logs",
}.items():
    location = state_root / relative
    if location.resolve() != location:
        raise ImproperlyConfigured("R0 state paths cannot be symlinks.")
    os.environ[setting] = str(location)

os.environ["DJANGO_DEBUG"] = "0"

from .settings import *  # noqa: E402,F403
from .settings import LOGGING as BASE_LOGGING  # noqa: E402

SYNTHETIC_RESEARCH_ONLY = True
SYNTHETIC_RESEARCH_PAUSED = os.environ.get("BMY_R0_PAUSE_RESEARCH", "0") == "1"
PREDLAB_V2 = False
DATA_UPLOAD_MAX_MEMORY_SIZE = 16384
SYNTHETIC_SOLVER_TIMEOUT_SECONDS = 30

# Each web process has its own cache, and no tasks can reach another deployment.
CACHES = {"default": {"BACKEND": "django.core.cache.backends.locmem.LocMemCache", "LOCATION": "bmy-r0"}}
CELERY_BROKER_URL = "memory://"
CELERY_RESULT_BACKEND = "cache+memory://"
ACCOUNT_EMAIL_TASKS_ENABLED = False
EMAIL_BACKEND = "django.core.mail.backends.filebased.EmailBackend"
EMAIL_FILE_PATH = state_root / "mail"
if EMAIL_FILE_PATH.resolve() != EMAIL_FILE_PATH:
    raise ImproperlyConfigured("R0 mail must stay in the dedicated state volume.")

# ActivityLoggingMiddleware records route names and status without URL parameters.
LOGGING = deepcopy(BASE_LOGGING)
LOGGING["handlers"]["r0_no_request_targets"] = {"class": "logging.NullHandler"}
for logger_name in ("django.request", "django.security", "django.server"):
    LOGGING["loggers"][logger_name] = {"handlers": ["r0_no_request_targets"], "propagate": False}
