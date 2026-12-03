"""Django settings for mmportal project."""

from __future__ import annotations

import os
import sys
from pathlib import Path
from django.core.exceptions import ImproperlyConfigured
from django.contrib.messages import constants as django_messages

# Build paths inside the project like this: BASE_DIR / "subdir".
BASE_DIR = Path(__file__).resolve().parent.parent
LOGS_DIR = Path(os.environ.get("DJANGO_LOGS_ROOT", str(BASE_DIR / "logs")))
LOGS_DIR.mkdir(parents=True, exist_ok=True)

# SECURITY WARNING: don't run with debug turned on in production!
DEBUG = os.environ.get("DJANGO_DEBUG", "1") == "1"

# SECURITY WARNING: keep the secret key used in production secret!
# In production (DEBUG=False), SECRET_KEY MUST be set via DJANGO_SECRET_KEY environment variable
# In development (DEBUG=True), a default key is provided for convenience
SECRET_KEY = os.environ.get("DJANGO_SECRET_KEY")

if not DEBUG:  # Production mode - strict validation
    if not SECRET_KEY:
        raise ImproperlyConfigured(
            "DJANGO_SECRET_KEY environment variable is required in production. "
            "Generate a secure key with: "
            "python -c 'from django.core.management.utils import get_random_secret_key; print(get_random_secret_key())'"
        )
    
    if "insecure" in SECRET_KEY.lower() or SECRET_KEY in (
        "your-secret-key-here-change-me-in-production",
        "django-insecure-please-change-me",
        "change-me",
        "changeme",
        "dev-key-not-for-production",
    ):
        raise ImproperlyConfigured(
            "DJANGO_SECRET_KEY contains an insecure or default value. "
            "Please set a strong, random secret key in your environment. "
            "Generate one with: "
            "python -c 'from django.core.management.utils import get_random_secret_key; print(get_random_secret_key())'"
        )
else:  # Development mode - allow default for convenience
    if not SECRET_KEY:
        SECRET_KEY = "dev-key-not-for-production"
        print("⚠️  Using default SECRET_KEY for development. Set DJANGO_SECRET_KEY in production!")

def _parse_csv_env(*names: str) -> list[str]:
    values: list[str] = []
    for name in names:
        raw_value = os.environ.get(name, "")
        if not raw_value:
            continue
        for item in raw_value.split(","):
            cleaned = item.strip()
            if cleaned and cleaned not in values:
                values.append(cleaned)
    return values


def _build_allowed_hosts() -> list[str]:
    allowed_hosts = _parse_csv_env("DJANGO_ALLOWED_HOSTS", "ALLOWED_HOSTS")
    for host in ("localhost", "127.0.0.1"):
        if host not in allowed_hosts:
            allowed_hosts.append(host)
    if DEBUG and "testserver" not in allowed_hosts:
        allowed_hosts.append("testserver")
    return allowed_hosts


def _build_csrf_trusted_origins() -> list[str]:
    return _parse_csv_env("DJANGO_CSRF_TRUSTED_ORIGINS", "CSRF_TRUSTED_ORIGINS")


ALLOWED_HOSTS: list[str] = _build_allowed_hosts()

CSRF_TRUSTED_ORIGINS = _build_csrf_trusted_origins()

PREDLAB_V2 = os.environ.get("PREDLAB_V2", "0") == "1"


# Application definition

INSTALLED_APPS = [
    "django.contrib.admin",
    "django.contrib.auth",
    "django.contrib.contenttypes",
    "django.contrib.sessions",
    "django.contrib.messages",
    "django.contrib.staticfiles",
    "django_filters",
    "clinic",
    "chemtools",
    "simulator",
    "twin_engine",
    "docs_viewer",
    "rest_framework",
    "accounts",
]

MIDDLEWARE = [
    "django.middleware.security.SecurityMiddleware",
    "django.contrib.sessions.middleware.SessionMiddleware",
    "django.middleware.common.CommonMiddleware",
    "django.middleware.csrf.CsrfViewMiddleware",
    "django.contrib.auth.middleware.AuthenticationMiddleware",
    "accounts.middleware.ProductAccessMiddleware",
    "mmportal.middleware.EmbedDebugMiddleware",
    "mmportal.middleware.ActivityLoggingMiddleware",
    "django.contrib.messages.middleware.MessageMiddleware",
    "django.middleware.clickjacking.XFrameOptionsMiddleware",
]

# The Clinic embeds locally-generated Plotly HTML reports (e.g., /media/sim_plots/*.html)
# inside iframes on same-origin pages.
X_FRAME_OPTIONS = "SAMEORIGIN"

ROOT_URLCONF = "mmportal.urls"

TEMPLATES = [
    {
        "BACKEND": "django.template.backends.django.DjangoTemplates",
        "DIRS": [BASE_DIR / "templates"],
        "APP_DIRS": True,
        "OPTIONS": {
            "context_processors": [
                "django.template.context_processors.debug",
                "django.template.context_processors.request",
                "django.contrib.auth.context_processors.auth",
                "django.contrib.messages.context_processors.messages",
                "mmportal.context_processors.governance",
            ],
        },
    },
]

WSGI_APPLICATION = "mmportal.wsgi.application"


# Database
# https://docs.djangoproject.com/en/5.0/ref/settings/#databases

_sqlite_path = os.environ.get("DJANGO_SQLITE_PATH")
if _sqlite_path:
    sqlite_name = Path(_sqlite_path)
else:
    sqlite_name = BASE_DIR / "db.sqlite3"

sqlite_name.parent.mkdir(parents=True, exist_ok=True)

DATABASES = {
    "default": {
        "ENGINE": "django.db.backends.sqlite3",
        "NAME": sqlite_name,
    }
}


# Password validation
# https://docs.djangoproject.com/en/5.0/ref/settings/#auth-password-validators

AUTH_PASSWORD_VALIDATORS = [
    {
        "NAME": "django.contrib.auth.password_validation.UserAttributeSimilarityValidator",
    },
    {
        "NAME": "django.contrib.auth.password_validation.MinimumLengthValidator",
    },
    {
        "NAME": "django.contrib.auth.password_validation.CommonPasswordValidator",
    },
    {
        "NAME": "django.contrib.auth.password_validation.NumericPasswordValidator",
    },
]


# Internationalization
# https://docs.djangoproject.com/en/5.0/topics/i18n/

LANGUAGE_CODE = "en-us"

TIME_ZONE = "UTC"

USE_I18N = True

USE_TZ = True


# Static files (CSS, JavaScript, Images)
# https://docs.djangoproject.com/en/5.0/howto/static-files/

STATIC_URL = "/static/"
STATIC_ROOT = BASE_DIR / "staticfiles"

STATICFILES_DIRS: list[Path | tuple[str, Path]] = [BASE_DIR / "mmportal" / "static"]
STATICFILES_DIRS += [
    ("docs_images", BASE_DIR / "docs" / "assets" / "images"),
    ("docs_js", BASE_DIR / "docs" / "assets" / "javascripts"),
]

MEDIA_URL = "/media/"
_media_root = os.environ.get("DJANGO_MEDIA_ROOT")
MEDIA_ROOT = Path(_media_root) if _media_root else (BASE_DIR / "media")

LOGIN_URL = "/accounts/login/"
LOGIN_REDIRECT_URL = "/sim/getting-started/"
AUTHENTICATION_BACKENDS = ["django.contrib.auth.backends.ModelBackend", "accounts.backends.VerifiedEmailBackend"]
PUBLIC_BASE_URL = os.environ.get("PUBLIC_BASE_URL", "")
PLATFORM_OWNER_EMAIL = os.environ.get("PLATFORM_OWNER_EMAIL", "")
PLATFORM_OWNER_USERNAME = os.environ.get("PLATFORM_OWNER_USERNAME", "")
PLATFORM_OWNER_DISPLAY_NAME = os.environ.get("PLATFORM_OWNER_DISPLAY_NAME", "")
ACCOUNT_TOKEN_ENCRYPTION_KEY = os.environ.get("ACCOUNT_TOKEN_ENCRYPTION_KEY", "")
ACCOUNT_EMAIL_GLOBAL_HOURLY = int(os.environ.get("ACCOUNT_EMAIL_GLOBAL_HOURLY", "100"))
ACCOUNT_EMAIL_IDENTITY_HOURLY = int(os.environ.get("ACCOUNT_EMAIL_IDENTITY_HOURLY", "10"))
ACCOUNT_EMAIL_TASKS_ENABLED = os.environ.get("ACCOUNT_EMAIL_TASKS_ENABLED", "1") == "1"
ACCOUNT_EMAIL_LANGUAGE = os.environ.get("ACCOUNT_EMAIL_LANGUAGE", "en")
CELERY_BROKER_CONNECTION_TIMEOUT = 3
EMAIL_BACKEND = os.environ.get("EMAIL_BACKEND", "django.core.mail.backends.smtp.EmailBackend")
EMAIL_HOST = os.environ.get("EMAIL_HOST", "")
EMAIL_PORT = int(os.environ.get("EMAIL_PORT", "587"))
EMAIL_HOST_USER = os.environ.get("EMAIL_HOST_USER", "")
EMAIL_HOST_PASSWORD = os.environ.get("EMAIL_HOST_PASSWORD", "")
EMAIL_USE_TLS = os.environ.get("EMAIL_USE_TLS", "1") == "1"
EMAIL_USE_SSL = os.environ.get("EMAIL_USE_SSL", "0") == "1"
EMAIL_TIMEOUT = 10
DEFAULT_FROM_EMAIL = os.environ.get("DEFAULT_FROM_EMAIL", "")

DEFAULT_AUTO_FIELD = "django.db.models.BigAutoField"

LOGGING = {
    "version": 1,
    "disable_existing_loggers": False,
    "formatters": {
        "activity": {
            "format": "%(asctime)s [%(levelname)s] %(message)s",
        },
        "verbose": {
            "format": "{levelname} {asctime} {module} {message}",
            "style": "{",
        },
        "simple": {
            "format": "{levelname} {message}",
            "style": "{",
        },
    },
    "handlers": {
        "activity_file": {
            "level": "INFO",
            "class": "logging.FileHandler",
            "filename": str(LOGS_DIR / "activity.log"),
            "formatter": "activity",
        },
        "embed_debug_file": {
            "level": "INFO",
            "class": "logging.FileHandler",
            "filename": str(LOGS_DIR / "embed_debug.log"),
            "formatter": "activity",
        },
        "console": {
            "class": "logging.StreamHandler",
            "formatter": "verbose",
        },
        "file": {
            "class": "logging.FileHandler",
            "filename": os.path.join(BASE_DIR, "logs", "django.log"),
            "formatter": "verbose",
        },
        "celery_file": {
            "class": "logging.FileHandler",
            "filename": os.path.join(BASE_DIR, "logs", "celery_tasks.log"),
            "formatter": "verbose",
        },
    },
    "loggers": {
        "activity": {
            "handlers": ["activity_file"],
            "level": "INFO",
            "propagate": False,
        },
        "embed_debug": {
            "handlers": ["embed_debug_file"],
            "level": "INFO",
            "propagate": False,
        },
        "ux.education": {
            "handlers": ["activity_file"],
            "level": "INFO",
            "propagate": False,
        },
        "django": {
            "handlers": ["console", "file"],
            "level": "INFO",
        },
        "chemtools.tasks": {
            "handlers": ["console", "celery_file"],
            "level": "INFO",
            "propagate": False,
        },
        "celery": {
            "handlers": ["console", "celery_file"],
            "level": "INFO",
            "propagate": False,
        },
    },
}

MESSAGE_STORAGE = "django.contrib.messages.storage.session.SessionStorage"
MESSAGE_TAGS = {
    django_messages.ERROR: "danger",
}

REST_FRAMEWORK = {
    "DEFAULT_PERMISSION_CLASSES": [
        "rest_framework.permissions.IsAuthenticated",
        "accounts.permissions.ExistingDataAccess",
    ],
    "DEFAULT_AUTHENTICATION_CLASSES": [
        "rest_framework.authentication.SessionAuthentication",
        "rest_framework.authentication.BasicAuthentication",
    ],
}

# -------------------------------------------------------------------
# Production security (opt-in via environment)
# -------------------------------------------------------------------

SECURE_PROXY_SSL_HEADER = None
if os.environ.get("DJANGO_SECURE_PROXY_SSL_HEADER", "0") == "1":
    SECURE_PROXY_SSL_HEADER = ("HTTP_X_FORWARDED_PROTO", "https")

SECURE_SSL_REDIRECT = os.environ.get("DJANGO_SECURE_SSL_REDIRECT", "0") == "1"
SECURE_REDIRECT_EXEMPT = [r"^healthz/$"]
SECURE_HSTS_SECONDS = int(os.environ.get("DJANGO_SECURE_HSTS_SECONDS", "0"))
SECURE_HSTS_INCLUDE_SUBDOMAINS = os.environ.get("DJANGO_SECURE_HSTS_INCLUDE_SUBDOMAINS", "0") == "1"
SECURE_HSTS_PRELOAD = os.environ.get("DJANGO_SECURE_HSTS_PRELOAD", "0") == "1"
SESSION_COOKIE_SECURE = os.environ.get("DJANGO_SESSION_COOKIE_SECURE", "0") == "1"
CSRF_COOKIE_SECURE = os.environ.get("DJANGO_CSRF_COOKIE_SECURE", "0") == "1"

CELERY_BROKER_URL = os.environ.get("CELERY_BROKER_URL", "redis://localhost:6379/0")
CELERY_RESULT_BACKEND = os.environ.get("CELERY_RESULT_BACKEND", CELERY_BROKER_URL)

# For development: run tasks synchronously without Redis/Celery worker
# Set CELERY_TASK_ALWAYS_EAGER=1 in environment or uncomment below:
# CELERY_TASK_ALWAYS_EAGER = True
# CELERY_TASK_EAGER_PROPAGATES = True

