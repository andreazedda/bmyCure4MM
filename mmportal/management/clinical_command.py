from django.conf import settings
from django.core.management.base import BaseCommand, CommandError


class ClinicalCommand(BaseCommand):
    """Keep case operations unavailable in the dedicated synthetic runtime."""

    def execute(self, *args, **options):
        if getattr(settings, "SYNTHETIC_RESEARCH_ONLY", False):
            raise CommandError("Clinical operations are unavailable in the synthetic runtime.")
        return super().execute(*args, **options)
