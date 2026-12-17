from pathlib import Path

from django.core.management.base import BaseCommand, CommandError

from api.utils import deployment_mode_is_production
from viewer.target_transfer import TargetTransferError, import_target


class Command(BaseCommand):
    help = (
        "Restore a target from a tarball written by export_target. Meant for"
        " developer stacks; refused in production"
    )

    def add_arguments(self, parser):
        parser.add_argument("archive", help="Tarball written by export_target")
        parser.add_argument(
            "--replace",
            action="store_true",
            help="Delete this stack's target of the same title and project first",
        )
        parser.add_argument(
            "--skip-migration-check",
            action="store_true",
            help="Restore even if this database lacks migrations the source had"
            " applied (rows may lose data)",
        )

    def handle(self, *args, **kwargs):
        del args
        if deployment_mode_is_production():
            raise CommandError("import_target is not allowed in production")
        archive = Path(kwargs["archive"])
        if not archive.is_file():
            raise CommandError(f"{archive} is not a file")

        try:
            result = import_target(
                archive,
                replace=kwargs["replace"],
                skip_migration_check=kwargs["skip_migration_check"],
            )
        except TargetTransferError as exc:
            raise CommandError(str(exc)) from exc

        for warning in result.warnings:
            self.stdout.write(self.style.WARNING(warning))
        for label, count in sorted(result.created.items()):
            matched = result.matched.get(label)
            suffix = f" (+{matched} matched existing)" if matched else ""
            self.stdout.write(f"  {label}: {count} created{suffix}")
        for label, count in sorted(result.matched.items()):
            if label not in result.created:
                self.stdout.write(f"  {label}: {count} matched existing")
        self.stdout.write(
            self.style.SUCCESS(
                f"Restored target {result.target.title} as pk={result.target.pk}"
                f" ({result.files_written} files written)"
            )
        )
