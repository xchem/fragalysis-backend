from pathlib import Path

from django.core.management.base import BaseCommand, CommandError

from viewer.models import Target
from viewer.target_transfer import (
    TargetTransferError,
    default_archive_name,
    export_target,
)


class Command(BaseCommand):
    help = (
        "Export a target (database rows and media files) to a tarball that"
        " import_target restores on another stack"
    )

    def add_arguments(self, parser):
        parser.add_argument(
            "target_id",
            nargs="?",
            type=int,
            help="Target's id. Or name it with --target and --project",
        )
        parser.add_argument("--target", help="Target's title (not display name!)")
        parser.add_argument("--project", help="Title of the target's project")
        parser.add_argument(
            "--output",
            help="Tarball to write. Default: <target>_<project>_<date>.tar.gz"
            " in the current directory",
        )

    def handle(self, *args, **kwargs):
        del args
        target_id, title, project = (
            kwargs["target_id"],
            kwargs["target"],
            kwargs["project"],
        )
        if target_id is not None:
            if title or project:
                raise CommandError("Give a target id, or --target and --project")
            target = Target.objects.filter(pk=target_id).first()
            if target is None:
                raise CommandError(f"No target with id {target_id}")
        else:
            if not (title and project):
                raise CommandError("Give a target id, or --target and --project")
            target = Target.objects.filter(title=title, project__title=project).first()
            if target is None:
                raise CommandError(f"No target {title} in project {project}")

        output = kwargs["output"]
        if not output:
            output = default_archive_name(target)
        output = Path(output).resolve()
        if output.exists():
            raise CommandError(f"{output} already exists")

        try:
            result = export_target(target, output)
        except TargetTransferError as exc:
            raise CommandError(str(exc)) from exc

        for warning in result.warnings:
            self.stdout.write(self.style.WARNING(warning))
        for label, count in result.row_counts.items():
            self.stdout.write(f"  {label}: {count}")
        self.stdout.write(
            self.style.SUCCESS(
                f"Wrote {result.path} ({sum(result.row_counts.values())} rows,"
                f" {result.file_count} files)"
            )
        )
