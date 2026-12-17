"""Whole-target archives built for download (the /api/target_export/ endpoint).

A TargetExport record tracks one archive: the view creates it and starts
task_export_target, which runs viewer.target_transfer.export_target into
MEDIA_ROOT/target_exports/<uid>/. The cleanup scheduler (start_download_cleanup)
calls expire_target_exports() to remove old archives and give up on lost tasks.

Like viewer.target_transfer this module has no HTTP code: the caller authorises.
"""

import logging
import shutil
from datetime import datetime, timedelta, timezone

from django.conf import settings
from django.contrib.auth.models import User
from django.db import transaction

from viewer.models import Target, TargetExport
from viewer.target_transfer import (
    TargetTransferError,
    default_archive_name,
    export_target,
)

logger = logging.getLogger(__name__)


class ExportCapacityError(Exception):
    """As many exports as the stack allows are already building."""


def _building():
    return TargetExport.objects.filter(
        finished__isnull=True, error__isnull=True, expired__isnull=True
    )


def start_target_export(target: Target, user: User | None) -> tuple[TargetExport, bool]:
    """Start an export of ``target``, or return the one already building.

    Returns the record and whether a new task was started. Raises
    ExportCapacityError when TARGET_EXPORT_MAX_CONCURRENT exports are building.
    """
    # Imported here: viewer.tasks imports half the code base.
    from viewer.tasks import (  # pylint: disable=import-outside-toplevel
        task_export_target,
    )

    with transaction.atomic():
        # Locking the target makes concurrent requests for it queue here, so
        # they find each other's record instead of building twice.
        Target.objects.select_for_update().filter(pk=target.pk).first()
        building = _building().filter(target=target).order_by("created").first()
        if building is not None:
            return building, False
        if _building().count() >= settings.TARGET_EXPORT_MAX_CONCURRENT:
            raise ExportCapacityError(
                f"{settings.TARGET_EXPORT_MAX_CONCURRENT} target exports"
                " are already being built"
            )
        export = TargetExport.objects.create(
            target=target,
            target_title=target.title,
            project_title=target.project.title,
            user=user if user is not None and user.is_authenticated else None,
        )

    # Started after the commit, so the task always finds the record.
    task_export_target.delay(export.pk)
    export.refresh_from_db()
    logger.info(
        "Target export %s of %s started (user=%s)",
        export.uid,
        export.target_title,
        user,
    )
    return export, True


def build_target_export(export_id: int, task_id: str | None = None) -> None:
    """The task's body: write the archive and record the outcome."""
    export = TargetExport.objects.select_related("target__project").get(pk=export_id)
    if task_id:
        TargetExport.objects.filter(pk=export.pk).update(task_id=task_id)
    if export.status != TargetExport.BUILDING:
        logger.warning(
            "Target export %s is %s, not building", export.uid, export.status
        )
        return

    directory = export.directory()
    try:
        if export.target is None:
            raise TargetTransferError("The target was deleted")
        directory.mkdir(parents=True, exist_ok=False)
        result = export_target(
            export.target, directory / default_archive_name(export.target)
        )
    except Exception as exc:  # pylint: disable=broad-exception-caught
        if isinstance(exc, TargetTransferError):
            error = str(exc)
            logger.warning("Target export %s failed: %s", export.uid, error)
        else:
            error = f"The export failed unexpectedly ({type(exc).__name__})"
            logger.exception("Target export %s failed", export.uid)
        shutil.rmtree(directory, ignore_errors=True)
        TargetExport.objects.filter(pk=export.pk).update(error=error)
        return

    # A record the cleanup gave up on (its task took too long) keeps its error,
    # and the archive that turned up after all is removed.
    updated = (
        _building()
        .filter(pk=export.pk)
        .update(
            finished=datetime.now(timezone.utc),
            file_name=result.path.name,
            file_size=result.path.stat().st_size,
            warnings=result.warnings,
        )
    )
    if not updated:
        logger.warning("Target export %s finished after it was given up", export.uid)
        shutil.rmtree(directory, ignore_errors=True)
        return
    logger.info(
        "Target export %s of %s finished: %s (%d bytes)",
        export.uid,
        export.target_title,
        result.path.name,
        result.path.stat().st_size,
    )


def expire_target_exports() -> None:
    """Remove archives older than TARGET_EXPORT_KEEP_H, and give up on exports
    still building after TARGET_EXPORT_MAX_RUNTIME_M (their worker died).
    """
    now = datetime.now(timezone.utc)

    lost = _building().filter(
        created__lt=now - timedelta(minutes=settings.TARGET_EXPORT_MAX_RUNTIME_M)
    )
    for export in lost:
        reason = (
            "The export task did not finish within"
            f" {settings.TARGET_EXPORT_MAX_RUNTIME_M} minutes and was given up"
        )
        if _building().filter(pk=export.pk).update(error=reason, expired=now):
            logger.warning("Target export %s: %s", export.uid, reason)
            shutil.rmtree(export.directory(), ignore_errors=True)

    old = TargetExport.objects.filter(
        finished__lt=now - timedelta(hours=settings.TARGET_EXPORT_KEEP_H),
        expired__isnull=True,
    )
    for export in old:
        shutil.rmtree(export.directory(), ignore_errors=True)
        TargetExport.objects.filter(pk=export.pk).update(expired=now)
        logger.info("Target export %s expired and removed", export.uid)
