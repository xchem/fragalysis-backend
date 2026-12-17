"""Fully delete a Target from the database and the media directory.

This is the reusable core of the target-deletion feature. It is deliberately
free of any HTTP/request concerns so it can be called from a view, a future
management command, or anywhere else in the code. The *caller* is responsible
for authorization (project membership) and for the deployment-mode guard - this
function simply does the deletion once those checks have passed.
"""

import logging
import shutil
from pathlib import Path
from typing import Any

from django.conf import settings
from django.db import transaction
from django.db.models import Count, Q
from django.db.models.deletion import ProtectedError

from viewer.media_cleanup import computed_set_file_names, media_subdir
from viewer.media_watcher import deletions_expected
from viewer.models import (
    CanonSite,
    CanonSiteConf,
    Pose,
    QuatAssembly,
    SiteObservation,
    Target,
    Xtalform,
    XtalformSite,
)

logger = logging.getLogger(__name__)


def _computed_set_media_files(target: Target) -> list[Path]:
    """Collect the absolute paths of every computed-set file belonging to this
    target. These live under ``media/computed_set_data/`` which is shared across
    targets, so they must be removed individually - never by nuking the dir.

    Resolution is delegated to :func:`viewer.media_cleanup.computed_set_file_names`
    so that this deleter and the ``cleanup_media`` command can never disagree
    about what points at a file - anything missed here becomes debris there.
    The three storage flavours involved (absolute, ``computed_set_data/``-prefixed
    and bare basename) are documented in that module.

    Must be called *before* the database rows are deleted.
    """
    computed_set_dir = media_subdir(settings.COMPUTED_SET_MEDIA_DIRECTORY)
    names = computed_set_file_names(
        target.computedset_set.all(),
        SiteObservation.objects.filter(computed_set__target=target),
    )
    return [computed_set_dir.joinpath(name) for name in sorted(names)]


def _target_loader_media_dir(target: Target) -> Path | None:
    """The target-loader subdirectory for this target (deleted in its entirety),
    or ``None`` if the target has no ``zip_archive`` set.

    ``zip_archive`` stores the subdirectory name (e.g. ``Mpro_lb32627-66``) under
    ``media/target_loader_data/`` - see ``viewer/target_loader.py``.
    """
    subdir = str(target.zip_archive) if target.zip_archive else ""
    # Guard against a blank value so we never rmtree the parent directory.
    if not subdir.strip():
        return None
    return (
        Path(settings.MEDIA_ROOT)
        .joinpath(settings.TARGET_LOADER_MEDIA_DIRECTORY)
        .joinpath(subdir)
    )


# Rows that belong to a target but that no cascade from it reaches: crystal forms
# and quat assemblies hang off the experiments only by forward FKs, and a canon site
# only cascades from its reference conformer site. Each is swept in this order once
# the target's own rows are gone, and only if nothing still refers to it (the
# reverse relations named here), so a row another target shares is never touched.
# Each sweep can empty the next one up.
_SCOPED_SWEEPS: tuple[tuple[Any, tuple[str, ...]], ...] = (
    (Pose, ("site_observations",)),
    (CanonSiteConf, ("siteobservation",)),
    (XtalformSite, ("siteobservation",)),
    (CanonSite, ("canonsiteconf", "xtalformsite", "pose")),
    (Xtalform, ("experiment", "xtalformsite")),
    (QuatAssembly, ("xtalformquatassembly",)),
)


def _target_scoped_pks(target: Target) -> dict:
    """The target's crystal forms, assemblies and site rows, by model.

    Scoping goes through the target's experiments (``filter_manager.by_target``),
    so this must run before they are deleted.
    """
    return {
        model: set(model.filter_manager.by_target(target).values_list("pk", flat=True))
        for model, _ in _SCOPED_SWEEPS
    }


def _sweep_scoped(scoped: dict) -> None:
    """Delete the scoped rows the target's deletion left unreferenced."""
    for model, probes in _SCOPED_SWEEPS:
        if not scoped[model]:
            continue
        qs = model.objects.filter(pk__in=scoped[model])
        condition = Q()
        for i, probe in enumerate(probes):
            qs = qs.annotate(**{f"n{i}": Count(probe)})
            condition &= Q(**{f"n{i}": 0})
        doomed = list(qs.filter(condition).values_list("pk", flat=True))
        kept = len(scoped[model]) - len(doomed)
        if kept:
            logger.warning(
                "Kept %d %s row(s) still referenced from outside the target",
                kept,
                model.__name__,
            )
        model.objects.filter(pk__in=doomed).delete()


def delete_target(target: Target) -> None:
    """Fully delete a Target: its database graph and its media files.

    Removes the data loaded through the target loader and through the computed-set
    upload, for this target alone - all other targets are left untouched. The
    caller is responsible for authorization and the deployment-mode check.

    :param target: the Target to delete.
    """
    target_pk = target.pk
    target_title = target.title
    logger.info("Deleting target pk=%s title=%s", target_pk, target_title)

    # Every file removed below is one the caller asked for, so keep it out of
    # the media deletion watcher's log - a whole target can be thousands of files.
    with deletions_expected(f"delete_target {target_title} (pk={target_pk})"):
        # Collect media paths up front, while the DB rows still exist. Files are only
        # removed *after* the database transaction commits, so a DB failure can't
        # leave us with deleted files but live rows.
        computed_set_files = _computed_set_media_files(target)
        target_loader_dir = _target_loader_media_dir(target)
        scoped = _target_scoped_pks(target)

        with transaction.atomic():
            try:
                target.delete()
            except ProtectedError:
                # A relation we don't yet handle is still protecting the target.
                # Surface which objects blocked it so the missing relation can be
                # added here, rather than failing opaquely.
                logger.exception(
                    "ProtectedError deleting target pk=%s title=%s",
                    target_pk,
                    target_title,
                )
                raise
            _sweep_scoped(scoped)

        # DB rows are gone - now remove the media files.
        if target_loader_dir is not None:
            logger.info("Removing target loader directory %s", target_loader_dir)
            shutil.rmtree(target_loader_dir, ignore_errors=True)

        for file_path in computed_set_files:
            try:
                if file_path.is_file():
                    file_path.unlink()
            except OSError:
                # A missing or unremovable computed-set file shouldn't fail the whole
                # deletion - the DB rows are already gone.
                logger.warning("Could not remove computed set file %s", file_path)

    logger.info("Deleted target pk=%s title=%s", target_pk, target_title)
