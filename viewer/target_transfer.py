"""Copy a whole target between stacks: export it to a tarball, restore it elsewhere.

The point is to reproduce a scientist's problem on a developer stack instead of in
production. :func:`export_target` writes one ``.tar.gz`` holding every database
row of the target plus the media files those rows point at, and
:func:`import_target` restores it into another stack whose database already holds
other data.

Like ``viewer.target_delete`` this module knows nothing about HTTP or the CLI: the
caller does authorization.

What belongs to a target
------------------------
Rows are put in one of three groups:

*owned*
    Every row reached from the Target by following ``on_delete=CASCADE`` relations
    backwards - exactly what deleting the target removes - minus
    :data:`EXCLUDED_MODELS`. Restored as new rows with new primary keys.
*scoped*
    Rows that belong to the target but that no cascade from it reaches: crystal
    forms, quat assemblies and the canon-site rows, scoped to the target through
    its experiments by their ``filter_manager.by_target()``. Exported with the
    owned rows and restored as new rows like them; ``delete_target`` removes them
    too. An owned row pointing at such a row outside the target pulls that row in.
*matched*
    Shared rows the target refers to: projects, users, lookup tables, compounds and
    their identifiers. Restore looks them up by the natural key in
    :data:`MATCH_KEYS`, and creates only those the destination lacks. Users are
    exported by username only and created as inactive placeholders.

An owned row pointing at an owned-model row outside the target (another target's
observation, say) is a dangling reference: export sets a nullable field to null,
or drops the row when the field isn't nullable, and records a warning either way.
A relation to any other model is a programming error and fails the export, so a
new relation cannot be dropped silently.

Archive layout
--------------
::

    manifest.json                   what is inside, and the source's migrations
    data/<app_label>.<model>.json   Django's JSON serialization, one file per model
    media/<path under MEDIA_ROOT>   the files, with their MEDIA_ROOT-relative paths
"""

# This module works on Django model metadata (_meta, _base_manager) throughout.
# pylint: disable=protected-access

import datetime as dt
import hashlib
import io
import json
import logging
import os
import platform
import re
import shutil
import tarfile
from collections import defaultdict
from contextlib import contextmanager
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath
from typing import Any

from django.apps import apps
from django.conf import settings
from django.core import serializers
from django.core.serializers.json import DjangoJSONEncoder
from django.db import connection, models, transaction
from django.db.migrations.recorder import MigrationRecorder

from viewer.cache import clear_all_view_caches
from viewer.media_cleanup import (
    _COMPUTED_SET_FIELDS,
    _EMPTY_VALUES,
    computed_set_file_names,
    is_within,
)
from viewer.media_watcher import deletions_expected
from viewer.models import ComputedSet, SiteObservation, Target
from viewer.target_delete import (
    _computed_set_media_files,
    _target_loader_media_dir,
    delete_target,
)

logger = logging.getLogger(__name__)

FORMAT_VERSION = 1
MANIFEST_NAME = "manifest.json"
DATA_DIR = "data"
MEDIA_DIR = "media"

# Primary keys are fetched and filtered in chunks of this size.
_CHUNK = 2000

# Owned models left out of an archive: download records and Squonk job records
# only mean something on the stack that made them.
EXCLUDED_MODELS = frozenset(
    {
        "viewer.downloadlinks",
        "viewer.jobfiletransfer",
        "viewer.jobrequest",
    }
)

# Columns never exported. smiles_mol is an RDKit ``mol`` column filled by a
# database trigger from ``smiles`` (migration 0128), so restore leaves it to the
# trigger.
EXCLUDED_FIELDS = {
    "viewer.compound": frozenset({"smiles_mol"}),
    "viewer.siteobservation": frozenset({"smiles_mol"}),
}

# Shared models, matched on restore by these fields (FKs are compared after their
# own remapping). A lookup table keyed on its primary key lists that key.
MATCH_KEYS = {
    "auth.user": ("username",),
    "viewer.project": ("title",),
    "viewer.qualitystatustype": ("status",),
    "viewer.refinementstatustype": ("code",),
    "viewer.experimentstatustype": ("status_code",),
    "viewer.compoundidentifiertype": ("name",),
    "viewer.tagcategory": ("category",),
    "viewer.resultvaluedatatype": ("data_type",),
    "viewer.resultvaluemodifier": ("modifier",),
    "viewer.plotdataidentifiertype": ("identifier",),
    "viewer.computedsetsubmitter": ("email", "method"),
    "viewer.compound": ("project", "inchi_key"),
    "viewer.compoundidentifier": ("type", "compound", "name"),
    "hypothesis.vector": ("cmpd_id", "smiles", "type"),
}

# Users carry personal data: only the username leaves the source stack.
_USER_FIELDS = ("username",)

# Target-scoped models: every row their filter_manager.by_target() returns is
# exported, and a row of theirs that an exported row points at is pulled in.
PULL_IN_MODELS = frozenset(
    {
        "viewer.xtalform",
        "viewer.xtalformquatassembly",
        "viewer.quatassembly",
        "viewer.canonsite",
        "viewer.canonsiteconf",
        "viewer.xtalformsite",
    }
)

# Join tables whose rows make the row at the other end owned too: a computed
# observation is linked to its computed set only through
# ComputedSetSiteObservation, so no cascade path reaches it. (join model, FK)
_OWNING_LINKS = (("viewer.computedsetsiteobservation", "site_observation"),)

# Rows that come along with a fetched shared/pulled-in row: (parent model, child
# model, child FK field name). Every identifier of an exported compound, and the
# assembly links of an exported crystal form.
_COMPANIONS = (
    ("viewer.compound", "viewer.compoundidentifier", "compound"),
    ("viewer.xtalform", "viewer.xtalformquatassembly", "xtalform"),
)


class TargetTransferError(Exception):
    """The target can't be exported, or the archive can't be restored here."""


@dataclass
class ExportResult:
    path: Path
    row_counts: dict[str, int]
    file_count: int
    warnings: list[str] = field(default_factory=list)


@dataclass
class ImportResult:
    target: Target
    created: dict[str, int]
    matched: dict[str, int]
    files_written: int
    warnings: list[str] = field(default_factory=list)


# --------------------------------------------------------------------------- #
# Model relations
# --------------------------------------------------------------------------- #


def _label(model) -> str:
    return model._meta.label_lower


def _fk_fields(model) -> list:
    """The concrete forward FK / one-to-one fields of ``model``."""
    return [
        f
        for f in model._meta.concrete_fields
        if f.is_relation and (f.many_to_one or f.one_to_one)
    ]


def _cascade_children(model) -> list:
    """Reverse relations along which deleting ``model`` cascades: (child, fk)."""
    children = []
    for rel in model._meta.get_fields(include_hidden=True):
        if not (rel.auto_created and not rel.concrete):
            continue
        if not (rel.one_to_many or rel.one_to_one):
            continue
        if rel.on_delete is not models.CASCADE:
            continue
        children.append((rel.related_model, rel.field))
    return children


def owned_models() -> set:
    """Every model a Target's cascade reaches, minus the excluded ones."""
    seen = {Target}
    queue = [Target]
    while queue:
        model = queue.pop()
        for child, _ in _cascade_children(model):
            if child in seen or _label(child) in EXCLUDED_MODELS:
                continue
            seen.add(child)
            queue.append(child)
    return seen


def unhandled_relations() -> list[str]:
    """Forward relations from exported models to models with no export policy.

    Export fails on these at run time. A test keeps the list empty, so a new
    relation is noticed when it is added rather than during a real export.
    """
    owned = owned_models()
    handled = {_label(m) for m in owned} | set(MATCH_KEYS) | PULL_IN_MODELS
    exported = owned | {
        apps.get_model(label) for label in set(MATCH_KEYS) | PULL_IN_MODELS
    }
    problems = []
    for model in exported:
        if _label(model) == "auth.user":
            continue
        for fk in _fk_fields(model):
            if _label(fk.related_model) not in handled:
                problems.append(
                    f"{_label(model)}.{fk.name} -> {_label(fk.related_model)}"
                )
    return sorted(problems)


class _GroupedWarnings:
    """Warnings about many rows, reported once per kind with a few examples."""

    def __init__(self):
        self._groups = defaultdict(list)

    def add(self, message: str, example) -> None:
        self._groups[message].append(example)

    def flush(self, warnings: list) -> None:
        for message, examples in self._groups.items():
            shown = ", ".join(str(e) for e in examples[:5])
            more = f" and {len(examples) - 5} more" if len(examples) > 5 else ""
            warnings.append(f"{message} ({len(examples)}: {shown}{more})")
        self._groups.clear()


def _chunks(values, size=_CHUNK):
    values = list(values)
    for start in range(0, len(values), size):
        yield values[start : start + size]


# --------------------------------------------------------------------------- #
# Export
# --------------------------------------------------------------------------- #


def _collect_owned_pks(target: Target) -> dict:
    """``{model: {pk, ...}}`` of every owned row of ``target``.

    Walks the cascade graph breadth-first, the same relations ``target.delete()``
    follows, querying only primary keys.
    """
    pks = defaultdict(set)
    pks[Target].add(target.pk)
    queue = [(Target, {target.pk})]
    while queue:
        while queue:
            model, parent_pks = queue.pop(0)
            for child, fk in _cascade_children(model):
                if _label(child) in EXCLUDED_MODELS:
                    continue
                found = set()
                for chunk in _chunks(parent_pks):
                    found.update(
                        child._base_manager.filter(
                            **{f"{fk.name}__in": chunk}
                        ).values_list("pk", flat=True)
                    )
                fresh = found - pks[child]
                if fresh:
                    pks[child] |= fresh
                    queue.append((child, fresh))

        for link_label, fk_name in _OWNING_LINKS:
            link = apps.get_model(link_label)
            fk = link._meta.get_field(fk_name)
            owner = fk.related_model
            found = set()
            for chunk in _chunks(pks.get(link, ())):
                found.update(
                    link._base_manager.filter(pk__in=chunk).values_list(
                        fk.attname, flat=True
                    )
                )
            fresh = found - pks[owner]
            if fresh:
                pks[owner] |= fresh
                queue.append((owner, fresh))
    return pks


def _fetch(model, pks) -> dict:
    rows = {}
    for chunk in _chunks(pks):
        for obj in model._base_manager.filter(pk__in=chunk):
            rows[obj.pk] = obj
    return rows


def _check_cascade_scope(target: Target, rows: dict) -> None:
    """Refuse an export whose cascade reached into another target.

    Canon sites are only scoped to a target through its experiments, so a canon
    site shared between targets would drag the other target's observations in.
    """
    experiments = rows.get(apps.get_model("viewer", "Experiment"), {})
    uploads = rows.get(apps.get_model("viewer", "ExperimentUpload"), {})
    foreign = [
        exp.code
        for exp in experiments.values()
        if exp.experiment_upload_id not in uploads
    ]
    csets = rows.get(ComputedSet, {})
    foreign += [cs.name for cs in csets.values() if cs.target_id != target.pk]
    if foreign:
        raise TargetTransferError(
            f"Target {target.title} shares rows with another target"
            f" (e.g. {', '.join(sorted(foreign)[:5])}); refusing to export"
        )


def _close_references(rows: dict, owned: set, warnings: list) -> None:
    """Fetch the shared and pulled-in rows that ``rows`` point at, in place.

    Dangling references - to an owned-model row outside the target, or to a row
    that doesn't exist at all - are nulled, or their rows dropped, repeating until
    nothing changes (a dropped row can leave others dangling).
    """
    owned_labels = {_label(m) for m in owned}
    while True:
        # target model -> {pk: [(model, pk, fk) referring to it]}
        wanted: dict[Any, dict[Any, list]] = defaultdict(lambda: defaultdict(list))
        dangling = []  # (model, pk, fk)
        for model, model_rows in rows.items():
            fks = _fk_fields(model)
            for pk, obj in model_rows.items():
                for fk in fks:
                    value = getattr(obj, fk.attname)
                    if value is None:
                        continue
                    target_model = fk.related_model
                    if value in rows.get(target_model, {}):
                        continue
                    label = _label(target_model)
                    if label in MATCH_KEYS or label in PULL_IN_MODELS:
                        wanted[target_model][value].append((model, pk, fk))
                    elif label in owned_labels:
                        dangling.append((model, pk, fk))
                    else:
                        raise TargetTransferError(
                            f"{_label(model)}.{fk.name} points at {label},"
                            " which has no export policy in viewer/target_transfer.py"
                        )

        changed = False
        for target_model, referrers in wanted.items():
            fetched = _fetch(target_model, referrers)
            for missing in referrers.keys() - fetched.keys():
                dangling.extend(referrers[missing])
            if not fetched:
                continue
            rows.setdefault(target_model, {}).update(fetched)
            changed = True
            for parent, child_label, fk_name in _COMPANIONS:
                if _label(target_model) != parent:
                    continue
                child = apps.get_model(child_label)
                child_pks = set()
                for chunk in _chunks(fetched):
                    child_pks.update(
                        child._base_manager.filter(
                            **{f"{fk_name}__in": chunk}
                        ).values_list("pk", flat=True)
                    )
                child_pks -= rows.get(child, {}).keys()
                if child_pks:
                    rows.setdefault(child, {}).update(_fetch(child, child_pks))

        grouped = _GroupedWarnings()
        for model, pk, fk in dangling:
            obj = rows[model].get(pk)
            if obj is None:
                continue
            value = getattr(obj, fk.attname)
            relation = (
                f"{_label(model)}.{fk.name} -> {_label(fk.related_model)}: rows point"
                " outside the target or at a missing row"
            )
            if fk.null:
                setattr(obj, fk.attname, None)
                grouped.add(f"{relation}, exported as null", f"pk {pk}->{value}")
            else:
                del rows[model][pk]
                grouped.add(f"{relation}, rows not exported", f"pk {pk}->{value}")
            changed = True
        grouped.flush(warnings)

        if not changed:
            return


def _media_relative(value: str) -> str | None:
    """``value`` as a path relative to MEDIA_ROOT, or None if it is outside it."""
    pure = PurePosixPath(value)
    if pure.is_absolute():
        root = PurePosixPath(str(Path(settings.MEDIA_ROOT)))
        try:
            pure = pure.relative_to(root)
        except ValueError:
            return None
    if ".." in pure.parts:
        return None
    return str(pure)


def _file_values(obj, model_field) -> list[str]:
    value = getattr(obj, model_field.attname)
    values = value if isinstance(value, (list, tuple)) else [value]
    return [str(v).strip() for v in values if v and str(v).strip() not in _EMPTY_VALUES]


def _is_null_file(obj, model_field) -> bool:
    """True if the FileField holds NULL (not '').

    Read past the descriptor, which turns a raw None into a FieldFile whose name
    is None the first time anything reads the field.
    """
    value = obj.__dict__.get(model_field.attname)
    return value is None or getattr(value, "name", "") is None


def _is_file_field(model_field) -> bool:
    if isinstance(model_field, models.FileField):
        return True
    base = getattr(model_field, "base_field", None)
    return isinstance(base, models.FileField)


def _collect_media(target: Target, rows: dict, warnings: list):
    """The directories and files to archive, as MEDIA_ROOT-relative paths.

    Returns ``(directories, files)``: the target's loader directory, and every
    other file a row points at. Computed-set files are resolved by
    ``computed_set_file_names``, the resolver the deleter and ``cleanup_media`` use.
    """
    media_root = Path(settings.MEDIA_ROOT)
    directories, files = set(), set()

    loader_dir = _target_loader_media_dir(target)
    loader_rel = None
    if loader_dir is not None and loader_dir.is_dir():
        loader_rel = str(loader_dir.relative_to(media_root))
        directories.add(loader_rel)
    elif loader_dir is not None:
        warnings.append(f"Loader directory {loader_dir} does not exist")

    csets = rows.get(ComputedSet, {})
    observations = rows.get(SiteObservation, {})
    names = computed_set_file_names(
        ComputedSet.objects.filter(pk__in=list(csets)),
        SiteObservation.objects.filter(pk__in=list(observations)),
    )
    for name in names:
        rel = f"{settings.COMPUTED_SET_MEDIA_DIRECTORY}/{name}"
        path = media_root / rel
        if path.is_dir():
            directories.add(rel)
        elif path.is_file():
            files.add(rel)
        else:
            warnings.append(f"Missing computed-set file {rel}")

    grouped = _GroupedWarnings()
    computed_set_fields = {
        (_label(model), name) for model, name in _COMPUTED_SET_FIELDS
    }
    for model, model_rows in rows.items():
        file_fields = [
            f
            for f in model._meta.concrete_fields
            if _is_file_field(f)
            and (_label(model), f.name) not in computed_set_fields
            and not (model is Target and f.name == "zip_archive")
        ]
        for obj in model_rows.values():
            for file_field in file_fields:
                for value in _file_values(obj, file_field):
                    media_rel = _media_relative(value)
                    if media_rel is None:
                        grouped.add(
                            f"{_label(model)}.{file_field.name}: path outside"
                            " MEDIA_ROOT, not archived",
                            value,
                        )
                        continue
                    if loader_rel and media_rel.startswith(f"{loader_rel}/"):
                        continue
                    if (media_root / media_rel).is_file():
                        files.add(media_rel)
                    else:
                        grouped.add(
                            f"{_label(model)}.{file_field.name}: missing file",
                            media_rel,
                        )
    grouped.flush(warnings)
    return sorted(directories), sorted(files)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


class _PreciseEncoder(DjangoJSONEncoder):
    """DjangoJSONEncoder without its truncation of times to milliseconds."""

    def default(self, o):
        if isinstance(o, (dt.datetime, dt.time)):
            return o.isoformat()
        return super().default(o)


def _serialize(model, model_rows) -> bytes:
    label = _label(model)
    if label == "auth.user":
        names = list(_USER_FIELDS)
    else:
        skip = EXCLUDED_FIELDS.get(label, frozenset())
        names = [
            f.name
            for f in model._meta.concrete_fields
            if not f.primary_key and f.name not in skip
        ]
    objs = [model_rows[pk] for pk in sorted(model_rows)]
    records = serializers.serialize("python", objs, fields=names)
    # The serializer writes an empty FileField as '', so restore NULLs it holds.
    null_files = [
        f
        for f in model._meta.concrete_fields
        if isinstance(f, models.FileField) and f.null and f.name in names
    ]
    for obj, record in zip(objs, records):
        for f in null_files:
            if _is_null_file(obj, f):
                record["fields"][f.name] = None
    return json.dumps(records, cls=_PreciseEncoder).encode()


def _applied_migrations() -> list[str]:
    recorder = MigrationRecorder(connection)
    return sorted(f"{app}.{name}" for app, name in recorder.applied_migrations())


def _add_bytes(tar: tarfile.TarFile, name: str, payload: bytes) -> None:
    info = tarfile.TarInfo(name)
    info.size = len(payload)
    info.mtime = int(datetime.now(tz=timezone.utc).timestamp())
    tar.addfile(info, io.BytesIO(payload))


def _add_directory(tar, media_root: Path, rel: str, warnings: list) -> int:
    count = 0
    for root, _dirs, names in os.walk(media_root / rel):
        for name in sorted(names):
            path = Path(root) / name
            if not path.is_file():
                warnings.append(f"Skipped {path}: not a regular file")
                continue
            arcname = f"{MEDIA_DIR}/{path.relative_to(media_root).as_posix()}"
            tar.add(path, arcname=arcname, recursive=False)
            count += 1
    return count


def default_archive_name(target: Target) -> str:
    """``<target>_<project>_<date>.tar.gz``, safe as a file name."""
    stem = f"{target.title}_{target.project.title}_{dt.date.today().isoformat()}"
    return re.sub(r"[^A-Za-z0-9._-]", "_", stem) + ".tar.gz"


def export_target(target: Target, out_path: Path | str) -> ExportResult:
    """Write ``target`` (rows and media) to the tarball ``out_path``.

    The archive is written next to ``out_path`` and renamed into place when
    complete, so a failed export leaves no half-written file behind.
    """
    out_path = Path(out_path)
    warnings: list[str] = []
    logger.info("Exporting target pk=%s title=%s", target.pk, target.title)

    owned = owned_models()
    owned_pks = _collect_owned_pks(target)
    for label in sorted(PULL_IN_MODELS):
        model = apps.get_model(label)
        owned_pks[model] |= set(
            model.filter_manager.by_target(target).values_list("pk", flat=True)
        )
    rows = {model: _fetch(model, pks) for model, pks in owned_pks.items()}
    _check_cascade_scope(target, rows)
    _close_references(rows, owned, warnings)
    rows = {model: model_rows for model, model_rows in rows.items() if model_rows}

    directories, files = _collect_media(target, rows, warnings)
    media_root = Path(settings.MEDIA_ROOT)

    data_files = {}
    for model, model_rows in sorted(rows.items(), key=lambda item: _label(item[0])):
        data_files[f"{DATA_DIR}/{_label(model)}.json"] = _serialize(model, model_rows)

    row_counts = {
        _label(m): len(r) for m, r in sorted(rows.items(), key=lambda i: _label(i[0]))
    }
    manifest = {
        "format_version": FORMAT_VERSION,
        "created": datetime.now(tz=timezone.utc).isoformat(),
        "source": platform.node(),
        "media_root": str(media_root),
        "target": {
            "title": target.title,
            "project": target.project.title,
            "zip_archive": str(target.zip_archive or ""),
        },
        "migrations": _applied_migrations(),
        "row_counts": row_counts,
        "media": {
            "directories": directories,
            "files": {rel: _sha256(media_root / rel) for rel in files},
        },
        "warnings": warnings,
    }

    partial = out_path.with_name(out_path.name + ".partial")
    file_count = 0
    try:
        with tarfile.open(partial, "w:gz", compresslevel=6) as tar:
            _add_bytes(tar, MANIFEST_NAME, json.dumps(manifest, indent=1).encode())
            for name, payload in data_files.items():
                _add_bytes(tar, name, payload)
            for rel in directories:
                file_count += _add_directory(tar, media_root, rel, warnings)
            for rel in files:
                tar.add(media_root / rel, arcname=f"{MEDIA_DIR}/{rel}", recursive=False)
                file_count += 1
        partial.replace(out_path)
    except BaseException:
        partial.unlink(missing_ok=True)
        raise

    logger.info("Exported target %s to %s", target.title, out_path)
    return ExportResult(
        path=out_path, row_counts=row_counts, file_count=file_count, warnings=warnings
    )


# --------------------------------------------------------------------------- #
# Import
# --------------------------------------------------------------------------- #


def _safe_member_path(name: str) -> PurePosixPath:
    pure = PurePosixPath(name)
    if pure.is_absolute() or not pure.parts or ".." in pure.parts:
        raise TargetTransferError(f"Unsafe path in archive: {name!r}")
    return pure


def _member_bytes(tar: tarfile.TarFile, member: tarfile.TarInfo) -> bytes:
    handle = tar.extractfile(member)
    if handle is None:
        raise TargetTransferError(f"Can't read {member.name} from the archive")
    return handle.read()


def _read_head(archive: Path):
    """Read the manifest and the data files, which precede the media in the archive."""
    manifest = None
    data = {}
    with tarfile.open(archive, "r|gz") as tar:
        for member in tar:
            path = _safe_member_path(member.name)
            if path.parts[0] == MEDIA_DIR:
                break
            if not member.isfile():
                raise TargetTransferError(f"Unexpected archive entry {member.name!r}")
            payload = _member_bytes(tar, member)
            if member.name == MANIFEST_NAME:
                manifest = json.loads(payload)
            elif path.parts[0] == DATA_DIR and len(path.parts) == 2:
                if manifest is None:
                    raise TargetTransferError("manifest.json must come first")
                data[path.stem] = payload
            else:
                raise TargetTransferError(f"Unexpected archive entry {member.name!r}")
    if manifest is None:
        raise TargetTransferError("Archive has no manifest.json")
    if manifest.get("format_version") != FORMAT_VERSION:
        raise TargetTransferError(
            f"Archive format {manifest.get('format_version')} is not supported"
            f" (expected {FORMAT_VERSION})"
        )
    return manifest, data


def _check_migrations(manifest: dict, skip: bool, warnings: list) -> None:
    source = set(manifest["migrations"])
    here = set(_applied_migrations())
    missing = sorted(source - here)
    if missing and not skip:
        raise TargetTransferError(
            "This database lacks migrations the source had applied, so it can't"
            f" hold the archive's rows: {', '.join(missing[:10])}"
            + (" ..." if len(missing) > 10 else "")
        )
    if missing:
        warnings.append(f"Migration check skipped; missing here: {', '.join(missing)}")
    newer = sorted(here - source)
    if newer:
        warnings.append(
            "This database has migrations the source didn't; any data migration"
            f" among them was not applied to the restored rows: {', '.join(newer)}"
        )


def _deserialize(data: dict) -> dict:
    """``{model: [instance, ...]}`` with primary keys and FKs as in the source."""
    rows = {}
    for label, payload in data.items():
        model = apps.get_model(label)
        rows[model] = [
            item.object
            for item in serializers.deserialize("json", payload, ignorenonexistent=True)
        ]
    return rows


def _strongly_connected(graph: dict) -> list[set]:
    """Tarjan's algorithm over ``{node: {successor, ...}}``."""
    index, low, on_stack, stack, components = {}, {}, set(), [], []
    counter = [0]

    def visit(node):
        index[node] = low[node] = counter[0]
        counter[0] += 1
        stack.append(node)
        on_stack.add(node)
        for succ in graph[node]:
            if succ not in index:
                visit(succ)
                low[node] = min(low[node], low[succ])
            elif succ in on_stack:
                low[node] = min(low[node], index[succ])
        if low[node] == index[node]:
            component = set()
            while True:
                member = stack.pop()
                on_stack.discard(member)
                component.add(member)
                if member == node:
                    break
            components.append(component)

    for node in sorted(graph, key=_label):
        if node not in index:
            visit(node)
    return components


def _insert_plan(models_present: list):
    """An insert order for ``models_present`` and the FKs to fill in afterwards.

    FKs inside a cycle are inserted as null and set in a second pass; each must be
    nullable.
    """
    present = set(models_present)
    graph = {
        m: {f.related_model for f in _fk_fields(m) if f.related_model in present}
        for m in present
    }
    deferred = set()
    for component in _strongly_connected(graph):
        for model in component:
            for fk in _fk_fields(model):
                if fk.related_model in component and fk.null:
                    deferred.add((model, fk.name))

    order, done = [], set()
    remaining = set(present)
    while remaining:
        ready = sorted(
            (
                m
                for m in remaining
                if all(
                    f.related_model in done
                    or f.related_model not in present
                    or (m, f.name) in deferred
                    for f in _fk_fields(m)
                )
            ),
            key=_label,
        )
        if not ready:
            raise TargetTransferError(
                "Can't order the restore: a cycle of non-nullable references among "
                + ", ".join(sorted(_label(m) for m in remaining))
            )
        order.extend(ready)
        done.update(ready)
        remaining.difference_update(ready)
    return order, deferred


@contextmanager
def _timestamps_preserved(model_list):
    """Stop auto_now / auto_now_add overwriting the source's dates on insert."""
    saved = []
    for model in model_list:
        for f in model._meta.concrete_fields:
            if getattr(f, "auto_now", False) or getattr(f, "auto_now_add", False):
                saved.append((f, f.auto_now, f.auto_now_add))
                f.auto_now = f.auto_now_add = False
    try:
        yield
    finally:
        for f, auto_now, auto_now_add in saved:
            f.auto_now, f.auto_now_add = auto_now, auto_now_add


def _has_auto_pk(model) -> bool:
    return isinstance(model._meta.pk, models.AutoField) or isinstance(
        model._meta.pk, (models.BigAutoField, models.SmallAutoField)
    )


class _Restorer:
    """Inserts deserialized rows with new primary keys, matching shared ones."""

    def __init__(self, rows: dict, manifest: dict):
        self.rows = rows
        self.manifest = manifest
        self.pk_map: dict[Any, dict] = defaultdict(dict)  # model -> {source pk: new pk}
        self.created: dict[Any, set] = defaultdict(
            set
        )  # model -> {new pk} created by us
        self.matched: dict[str, int] = defaultdict(int)
        # (model, fk name) -> [(source pk of row, source pk it points at)]
        self.pending: dict[tuple, list] = defaultdict(list)

    def run(self) -> None:
        order, deferred = _insert_plan(list(self.rows))
        for model in order:
            self._remap(model, deferred)
            if _label(model) in MATCH_KEYS:
                self._match(model)
            else:
                self._create(model)
        self._fill_deferred()

    def _remap(self, model, deferred) -> None:
        source_root = self.manifest.get("media_root", "")
        here_root = str(Path(settings.MEDIA_ROOT))
        for obj in self.rows[model]:
            obj._source_pk = obj.pk
            for fk in _fk_fields(model):
                value = getattr(obj, fk.attname)
                if value is None:
                    continue
                if (model, fk.name) in deferred:
                    setattr(obj, fk.attname, None)
                    self.pending[(model, fk.name)].append((obj.pk, value))
                    continue
                new = self.pk_map[fk.related_model].get(value)
                if new is None:
                    raise TargetTransferError(
                        f"{_label(model)} pk={obj.pk}: {fk.name} points at"
                        f" {_label(fk.related_model)} pk={value}, not in the archive"
                    )
                setattr(obj, fk.attname, new)
            if model is ComputedSet and source_root and source_root != here_root:
                written = obj.written_sdf_filename or ""
                if written.startswith(source_root):
                    obj.written_sdf_filename = here_root + written[len(source_root) :]

    def _insert(self, model, objs) -> None:
        source_pks = [obj._source_pk for obj in objs]
        # Django writes an empty FileField as '' on insert, so note which values
        # were NULL in the source (read past the descriptor) to put them back.
        null_files = {
            f.attname: [obj for obj in objs if _is_null_file(obj, f)]
            for f in model._meta.concrete_fields
            if isinstance(f, models.FileField) and f.null
        }
        if _has_auto_pk(model):
            for obj in objs:
                obj.pk = None
        model._base_manager.bulk_create(objs, batch_size=500)
        for source_pk, obj in zip(source_pks, objs):
            self.pk_map[model][source_pk] = obj.pk
            self.created[model].add(obj.pk)
        for attname, null_objs in null_files.items():
            for chunk in _chunks([obj.pk for obj in null_objs]):
                model._base_manager.filter(pk__in=chunk).update(**{attname: None})

    def _create(self, model) -> None:
        if not _has_auto_pk(model):
            raise TargetTransferError(f"{_label(model)} has no auto primary key")
        self._insert(model, self.rows[model])

    def _match(self, model) -> None:
        label = _label(model)
        key_fields = [model._meta.get_field(name).attname for name in MATCH_KEYS[label]]
        objs = self.rows[model]

        def key_of(obj):
            return tuple(getattr(obj, name) for name in key_fields)

        existing: dict[tuple, Any] = {}
        first_values = {key_of(obj)[0] for obj in objs}
        for chunk in _chunks(first_values):
            for found in model._base_manager.filter(
                **{f"{key_fields[0]}__in": chunk}
            ).order_by("pk"):
                existing.setdefault(key_of(found), found.pk)

        to_create: list = []
        created_keys: dict[tuple, list] = {}
        # Compounds are not deduplicated within the archive, so a source's
        # duplicate compounds stay duplicates in the clone.
        dedupe = label != "viewer.compound"
        for obj in objs:
            key = key_of(obj)
            blank_compound = label == "viewer.compound" and not obj.inchi_key
            if not blank_compound and key in existing:
                self.pk_map[model][obj._source_pk] = existing[key]
                self.matched[label] += 1
            elif dedupe and key in created_keys:
                created_keys[key].append(obj)
            else:
                to_create.append(obj)
                if dedupe:
                    created_keys[key] = []

        if label == "auth.user":
            for obj in to_create:
                obj.is_active = False
                obj.set_unusable_password()
        if to_create:
            self._insert(model, to_create)
        for obj in to_create:
            for twin in created_keys.get(key_of(obj), []):
                self.pk_map[model][twin._source_pk] = obj.pk

    def _fill_deferred(self) -> None:
        for (model, fk_name), links in self.pending.items():
            fk = model._meta.get_field(fk_name)
            updates = []
            for source_pk, source_value in links:
                new_pk = self.pk_map[model].get(source_pk)
                if new_pk not in self.created[model]:
                    continue  # matched an existing row: leave it alone
                new_value = self.pk_map[fk.related_model].get(source_value)
                if new_value is None:
                    raise TargetTransferError(
                        f"{_label(model)} pk={source_pk}: {fk_name} points at"
                        f" {_label(fk.related_model)} pk={source_value}, not in the archive"
                    )
                obj = model(pk=new_pk)
                setattr(obj, fk.attname, new_value)
                updates.append(obj)
            if updates:
                model._base_manager.bulk_update(updates, [fk_name], batch_size=500)


def _find_target_row(rows: dict, manifest: dict):
    targets = rows.get(Target, [])
    if len(targets) != 1:
        raise TargetTransferError(f"Archive holds {len(targets)} targets, expected 1")
    return targets[0], manifest["target"]["project"]


def _plan_media(manifest: dict, existing: Target | None, replace: bool) -> dict:
    """Check the archive's media against what is on disk; return files to skip.

    Files the replaced target owns don't count as conflicts: they are removed
    before anything is written.
    """
    media_root = Path(settings.MEDIA_ROOT)
    doomed_files, doomed_dir = set(), None
    if existing is not None and replace:
        doomed_files = {str(p) for p in _computed_set_media_files(existing)}
        doomed_dir = _target_loader_media_dir(existing)

    problems, identical = [], set()
    for rel in manifest["media"]["directories"]:
        path = media_root / rel
        if path.exists() and not (doomed_dir and path == doomed_dir):
            problems.append(f"{rel} already exists")
    for rel, digest in manifest["media"]["files"].items():
        path = media_root / rel
        if not path.exists() or str(path) in doomed_files:
            continue
        if path.is_file() and _sha256(path) == digest:
            identical.add(rel)
        else:
            problems.append(f"{rel} already exists with different content")
    if problems:
        raise TargetTransferError(
            "Media files would be overwritten: " + "; ".join(problems[:10])
        )
    return {"identical": identical}


def _write_media(archive: Path, manifest: dict, skip: set, written: list) -> None:
    media_root = Path(settings.MEDIA_ROOT)
    allowed_dirs = [PurePosixPath(d) for d in manifest["media"]["directories"]]
    allowed_files = set(manifest["media"]["files"])
    with tarfile.open(archive, "r|gz") as tar:
        for member in tar:
            path = _safe_member_path(member.name)
            if path.parts[0] != MEDIA_DIR:
                continue
            rel = PurePosixPath(*path.parts[1:])
            if not member.isfile():
                raise TargetTransferError(f"Unexpected archive entry {member.name!r}")
            if str(rel) not in allowed_files and not any(
                rel.is_relative_to(d) for d in allowed_dirs
            ):
                raise TargetTransferError(
                    f"{member.name} is not listed in the manifest"
                )
            if str(rel) in skip:
                continue
            dest = media_root / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            if not is_within(dest.parent, media_root):
                raise TargetTransferError(f"{member.name} resolves outside MEDIA_ROOT")
            source = tar.extractfile(member)
            if source is None:
                raise TargetTransferError(f"Can't read {member.name} from the archive")
            with source, open(dest, "xb") as target_file:
                written.append(dest)
                shutil.copyfileobj(source, target_file)
            os.utime(dest, (member.mtime, member.mtime))


def import_target(
    archive_path: Path | str, replace: bool = False, skip_migration_check: bool = False
) -> ImportResult:
    """Restore the target in ``archive_path`` into this stack.

    :param replace: delete this stack's target of the same title and project first
        (refused otherwise).
    :param skip_migration_check: restore even if this database lacks migrations the
        source had applied. Rows may then lose data.
    """
    archive = Path(archive_path)
    warnings: list[str] = []
    manifest, data = _read_head(archive)
    _check_migrations(manifest, skip_migration_check, warnings)
    rows = _deserialize(data)

    target_row, project_title = _find_target_row(rows, manifest)
    existing = Target.objects.filter(
        title=target_row.title, project__title=project_title
    ).first()
    if existing is not None and not replace:
        raise TargetTransferError(
            f"Target {target_row.title} already exists in project {project_title};"
            " use replace to delete it first"
        )
    zip_archive = manifest["target"]["zip_archive"]
    if zip_archive:
        claimed = Target.objects.filter(zip_archive=zip_archive)
        if existing is not None:
            claimed = claimed.exclude(pk=existing.pk)
        if claimed.exists():
            raise TargetTransferError(
                f"Another target already uses media directory {zip_archive}"
            )
    media_plan = _plan_media(manifest, existing, replace)

    if existing is not None:
        logger.info("Replacing target pk=%s before restore", existing.pk)
        delete_target(existing)

    written: list[Path] = []
    try:
        with transaction.atomic(), _timestamps_preserved(rows):
            restorer = _Restorer(rows, manifest)
            restorer.run()
            _write_media(archive, manifest, media_plan["identical"], written)
    except BaseException:
        with deletions_expected(f"import_target rollback {target_row.title}"):
            for path in reversed(written):
                path.unlink(missing_ok=True)
        raise

    clear_all_view_caches()
    target = Target.objects.get(pk=restorer.pk_map[Target][target_row._source_pk])
    created = {_label(m): len(pks) for m, pks in restorer.created.items() if pks}
    logger.info("Restored target %s as pk=%s", target.title, target.pk)
    return ImportResult(
        target=target,
        created=created,
        matched=dict(restorer.matched),
        files_written=len(written),
        warnings=warnings + manifest.get("warnings", []),
    )
