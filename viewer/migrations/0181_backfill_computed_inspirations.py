import logging
import re
from pathlib import Path

from django.conf import settings
from django.db import migrations

logger = logging.getLogger(__name__)

# as in cset_upload: a ref_mols entry that isn't a code carries a long code
_re_ref_mol_long_code = re.compile(
    r"(?P<prefix>([^_]*)_(\S+)_(\d+))_(?P<version>\d+)_(.*)"
)


def written_sdf(computed_set) -> Path | None:
    """The set's SDF as the upload wrote it, None if it isn't there.

    Older stacks stored the absolute path in another media root, the file
    is looked for in this one's computed set folder too.
    """
    if not computed_set.written_sdf_filename:
        return None
    path = Path(computed_set.written_sdf_filename)
    if path.is_file():
        return path
    path = (
        Path(settings.MEDIA_ROOT)
        .joinpath(settings.COMPUTED_SET_MEDIA_DIRECTORY)
        .joinpath(path.name)
    )
    return path if path.is_file() else None


def sdf_records(path: Path) -> list[tuple[str, dict[str, list[str]]]]:
    """(name, properties) of each molecule in the file, every value of a
    property kept: the upload can write target_identifier more than once
    into a molecule.
    """
    records = []
    text = path.read_text(encoding="utf-8", errors="replace")
    for index, block in enumerate(text.split("$$$$")):
        lines = block.splitlines()
        if index and lines and not lines[0]:
            # the newline ending the $$$$ line, the name may be empty
            lines = lines[1:]
        if not any(line.strip() for line in lines):
            continue
        props: dict[str, list[str]] = {}
        i = 0
        while i < len(lines):
            match = re.match(r">.*<(.+?)>", lines[i])
            i += 1
            if not match:
                continue
            value = []
            while i < len(lines) and lines[i].strip():
                value.append(lines[i])
                i += 1
            props.setdefault(match.group(1), []).append("\n".join(value).strip())
        records.append((lines[0].strip(), props))
    return records


def design_identifiers(records) -> list[tuple[dict[str, list[str]], str | None]]:
    """The uploaded molecules with the virtual_name of the design each
    became (None if unknown).

    The first molecule is the header with the field descriptions. The
    upload skipped molecules without ref_mols or ref_pdb, and wrote
    target_identifier into the first molecule of the file with the
    molecule's name: with names repeating, the first one holds them all,
    in file order.
    """
    def present(props, field) -> bool:
        # as cset_upload's EMPTY_VALUES
        return props.get(field, [""])[-1] not in ("", "nan")

    uploaded = [
        (name, props)
        for name, props in records[1:]
        if present(props, "ref_mols") and present(props, "ref_pdb")
    ]
    identifiers: dict[str, list[str]] = {}
    for name, props in uploaded:
        if name not in identifiers:
            identifiers[name] = list(props.get("target_identifier", []))
    result = []
    for name, props in uploaded:
        queue = identifiers[name]
        result.append((props, queue.pop(0).strip() if queue else None))
    return result


def find_inspiration(SiteObservation, target, ref: str):
    """The experimental observation a ref_mols entry names, as the upload
    looks it up, None if there's none. Superseded ones are accepted: the
    entry named what existed at upload time.
    """
    qs = SiteObservation.objects.filter(
        experiment__experiment_upload__target=target,
    )
    match = qs.filter(code=ref).order_by("superseded", "pk").first()
    if match is not None:
        return match
    re_match = _re_ref_mol_long_code.match(ref)
    if not re_match:
        return None
    long_code = f"{re_match.group('prefix')}_v{re_match.group('version')}"
    return qs.filter(longcode=long_code).order_by("-cmpd_id").first()


def backfill_computed_inspirations(apps, schema_editor):
    """Restore the inspirations of computed sets uploaded before they were
    stored per set (m2ms-2478).

    The LHS/RHS unification copied inspirations onto the designs, 0157
    dropped that field without moving them to ComputedInspiration. They are
    read again from each set's written SDF: ref_mols names the
    inspirations, target_identifier the design (its virtual_name). Only
    sets without any inspirations are filled in.
    """
    ComputedSet = apps.get_model("viewer", "ComputedSet")
    ComputedInspiration = apps.get_model("viewer", "ComputedInspiration")
    SiteObservation = apps.get_model("viewer", "SiteObservation")

    computed_sets = (
        ComputedSet.objects.exclude(
            pk__in=ComputedInspiration.objects.values("computed_set")
        )
        .select_related("target")
        .order_by("pk")
    )
    for computed_set in computed_sets:
        path = written_sdf(computed_set)
        if path is None:
            logger.warning(
                "Computed set %s (%s): no written SDF (%s), inspirations not restored",
                computed_set.pk,
                computed_set.name,
                computed_set.written_sdf_filename,
            )
            continue

        designs = {
            so.virtual_name: so
            for so in SiteObservation.objects.filter(
                computed_set=computed_set, experiment__isnull=True
            )
        }
        refs: dict = {}
        new = []
        unmatched = []
        unresolved = set()
        for props, identifier in design_identifiers(sdf_records(path)):
            design = designs.get(identifier)
            if design is None:
                unmatched.append(identifier)
                continue
            for ref in (k.strip() for k in props["ref_mols"][-1].split(",")):
                if not ref:
                    continue
                if ref not in refs:
                    refs[ref] = find_inspiration(
                        SiteObservation, computed_set.target, ref
                    )
                if refs[ref] is None:
                    unresolved.add(ref)
                    continue
                new.append(
                    ComputedInspiration(
                        site_observation=design,
                        computed_inspiration=refs[ref],
                        computed_set=computed_set,
                    )
                )

        # a molecule repeated in the file was the same design
        ComputedInspiration.objects.bulk_create(new, ignore_conflicts=True)
        logger.info(
            "Computed set %s (%s): restored %d inspirations",
            computed_set.pk,
            computed_set.name,
            ComputedInspiration.objects.filter(computed_set=computed_set).count(),
        )
        if unmatched:
            logger.warning(
                "Computed set %s (%s): %d molecules not matched to a design: %s",
                computed_set.pk,
                computed_set.name,
                len(unmatched),
                sorted({str(k) for k in unmatched}),
            )
        if unresolved:
            logger.warning(
                "Computed set %s (%s): inspirations not found: %s",
                computed_set.pk,
                computed_set.name,
                sorted(unresolved),
            )


class Migration(migrations.Migration):
    dependencies = [
        ("viewer", "0180_resolve_virtual_ref_observation"),
    ]

    operations = [
        migrations.RunPython(
            backfill_computed_inspirations, migrations.RunPython.noop
        ),
    ]
