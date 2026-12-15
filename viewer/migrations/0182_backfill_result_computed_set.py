import logging
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

from django.conf import settings
from django.db import migrations
from django.db.models import Count, OuterRef, Subquery

logger = logging.getLogger(__name__)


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
    in file order. If the identifiers of a name don't add up to its
    molecules, none of them is known.
    """
    def present(props, field) -> bool:
        # as cset_upload's EMPTY_VALUES
        return props.get(field, [""])[-1] not in ("", "nan")

    uploaded = [
        (name, props)
        for name, props in records[1:]
        if present(props, "ref_mols") and present(props, "ref_pdb")
    ]
    molecules = Counter(name for name, _ in uploaded)
    identifiers: dict[str, list[str]] = {}
    for name, props in uploaded:
        if name not in identifiers:
            written = [k.strip() for k in props.get("target_identifier", [])]
            identifiers[name] = written if len(written) == molecules[name] else []
    result = []
    for name, props in uploaded:
        queue = identifiers[name]
        result.append((props, queue.pop(0) if queue else None))
    return result


def value_key(value: str | None):
    """A value as compared between the database and the SDF. Numerical
    scores were stored as floats: 350563.0 is 350563.
    """
    value = (value or "").strip()
    try:
        number = float(value)
    except ValueError:
        return value
    return value if math.isnan(number) else number


def backfill_single_set_designs(Result, ComputedSetSiteObservation) -> int:
    """Results of designs in one set only: they can only be that set's."""
    single = (
        ComputedSetSiteObservation.objects.values("site_observation")
        .annotate(sets=Count("id"))
        .filter(sets=1)
        .values("site_observation")
    )
    return Result.objects.filter(
        computed_set__isnull=True, site_observation__in=single
    ).update(
        computed_set=Subquery(
            ComputedSetSiteObservation.objects.filter(
                site_observation=OuterRef("site_observation")
            ).values("computed_set")[:1]
        )
    )


def backfill_multi_set_designs(ComputedSet, ComputedSetSiteObservation, Result):
    """Results of designs in several sets, relinked only where exactly one
    set can have them.

    A result goes to a set when its property and value are written for
    the design in that set's SDF and in no other of the design's sets,
    and the file has it at least as many times as the design has such
    results. A design is skipped if any of its sets' SDFs is missing:
    the value may be in that one too.
    """
    pending = list(
        # designs in one set have theirs already
        Result.objects.filter(
            computed_set__isnull=True, site_observation__computed_set__isnull=False
        )
        .distinct()
        .select_related("result_property", "site_observation")
    )
    if not pending:
        return

    design_sets: dict[int, set[int]] = defaultdict(set)
    for so_id, cs_id in ComputedSetSiteObservation.objects.filter(
        site_observation__in={k.site_observation_id for k in pending}
    ).values_list("site_observation_id", "computed_set_id"):
        design_sets[so_id].add(cs_id)

    # (virtual_name, property, value) -> {set: times written}
    written: dict[tuple, Counter] = defaultdict(Counter)
    missing: set[int] = set()
    for computed_set in ComputedSet.objects.filter(
        pk__in=set().union(*design_sets.values())
    ).order_by("pk"):
        path = written_sdf(computed_set)
        if path is None:
            missing.add(computed_set.pk)
            logger.warning(
                "Computed set %s (%s): no written SDF (%s), results of its designs that are also in other sets not restored",
                computed_set.pk,
                computed_set.name,
                computed_set.written_sdf_filename,
            )
            continue
        for props, identifier in design_identifiers(sdf_records(path)):
            if identifier is None:
                continue
            for name, values in props.items():
                key = (identifier, name, value_key(values[-1]))
                written[key][computed_set.pk] += 1

    grouped: dict[tuple, list] = defaultdict(list)
    for result in pending:
        so = result.site_observation
        key = (so.virtual_name, result.result_property.result_property, value_key(result.raw_value))
        grouped[(so.pk, key)].append(result)

    relinked = []
    reasons: Counter = Counter()
    for (so_id, key), results in grouped.items():
        sets = design_sets[so_id]
        if sets & missing:
            reasons["a set's SDF is missing"] += len(results)
            continue
        found = {cs: n for cs, n in written.get(key, {}).items() if cs in sets}
        if not found:
            reasons["value in none of the design's SDFs"] += len(results)
            continue
        if len(found) > 1:
            reasons["value in more than one set's SDF"] += len(results)
            continue
        ((computed_set_id, times),) = found.items()
        if len(results) > times:
            reasons["more results than the SDF has values"] += len(results)
            continue
        for result in results:
            result.computed_set_id = computed_set_id
        relinked += results

    Result.objects.bulk_update(relinked, ["computed_set"], batch_size=1000)
    logger.info(
        "Results of designs in several computed sets: %d given their set", len(relinked)
    )
    for reason, count in sorted(reasons.items()):
        logger.warning("Results left without a computed set, %s: %d", reason, count)


def backfill_result_computed_set(apps, schema_editor):
    """Give scores converted from the old score tables their computed set
    (m2ms-2478), only where it is certain.

    0149 turned ScoreDescription values into Results without the set they
    came from, Result.computed_set came later (0154) unfilled. The design
    review export takes scores of the design's source set only, so these
    designs were exported without any.

    A design in one set: its results are that set's. A design in several:
    see backfill_multi_set_designs. Anything in doubt is left as it is.
    """
    ComputedSet = apps.get_model("viewer", "ComputedSet")
    ComputedSetSiteObservation = apps.get_model("viewer", "ComputedSetSiteObservation")
    Result = apps.get_model("viewer", "Result")

    single = backfill_single_set_designs(Result, ComputedSetSiteObservation)
    logger.info("Results of designs in one computed set: %d given their set", single)
    backfill_multi_set_designs(ComputedSet, ComputedSetSiteObservation, Result)


class Migration(migrations.Migration):
    dependencies = [
        ("viewer", "0181_backfill_computed_inspirations"),
    ]

    operations = [
        migrations.RunPython(
            backfill_result_computed_set, migrations.RunPython.noop
        ),
    ]
