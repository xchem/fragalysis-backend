"""Export the review of a target's designs (virtual observations) as SDF.

Designs are uploaded as computed sets and reviewed in Fragalysis: quality
statuses and design tags. The export is one SDF of the target's current
designs, i.e. whatever is linked to its computed sets now - deleting a set
already removes the designs no other set holds, so there's no history to
filter out.

Provenance is per molecule: a design can be in several computed sets, each
with its own scores, so every design gets one source set (the most
recently uploaded one it is in) and its scores are read from that set only.
Inspirations are per set as well and come from the source set too.

Exporting is also the review's sign-off: each exported design's latest
quality status (the one in the SDF) becomes its main status. Designs left
out of the SDF (unreadable mol) keep their main status.
"""

import json
import logging
from collections import defaultdict
from datetime import date
from io import StringIO
from pathlib import Path

from django.db import transaction
from django.db.models import F, Prefetch
from rdkit import Chem

from viewer.cset_upload import HEADER_MOL_FIELDS
from viewer.models import (
    ComputedInspiration,
    ComputedSet,
    Result,
    SiteObservation,
    SiteObservationQualityStatus,
    SiteObvsSiteObservationTag,
    Target,
)

logger = logging.getLogger(__name__)

# fields every exported molecule has
FIXED_FIELDS = (
    "fragalysis_id",
    "virtual_name",
    "ref_mols",
    "ref_pdb",
    "source_upload",
    "computed_set",
    "quality_status",
    "quality_comment",
    "user_id",
    "design_tags",
    "ref_mol_tags",
    "export_date",
)


def is_reserved(name: str) -> bool:
    """Names the export uses itself. A score with one of these (e.g. a
    re-uploaded export) is left out rather than renamed, so field names
    stay exactly what they are.
    """
    return name in FIXED_FIELDS


def export_filename(target: Target, export_date: date) -> str:
    return f"{target.title}_design_review_{export_date.isoformat()}.sdf"


def inspiration_tags(codes_and_tags: list[tuple[str, list[str]]]) -> str:
    """JSON object of each inspiration's code and its tags, one inspiration
    per line in ref_mols order:

    {
      "x0002a": ["1a - Pocket"],
      "x0001a": ["1a - Pocket", "Good hit"]
    }

    An SDF value ends at a blank line; this never has one.
    """
    if not codes_and_tags:
        return "{}"
    lines = [
        f"  {json.dumps(code)}: {json.dumps(labels)}" for code, labels in codes_and_tags
    ]
    return "{\n" + ",\n".join(lines) + "\n}"


def tag_label(prefix: str | None, name: str) -> str:
    """The tag as the frontend shows it."""
    return f"{prefix} - {name}" if prefix else name


def observation_tags(target: Target) -> dict[int, list[str]]:
    """The labels of each observation's tags, designs and inspirations
    alike, by category and label.

    All of the target's tags for now, to be restricted to design tags.
    """
    tags: dict[int, list[tuple[str, str]]] = defaultdict(list)
    memberships = SiteObvsSiteObservationTag.objects.filter(
        site_obvs_tag__target=target
    ).values_list(
        "site_observation_id",
        "site_obvs_tag__category__category",
        "site_obvs_tag__tag_prefix",
        "site_obvs_tag__tag",
    )
    for so_id, category, prefix, name in memberships:
        tags[so_id].append((category or "", tag_label(prefix, name)))
    return {so_id: [k[1] for k in sorted(labels)] for so_id, labels in tags.items()}


def current_designs(target: Target) -> list[SiteObservation]:
    """The target's designs with their statuses (newest first) and
    computed sets (most recently uploaded first) prefetched.
    """
    return list(
        SiteObservation.objects.filter(computed_set__target=target)
        .distinct()
        .select_related("virtual_ref_observation")
        .prefetch_related(
            Prefetch(
                "siteobservationqualitystatus_set",
                queryset=SiteObservationQualityStatus.objects.select_related(
                    "status", "user"
                ).order_by("-timestamp", "-id"),
                to_attr="statuses_newest_first",
            ),
            Prefetch(
                "computed_set",
                # sets from before upload_datetime was recorded have
                # none: they are the oldest, not the newest
                queryset=ComputedSet.objects.filter(target=target).order_by(
                    F("upload_datetime").desc(nulls_last=True), "-id"
                ),
                to_attr="csets_newest_first",
            ),
        )
        .order_by("pk")
    )


def read_mol(so: SiteObservation) -> Chem.Mol | None:
    """The design's molecule, None (logged) if it can't be read."""
    mol_path = so.virtual_ligand_mol_path
    if mol_path is None:
        logger.warning("No mol recorded for design %s (%s)", so.pk, so.virtual_name)
        return None

    if not mol_path.is_file():
        # MolFromMolFile raises OSError, not None, for a missing file
        logger.warning(
            "Missing mol file for design %s (%s), path=%s",
            so.pk,
            so.virtual_name,
            mol_path,
        )
        return None

    mol = Chem.MolFromMolFile(str(mol_path))
    if mol is None:
        logger.warning(
            "Unreadable mol file for design %s (%s), path=%s",
            so.pk,
            so.virtual_name,
            mol_path,
        )
    return mol


def ref_pdb(so: SiteObservation) -> str:
    """What the design's ref_pdb named: the reference observation's code,
    or the uploaded pdb's file name when the reference was a pdb.

    Only one of the two: with a reference observation virtual_pdb_info
    is that observation's experiment pdb, not an uploaded one.
    """
    if so.virtual_ref_observation:
        return so.virtual_ref_observation.code or ""
    return so.get_filename() or ""


def inspirations(
    designs: list[SiteObservation], source_csets: dict[int, ComputedSet]
) -> dict[int, list[SiteObservation]]:
    """Each design's inspirations in its source set, in upload order (the
    order of ref_mols).
    """
    found: dict[int, list[SiteObservation]] = defaultdict(list)
    qs = (
        ComputedInspiration.objects.filter(
            site_observation__in=designs,
            computed_set__in={cs.pk for cs in source_csets.values()},
        )
        .select_related("computed_inspiration")
        .order_by("pk")
    )
    for insp in qs:
        source = source_csets.get(insp.site_observation_id)
        if source is None or insp.computed_set_id != source.pk:
            # inspiration from another set the design is also in
            continue
        found[insp.site_observation_id].append(insp.computed_inspiration)
    return found


def promote_to_main(statuses: list[SiteObservationQualityStatus]) -> None:
    """Make these statuses the main status of their observations.

    Bulk version of SiteObservationQualityStatus.save(): the other main
    statuses are cleared first, the partial unique constraint allows one
    main per observation.
    """
    if not statuses:
        return
    status_ids = [s.pk for s in statuses]
    SiteObservationQualityStatus.objects.select_for_update().filter(
        site_observation__in=[s.site_observation_id for s in statuses],
        main_status=True,
    ).exclude(pk__in=status_ids).update(main_status=False)
    SiteObservationQualityStatus.objects.filter(pk__in=status_ids).update(
        main_status=True
    )


@transaction.atomic
def export_design_review(target: Target, export_date: date) -> str:
    """The target's current designs and their review as SDF text.

    Fields per molecule:
    - _Name: the name in the uploaded SDF (Fragalysis name if missing)
    - fragalysis_id, virtual_name: the design in Fragalysis
    - ref_mols: comma separated codes of the inspirations in the source set
    - ref_pdb: the reference observation's code or the uploaded pdb's
      file name (see ref_pdb())
    - source_upload, computed_set: the set the scores come from
    - quality_status, quality_comment, user_id: the most recent quality
      status, its comment and who set it, empty if the design hasn't been
      reviewed
    - design_tags: comma separated labels of the design's tags
    - ref_mol_tags: JSON object of each inspiration's code and its tag
      labels, in ref_mols order (see inspiration_tags())
    - <score name>: raw values from the source set, exact upload names;
      scores named like the fields above are left out
    - export_date

    The exported quality statuses become main (see promote_to_main), in
    the same transaction: if the export fails nothing is promoted.
    """
    designs = current_designs(target)
    tags = observation_tags(target)

    source_csets = {
        so.pk: so.csets_newest_first[0] for so in designs if so.csets_newest_first
    }
    insps = inspirations(designs, source_csets)

    results = list(
        Result.objects.filter(
            site_observation__in=designs,
            computed_set__in={cs.pk for cs in source_csets.values()},
        )
        # upload header fields (method, submitter...) are stored as
        # results too, but they're not scores
        .exclude(result_property__result_property__in=HEADER_MOL_FIELDS)
        .select_related("result_property")
        .order_by("pk")
    )
    left_out = sorted(
        {
            r.result_property.result_property
            for r in results
            if is_reserved(r.result_property.result_property)
        }
    )
    if left_out:
        logger.warning(
            "Scores left out of the %s export, names used by the export: %s",
            target.title,
            ", ".join(left_out),
        )
    scores: dict[int, dict[str, str]] = defaultdict(dict)
    for result in results:
        source = source_csets.get(result.site_observation_id)
        if source is None or result.computed_set_id != source.pk:
            # score from another set the design is also in
            continue
        if result.raw_value is None:
            continue
        # scores keep their exact upload name (computed set scores
        # have no unit)
        field = result.result_property.result_property
        if is_reserved(field):
            continue
        so_scores = scores[result.site_observation_id]
        if field in so_scores:
            # duplicate properties of the same name (see cset_upload
            # result property reuse), last one wins
            logger.warning(
                "Design %s has more than one %s value in %s",
                result.site_observation_id,
                field,
                source.name,
            )
        so_scores[field] = str(result.raw_value)

    buff = StringIO()
    writer = Chem.SDWriter(buff)
    exported = 0
    exported_statuses = []
    for so in designs:
        mol = read_mol(so)
        if mol is None:
            continue

        mol.SetProp("_Name", so.virtual_molecule_name or so.virtual_name or "")
        mol.SetProp("fragalysis_id", str(so.pk))
        mol.SetProp("virtual_name", so.virtual_name or "")
        mol.SetProp("ref_mols", ",".join(k.code or "" for k in insps[so.pk]))
        mol.SetProp("ref_pdb", ref_pdb(so))

        source = source_csets[so.pk]
        mol.SetProp("source_upload", Path(source.submitted_sdf.name or "").name)
        mol.SetProp("computed_set", source.name or "")

        latest = so.statuses_newest_first[0] if so.statuses_newest_first else None
        mol.SetProp("quality_status", latest.status.status if latest else "")
        mol.SetProp("quality_comment", latest.comment if latest else "")
        reviewer = latest.user if latest else None
        mol.SetProp("user_id", reviewer.username if reviewer else "")

        mol.SetProp("design_tags", ",".join(tags.get(so.pk, [])))
        mol.SetProp(
            "ref_mol_tags",
            inspiration_tags(
                [(k.code or "", tags.get(k.pk, [])) for k in insps[so.pk]]
            ),
        )

        for field, value in scores[so.pk].items():
            mol.SetProp(field, value)

        mol.SetProp("export_date", export_date.isoformat())

        writer.write(mol)
        exported += 1
        if latest:
            exported_statuses.append(latest)

    # SDWriter buffers: without close() the StringIO may still be empty
    writer.close()

    promote_to_main(exported_statuses)

    logger.info(
        "Exported %s of %s designs of target %s, %s statuses promoted to main",
        exported,
        len(designs),
        target.title,
        len(exported_statuses),
    )
    return buff.getvalue()
