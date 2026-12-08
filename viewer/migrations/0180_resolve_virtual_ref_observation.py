import logging

from django.db import migrations

logger = logging.getLogger(__name__)


def resolve_virtual_ref_observation(apps, schema_editor):
    """Restore the reference observation of virtual observations.

    Since the LHS/RHS unification the computed-set loader resolved ``ref_pdb``
    to an observation but did not store it in ``virtual_ref_observation``.
    It did copy three things from it onto the virtual observation: the
    experiment's ``pdb_info`` (as ``virtual_pdb_info``), ``canon_site_conf``
    and ``xtalform_site``. An experimental observation matching all three is
    taken as the reference.

    When the reference was an uploaded PDB rather than an observation the
    virtual observation has no canon site conformer, and it is left alone.
    When more than one observation matches, there is no telling which one
    ``ref_pdb`` named, and the virtual observation is logged and left alone.
    """
    SiteObservation = apps.get_model("viewer", "SiteObservation")

    virtual = (
        SiteObservation.objects.filter(
            experiment__isnull=True,
            virtual_ref_observation__isnull=True,
            canon_site_conf__isnull=False,
            virtual_pdb_info__isnull=False,
        )
        .exclude(virtual_pdb_info="")
        .values_list(
            "pk",
            "virtual_name",
            "virtual_pdb_info",
            "canon_site_conf_id",
            "xtalform_site_id",
        )
        .order_by("pk")
    )

    resolved = 0
    unresolved = 0
    for pk, name, pdb_info, conf_id, xtalform_site_id in virtual:
        candidates = list(
            SiteObservation.objects.filter(
                experiment__isnull=False,
                experiment__pdb_info=pdb_info,
                canon_site_conf_id=conf_id,
                xtalform_site_id=xtalform_site_id,
            )
            .order_by("pk")
            .values_list("pk", "code")
        )
        if len(candidates) == 1:
            SiteObservation.objects.filter(pk=pk).update(
                virtual_ref_observation_id=candidates[0][0]
            )
            resolved += 1
            continue

        unresolved += 1
        logger.warning(
            "Virtual observation pk=%s (%s): %s",
            pk,
            name,
            (
                f"ambiguous reference, candidates {[c[1] for c in candidates]}"
                if candidates
                else "no matching reference observation"
            ),
        )

    logger.info(
        "Resolved the reference observation of %d virtual observations,"
        " %d could not be resolved",
        resolved,
        unresolved,
    )


class Migration(migrations.Migration):
    dependencies = [
        ("viewer", "0179_merge_20261204_1047"),
    ]

    operations = [
        migrations.RunPython(
            resolve_virtual_ref_observation, migrations.RunPython.noop
        ),
    ]
