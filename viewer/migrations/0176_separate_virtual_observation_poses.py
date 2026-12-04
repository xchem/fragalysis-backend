import logging

from django.db import migrations

logger = logging.getLogger(__name__)


def separate_virtual_poses(apps, schema_editor):
    """Move virtual observations out of poses they share with experimental ones.

    A pose holds either experimental observations (target loader) or virtual
    ones (computed-set upload), never both. The target loader's pose generation
    used to sweep virtual observations into experimental poses. For each mixed
    pose, its virtual observations together move into one new pose of their own
    on the same canon site. They are not split further, even when they are
    different compounds.

    The experimental observations keep the existing pose. Should its main be
    virtual, the main moves with the virtual observations and the oldest
    current experimental member becomes the main of the existing pose.
    """
    Pose = apps.get_model("viewer", "Pose")
    SiteObservation = apps.get_model("viewer", "SiteObservation")

    mixed = (
        Pose.objects.filter(site_observations__experiment__isnull=True)
        .filter(site_observations__experiment__isnull=False)
        .distinct()
        .order_by("pk")
    )

    moved = 0
    poses = 0
    for pose in mixed:
        virtual = SiteObservation.objects.filter(
            pose=pose, experiment__isnull=True
        ).order_by("pk")

        main = SiteObservation.objects.get(pk=pose.main_site_observation_id)
        if main.experiment_id is None:
            new_main = (
                SiteObservation.objects.filter(pose=pose, experiment__isnull=False)
                .order_by("superseded", "pk")
                .first()
            )
            # main_site_observation is one-to-one: release it before the
            # virtual main is given to the new pose
            pose.main_site_observation = new_main
            pose.display_name = new_main.code
            pose.save()
            logger.info(
                "Pose pk=%s: virtual main pk=%s replaced by pk=%s",
                pose.pk,
                main.pk,
                new_main.pk,
            )
        else:
            main = virtual.first()

        new_pose = Pose.objects.create(
            canon_site_id=pose.canon_site_id,
            compound_id=main.cmpd_id,
            main_site_observation=main,
            display_name=main.virtual_name,
        )
        count = virtual.update(pose=new_pose)
        logger.info(
            "Pose pk=%s: %d virtual observations moved to new pose pk=%s",
            pose.pk,
            count,
            new_pose.pk,
        )
        moved += count
        poses += 1

    logger.info(
        "Separated %d virtual observations from %d mixed poses", moved, poses
    )


def pose_orphans(apps, schema_editor):
    """Give every current observation without a pose a pose of its own.

    Superseded observations are deliberately cut loose from their pose when
    their successor takes over, so they are left alone.

    The canon site comes from the observation's canon site conf or, for a
    virtual observation without one, from its reference observation's. A pose
    needs both a canon site and a compound, so an observation lacking either
    cannot have one; those are logged and left alone.
    """
    Pose = apps.get_model("viewer", "Pose")
    SiteObservation = apps.get_model("viewer", "SiteObservation")

    orphans = (
        SiteObservation.objects.filter(pose__isnull=True, superseded=False)
        .select_related(
            "canon_site_conf",
            "virtual_ref_observation__canon_site_conf",
        )
        .order_by("pk")
    )

    created = 0
    skipped = []
    for so in orphans:
        conf = so.canon_site_conf
        if conf is None and so.virtual_ref_observation is not None:
            conf = so.virtual_ref_observation.canon_site_conf
        canon_site_id = conf.canon_site_id if conf else None

        if canon_site_id is None or so.cmpd_id is None:
            skipped.append(so)
            logger.warning(
                "Observation pk=%s (%s) left without a pose: no %s",
                so.pk,
                so.code or so.virtual_name,
                "canon site" if canon_site_id is None else "compound",
            )
            continue

        pose = Pose.objects.create(
            canon_site_id=canon_site_id,
            compound_id=so.cmpd_id,
            main_site_observation=so,
            display_name=so.code or so.virtual_name,
        )
        so.pose = pose
        so.save(update_fields=["pose"])
        created += 1

    logger.info(
        "Created %d poses for unposed observations, %d could not have one",
        created,
        len(skipped),
    )


class Migration(migrations.Migration):
    dependencies = [
        ("viewer", "0175_populate_experimentupload_xca_version"),
    ]

    operations = [
        migrations.RunPython(separate_virtual_poses, migrations.RunPython.noop),
        migrations.RunPython(pose_orphans, migrations.RunPython.noop),
    ]
