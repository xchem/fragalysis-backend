"""Experimental and virtual observations never share a pose (m2ms-2464).

Covers the data migration that separates existing mixed poses, and the target
loader's pose generation, which used to sweep virtual (computed-set)
observations into experimental poses and would undo the migration on the next
upload.
"""
# pylint: disable=redefined-outer-name,unused-argument
import importlib
from datetime import datetime, timezone
from types import SimpleNamespace

import pytest
from django.apps import apps as django_apps

from viewer.models import (
    Compound,
    ComputedSet,
    Experiment,
    ExperimentUpload,
    Pose,
    SiteObservation,
)
from viewer.target_loader import TargetLoader

_migration = importlib.import_module(
    "viewer.migrations.0176_separate_virtual_observation_poses"
)
separate_virtual_poses = _migration.separate_virtual_poses
pose_orphans = _migration.pose_orphans


@pytest.fixture
def world(user, make_project, make_target, make_canon_site_conf):
    """A target, one experiment in canon site A1, and factories for the rest."""
    project = make_project("proposal", members=[user])
    target = make_target(project, title="Mixed")
    upload = ExperimentUpload.objects.create(
        project=project,
        target=target,
        committer=user,
        commit_datetime=datetime(2026, 1, 1, tzinfo=timezone.utc),
        upload_data_dir="upload_1",
        upload_version=1,
        data_version_major=3,
        data_version_minor=1,
        file="bundle_upload_1.tgz",
    )
    experiment = Experiment.objects.create(experiment_upload=upload, code="Mixed-x0001")
    conf = make_canon_site_conf(experiment, "A1")
    computed_set = ComputedSet.objects.create(
        name="cset", target=target, owner_user=user
    )

    canon_site = conf.canon_site
    counter = iter(range(1, 1000))

    def compound(smiles="CCO"):
        return Compound.objects.create(
            project=project, smiles=smiles, inchi=f"InChI={smiles}"
        )

    def experimental(cmpd, **fields):
        n = next(counter)
        return SiteObservation.objects.create(
            code=f"x0001{chr(96 + n)}",
            experiment=experiment,
            canon_site_conf=conf,
            cmpd=cmpd,
            smiles=cmpd.smiles,
            seq_id=n,
            **fields,
        )

    def virtual(cmpd, **fields):
        n = next(counter)
        so = SiteObservation.objects.create(
            virtual_name=f"v{n}a",
            canon_site_conf=conf,
            cmpd=cmpd,
            smiles=cmpd.smiles,
            **fields,
        )
        computed_set.site_observations.add(so)
        return so

    def pose(main, *members):
        p = Pose.objects.create(
            canon_site=canon_site,
            compound=main.cmpd,
            main_site_observation=main,
            display_name=main.code or main.virtual_name,
        )
        SiteObservation.objects.filter(
            pk__in=[main.pk, *(m.pk for m in members)]
        ).update(pose=p)
        return p

    return SimpleNamespace(
        target=target,
        canon_site=canon_site,
        compound=compound,
        experimental=experimental,
        virtual=virtual,
        pose=pose,
    )


def _members(pose):
    return set(SiteObservation.objects.filter(pose=pose))


def _reload(*objects):
    for obj in objects:
        obj.refresh_from_db()


# ---- the migration ---------------------------------------------------------


@pytest.mark.django_db
def test_virtual_observations_move_together_to_a_pose_of_their_own(world):
    lig, other_a, other_b = (world.compound(s) for s in ("CCO", "CCN", "CCC"))
    main = world.experimental(lig)
    member = world.experimental(lig)
    v1 = world.virtual(other_a)
    v2 = world.virtual(other_b)
    mixed = world.pose(main, member, v1, v2)

    separate_virtual_poses(django_apps, None)

    _reload(mixed, v1, v2)
    assert _members(mixed) == {main, member}
    assert mixed.main_site_observation == main
    # not split by compound
    assert v1.pose == v2.pose
    new = v1.pose
    assert new != mixed
    assert _members(new) == {v1, v2}
    assert new.main_site_observation == v1
    assert new.compound == other_a
    assert new.canon_site == mixed.canon_site
    assert new.display_name == v1.virtual_name


@pytest.mark.django_db
def test_virtual_main_moves_with_the_virtual_observations(world):
    lig = world.compound()
    v_main = world.virtual(lig)
    superseded = world.experimental(lig, superseded=True)
    current = world.experimental(lig)
    v_other = world.virtual(lig)
    mixed = world.pose(v_main, superseded, current, v_other)

    separate_virtual_poses(django_apps, None)

    _reload(mixed, v_main, v_other)
    # the oldest *current* experimental member takes over
    assert mixed.main_site_observation == current
    assert mixed.display_name == current.code
    assert _members(mixed) == {superseded, current}
    assert v_main.pose == v_other.pose != mixed
    assert v_main.pose.main_site_observation == v_main


@pytest.mark.django_db
def test_unmixed_poses_and_unposed_observations_are_left_alone(world):
    lig = world.compound()
    exp_main = world.experimental(lig)
    exp_pose = world.pose(exp_main, world.experimental(lig))
    v_main = world.virtual(lig)
    v_pose = world.pose(v_main, world.virtual(lig))
    unposed = world.virtual(lig)
    before = {p.pk: _members(p) for p in (exp_pose, v_pose)}

    separate_virtual_poses(django_apps, None)

    assert Pose.objects.count() == 2
    assert {p.pk: _members(p) for p in (exp_pose, v_pose)} == before
    unposed.refresh_from_db()
    assert unposed.pose is None


@pytest.mark.django_db
def test_running_twice_changes_nothing_more(world):
    lig = world.compound()
    world.pose(world.experimental(lig), world.virtual(lig), world.virtual(lig))

    separate_virtual_poses(django_apps, None)
    after_first = sorted(SiteObservation.objects.values_list("pk", "pose_id"))
    separate_virtual_poses(django_apps, None)

    assert Pose.objects.count() == 2
    assert sorted(SiteObservation.objects.values_list("pk", "pose_id")) == after_first


@pytest.mark.django_db
def test_current_orphans_get_a_pose_each(world):
    lig = world.compound()
    exp_a = world.experimental(lig)
    exp_b = world.experimental(lig)
    virt = world.virtual(lig)

    pose_orphans(django_apps, None)

    _reload(exp_a, exp_b, virt)
    # one pose per observation, even with the same canon site and compound
    assert len({exp_a.pose, exp_b.pose, virt.pose}) == 3
    for so in (exp_a, exp_b, virt):
        assert _members(so.pose) == {so}
        assert so.pose.main_site_observation == so
        assert so.pose.canon_site == world.canon_site
        assert so.pose.compound == lig
    assert exp_a.pose.display_name == exp_a.code
    assert virt.pose.display_name == virt.virtual_name


@pytest.mark.django_db
def test_virtual_orphan_takes_canon_site_from_its_reference(world):
    lig = world.compound()
    ref = world.experimental(lig)
    world.pose(ref)
    virt = world.virtual(lig, virtual_ref_observation=ref)
    SiteObservation.objects.filter(pk=virt.pk).update(canon_site_conf=None)

    pose_orphans(django_apps, None)

    virt.refresh_from_db()
    assert virt.pose.canon_site == world.canon_site
    assert _members(virt.pose) == {virt}


@pytest.mark.django_db
def test_orphans_that_cannot_have_a_pose_are_left_alone(world):
    lig = world.compound()
    superseded = world.experimental(lig, superseded=True)
    no_cmpd = world.experimental(lig)
    SiteObservation.objects.filter(pk=no_cmpd.pk).update(cmpd=None)
    no_site = world.virtual(lig)
    SiteObservation.objects.filter(pk=no_site.pk).update(canon_site_conf=None)

    pose_orphans(django_apps, None)

    assert Pose.objects.count() == 0
    _reload(superseded, no_cmpd, no_site)
    assert superseded.pose is None
    assert no_cmpd.pose is None
    assert no_site.pose is None


@pytest.mark.django_db
def test_posed_observations_are_untouched_by_orphan_posing(world):
    lig = world.compound()
    main = world.experimental(lig)
    pose = world.pose(main, world.experimental(lig))
    before = _members(pose)

    pose_orphans(django_apps, None)
    pose_orphans(django_apps, None)

    assert Pose.objects.count() == 1
    assert _members(pose) == before


# ---- the loader ------------------------------------------------------------


def _generate_poses(target):
    loader = TargetLoader.__new__(TargetLoader)
    loader.target = target
    loader._generate_poses()  # pylint: disable=protected-access


@pytest.mark.django_db
def test_loader_leaves_unposed_virtual_observations_alone(world):
    # same canon site and compound: one pose group, were it not virtual
    lig = world.compound()
    exp = world.experimental(lig)
    v = world.virtual(lig)

    _generate_poses(world.target)

    _reload(exp, v)
    assert exp.pose is not None
    assert v.pose is None


@pytest.mark.django_db
def test_loader_does_not_put_experimental_observations_in_a_virtual_pose(world):
    # the virtual pose matches the group's canon site and compound
    lig = world.compound()
    v = world.virtual(lig)
    v_pose = world.pose(v)
    exp = world.experimental(lig)

    _generate_poses(world.target)

    _reload(exp, v)
    assert v.pose == v_pose
    assert _members(v_pose) == {v}
    assert exp.pose is not None and exp.pose != v_pose
    assert exp.pose.main_site_observation == exp


@pytest.mark.django_db
def test_loader_still_joins_an_existing_experimental_pose(world):
    lig = world.compound()
    first = world.experimental(lig)
    exp_pose = world.pose(first)
    second = world.experimental(lig)

    _generate_poses(world.target)

    second.refresh_from_db()
    assert second.pose == exp_pose
