"""The data migration restoring ``virtual_ref_observation``.

Computed-set uploads between the LHS/RHS unification and the fix did not store
the observation ``ref_pdb`` resolved to. The migration finds it again from
what was copied from it: the experiment's pdb file, the canon site conformer
and the crystal form site.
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
    SiteObservation,
)

resolve_virtual_ref_observation = importlib.import_module(
    "viewer.migrations.0180_resolve_virtual_ref_observation"
).resolve_virtual_ref_observation


@pytest.fixture
def world(user, make_project, make_target, make_canon_site_conf):
    project = make_project("proposal", members=[user])
    target = make_target(project, title="Ref")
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
    computed_set = ComputedSet.objects.create(
        name="cset", target=target, owner_user=user
    )
    compound = Compound.objects.create(project=project, smiles="CCO", inchi="InChI=CCO")
    counter = iter(range(1, 1000))

    def experiment(crystal):
        return Experiment.objects.create(
            experiment_upload=upload,
            code=f"Ref-{crystal}",
            pdb_info=f"crystallographic_files/{crystal}.pdb",
        )

    def experimental(exp, code, conf=None):
        # also gives the experiment a crystal form and a site in it
        own_conf = make_canon_site_conf(exp)
        conf = conf or own_conf
        return SiteObservation.objects.create(
            code=code,
            experiment=exp,
            canon_site_conf=conf,
            xtalform_site=exp.xtalform.xtalformsite_set.get(canon_site=conf.canon_site),
            cmpd=compound,
            smiles="CCO",
        )

    def virtual(ref=None, pdb_info=None, **fields):
        # what the loader copied from the reference observation
        if ref is not None:
            fields.setdefault("canon_site_conf", ref.canon_site_conf)
            fields.setdefault("xtalform_site", ref.xtalform_site)
            pdb_info = ref.experiment.pdb_info
        so = SiteObservation.objects.create(
            virtual_name=f"v{next(counter)}a",
            virtual_pdb_info=pdb_info,
            cmpd=compound,
            smiles="CCO",
            **fields,
        )
        computed_set.site_observations.add(so)
        return so

    return SimpleNamespace(
        experiment=experiment, experimental=experimental, virtual=virtual
    )


def _ref(so):
    so.refresh_from_db()
    return so.virtual_ref_observation


@pytest.mark.django_db
def test_unique_match_is_stored(world):
    exp = world.experiment("x0001")
    ref = world.experimental(exp, "x0001a")
    # same crystal form site, other conformer: not a match
    world.experimental(exp, "x0001b")
    # same canon site conformer, other pdb: not a match
    other_exp = world.experiment("x0002")
    world.experimental(other_exp, "x0002a", conf=ref.canon_site_conf)
    v = world.virtual(ref)

    resolve_virtual_ref_observation(django_apps, None)

    assert _ref(v) == ref


@pytest.mark.django_db
def test_ambiguous_match_is_left_alone(world):
    exp = world.experiment("x0001")
    ref = world.experimental(exp, "x0001a")
    world.experimental(exp, "x0001b", conf=ref.canon_site_conf)
    v = world.virtual(ref)

    resolve_virtual_ref_observation(django_apps, None)

    assert _ref(v) is None


@pytest.mark.django_db
def test_uploaded_pdb_reference_is_left_alone(world):
    exp = world.experiment("x0001")
    world.experimental(exp, "x0001a")
    v = world.virtual(pdb_info="computed_set_data/x0001#abc.pdb_def")

    resolve_virtual_ref_observation(django_apps, None)

    assert _ref(v) is None


@pytest.mark.django_db
def test_existing_reference_is_kept(world):
    exp = world.experiment("x0001")
    ref = world.experimental(exp, "x0001a")
    stored = world.experimental(world.experiment("x0002"), "x0002a")
    v = world.virtual(ref, virtual_ref_observation=stored)

    resolve_virtual_ref_observation(django_apps, None)

    assert _ref(v) == stored
