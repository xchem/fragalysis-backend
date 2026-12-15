"""The data migration restoring computed set inspirations (m2ms-2478).

The LHS/RHS unification copied inspirations onto the designs, 0157 dropped
that field without moving them to ComputedInspiration. The migration reads
them again from each set's written SDF.
"""
# pylint: disable=redefined-outer-name,unused-argument
import importlib
from datetime import datetime, timezone
from pathlib import Path
from types import SimpleNamespace

import pytest
from django.apps import apps as django_apps
from rdkit import Chem

from viewer.models import (
    Compound,
    ComputedInspiration,
    ComputedSet,
    Experiment,
    ExperimentUpload,
    SiteObservation,
)

backfill_computed_inspirations = importlib.import_module(
    "viewer.migrations.0181_backfill_computed_inspirations"
).backfill_computed_inspirations

MOLBLOCK = Chem.MolToMolBlock(Chem.MolFromSmiles("CCO"))


def _record(name, **props) -> str:
    """One molecule of an SDF; a list value writes the property repeatedly."""
    lines = [name, *MOLBLOCK.splitlines()[1:]]
    for key, values in props.items():
        for value in values if isinstance(values, list) else [values]:
            lines += [f">  <{key}>", value, ""]
    return "\n".join(lines) + "\n$$$$\n"


HEADER = _record(
    "ver_1.2", ref_mols="inspiration codes", ref_pdb="reference", method="m"
)


@pytest.fixture
def world(user, make_project, make_target, tmp_path, settings):
    settings.MEDIA_ROOT = str(tmp_path / "media")
    project = make_project("proposal", members=[user])
    target = make_target(project, title="Insp")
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
    compound = Compound.objects.create(project=project, smiles="CCO", inchi="InChI=CCO")
    counter = iter(range(1, 1000))

    def experimental(code, **fields):
        exp = Experiment.objects.create(
            experiment_upload=upload, code=f"Insp-{next(counter)}"
        )
        return SiteObservation.objects.create(
            code=code, experiment=exp, cmpd=compound, smiles="CCO", **fields
        )

    def computed_set(name, *records, path=None):
        path = Path(path or tmp_path / f"{name}.sdf")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(HEADER + "".join(records), encoding="utf-8")
        return ComputedSet.objects.create(
            name=name,
            target=target,
            owner_user=user,
            written_sdf_filename=str(path),
        )

    def design(virtual_name, molecule_name, *csets):
        so = SiteObservation.objects.create(
            virtual_name=virtual_name,
            virtual_molecule_name=molecule_name,
            cmpd=compound,
            smiles="CCO",
        )
        for cset in csets:
            cset.site_observations.add(so)
        return so

    return SimpleNamespace(
        experimental=experimental,
        computed_set=computed_set,
        design=design,
        media=Path(settings.MEDIA_ROOT),
    )


def _inspirations(so, cset) -> list[str]:
    return sorted(
        ComputedInspiration.objects.filter(
            site_observation=so, computed_set=cset
        ).values_list("computed_inspiration__code", flat=True)
    )


@pytest.mark.django_db
def test_inspirations_restored_per_set(world):
    world.experimental("x0001a")
    world.experimental("x0002a")
    cset = world.computed_set(
        "cset",
        _record(
            "mol1", ref_mols="x0001a, x0002a", ref_pdb="x0001a", target_identifier="v1a"
        ),
        _record("mol2", ref_mols="x0002a", ref_pdb="x0002a", target_identifier="v2a"),
    )
    v1 = world.design("v1a", "mol1", cset)
    v2 = world.design("v2a", "mol2", cset)

    backfill_computed_inspirations(django_apps, None)

    assert _inspirations(v1, cset) == ["x0001a", "x0002a"]
    assert _inspirations(v2, cset) == ["x0002a"]


@pytest.mark.django_db
def test_design_in_two_sets_gets_each_sets_inspirations(world):
    # the unification put designs in more than one set, their molecule
    # name is the one from the set they were made in
    world.experimental("x0001a")
    world.experimental("x0002a")
    first = world.computed_set(
        "first",
        _record("a", ref_mols="x0001a", ref_pdb="x0001a", target_identifier="v1a"),
    )
    second = world.computed_set(
        "second",
        _record(
            "other name", ref_mols="x0002a", ref_pdb="x0002a", target_identifier="v1a"
        ),
    )
    v1 = world.design("v1a", "a", first, second)

    backfill_computed_inspirations(django_apps, None)

    assert _inspirations(v1, first) == ["x0001a"]
    assert _inspirations(v1, second) == ["x0002a"]


@pytest.mark.django_db
def test_repeated_names_take_identifiers_in_file_order(world):
    # the upload wrote target_identifier into the first molecule with the
    # name, once for each; molecules it skipped got none
    world.experimental("x0001a")
    world.experimental("x0002a")
    world.experimental("x0003a")
    cset = world.computed_set(
        "cset",
        _record(
            "same",
            ref_mols="x0001a",
            ref_pdb="x0001a",
            target_identifier=["v1a", "v2a"],
        ),
        _record("same", ref_mols="x0003a", ref_pdb=""),
        _record("same", ref_mols="x0002a", ref_pdb="x0002a"),
    )
    v1 = world.design("v1a", "same", cset)
    v2 = world.design("v2a", "same", cset)

    backfill_computed_inspirations(django_apps, None)

    assert _inspirations(v1, cset) == ["x0001a"]
    assert _inspirations(v2, cset) == ["x0002a"]


@pytest.mark.django_db
def test_inspiration_lookup(world, caplog):
    # superseded since the upload, still what ref_mols named; a long code
    # as Squonk jobs write them; and one that doesn't exist
    world.experimental("x0001a", superseded=True)
    world.experimental("Insp-x0002a", longcode="A_B_1_v2")
    cset = world.computed_set(
        "cset",
        _record(
            "mol1",
            ref_mols="x0001a,A_B_1_2_extra,gone",
            ref_pdb="x0001a",
            target_identifier="v1a",
        ),
    )
    v1 = world.design("v1a", "mol1", cset)

    backfill_computed_inspirations(django_apps, None)

    assert _inspirations(v1, cset) == ["Insp-x0002a", "x0001a"]
    assert "inspirations not found: ['gone']" in caplog.text


@pytest.mark.django_db
def test_sets_with_inspirations_are_left_alone(world):
    old = world.experimental("x0001a")
    world.experimental("x0002a")
    cset = world.computed_set(
        "cset",
        _record("mol1", ref_mols="x0002a", ref_pdb="x0001a", target_identifier="v1a"),
    )
    v1 = world.design("v1a", "mol1", cset)
    ComputedInspiration.objects.create(
        site_observation=v1, computed_inspiration=old, computed_set=cset
    )

    backfill_computed_inspirations(django_apps, None)

    assert _inspirations(v1, cset) == ["x0001a"]


@pytest.mark.django_db
def test_file_found_in_this_media_root(world):
    # stored by a stack with another media root
    world.experimental("x0001a")
    cset = world.computed_set(
        "cset",
        _record("mol1", ref_mols="x0001a", ref_pdb="x0001a", target_identifier="v1a"),
        path=world.media / "computed_set_data" / "cset.sdf",
    )
    cset.written_sdf_filename = "/elsewhere/media/computed_set_data/cset.sdf"
    cset.save()
    v1 = world.design("v1a", "mol1", cset)

    backfill_computed_inspirations(django_apps, None)

    assert _inspirations(v1, cset) == ["x0001a"]


@pytest.mark.django_db
def test_missing_file_is_logged(world, caplog):
    world.experimental("x0001a")
    cset = world.computed_set(
        "cset",
        _record("mol1", ref_mols="x0001a", ref_pdb="x0001a", target_identifier="v1a"),
    )
    Path(cset.written_sdf_filename).unlink()
    v1 = world.design("v1a", "mol1", cset)

    backfill_computed_inspirations(django_apps, None)

    assert not _inspirations(v1, cset)
    assert "no written SDF" in caplog.text


@pytest.mark.django_db
def test_unmatched_molecule_is_logged(world, caplog):
    world.experimental("x0001a")
    cset = world.computed_set(
        "cset",
        _record("mol1", ref_mols="x0001a", ref_pdb="x0001a", target_identifier="v1a"),
        _record("mol2", ref_mols="x0001a", ref_pdb="x0001a", target_identifier="v9z"),
    )
    v1 = world.design("v1a", "mol1", cset)

    backfill_computed_inspirations(django_apps, None)

    assert _inspirations(v1, cset) == ["x0001a"]
    assert "1 molecules not matched to a design: ['v9z']" in caplog.text
