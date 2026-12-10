"""The data migration giving converted scores their computed set (m2ms-2478).

0149 turned the old score values into Results without the set they came
from, so the design review export (scores of the source set only) left
them out. A design in one set gets that set; a design in several has each
result matched by property and value to a set's written SDF.
"""
# pylint: disable=redefined-outer-name,unused-argument
import importlib
from pathlib import Path
from types import SimpleNamespace

import pytest
from django.apps import apps as django_apps
from rdkit import Chem

from viewer.models import (
    Compound,
    ComputedSet,
    Result,
    ResultProperty,
    ResultValueDataType,
    SiteObservation,
)

backfill_result_computed_set = importlib.import_module(
    "viewer.migrations.0182_backfill_result_computed_set"
).backfill_result_computed_set

MOLBLOCK = Chem.MolToMolBlock(Chem.MolFromSmiles("CCO"))


def _record(name, **props) -> str:
    """One molecule of an SDF; a list value writes the property repeatedly."""
    lines = [name, *MOLBLOCK.splitlines()[1:]]
    for key, values in props.items():
        for value in values if isinstance(values, list) else [values]:
            lines += [f">  <{key}>", value, ""]
    return "\n".join(lines) + "\n$$$$\n"


HEADER = _record("ver_1.2", ref_mols="inspiration codes", ref_pdb="reference")


def _design_record(name, identifier, **scores) -> str:
    return _record(
        name,
        ref_mols="x0001a",
        ref_pdb="x0001a",
        target_identifier=identifier,
        **scores,
    )


@pytest.fixture
def world(user, make_project, make_target, tmp_path):
    project = make_project("proposal", members=[user])
    target = make_target(project, title="Scores")
    compound = Compound.objects.create(project=project, smiles="CCO", inchi="InChI=CCO")
    properties: dict = {}

    def computed_set(name, *records):
        path = tmp_path / f"{name}.sdf"
        path.write_text(HEADER + "".join(records), encoding="utf-8")
        return ComputedSet.objects.create(
            name=name,
            target=target,
            owner_user=user,
            written_sdf_filename=str(path),
        )

    def design(virtual_name, *csets):
        so = SiteObservation.objects.create(
            virtual_name=virtual_name,
            virtual_molecule_name=virtual_name,
            cmpd=compound,
            smiles="CCO",
        )
        for cset in csets:
            cset.site_observations.add(so)
        return so

    def converted(so, name, raw_value):
        """A result as 0149 made it: no computed set."""
        if name not in properties:
            properties[name] = ResultProperty.objects.create(
                result_property=name,
                target=target,
                data_type=ResultValueDataType.objects.get(data_type="text"),
            )
        return Result.objects.create(
            site_observation=so, result_property=properties[name], raw_value=raw_value
        )

    return SimpleNamespace(
        computed_set=computed_set, design=design, converted=converted
    )


def _sets(*results) -> list:
    return [Result.objects.get(pk=k.pk).computed_set_id for k in results]


@pytest.mark.django_db
def test_design_in_one_set_gets_that_set_without_its_file(world):
    cset = world.computed_set("cset")
    Path(cset.written_sdf_filename).unlink()
    v1 = world.design("v1a", cset)
    results = [world.converted(v1, "ddG", "-1.0"), world.converted(v1, "note", "x")]

    backfill_result_computed_set(django_apps, None)

    assert _sets(*results) == [cset.pk, cset.pk]


@pytest.mark.django_db
def test_design_in_two_sets_matched_by_written_values(world):
    # the old upload kept one molecule per name, each upload added its
    # scores to it; numerical scores were stored as floats
    first = world.computed_set(
        "first", _design_record("a", "v1a", SLURM_JOB_ID="350563", csv_name="pure")
    )
    second = world.computed_set(
        "second", _design_record("b", "v1a", SLURM_JOB_ID="350567", csv_name="impure")
    )
    v1 = world.design("v1a", first, second)
    job_1 = world.converted(v1, "SLURM_JOB_ID", "350563.0")
    job_2 = world.converted(v1, "SLURM_JOB_ID", "350567.0")
    csv_1 = world.converted(v1, "csv_name", "pure")
    csv_2 = world.converted(v1, "csv_name", "impure")

    backfill_result_computed_set(django_apps, None)

    assert _sets(job_1, job_2, csv_1, csv_2) == [
        first.pk,
        second.pk,
        first.pk,
        second.pk,
    ]


@pytest.mark.django_db
def test_value_in_two_sets_is_left(world):
    # either set could have it
    first = world.computed_set("first", _design_record("a", "v1a", mode="expansion"))
    second = world.computed_set("second", _design_record("a", "v1a", mode="expansion"))
    v1 = world.design("v1a", first, second)
    results = [world.converted(v1, "mode", "expansion") for _ in range(2)]

    backfill_result_computed_set(django_apps, None)

    assert _sets(*results) == [None, None]


@pytest.mark.django_db
def test_repeated_names_in_a_set_match_their_own_designs(world):
    # the upload wrote target_identifier into the first molecule with the
    # name, once for each
    first = world.computed_set(
        "first",
        _record(
            "same",
            ref_mols="x0001a",
            ref_pdb="x0001a",
            target_identifier=["v1a", "v2a"],
            score="1",
        ),
        _record("same", ref_mols="x0001a", ref_pdb="x0001a", score="2"),
    )
    second = world.computed_set("second")
    v1 = world.design("v1a", first, second)
    v2 = world.design("v2a", first, second)
    r1 = world.converted(v1, "score", "1")
    r2 = world.converted(v2, "score", "2")
    # in neither file
    stray = world.converted(v2, "score", "1")

    backfill_result_computed_set(django_apps, None)

    assert _sets(r1, r2, stray) == [first.pk, first.pk, None]


@pytest.mark.django_db
def test_results_with_a_set_are_left_alone(world):
    first = world.computed_set("first", _design_record("a", "v1a", score="1"))
    second = world.computed_set("second", _design_record("a", "v1a", score="1"))
    only = world.computed_set("only")
    v1 = world.design("v1a", first, second)
    v2 = world.design("v2a", only)
    stored = world.converted(v1, "score", "1")
    stored.computed_set = second
    stored.save()
    elsewhere = world.converted(v2, "score", "1")
    elsewhere.computed_set = first
    elsewhere.save()

    backfill_result_computed_set(django_apps, None)

    assert _sets(stored, elsewhere) == [second.pk, first.pk]


@pytest.mark.django_db
def test_missing_file_is_logged(world, caplog):
    first = world.computed_set("first", _design_record("a", "v1a", score="1"))
    second = world.computed_set("second", _design_record("a", "v1a", score="2"))
    Path(first.written_sdf_filename).unlink()
    v1 = world.design("v1a", first, second)
    r1 = world.converted(v1, "score", "1")
    r2 = world.converted(v1, "score", "2")

    backfill_result_computed_set(django_apps, None)

    # score 2 is in the second set's file, but could be in the first's too
    assert _sets(r1, r2) == [None, None]
    assert "no written SDF" in caplog.text
    assert "a set's SDF is missing: 2" in caplog.text


@pytest.mark.django_db
def test_more_results_than_written_values_are_left(world, caplog):
    # one of the two came from somewhere else
    first = world.computed_set("first", _design_record("a", "v1a", score="1"))
    second = world.computed_set("second", _design_record("a", "v1a", score="2"))
    v1 = world.design("v1a", first, second)
    results = [world.converted(v1, "score", "1") for _ in range(2)]
    other = world.converted(v1, "score", "2")

    backfill_result_computed_set(django_apps, None)

    assert _sets(*results, other) == [None, None, second.pk]
    assert "more results than the SDF has values: 2" in caplog.text


@pytest.mark.django_db
def test_identifiers_not_adding_up_to_molecules_are_not_used(world):
    # two molecules named "same", one identifier: which one is it?
    first = world.computed_set(
        "first",
        _record(
            "same",
            ref_mols="x0001a",
            ref_pdb="x0001a",
            target_identifier="v1a",
            score="1",
        ),
        _record("same", ref_mols="x0001a", ref_pdb="x0001a", score="2"),
    )
    second = world.computed_set("second")
    v1 = world.design("v1a", first, second)
    results = [world.converted(v1, "score", "1"), world.converted(v1, "score", "2")]

    backfill_result_computed_set(django_apps, None)

    assert _sets(*results) == [None, None]
