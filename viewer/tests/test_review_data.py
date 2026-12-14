"""Tests for the Design Review bulk reads (m2ms-2474).

GET api/targets/{id}/review-scores/ and api/targets/{id}/review-grades/:
everything the review needs for one target in one unpaginated response,
only that target's data, readable by whoever can see the target.
"""

from datetime import datetime, timedelta, timezone

import pytest
from rest_framework.pagination import LimitOffsetPagination

from viewer.models import (
    Compound,
    ComputedSet,
    ComputedSetSiteObservation,
    Experiment,
    ExperimentUpload,
    QualityStatusType,
    Result,
    ResultProperty,
    ResultValueDataType,
    ResultValueModifier,
    SiteObservation,
    SiteObservationQualityStatus,
)

# pylint: disable=redefined-outer-name,unused-argument

WHEN = datetime(2026, 12, 1, tzinfo=timezone.utc)


def scores_url(target):
    return f"/api/targets/{target.pk}/review-scores/"


def grades_url(target):
    return f"/api/targets/{target.pk}/review-grades/"


def _cset(target, user, name):
    return ComputedSet.objects.create(
        name=name,
        target=target,
        owner_user=user,
        submitted_sdf=f"computed_set_data/{name}.sdf",
        upload_datetime=WHEN,
    )


def _design(name, *csets):
    so = SiteObservation.objects.create(smiles="CCO", virtual_name=name)
    for cset in csets:
        ComputedSetSiteObservation.objects.create(
            computed_set=cset, site_observation=so
        )
    return so


def _crystal(target, user, code):
    upload = ExperimentUpload.objects.create(
        project=target.project,
        target=target,
        committer=user,
        commit_datetime=WHEN,
        upload_version=1,
    )
    experiment = Experiment.objects.create(experiment_upload=upload, code=code)
    return SiteObservation.objects.create(code=code, smiles="C", experiment=experiment)


def _property(target, name, data_type="float", unit=None):
    return ResultProperty.objects.create(
        result_property=name,
        unit=unit,
        target=target,
        data_type=ResultValueDataType.objects.get(data_type=data_type),
    )


def _status(so, status, when, user=None, main=False, comment=""):
    return SiteObservationQualityStatus.objects.create(
        site_observation=so,
        status=QualityStatusType.objects.get(status=status),
        timestamp=when,
        user=user,
        main_status=main,
        comment=comment,
    )


@pytest.fixture
def two_targets(user, make_project, make_target):
    """Targets A and B, both readable by the user, sharing a compound and
    a score name."""
    a = make_target(make_project("proposal-a", members=[user]), title="A")
    b = make_target(make_project("proposal-b", members=[user]), title="B")
    for target in (a, b):
        target.cset = _cset(target, user, f"set-{target.title}")
        target.design = _design(f"design-{target.title}", target.cset)
        target.energy = _property(target, "Energy", unit="kcal/mol")
    a.compound = Compound.objects.create(smiles="CCO", project=a.project)
    return a, b


def _ids(rows):
    return {row["id"] for row in rows}


# --- scores ---------------------------------------------------------------


@pytest.mark.django_db
def test_scores_only_from_the_requested_target(authenticated_client, two_targets):
    a, b = two_targets
    a_result = Result.objects.create(
        site_observation=a.design,
        compound=a.compound,
        computed_set=a.cset,
        result_property=a.energy,
        raw_value="-1.5",
        float_value=-1.5,
    )
    # same compound, same score name, other target
    Result.objects.create(
        site_observation=b.design,
        compound=a.compound,
        computed_set=b.cset,
        result_property=b.energy,
        raw_value="-2.5",
        float_value=-2.5,
    )

    response = authenticated_client.get(scores_url(a))

    assert response.status_code == 200
    assert response.data["target_id"] == a.pk
    assert _ids(response.data["definitions"]) == {a.energy.pk}
    assert _ids(response.data["records"]) == {a_result.pk}


@pytest.mark.django_db
def test_score_record_and_definition_fields(authenticated_client, two_targets):
    a, _ = two_targets
    result = Result.objects.create(
        site_observation=a.design,
        computed_set=a.cset,
        result_property=a.energy,
        raw_value="0.0",
        float_value=0.0,
    )

    response = authenticated_client.get(scores_url(a))

    assert response.data["definitions"] == [
        {
            "id": a.energy.pk,
            "result_property": "Energy",
            "data_type": "float",
            "unit": "kcal/mol",
        }
    ]
    assert response.data["records"] == [
        {
            "id": result.pk,
            "result_property": a.energy.pk,
            "site_observation": a.design.pk,
            "compound": None,
            "computed_set": a.cset.pk,
            "result_upload": None,
            "experiment": None,
            "raw_value": "0.0",
            # zero, not null
            "float_value": 0.0,
            "int_value": None,
            "text_value": None,
            "link_value": None,
            "numeric_modifier": None,
            "parsing_error": False,
        }
    ]


@pytest.mark.django_db
def test_scores_from_every_source(authenticated_client, user, two_targets):
    a, _ = two_targets
    ic50 = _property(a, "IC50", unit="uM")
    # a design in a second set: one result per set, both kept
    second = _cset(a, user, "second")
    ComputedSetSiteObservation.objects.create(
        computed_set=second, site_observation=a.design
    )
    expected = {
        Result.objects.create(
            site_observation=a.design,
            computed_set=a.cset,
            result_property=a.energy,
            raw_value="-1",
            float_value=-1.0,
        ).pk,
        Result.objects.create(
            site_observation=a.design,
            computed_set=second,
            result_property=a.energy,
            raw_value="-3",
            float_value=-3.0,
        ).pk,
        # assay upload: compound only, qualified value
        Result.objects.create(
            compound=a.compound,
            computed_set=a.cset,
            result_property=ic50,
            raw_value=">10",
            float_value=10.0,
            numeric_modifier=ResultValueModifier.objects.get(modifier=">"),
        ).pk,
        # left without its set by the tag revert, 0182 couldn't tell
        Result.objects.create(
            site_observation=a.design,
            result_property=a.energy,
            raw_value="-2",
            float_value=-2.0,
        ).pk,
    }

    response = authenticated_client.get(scores_url(a))

    records = response.data["records"]
    assert [r["id"] for r in records] == sorted(expected)
    qualified = next(r for r in records if r["result_property"] == ic50.pk)
    assert qualified["site_observation"] is None
    assert qualified["numeric_modifier"] == ">"


@pytest.mark.django_db
def test_score_of_another_targets_set_is_not_returned(
    authenticated_client, two_targets
):
    # the property says A, the set says B: ownership can't be established
    a, b = two_targets
    Result.objects.create(
        site_observation=b.design,
        computed_set=b.cset,
        result_property=a.energy,
        raw_value="1",
    )

    response = authenticated_client.get(scores_url(a))

    assert response.data["records"] == []


@pytest.mark.django_db
def test_definitions_without_values(authenticated_client, two_targets):
    a, _ = two_targets

    response = authenticated_client.get(scores_url(a))

    assert response.status_code == 200
    assert _ids(response.data["definitions"]) == {a.energy.pk}
    assert response.data["records"] == []


# --- grades ---------------------------------------------------------------


@pytest.mark.django_db
def test_grades_of_crystals_and_designs(
    authenticated_client, user, make_user, two_targets
):
    a, b = two_targets
    crystal = _crystal(a, user, "A-x0001")
    # in two of A's sets: its grades still come once each
    ComputedSetSiteObservation.objects.create(
        computed_set=_cset(a, user, "second"), site_observation=a.design
    )
    reviewer = make_user("reviewer")
    older_main = _status(a.design, "GOOD", WHEN, user, main=True, comment="fine")
    newer_personal = _status(a.design, "BAD", WHEN + timedelta(hours=1), reviewer)
    auto = _status(crystal, "NONE", WHEN - timedelta(days=1))
    auto.auto_assigned = True
    auto.save()
    _status(b.design, "GOOD", WHEN, user)

    response = authenticated_client.get(grades_url(a))

    assert response.status_code == 200
    assert response.data["target_id"] == a.pk
    results = response.data["results"]
    # newest first
    assert [r["id"] for r in results] == [newer_personal.pk, older_main.pk, auto.pk]
    assert results[1] == {
        "id": older_main.pk,
        "site_observation": a.design.pk,
        "status": "GOOD",
        "main_status": True,
        "user": user.pk,
        "username": user.username,
        "first_name": user.first_name,
        "last_name": user.last_name,
        "timestamp": older_main.timestamp,
        "auto_assigned": False,
        "comment": "fine",
    }
    assert results[2]["user"] is None
    assert results[2]["auto_assigned"] is True


@pytest.mark.django_db
def test_grades_with_the_same_timestamp_newest_id_first(
    authenticated_client, user, two_targets
):
    a, _ = two_targets
    first = _status(a.design, "GOOD", WHEN, user)
    second = _status(a.design, "BAD", WHEN, user)

    response = authenticated_client.get(grades_url(a))

    assert [r["id"] for r in response.data["results"]] == [second.pk, first.pk]


@pytest.mark.django_db
def test_reading_grades_changes_nothing(authenticated_client, user, two_targets):
    a, _ = two_targets
    main = _status(a.design, "GOOD", WHEN, user, main=True)
    latest = _status(a.design, "BAD", WHEN + timedelta(hours=1), user)

    for _ in range(2):
        assert authenticated_client.get(grades_url(a)).status_code == 200

    main.refresh_from_db()
    latest.refresh_from_db()
    assert main.main_status is True
    assert latest.main_status is False


# --- access and delivery --------------------------------------------------


@pytest.mark.django_db
@pytest.mark.parametrize("url", [scores_url, grades_url])
def test_anonymous_reads_public_target(api_client, make_project, make_target, url):
    target = make_target(make_project("public", open_to_public=True), title="Open")

    response = api_client.get(url(target))

    assert response.status_code == 200
    assert response.data["target_id"] == target.pk


@pytest.mark.django_db
@pytest.mark.parametrize("url", [scores_url, grades_url])
def test_private_target_is_not_found(
    api_client, authenticated_client, make_project, make_target, url
):
    target = make_target(make_project("private"), title="Closed")

    assert api_client.get(url(target)).status_code == 404
    assert authenticated_client.get(url(target)).status_code == 404


@pytest.mark.django_db
@pytest.mark.parametrize("path", ["review-scores", "review-grades"])
def test_missing_target_is_not_found(authenticated_client, path):
    assert authenticated_client.get(f"/api/targets/999999/{path}/").status_code == 404


@pytest.mark.django_db
def test_empty_target_succeeds(authenticated_client, user, make_project, make_target):
    target = make_target(make_project("empty", members=[user]), title="Empty")

    scores = authenticated_client.get(scores_url(target))
    grades = authenticated_client.get(grades_url(target))

    assert scores.status_code == 200
    assert scores.data["definitions"] == []
    assert scores.data["records"] == []
    assert grades.status_code == 200
    assert grades.data["results"] == []


@pytest.mark.django_db
def test_not_paginated(authenticated_client, user, monkeypatch, two_targets):
    a, _ = two_targets
    monkeypatch.setattr(LimitOffsetPagination, "default_limit", 1)
    for i in range(3):
        _property(a, f"score{i}")
        Result.objects.create(
            site_observation=a.design,
            computed_set=a.cset,
            result_property=a.energy,
            raw_value=str(i),
        )
        _status(a.design, "GOOD", WHEN + timedelta(minutes=i), user)

    scores = authenticated_client.get(scores_url(a))
    grades = authenticated_client.get(grades_url(a))

    assert len(scores.data["definitions"]) == 4
    assert len(scores.data["records"]) == 3
    assert len(grades.data["results"]) == 3
