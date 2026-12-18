"""Writes to /api/poses/ (m2ms/fragalysis-frontend#2462).

``PoseSerializer`` checks the writer's proposal membership through
``ValidateProjectMixin``, following ``PoseView.filter_permissions``
(``compound__project``). Since ``Compound.project`` became a ForeignKey that
path ends in a single Project rather than a many-to-many manager, and the
mixin called ``.values_list()`` on it - every pose write was a 500. That broke
"set main observation", "new pose from selection" and moving an observation
between poses on the LHS.
"""

# Fixtures legitimately reuse their names as arguments - standard pytest
# pattern that pylint misreads.
# pylint: disable=redefined-outer-name
from datetime import datetime, timezone

import pytest

from viewer.models import (
    CanonSite,
    CanonSiteConf,
    Compound,
    Experiment,
    ExperimentUpload,
    Pose,
    SiteObservation,
    Xtalform,
    XtalformSite,
)

_ENDPOINT = "/api/poses/"


@pytest.fixture
def member(make_user):
    return make_user("member")


@pytest.fixture
def outsider(make_user):
    return make_user("outsider")


@pytest.fixture
def graph(settings, member, make_project, make_target):
    """One pose holding two observations of one compound in one canon site,
    plus a third observation of the same compound and site in its own pose.
    """
    settings.TA_AUTH_SERVICE = ""
    project = make_project("lb12345-1", members=[member])
    target = make_target(project, title="Mpro")

    xtalform = Xtalform.objects.create(name="xf1")
    canon_site = CanonSite.objects.create(
        name="cs1", residues=[], version=1, canon_site_num=1
    )
    conf_site = CanonSiteConf.objects.create(
        name="csc1", canon_site=canon_site, residues=[], version=1
    )
    xtalform_site = XtalformSite.objects.create(
        xtalform_site_id="xs1",
        xtalform=xtalform,
        canon_site=canon_site,
        lig_chain="A",
        residues=[],
        version=1,
    )
    compound = Compound.objects.create(
        smiles="CCO", inchi="InChI=1S/C2H6O", project=project
    )
    upload = ExperimentUpload.objects.create(
        project=project,
        target=target,
        committer=member,
        commit_datetime=datetime(2026, 1, 1, tzinfo=timezone.utc),
        upload_data_dir="upload_1",
        upload_version=1,
        data_version_major=3,
        data_version_minor=1,
    )
    experiment = Experiment.objects.create(
        experiment_upload=upload, code="Mpro-x0001", xtalform=xtalform
    )

    def obs(code, seq_id, pose):
        return SiteObservation.objects.create(
            code=code,
            longcode=f"{code}_long",
            experiment=experiment,
            cmpd=compound,
            xtalform_site=xtalform_site,
            canon_site_conf=conf_site,
            pose=pose,
            seq_id=seq_id,
            chain_id="A",
            altloc="0",
            smiles="CCO",
            version=1,
        )

    pose = Pose.objects.create(
        canon_site=canon_site, compound=compound, display_name="Mpro-x0001a"
    )
    first = obs("Mpro-x0001a", 501, pose)
    second = obs("Mpro-x0001b", 502, pose)
    pose.main_site_observation = first
    pose.save()

    other_pose = Pose.objects.create(
        canon_site=canon_site, compound=compound, display_name="Mpro-x0001c"
    )
    third = obs("Mpro-x0001c", 503, other_pose)
    other_pose.main_site_observation = third
    other_pose.save()

    conf_site.ref_site_observation = first
    conf_site.save()
    canon_site.ref_conf_site = conf_site
    canon_site.save()

    return {
        "pose": pose,
        "other_pose": other_pose,
        "first": first,
        "second": second,
        "third": third,
        "compound": compound,
        "canon_site": canon_site,
    }


def test_member_sets_main_observation_with_partial_patch(api_client, member, graph):
    api_client.force_authenticate(user=member)
    pose = graph["pose"]

    response = api_client.patch(
        f"{_ENDPOINT}{pose.id}/",
        {"main_site_observation": graph["second"].id},
        format="json",
    )

    assert response.status_code == 200, response.content
    pose.refresh_from_db()
    assert pose.main_site_observation == graph["second"]


def test_member_sets_main_observation_with_full_patch(api_client, member, graph):
    api_client.force_authenticate(user=member)
    pose = graph["pose"]

    response = api_client.patch(
        f"{_ENDPOINT}{pose.id}/",
        {
            "compound": graph["compound"].id,
            "canon_site": graph["canon_site"].id,
            "site_observations": [graph["first"].id, graph["second"].id],
            "main_site_observation": graph["second"].id,
        },
        format="json",
    )

    assert response.status_code == 200, response.content
    pose.refresh_from_db()
    assert pose.main_site_observation == graph["second"]


def test_member_creates_pose_from_selection(api_client, member, graph):
    api_client.force_authenticate(user=member)

    response = api_client.post(
        _ENDPOINT,
        {
            "compound": graph["compound"].id,
            "canon_site": graph["canon_site"].id,
            "site_observations": [graph["second"].id],
            "display_name": "Mpro-x0001b",
        },
        format="json",
    )

    assert response.status_code == 201, response.content
    new_pose = Pose.objects.get(id=response.json()["id"])
    assert new_pose.main_site_observation == graph["second"]
    assert list(new_pose.site_observations.all()) == [graph["second"]]


def test_member_moves_observation_to_another_pose(api_client, member, graph):
    api_client.force_authenticate(user=member)
    other_pose = graph["other_pose"]

    response = api_client.patch(
        f"{_ENDPOINT}{other_pose.id}/",
        {"site_observations": [graph["third"].id, graph["second"].id]},
        format="json",
    )

    assert response.status_code == 200, response.content
    graph["second"].refresh_from_db()
    assert graph["second"].pose == other_pose


def test_outsider_cannot_create_pose(api_client, outsider, graph):
    api_client.force_authenticate(user=outsider)

    response = api_client.post(
        _ENDPOINT,
        {
            "compound": graph["compound"].id,
            "canon_site": graph["canon_site"].id,
            "site_observations": [graph["second"].id],
        },
        format="json",
    )

    assert response.status_code == 403, response.content
    graph["second"].refresh_from_db()
    assert graph["second"].pose == graph["pose"]


def test_member_takes_main_from_singleton_pose(api_client, member, graph):
    """Making another singleton pose's main this pose's main releases it.

    ``validate()`` allows it (the other pose would be left empty), but
    ``update()`` never deleted the other pose, so the one-to-one
    ``main_site_observation`` raised an IntegrityError (400).
    """
    api_client.force_authenticate(user=member)
    pose = graph["pose"]
    third = graph["third"]

    response = api_client.patch(
        f"{_ENDPOINT}{pose.id}/",
        {
            "site_observations": [graph["first"].id, graph["second"].id, third.id],
            "main_site_observation": third.id,
        },
        format="json",
    )

    assert response.status_code == 200, response.content
    pose.refresh_from_db()
    third.refresh_from_db()
    assert pose.main_site_observation == third
    assert third.pose == pose
    assert not Pose.objects.filter(id=graph["other_pose"].id).exists()


def test_partial_patch_moves_observation_in_and_makes_it_main(
    api_client, member, graph
):
    """``{main_site_observation: X}`` alone moves X into the pose too."""
    api_client.force_authenticate(user=member)
    other_pose = graph["other_pose"]
    second = graph["second"]

    response = api_client.patch(
        f"{_ENDPOINT}{other_pose.id}/",
        {"main_site_observation": second.id},
        format="json",
    )

    assert response.status_code == 200, response.content
    other_pose.refresh_from_db()
    second.refresh_from_db()
    assert other_pose.main_site_observation == second
    assert second.pose == other_pose
    assert set(other_pose.site_observations.all()) == {graph["third"], second}
    # the pose it left keeps its own main
    graph["pose"].refresh_from_db()
    assert graph["pose"].main_site_observation == graph["first"]


def test_partial_patch_takes_main_of_singleton_pose(api_client, member, graph):
    api_client.force_authenticate(user=member)
    pose = graph["pose"]
    third = graph["third"]

    response = api_client.patch(
        f"{_ENDPOINT}{pose.id}/",
        {"main_site_observation": third.id},
        format="json",
    )

    assert response.status_code == 200, response.content
    pose.refresh_from_db()
    third.refresh_from_db()
    assert pose.main_site_observation == third
    assert third.pose == pose
    assert not Pose.objects.filter(id=graph["other_pose"].id).exists()


def test_main_missing_from_explicit_observation_list_is_rejected(
    api_client, member, graph
):
    api_client.force_authenticate(user=member)
    pose = graph["pose"]

    response = api_client.patch(
        f"{_ENDPOINT}{pose.id}/",
        {
            "site_observations": [graph["first"].id, graph["second"].id],
            "main_site_observation": graph["third"].id,
        },
        format="json",
    )

    assert response.status_code == 400, response.content
    assert "main_site_observation" in response.json()
    graph["third"].refresh_from_db()
    assert graph["third"].pose == graph["other_pose"]


def test_main_of_another_compound_is_rejected(api_client, member, graph):
    api_client.force_authenticate(user=member)
    pose = graph["pose"]
    third = graph["third"]
    third.cmpd = Compound.objects.create(
        smiles="CCN", inchi="InChI=1S/C2H7N", project=graph["compound"].project
    )
    third.save()

    response = api_client.patch(
        f"{_ENDPOINT}{pose.id}/",
        {"main_site_observation": third.id},
        format="json",
    )

    assert response.status_code == 400, response.content
    pose.refresh_from_db()
    assert pose.main_site_observation == graph["first"]
    assert Pose.objects.filter(id=graph["other_pose"].id).exists()


def test_pose_write_clears_site_observation_cache(
    api_client, member, graph, monkeypatch
):
    """Moving observations changes their ``pose`` field, which the cached
    site-observation list exposes, so pose writes must clear that cache too.
    """
    cleared: list[tuple[str, ...]] = []
    monkeypatch.setattr(
        "viewer.views.clear_view_cache", lambda *prefixes: cleared.append(prefixes)
    )
    api_client.force_authenticate(user=member)

    response = api_client.patch(
        f"{_ENDPOINT}{graph['other_pose'].id}/",
        {"main_site_observation": graph["second"].id},
        format="json",
    )

    assert response.status_code == 200, response.content
    assert cleared == [("pose", "site-observation")]
