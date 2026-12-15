"""Tests for the design review export (POST api/design-review-export).

One SDF of the target's current designs: latest quality status and its
comment and reviewer, the tags of the design and of each inspiration,
scores (exact names) from the design's source computed set (the most
recently uploaded one it's in) and the export date. Exporting promotes each exported design's latest status to main.
"""

import json
from datetime import date, datetime, timedelta, timezone

import pytest
from rdkit import Chem

from viewer.models import (
    ComputedInspiration,
    ComputedSet,
    ComputedSetSiteObservation,
    QualityStatusType,
    Result,
    ResultProperty,
    ResultValueDataType,
    SiteObservation,
    SiteObservationQualityStatus,
    SiteObservationTag,
    TagCategory,
    Target,
)
from viewer.review_export import export_design_review

# pylint: disable=redefined-outer-name,unused-argument

URL = "/api/design-review-export/"
EXPORT_DATE = date(2026, 12, 3)
MOLBLOCK = Chem.MolToMolBlock(Chem.MolFromSmiles("CCO"))


@pytest.fixture
def media_root(settings, tmp_path):
    root = tmp_path / "media"
    (root / "computed_set_data").mkdir(parents=True)
    settings.MEDIA_ROOT = str(root)
    return root


@pytest.fixture
def review_target(user, make_project, make_target, media_root):
    """Two computed sets: 'older' holds a and b, 'newer' holds b and c."""
    project = make_project("reviewproposal", members=[user])
    target = make_target(project, title="Reviewed")

    now = datetime(2026, 11, 1, tzinfo=timezone.utc)
    older = ComputedSet.objects.create(
        name="older",
        target=target,
        owner_user=user,
        submitted_sdf="computed_set_data/older.sdf",
        upload_datetime=now,
    )
    newer = ComputedSet.objects.create(
        name="newer",
        target=target,
        owner_user=user,
        submitted_sdf="computed_set_data/newer.sdf",
        upload_datetime=now + timedelta(days=1),
    )

    designs = {}
    for name, csets in (("a", [older]), ("b", [older, newer]), ("c", [newer])):
        mol_rel = f"computed_set_data/{name}.mol"
        (media_root / mol_rel).write_text(MOLBLOCK)
        so = SiteObservation.objects.create(
            smiles="CCO",
            virtual_name=f"v{name}",
            virtual_molecule_name=f"design-{name}",
            virtual_ligand_mol=mol_rel,
        )
        for cset in csets:
            ComputedSetSiteObservation.objects.create(
                computed_set=cset, site_observation=so
            )
        designs[name] = so

    target.older = older
    target.newer = newer
    target.designs = designs
    return target


def _property(target, name):
    return ResultProperty.objects.create(
        result_property=name,
        target=target,
        data_type=ResultValueDataType.objects.get(data_type="float"),
    )


def _status(so, status, comment, when, user=None):
    return SiteObservationQualityStatus.objects.create(
        site_observation=so,
        status=QualityStatusType.objects.get(status=status),
        comment=comment,
        timestamp=when,
        user=user,
    )


def _export(target) -> dict[str, dict[str, str]]:
    """The export's molecules by _Name, as {field: value}."""
    sdf = export_design_review(target, EXPORT_DATE)
    supplier = Chem.SDMolSupplier()
    supplier.SetData(sdf)
    mols = {}
    for mol in supplier:
        props = mol.GetPropsAsDict(includePrivate=False)
        mols[mol.GetProp("_Name")] = {k: str(v) for k, v in props.items()}
    return mols


@pytest.mark.django_db
def test_exports_current_designs_with_source_upload(review_target):
    mols = _export(review_target)

    assert set(mols) == {"design-a", "design-b", "design-c"}
    # b is in both sets, the newer one is its source
    assert mols["design-a"]["source_upload"] == "older.sdf"
    assert mols["design-b"]["source_upload"] == "newer.sdf"
    assert mols["design-b"]["computed_set"] == "newer"
    assert mols["design-b"]["virtual_name"] == "vb"
    assert mols["design-b"]["fragalysis_id"] == str(review_target.designs["b"].pk)
    assert mols["design-b"]["export_date"] == "2026-12-03"


@pytest.mark.django_db
def test_undated_set_is_not_the_newest(review_target):
    # sets uploaded before upload_datetime was recorded have none, and
    # Postgres sorts nulls first when descending
    review_target.older.upload_datetime = None
    review_target.older.save()

    mols = _export(review_target)

    assert mols["design-a"]["source_upload"] == "older.sdf"
    assert mols["design-b"]["source_upload"] == "newer.sdf"


@pytest.mark.django_db
def test_design_removed_with_its_set_is_not_exported(review_target):
    review_target.designs["a"].delete()
    review_target.older.delete()

    assert set(_export(review_target)) == {"design-b", "design-c"}


@pytest.mark.django_db
def test_scores_come_from_the_source_set_only(review_target):
    score = _property(review_target, "ddG")
    b = review_target.designs["b"]
    Result.objects.create(
        site_observation=b,
        computed_set=review_target.older,
        result_property=score,
        raw_value="-1.0",
    )
    Result.objects.create(
        site_observation=b,
        computed_set=review_target.newer,
        result_property=score,
        raw_value="-2.0",
    )
    Result.objects.create(
        site_observation=review_target.designs["a"],
        computed_set=review_target.older,
        result_property=score,
        raw_value="-3.0",
    )

    mols = _export(review_target)

    assert mols["design-b"]["ddG"] == "-2.0"
    assert mols["design-a"]["ddG"] == "-3.0"
    assert "ddG" not in mols["design-c"]


def _observation(code):
    return SiteObservation.objects.create(code=code, smiles="C")


@pytest.mark.django_db
def test_inspirations_come_from_the_source_set_in_upload_order(review_target):
    b = review_target.designs["b"]
    x, y, z = (_observation(c) for c in ("x0001a", "x0002a", "x0003a"))
    # b is in both sets with different inspirations, newer is its source
    for so, insp, cset in (
        (b, x, review_target.older),
        (b, z, review_target.newer),
        (b, y, review_target.newer),
    ):
        ComputedInspiration.objects.create(
            site_observation=so, computed_inspiration=insp, computed_set=cset
        )

    mols = _export(review_target)

    assert mols["design-b"]["ref_mols"] == "x0003a,x0002a"
    assert mols["design-a"]["ref_mols"] == ""


def _tag(target, category, name, *observations, prefix=None):
    so_tag = SiteObservationTag.objects.create(
        tag=name,
        tag_prefix=prefix,
        upload_name=name,
        category=TagCategory.objects.get_or_create(category=category)[0],
        target=target,
    )
    so_tag.site_observations.add(*observations)
    return so_tag


@pytest.mark.django_db
def test_design_tags_are_listed_in_one_field(review_target):
    a, b = review_target.designs["a"], review_target.designs["b"]
    _tag(review_target, "Series", "S1", a)
    # all tags for now, the frontend's label with the prefix
    _tag(review_target, "CanonSites", "Pocket", a, prefix="1a")
    _tag(review_target, "Other", "Mine", a, b)
    # another target's tag of the same name isn't the target's
    other = Target.objects.create(title="Other", project=review_target.project)
    _tag(other, "Other", "Theirs", a)

    mols = _export(review_target)

    # by category, then label
    assert mols["design-a"]["design_tags"] == "1a - Pocket,Mine,S1"
    assert mols["design-b"]["design_tags"] == "Mine"
    assert mols["design-c"]["design_tags"] == ""


@pytest.mark.django_db
def test_inspiration_tags_are_one_json_field_in_ref_mols_order(review_target):
    b = review_target.designs["b"]
    x, y = _observation("x0001a"), _observation("x0002a")
    for insp in (y, x):
        ComputedInspiration.objects.create(
            site_observation=b,
            computed_inspiration=insp,
            computed_set=review_target.newer,
        )
    _tag(review_target, "CanonSites", "Pocket", x, y, prefix="1a")
    _tag(review_target, "Other", "Good hit", x)

    mol = _export(review_target)["design-b"]

    assert mol["ref_mols"] == "x0002a,x0001a"
    assert mol["ref_mol_tags"] == (
        "{\n"
        '  "x0002a": ["1a - Pocket"],\n'
        '  "x0001a": ["1a - Pocket", "Good hit"]\n'
        "}"
    )
    assert json.loads(mol["ref_mol_tags"]) == {
        "x0002a": ["1a - Pocket"],
        "x0001a": ["1a - Pocket", "Good hit"],
    }
    assert _export(review_target)["design-a"]["ref_mol_tags"] == "{}"


@pytest.mark.django_db
def test_ref_pdb_is_reference_observation_code(review_target):
    a = review_target.designs["a"]
    a.virtual_ref_observation = _observation("x0001a")
    # the reference's experiment pdb is copied here too, not exported
    a.virtual_pdb_info = "target_loader_data/x0001_apo.pdb"
    a.save()

    assert _export(review_target)["design-a"]["ref_pdb"] == "x0001a"


@pytest.mark.django_db
def test_ref_pdb_is_uploaded_pdb_file_name(review_target):
    a = review_target.designs["a"]
    a.virtual_pdb_info = "computed_set_data/A0486a#abc123.pdb_def456"
    a.save()

    mols = _export(review_target)

    assert mols["design-a"]["ref_pdb"] == "A0486a.pdb"
    assert mols["design-b"]["ref_pdb"] == ""


@pytest.mark.django_db
def test_upload_header_fields_are_not_scores(review_target):
    a = review_target.designs["a"]
    for name, value in (("method", "Fragmenstein"), ("submitter_email", "a@b.c")):
        Result.objects.create(
            site_observation=a,
            computed_set=review_target.older,
            result_property=_property(review_target, name),
            raw_value=value,
        )

    mols = _export(review_target)

    assert "method" not in mols["design-a"]
    assert "submitter_email" not in mols["design-a"]


@pytest.mark.django_db
def test_score_named_like_an_export_field_is_left_out(review_target):
    a = review_target.designs["a"]
    # e.g. a re-uploaded export
    for name, value in (
        ("quality_status", "GOOD"),
        ("design_tags", "Scaffold"),
        ("ref_mol_tags", "A1"),
        # no longer a name the export uses
        ("tag_Pose_Scaffold", "True"),
        ("ddG", "-1.0"),
    ):
        Result.objects.create(
            site_observation=a,
            computed_set=review_target.older,
            result_property=_property(review_target, name),
            raw_value=value,
        )

    mols = _export(review_target)

    # never renamed, so no score_... or other variants either
    assert mols["design-a"]["quality_status"] == ""
    assert mols["design-a"]["design_tags"] == ""
    assert mols["design-a"]["ref_mol_tags"] == "{}"
    assert mols["design-a"]["tag_Pose_Scaffold"] == "True"
    assert mols["design-a"]["ddG"] == "-1.0"
    assert not [k for k in mols["design-a"] if "score" in k]


@pytest.mark.django_db
def test_latest_review_exported_and_promoted_to_main(review_target, make_user):
    a = review_target.designs["a"]
    when = datetime(2026, 11, 10, tzinfo=timezone.utc)
    main = _status(a, "GOOD", "first look", when, make_user("first"))
    main.main_status = True
    main.save()
    latest = _status(a, "BAD", "clashes", when + timedelta(hours=1), make_user("last"))

    mols = _export(review_target)

    assert mols["design-a"]["quality_status"] == "BAD"
    assert mols["design-a"]["quality_comment"] == "clashes"
    # who did the last review, not who exported
    assert mols["design-a"]["user_id"] == "last"
    # never reviewed
    assert mols["design-b"]["quality_status"] == ""
    assert mols["design-b"]["quality_comment"] == ""
    assert mols["design-b"]["user_id"] == ""

    # the exported status is now main, the old main isn't
    main.refresh_from_db()
    latest.refresh_from_db()
    assert not main.main_status
    assert latest.main_status
    assert not SiteObservationQualityStatus.objects.filter(
        site_observation=review_target.designs["b"]
    ).exists()


@pytest.mark.django_db
def test_promotion_when_latest_is_already_main(review_target, make_user):
    a = review_target.designs["a"]
    when = datetime(2026, 11, 10, tzinfo=timezone.utc)
    older = _status(a, "BAD", "clashes", when, make_user("first"))
    latest = _status(a, "GOOD", "fine", when + timedelta(hours=1), make_user("last"))
    latest.main_status = True
    latest.save()

    _export(review_target)

    older.refresh_from_db()
    latest.refresh_from_db()
    assert not older.main_status
    assert latest.main_status


@pytest.mark.django_db
def test_design_left_out_of_export_is_not_promoted(
    review_target, media_root, make_user
):
    c = review_target.designs["c"]
    when = datetime(2026, 11, 10, tzinfo=timezone.utc)
    main = _status(c, "GOOD", "first look", when, make_user("first"))
    main.main_status = True
    main.save()
    latest = _status(c, "BAD", "clashes", when + timedelta(hours=1))
    (media_root / "computed_set_data/c.mol").unlink()

    assert "design-c" not in _export(review_target)

    main.refresh_from_db()
    latest.refresh_from_db()
    assert main.main_status
    assert not latest.main_status


@pytest.mark.django_db
def test_design_without_mol_file_is_skipped(review_target, media_root):
    (media_root / "computed_set_data/c.mol").unlink()

    assert set(_export(review_target)) == {"design-a", "design-b"}


@pytest.mark.django_db
def test_endpoint_returns_sdf_attachment(review_target, authenticated_client):
    response = authenticated_client.post(
        URL, {"target_id": review_target.pk}, format="json"
    )

    assert response.status_code == 200
    assert response["Content-Disposition"].startswith(
        'attachment; filename="Reviewed_design_review_'
    )
    assert response.content.decode().count("$$$$") == 3


@pytest.mark.django_db
def test_endpoint_refuses_non_member(review_target, api_client, make_user):
    api_client.force_authenticate(user=make_user("outsider"))

    response = api_client.post(URL, {"target_id": review_target.pk}, format="json")

    assert response.status_code == 403


@pytest.mark.django_db
def test_endpoint_open_when_upload_authentication_is_off(
    review_target, api_client, settings
):
    settings.AUTHENTICATE_UPLOAD = False

    response = api_client.post(URL, {"target_id": review_target.pk}, format="json")

    assert response.status_code == 200


@pytest.mark.django_db
@pytest.mark.parametrize(
    "params, code",
    [({}, 400), ({"target_id": "x"}, 400), ({"target_id": 999999}, 404)],
)
def test_endpoint_bad_target(review_target, authenticated_client, params, code):
    assert authenticated_client.post(URL, params, format="json").status_code == code


@pytest.mark.django_db
def test_endpoint_get_not_allowed(review_target, authenticated_client):
    """The export promotes statuses, so a GET (link, prefetch, cross-site
    request without CSRF check) must not trigger it.
    """
    a = review_target.designs["a"]
    latest = _status(a, "GOOD", "fine", datetime(2026, 11, 10, tzinfo=timezone.utc))

    response = authenticated_client.get(URL, {"target_id": review_target.pk})

    assert response.status_code == 405
    latest.refresh_from_db()
    assert not latest.main_status
