"""Tests for the tag ontology (m2ms-2435).

Every tag has a target independent ``TagTemplate``, its category comes
from there. The ontology templates are seeded by migration 0177; a
target's tag is made from one (fields copied) when it's first used
there. Other categories have one template, named after the category,
that their tags share. Those of Site and User defined are extendable:
curators create tags from them, and users new tags from those.
"""
# pylint: disable=redefined-outer-name,unused-argument
from datetime import datetime, timezone

import pandas as pd
import pytest
from django.contrib.auth.models import User
from django.db.models import F
from rdkit import Chem
from rest_framework.test import APIClient

from viewer.cset_upload import MolOps, blank_mol_vals
from viewer.models import (
    ComputedSet,
    ComputedSetSiteObservation,
    Experiment,
    ExperimentUpload,
    ResultProperty,
    SiteObservation,
    SiteObservationTag,
    TagCategory,
    TagTemplate,
)
from viewer.tags import (
    CLOSED_CATEGORIES,
    DESIGN_TAG_RULES,
    TagManager,
    check_observation_groups,
    get_metadata_fields,
    get_tag_cols,
    get_template_tag,
    is_appliable,
    match_design_tags,
    parse_design_tag_value,
    resolve_tag_column,
    sync_curated_tags,
)

TAG_URL = "/api/siteobservation_tag/"
SPECIFIC_URL = "/api/target-specific-tags/"

# the ontology templates users apply ('All' is automatic)
APPLIABLE = TagTemplate.objects.filter(extendable=False).exclude(
    category__category__in=CLOSED_CATEGORIES
)


@pytest.fixture
def tag_target(user, make_project, make_target):
    """A target with a hit and a design observation."""
    project = make_project("tagproposal", members=[user])
    target = make_target(project, title="Tagged")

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
    experiment = Experiment.objects.create(experiment_upload=upload, code="Tag-x0001")
    hit = SiteObservation.objects.create(
        code="Tag-x0001a",
        longcode="Tag-x0001_A_101_1_Tag-x0001+A+101+1",
        experiment=experiment,
        smiles="CCO",
        version=1,
    )

    computed_set = ComputedSet.objects.create(
        name="tagset", target=target, spec_version=1.2, owner_user=user
    )
    design = SiteObservation.objects.create(virtual_name="v1a", smiles="CCN")
    ComputedSetSiteObservation.objects.create(
        computed_set=computed_set, site_observation=design
    )

    target.hit = hit
    target.design = design
    return target


def _tag(target, category, name) -> SiteObservationTag:
    return get_template_tag(target, category, name)


def _from_tag(client, tag_id, site_observations=()):
    """POST a new tag made from a Site or User defined tag."""
    so_tag = SiteObservationTag.objects.get(pk=tag_id)
    return client.post(
        TAG_URL,
        {
            "target": so_tag.target_id,
            "template": f"tag:{tag_id}",
            "site_observations": list(site_observations),
        },
        format="json",
    )


def _template(category, name) -> TagTemplate:
    return TagTemplate.objects.get(category__category=category, name=name)


def _template_id(category) -> int:
    """The template tags of the category are created from."""
    return TagTemplate.objects.filter(category__category=category).first().pk


# --------------------------------------------------------------------------- #
# Seed and template tags
# --------------------------------------------------------------------------- #


@pytest.mark.django_db
def test_ontology_is_seeded():
    data_type = TagCategory.objects.get(category="Data type")
    assert data_type.is_hit
    assert APPLIABLE.filter(category=data_type).count() == 4
    pose_method = TagCategory.objects.get(category="Pose Method")
    assert not pose_method.is_hit
    # the spec's names on both sides are made unique
    assert TagCategory.objects.get(category="All data").is_hit
    assert not TagCategory.objects.get(category="All designs").is_hit
    site = TagCategory.objects.get(category="Site")
    assert site.is_hit
    assert TagTemplate.objects.get(category=site).extendable
    assert TagCategory.objects.get(category="User defined").is_hit
    assert not TagCategory.objects.get(category="User defined designs").is_hit
    # the unused pre-ontology 'Pose' became the design one
    assert TagCategory.objects.filter(category="Pose").count() == 1
    assert not TagCategory.objects.get(category="Pose").is_hit

    # same tag name in two categories
    assert APPLIABLE.filter(name="Fragmenstein").count() == 2
    assert APPLIABLE.filter(
        name="PDB hit-to-lead", category__category="Data type"
    ).exists()


@pytest.mark.django_db
def test_seed_creates_preexisting_categories_and_generic_templates():
    # the categories the tagcategories.json fixture used to provide,
    # all hit categories
    for name in ("CanonSites", "Crystalforms", "Other", "Series"):
        category = TagCategory.objects.get(category=name)
        assert category.is_hit

    # one template, named after the category, for every category
    # outside the ontology. Only the Site and User defined ones are
    # extendable
    generic = TagTemplate.objects.filter(name=F("category__category"))
    assert generic.count() == 11
    for template in generic:
        assert TagTemplate.objects.filter(category=template.category).count() == 1
        assert template.extendable == (
            template.name in ("Site", "User defined", "User defined designs")
        )
    # the ontology templates are all locked
    assert (
        not TagTemplate.objects.exclude(pk__in=generic).filter(extendable=True).exists()
    )


@pytest.mark.django_db
def test_template_tags_are_created_on_first_use(user, make_project, make_target):
    target = make_target(make_project("p1"), title="Fresh")
    assert not SiteObservationTag.objects.filter(target=target).exists()

    so_tag = _tag(target, "Data type", "Fragment screen")
    # copied from the template
    assert (so_tag.tag, so_tag.upload_name, so_tag.short_tag) == (
        "Fragment screen",
    ) * 3
    assert so_tag.help_text == "These data contain fragment screen compounds"
    # and the same one after that
    assert _tag(target, "Data type", "Fragment screen") == so_tag
    assert SiteObservationTag.objects.filter(target=target).count() == 1


# --------------------------------------------------------------------------- #
# Hits vs designs
# --------------------------------------------------------------------------- #


@pytest.mark.django_db
def test_hit_tags_only_go_on_hits(tag_target):
    hit_tag = _tag(tag_target, "Data type", "Fragment screen")
    design_tag = _tag(tag_target, "Pose", "Scaffold")

    assert not check_observation_groups(hit_tag, [tag_target.hit])
    assert check_observation_groups(hit_tag, [tag_target.design])
    assert not check_observation_groups(design_tag, [tag_target.design])
    assert check_observation_groups(design_tag, [tag_target.hit])


@pytest.mark.django_db
def test_tag_all_uses_observation_group(tag_target):
    tagger = TagManager(tag_target)
    tagger.tag_all(
        SiteObservation.objects.filter(pk__in=[tag_target.hit.pk, tag_target.design.pk])
    )

    assert list(_tag(tag_target, "All data", "All").site_observations.all()) == [
        tag_target.hit
    ]
    assert list(_tag(tag_target, "All designs", "All").site_observations.all()) == [
        tag_target.design
    ]


@pytest.mark.django_db
def test_xca_and_upload_tags_skip_designs(tag_target):
    # the XCA querysets collect everything in a site, designs included,
    # but those are hit categories
    tagger = TagManager(tag_target)
    tagger.tag_observations(
        "F1",
        "",
        category=TagCategory.objects.get(category="Crystalforms"),
        site_observations=SiteObservation.objects.filter(
            pk__in=[tag_target.hit.pk, tag_target.design.pk]
        ),
    )
    so_tag = SiteObservationTag.objects.get(target=tag_target, upload_name="F1")
    assert list(so_tag.site_observations.all()) == [tag_target.hit]
    assert list(so_tag.mol_group.site_observation.all()) == [tag_target.hit]


@pytest.mark.django_db
def test_loader_tags_ignore_same_name_in_other_category(user, tag_target):
    # upload names are unique per template only, a user tag can have
    # the name of a loader tag
    user_tag = SiteObservationTag.objects.create(
        tag="F1",
        upload_name="F1",
        short_tag="F1",
        tag_prefix="",
        target=tag_target,
        user=user,
        template=TagTemplate.objects.get(name="User defined"),
    )
    tagger = TagManager(tag_target)
    for _ in range(2):
        # and again, as on a second upload
        tagger.tag_observations(
            "F1",
            "",
            category=TagCategory.objects.get(category="Crystalforms"),
            site_observations=SiteObservation.objects.filter(pk=tag_target.hit.pk),
        )
    loader_tag = SiteObservationTag.objects.get(
        target=tag_target, upload_name="F1", template__category__category="Crystalforms"
    )
    assert list(loader_tag.site_observations.all()) == [tag_target.hit]
    assert not user_tag.site_observations.exists()


@pytest.mark.parametrize(
    "label, category, name",
    [
        ("[User defined] mine", "User defined", "mine"),
        ("[User defined designs] mine", "User defined designs", "mine"),
        ("[Other] P2 Wave 1", "Other", "P2 Wave 1"),
    ],
)
@pytest.mark.django_db
def test_resolve_tag_column(label, category, name):
    resolved, tagname, error = resolve_tag_column(label)
    assert error is None
    assert resolved is not None
    assert (resolved.category, tagname) == (category, name)

    _, _, error = resolve_tag_column("[No such] tag")
    assert error == "Unknown category name 'No such'"


# --------------------------------------------------------------------------- #
# Design tags from upload properties
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    "value, expected",
    [
        ("scaffold", ["scaffold"]),
        ("Scaffold, Cycle01", ["scaffold", "cycle01"]),
        ("['building block', 'product']", ["building block", "product"]),
        ("", []),
        (None, []),
    ],
)
def test_parse_design_tag_value(value, expected):
    assert parse_design_tag_value(value) == expected


def test_match_design_tags():
    tags, unknown = match_design_tags(
        {
            "compound_tags": "building block, mystery",
            "pose_method": "GNINA",
            "not_a_tag_field": "scaffold",
        }
    )
    assert tags == [("Compound", "Building block"), ("Pose Method", "GNINA")]
    assert unknown == ["Unknown value 'mystery' in compound_tags, not tagged"]


@pytest.mark.django_db
def test_design_tag_rules_match_the_seed():
    # the rules name seeded templates (0177), a mismatch would fail
    # every cset upload carrying the field
    for category, rules in DESIGN_TAG_RULES.values():
        for name in rules.values():
            template = TagTemplate.objects.get(category__category=category, name=name)
            assert not template.category.is_hit
            assert is_appliable(template)


@pytest.mark.django_db
def test_cset_upload_assigns_design_tags(tmp_path, settings, user, tag_target):
    settings.MEDIA_ROOT = str(tmp_path)
    tag_target.zip_archive = "Tagged_tagproposal"
    tag_target.save()

    sdf = tmp_path / "designs.sdf"
    writer = Chem.SDWriter(str(sdf))
    header = Chem.MolFromSmiles("C")
    header.SetProp("_Name", "ver_1.2")
    for key, value in {
        "ref_url": "https://example.com/method",
        "submitter_name": "Tester",
        "submitter_email": "tester@example.com",
        "submitter_institution": "Lab",
        "generation_date": "2026-11-05",
        "method": "tagtest",
        "compound_tags": "compound tags",
        "pose_method": "pose method",
    }.items():
        header.SetProp(key, value)
    writer.write(header)
    mol = Chem.MolFromSmiles("CCC")
    mol.SetProp("_Name", "design1")
    mol.SetProp("ref_mols", tag_target.hit.code)
    mol.SetProp("ref_pdb", tag_target.hit.code)
    mol.SetProp("compound_tags", "building block, mystery")
    mol.SetProp("pose_method", "gnina")
    writer.write(mol)
    writer.close()

    submitter_name, submitter_method, version = blank_mol_vals(str(sdf))
    ops = MolOps(
        user_id=user.pk,
        sdf_filename=str(sdf),
        submitter_name=submitter_name,
        submitter_method=submitter_method,
        target=tag_target.pk,
        version=version,
        zfile=None,
        zfile_hashvals=None,
        computed_set_id=None,
    )
    computed_set, _ = ops.task()

    design = computed_set.site_observations.get()
    for category, name in (
        ("Compound", "Building block"),
        ("Pose Method", "GNINA"),
        ("All designs", "All"),
    ):
        assert design in _tag(tag_target, category, name).site_observations.all()
    # and nothing else: no XCA or upload (hit) tags on designs
    assert not SiteObservationTag.objects.filter(
        site_observations=design, template__category__is_hit=True
    ).exists()

    # tags, not scores
    assert not ResultProperty.objects.filter(
        target=tag_target, result_property__in=("compound_tags", "pose_method")
    ).exists()
    assert (
        "Unknown value 'mystery' in compound_tags, not tagged"
        in ops.messages["warning_string"]
    )


# --------------------------------------------------------------------------- #
# API
# --------------------------------------------------------------------------- #


@pytest.mark.django_db
def test_list_shows_template_values(authenticated_client, tag_target):
    so_tag = _tag(tag_target, "Data type", "Fragment screen")

    response = authenticated_client.get(TAG_URL, {"target": tag_target.pk})
    assert response.status_code == 200
    data = next(k for k in response.json()["results"] if k["id"] == so_tag.pk)

    assert data["tag"] == "Fragment screen"
    assert data["category"] == so_tag.template.category.pk
    assert data["template"] == so_tag.template.pk
    assert data["is_hit"] is True
    assert data["is_locked"] is True
    assert data["help_text"] == "These data contain fragment screen compounds"


@pytest.mark.django_db
def test_filter_by_category_and_side(authenticated_client, tag_target):
    for category_name, name in (
        ("Release", "Unreleased"),
        ("Release", "Deposited"),
        ("Pose", "Scaffold"),
    ):
        _tag(tag_target, category_name, name)
    category = TagCategory.objects.get(category="Release")
    response = authenticated_client.get(
        TAG_URL, {"target": tag_target.pk, "category": category.pk}
    )
    assert {k["tag"] for k in response.json()["results"]} == {"Unreleased", "Deposited"}

    response = authenticated_client.get(
        TAG_URL, {"target": tag_target.pk, "is_hit": "false"}
    )
    assert response.json()["results"]
    assert {k["is_hit"] for k in response.json()["results"]} == {False}


@pytest.mark.django_db
def test_put_membership_on_template_tag(authenticated_client, tag_target):
    # the frontend echoes the whole object back with a new observation
    # list, and help_text set to the tag name
    so_tag = _tag(tag_target, "Data type", "Fragment screen")
    data = authenticated_client.get(f"{TAG_URL}{so_tag.pk}/").json()
    data["site_observations"] = [tag_target.hit.pk]
    data["help_text"] = data["tag"]

    response = authenticated_client.put(f"{TAG_URL}{so_tag.pk}/", data, format="json")
    assert response.status_code == 200, response.json()
    assert list(so_tag.site_observations.all()) == [tag_target.hit]

    so_tag.refresh_from_db()
    assert so_tag.tag == "Fragment screen"
    assert so_tag.help_text == "These data contain fragment screen compounds"


@pytest.mark.django_db
def test_observation_changes_need_membership(authenticated_client, tag_target):
    # only the project's members tag observations, public project or
    # not
    project = tag_target.project
    project.open_to_public = True
    project.save()
    so_tag = _tag(tag_target, "Data type", "Fragment screen")
    url = f"{TAG_URL}{so_tag.pk}/"
    hit = [tag_target.hit.pk]
    other = APPLIABLE.exclude(pk=so_tag.template_id).filter(category__is_hit=True)[0]

    data = authenticated_client.get(url).json()
    data["site_observations"] = hit

    def attempts(client):
        return {
            "put": client.put(url, data, format="json"),
            "add": client.post(
                f"{url}add_observations/", {"site_observations": hit}, format="json"
            ),
            "remove": client.post(
                f"{url}remove_observations/", {"site_observations": hit}, format="json"
            ),
            "create": client.post(
                TAG_URL,
                {
                    "target": tag_target.pk,
                    "template": other.pk,
                    "site_observations": hit,
                },
                format="json",
            ),
        }

    # authenticated_client is the api_client fixture logged in, so a
    # fresh one for anonymous
    anonymous = APIClient()
    outsider = APIClient()
    outsider.force_authenticate(User.objects.create_user("outsider"))
    for client in (anonymous, outsider):
        for name, response in attempts(client).items():
            assert response.status_code in (401, 403), name
    assert not so_tag.site_observations.exists()

    for name, response in attempts(authenticated_client).items():
        assert response.status_code in (200, 201), (name, response.json())


@pytest.mark.django_db
def test_template_tag_cannot_be_renamed(authenticated_client, tag_target):
    so_tag = _tag(tag_target, "Data type", "Fragment screen")
    response = authenticated_client.patch(
        f"{TAG_URL}{so_tag.pk}/", {"tag": "My screen"}, format="json"
    )
    assert response.status_code == 400
    assert "tag" in response.json()


@pytest.mark.django_db
def test_template_tag_cannot_be_deleted(authenticated_client, tag_target):
    so_tag = _tag(tag_target, "Data type", "Fragment screen")
    response = authenticated_client.delete(f"{TAG_URL}{so_tag.pk}/")
    assert response.status_code == 403
    assert SiteObservationTag.objects.filter(pk=so_tag.pk).exists()


@pytest.mark.django_db
def test_design_cannot_get_hit_tag(authenticated_client, tag_target):
    so_tag = _tag(tag_target, "Data type", "Fragment screen")
    response = authenticated_client.patch(
        f"{TAG_URL}{so_tag.pk}/",
        {"site_observations": [tag_target.design.pk]},
        format="json",
    )
    assert response.status_code == 400
    assert not so_tag.site_observations.exists()


@pytest.mark.django_db
def test_observations_from_other_target_rejected(
    authenticated_client, user, make_project, make_target, tag_target
):
    so_tag = _tag(tag_target, "Data type", "Fragment screen")
    other = SiteObservation.objects.create(
        code="Other-x0001a",
        experiment=Experiment.objects.create(
            experiment_upload=ExperimentUpload.objects.create(
                project=tag_target.project,
                target=make_target(tag_target.project, title="Other"),
                committer=user,
                commit_datetime=datetime(2026, 1, 1, tzinfo=timezone.utc),
                upload_data_dir="upload_1",
                upload_version=1,
                data_version_major=3,
                data_version_minor=1,
                file="other.tgz",
            ),
            code="Other-x0001",
        ),
    )
    response = authenticated_client.post(
        f"{TAG_URL}{so_tag.pk}/add_observations/",
        {"site_observations": [other.pk]},
        format="json",
    )
    assert response.status_code == 400


@pytest.mark.django_db
def test_add_and_remove_observations(authenticated_client, tag_target):
    so_tag = _tag(tag_target, "Pose", "Scaffold")

    response = authenticated_client.post(
        f"{TAG_URL}{so_tag.pk}/add_observations/",
        {"site_observations": [tag_target.design.pk]},
        format="json",
    )
    assert response.status_code == 200
    assert response.json()["site_observations"] == [tag_target.design.pk]

    response = authenticated_client.post(
        f"{TAG_URL}{so_tag.pk}/remove_observations/",
        {"site_observations": [tag_target.design.pk]},
        format="json",
    )
    assert response.status_code == 200
    assert not so_tag.site_observations.exists()


@pytest.mark.django_db
def test_create_user_defined_tag(authenticated_client, user, tag_target):
    template_id = _template_id("User defined designs")
    response = authenticated_client.post(
        SPECIFIC_URL,
        {
            "tag": "My favourite designs",
            "template": template_id,
            "target": tag_target.pk,
            "user": user.pk,
            "help_text": "These are the best designs from this set",
            "site_observations": [tag_target.design.pk],
        },
        format="json",
    )
    assert response.status_code == 201, response.json()
    so_tag = SiteObservationTag.objects.get(pk=response.json()["id"])
    assert so_tag.upload_name == "My favourite designs"
    assert list(so_tag.site_observations.all()) == [tag_target.design]

    # and it can be deleted
    response = authenticated_client.delete(f"{TAG_URL}{so_tag.pk}/")
    assert response.status_code == 204


@pytest.mark.parametrize(
    "category",
    [
        "Data type",
        # a Site tag needs its definition
        "Site",
        "CanonSites",
        # pre-ontology categories are closed for new tags
        "Other",
        "Series",
    ],
)
@pytest.mark.django_db
def test_create_rejected_outside_user_categories(
    authenticated_client, tag_target, category
):
    template_id = _template_id(category)
    response = authenticated_client.post(
        SPECIFIC_URL,
        {
            "tag": "Sneaky",
            "template": template_id,
            "target": tag_target.pk,
            "site_observations": [],
        },
        format="json",
    )
    assert response.status_code == 400


@pytest.mark.django_db
def test_create_user_tag_on_wrong_observation_kind(authenticated_client, tag_target):
    template_id = _template_id("User defined")
    response = authenticated_client.post(
        SPECIFIC_URL,
        {
            "tag": "Hits only",
            "template": template_id,
            "target": tag_target.pk,
            "site_observations": [tag_target.design.pk],
        },
        format="json",
    )
    assert response.status_code == 400


def _legacy_tag(target, category="Other", name="old"):
    return SiteObservationTag.objects.create(
        tag=name,
        upload_name=name,
        short_tag=name,
        template=TagTemplate.for_category(TagCategory.objects.get(category=category)),
        target=target,
    )


@pytest.mark.parametrize("category", ["Other", "CanonSites"])
@pytest.mark.django_db
def test_locked_tag_only_takes_observations(
    authenticated_client, user, tag_target, category
):
    so_tag = _legacy_tag(tag_target, category)
    assert so_tag.is_locked

    # the frontend sends the whole tag back with help_text = name and
    # its own user, that's fine
    data = authenticated_client.get(f"{TAG_URL}{so_tag.pk}/").json()
    data["site_observations"] = [tag_target.hit.pk]
    data["help_text"] = data["tag"]
    data["user"] = user.pk
    response = authenticated_client.put(f"{TAG_URL}{so_tag.pk}/", data, format="json")
    assert response.status_code == 200, response.json()
    so_tag.refresh_from_db()
    assert list(so_tag.site_observations.all()) == [tag_target.hit]
    assert so_tag.user is None

    for field, value in (("tag", "renamed"), ("colour", "123456")):
        response = authenticated_client.patch(
            f"{TAG_URL}{so_tag.pk}/", {field: value}, format="json"
        )
        assert response.status_code == 400, field
        assert field in response.json()

    response = authenticated_client.delete(f"{TAG_URL}{so_tag.pk}/")
    assert response.status_code == 403
    assert SiteObservationTag.objects.filter(pk=so_tag.pk).exists()


@pytest.mark.django_db
def test_sync_curated_tags_only_manages_user_tags(user, tag_target):
    hit = tag_target.hit
    qs = SiteObservation.objects.filter(pk=hit.pk)
    kept = _legacy_tag(tag_target, "Series", "kept")

    df = pd.DataFrame(
        {
            "Long code": [hit.longcode],
            # existing pre-ontology tag can still be applied
            "[Other] old": [True],
            "[Other] brand new": [True],
        }
    )
    old = _legacy_tag(tag_target, "Other", "old")
    errors = sync_curated_tags(
        df, [c for c in df.columns if c.startswith("[")], qs, tag_target, user
    )

    assert errors == [
        "Unknown tag '[Other] brand new', it cannot be created from metadata"
    ]
    assert list(old.site_observations.all()) == [hit]
    # missing from the file, but only User defined tags are deleted
    assert SiteObservationTag.objects.filter(pk=kept.pk).exists()


@pytest.mark.django_db
def test_tag_template_endpoint_is_read_only(authenticated_client):
    response = authenticated_client.get(
        "/api/tag_template/", {"is_hit": "false", "extendable": "true"}
    )
    assert response.status_code == 200
    assert [k["name"] for k in response.json()["results"]] == ["User defined designs"]

    response = authenticated_client.post(
        "/api/tag_template/", {"name": "x", "category": 1}, format="json"
    )
    assert response.status_code == 405


def _create_site(client, target, name="Active Site", definition=None):
    return client.post(
        SPECIFIC_URL,
        {
            "tag": name,
            "template": _template_id("Site"),
            "target": target.pk,
            "site_observations": [],
            "site_definition": definition
            or [
                {"chain": "A", "residues": [101, 102, 103]},
                {"chain": "B", "residues": [85, 86]},
            ],
        },
        format="json",
    )


@pytest.mark.django_db
def test_create_site_tag(authenticated_client, tag_target):
    response = _create_site(authenticated_client, tag_target)
    assert response.status_code == 201, response.json()

    so_tag = SiteObservationTag.objects.get(pk=response.json()["id"])
    assert so_tag.tag == "Active Site"
    assert so_tag.upload_name == "Active Site"
    assert so_tag.tag_category.category == "Site"
    assert so_tag.template.name == "Site"
    # no generated description
    assert so_tag.help_text is None
    assert response.json()["site_definition"][1] == {"chain": "B", "residues": [85, 86]}
    assert not so_tag.is_locked

    # names can repeat, e.g. two different active sites, the upload_name
    # tells them apart
    response = _create_site(
        authenticated_client,
        tag_target,
        definition=[{"chain": "A", "residues": [7]}],
    )
    assert response.status_code == 201, response.json()
    assert response.json()["tag"] == "Active Site"
    assert response.json()["upload_name"] == "Active Site (2)"


@pytest.mark.django_db
def test_site_tag_redefine(authenticated_client, tag_target):
    so_tag_id = _create_site(authenticated_client, tag_target).json()["id"]

    response = authenticated_client.patch(
        f"{TAG_URL}{so_tag_id}/",
        {"site_definition": [{"chain": "C", "residues": [7]}]},
        format="json",
    )
    assert response.status_code == 200, response.json()
    so_tag = SiteObservationTag.objects.get(pk=so_tag_id)
    assert so_tag.site_definition == [{"chain": "C", "residues": [7]}]

    # names are fixed at creation, copies share them
    response = authenticated_client.patch(
        f"{TAG_URL}{so_tag_id}/", {"tag": "Active"}, format="json"
    )
    assert response.status_code == 400
    assert "tag" in response.json()

    # it stays a site with a definition
    response = authenticated_client.patch(
        f"{TAG_URL}{so_tag_id}/", {"site_definition": None}, format="json"
    )
    assert response.status_code == 400
    template_id = _template_id("User defined")
    response = authenticated_client.patch(
        f"{TAG_URL}{so_tag_id}/", {"template": template_id}, format="json"
    )
    assert response.status_code == 400

    response = authenticated_client.delete(f"{TAG_URL}{so_tag_id}/")
    assert response.status_code == 204


@pytest.mark.django_db
def test_site_tag_frontend_put(authenticated_client, tag_target):
    # the frontend sends the whole object back, help_text set to the tag
    # name (saved as is) and without site_definition
    so_tag_id = _create_site(authenticated_client, tag_target).json()["id"]
    data = authenticated_client.get(f"{TAG_URL}{so_tag_id}/").json()
    data["help_text"] = data["tag"]
    del data["site_definition"]
    data["site_observations"] = [tag_target.hit.pk]

    response = authenticated_client.put(f"{TAG_URL}{so_tag_id}/", data, format="json")
    assert response.status_code == 200, response.json()
    so_tag = SiteObservationTag.objects.get(pk=so_tag_id)
    assert so_tag.help_text == "Active Site"
    assert so_tag.site_definition
    assert list(so_tag.site_observations.all()) == [tag_target.hit]


@pytest.mark.parametrize(
    "definition",
    [
        [{"chain": "A"}],
        [{"chain": "A", "residues": []}],
        [{"chain": 1, "residues": [1]}],
    ],
)
@pytest.mark.django_db
def test_site_definition_is_validated(authenticated_client, tag_target, definition):
    response = _create_site(authenticated_client, tag_target, definition=definition)
    assert response.status_code == 400
    assert "site_definition" in response.json()


@pytest.mark.django_db
def test_only_site_tags_have_a_definition(authenticated_client, tag_target):
    template_id = _template_id("User defined")
    response = authenticated_client.post(
        SPECIFIC_URL,
        {
            "tag": "Mine",
            "template": template_id,
            "target": tag_target.pk,
            "site_observations": [],
            "site_definition": [{"chain": "A", "residues": [1]}],
        },
        format="json",
    )
    assert response.status_code == 400


# --------------------------------------------------------------------------- #
# metadata.csv
# --------------------------------------------------------------------------- #


@pytest.mark.django_db
def test_metadata_header_labels(tag_target):
    for category, name in (
        ("Data type", "Fragment screen"),
        ("Pose Method", "Fragmenstein"),
        ("Enumeration Method", "Fragmenstein"),
    ):
        _tag(tag_target, category, name)
    header, _, _ = get_metadata_fields(tag_target)
    assert "[Data type] Fragment screen" in header
    assert "[Pose Method] Fragmenstein" in header
    assert "[Enumeration Method] Fragmenstein" in header


@pytest.mark.django_db
def test_metadata_has_unused_ontology_tags(user, tag_target):
    # every appliable ontology tag has a column, used or not, hits
    # first
    _tag(tag_target, "Data type", "Fragment screen")
    header, _, _ = get_metadata_fields(tag_target)
    labels = [k for k in header if k in get_tag_cols(header)]
    assert labels == [
        f"[{t.category.category}] {t.name}"
        for t in sorted(
            APPLIABLE,
            key=lambda t: (not t.category.is_hit, t.category.category, t.name),
        )
    ]
    assert not SiteObservationTag.objects.filter(
        target=tag_target, template__name="Deposited"
    ).exists()

    # 'All' is automatic, not in the file even when the target has it,
    # and not read from it either
    TagManager(tag_target).tag_all(SiteObservation.objects.all())
    header, _, _ = get_metadata_fields(tag_target)
    assert not [k for k in header if "] All" in k]
    assert not get_tag_cols(["[All data] All", "[All designs] All"])

    # the empty column is False on every row, and ticking it creates
    # the target's tag
    download = SiteObservation.objects.filter(pk=tag_target.hit.pk)
    _, annotations, values = get_metadata_fields(tag_target)
    column = values[header.index("[Release] Deposited")]
    assert download.annotate(**annotations).values_list(column, flat=True)[0] is False

    df = pd.DataFrame(
        {"Long code": [tag_target.hit.longcode], "[Release] Deposited": [True]}
    )
    errors = sync_curated_tags(df, list(df.columns[1:]), download, tag_target, user)
    assert not errors
    so_tag = SiteObservationTag.objects.get(
        target=tag_target, template__name="Deposited"
    )
    assert list(so_tag.site_observations.all()) == [tag_target.hit]


@pytest.mark.django_db
def test_sync_curated_tags(user, tag_target):
    hit = tag_target.hit
    qs = SiteObservation.objects.filter(pk=hit.pk)

    old = SiteObservationTag.objects.create(
        tag="old tag",
        upload_name="old tag",
        template=TagTemplate.for_category(
            TagCategory.objects.get(category="User defined")
        ),
        target=tag_target,
    )

    df = pd.DataFrame(
        {
            "Long code": [hit.longcode],
            "[Data type] Fragment screen": [True],
            "[User defined] new tag": [True],
            "[Data type] No such tag": [True],
            "[Release] Deposited": [False],
        }
    )
    errors = sync_curated_tags(
        df, [c for c in df.columns if c.startswith("[")], qs, tag_target, user
    )

    assert errors == [
        "Unknown tag '[Data type] No such tag', it cannot be created from metadata"
    ]
    assert (
        hit in _tag(tag_target, "Data type", "Fragment screen").site_observations.all()
    )
    new = SiteObservationTag.objects.get(target=tag_target, tag="new tag")
    assert new.user == user
    assert list(new.site_observations.all()) == [hit]
    # user tags missing from the file are deleted
    assert not SiteObservationTag.objects.filter(pk=old.pk).exists()
    # the target's tag from an ontology template is created when it's
    # ticked, not for an empty column
    assert list(
        SiteObservationTag.objects.filter(
            template__in=APPLIABLE, target=tag_target
        ).values_list("tag", flat=True)
    ) == ["Fragment screen"]

    # unticking removes the observation
    df["[Data type] Fragment screen"] = [False]
    sync_curated_tags(df, ["[Data type] Fragment screen"], qs, tag_target, user)
    assert not _tag(
        tag_target, "Data type", "Fragment screen"
    ).site_observations.exists()


# --------------------------------------------------------------------------- #
# Extending: applying a Site or User defined tag as a copy
# --------------------------------------------------------------------------- #


@pytest.mark.django_db
def test_tag_from_site_tag(authenticated_client, user, tag_target):
    # defined early, without observations
    source_id = _create_site(authenticated_client, tag_target).json()["id"]

    response = _from_tag(authenticated_client, source_id, [tag_target.hit.pk])
    assert response.status_code == 201, response.json()
    data = response.json()
    assert data["id"] != source_id
    assert data["tag"] == "Active Site"
    assert data["upload_name"] == "Active Site (2)"
    assert data["site_observations"] == [tag_target.hit.pk]

    source = SiteObservationTag.objects.get(pk=source_id)
    copy = SiteObservationTag.objects.get(pk=data["id"])
    assert copy.template == source.template
    assert copy.site_definition == source.site_definition
    assert copy.help_text == source.help_text
    assert copy.user == user
    # the source is left alone
    assert not source.site_observations.exists()

    # and the next one, from either
    response = _from_tag(authenticated_client, copy.pk)
    assert response.status_code == 201
    assert response.json()["upload_name"] == "Active Site (3)"

    # a copy is a tag of its own, editable and deletable
    response = authenticated_client.delete(f"{TAG_URL}{copy.pk}/")
    assert response.status_code == 204
    assert SiteObservationTag.objects.filter(pk=source_id).exists()


@pytest.mark.django_db
def test_tag_from_user_tag(authenticated_client, tag_target):
    template_id = _template_id("User defined designs")
    source_id = authenticated_client.post(
        SPECIFIC_URL,
        {
            "tag": "Mine",
            "template": template_id,
            "target": tag_target.pk,
            "site_observations": [],
        },
        format="json",
    ).json()["id"]

    response = _from_tag(authenticated_client, source_id, [tag_target.design.pk])
    assert response.status_code == 201, response.json()
    assert response.json()["upload_name"] == "Mine (2)"

    # design tag, hits are rejected and nothing is created
    count = SiteObservationTag.objects.count()
    response = _from_tag(authenticated_client, source_id, [tag_target.hit.pk])
    assert response.status_code == 400
    assert SiteObservationTag.objects.count() == count


@pytest.mark.django_db
def test_target_specific_tags_lists_templates(authenticated_client):
    response = authenticated_client.get(SPECIFIC_URL)
    assert response.status_code == 200
    assert sorted(k["name"] for k in response.json()["results"]) == [
        "Site",
        "User defined",
        "User defined designs",
    ]


@pytest.mark.django_db
def test_create_tag_from_template(authenticated_client, tag_target):
    template = _template("Data type", "Fragment screen")
    payload = {
        "target": tag_target.pk,
        "template": template.pk,
        "site_observations": [tag_target.hit.pk],
    }
    response = authenticated_client.post(TAG_URL, payload, format="json")
    assert response.status_code == 201, response.json()
    data = response.json()
    assert data["tag"] == "Fragment screen"
    assert data["template"] == template.pk
    assert data["site_observations"] == [tag_target.hit.pk]

    # one per target
    response = authenticated_client.post(TAG_URL, payload, format="json")
    assert response.status_code == 400
    assert "template" in response.json()

    # a hit tag goes on hits only
    other = APPLIABLE.exclude(pk=template.pk).filter(category__is_hit=True)[0]
    response = authenticated_client.post(
        TAG_URL,
        {**payload, "template": other.pk, "site_observations": [tag_target.design.pk]},
        format="json",
    )
    assert response.status_code == 400
    assert "site_observations" in response.json()


@pytest.mark.parametrize(
    "category", ["Site", "User defined", "CanonSites", "Other", "All data"]
)
@pytest.mark.django_db
def test_create_tag_from_template_rejected(authenticated_client, tag_target, category):
    # Site and User defined tags come from the target's tags of the kind,
    # the loader's tags aren't made by hand
    response = authenticated_client.post(
        TAG_URL,
        {
            "target": tag_target.pk,
            "template": _template_id(category),
            "site_observations": [],
        },
        format="json",
    )
    assert response.status_code == 400
    assert "template" in response.json()


@pytest.mark.django_db
def test_create_tag_from_target_specific_tag(authenticated_client, tag_target):
    site_id = _create_site(authenticated_client, tag_target).json()["id"]
    site = SiteObservationTag.objects.get(pk=site_id)

    # offered with the ontology templates, Site and loader templates aren't
    response = authenticated_client.options(TAG_URL)
    choices = {
        k["value"]: k["display_name"]
        for k in response.json()["actions"]["POST"]["template"]["choices"]
    }
    assert choices[f"tag:{site_id}"] == "Tagged Site: Active Site"
    assert str(_template("Data type", "Fragment screen").pk) in choices
    assert str(_template_id("Site")) not in choices
    assert str(_template_id("CanonSites")) not in choices

    response = authenticated_client.post(
        TAG_URL,
        {
            "target": tag_target.pk,
            "template": f"tag:{site_id}",
            "site_observations": [tag_target.hit.pk],
        },
        format="json",
    )
    assert response.status_code == 201, response.json()
    data = response.json()
    assert data["id"] != site_id
    assert data["tag"] == "Active Site"
    assert data["upload_name"] == "Active Site (2)"
    assert data["site_definition"] == site.site_definition
    assert data["site_observations"] == [tag_target.hit.pk]
    assert not site.site_observations.exists()

    # one or the other
    response = authenticated_client.post(
        TAG_URL,
        {"target": tag_target.pk, "site_observations": []},
        format="json",
    )
    assert response.status_code == 400
    # a locked tag is no template
    locked = _tag(tag_target, "Data type", "Fragment screen")
    response = authenticated_client.post(
        TAG_URL,
        {
            "target": tag_target.pk,
            "template": f"tag:{locked.pk}",
            "site_observations": [],
        },
        format="json",
    )
    assert response.status_code == 400
    assert "template" in response.json()


@pytest.mark.django_db
def test_create_tag_needs_membership(authenticated_client, tag_target):
    project = tag_target.project
    project.open_to_public = True
    project.save()
    site_id = _create_site(authenticated_client, tag_target).json()["id"]
    count = SiteObservationTag.objects.count()

    outsider = APIClient()
    outsider.force_authenticate(User.objects.create_user("outsider"))
    for client in (APIClient(), outsider):
        for payload in (
            {"template": _template("Data type", "Fragment screen").pk},
            {"template": f"tag:{site_id}"},
        ):
            response = client.post(
                TAG_URL,
                {"target": tag_target.pk, "site_observations": [], **payload},
                format="json",
            )
            assert response.status_code in (401, 403)
    assert SiteObservationTag.objects.count() == count


@pytest.mark.django_db
def test_tagging_open_without_upload_authentication(settings, tag_target):
    # local development: AUTHENTICATE_UPLOAD off lets anyone tag, as it
    # lets anyone upload. Reading still follows the project's visibility
    settings.AUTHENTICATE_UPLOAD = False
    tag_target.project.open_to_public = True
    tag_target.project.save()
    client = APIClient()
    response = _create_site(client, tag_target)
    assert response.status_code == 201, response.json()
    site_id = response.json()["id"]

    response = client.post(
        TAG_URL,
        {
            "target": tag_target.pk,
            "template": f"tag:{site_id}",
            "site_observations": [tag_target.hit.pk],
        },
        format="json",
    )
    assert response.status_code == 201, response.json()
    response = client.post(
        f"{TAG_URL}{site_id}/add_observations/",
        {"site_observations": [tag_target.hit.pk]},
        format="json",
    )
    assert response.status_code == 200, response.json()
    assert client.delete(f"{TAG_URL}{site_id}/").status_code == 204


@pytest.mark.django_db
def test_target_specific_tags_need_upload_rights(
    authenticated_client, settings, tag_target
):
    site_id = _create_site(authenticated_client, tag_target).json()["id"]
    settings.AUTHENTICATE_UPLOAD = True
    outsider = APIClient()
    outsider.force_authenticate(User.objects.create_user("outsider"))

    response = _create_site(outsider, tag_target, name="Other site")
    assert response.status_code == 403
    response = outsider.delete(f"{TAG_URL}{site_id}/")
    assert response.status_code in (403, 404)
    assert SiteObservationTag.objects.filter(target=tag_target).count() == 1


@pytest.mark.django_db
def test_target_specific_tags_create_from_template_only(
    authenticated_client, tag_target
):
    site_id = _create_site(authenticated_client, tag_target).json()["id"]
    # a tag isn't a template here
    response = authenticated_client.post(
        SPECIFIC_URL,
        {
            "target": tag_target.pk,
            "template": f"tag:{site_id}",
            "tag": "Copy",
            "site_observations": [],
        },
        format="json",
    )
    assert response.status_code == 400
    assert "template" in response.json()


@pytest.mark.django_db
def test_copies_in_metadata(authenticated_client, user, tag_target):
    hit = tag_target.hit
    source_id = _create_site(authenticated_client, tag_target).json()["id"]
    copy_id = _from_tag(authenticated_client, source_id).json()["id"]

    # a column each, by upload_name
    header, _, _ = get_metadata_fields(tag_target)
    assert "[Site] Active Site" in header
    assert "[Site] Active Site (2)" in header

    df = pd.DataFrame(
        {
            "Long code": [hit.longcode],
            "[Site] Active Site": [False],
            "[Site] Active Site (2)": [True],
        }
    )
    errors = sync_curated_tags(
        df,
        list(df.columns[1:]),
        SiteObservation.objects.filter(pk=hit.pk),
        tag_target,
        user,
    )
    assert not errors
    assert not SiteObservationTag.objects.get(pk=source_id).site_observations.exists()
    assert list(SiteObservationTag.objects.get(pk=copy_id).site_observations.all()) == [
        hit
    ]


def _restore_from_file(user, tag_target, columns):
    hit = tag_target.hit
    df = pd.DataFrame({"Long code": [hit.longcode], **columns})
    return sync_curated_tags(
        df,
        list(df.columns[1:]),
        SiteObservation.objects.filter(pk=hit.pk),
        tag_target,
        user,
    )


@pytest.mark.django_db
def test_deleted_site_tag_restored_from_metadata(
    authenticated_client, user, tag_target
):
    source_id = _create_site(authenticated_client, tag_target).json()["id"]
    copy_id = _from_tag(authenticated_client, source_id).json()["id"]
    source = SiteObservationTag.objects.get(pk=source_id)

    # a deleted copy comes back from the original...
    assert authenticated_client.delete(f"{TAG_URL}{copy_id}/").status_code == 204
    errors = _restore_from_file(
        user,
        tag_target,
        {"[Site] Active Site": [False], "[Site] Active Site (2)": [True]},
    )
    assert not errors
    restored = SiteObservationTag.objects.get(
        target=tag_target, upload_name="Active Site (2)"
    )
    assert restored.pk != copy_id
    assert restored.tag == "Active Site"
    assert restored.site_definition == source.site_definition
    assert restored.help_text == source.help_text
    assert list(restored.site_observations.all()) == [tag_target.hit]

    # ... and a deleted original from a copy
    assert authenticated_client.delete(f"{TAG_URL}{source_id}/").status_code == 204
    errors = _restore_from_file(
        user,
        tag_target,
        {"[Site] Active Site": [True], "[Site] Active Site (2)": [True]},
    )
    assert not errors
    assert (
        SiteObservationTag.objects.get(
            target=tag_target, upload_name="Active Site"
        ).site_definition
        == source.site_definition
    )


@pytest.mark.django_db
def test_site_tag_not_restored_without_a_match(authenticated_client, user, tag_target):
    # nothing with the name left
    errors = _restore_from_file(user, tag_target, {"[Site] Gone": [True]})
    assert errors == [
        "Unknown tag '[Site] Gone', a Site tag can only be restored from"
        + " metadata as a copy of one with the same name"
    ]

    # same named tags defined differently, no telling which one it was
    source_id = _create_site(authenticated_client, tag_target).json()["id"]
    _from_tag(authenticated_client, source_id)
    SiteObservationTag.objects.filter(pk=source_id).update(
        site_definition=[{"chain": "C", "residues": [1]}]
    )
    errors = _restore_from_file(user, tag_target, {"[Site] Active Site (3)": [True]})
    assert errors == [
        "Site tags named 'Active Site' have different site definitions,"
        + " can't tell which one '[Site] Active Site (3)' was"
    ]
    assert not SiteObservationTag.objects.filter(upload_name="Active Site (3)").exists()
