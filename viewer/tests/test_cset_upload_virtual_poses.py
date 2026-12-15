"""Tests for the poses a computed-set upload creates (``MolOps``).

Every virtual observation gets a pose of its own; it never joins a pose of
target-loader observations or of earlier virtual ones. A pose needs a canon
site, resolved in this order:

1. the inspirations (``ref_mols``), when they all sit in the same canon site;
2. the reference observation (``ref_pdb``), when it is an observation rather
   than a PDB from the uploaded zip;
3. the ``canon_site`` property of the molecule, naming a current (not
   superseded) canon site of the target. It is metadata, never stored as a score.

If none of these resolves, the upload fails.
"""
# pylint: disable=redefined-outer-name,unused-argument
from datetime import datetime, timezone

import pytest
from rdkit import Chem

from viewer.cset_upload import MolOps, blank_mol_vals
from viewer.models import (
    CanonSite,
    ComputedSet,
    Experiment,
    ExperimentUpload,
    Pose,
    ResultProperty,
    SiteObservation,
    TagCategory,
)

# the categories TagManager.tag_new_site_observations looks up
TAG_CATEGORIES = (
    "Other",
    "CanonSites",
    "ConformerSites",
    "Quatassemblies",
    "Crystalforms",
    "CrystalformSites",
)

HEADER = {
    "ref_url": "https://example.com/method",
    "submitter_name": "Tester",
    "submitter_email": "tester@example.com",
    "submitter_institution": "Lab",
    "generation_date": "2026-12-02",
    "method": "posetest",
}

# the zip PDB as PdbOps.save_pdb_zip leaves it, keyed by code
ZIP_PDB = "upload1"


@pytest.fixture
def media_root(settings, tmp_path):
    root = tmp_path / "media"
    root.mkdir()
    settings.MEDIA_ROOT = str(root)
    return root


@pytest.fixture
def make_site_target(media_root, user, make_project, make_target, make_canon_site_conf):
    """Factory for a target with one observation per (code, canon site) pair."""

    def _make(title, observations):
        project = make_project(f"{title}-proposal", members=[user])
        target = make_target(project, title=title)
        for category in TAG_CATEGORIES:
            TagCategory.objects.get_or_create(category=category)
        target.zip_archive = f"{title}_proposal"
        target.save()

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
        for code, canon_site in observations.items():
            crystal = code.rstrip("abcdefghijklmnopqrstuvwxyz")
            experiment = Experiment.objects.create(
                experiment_upload=upload,
                code=f"{title}-{crystal}",
                pdb_info=f"crystallographic_files/{crystal}.pdb",
            )
            SiteObservation.objects.create(
                code=code,
                experiment=experiment,
                canon_site_conf=make_canon_site_conf(experiment, canon_site),
                smiles="CCO",
                version=1,
            )
        return target

    return _make


@pytest.fixture
def site_target(make_site_target):
    """x0001a and x0002a share canon site A1, x0003a is in B1, x0004a in C1."""
    return make_site_target(
        "Poses",
        {"x0001a": "A1", "x0002a": "A1", "x0003a": "B1", "x0004a": "C1"},
    )


@pytest.fixture
def zip_pdb(media_root):
    (media_root / "tmp").mkdir(exist_ok=True)
    (media_root / "tmp" / f"{ZIP_PDB}.pdb").write_text("ATOM\n", encoding="utf-8")
    return {ZIP_PDB: f"tmp/{ZIP_PDB}.pdb"}


@pytest.fixture
def upload(tmp_path, user, site_target):
    """Upload an SDF with one data molecule per dict of properties.

    Each dict needs ``ref_mols`` and ``ref_pdb``, and may have ``smiles`` and
    ``canon_site``. ``describe`` names properties the header molecule describes.
    """

    def _upload(*mols, zfile=None, describe=()):
        sdf = tmp_path / "upload.sdf"
        writer = Chem.SDWriter(str(sdf))
        header = Chem.MolFromSmiles("C")
        header.SetProp("_Name", "ver_1.2")
        for key, value in HEADER.items():
            header.SetProp(key, value)
        for name in describe:
            header.SetProp(name, f"description of {name}")
        writer.write(header)

        for i, props in enumerate(mols):
            props = dict(props)
            mol = Chem.MolFromSmiles(props.pop("smiles", "CC" + "C" * i))
            mol.SetProp("_Name", f"mol_{i}")
            for key, value in props.items():
                mol.SetProp(key, value)
            writer.write(mol)
        writer.close()

        submitter_name, submitter_method, version = blank_mol_vals(str(sdf))
        computed_set, _ = MolOps(
            user_id=user.pk,
            sdf_filename=str(sdf),
            submitter_name=submitter_name,
            submitter_method=submitter_method,
            target=site_target.pk,
            version=version,
            zfile=zfile,
            zfile_hashvals={} if zfile is not None else None,
            computed_set_id=None,
        ).task()
        return computed_set

    return _upload


def _virtual_observations(computed_set):
    return SiteObservation.objects.filter(
        computedsetsiteobservation__computed_set=computed_set
    ).order_by("virtual_molecule_name")


def _canon_sites(computed_set):
    return [so.pose.canon_site.name for so in _virtual_observations(computed_set)]


def _assert_nothing_uploaded():
    assert not ComputedSet.objects.exists()
    assert not SiteObservation.objects.filter(experiment__isnull=True).exists()
    assert not Pose.objects.exists()


@pytest.mark.django_db
def test_every_virtual_observation_gets_a_pose_of_its_own(site_target, upload):
    # same compound twice: the old code put the second into the first's pose
    computed_set = upload(
        {"smiles": "CCN", "ref_mols": "x0001a", "ref_pdb": "x0001a"},
        {"smiles": "CCN", "ref_mols": "x0001a", "ref_pdb": "x0001a"},
    )

    observations = list(_virtual_observations(computed_set))
    assert len(observations) == 2
    assert observations[0].pose != observations[1].pose
    for so in observations:
        assert so.pose.main_site_observation == so
        assert list(so.pose.site_observations.all()) == [so]
        assert so.pose.compound == so.cmpd
        assert so.pose.display_name == so.virtual_name
    # the target-loader observations are untouched
    assert not SiteObservation.objects.filter(
        experiment__isnull=False, pose__isnull=False
    ).exists()


@pytest.mark.django_db
def test_single_inspiration_gives_the_canon_site(site_target, upload):
    computed_set = upload({"ref_mols": "x0003a", "ref_pdb": "x0004a"})

    assert _canon_sites(computed_set) == ["B1"]


@pytest.mark.django_db
def test_inspirations_in_one_canon_site_win_over_the_reference(site_target, upload):
    # two inspirations, one canon site: not taken for a disagreement
    computed_set = upload({"ref_mols": "x0001a,x0002a", "ref_pdb": "x0004a"})

    assert _canon_sites(computed_set) == ["A1"]


@pytest.mark.django_db
def test_disagreeing_inspirations_fall_back_to_the_reference(site_target, upload):
    computed_set = upload(
        {"ref_mols": "x0001a,x0003a", "ref_pdb": "x0004a", "canon_site": "B1"}
    )

    # the reference wins over the property
    assert _canon_sites(computed_set) == ["C1"]


@pytest.mark.django_db
def test_zip_reference_falls_back_to_the_canon_site_property(
    site_target, upload, zip_pdb
):
    computed_set = upload(
        {"ref_mols": "x0001a,x0003a", "ref_pdb": ZIP_PDB, "canon_site": " C1 "},
        zfile=zip_pdb,
    )

    assert _canon_sites(computed_set) == ["C1"]


@pytest.mark.django_db
def test_unresolved_canon_site_fails_the_upload(site_target, upload, zip_pdb):
    with pytest.raises(ValueError, match="canon_site.*mol_0"):
        upload({"ref_mols": "x0001a,x0003a", "ref_pdb": ZIP_PDB}, zfile=zip_pdb)

    _assert_nothing_uploaded()


@pytest.mark.django_db
def test_unknown_canon_site_fails_the_upload(site_target, upload, zip_pdb):
    with pytest.raises(ValueError, match="nosuch"):
        upload(
            {"ref_mols": "x0001a,x0003a", "ref_pdb": ZIP_PDB, "canon_site": "nosuch"},
            zfile=zip_pdb,
        )

    _assert_nothing_uploaded()


@pytest.mark.django_db
def test_superseded_canon_site_fails_the_upload(site_target, upload, zip_pdb):
    CanonSite.objects.filter(name="C1").update(superseded=True)

    with pytest.raises(ValueError, match="C1"):
        upload(
            {"ref_mols": "x0001a,x0003a", "ref_pdb": ZIP_PDB, "canon_site": "C1"},
            zfile=zip_pdb,
        )

    _assert_nothing_uploaded()


@pytest.mark.django_db
def test_canon_site_of_another_target_fails_the_upload(
    site_target, make_site_target, upload, zip_pdb
):
    make_site_target("Other", {"x0009a": "Elsewhere"})

    with pytest.raises(ValueError, match="Elsewhere"):
        upload(
            {
                "ref_mols": "x0001a,x0003a",
                "ref_pdb": ZIP_PDB,
                "canon_site": "Elsewhere",
            },
            zfile=zip_pdb,
        )

    _assert_nothing_uploaded()


@pytest.mark.django_db
def test_canon_site_property_is_not_stored_as_a_score(site_target, upload, zip_pdb):
    upload(
        {
            "ref_mols": "x0001a,x0003a",
            "ref_pdb": ZIP_PDB,
            "canon_site": "C1",
            "score": "1.5",
        },
        zfile=zip_pdb,
        describe=("canon_site", "score"),
    )

    stored = set(
        ResultProperty.objects.filter(target=site_target).values_list(
            "result_property", flat=True
        )
    )
    assert "score" in stored
    assert "canon_site" not in stored
