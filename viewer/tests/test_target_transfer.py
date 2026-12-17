"""Tests for copying a target between stacks (``viewer.target_transfer``).

A small target is built by hand with every awkward relation the restore must
rebuild: the canon-site / observation / pose cycle, a computed set whose
observations hang off it only through a join table, a snapshot with a parent,
tags, results and pgvector coordinates. It is exported, and restored into the
same database while the original still exists, so restored rows must point at
each other rather than at whatever sits at the source's primary keys.
"""

import io
import json
import tarfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pytest
from django.contrib.auth.models import User
from django.core.management import call_command
from django.core.management.base import CommandError
from django.db import connection
from django.db.models import Q

from viewer.models import (
    ActivityPoint,
    AtomCoordinates,
    CanonSite,
    Compound,
    CompoundIdentifier,
    CompoundIdentifierType,
    ComputedInspiration,
    ComputedSet,
    Experiment,
    ExperimentUpload,
    Pose,
    Project,
    QualityStatusType,
    QuatAssembly,
    Result,
    ResultProperty,
    ResultUpload,
    ResultValueDataType,
    SessionProject,
    SiteObservation,
    SiteObservationQualityStatus,
    SiteObservationTag,
    Snapshot,
    TagCategory,
    Target,
    Xtalform,
    XtalformQuatAssembly,
    XtalformSite,
)
from viewer.target_transfer import (
    TargetTransferError,
    export_target,
    import_target,
    unhandled_relations,
)
from viewer.tests.test_target_delete import _add_computed_set, _make_media_root

# pylint: disable=redefined-outer-name,unused-argument


def _write(media_root: Path, rel: str, text: str) -> str:
    path = media_root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return rel


@pytest.fixture
def clone_source(
    db,
    settings,
    tmp_path,
    user,
    make_user,
    make_project,
    make_target,
    make_canon_site_conf,
):
    """A target with one of everything; returns (target, media_root)."""
    media_root = _make_media_root(settings, tmp_path)
    scientist = make_user("scientist")
    project = make_project("proposal", members=[user])
    target = make_target(project, title="Clone")
    target.zip_archive = "Clone_proposal"
    target.save()
    loader = f"{settings.TARGET_LOADER_MEDIA_DIRECTORY}/Clone_proposal"

    upload = ExperimentUpload.objects.create(
        project=project,
        target=target,
        committer=user,
        commit_datetime=datetime(2026, 1, 1, tzinfo=timezone.utc),
        file=_write(media_root, "experiment-upload/clone.tgz", "bundle"),
    )
    experiment = Experiment.objects.create(
        experiment_upload=upload,
        code="Clone-x0001",
        pdb_info=_write(media_root, f"{loader}/x0001.pdb", "pdb"),
        map_info=[
            _write(media_root, f"{loader}/x0001_event.ccp4", "map1"),
            _write(media_root, f"{loader}/x0001_2fofc.ccp4", "map2"),
        ],
    )
    conf = make_canon_site_conf(experiment, "A1")
    xtalform = Experiment.objects.get(pk=experiment.pk).xtalform
    assembly = QuatAssembly.objects.create(name="large", chains="AB")
    XtalformQuatAssembly.objects.create(
        xtalform=xtalform, quat_assembly=assembly, assembly_id="1", chains="A"
    )
    # A canon site no observation points at still belongs to the target.
    XtalformSite.objects.create(
        xtalform=xtalform,
        canon_site=CanonSite.objects.create(name="B2", residues=[]),
        lig_chain="B",
        residues=[],
        xtalform_site_id="B2",
    )

    id_type, _ = CompoundIdentifierType.objects.get_or_create(name="Enamine")
    compound = Compound.objects.create(
        project=project,
        smiles="CCO",
        inchi="InChI=1S/CCO",
        inchi_key="LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
    )
    identifier = CompoundIdentifier.objects.create(
        type=id_type, compound=compound, name="Z1"
    )
    compound.current_identifier = identifier
    compound.save()

    observation = SiteObservation.objects.create(
        code="x0001a",
        experiment=experiment,
        canon_site_conf=conf,
        xtalform_site=conf.canon_site.xtalformsite_set.first(),
        cmpd=compound,
        smiles="CCO",
        bound_file=_write(media_root, f"{loader}/x0001a_bound.pdb", "bound"),
    )
    pose = Pose.objects.create(
        canon_site=conf.canon_site, compound=compound, main_site_observation=observation
    )
    observation.pose = pose
    observation.save()
    conf.ref_site_observation = observation
    conf.save()
    canon_site = conf.canon_site
    canon_site.ref_conf_site = conf
    canon_site.save()

    AtomCoordinates.objects.create(
        site_observation=observation, atom_number=1, coords=[1.0, 2.0, 3.0]
    )
    status, _ = QualityStatusType.objects.get_or_create(status="good")
    SiteObservationQualityStatus.objects.create(
        site_observation=observation, status=status, comment="fine", user=scientist
    )

    cset = _add_computed_set(target, user, media_root, settings, name="clone")
    computed = ComputedSet.objects.get(pk=cset.pk).site_observations.get()
    computed.cmpd = compound
    computed.virtual_ref_observation = observation
    computed.smiles = "CCO"
    computed.save()
    ComputedInspiration.objects.create(
        site_observation=computed, computed_inspiration=observation, computed_set=cset
    )

    category = TagCategory.objects.create(category="Clone test")
    tag = SiteObservationTag.objects.create(
        tag="A1 site", category=category, target=target, user=scientist
    )
    tag.site_observations.add(observation, computed)

    session = SessionProject.objects.create(
        title="session", target=target, author=scientist
    )
    parent = Snapshot.objects.create(
        title="first", data="{}", session_project=session, author=scientist
    )
    Snapshot.objects.create(
        title="second",
        data="{}",
        session_project=session,
        author=scientist,
        parent=parent,
    )

    data_type, _ = ResultValueDataType.objects.get_or_create(
        data_type="float", defaults={"db_type": "float"}
    )
    prop = ResultProperty.objects.create(
        result_property="IC50", data_type=data_type, target=target
    )
    result_upload = ResultUpload.objects.create(
        target=target,
        uploaded_by=user,
        upload_file=_write(media_root, "assay_data/clone.csv", "csv"),
    )
    Result.objects.create(
        result_property=prop,
        result_upload=result_upload,
        site_observation=observation,
        compound=compound,
        float_value=1.5,
    )
    ActivityPoint.objects.create(
        target_id=target, cmpd_id=compound, activity=7.0, units="pIC50"
    )
    # Loader rows hold NULL in unset file columns; saving through the ORM writes ''.
    SiteObservation.objects.filter(pk=observation.pk).update(pdb_header_file=None)

    return target, media_root


def _observations(target):
    return SiteObservation.objects.filter(
        Q(experiment__experiment_upload__target=target)
        | Q(computedsetsiteobservation__computed_set__target=target)
    ).distinct()


def _name(obs):
    return obs.code or obs.virtual_name or obs.virtual_pdb_info.name if obs else None


# Typed loosely: mypy can't see filter_manager on the model classes.
_SCOPED_MODELS: tuple[Any, ...] = (Xtalform, QuatAssembly, CanonSite)


def _sorted(items):
    return sorted(items, key=repr)


def _attr(obj, name):
    return getattr(obj, name) if obj is not None else None


def _fingerprint(target) -> dict:
    """The target's content described by natural values, never by primary keys."""
    observations = _observations(target)
    return {
        "observations": _sorted(
            (
                _name(o),
                o.experiment.code if o.experiment else None,
                o.cmpd.inchi_key if o.cmpd else None,
                o.canon_site_conf.name if o.canon_site_conf else None,
                _name(o.pose.main_site_observation) if o.pose else None,
                _name(o.virtual_ref_observation),
                o.xtalform_site.xtalform_site_id if o.xtalform_site else None,
                str(o.bound_file),
                str(o.virtual_pdb_info),
            )
            for o in observations
        ),
        "canon_sites": _sorted(
            {
                (
                    o.canon_site_conf.canon_site.name,
                    _attr(o.canon_site_conf.canon_site.ref_conf_site, "name"),
                    _name(o.canon_site_conf.ref_site_observation),
                )
                for o in observations
                if o.canon_site_conf
            }
        ),
        "experiments": _sorted(
            (
                e.code,
                _attr(e.xtalform, "name"),
                str(e.pdb_info),
                tuple(e.map_info or ()),
            )
            for e in Experiment.objects.filter(experiment_upload__target=target)
        ),
        "assemblies": _sorted(
            (xqa.xtalform.name, xqa.quat_assembly.name, xqa.chains)
            for xqa in XtalformQuatAssembly.objects.filter(
                xtalform__experiment__experiment_upload__target=target
            )
        ),
        "computed_sets": _sorted(
            (
                cs.name,
                str(cs.submitted_sdf),
                cs.written_sdf_filename,
                _attr(cs.owner_user, "username"),
            )
            for cs in ComputedSet.objects.filter(target=target)
        ),
        "inspirations": _sorted(
            (
                _name(ci.site_observation),
                _name(ci.computed_inspiration),
                ci.computed_set.name,
            )
            for ci in ComputedInspiration.objects.filter(computed_set__target=target)
        ),
        "tags": _sorted(
            (
                t.tag,
                t.category.category,
                _attr(t.user, "username"),
                tuple(_sorted(_name(o) for o in t.site_observations.all())),
            )
            for t in SiteObservationTag.objects.filter(target=target)
        ),
        "snapshots": _sorted(
            (s.title, _attr(s.parent, "title"), _attr(s.author, "username"))
            for s in Snapshot.objects.filter(session_project__target=target)
        ),
        "results": _sorted(
            (
                r.result_property.result_property,
                r.float_value,
                _name(r.site_observation),
                _attr(r.compound, "inchi_key"),
            )
            for r in Result.objects.filter(result_property__target=target)
        ),
        "coords": _sorted(
            (_name(a.site_observation), tuple(a.coords.to_list()))
            for a in AtomCoordinates.objects.filter(site_observation__in=observations)
        ),
        "quality": _sorted(
            (_name(q.site_observation), q.status_id, _attr(q.user, "username"))
            for q in SiteObservationQualityStatus.objects.filter(
                site_observation__in=observations
            )
        ),
        "compounds": _sorted(
            (c.inchi_key, c.current_identifier.name if c.current_identifier else None)
            for c in Compound.objects.filter(
                siteobservation__in=observations
            ).distinct()
        ),
        "activity": _sorted(
            (a.cmpd_id.inchi_key, a.activity)
            for a in ActivityPoint.objects.filter(target_id=target)
        ),
        "scoped": {
            model.__name__: _sorted(
                model.filter_manager.by_target(target).values_list("name", flat=True)
            )
            for model in _SCOPED_MODELS
        },
        "xtalform_sites": _sorted(
            XtalformSite.filter_manager.by_target(target).values_list(
                "xtalform_site_id", "canon_site__name"
            )
        ),
        "init_date": target.init_date,
    }


def _move_aside(target, media_root, settings):
    """Rename the source's project and media directory so a restore can coexist."""
    project = target.project
    project.title = "proposal-original"
    project.save()
    loader = media_root / settings.TARGET_LOADER_MEDIA_DIRECTORY
    (loader / "Clone_proposal").rename(loader / "Clone_original")
    target.zip_archive = "Clone_original"
    target.save()


def _rewrite_archive(src: Path, dest: Path, edit_manifest=None, extra=None) -> None:
    with tarfile.open(src, "r:gz") as tar_in, tarfile.open(dest, "w:gz") as tar_out:
        for member in tar_in.getmembers():
            handle = tar_in.extractfile(member)
            assert handle is not None
            payload = handle.read()
            if member.name == "manifest.json" and edit_manifest:
                manifest = json.loads(payload)
                edit_manifest(manifest)
                payload = json.dumps(manifest).encode()
                member.size = len(payload)
            tar_out.addfile(member, io.BytesIO(payload))
            if member.name == "manifest.json" and extra:
                for name, data in extra:
                    info = tarfile.TarInfo(name)
                    info.size = len(data)
                    tar_out.addfile(info, io.BytesIO(data))


# --------------------------------------------------------------------------- #


def test_every_relation_has_an_export_policy(db):
    """A new FK out of an exported model must be classified in target_transfer."""
    assert not unhandled_relations()


def test_round_trip_alongside_the_original(clone_source, tmp_path, settings):
    target, media_root = clone_source
    before = _fingerprint(target)
    archive = export_target(target, tmp_path / "clone.tar.gz").path

    _move_aside(target, media_root, settings)
    original_after_move = _fingerprint(target)
    result = import_target(archive)

    restored = result.target
    assert restored.pk != target.pk
    assert restored.project.title == "proposal"
    assert _fingerprint(restored) == before
    # The original still holds its own rows, untouched by the restore.
    assert _fingerprint(Target.objects.get(pk=target.pk)) == original_after_move

    loader = media_root / settings.TARGET_LOADER_MEDIA_DIRECTORY / "Clone_proposal"
    assert (loader / "x0001a_bound.pdb").read_text() == "bound"
    assert (loader / "x0001_event.ccp4").read_text() == "map1"
    assert (media_root / "assay_data/clone.csv").is_file()
    # Computed-set files are shared by name and identical, so they were skipped.
    assert result.files_written == 4
    # A NULL file column stays NULL rather than becoming '' (Django's insert default).
    source_header, restored_header = (
        SiteObservation.objects.filter(
            code="x0001a", experiment__experiment_upload__target=t
        )
        .values_list("pdb_header_file", flat=True)
        .get()
        for t in (target, restored)
    )
    assert source_header is None
    assert restored_header is None


def test_replace_matches_shared_rows(clone_source, tmp_path):
    target, _ = clone_source
    before = _fingerprint(target)
    archive = export_target(target, tmp_path / "clone.tar.gz").path
    compounds = Compound.objects.count()
    identifiers = CompoundIdentifier.objects.count()
    projects = Project.objects.count()
    xtalforms = Xtalform.objects.count()
    assemblies = QuatAssembly.objects.count()
    canon_sites = CanonSite.objects.count()

    result = import_target(archive, replace=True)

    # delete_target removed the old crystal form, assembly and sites: no orphans.
    assert Xtalform.objects.count() == xtalforms
    assert QuatAssembly.objects.count() == assemblies
    assert CanonSite.objects.count() == canon_sites

    assert not Target.objects.filter(pk=target.pk).exists()
    assert _fingerprint(result.target) == before
    # The project and its compounds survive delete_target, so they are matched.
    assert Compound.objects.count() == compounds
    assert CompoundIdentifier.objects.count() == identifiers
    assert Project.objects.count() == projects
    assert result.matched["viewer.compound"] == 1


def test_existing_target_refused_without_replace(clone_source, tmp_path):
    target, _ = clone_source
    archive = export_target(target, tmp_path / "clone.tar.gz").path
    with pytest.raises(TargetTransferError, match="already exists"):
        import_target(archive)
    assert Target.objects.filter(title="Clone").count() == 1


def test_missing_users_become_inactive_placeholders(clone_source, tmp_path, settings):
    target, media_root = clone_source
    archive = export_target(target, tmp_path / "clone.tar.gz").path
    _move_aside(target, media_root, settings)
    User.objects.filter(username="scientist").update(username="renamed")

    import_target(archive)

    placeholder = User.objects.get(username="scientist")
    assert not placeholder.is_active
    assert not placeholder.has_usable_password()
    assert placeholder.email == ""


def test_archive_carries_only_usernames(clone_source, tmp_path):
    target, _ = clone_source
    archive = export_target(target, tmp_path / "clone.tar.gz").path
    with tarfile.open(archive, "r:gz") as tar:
        handle = tar.extractfile("data/auth.user.json")
        assert handle is not None
        users = json.loads(handle.read())
    assert {u["fields"]["username"] for u in users} >= {"scientist"}
    assert all(set(u["fields"]) == {"username"} for u in users)


def test_reference_into_another_target_is_nulled(clone_source, tmp_path, make_target):
    target, _ = clone_source
    other = make_target(target.project, title="Other")
    other_upload = ExperimentUpload.objects.create(
        project=target.project,
        target=other,
        committer=User.objects.first(),
        commit_datetime=datetime(2026, 1, 1, tzinfo=timezone.utc),
        file="experiment-upload/other.tgz",
    )
    foreign = SiteObservation.objects.create(
        code="y0001a",
        smiles="C",
        experiment=Experiment.objects.create(
            experiment_upload=other_upload, code="Other-y1"
        ),
    )
    computed = ComputedSet.objects.get(target=target).site_observations.get()
    computed.virtual_ref_observation = foreign
    computed.save()

    result = export_target(target, tmp_path / "clone.tar.gz")

    assert any(
        "virtual_ref_observation" in w and "as null" in w for w in result.warnings
    )
    assert result.row_counts["viewer.siteobservation"] == 2


def test_reference_to_missing_shared_row_is_nulled(clone_source, tmp_path):
    """Real data has experiments whose status_id names no ExperimentStatusType."""
    target, _ = clone_source
    with connection.cursor() as cursor:
        # The test never commits, so the deferred FK check never runs.
        cursor.execute("SET CONSTRAINTS ALL DEFERRED")
        cursor.execute(
            "UPDATE viewer_experiment SET status_id = 999999 WHERE code = 'Clone-x0001'"
        )

    result = export_target(target, tmp_path / "clone.tar.gz")

    with connection.cursor() as cursor:
        # pytest-django checks deferred constraints at teardown.
        cursor.execute("UPDATE viewer_experiment SET status_id = NULL")
    assert any(".status ->" in w and "as null" in w for w in result.warnings)
    assert result.row_counts["viewer.experiment"] == 1


def test_changed_shared_file_is_refused(clone_source, tmp_path, settings):
    target, media_root = clone_source
    archive = export_target(target, tmp_path / "clone.tar.gz").path
    _move_aside(target, media_root, settings)
    (media_root / "assay_data/clone.csv").write_text("edited")
    targets = Target.objects.count()

    with pytest.raises(TargetTransferError, match="different content"):
        import_target(archive)
    assert Target.objects.count() == targets


def test_newer_source_schema_is_refused(clone_source, tmp_path):
    target, _ = clone_source
    archive = export_target(target, tmp_path / "clone.tar.gz").path
    edited = tmp_path / "edited.tar.gz"
    _rewrite_archive(
        archive,
        edited,
        edit_manifest=lambda m: m["migrations"].append("viewer.9999_future"),
    )
    with pytest.raises(TargetTransferError, match="9999_future"):
        import_target(edited, replace=True)
    assert Target.objects.filter(pk=target.pk).exists()


def test_path_traversal_is_refused(clone_source, tmp_path):
    target, _ = clone_source
    archive = export_target(target, tmp_path / "clone.tar.gz").path
    edited = tmp_path / "evil.tar.gz"
    _rewrite_archive(archive, edited, extra=[("data/../../evil.json", b"[]")])
    with pytest.raises(TargetTransferError, match="Unsafe path"):
        import_target(edited, replace=True)
    assert Target.objects.filter(pk=target.pk).exists()


def test_commands_round_trip(clone_source, tmp_path):
    archive = tmp_path / "cmd.tar.gz"
    out = io.StringIO()
    call_command(
        "export_target",
        target="Clone",
        project="proposal",
        output=str(archive),
        stdout=out,
    )
    assert archive.is_file()

    with pytest.raises(CommandError, match="already exists"):
        call_command("import_target", str(archive), stdout=io.StringIO())
    out = io.StringIO()
    call_command("import_target", str(archive), replace=True, stdout=out)
    assert "Restored target Clone" in out.getvalue()


def test_export_command_takes_a_target_id(clone_source, tmp_path):
    target, _ = clone_source
    archive = tmp_path / "by_id.tar.gz"
    call_command(
        "export_target", str(target.pk), output=str(archive), stdout=io.StringIO()
    )
    assert archive.is_file()

    for kwargs in ({}, {"target": "Clone"}, {"project": "proposal"}):
        with pytest.raises(CommandError, match="Give a target id"):
            call_command("export_target", output=str(tmp_path / "x.tar.gz"), **kwargs)
    with pytest.raises(CommandError, match="Give a target id"):
        call_command(
            "export_target",
            str(target.pk),
            target="Clone",
            output=str(tmp_path / "x.tar.gz"),
        )
    with pytest.raises(CommandError, match="No target with id"):
        call_command("export_target", "999999", output=str(tmp_path / "x.tar.gz"))


def test_import_command_refused_in_production(clone_source, tmp_path, monkeypatch):
    target, _ = clone_source
    archive = export_target(target, tmp_path / "clone.tar.gz").path
    monkeypatch.setattr(
        "viewer.management.commands.import_target.deployment_mode_is_production",
        lambda: True,
    )
    with pytest.raises(CommandError, match="production"):
        call_command("import_target", str(archive), replace=True, stdout=io.StringIO())
