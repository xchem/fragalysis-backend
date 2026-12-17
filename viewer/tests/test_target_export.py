"""The /api/target_export/ endpoint and its task and cleanup (viewer.target_export).

Celery runs eagerly in the tests, so a POST builds the archive before it returns.
"""

from datetime import datetime, timedelta, timezone
from pathlib import Path

import pytest

from viewer import target_export as target_export_module
from viewer.models import Target, TargetExport
from viewer.target_export import build_target_export, expire_target_exports
from viewer.target_transfer import TargetTransferError, import_target

# pytest patterns that pylint misreads.
# pylint: disable=redefined-outer-name,unused-argument

URL = "/api/target_export/"


@pytest.fixture
def media_root(settings, tmp_path) -> Path:
    root = tmp_path / "media"
    (root / settings.TARGET_LOADER_MEDIA_DIRECTORY).mkdir(parents=True)
    (root / settings.COMPUTED_SET_MEDIA_DIRECTORY).mkdir(parents=True)
    settings.MEDIA_ROOT = str(root)
    return root


@pytest.fixture
def target(make_project, make_target, user) -> Target:
    return make_target(make_project("proposal", members=[user]), title="Mpro")


def _building(target, **kwargs) -> TargetExport:
    return TargetExport.objects.create(
        target=target,
        target_title=target.title,
        project_title=target.project.title,
        **kwargs,
    )


def test_export_builds_an_archive_that_restores(
    authenticated_client, user, target, media_root
):
    """POST builds the archive; download hands it to nginx; it restores."""
    response = authenticated_client.post(URL, {"target": target.pk}, format="json")

    assert response.status_code == 202
    body = response.json()
    assert body["status"] == "READY", body
    assert body["requested_by"] == user.username
    assert body["target_title"] == "Mpro"
    archive = media_root / "target_exports" / body["id"] / body["file_name"]
    assert archive.is_file()
    assert body["file_size"] == archive.stat().st_size

    status = authenticated_client.get(body["url"])
    assert status.status_code == 200
    assert status.json()["download_url"] == body["download_url"]

    download = authenticated_client.get(body["download_url"])
    assert download.status_code == 200
    assert (
        download["X-Accel-Redirect"]
        == f"/target_exports/{body['id']}/{body['file_name']}"
    )
    assert body["file_name"] in download["Content-Disposition"]

    # The archive is what import_target restores.
    target.delete()
    result = import_target(archive)
    assert result.target.title == "Mpro"
    assert result.target.project.title == "proposal"
    # The record survives the target's deletion, without its link.
    assert TargetExport.objects.get(uid=body["id"]).target is None


def test_anonymous_is_refused(api_client, target, media_root):
    response = api_client.post(URL, {"target": target.pk}, format="json")

    assert response.status_code == 403
    assert not TargetExport.objects.exists()


@pytest.mark.parametrize("open_to_public", [False, True])
def test_non_member_is_refused(
    authenticated_client,
    make_project,
    make_target,
    media_root,
    open_to_public,
):
    """A public project's target needs membership too: the archive holds
    every user's sessions and snapshots."""
    other = make_target(make_project("other", open_to_public=open_to_public))

    response = authenticated_client.post(URL, {"target": other.pk}, format="json")

    assert response.status_code == 404
    assert not TargetExport.objects.exists()


def test_bad_target_id_is_rejected(authenticated_client, media_root):
    response = authenticated_client.post(URL, {"target": "Mpro"}, format="json")

    assert response.status_code == 400


def test_exports_are_visible_only_to_members(
    authenticated_client, target, make_project, make_target, media_root
):
    """Status, download and list hide exports of other projects' targets."""
    mine = _building(target)
    theirs = _building(make_target(make_project("other"), title="Other"))

    listed = authenticated_client.get(URL).json()
    assert [e["id"] for e in listed] == [str(mine.uid)]
    assert authenticated_client.get(f"{URL}{theirs.uid}/").status_code == 404
    assert authenticated_client.get(f"{URL}{theirs.uid}/download/").status_code == 404


def test_anonymous_cannot_see_exports(api_client, target, media_root):
    export = _building(target)

    assert api_client.get(URL).status_code == 403
    assert api_client.get(f"{URL}{export.uid}/").status_code == 403
    assert api_client.get(f"{URL}{export.uid}/download/").status_code == 403


def test_list_filters_by_target(
    authenticated_client, user, make_project, make_target, media_root
):
    project = make_project("proposal", members=[user])
    first = _building(make_target(project, title="First"))
    _building(make_target(project, title="Second"))

    listed = authenticated_client.get(URL, {"target": first.target_id}).json()

    assert [e["id"] for e in listed] == [str(first.uid)]


def test_export_already_building_is_returned(authenticated_client, target, media_root):
    """A second request joins the export in progress instead of building again."""
    running = _building(target)

    response = authenticated_client.post(URL, {"target": target.pk}, format="json")

    assert response.status_code == 202
    assert response.json()["id"] == str(running.uid)
    assert response.json()["status"] == "BUILDING"
    assert TargetExport.objects.count() == 1


def test_finished_export_is_not_reused(authenticated_client, target, media_root):
    """The data may have changed since: a new request builds a new archive."""
    _building(target, finished=datetime.now(timezone.utc), file_name="old.tar.gz")

    response = authenticated_client.post(URL, {"target": target.pk}, format="json")

    assert response.status_code == 202
    assert TargetExport.objects.count() == 2


def test_capacity_is_enforced(
    settings,
    authenticated_client,
    target,
    make_project,
    make_target,
    media_root,
):
    settings.TARGET_EXPORT_MAX_CONCURRENT = 1
    _building(make_target(make_project("other"), title="Other"))

    response = authenticated_client.post(URL, {"target": target.pk}, format="json")

    assert response.status_code == 429
    assert TargetExport.objects.count() == 1


def test_download_before_ready_is_refused(authenticated_client, target, media_root):
    running = _building(target)

    response = authenticated_client.get(f"{URL}{running.uid}/download/")

    assert response.status_code == 409


@pytest.mark.parametrize(
    "exception, error",
    [
        (TargetTransferError("Refused for a reason"), "Refused for a reason"),
        (RuntimeError("internal detail"), "The export failed unexpectedly"),
    ],
)
def test_failed_export_records_the_error(
    monkeypatch, authenticated_client, target, media_root, exception, error
):
    """A failure is recorded on the record and its directory removed; an
    unexpected exception's text isn't shown to the caller."""

    def _fail(target, out_path):
        Path(out_path).write_bytes(b"half an archive")
        raise exception

    monkeypatch.setattr(target_export_module, "export_target", _fail)

    response = authenticated_client.post(URL, {"target": target.pk}, format="json")

    body = response.json()
    assert body["status"] == "FAILED"
    assert body["error"].startswith(error)
    assert "internal detail" not in body["error"]
    assert body["download_url"] is None
    assert not (media_root / "target_exports" / body["id"]).exists()


def test_export_of_deleted_target_fails(target, media_root):
    export = _building(target)
    target.delete()

    build_target_export(export.pk)

    export.refresh_from_db()
    assert export.status == TargetExport.FAILED
    assert export.error == "The target was deleted"


def test_cleanup_expires_old_archives_and_gives_up_lost_tasks(
    settings, target, make_project, make_target, media_root
):
    settings.TARGET_EXPORT_KEEP_H = 24
    settings.TARGET_EXPORT_MAX_RUNTIME_M = 60
    now = datetime.now(timezone.utc)
    other = make_target(make_project("other"), title="Other")

    def _with_dir(export):
        export.directory().mkdir(parents=True)
        (export.directory() / "a.tar.gz").write_bytes(b"archive")
        return export

    old = _with_dir(_building(target, finished=now - timedelta(hours=25)))
    fresh = _with_dir(_building(target, finished=now - timedelta(hours=1)))
    lost = _with_dir(_building(other))
    running = _with_dir(_building(other))
    # created is auto_now_add, so age the records afterwards.
    TargetExport.objects.filter(pk__in=[old.pk, lost.pk]).update(
        created=now - timedelta(hours=26)
    )
    TargetExport.objects.filter(pk=fresh.pk).update(created=now - timedelta(hours=2))
    TargetExport.objects.filter(pk=running.pk).update(
        created=now - timedelta(minutes=30)
    )

    expire_target_exports()

    for export in (old, fresh, lost, running):
        export.refresh_from_db()
    assert old.status == TargetExport.EXPIRED
    assert not old.directory().exists()
    assert fresh.status == TargetExport.READY
    assert fresh.directory().exists()
    assert lost.status == TargetExport.FAILED
    assert "60 minutes" in lost.error
    assert not lost.directory().exists()
    assert running.status == TargetExport.BUILDING
    assert running.directory().exists()


def test_archive_finished_after_giving_up_is_removed(monkeypatch, target, media_root):
    """If cleanup gave up on an export that then finishes, the late archive goes."""
    export = _building(target)
    real_export = target_export_module.export_target

    def _slow(target, out_path):
        result = real_export(target, out_path)
        TargetExport.objects.filter(pk=export.pk).update(error="given up")
        return result

    monkeypatch.setattr(target_export_module, "export_target", _slow)

    build_target_export(export.pk)

    export.refresh_from_db()
    assert export.status == TargetExport.FAILED
    assert export.error == "given up"
    assert not export.directory().exists()
