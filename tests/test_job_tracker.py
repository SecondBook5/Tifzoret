"""The tracker follows run ownership and counts steps only for the current attempt."""

import fcntl
import json

import pytest

pytest.importorskip("flask")
pytest.importorskip("pandas")
create_app = pytest.importorskip("tifzoret.web").create_app
progress = pytest.importorskip("tifzoret.web.run_progress").progress


def test_progress_survives_verbose_logs_and_starts_over_for_a_retry(tmp_path):
    log = tmp_path / "run.log"
    log.write_bytes(b"12 of 30 steps (40%) done\n" + b"diagnostic\n" * 12000)
    assert progress(log) == {"done": 12, "total": 30}
    retry = log.stat().st_size
    with log.open("ab") as stream:
        stream.write(b"Starting again\n")
    assert progress(log, retry) is None
    with log.open("ab") as stream:
        stream.write(b"Building DAG of jobs...\n1 of 18 steps (6%) done\n")
    assert progress(log, retry) == {"done": 1, "total": 18}


def test_tracker_links_and_counts_only_live_workers(tmp_path):
    root = tmp_path / "studies"
    client = create_app(root).test_client()
    study = root / ("a" * 32)
    study.mkdir()
    (study / "project.yaml").write_text("project:\n  title: Expression study\n")
    (study / "run.log").write_text("2 of 10 steps (20%) done\n")
    audit = tmp_path / "bam-genetics" / ("c" * 32)
    audit.mkdir(parents=True)
    (audit / "state.json").write_text(
        json.dumps(dict(status="ready", title="Checked BAMs", created="2026-11-09T00:00:00Z"))
    )
    with (study / "worker.lock").open("w") as worker:
        fcntl.flock(worker, fcntl.LOCK_EX)
        page = client.get("/jobs").text
        assert client.get("/jobs/summary").json == {"running": 1}
        assert f'href="/study/{study.name}"' in page and "2 of 10 steps" in page
        assert f'href="/genetics/{audit.name}"' in page and "Inputs checked" in page
    assert client.get("/jobs/summary").json == {"running": 0}
    assert "Interrupted" in client.get("/jobs/activity").text
