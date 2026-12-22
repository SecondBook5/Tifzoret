"""Exercise BAM audit web state and artifact contracts without running a genome-wide job."""

import fcntl
from io import BytesIO
from pathlib import Path

import pytest

pytest.importorskip("flask")
pytest.importorskip("pandas")
write_json = pytest.importorskip("tifzoret.genetics_jobs").write_json
create_app = pytest.importorskip("tifzoret.web").create_app
bind_received_alignments = pytest.importorskip("tifzoret.bam_genetics").bind_received_alignments

HEADERS = {"X-Tifzoret": "workspace"}


def test_receipt_audit_matches_only_received_bams_and_indexes():
    import pandas as pd

    files = {"core/a.bam": Path("/uploads/core/a.bam"), "core/b.bam": Path("/uploads/core/b.bam")}
    indexes = {name + ".bai": Path(str(path) + ".bai") for name, path in files.items()}
    sheet = pd.DataFrame({"sample": ["b", "a"], "bam": ["/old/b.bam", "/old/a.bam"]})
    bind_received_alignments(sheet, files, indexes)
    assert sheet.bam.tolist() == ["/uploads/core/b.bam", "/uploads/core/a.bam"]
    assert sheet.bai.tolist() == ["/uploads/core/b.bam.bai", "/uploads/core/a.bam.bai"]
    with pytest.raises(ValueError, match="every received BAM"):
        bind_received_alignments(sheet.iloc[:1].copy(), files, indexes)


def test_invalid_upload_leaves_no_ready_run(tmp_path):
    client = create_app(tmp_path / "studies").test_client()
    assert client.post("/genetics/prepare").status_code == 403
    response = client.post(
        "/genetics/prepare",
        headers=HEADERS,
        data={
            "samples": (BytesIO(b"sample\tbam\tbai\n"), "samples.tsv"),
            "factors": "missing",
        },
    )
    assert response.status_code == 400
    assert "factor" in response.json["error"]
    assert not list((tmp_path / "bam-genetics").iterdir())


def test_running_job_and_completed_verdict(tmp_path):
    client = create_app(tmp_path / "studies").test_client()
    key = "a" * 32
    folder = tmp_path / "bam-genetics" / key
    folder.mkdir(parents=True)
    state = dict(status="running", title="Audit", created="today", samples=4)
    write_json(folder / "state.json", state)
    base = "/genetics/" + key
    with (folder / "lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        assert client.get(base + "/status").json["status"] == "running"
        assert client.post(base + "/run", headers=HEADERS).status_code == 400
    assert client.get(base + "/status").json["status"] == "interrupted"
    evidence = folder / "results/cohort/ancestry"
    evidence.mkdir(parents=True)
    (evidence / "contrast_safety.tsv").write_text("contrast\tworst_pair_fixed\ncondition\tNA\n")
    write_json(folder / "state.json", dict(state, status="completed"))
    assert client.get(base + "/status").json["verdicts"] == [{"contrast": "condition", "worst_pair_fixed": "NA"}]
    assert client.get(base + "/files/contrast_safety.tsv").status_code == 200
    assert client.get(base + "/files/state.json").status_code == 404
