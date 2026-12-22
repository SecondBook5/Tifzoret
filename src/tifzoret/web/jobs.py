"""Workspace-wide activity from the same persistent state used by each run page."""

from datetime import datetime, timezone

from flask import Blueprint, jsonify, make_response, render_template, request, url_for

from tifzoret.genetics_jobs import job_states
from . import bam_genetics
from .run_progress import progress
from .store import study_root
from .studies import study_catalog

bp = Blueprint("jobs", __name__)


def file_time(path):
    return datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat()


def activity(with_progress=True):
    rows = []
    studies, _ = study_catalog()
    for study in studies:
        path = study_root() / study["id"]
        url = url_for("studies.home", key=study["id"])
        if not study["imported"]:
            log = path / "run.log"
            rows.append(
                dict(
                    title=study["title"],
                    kind="Gene expression",
                    status=study["state"].lower(),
                    url=url,
                    updated=file_time(log),
                    steps=progress(log) if with_progress else None,
                )
            )
        for audit in job_states(path / "genetics-jobs"):
            log = path / "genetics-jobs" / audit["id"] / "job.log"
            rows.append(
                dict(
                    title=study["title"],
                    kind="Contrast safety audit",
                    status=audit["status"],
                    url=url + "#audit",
                    updated=audit.get("finished") or audit["started"],
                    steps=progress(log) if with_progress else None,
                )
            )
    for state_file in bam_genetics.directory().glob("*/state.json"):
        path = state_file.parent
        state = bam_genetics.run_state(path)
        rows.append(
            dict(
                title=state["title"],
                kind="BAM genetics audit",
                status=state["status"],
                url=url_for("bam_genetics.index", key=path.name),
                updated=state.get("finished") or state.get("started") or state["created"],
                steps=progress(path / "run.log", state.get("log_start", 0)) if with_progress else None,
            )
        )
    rows.sort(key=lambda row: row["updated"], reverse=True)
    return rows


@bp.get("/jobs")
@bp.get("/jobs/activity", endpoint="activity")
def tracker():
    jobs = activity()
    groups = [
        (label, [job for job in jobs if job["status"] in statuses])
        for label, statuses in [
            ("Running", {"running"}),
            ("Needs attention", {"failed", "interrupted"}),
            ("Ready to start", {"ready"}),
            ("Completed", {"completed"}),
        ]
    ]
    partial = request.endpoint == "jobs.activity"
    response = make_response(render_template("job_rows.html" if partial else "jobs.html", groups=groups))
    response.headers["Cache-Control"] = "no-store"
    return response


@bp.get("/jobs/summary")
def summary():
    rows = activity(with_progress=False)
    response = jsonify(running=sum(row["status"] == "running" for row in rows))
    response.headers["Cache-Control"] = "no-store"
    return response
