"""Expose the cohort verdict and its source figures for the active contrast."""

import json
from pathlib import Path

from flask import Blueprint, abort, jsonify, request, send_file

from tifzoret.contrast_audit import saved_audit_file

from .store import contrast_row, imported, project, study_root

bp = Blueprint("audits", __name__)


def audit_record(key):
    imported(key)
    path = saved_audit_file(study_root() / key)
    if not path.exists():
        return {}
    audit = json.loads(path.read_text())
    published = path.parent / "genetics-jobs/published.json"
    if published.exists():
        job_id = json.loads(published.read_text())["id"]
        receipt = json.loads((published.parent / job_id / "receipt.json").read_text())
        audit.update({k: receipt[k] for k in ("source", "verdicts", "sha256")})
    return audit


@bp.get("/study/<key>/audit")
def cohort_audit(key):
    audit = audit_record(key)
    return jsonify(
        verdict=audit.get("verdicts", {}).get(contrast_row(key).contrast_id),
        source=audit.get("source"),
        sha256=audit.get("sha256"),
        figures=list(audit.get("figures", {})),
        bam_run=audit.get("bam_run"),
    )


@bp.get("/study/<key>/audit-figure")
def audit_figure(key):
    path = audit_record(key).get("figures", {}).get(request.args.get("figure"))
    if not path or not Path(path).is_file():
        abort(404)
    return send_file(path)


def genetics_study(key):
    study = project(key)
    if not audit_record(key):
        abort(404)
    return study


@bp.post("/study/<key>/genetics/check")
def genetics_check(key):
    import subprocess
    from tifzoret.genetics_jobs import check

    try:
        return jsonify(check(genetics_study(key)))
    except subprocess.CalledProcessError as error:
        raise ValueError(error.stdout or str(error)) from error


@bp.post("/study/<key>/genetics/run")
def genetics_run(key):
    from tifzoret.genetics_jobs import start

    return jsonify(id=start(genetics_study(key))), 202


@bp.get("/study/<key>/genetics/jobs")
def genetics_jobs(key):
    from tifzoret.genetics_jobs import job_states

    study = genetics_study(key)
    return jsonify(jobs=job_states(study / "genetics-jobs"), verdicts=audit_record(key)["verdicts"])


@bp.get("/study/<key>/genetics/jobs/<job_id>/<name>")
def genetics_artifact(key, job_id, name):
    import re
    from tifzoret.contrast_audit import ancestry_dir
    from tifzoret.genetics_jobs import FILES, profile_for

    if not re.fullmatch("[0-9a-f]{32}", job_id) or name not in FILES:
        abort(404)
    study = genetics_study(key)
    root = study / "genetics-jobs" / job_id
    path = (ancestry_dir(profile_for(study), root) if name.endswith(".tsv") else root) / name
    if not path.is_file():
        abort(404)
    return send_file(path, as_attachment=name.endswith(".tsv"))
