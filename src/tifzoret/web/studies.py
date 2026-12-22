"""Study library, run status, removal and restoration."""

import re

import yaml
from flask import Blueprint, abort, jsonify, render_template, request

from tifzoret.library import connect

from .experiment_review import recent_reviews
from .store import contrasts, imported, outputs, project, state, study_root
from .study_files import expression_source, owner_of

bp = Blueprint("studies", __name__)


def study_catalog():
    with connect(study_root()) as db:
        entries = db.execute("SELECT * FROM studies").fetchall()
    removed = {e["id"] for e in entries if e["removed"]}
    titles = {e["id"]: e["title"] for e in entries if e["title"]}
    studies = {
        e["id"]: dict(id=e["id"], title=e["title"], state="Completed", imported=True) for e in entries if e["source"]
    }
    for log in sorted(study_root().glob("*/run.log"), key=lambda p: p.stat().st_mtime, reverse=True):
        path = log.parent
        if path.name in studies:
            continue
        cfg = yaml.safe_load((path / "project.yaml").read_text())
        studies[path.name] = dict(
            id=path.name,
            title=titles.get(path.name) or cfg["project"]["title"],
            state=state(path),
            imported=(path / "imported").exists(),
        )
    return [s for s in studies.values() if s["id"] not in removed], [s for s in studies.values() if s["id"] in removed]


@bp.get("/library")
@bp.get("/study/<key>")
def home(key=None):
    delivery_id = request.args.get("delivery")
    delivery, paths = expression_source(delivery_id) if delivery_id and not key else (None, {})
    studies, trash = study_catalog()
    if key and key not in {s["id"] for s in studies}:
        abort(404)
    overview = delivery["id"] if delivery else None
    if key:
        with connect(study_root()) as db:
            linked = db.execute(
                "SELECT owner FROM study_results WHERE result=? ORDER BY owner LIMIT 1", (key,)
            ).fetchone()
            if linked:
                overview = linked["owner"]
            else:
                marker = study_root() / key / "upload_receipt.txt"
                if marker.is_file():
                    source = marker.read_text().strip()
                    if db.execute("SELECT id FROM deliveries WHERE id=?", (source,)).fetchone():
                        overview = owner_of(db, source)
    return render_template(
        "workspace.html",
        studies=studies,
        trash=trash,
        selected=key,
        delivery=delivery,
        overview=overview,
        received_tables={role: path.name for role, path in paths.items()},
        reviews=recent_reviews() if key is None else [],
        comparisons=contrasts(key) if key and (outputs(key) / "manifest.json").exists() else [],
    )


@bp.get("/study/<key>/status")
def status(key):
    source = imported(key)
    if source:
        return jsonify(state="Completed", log=f"Registered existing results: {source}")
    path = project(key)
    with (path / "run.log").open("rb") as log:
        log.seek(max(0, log.seek(0, 2) - 12000))
        tail = log.read().decode(errors="replace")
    return jsonify(state=state(path), log=tail)


@bp.post("/library/<key>/<action>")
def library_action(key, action):
    if action not in {"remove", "restore"} or not re.fullmatch("[a-f0-9]{32}", key):
        abort(404)
    with connect(study_root()) as db:
        if not db.execute("SELECT 1 FROM studies WHERE id=?", (key,)).fetchone():
            if state(project(key)) == "Running":
                raise ValueError("Wait until the run finishes before removing it.")
            db.execute("INSERT INTO studies(id) VALUES (?)", (key,))
        db.execute("UPDATE studies SET removed=? WHERE id=?", (action == "remove", key))
    return jsonify(ok=True)
