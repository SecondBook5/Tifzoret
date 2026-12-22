"""Study landing pages and explicit links to existing uploads and results."""

import csv
from itertools import zip_longest

import pandas as pd
from flask import Blueprint, abort, jsonify, redirect, render_template, request, url_for

from tifzoret.library import connect
from .audits import audit_record
from .contrast_samples import group_label, saved_groups
from .store import contrasts, expression_inputs, manifest, outputs, run_guide, study_root
from .studies import study_catalog
from .study_files import attach, file_rows, members, owner_of, sample_summary, table_paths

bp = Blueprint("study_home", __name__)


def delivery_catalog(db):
    return db.execute("""SELECT d.id,d.title,d.created,count(DISTINCT f.delivery) AS deliveries,
                         sum(f.role='bam') AS bams,sum(f.role='counts') AS matrices,
                         sum(f.role='sheet') AS sheets,sum(f.received<f.size) AS unfinished,
                         min(CASE WHEN f.received<f.size THEN f.delivery END) AS resume_id,
                         count(DISTINCT CASE WHEN f.received<f.size THEN f.delivery END) AS pending_deliveries
                         FROM deliveries d JOIN delivery_files f ON f.delivery=d.id OR f.delivery IN
                         (SELECT delivery FROM study_deliveries WHERE owner=d.id)
                         WHERE d.id NOT IN (SELECT delivery FROM study_deliveries)
                         GROUP BY d.id ORDER BY d.created DESC""").fetchall()


def study_entry(study, runs):
    overview = url_for(".detail", key=study["id"])
    status, action, target = "Files received", "Review study", overview
    if study["unfinished"]:
        status, action = "Upload incomplete", "Resume upload"
        if study["pending_deliveries"] == 1:
            target = url_for("uploads.page", key=study["resume_id"])
    elif active := next((run for run in runs if run["state"] == "Running"), None):
        status, action, target = "Analysis running", "View progress", url_for("studies.home", key=active["id"])
    elif any(run["has_results"] for run in runs):
        status, action, target = "Results available", "View questions", overview + "#study-questions"
    elif runs:
        run = runs[0]
        status, action, target = run["state"], "Review analysis", url_for("studies.home", key=run["id"])
        if status == "Completed":
            status = "Results unavailable"
    elif study["matrices"] and study["sheets"]:
        status, action = "Tables received", "Review samples"
    elif study["matrices"]:
        status, action, target = "Sample sheet needed", "Add sample sheet", overview + "#next-step"
    elif study["bams"]:
        status, action, target = "BAMs received", "Review BAM options", overview + "#next-step"
    return dict(study, overview=overview, status=status, action=action, target=target)


@bp.get("/")
def index():
    if "design" in request.args:
        from .studies import home

        return home()
    with connect(study_root()) as db:
        studies = delivery_catalog(db)
        owners = {r["delivery"]: r["owner"] for r in db.execute("SELECT delivery,owner FROM study_deliveries")}
        links = db.execute("SELECT result,owner FROM study_results").fetchall()
    by_study = {s["id"]: [] for s in studies}
    by_run = {}
    for row in links:
        by_run.setdefault(row["result"], set()).add(row["owner"])
    analyses = []
    for run in study_catalog()[0]:
        run["has_results"] = run["state"] == "Completed" and (outputs(run["id"]) / "manifest.json").is_file()
        run_owners = by_run.get(run["id"], set())
        receipt = study_root() / run["id"] / "upload_receipt.txt"
        if receipt.is_file():
            source = receipt.read_text().strip()
            run_owners.add(owners.get(source, source))
        available_owners = run_owners & by_study.keys()
        for key in available_owners:
            by_study[key].append(run)
        if not available_owners:
            analyses.append(run)
    entries = [study_entry(study, by_study[study["id"]]) for study in studies]
    return render_template("study_index.html", studies=entries, analyses=analyses)


def verified_inputs(paths, run):
    """Check a chosen historical run once. Its engine may add derived sheet columns."""
    source = expression_inputs(run)

    def read(path, **kwargs):
        sep = "," if path.name.lower().removesuffix(".gz").endswith(".csv") else "\t"
        return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding="utf-8-sig", **kwargs)

    if not {"counts", "sheet"} <= paths.keys() or not all(
        (source / f).is_file() for f in ("counts.tsv", "samples.tsv")
    ):
        raise ValueError(
            "Both the study and the saved analysis need a count matrix and a sample sheet for verification."
        )
    sheet, saved = read(paths["sheet"]), read(source / "samples.tsv")
    if "sample_id" not in sheet or sheet["sample_id"].duplicated().any() or not set(sheet) <= set(saved):
        return False
    fields = list(sheet)
    if not sheet.sort_values("sample_id", ignore_index=True).equals(
        saved[fields].sort_values("sample_id", ignore_index=True)
    ):
        return False
    with read(paths["counts"], chunksize=1500) as left, read(source / "counts.tsv", chunksize=1500) as right:
        return all(a is not None and b is not None and a.equals(b) for a, b in zip_longest(left, right))


def belongs_to_study(run, linked, delivery_ids):
    if run in linked:
        return True
    receipt = study_root() / run / "upload_receipt.txt"
    return receipt.is_file() and receipt.read_text().strip() in delivery_ids


def questions(run, guide):
    verdicts = audit_record(run).get("verdicts", {})
    specs = guide.get("questions", {})
    items = []
    for c in contrasts(run):
        key = c["contrast_id"]
        wording = specs.get(key, {})
        verdict = verdicts.get(key, {})
        flag = str(verdict.get("confounded", "")).lower()
        title = wording.get("title") or (
            f'{c["numerator"]} versus {c["denominator"]}' if c.get("denominator") else c.get("numerator") or key
        )
        items.append(
            dict(
                id=key,
                title=title,
                contrast=c,
                verdict=verdict,
                flag=flag,
                note=wording.get("note"),
                interpretation=wording.get("interpretation_if_supported") if flag == "false" else None,
                order=wording.get("order", 100),
                audit_url=url_for("studies.home", key=run, contrast=key, _anchor="audit"),
            )
        )
    return sorted(items, key=lambda item: item["order"])


@bp.get(
    "/studies/<key>/questions/<run>/<contrast_id>/pathways",
    endpoint="question_pathways",
    defaults={"explore": "pathways"},
)
@bp.get("/studies/<key>/questions/<run>/<contrast_id>/genes", endpoint="question_genes", defaults={"explore": "genes"})
@bp.get("/studies/<key>/questions/<run>/<contrast_id>")
def question(key, run, contrast_id, explore=False):
    with connect(study_root()) as db:
        owner = owner_of(db, key)
        if owner != key:
            return redirect(url_for(request.endpoint, key=owner, run=run, contrast_id=contrast_id))
        deliveries = {d["id"]: d["title"] for d in members(db, key)}
        linked = {r[0] for r in db.execute("SELECT result FROM study_results WHERE owner=?", (key,))}
    if not any(r["id"] == run for r in study_catalog()[0]) or not belongs_to_study(run, linked, deliveries):
        abort(404)
    if not (outputs(run) / "manifest.json").is_file():
        abort(404)
    guide = run_guide(run)
    q = next((q for q in questions(run, guide) if q["id"] == contrast_id), None)
    if not q:
        abort(404)
    q["genes_url"] = url_for(".question_genes", key=key, run=run, contrast_id=contrast_id)
    if (outputs(run) / "contrasts" / contrast_id / "analyses/pathways/tables/fgsea.tsv").is_file():
        q["pathways_url"] = url_for(".question_pathways", key=key, run=run, contrast_id=contrast_id)
    if explore == "pathways":
        if not q.get("pathways_url"):
            abort(404)
        return render_template("question_pathways.html", key=key, selected=run, q=q, title=deliveries[key])
    if explore == "genes":
        return render_template("question_genes.html", key=key, selected=run, q=q, title=deliveries[key])
    try:
        groups = saved_groups(expression_inputs(run), q["contrast"])
        issue = None
    except (OSError, ValueError, csv.Error) as error:
        groups, issue = [], str(error)
    pair = len(groups) == 2 and {g["weight"] for g in groups} == {-1, 1}
    if pair:
        groups.sort(key=lambda g: g["weight"])
    for group in groups:
        group["label"] = group_label(group["levels"], guide.get("axes", []))
    return render_template(
        "study_question.html",
        key=key,
        title=deliveries[key],
        q=q,
        groups=groups,
        pair=pair,
        issue=issue,
        unit=guide.get("unit", "samples"),
    )


@bp.get("/studies/<key>")
def detail(key):
    with connect(study_root()) as db:
        owner = owner_of(db, key)
        if owner != key:
            return redirect(url_for(".detail", key=owner))
        deliveries = [dict(r) for r in members(db, key)]
        title = next(d["title"] for d in deliveries if d["id"] == key)
        files = file_rows(db, key)
        candidates = [r for r in delivery_catalog(db) if r["id"] != key and r["deliveries"] == 1]
        linked = {r[0] for r in db.execute("SELECT result FROM study_results WHERE owner=?", (key,))}
    options = []
    results = []
    guide = {}
    designs = set()
    delivery_ids = {d["id"] for d in deliveries}
    for run in study_catalog()[0]:
        run_id = run["id"]
        if not belongs_to_study(run_id, linked, delivery_ids):
            if run["state"] == "Completed":
                options.append(run)
            continue
        wording = run_guide(run_id)
        guide = guide or wording
        release = outputs(run_id) / "manifest.json"
        available = release.is_file()
        if available:
            config = manifest(release, release.stat().st_mtime_ns).get("configuration", {})
            factors = config.get("analysis", {}).get("settings", {}).get("factorial", {}).get("factors", [])
            if len(factors) == 2:
                designs.add(tuple(factors))
        results.append(dict(run, questions=questions(run_id, wording) if available else [], available=available))
    audit_root = study_root().parent / "bam-genetics"
    audit_links = {}
    for marker in sorted(audit_root.glob("*/upload_receipt.txt"), key=lambda p: p.stat().st_mtime):
        if (marker.parent / "state.json").is_file():
            audit_links[marker.read_text().strip()] = marker.parent.name
    for d in deliveries:
        rows = [f for f in files if f["delivery"] == d["id"]]
        d["files"] = len(rows)
        d["complete"] = all(f["received"] == f["size"] for f in rows)
        d["has_bams"] = any(f["role"] == "bam" for f in rows)
        d["audit"] = audit_links.get(d["id"])
    try:
        summary_guide = guide
        if not guide.get("axes") and len(designs) == 1:
            summary_guide = {**guide, "axes": [{"field": factor} for factor in next(iter(designs))]}
        summary, issue = sample_summary(files, summary_guide), None
    except (OSError, ValueError, csv.Error) as error:
        summary, issue = None, str(error)
    return render_template(
        "study_home.html",
        title=title,
        key=key,
        deliveries=deliveries,
        options=options,
        candidates=candidates,
        results=results,
        summary=summary,
        issue=issue,
        paths=table_paths(files),
        guide=guide,
    )


@bp.post("/studies/<key>/attach")
def add(key):
    data = request.get_json()
    role, chosen = data.get("kind"), data.get("id")
    if not isinstance(chosen, str) or not chosen:
        raise ValueError("Choose an item to attach.")
    with connect(study_root()) as db:
        db.execute("BEGIN IMMEDIATE")
        if owner_of(db, key) != key:
            abort(409)
        if role == "delivery":
            attach(db, key, chosen)
        elif role == "result":
            if not any(s["id"] == chosen and s["state"] == "Completed" for s in study_catalog()[0]):
                raise ValueError("Choose an available, completed analysis.")
            if not verified_inputs(table_paths(file_rows(db, key)), chosen):
                raise ValueError("The saved analysis uses different count data or sample annotations.")
            db.execute("INSERT OR IGNORE INTO study_results VALUES (?,?)", (key, chosen))
        else:
            raise ValueError("Choose a delivery or a saved analysis.")
    return jsonify(url=url_for(".detail", key=key))
