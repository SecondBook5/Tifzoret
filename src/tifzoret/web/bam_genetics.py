"""Local setup and persistent status pages for BAM-to-verdict runs."""

import re
import shutil
import uuid
from pathlib import Path

import pandas as pd
from flask import Blueprint, abort, jsonify, render_template, request, send_file

import yaml
from tifzoret.bam_genetics import prepare, launch, presets, preset_inputs, read_state

from .audits import audit_record
from .store import expression_inputs, outputs, study_root
from .uploads import completed_delivery, delivery_paths
from .setup import upload
from .run_progress import progress

bp = Blueprint("bam_genetics", __name__)


def directory():
    root = study_root().parent / "bam-genetics"
    root.mkdir(exist_ok=True)
    return root


def run_state(path):
    state = read_state(path)
    association = path / "expression_study.txt"
    if association.is_file():
        state["study"] = association.read_text().strip()
    receipt_file = path / "upload_receipt.txt"
    if receipt_file.is_file():
        state["delivery"] = receipt_file.read_text().strip()
    return state


def folder(key):
    path = directory() / key
    if not re.fullmatch("[0-9a-f]{32}", key) or not (path / "state.json").is_file():
        abort(404)
    return path


@bp.get("/genetics")
@bp.get("/genetics/<key>")
def index(key=None):
    runs = [dict(key=p.parent.name, **run_state(p.parent)) for p in directory().glob("*/state.json")]
    study = request.args.get("study")
    delivery_key = request.args.get("delivery")
    delivery = completed_delivery(delivery_key) if delivery_key else None
    profiles = presets()
    suggested = request.args.get("source")
    sheet_name = None
    if delivery:
        bams = delivery_paths(delivery, "bam")
        if not bams:
            raise ValueError("This upload contains no BAM files.")
        sheet_name = next(iter(delivery_paths(delivery, "sheet")), None)
        runs = [run for run in runs if run.get("delivery") == delivery_key]
        matched = {}
        for profile in profiles:
            try:
                _, sample_sheet, _ = preset_inputs(profile)
                names = sorted(Path(name).name for name in sample_sheet.bam)
            except (OSError, ValueError, KeyError, AttributeError, yaml.YAMLError):
                continue
            if names == sorted(p.name for p in bams.values()) and len(set(names)) == len(names):
                matched[profile] = profiles[profile]
        profiles = matched
        suggested = next(iter(profiles)) if len(profiles) == 1 and not sheet_name else "custom"
    if study:
        outputs(study)
        runs = [run for run in runs if run.get("study") == study]
    selected_state = run_state(folder(key)) if key else None
    parent = selected_state.get("study") if selected_state else None
    figures = []
    if parent:
        # A removed study can leave a standalone BAM run in the catalog.
        from werkzeug.exceptions import NotFound

        try:
            figures = list(audit_record(parent).get("figures", {}))
        except NotFound:
            pass
    return render_template(
        "bam_genetics.html",
        study=study,
        presets=profiles,
        delivery=delivery,
        sheet_name=sheet_name,
        suggested=suggested,
        runs=sorted(runs, key=lambda s: s["created"], reverse=True),
        selected=key,
        state=selected_state,
        study_figures=figures,
    )


@bp.post("/genetics/prepare")
def inspect():
    path = directory() / uuid.uuid4().hex
    path.mkdir()
    try:
        study = request.form.get("study")
        if study:
            native_inputs = study_root() / study / "samples.tsv"
            release_inputs = expression_inputs(study) / "samples.tsv"
            source = release_inputs if release_inputs.is_file() else native_inputs
            if not source.is_file():
                raise ValueError(
                    "This release has no sample sheet for matching. Start a standalone BAM audit from the library."
                )
        delivery_id = request.form.get("delivery")
        form = request.form.to_dict()
        samples = request.files.get("samples")
        received = None
        if delivery_id:
            delivery = completed_delivery(delivery_id)
            received = delivery_paths(delivery, "bam"), delivery_paths(delivery, "index")
            if not received[0]:
                raise ValueError("This upload contains no BAM files.")
            form["title"] = delivery["title"]
            if form.get("source", "custom") == "custom":
                samples = upload("samples")
        prepare(path, form, samples, received=received)
        if delivery_id:
            (path / "upload_receipt.txt").write_text(delivery_id)
        if study:
            expected = pd.read_csv(source, sep="\t", dtype=str, keep_default_na=False)
            supplied = pd.read_csv(path / "samples.tsv", sep="\t", dtype=str, keep_default_na=False)
            if "sample_id" not in expected or sorted(expected.sample_id) != sorted(supplied["sample"]):
                raise ValueError("The BAM sample IDs must match this expression study to link an audit.")
            (path / "expression_study.txt").write_text(study + "\n")
    except Exception:
        shutil.rmtree(path)
        raise
    return jsonify(url="/genetics/" + path.name)


@bp.post("/genetics/<key>/run")
def run(key):
    path = folder(key)
    launch(path)
    return jsonify(ok=True), 202


@bp.get("/genetics/<key>/status")
def status(key):
    path = folder(key)
    state = run_state(path)
    state["source_sheet"] = (path / "core_samples.tsv").exists()
    state["log"] = ""
    if (path / "run.log").exists():
        with (path / "run.log").open("rb") as log:
            log.seek(max(0, log.seek(0, 2) - 256_000))
            tail = log.read().decode(errors="replace")
            state["progress"] = progress(path / "run.log", state.get("log_start", 0))
            state["log"] = tail[-6000:]
    if state["status"] == "completed":
        state["verdicts"] = pd.read_csv(
            path / "results/cohort/ancestry/contrast_safety.tsv", sep="\t", keep_default_na=False
        ).to_dict("records")
    return jsonify(state)


@bp.get("/genetics/<key>/files/<name>")
def download(key, name):
    paths = {
        "preflight.txt": "preflight.txt",
        "samples.tsv": "samples.tsv",
        "core_samples.tsv": "core_samples.tsv",
        "analysis.yaml": "analysis.yaml",
        "contrast_safety.tsv": "results/cohort/ancestry/contrast_safety.tsv",
        "run.log": "run.log",
        "per_sample_qc.tsv": "results/cohort/genotype_qc/per_sample_qc.tsv",
        "contig_concordance.tsv": "results/cohort/reference/contig_concordance.tsv",
    }
    for evidence in ("ancestry_verdict.tsv", "divergence_summary.tsv", "presence_absence_summary.tsv"):
        paths[evidence] = "results/cohort/ancestry/" + evidence
    if name not in paths:
        abort(404)
    path = folder(key) / paths[name]
    if not path.is_file():
        abort(404)
    return send_file(path, as_attachment=True)
