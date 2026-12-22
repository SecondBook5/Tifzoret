"""Validate core uploads and submit two-group or factorial studies."""

import os
import re
from pathlib import Path

import pandas as pd
from flask import Blueprint, jsonify, request

from tifzoret.contrast_audit import attach_audit, load_profiles
from tifzoret.workspace import ORGANISMS, create_study, gene_annotation, launch

from .store import project, state, study_root
from .study_files import expression_source

bp = Blueprint("setup", __name__)


@bp.app_context_processor
def expression_organisms():
    return {"expression_organisms": ORGANISMS}


@bp.app_context_processor
def audit_presets():
    """Offer one preset per configured audit profile; none when there are none."""
    try:
        profiles = load_profiles()
    except (OSError, ValueError):
        return {"audit_presets": {}}
    return {
        "audit_presets": {
            name: {
                "label": p.get("label", name),
                "title": p.get("title", p.get("label", name)),
                "resources": " \u00b7 ".join(
                    part for part in (p.get("label"), p.get("build"), p.get("resources_note")) if part
                ),
            }
            for name, p in profiles.items()
        }
    }


def requested_profile(form):
    """The audit profile a submission names, or None for an ordinary upload."""
    if form.get("delivery"):
        return None
    try:
        return load_profiles().get(form.get("source") or "")
    except (OSError, ValueError):
        return None


def analysis_options(counts, profile=None):
    """Resolve organism and pathway collections, from the profile when a preset is used."""
    organism = profile.get("organism", "mouse") if profile else request.form.get("organism", "mouse")
    pathways = (
        profile.get("pathways", ["go"])
        if profile
        else (request.form.getlist("pathways") if "organism" in request.form else ["go"])
    )
    if organism not in ORGANISMS:
        raise ValueError("Choose the organism for this count matrix.")
    opposite = "ENSG" if organism == "mouse" else "ENSMUSG"
    if counts.gene_id.str.match(opposite + r"\d").any():
        raise ValueError(
            "The Ensembl gene IDs disagree with the selected organism. Check the count matrix and organism."
        )
    if not pathways or set(pathways) - {"hallmark", "reactome", "go"}:
        raise ValueError("Choose at least one pathway collection.")
    return dict(organism=organism, pathways=pathways)


def upload(name, **kwargs):
    delivery_id = request.form.get("delivery")
    saved = None
    if delivery_id and name in ("counts", "samples"):
        _, paths = expression_source(delivery_id)
        saved = paths.get("sheet" if name == "samples" else "counts")
    if saved is not None:
        if not saved.is_file():
            raise ValueError(f"The received file {saved.name} is missing from study storage.")
        filename, source = saved.name, saved
    else:
        file = request.files.get(name)
        if not file or not file.filename:
            raise ValueError(f"Choose a file for {name}.")
        file.seek(0)
        filename, source = file.filename, file.stream
    filename = filename.lower()
    if filename.endswith((".xlsx", ".xls", ".ods")):
        raise ValueError("Export the spreadsheet as a CSV or tab-delimited file for expression analysis.")
    return pd.read_csv(
        source,
        sep="," if filename.removesuffix(".gz").endswith(".csv") else "\t",
        compression="gzip" if filename.endswith(".gz") else None,
        dtype=str,
        keep_default_na=False,
        encoding="utf-8-sig",
        **kwargs,
    )


@bp.post("/inspect")
def inspect():
    samples = upload("samples")
    return jsonify(genes=list(upload("counts", nrows=0)), headers=list(samples), rows=samples.to_dict("records"))


@bp.post("/study")
def submit():
    form = request.form
    counts, samples = upload("counts"), upload("samples")
    group, block = form["group"], form.get("block")
    if any(not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", c) or c not in samples for c in filter(None, [group, block])):
        raise ValueError("Select valid design columns.")
    if group == block or form["test"] == form["reference"]:
        raise ValueError("Select distinct groups and design columns.")
    samples = samples.rename(columns={form["sample"]: "sample_id"})
    counts = counts.rename(columns={form["gene"]: "gene_id"})
    if (
        not samples.columns.is_unique
        or not counts.columns.is_unique
        or "sample_id" not in samples
        or "gene_id" not in counts
    ):
        raise ValueError("Check the identifier column selections.")
    if samples.sample_id.duplicated().any() or set(samples.sample_id) != set(counts.columns) - {"gene_id"}:
        raise ValueError("Sample IDs must be unique and match every sample column in the matrix.")
    samples = samples[samples[group].isin([form["test"], form["reference"]])]
    sizes = samples.groupby(group).size()
    if len(sizes) != 2 or sizes.min() < 2 or not form["title"].strip():
        raise ValueError("Enter a study name and include at least two independent replicates in each group.")
    counts = counts[["gene_id", *samples.sample_id]]
    options = analysis_options(counts)
    mode = form["identifiers"]
    if mode == "mapping":
        annotation = upload("annotation")
    elif mode == "ensembl":
        annotation = gene_annotation(counts.gene_id, options["organism"])
    else:
        if counts.gene_id.str.match(r"ENS(?:MUS)?G\d").any():
            raise ValueError("Choose Ensembl lookup or upload a symbol mapping.")
        annotation = counts[["gene_id"]].assign(gene_symbol=counts.gene_id)
    path = create_study(
        study_root(),
        form["title"].strip(),
        form["build"],
        counts,
        samples,
        annotation,
        group,
        form["test"],
        form["reference"],
        block,
        **options,
    )
    if form.get("delivery"):
        (path / "upload_receipt.txt").write_text(form["delivery"])
    launch(path)
    return jsonify(url=f"/study/{path.name}")


def factorial_inputs(headers_only=False):
    """Read the same source for design preview and creation; only the new run is written."""
    profile = requested_profile(request.form)
    root = (
        Path(os.environ["TIFZORET_AUDIT_INPUTS"]).expanduser()
        if os.environ.get("TIFZORET_AUDIT_INPUTS")
        else (profile["repo"] / profile["inputs"] if profile and profile.get("inputs") else None)
    )

    def read(name, **kwargs):
        if not profile:
            return upload(name, **kwargs)
        if root is None or not (root / f"{name}.tsv").is_file():
            raise ValueError("This preset's input directory is unavailable on this installation.")
        return pd.read_csv(root / f"{name}.tsv", sep="\t", dtype=str, keep_default_na=False, **kwargs)

    samples = read("samples")
    if headers_only:
        return samples, None, None, None
    counts = read("counts")
    if "gene_id" not in counts or "sample_id" not in samples:
        raise ValueError("Include gene_id in the count matrix and sample_id in the sample sheet.")
    if (
        samples.sample_id.eq("").any()
        or samples.sample_id.duplicated().any()
        or set(samples.sample_id) != set(counts) - {"gene_id"}
    ):
        raise ValueError("Sample IDs must be unique and match every sample column in the matrix.")
    options = analysis_options(counts, profile)
    if profile or request.files.get("annotation"):
        annotation = read("annotation")
    elif counts.gene_id.str.match(r"ENS(?:MUS)?G\d").any():
        annotation = gene_annotation(counts.gene_id, options["organism"])
    else:
        annotation = counts[["gene_id"]].assign(gene_symbol=counts.gene_id)
    return samples, counts, annotation, options


@bp.post("/factorial/inspect")
def factorial_inspect():
    samples, _, _, _ = factorial_inputs(True)
    return jsonify(rows=samples.to_dict("records"), columns=list(samples))


@bp.post("/study/<key>/resume")
def resume(key):
    path = project(key)
    if state(path) != "Interrupted" or not (path / "project.yaml").is_file():
        raise ValueError("Only an interrupted local analysis can be resumed.")
    launch(path, resume=True)
    return jsonify(state="Running"), 202


@bp.post("/factorial/run")
def factorial_run():
    f = request.form
    a, b = f["a"], f["b"]
    a0, a1, b0, b1 = (f[k] for k in ("a0", "a1", "b0", "b1"))
    samples, counts, annotation, options = factorial_inputs()
    if a == b or any(c not in samples or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", c) for c in (a, b)):
        raise ValueError("Select two different factor columns.")
    for col, levels in ((a, (a0, a1)), (b, (b0, b1))):
        if levels[0] == levels[1] or set(samples[col]) != set(levels):
            raise ValueError("Each factor must have exactly two nonempty levels across the supplied samples.")
        if any(not re.fullmatch(r"[A-Za-z0-9_.]+", v) for v in levels):
            raise ValueError("Use letters, digits, underscores or dots for factor levels.")
    sizes = samples.groupby([a, b]).size()
    if len(sizes) != 4 or sizes.min() < 2 or samples.sample_id.duplicated().any():
        raise ValueError(
            "Four populated design cells with at least two distinct biological replicates each are required."
        )
    if not f["title"].strip():
        raise ValueError("Enter a study name.")
    study = create_study(
        study_root(),
        f["title"].strip(),
        (requested_profile(f) or {}).get("build") or f.get("build", "unspecified"),
        counts,
        samples,
        annotation,
        a,
        a1,
        a0,
        None,
        factorial=(b, b0, b1),
        **options,
    )
    if f.get("delivery"):
        (study / "upload_receipt.txt").write_text(f["delivery"])
    elif requested_profile(f):
        attach_audit(study, requested_profile(f), a, b, b0, b1)
    launch(study)
    return jsonify(url=f"/study/{study.name}")
