"""Browse saved enrichment results, their ranked leading edges and publication figures."""

import csv
import fcntl
import hashlib
import re
import subprocess
import tempfile
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd
from flask import Blueprint, abort, jsonify, render_template, request, send_file, url_for
from PIL import Image
from werkzeug.utils import secure_filename

from tifzoret.contrast_audit import saved_audit_file
from tifzoret.figures.pathway_activity import heatmap_variant, selected_heatmap
from .audits import audit_record
from .genes import comparison_groups
from .pathway_comparison import factorial_pathway
from .pathway_score_figure import score_panel
from .store import contrast_row, expression_inputs, outputs, read_table, study_root

bp = Blueprint("pathways", __name__)
SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/04_enrichment/export_curve.R"
DRIVER_FIELDS = ["gene_symbol", "gene_id", "statistic", "log2_fold_change", "adjusted_p_value"]


def saved_results(key, contrast):
    path = outputs(key) / "contrasts" / contrast.contrast_id / "analyses/pathways/tables/fgsea.tsv"
    if not path.is_file():
        abort(404)
    return path, read_table(path, path.stat().st_mtime_ns)


def comparison(key, contrast):
    try:
        groups, context, unit = comparison_groups(key, contrast)
    except (OSError, ValueError, csv.Error):
        groups, context, unit = [], "", "samples"
    pair = len(groups) == 2 and [g["weight"] for g in groups] == [-1, 1]
    if pair:
        negative, positive = [g["label"] for g in groups]
    elif contrast.get("denominator") and not groups:
        positive, negative = contrast.numerator, contrast.denominator
    else:
        positive, negative = "positive contrast effect", "negative contrast effect"
    return dict(
        positive=positive,
        negative=negative,
        context=context,
        unit=unit,
        pair=pair,
        groups=[dict(label=g["label"], n=len(g["samples"])) for g in groups],
        expression=bool(groups) and (expression_inputs(key) / "counts.tsv").is_file(),
    )


@bp.get("/study/<key>/pathways")
def pathway_list(key):
    contrast = contrast_row(key)
    path, df = saved_results(key, contrast)
    return jsonify(
        terms=df[["pathway", "pathway_label", "NES", "padj"]].to_dict("records"),
        comparison=comparison(key, contrast),
        render=path.with_name("curve_inputs.rds").is_file(),
    )


def ranked_drivers(leading_edge, de):
    """Use the same finite statistic, stable sort and symbol collapse as pathways.R."""
    symbols = [s for s in leading_edge.split(";") if s and s != "NA"]
    ranked = de.loc[de.gene_symbol.isin(symbols), DRIVER_FIELDS].copy()
    magnitude = pd.to_numeric(ranked.statistic, errors="coerce").abs()
    ranked = (
        ranked.assign(magnitude=magnitude)
        .loc[np.isfinite(magnitude)]
        .sort_values("magnitude", ascending=False, kind="stable")
        .drop_duplicates("gene_symbol")
    )
    # Keep the saved leading edge, including symbols that an older release cannot resolve.
    return ranked.set_index("gene_symbol").drop(columns="magnitude").reindex(symbols).fillna("").reset_index()


def driver_table(key, path, row, verdict, audit):
    de_path = path.parent.parents[1] / "de/tables/de_results.tsv"
    de = read_table(de_path, de_path.stat().st_mtime_ns) if de_path.is_file() else pd.DataFrame(columns=DRIVER_FIELDS)
    drivers = ranked_drivers(row.leadingEdge, de)
    cells = set(re.split(r" vs |,\s*", verdict.get("cells", "")))
    for kind in audit.get("gene_sources", {}):
        evidence = saved_audit_file(study_root() / key, kind)
        flags = read_table(evidence, evidence.stat().st_mtime_ns)
        pairs = [pair for pair in flags.pair.unique() if set(pair.split("__")) <= cells]
        flags = flags[flags.pair.isin(pairs) & flags.gene_id.isin(drivers.gene_id)]
        by_gene = flags.groupby("gene_id").pair.agg(lambda p: ";".join(sorted(set(p))))
        drivers[kind] = drivers.gene_id.map(by_gene).fillna("")
    return drivers


def publication_curve(key, path, contrast, row, verdict, fmt):
    snapshot = path.with_name("curve_inputs.rds")
    if not snapshot.is_file():
        abort(404)
    comp = comparison(key, contrast)
    if comp["pair"]:
        caption = " vs ".join(f"{g['label']} (n = {g['n']})" for g in reversed(comp["groups"]))
    else:
        caption = " vs ".join(filter(None, [contrast.numerator, contrast.get("denominator")]))
    caption = " · ".join(filter(None, [comp["context"], caption]))
    if verdict:
        caption += f"\nTifzoret genetics audit · {verdict['contrast']} · {verdict['recommendation']}"
    title = request.args.get("title", "").strip()
    if title:
        caption = f"{row.pathway} · {caption}"
    colors = [request.args.get(k, v) for k, v in (("positive", "#B55252"), ("negative", "#39799C"))]
    if (
        len(title) > 120
        or any(ord(c) < 32 for c in title)
        or not all(re.fullmatch(r"#[0-9a-fA-F]{6}", c) for c in colors)
    ):
        abort(400, "Use a single-line title (up to 120 characters) and six-digit hex colors.")
    args = [caption, comp["positive"], comp["negative"], title, *(c.lower() for c in colors)]
    sources = [path, snapshot, SCRIPT, SCRIPT.with_name("curve_style.R"), SCRIPT.parent.parent / "utils.R"]
    stamp = [(str(p), p.stat().st_mtime_ns, p.stat().st_size) for p in sources]
    digest = hashlib.sha256(repr((stamp, row.pathway, args)).encode()).hexdigest()
    cache = study_root().parent / "pathway-previews" / digest
    cache.mkdir(parents=True, exist_ok=True)
    out = cache / ("preview.png" if fmt == "preview" else f"curve.{fmt}")
    if not out.is_file():
        with (cache / "render.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if not out.is_file():
                with tempfile.TemporaryDirectory(dir=cache) as tmp:
                    stem = Path(tmp) / "curve"
                    subprocess.run(
                        ["Rscript", "--vanilla", str(SCRIPT), str(path.parent), row.pathway, str(stem), *args],
                        check=True,
                        timeout=120,
                    )
                    with Image.open(stem.with_suffix(".png")) as picture:
                        picture.thumbnail((1200, 1200))
                        picture.save(Path(tmp) / "preview.png")
                    for name in ("curve.pdf", "curve.png", "preview.png"):
                        (Path(tmp) / name).replace(cache / name)
    name = secure_filename(f"{contrast.contrast_id}-{row.pathway}")[:180]
    return send_file(out, download_name=name + out.suffix, as_attachment=request.args.get("download") == "1")


@bp.get("/study/<key>/pathway")
def pathway_detail(key):
    contrast = contrast_row(key)
    path, df = saved_results(key, contrast)
    match = df[df.pathway == request.args.get("term", "")]
    if len(match) != 1:
        abort(404)
    row = match.iloc[0]
    fmt = request.args.get("format", "json")
    audit = audit_record(key)
    verdict = audit.get("verdicts", {}).get(contrast.contrast_id, {})
    if fmt in {"png", "pdf", "preview"}:
        return publication_curve(key, path, contrast, row, verdict, fmt)
    if fmt not in {"json", "tsv"}:
        abort(404)
    drivers = driver_table(key, path, row, verdict, audit)
    if fmt == "tsv":
        drivers = drivers.assign(
            pathway=row.pathway, contrast=contrast.contrast_id, NES=row.NES, pathway_adjusted_p=row.padj
        )
        return send_file(
            BytesIO(drivers.to_csv(sep="\t", index=False).encode()),
            download_name=secure_filename(f"{contrast.contrast_id}-{row.pathway}")[:180] + "-leading-edge.tsv",
            as_attachment=True,
        )
    factorial = factorial_pathway(key, contrast.contrast_id, row.pathway, audit)
    panel, score_issue, original = None, None, None
    if factorial:
        cid = factorial["interaction"]["id"]
        variant = heatmap_variant()
        root = outputs(key)
        stem = variant.source.format(contrast=cid)
        original = {
            ext: url_for("results.download", key=key, path=stem + "." + ext)
            for ext in ("png", "pdf")
            if (root / (stem + "." + ext)).is_file()
        }
        displayed = root / variant.displayed_data[0].format(contrast=cid)
        if original and displayed.is_file():
            frame = read_table(displayed, displayed.stat().st_mtime_ns)
            if "pathway_id" in frame:
                original["includes_term"] = row.pathway in set(frame.pathway_id)
        try:
            panel = score_panel(outputs(key), factorial, row.pathway)
        except (ValueError, csv.Error) as error:
            score_issue = str(error)
    return jsonify(
        drivers=drivers.to_dict("records"),
        size=row["size"],
        NES=row.NES,
        padj=row.padj,
        term=row.pathway,
        label=row.pathway_label,
        comparison_html=render_template(
            "pathway_comparison.html",
            comparison=factorial,
            run=key,
            term=row.pathway,
            current=contrast.contrast_id,
            score_panel=panel,
            score_issue=score_issue,
            original=original,
        )
        if factorial
        else "",
    )


@bp.get("/study/<key>/pathway-scores")
def score_figure(key):
    fmt = request.args.get("format", "svg")
    if fmt not in {"pdf", "svg", "png", "tsv"}:
        abort(404)
    term = request.args.get("term", "")
    contrast = contrast_row(key).contrast_id
    comparison = factorial_pathway(key, contrast, term, audit_record(key))
    panel = score_panel(outputs(key), comparison, term)
    if fmt == "tsv":
        buffer = BytesIO()
        records = [
            (term, panel["interaction"], point["sample"], cell["arm"], cell["label"], cell["key"], point["original"])
            for cell in panel["cells"]
            for point in cell["points"]
        ]
        table = pd.DataFrame(records, columns=["pathway", "contrast", "sample_id", "arm", "condition", "cell", "score"])
        table.to_csv(buffer, sep="\t", index=False)
        buffer.seek(0)
        source = buffer
    else:
        source = selected_heatmap(outputs(key), study_root().parent / "pathway-heatmaps", panel, fmt, request.args)
    return send_file(
        source,
        download_name=f"{secure_filename(term)[:150]}-factorial-scores.{fmt}",
        mimetype="text/tab-separated-values" if fmt == "tsv" else None,
        as_attachment=request.args.get("download") == "1",
    )
