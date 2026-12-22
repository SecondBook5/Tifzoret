"""Explore differential expression and render sample-level gene panels."""

import csv
from functools import lru_cache
from io import BytesIO

import pandas as pd
from flask import Blueprint, abort, jsonify, request, send_file

from .contrast_samples import group_label, saved_groups
from .expression_figure import DEFAULT_COLORS, figure_style, render_expression
from .store import contrast_row, expression_inputs, outputs, read_table, run_guide

bp = Blueprint("genes", __name__)


def comparison_groups(key, contrast):
    groups = saved_groups(expression_inputs(key), contrast)
    for model_index, group in enumerate(groups):
        group["model_index"] = model_index
    if len(groups) == 2 and {g["weight"] for g in groups} == {-1, 1}:
        groups.sort(key=lambda g: g["weight"])
    guide = run_guide(key)
    axes = guide.get("axes", [])
    colors = guide.get("questions", {}).get(contrast["contrast_id"], {}).get("expression_colors", {})
    shared = {
        field: value
        for field, value in groups[0]["levels"].items()
        if len(groups) > 1 and all(g["levels"].get(field) == value for g in groups)
    }
    for i, group in enumerate(groups):
        levels = {f: v for f, v in group["levels"].items() if f not in shared}
        group["label"] = group_label(levels, axes) if axes else " · ".join(levels.values())
        group["color"] = colors.get(group["key"], DEFAULT_COLORS[i % len(DEFAULT_COLORS)])
    return groups, group_label(shared, axes), guide.get("unit", "samples")


@bp.get("/study/<key>/volcano")
def volcano(key):
    """Return finite engine coordinates and stable IDs for the selected comparison."""
    import numpy as np

    root = outputs(key)
    contrast = contrast_row(key)
    path = root / "contrasts" / contrast.contrast_id / "analyses/de/tables/de_results.tsv"
    if not path.is_file():
        abort(404)
    df = read_table(path, path.stat().st_mtime_ns)
    coords = df[["log2_fold_change", "negative_log10_p"]].apply(pd.to_numeric, errors="coerce")
    valid = np.isfinite(coords).all(axis=1)
    points = pd.concat([df[["gene_id", "gene_symbol"]], coords, df["direction"]], axis=1)
    try:
        groups, context, unit = comparison_groups(key, contrast)
    except (OSError, ValueError, csv.Error):
        groups, context, unit = [], "", "samples"
    return jsonify(
        groups=[{"label": g["label"], "n": len(g["samples"]), "weight": g["weight"]} for g in groups],
        context=context,
        unit=unit,
        points=points.loc[valid].values.tolist(),
        omitted=int((~valid).sum()),
        numerator=contrast.numerator,
        denominator=contrast.denominator,
    )


@lru_cache(maxsize=2)
def count_matrix(path, stamp):
    counts = pd.read_csv(path, sep="\t", dtype={"gene_id": str}, keep_default_na=False).set_index("gene_id")
    return counts, counts.sum(axis=0)


def gene_measurements(key):
    root = outputs(key)
    inputs = expression_inputs(key)
    gene = request.args.get("gene", "")
    matrix = inputs / "counts.tsv"
    if not matrix.is_file():
        raise ValueError("This release includes summary results but no sample-level count matrix.")
    counts, totals = count_matrix(matrix, matrix.stat().st_mtime_ns)
    if gene not in counts.index:
        abort(404)
    contrast = contrast_row(key)
    groups, context, unit = comparison_groups(key, contrast)
    rows = []
    for group in groups:
        for sample in group["samples"]:
            total = int(totals[sample])
            if total <= 0:
                raise ValueError(f"Sample {sample} has zero library size.")
            raw = int(counts.at[gene, sample])
            rows.append(dict(sample=sample, group=group["key"], count=raw, library_size=total, cpm=raw * 1e6 / total))
    path = root / "contrasts" / contrast.contrast_id / "analyses/de/tables/de_results.tsv"
    de = read_table(path, path.stat().st_mtime_ns)
    match = de.loc[de.gene_id == gene]
    if match.empty:
        abort(404)
    return dict(
        gene=gene,
        symbol=match.iloc[0].gene_symbol,
        groups=[group["key"] for group in groups],
        group_info=[{k: g[k] for k in ("key", "label", "color", "weight", "model_index")} for g in groups],
        context=context,
        unit=unit,
        contrast=contrast.contrast_id,
        rows=rows,
        effect=match.iloc[0].log2_fold_change,
        padj=match.iloc[0].adjusted_p_value,
    )


@bp.get("/study/<key>/expression")
def expression(key):
    from werkzeug.utils import secure_filename

    data = gene_measurements(key)
    fmt = request.args.get("format", "json")
    if fmt == "json":
        return jsonify(data)
    if fmt not in {"pdf", "png", "svg", "tsv"}:
        abort(404)
    groups, title = figure_style(data, request.args)
    buffer = BytesIO()
    if fmt == "tsv":
        rows = pd.DataFrame(data["rows"])
        ordered = pd.concat([rows[rows.group == g["key"]].assign(group_label=g["label"]) for g in groups])
        ordered.assign(gene_id=data["gene"], gene_symbol=data["symbol"], contrast=data["contrast"]).to_csv(
            buffer, sep="\t", index=False
        )
    else:
        render_expression(buffer, fmt, data, groups, title)
    buffer.seek(0)
    return send_file(
        buffer,
        download_name=f"{secure_filename(data['symbol'])}-{secure_filename(data['gene'])}-{secure_filename(data['contrast'])}.{fmt}",
        as_attachment=request.args.get("download") == "1",
    )
