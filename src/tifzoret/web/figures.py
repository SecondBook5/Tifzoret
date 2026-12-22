"""Store user-authored heatmap recipes and render the specified expression matrix."""

import json
import uuid

from flask import Blueprint, abort, jsonify, request, send_file

from tifzoret.library import connect

from .store import outputs, read_table, study_root

bp = Blueprint("figures", __name__)


def expression_matrix(key):
    path = outputs(key) / "qc/tables/vst_expression.tsv"
    if not path.is_file():
        raise ValueError("This release does not include the VST expression table.")
    return read_table(path, path.stat().st_mtime_ns).set_index("gene_symbol")


@bp.get("/study/<key>/builder")
def builder(key):
    with connect(study_root()) as db:
        saved = db.execute("SELECT id,recipe FROM figures WHERE study=? ORDER BY rowid DESC", (key,)).fetchall()
    return jsonify(
        samples=list(expression_matrix(key).columns), saved=[dict(id=r["id"], **json.loads(r["recipe"])) for r in saved]
    )


@bp.post("/study/<key>/figures")
def save_heatmap(key):
    data = request.get_json()
    frame = expression_matrix(key)
    genes = list(dict.fromkeys(data["genes"]))
    samples = list(dict.fromkeys(data["samples"]))
    if not 1 <= len(genes) <= 60 or not 1 <= len(samples) <= 150:
        raise ValueError("Choose 1–60 genes and 1–150 samples.")
    missing = [g for g in genes if g not in frame.index]
    if missing or any(s not in frame.columns for s in samples):
        raise ValueError("Unknown genes or samples: " + ", ".join(missing))
    if data["palette"] not in {"viridis", "magma", "RdBu_r", "cividis"} or data["scale"] not in {"VST", "Row z-score"}:
        raise ValueError("Unknown heatmap settings.")
    recipe = dict(genes=genes, samples=samples, palette=data["palette"], scale=data["scale"], title=data["title"][:120])
    figure_id = uuid.uuid4().hex
    with connect(study_root()) as db:
        db.execute("INSERT INTO figures VALUES (?,?,?)", (figure_id, key, json.dumps(recipe)))
    return jsonify(id=figure_id)


@bp.get("/study/<key>/figure/<fid>/<fmt>")
def render_heatmap(key, fid, fmt):
    from io import BytesIO

    from matplotlib.figure import Figure

    with connect(study_root()) as db:
        row = db.execute("SELECT recipe FROM figures WHERE id=? AND study=?", (fid, key)).fetchone()
    if not row or fmt not in {"pdf", "png", "tsv"}:
        abort(404)
    r = json.loads(row["recipe"])
    matrix = expression_matrix(key).loc[r["genes"], r["samples"]].astype(float)
    if r["scale"] == "Row z-score":
        matrix = matrix.sub(matrix.mean(axis=1), axis=0).div(matrix.std(axis=1, ddof=0).replace(0, 1), axis=0)
    buffer = BytesIO()
    if fmt == "tsv":
        matrix.to_csv(buffer, sep="\t")
    else:
        fig = Figure(
            figsize=(min(22, max(5, len(matrix.columns) * 0.55)), min(22, max(3, len(matrix) * 0.4 + 2))),
            layout="constrained",
        )
        ax = fig.subplots()
        image = ax.imshow(matrix, aspect="auto", cmap=r["palette"])
        ax.set_xticks(range(len(matrix.columns)), matrix.columns, rotation=90)
        ax.set_yticks(range(len(matrix)), matrix.index)
        ax.set_title(r["title"])
        fig.colorbar(image, ax=ax, label=r["scale"])
        fig.savefig(buffer, format=fmt, dpi=160)
    buffer.seek(0)
    return send_file(
        buffer, download_name=f"heatmap-{fid[:8]}.{fmt}", as_attachment=request.args.get("download") == "1"
    )
