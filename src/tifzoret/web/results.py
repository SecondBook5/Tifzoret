"""Browse engine-produced tables, files, and cross-study effects."""

from flask import Blueprint, abort, jsonify, request, send_file

from .store import contrast_row, contrasts, outputs, read_table

TABLES = {
    "de_results.tsv",
    "pca_coordinates.tsv",
    "library_metrics.tsv",
    "fgsea.tsv",
    "ora.tsv",
    "interaction_synthesis.tsv",
}

bp = Blueprint("results", __name__)


@bp.get("/study/<key>/outputs")
def inventory(key):
    root = outputs(key)
    paths = sorted(
        p.relative_to(root).as_posix() for p in root.rglob("*") if p.name in TABLES or p.suffix in {".png", ".pdf"}
    )
    return jsonify(paths)


def artifact(key):
    root = outputs(key).resolve()
    path = (root / request.args["path"]).resolve()
    if (
        not path.is_relative_to(root)
        or not path.is_file()
        or not (path.name in TABLES or path.suffix in {".png", ".pdf"})
    ):
        abort(404)
    return path


@bp.get("/study/<key>/table")
def table(key):
    path = artifact(key)
    if path.name not in TABLES:
        abort(404)
    df = read_table(path, path.stat().st_mtime_ns)
    query = request.args.get("q", "").strip()
    if query:
        cols = [c for c in ("gene_id", "gene_symbol", "term", "pathway", "sample_id") if c in df] or [df.columns[0]]
        df = df[df[cols].apply(lambda s: s.str.contains(query, case=False, regex=False)).any(axis=1)]
    offset = max(0, request.args.get("offset", 0, type=int))
    return jsonify(headers=list(df), rows=df.iloc[offset : offset + 50].values.tolist(), total=len(df))


@bp.get("/study/<key>/file")
def download(key):
    return send_file(artifact(key), as_attachment=request.args.get("download") == "1")


@bp.get("/study/<key>/contrasts")
def comparison_choices(key):
    return jsonify(contrasts(key))


@bp.get("/study/<key>/effect")
def saved_effect(key):
    contrast = contrast_row(key)
    path = outputs(key) / "contrasts" / contrast.contrast_id / "analyses/de/tables/de_results.tsv"
    if not path.is_file():
        raise ValueError("This contrast has no saved differential-expression effect table.")
    df = read_table(path, path.stat().st_mtime_ns)
    gene = request.args.get("gene", "").strip()
    matches = df[(df.gene_id == gene) | (df.gene_symbol.str.casefold() == gene.casefold())]
    cols = ["gene_id", "gene_symbol", "log2_fold_change", "adjusted_p_value"]
    return jsonify(matches[cols].to_dict("records"))
