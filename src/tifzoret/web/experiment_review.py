"""Review a browser-uploaded count matrix and factorial sample sheet before analysis."""

import csv
import io
import json
import re
import shutil
import tempfile
import uuid
from pathlib import Path

from flask import Blueprint, abort, jsonify, render_template, request, url_for

from .store import study_root

bp = Blueprint("experiment_review", __name__)


def directory():
    root = study_root() / "experiment-reviews"
    root.mkdir(exist_ok=True)
    return root


def recent_reviews():
    return [
        {"key": f.parent.name, "title": json.loads(f.read_text())["title"]}
        for f in sorted(directory().glob("*/review.json"), key=lambda f: f.stat().st_mtime, reverse=True)
        if re.fullmatch("[a-f0-9]{32}", f.parent.name)
    ]


def review_folder(key):
    folder = directory() / key
    if not re.fullmatch("[a-f0-9]{32}", key) or not (folder / "review.json").is_file():
        abort(404)
    return folder


def read_file(field):
    upload = request.files.get(field)
    if not upload or not upload.filename:
        raise ValueError("Choose both the count matrix and the sample sheet.")
    name = re.split(r"[/\\]", upload.filename)[-1]
    stream = io.TextIOWrapper(upload.stream, encoding="utf-8-sig", newline="")
    reader = csv.reader(stream, delimiter="," if name.lower().endswith(".csv") else "\t", strict=True)
    header = next(reader, [])
    if len(header) < 2 or not all(header) or len(set(header)) != len(header):
        raise ValueError(f"{name} needs a header with distinct, nonempty column names.")
    return name, reader, header, stream


def read_review():
    sheet_name, reader, fields, sheet_stream = read_file("samples")
    id_field = next((c for c in ("sample_id", "sample") if c in fields), None)
    if not id_field:
        raise ValueError("Name the sample ID column sample_id or sample in the sheet.")
    samples = []
    for line, row in enumerate(reader, 2):
        if len(row) != len(fields):
            raise ValueError(f"{sheet_name}, row {line}: expected {len(fields)} fields.")
        samples.append(dict(zip(fields, row)))
    sheet_stream.detach()
    ids = [s[id_field] for s in samples]
    if not ids or any(not s.strip() for s in ids) or len(set(ids)) != len(ids):
        raise ValueError("Each sample needs a unique, nonempty ID.")
    count_name, counts, header, count_stream = read_file("counts")
    columns = header[1:]
    missing = sorted(set(ids) - set(columns))
    unexpected = sorted(set(columns) - set(ids))
    mapping = json.loads(request.form.get("mapping", "{}"))
    if missing or unexpected:
        if not mapping:
            return None, {"missing": missing, "unexpected": unexpected}
        if (
            not isinstance(mapping, dict)
            or set(mapping) != set(unexpected)
            or not all(isinstance(v, str) for v in mapping.values())
            or sorted(mapping.values()) != missing
        ):
            raise ValueError("Match each unrecognized count column to a distinct missing sample.")
    elif mapping:
        raise ValueError("The sample IDs match already. Review these files again.")
    genes = set()
    integer = re.compile("[0-9]+")
    for line, row in enumerate(counts, 2):
        if len(row) != len(header) or not row[0].strip() or row[0] in genes:
            raise ValueError(f"{count_name}, row {line}: check the gene ID and number of columns.")
        for sample, value in zip(columns, row[1:]):
            if not integer.fullmatch(value):
                raise ValueError(f"{count_name}, row {line}, {sample}: expected a nonnegative raw integer count.")
        genes.add(row[0])
    count_stream.detach()
    if not genes:
        raise ValueError("The count matrix contains no gene rows.")
    excluded = []
    included = []
    for row in samples:
        flag = row.get("include", "true").strip().lower()
        if flag in {"false", "no", "0"}:
            excluded.append(row[id_field])
        elif flag in {"true", "yes", "1", ""}:
            included.append(row)
        else:
            raise ValueError(f"Unrecognized include flag for {row[id_field]}. Use true or false.")
    levels = {}
    for field in fields:
        if field in {id_field, "include"}:
            continue
        values = list(dict.fromkeys(row[field] for row in included))
        if len(values) == 2 and all(v.strip() for v in values):
            levels[field] = values
    if len(levels) < 2:
        raise ValueError(
            "A 2 × 2 review needs two metadata columns that each have two populated levels among included mice."
        )
    title = request.form.get("title", "").strip()
    if not 1 <= len(title) <= 160:
        raise ValueError("Enter an experiment name of up to 160 characters.")
    return dict(
        title=title,
        counts=count_name,
        sheet=sheet_name,
        genes=len(genes),
        total=len(samples),
        id_field=id_field,
        samples=included,
        excluded=excluded,
        levels=levels,
        mapping=mapping,
    ), None


@bp.post("/experiment-review")
def create():
    try:
        data, mismatch = read_review()
    except (UnicodeError, csv.Error) as error:
        raise ValueError(f"Could not read these files as UTF-8 delimited tables: {error}") from error
    if mismatch:
        return jsonify(error="The matrix columns and sample IDs differ.", **mismatch), 422
    key = uuid.uuid4().hex
    root = directory()
    staged = Path(tempfile.mkdtemp(dir=root, prefix=".upload-"))
    try:
        for field in ("counts", "samples"):
            raw = request.files[field]
            raw.stream.seek(0)
            raw.save(staged / (field + ".upload"))
        (staged / "review.json").write_text(json.dumps(data))
        staged.rename(root / key)
    finally:
        if staged.exists():
            shutil.rmtree(staged)
    return jsonify(url=url_for("experiment_review.view", key=key)), 201


@bp.get("/experiment-review/<key>")
def view(key):
    folder = review_folder(key)
    data = json.loads((folder / "review.json").read_text())
    settings = folder / "design.json"
    return render_template(
        "experiment_review.html", review=data, design=json.loads(settings.read_text()) if settings.exists() else None
    )


@bp.post("/experiment-review/<key>/design")
def save_design(key):
    folder = review_folder(key)
    levels = json.loads((folder / "review.json").read_text())["levels"]
    design = request.get_json()
    if not isinstance(design, dict):
        raise ValueError("Choose both factors.")

    def validate_axis(axis):
        if not isinstance(axis, dict) or not isinstance(axis.get("field"), str) or axis["field"] not in levels:
            raise ValueError("Choose a two-level sample-sheet column for each factor.")
        field = axis["field"]
        labels = axis.get("labels")
        if not isinstance(labels, dict) or set(labels) != set(levels[field]) or axis.get("reference") not in labels:
            raise ValueError("Choose labels and a reference for both levels.")
        for label in [axis.get("name"), *labels.values()]:
            if not isinstance(label, str) or not 1 <= len(label.strip()) <= 100:
                raise ValueError("Display labels must be between 1 and 100 characters.")
        if len(set(v.strip() for v in labels.values())) != 2:
            raise ValueError("Give the two levels distinct labels.")
        return dict(
            field=field,
            name=axis["name"].strip(),
            reference=axis["reference"],
            labels={k: v.strip() for k, v in labels.items()},
        )

    axes = {key: validate_axis(design.get(key)) for key in ("rows", "columns")}
    if axes["rows"]["field"] == axes["columns"]["field"]:
        raise ValueError("Choose two different factors.")
    tmp = folder / (uuid.uuid4().hex + ".tmp")
    tmp.write_text(json.dumps(axes))
    tmp.replace(folder / "design.json")
    return jsonify(axes)
