"""Group explicitly attached core deliveries without moving their files."""

import csv
import gzip
from collections import Counter
from pathlib import Path

from flask import abort

from tifzoret.library import connect
from .store import study_root


def owner_of(db, key):
    row = db.execute(
        """SELECT coalesce(l.owner, d.id) FROM deliveries d
                        LEFT JOIN study_deliveries l ON l.delivery=d.id WHERE d.id=?""",
        (key,),
    ).fetchone()
    if row is None:
        abort(404)
    return row[0]


def members(db, key):
    return db.execute(
        """SELECT * FROM deliveries WHERE id=? OR id IN
                         (SELECT delivery FROM study_deliveries WHERE owner=?) ORDER BY created""",
        (key, key),
    ).fetchall()


def file_rows(db, key):
    return [
        dict(row, delivery=d["id"])
        for d in members(db, key)
        for row in db.execute("SELECT * FROM delivery_files WHERE delivery=? ORDER BY number", (d["id"],))
    ]


def attach(db, owner, member):
    if owner_of(db, owner) != owner or member == owner:
        raise ValueError("Choose a separate delivery and its destination study.")
    current = owner_of(db, member)
    if current == owner:
        return
    if (
        current != member
        or len(members(db, member)) != 1
        or db.execute("SELECT 1 FROM study_results WHERE owner=?", (member,)).fetchone()
    ):
        raise ValueError("This delivery already belongs to a study with linked data.")
    roles = Counter(f["role"] for k in (owner, member) for f in file_rows(db, k))
    if roles["counts"] > 1 or roles["sheet"] > 1:
        raise ValueError("A study can use one count matrix and one sample sheet. Choose a complementary delivery.")
    db.execute("INSERT INTO study_deliveries VALUES (?,?)", (member, owner))


def table_paths(files):
    base = study_root().parent / "uploaded-studies"
    return {
        f["role"]: base / f["delivery"] / f["name"]
        for f in files
        if f["role"] in {"counts", "sheet"} and f["received"] == f["size"]
    }


def expression_source(key):
    with connect(study_root()) as db:
        owner = owner_of(db, key)
        entry = db.execute("SELECT id,title FROM deliveries WHERE id=?", (owner,)).fetchone()
        return dict(entry), table_paths(file_rows(db, owner))


def read_rows(path, *, header_only=False):
    plain = path.name.lower().removesuffix(".gz")
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="," if plain.endswith(".csv") else "\t", strict=True)
        fields = next(reader, [])
        if len(fields) < 2 or not all(fields) or len(set(fields)) != len(fields):
            raise ValueError(f"Check the column names in {path.name}. Each column needs a distinct name.")
        if header_only:
            return fields
        rows = []
        for values in reader:
            if len(values) != len(fields):
                raise ValueError(f"Check row {reader.line_num} of {path.name}.")
            rows.append(dict(zip(fields, values)))
        return fields, rows


def sample_summary(files, guide):
    paths = table_paths(files)
    if "sheet" not in paths:
        return None
    fields, rows = read_rows(paths["sheet"])
    id_field = next((s for s in ("sample_id", "sample") if s in fields), None)
    if not id_field:
        raise ValueError("Choose the sample identifier column in analysis setup to review these samples.")
    ids = [r[id_field] for r in rows]
    if not ids or any(not s.strip() for s in ids) or len(ids) != len(set(ids)):
        raise ValueError("The sample sheet needs a unique, nonempty identifier for each sample.")
    issues = []
    if "counts" in paths:
        cols = set(read_rows(paths["counts"], header_only=True)[1:])
        missing, extra = sorted(set(ids) - cols), sorted(cols - set(ids))
        if missing:
            issues.append("Missing count columns: " + ", ".join(missing))
        if extra:
            issues.append("Count columns outside the sample sheet: " + ", ".join(extra))
    bams = [f for f in files if f["role"] == "bam" and f["received"] == f["size"]]
    matched = set()
    if bams:
        for r in rows:
            name = (r.get("bam") or r[id_field] + ".bam").replace("\\", "/")
            exact = [i for i, b in enumerate(bams) if b["name"] == name]
            candidates = exact or [i for i, b in enumerate(bams) if Path(b["name"]).name == Path(name).name]
            if len(candidates) == 1 and candidates[0] not in matched:
                matched.add(candidates[0])
            else:
                issues.append("Missing, shared or ambiguous BAM for " + r[id_field])
        if len(matched) < len(bams):
            issues.append("Unmatched BAMs: " + ", ".join(b["name"] for i, b in enumerate(bams) if i not in matched))
    included = []
    for row in rows:
        flag = row.get("include", "").lower().strip()
        if flag in ("", "true", "1", "yes"):
            included.append(row)
        elif flag not in ("false", "0", "no"):
            raise ValueError("Check the include flag for " + row[id_field])
    axes = guide.get("axes", [])
    if not axes:
        axes = (
            [{"field": "genotype"}, {"field": "tumor"}]
            if {"genotype", "tumor"} <= set(fields)
            else [{"field": "condition"}]
            if "condition" in fields
            else []
        )
    axes = [axis for axis in axes if axis["field"] in fields]
    groups, columns, grid = [], [], {}
    if axes:
        cells = {}
        for r in included:
            values = tuple(r[a["field"]] for a in axes)
            labels = tuple(a.get("labels", {}).get(v, v or "Unspecified") for a, v in zip(axes, values))
            cells.setdefault(labels, []).append(r[id_field])
        groups = [{"labels": k, "ids": v} for k, v in cells.items()]
        if len(axes) == 2:
            columns = list(dict.fromkeys(label[1] for label in cells))
            for (a, b), values in cells.items():
                grid.setdefault(a, {})[b] = values
    return dict(
        total=len(ids),
        included=len(included),
        ids=ids,
        groups=groups,
        axes=axes,
        issues=issues,
        grid=grid,
        columns=columns,
        counts="counts" in paths,
        bams=len(bams),
        matched=len(matched),
    )
