"""Receive named core deliveries in bounded, checksummed, resumable chunks."""

import errno
import hashlib
import os
import re
from datetime import datetime, timezone

from flask import Blueprint, abort, jsonify, render_template, request, url_for

from tifzoret.library import connect
from .store import study_root
from .study_files import attach, owner_of

bp = Blueprint("uploads", __name__)
CHUNK = 8 * 1024 * 1024


def source_path(name, path):
    """Keep the browser's relative folder path while confining files to their delivery."""
    if not isinstance(name, str) or not isinstance(path, str):
        raise ValueError("Invalid filename.")
    parts = path.split("/")
    if (
        parts[-1] != name
        or len(path.encode()) > 4000
        or any(
            not part.strip()
            or part in {".", ".."}
            or not part.isprintable()
            or "\\" in part
            or re.match(r"^[A-Za-z]:", part)
            or len(part.encode()) > 255
            for part in parts
        )
    ):
        raise ValueError("Choose a file with a valid relative folder path.")
    return path


def checked_manifest(data):
    if not isinstance(data, dict):
        raise ValueError("Choose the study files first.")
    key, title, kind, items = (data.get(k) for k in ("id", "title", "kind", "files"))
    if not isinstance(key, str) or not re.fullmatch("[0-9a-f]{32}", key):
        raise ValueError("Invalid upload identifier.")
    if not isinstance(title, str) or not 1 <= len(title.strip()) <= 160:
        raise ValueError("Enter a study name (up to 160 characters).")
    allowed_kinds = ("counts", "bam", "mixed", "sheet") if data.get("into") else ("counts", "bam", "mixed")
    if kind not in allowed_kinds or not isinstance(items, list) or not 1 <= len(items) <= 2000:
        raise ValueError("Choose between 1 and 2,000 files for this delivery.")
    files, names = [], set()
    for item in items:
        if not isinstance(item, dict):
            raise ValueError("Invalid file selection.")
        name, role, size = (item.get(k) for k in ("name", "role", "size"))
        path = source_path(name, item.get("path", name))
        if path.casefold() in names:
            raise ValueError(f"Two selected files have the same path: {path}.")
        names.add(path.casefold())
        if type(size) is not int or not 0 < size <= 2**53 - 1:
            raise ValueError(f"{name}: choose a nonempty file.")
        if (
            role not in ("counts", "sheet", "bam", "index")
            or (role == "bam" and not name.lower().endswith(".bam"))
            or (role == "index" and not name.lower().endswith((".bai", ".csi")))
        ):
            raise ValueError(f"Check the file type for {name}.")
        files.append((path, role, size))
    for path in names:
        parts = path.split("/")
        if any("/".join(parts[:i]) in names for i in range(1, len(parts))):
            raise ValueError("A selected file and folder share the same path.")
    roles = [f[1] for f in files]
    if (
        roles.count("sheet") > 1
        or (kind == "sheet" and roles != ["sheet"])
        or roles.count("counts") != int(kind in ("counts", "mixed"))
        or ("bam" in roles) != (kind in ("bam", "mixed"))
        or ("index" in roles and "bam" not in roles)
    ):
        raise ValueError("Choose one count matrix, one or more BAMs, or both. Include at most one sample sheet.")
    return key, title.strip(), kind, files


def receipt(db, key):
    record = db.execute("SELECT * FROM deliveries WHERE id=?", (key,)).fetchone()
    if record is None:
        abort(404)
    files = [
        dict(row, name=row["path"].rsplit("/", 1)[-1])
        for row in db.execute(
            "SELECT number,name AS path,role,size,received FROM delivery_files WHERE delivery=? ORDER BY number", (key,)
        )
    ]
    return dict(
        record,
        files=files,
        complete=all(f["received"] == f["size"] for f in files),
        url=url_for("uploads.page", key=key),
        chunk_size=CHUNK,
    )


def completed_delivery(key):
    """Resolve only files registered on a fully received upload."""
    with connect(study_root()) as db:
        delivery = receipt(db, key)
    if not delivery["complete"]:
        abort(409, description="Finish receiving the files before setting up this study.")
    return delivery


def delivery_paths(delivery, role):
    base = study_root().parent / "uploaded-studies" / delivery["id"]
    return {f["path"]: base / f["path"] for f in delivery["files"] if f["role"] == role}


@bp.get("/uploads/<key>/setup")
def next_step(key):
    from .study_home import detail

    completed_delivery(key)
    return detail(key)


@bp.get("/upload")
def home():
    if "design" in request.args:
        from .studies import home as library

        return library()
    into = request.args.get("into")
    target = None
    if into:
        with connect(study_root()) as db:
            target = db.execute("SELECT * FROM deliveries WHERE id=?", (owner_of(db, into),)).fetchone()
    return render_template("upload_portal.html", initial=None, target=target)


@bp.get("/uploads")
def history():
    with connect(study_root()) as db:
        rows = db.execute("""SELECT d.id,d.title,d.created,count(*) AS files,
            sum(f.received=f.size) AS complete FROM deliveries d JOIN delivery_files f ON d.id=f.delivery
            GROUP BY d.id ORDER BY d.created DESC""").fetchall()
    return render_template("upload_history.html", deliveries=rows)


@bp.get("/uploads/<key>")
def page(key):
    with connect(study_root()) as db:
        value = receipt(db, key)
    return render_template("upload_portal.html", initial=value)


@bp.post("/uploads")
def start():
    data = request.get_json()
    key, title, kind, files = checked_manifest(data)
    with connect(study_root()) as db:
        db.execute("BEGIN IMMEDIATE")
        existing = db.execute("SELECT 1 FROM deliveries WHERE id=?", (key,)).fetchone()
        if existing:
            old = receipt(db, key)
            if (title, kind, files) != (
                old["title"],
                old["kind"],
                [(f["path"], f["role"], f["size"]) for f in old["files"]],
            ):
                return jsonify(error="Upload selection changed. Start a new study."), 409
        else:
            db.execute(
                "INSERT INTO deliveries VALUES (?,?,?,?)", (key, title, kind, datetime.now(timezone.utc).isoformat())
            )
            db.executemany(
                "INSERT INTO delivery_files VALUES (?,?,?,?,?,0)", [(key, i, *f) for i, f in enumerate(files)]
            )
        if data.get("into"):
            if existing and owner_of(db, key) != data["into"]:
                return jsonify(error="This upload belongs to a different study."), 409
            attach(db, data["into"], key)
        value = receipt(db, key)
    return jsonify(value), 200 if existing else 201


@bp.get("/uploads/<key>/status")
def status(key):
    with connect(study_root()) as db:
        return jsonify(receipt(db, key))


@bp.get("/uploads/<key>/files/<int:number>/checksums")
def checksums(key, number):
    with connect(study_root()) as db:
        if db.execute("SELECT 1 FROM delivery_files WHERE delivery=? AND number=?", (key, number)).fetchone() is None:
            abort(404)
        return jsonify(
            [
                r[0]
                for r in db.execute(
                    "SELECT digest FROM delivery_chunks WHERE delivery=? AND number=? ORDER BY offset", (key, number)
                )
            ]
        )


@bp.post("/uploads/<key>/files/<int:number>")
def append_file(key, number):
    offset = request.args.get("offset", type=int)
    if request.content_length is None or not 0 < request.content_length <= CHUNK:
        return jsonify(error="Unsupported chunk size."), 413
    chunk = request.get_data()
    digest = hashlib.sha256(chunk).hexdigest()
    if request.headers.get("X-Chunk-SHA256") != digest:
        raise ValueError("Transfer checksum mismatch. Resume the upload to retry.")
    with connect(study_root()) as db:
        db.execute("BEGIN IMMEDIATE")
        f = db.execute("SELECT * FROM delivery_files WHERE delivery=? AND number=?", (key, number)).fetchone()
        if f is None:
            abort(404)
        if offset != f["received"]:
            return jsonify(error="The saved offset changed. Resume to refresh progress."), 409
        if len(chunk) != min(CHUNK, f["size"] - offset):
            raise ValueError("Chunk length does not match the declared file size.")
        path = study_root().parent / "uploaded-studies" / key / f["name"]
        path.parent.mkdir(parents=True, exist_ok=True)
        try:
            with path.open("r+b" if path.exists() else "xb") as out:
                if out.seek(0, 2) < offset:
                    raise ValueError(
                        "Stored file is shorter than its receipt. Restore the stored file before resuming."
                    )
                out.seek(offset)
                out.write(chunk)
                out.truncate()
                out.flush()
                os.fsync(out.fileno())
        except OSError as error:
            if error.errno == errno.ENOSPC:
                return jsonify(error="Storage is full. Free disk space and resume."), 507
            raise
        received = offset + len(chunk)
        db.execute("INSERT INTO delivery_chunks VALUES (?,?,?,?)", (key, number, offset, digest))
        db.execute("UPDATE delivery_files SET received=? WHERE delivery=? AND number=?", (received, key, number))
    return jsonify(received=received)
