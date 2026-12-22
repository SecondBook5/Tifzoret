"""Workspace metadata. Scientific outputs stay in their original result directories."""

import json
import sqlite3
import uuid
from contextlib import contextmanager
from pathlib import Path


@contextmanager
def connect(root):
    db = sqlite3.connect(root / "library.sqlite3")
    db.row_factory = sqlite3.Row
    try:
        with db:
            db.execute(
                "CREATE TABLE IF NOT EXISTS studies (id TEXT PRIMARY KEY, source TEXT UNIQUE, title TEXT, removed INTEGER DEFAULT 0)"
            )
            db.execute("CREATE TABLE IF NOT EXISTS figures (id TEXT PRIMARY KEY, study TEXT, recipe TEXT)")
            db.execute(
                "CREATE TABLE IF NOT EXISTS deliveries (id TEXT PRIMARY KEY, title TEXT NOT NULL, kind TEXT NOT NULL, created TEXT NOT NULL)"
            )
            db.execute(
                "CREATE TABLE IF NOT EXISTS delivery_files (delivery TEXT, number INTEGER, name TEXT NOT NULL, role TEXT NOT NULL, size INTEGER NOT NULL, received INTEGER NOT NULL, PRIMARY KEY(delivery,number))"
            )
            db.execute(
                "CREATE TABLE IF NOT EXISTS delivery_chunks (delivery TEXT, number INTEGER, offset INTEGER, digest TEXT NOT NULL, PRIMARY KEY(delivery,number,offset))"
            )
            db.execute("CREATE TABLE IF NOT EXISTS study_deliveries (delivery TEXT PRIMARY KEY, owner TEXT NOT NULL)")
            db.execute("CREATE TABLE IF NOT EXISTS study_results (owner TEXT, result TEXT, PRIMARY KEY(owner,result))")
            yield db
    finally:
        db.close()


def register(root, source):
    source = Path(source).resolve()
    manifest = json.loads((source / "manifest.json").read_text())
    if not manifest.get("contrasts") or not (source / "contrasts").is_dir():
        raise ValueError("No saved contrasts")
    with connect(root) as db:
        db.execute(
            "INSERT OR IGNORE INTO studies(id,source,title) VALUES (?,?,?)",
            (uuid.uuid4().hex, str(source), manifest["project"]["title"] + " · " + manifest["analysis_set"]),
        )
