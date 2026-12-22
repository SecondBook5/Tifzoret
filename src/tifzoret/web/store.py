"""Resolve native and linked study outputs and read immutable result tables."""

import json
import fcntl
import re
from functools import lru_cache
from pathlib import Path

import pandas as pd
from flask import abort, current_app, request

from tifzoret.library import connect


def study_root() -> Path:
    return current_app.config["STUDY_ROOT"]


def run_guide(run):
    path = study_root() / run / "study-guide.json"
    return json.loads(path.read_text()) if path.is_file() else {}


def project(key):
    path = study_root() / key
    if not re.fullmatch("[a-f0-9]{32}", key) or not (path / "run.log").is_file():
        abort(404)
    return path


def state(path):
    if (path / "imported").is_file() and (path / "results/study/all/manifest.json").is_file():
        return "Completed"
    exit_file = path / "exit"
    if not exit_file.exists():
        lockfile = path / "worker.lock"
        if lockfile.exists():
            with lockfile.open() as lock:
                try:
                    fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
                except BlockingIOError:
                    return "Running"
                if not exit_file.exists():
                    return "Interrupted"
                return "Completed" if exit_file.read_text().strip() == "0" else "Failed"
        return "Running"
    return "Completed" if exit_file.read_text().strip() == "0" else "Failed"


def outputs(key):
    return imported(key) or project(key) / "results/study/all"


def expression_inputs(key):
    """Prefer release inputs, then locally restored inputs for an imported bundle."""
    release = outputs(key) / "inputs"
    local = study_root() / key / "inputs"
    if not release.is_dir() and local.is_dir() and imported(key):
        return local
    return release


def imported(key):
    with connect(study_root()) as db:
        row = db.execute("SELECT source,removed FROM studies WHERE id=?", (key,)).fetchone()
    if row and row["removed"]:
        abort(404)
    return Path(row["source"]) if row and row["source"] else None


@lru_cache(maxsize=32)
def manifest(path, stamp):
    return json.loads(path.read_text())


def contrasts(key):
    path = outputs(key) / "manifest.json"
    return manifest(path, path.stat().st_mtime_ns)["contrasts"]


def contrast_row(key):
    records = contrasts(key)
    selected = request.args.get("contrast", records[0]["contrast_id"])
    for record in records:
        if record["contrast_id"] == selected:
            return pd.Series(record)
    abort(404)


@lru_cache(maxsize=4)
def read_table(path, stamp):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
