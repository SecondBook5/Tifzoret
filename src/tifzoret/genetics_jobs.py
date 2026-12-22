"""Execute contrast-safety audits in isolated, persistent job directories.

The study being audited records which audit profile it was attached with, so a
job reads that profile rather than naming any study itself.
"""

import fcntl
import hashlib
import json
import os
import shutil
import subprocess
import sys
import uuid
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from tifzoret.contrast_audit import ancestry_dir, load_profile, saved_audit_file, work_root

EVIDENCE = (
    "divergence_windows.tsv.gz",
    "haplotype_blocks.tsv",
    "divergence_summary.tsv",
    "presence_absence_summary.tsv",
)
FILES = ("contrast_safety.tsv", "ancestry_verdict.tsv", "receipt.json", "job.log")


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def write_json(path, value):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(value, indent=2))
    temporary.replace(path)


def profile_for(study):
    """The audit profile this study was attached with, named in its audit record."""
    record = saved_audit_file(study)
    if not record.exists():
        raise ValueError("This study carries no genetics audit, so it cannot be recomputed.")
    name = json.loads(record.read_text()).get("profile")
    if not name:
        raise ValueError("This study's audit predates profile recording; re-attach it to recompute.")
    return load_profile(name)


def paths(profile):
    """Config path, ancestry directory, and the environment its config expands.

    A profile's env values may use {repo} and {work}; a variable already set in
    the environment wins, so an installation can redirect any of them.
    """
    work = work_root(profile)
    env = dict(os.environ)
    for name, value in profile.get("env", {}).items():
        env.setdefault(name, str(value).format(repo=profile["repo"], work=work))
    env.update(NO_COLOR="1", COLUMNS="150")
    return profile["repo"] / profile["genetics_config"], ancestry_dir(profile, work), env


def cli(config, env, command, *args, cwd=None, log=None):
    return subprocess.run(
        [sys.executable, "-m", "tifzoret", "genetics", command, str(config), *args],
        env=env,
        cwd=cwd,
        stdout=log or subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=True,
        timeout=180,
    )


def check(study, profile):
    config, evidence, env = paths(profile)
    validation = cli(config, env, "validate")
    preflight = cli(config, env, "preflight")
    samples = pd.read_csv(study / "samples.tsv", sep="\t", dtype=str)
    sheet = pd.read_csv(profile["repo"] / profile["genetics_samples"], sep="\t", comment="#", dtype=str)
    mapped = samples.set_index("sample_id").sort_index()
    genetics = sheet.set_index(profile.get("genetics_sample_column", "sample")).sort_index()
    factors = profile["factors"]
    agreed = mapped.index.equals(genetics.index) and all(
        mapped[column].map(factor["values"]).equals(genetics[factor["genetics"]])
        for column, factor in factors.items()
    )
    if not agreed:
        raise ValueError("The expression samples or design cells differ from the genetics cohort.")
    for name in EVIDENCE:
        if not (evidence / name).is_file():
            raise ValueError(f"Missing upstream ancestry evidence: {name}")
    return {
        "samples": len(mapped),
        "cells": genetics.groupby([f["genetics"] for f in factors.values()]).size().to_string(),
        "config": str(config),
        "evidence": str(evidence),
        "files": list(EVIDENCE),
        "report": validation.stdout + "\n" + preflight.stdout,
    }


def job_states(root):
    """A lost worker releases its OS lock even when it cannot write a final state."""
    if not root.is_dir():
        return []
    with (root / "lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            recover = True
        except BlockingIOError:
            recover = False
        states = []
        for path in root.glob("*/state.json"):
            state = json.loads(path.read_text())
            if recover and state["status"] == "running":
                published = root / "published.json"
                completed = published.exists() and json.loads(published.read_text())["id"] == state["id"]
                state.update(status="completed" if completed else "interrupted", finished=timestamp())
                write_json(path, state)
            states.append(state)
    return sorted(states, key=lambda j: j["started"], reverse=True)


def start(study):
    root = study / "genetics-jobs"
    root.mkdir(exist_ok=True)
    with (root / "lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError("A genetics audit is already running for this study.") from None
        job = root / uuid.uuid4().hex
        job.mkdir()
        write_json(job / "state.json", {"id": job.name, "status": "running", "started": timestamp()})
        with (job / "job.log").open("w") as log:
            subprocess.Popen(
                [sys.executable, "-m", "tifzoret.genetics_jobs", str(job)],
                stdout=log,
                stderr=subprocess.STDOUT,
                start_new_session=True,
                pass_fds=(lock.fileno(),),
            )
    return job.name


def run(job):
    study = job.parent.parent
    state = json.loads((job / "state.json").read_text())
    try:
        profile = profile_for(study)
        checked = check(study, profile)
        config, source, env = paths(profile)
        target = ancestry_dir(profile, job)
        target.mkdir(parents=True)
        hashes = {}
        for name in EVIDENCE:
            shutil.copyfile(source / name, target / name)
            hashes[name] = hashlib.sha256((target / name).read_bytes()).hexdigest()
        cli(
            config,
            env,
            "run",
            "--cores",
            "1",
            "--no-use-conda",
            "--set",
            f"results_dir={job/'results'}",
            str(target / "contrast_safety.tsv"),
            "--allowed-rules",
            "ancestry_report",
            cwd=job,
            log=sys.stdout,
        )
        verdicts = pd.read_csv(target / "contrast_safety.tsv", sep="\t", dtype=str).set_index(
            "contrast", verify_integrity=True
        )
        prior = json.loads(saved_audit_file(study).read_text())
        mapped = {
            k: {"contrast": v["contrast"], **verdicts.loc[v["contrast"]].to_dict()}
            for k, v in prior["verdicts"].items()
        }
        receipt = {
            "job": job.name,
            "completed": timestamp(),
            "input_check": checked,
            "evidence_sha256": hashes,
            "source": str(target / "contrast_safety.tsv"),
            "verdicts": mapped,
            "sha256": hashlib.sha256((target / "contrast_safety.tsv").read_bytes()).hexdigest(),
        }
        write_json(job / "receipt.json", receipt)
        write_json(job.parent / "published.json", {"id": job.name})
        state["status"] = "completed"
    except Exception as exc:
        state.update(status="failed", error=str(exc))
        print(getattr(exc, "stdout", None) or str(exc), flush=True)
    finally:
        state["finished"] = timestamp()
        write_json(job / "state.json", state)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
