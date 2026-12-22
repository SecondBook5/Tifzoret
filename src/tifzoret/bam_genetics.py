"""Prepare and execute a new, self-contained BAM genetics analysis."""

import fcntl
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from string import Template

import pandas as pd
import yaml

from tifzoret.genetics_jobs import timestamp, write_json

MODULES = "reference align variants genotype_qc ancestry annotate ase qtl splicing coverage_segments external integrate figures".split()
AUDIT = {"reference", "variants", "genotype_qc", "ancestry"}


def runtime():
    env = dict(os.environ)
    tools = env.get("TIFZORET_GENETICS_BIN", str(Path.home() / "micromamba/envs/rnaseq-genomics/bin"))
    env["PATH"] = env["PATH"] + ":" + tools
    for tool in ("samtools", "bcftools", "bedtools", "tabix", "bgzip", "plink2", "Rscript", "snakemake"):
        if not shutil.which(tool, path=env["PATH"]):
            raise ValueError(f"Missing genetics executable: {tool}")
    return env


def local_path(value):
    if re.match(r"^[A-Za-z]:[\\/]", value):
        value = "/mnt/" + value[0].lower() + "/" + value[3:].replace("\\", "/")
    return Path(value).expanduser()


def absolute(value):
    path = local_path(value)
    if not path.is_absolute() or not path.is_file():
        raise ValueError(f"Expected an existing absolute file path: {value}")
    return str(path.resolve())


def verify_alignments(links, env):
    """Check that positional VCF renaming represents one biological sample per BAM."""
    reference = None
    sample_tags = set()
    for bam in sorted(links.glob("*.bam")):
        header = subprocess.run(["samtools", "view", "-H", str(bam)], env=env, capture_output=True, text=True)
        if header.returncode:
            raise ValueError(f"{bam.name}: {header.stderr.strip()}")
        contigs, names = {}, set()
        for line in header.stdout.splitlines():
            record, *fields = line.split("\t")
            tags = dict(field.split(":", 1) for field in fields if ":" in field)
            if record == "@SQ":
                contigs[tags["SN"]] = tags["LN"]
            if record == "@RG" and tags.get("SM"):
                names.add(tags["SM"])
        if not contigs or (reference is not None and contigs != reference):
            raise ValueError(f"{bam.name}: cohort alignment contig names or lengths differ.")
        if len(names) > 1 or names & sample_tags:
            raise ValueError(f"{bam.name}: read-group sample names must identify a single distinct sample per BAM.")
        reference = contigs
        sample_tags.update(names)
        # An indexed region query fails immediately on a missing or unreadable index.
        query = ["samtools", "view", "-c", str(bam), next(iter(contigs)) + ":1-1"]
        result = subprocess.run(query, env=env, capture_output=True, text=True)
        if result.returncode:
            raise ValueError(f"{bam.name}: {result.stderr.strip()}")


def presets():
    """Load administrator-registered studies from the local workstation."""
    path = Path(os.environ.get("TIFZORET_GENETICS_PRESETS", "~/.config/tifzoret/genetics-presets.yaml")).expanduser()
    return (yaml.safe_load(path.read_text()) or {}) if path.is_file() else {}


def preset_inputs(key):
    profile = presets().get(key)
    if not profile:
        raise ValueError("This registered BAM cohort is unavailable.")
    cfg = Path(profile["config"]).expanduser()
    if not cfg.is_file():
        raise ValueError(f"Preset configuration is unavailable: {cfg}")
    config = yaml.safe_load(cfg.read_text())
    variables = dict(profile.get("variables", {}))
    variables.update({key: os.environ[key] for key in variables if key in os.environ})

    def location(value):
        try:
            return str(cfg.parent / local_path(Template(value).substitute(variables)))
        except KeyError as error:
            raise ValueError(f"Missing path variable in registered study: {error}") from error

    sheet = pd.read_csv(location(config["samples"]), sep="\t", comment="#", dtype=str, keep_default_na=False)
    for col in ["bam", "bai"]:
        sheet[col] = sheet[col].map(location)
    for field in ["fasta", "gtf"]:
        config["reference"][field] = location(config["reference"][field])
    # This profile starts from primary inputs. Expression and strain-panel paths belong to other modules.
    config = {k: config[k] for k in ("reference", "design", "variants", "genotype_qc", "ancestry") if k in config}
    title = profile["title"] + " — BAM genetics"
    return config, sheet, title


def resolve_alignment_columns(sheet, location):
    """Fill BAM and index paths from explicit columns or common core filenames."""
    if location:
        base = local_path(location)
        if not base.is_absolute() or not base.is_dir():
            raise ValueError("Choose an existing absolute BAM folder on this workstation.")
        if "bam" not in sheet:
            sheet["bam"] = sheet["sample"] + ".bam"
        sheet["bam"] = [str(base / local_path(name)) for name in sheet.bam]
        if "bai" in sheet:
            sheet["bai"] = [str(base / local_path(name)) for name in sheet.bai]
    if "bam" in sheet and "bai" not in sheet:
        indices = []
        for name in sheet.bam:
            bam = local_path(name)
            candidates = [index for index in (Path(str(bam) + ".bai"), bam.with_suffix(".bai")) if index.is_file()]
            if len(candidates) != 1:
                raise ValueError(f"Specify a bai column for {bam.name}: could not identify a unique index.")
            indices.append(str(candidates[0]))
        sheet["bai"] = indices


def bind_received_alignments(sheet, bams, indexes):
    """Match the sheet to the receipt, including same-named BAMs in separate folders."""

    def match(value, files):
        relative = str(value).replace("\\", "/")
        if relative in files:
            return files[relative]
        matches = [p for p in files.values() if p.name == Path(relative).name]
        if len(matches) != 1:
            raise ValueError(f"Match {value} to one received file using its path on the receipt.")
        return matches[0]

    matched = []
    for _, row in sheet.iterrows():
        bam = match(row.get("bam") or (row["sample"] + ".bam"), bams)
        candidates = [
            p
            for p in indexes.values()
            if p.parent == bam.parent
            and p.name in {bam.name + ".bai", bam.stem + ".bai", bam.name + ".csi", bam.stem + ".csi"}
        ]
        if row.get("bai"):
            index = match(row["bai"], indexes)
        elif len(candidates) == 1:
            index = candidates[0]
        else:
            raise ValueError(f"Include a matching index for {bam.name}, or name its received index in the bai column.")
        matched.append((str(bam), str(index)))
    if len(matched) != len(bams) or {bam for bam, _ in matched} != {str(p) for p in bams.values()}:
        raise ValueError("The sample sheet must identify every received BAM exactly once for this audit.")
    if len({index for _, index in matched}) != len(matched):
        raise ValueError("Each BAM needs its own index.")
    sheet["bam"], sheet["bai"] = zip(*matched)


def custom_inputs(form, upload, received=None):
    if upload is None:
        raise ValueError("Select a tab-delimited sample sheet.")
    sheet = (
        upload.copy()
        if isinstance(upload, pd.DataFrame)
        else pd.read_csv(upload, sep="\t", dtype=str, keep_default_na=False)
    )
    if "sample" not in sheet and "sample_id" in sheet:
        sheet.rename(columns={"sample_id": "sample"}, inplace=True)
    if "sample" not in sheet:
        raise ValueError("Include a sample or sample_id column in the sample sheet.")
    if received is None:
        resolve_alignment_columns(sheet, form.get("bam_folder", "").strip())
    factors = [s.strip() for s in form.get("factors", "").split(",") if s.strip()]
    if (
        not factors
        or len(set(factors)) != len(factors)
        or any(f not in sheet or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", f) for f in factors)
    ):
        raise ValueError("Enter distinct factor column names from the sample sheet.")
    if any(sheet[f].eq("").any() or sheet[f].nunique() < 2 for f in factors):
        raise ValueError("Each design factor needs complete labels and at least two levels.")
    cells = sheet[factors].drop_duplicates()
    if len(cells) != math.prod(sheet[f].nunique() for f in factors):
        raise ValueError(
            "An interaction needs samples in every combination of the selected factor levels. Select a complete design."
        )
    if cells.agg("_".join, axis=1).duplicated().any():
        raise ValueError("Two design cells have the same combined label. Rename the factor levels.")
    style = form["style"]
    if (
        style not in {"ucsc", "ensembl"}
        or form["species"] not in {"mus_musculus", "homo_sapiens"}
        or not re.fullmatch(r"[\w.-]+", form["build"])
    ):
        raise ValueError("Choose a supported species, build and contig naming style.")
    expectation = form.get("expectation", "auto")
    if expectation == "auto":
        expectation = "outbred" if form["species"] == "homo_sapiens" else "inbred"
    if expectation not in {"inbred", "outbred", "f1"}:
        raise ValueError("Select a valid heterozygosity expectation.")
    prefix = "chr" if style == "ucsc" else ""
    config = {
        "reference": {
            "species": form["species"],
            "build": form["build"],
            "fasta": form["fasta"],
            "gtf": form["gtf"],
            "contig_style": style,
            "sex_contigs": [prefix + "X", prefix + "Y"],
            "mito_contig": "chrM" if prefix else "MT",
        },
        "design": {"factors": factors, "group_by": factors},
        "genotype_qc": {"het_expectation": expectation},
    }
    title = form.get("title", "").strip()
    return config, sheet, title


def prepare(folder, form, upload, received=None):
    """Produce a validated run configuration with a private output and reference directory."""
    source = form.get("source", "custom")
    config, sheet, title = custom_inputs(form, upload, received) if source == "custom" else preset_inputs(source)
    if received is not None:
        bind_received_alignments(sheet, *received)
        title = form["title"]
    if not title or not {"sample", "bam", "bai"} <= set(sheet) or sheet.empty or sheet["sample"].duplicated().any():
        raise ValueError("Supply a title and unique sample, bam and bai columns.")
    env = runtime()
    # Canonical per-sample links let HTSlib discover explicitly supplied indexes, even with nonstandard filenames.
    links = folder / "alignments"
    links.mkdir()
    sources = sheet.copy()
    for i, row in sheet.iterrows():
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", row["sample"]):
            raise ValueError("Use sample IDs containing letters, numbers, dash, dot or underscore.")
        bam = links / (row["sample"] + ".bam")
        bai = Path(str(bam) + (".csi" if row.bai.lower().endswith(".csi") else ".bai"))
        bam.symlink_to(absolute(row.bam))
        bai.symlink_to(absolute(row.bai))
        sources.loc[i, ["bam", "bai"]] = [str(bam.resolve()), str(bai.resolve())]
        sheet.loc[i, ["bam", "bai"]] = [str(bam), str(bai)]
    if len({p.resolve() for p in links.glob("*.bam")}) != len(sheet):
        raise ValueError("Each biological sample must use a distinct BAM.")
    verify_alignments(links, env)
    for field, suffix in (("fasta", ".fa"), ("gtf", ".gtf")):
        original = absolute(config["reference"][field])
        with open(original, "rb") as ref:
            compressed = ref.read(2) == b"\x1f\x8b"
        if field == "fasta" and compressed:
            raise ValueError("Supply an uncompressed reference FASTA.")
        link = folder / ("input" + suffix + (".gz" if compressed else ""))
        link.symlink_to(original)
        config["reference"][field] = str(link)
    sources.to_csv(folder / "core_samples.tsv", sep="\t", index=False)
    sheet.to_csv(folder / "samples.tsv", sep="\t", index=False)
    config.update(
        analysis="cohort",
        input_mode="bam",
        samples=str(folder / "samples.tsv"),
        resources_dir=str(folder / "resources"),
        results_dir=str(folder / "results"),
        modules={m: m in AUDIT for m in MODULES},
    )
    (folder / "analysis.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    for args in (
        ["samtools", "quickcheck", "-v", *map(str, links.glob("*.bam"))],
        [sys.executable, "-m", "tifzoret", "genetics", "validate", str(folder / "analysis.yaml")],
        [sys.executable, "-m", "tifzoret", "genetics", "preflight", str(folder / "analysis.yaml")],
    ):
        r = subprocess.run(
            args, cwd=folder, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=180
        )
        if r.returncode:
            raise ValueError(r.stdout[-5000:] or "Input check failed")
    (folder / "preflight.txt").write_text(r.stdout)
    write_json(
        folder / "state.json", {"status": "ready", "title": title, "samples": len(sheet), "created": timestamp()}
    )


def read_state(folder):
    state_file = folder / "state.json"
    with (folder / "lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return json.loads(state_file.read_text())
        state = json.loads(state_file.read_text())
        if state["status"] == "running":
            state.update(status="interrupted", finished=timestamp())
            write_json(state_file, state)
        return state


def launch(folder):
    with (folder / "lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError("This workflow is already running.") from None
        env = runtime()
        state = json.loads((folder / "state.json").read_text())
        if state["status"] == "completed":
            raise ValueError("This workflow has already completed.")
        interrupted = state["status"] in {"interrupted", "running"}
        state.pop("finished", None)
        with (folder / "run.log").open("a") as log:
            state.update(status="running", started=timestamp(), log_start=log.tell())
            write_json(folder / "state.json", state)
            subprocess.Popen(
                [
                    sys.executable,
                    "-m",
                    "tifzoret.bam_genetics",
                    str(folder),
                    str(lock.fileno()),
                    *(["--recover"] if interrupted else []),
                ],
                env=env,
                stdout=log,
                stderr=subprocess.STDOUT,
                start_new_session=True,
                pass_fds=(lock.fileno(),),
            )


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    state = json.loads((folder / "state.json").read_text())
    cmd = [
        sys.executable,
        "-m",
        "tifzoret",
        "genetics",
        "run",
        str(folder / "analysis.yaml"),
        "--cores",
        "8",
        "--no-use-conda",
    ]
    lock_fds = tuple(map(int, sys.argv[2:3]))
    worker_env = dict(os.environ)
    if lock_fds:
        worker_env["TIFZORET_GENETICS_JOB_LOCK_FD"] = str(lock_fds[0])
    try:
        if "--recover" in sys.argv[3:]:
            subprocess.run([*cmd, "--unlock"], cwd=folder, env=worker_env, pass_fds=lock_fds, check=True)
        subprocess.run(cmd, cwd=folder, env=worker_env, pass_fds=lock_fds, check=True)
        if not (folder / "results/cohort/ancestry/contrast_safety.tsv").is_file():
            raise ValueError("Missing contrast verdict")
        state["status"] = "completed"
    except Exception as error:
        print(error, flush=True)
        state["status"] = "failed"
    state["finished"] = timestamp()
    write_json(folder / "state.json", state)
