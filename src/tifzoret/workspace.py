"""Local count-matrix study authoring and execution."""

import fcntl
import os
import shutil
import subprocess
import sys
import uuid
from importlib.resources import files
from pathlib import Path

import pandas as pd
import yaml

from tifzoret import load_project


ORGANISMS = {
    "mouse": ("Mus musculus", 10090, "org.Mm.eg.db", ("GRCm39", "GRCm38")),
    "human": ("Homo sapiens", 9606, "org.Hs.eg.db", ("GRCh38", "GRCh37")),
}


def gene_annotation(gene_ids, organism):
    """Map Ensembl IDs using the selected organism's OrgDb, preserving input IDs."""
    package = ORGANISMS[organism][2]
    script = """
    ids <- readLines(file("stdin"), warn=FALSE)
    keys <- unique(sub("[.][0-9]+$", "", ids))
    package <- commandArgs(TRUE)[1]
    symbols <- AnnotationDbi::mapIds(getExportedValue(package, package), keys,
                 column="SYMBOL", keytype="ENSEMBL", multiVals="asNA")
    writeLines(ifelse(is.na(symbols), "", symbols))
    """
    query = gene_ids.str.replace(r"[.]\d+$", "", regex=True).drop_duplicates()
    result = subprocess.run(
        ["Rscript", "--vanilla", "-e", script, package], input="\n".join(query) + "\n", text=True, capture_output=True
    )
    if result.returncode:
        raise ValueError(
            f"Ensembl lookup for {organism} failed. Check the organism or upload the core’s ID-to-symbol mapping."
        )
    symbols = dict(zip(query, result.stdout.splitlines(), strict=True))
    mapped = gene_ids.str.replace(r"[.]\d+$", "", regex=True).map(symbols)
    return pd.DataFrame({"gene_id": gene_ids, "gene_symbol": mapped.where(mapped.ne(""), gene_ids)})


def create_study(
    root,
    title,
    build,
    counts,
    samples,
    annotation,
    group,
    test,
    reference,
    block,
    factorial=None,
    *,
    organism="mouse",
    pathways=("go",),
):
    if organism not in ORGANISMS:
        raise ValueError("Choose Mouse or Human.")
    scientific_name, taxonomy_id, _, builds = ORGANISMS[organism]
    if build not in ("unspecified", *builds):
        raise ValueError("Choose a genome build for the selected organism.")
    if not pathways or set(pathways) - {"hallmark", "reactome", "go"}:
        raise ValueError("Select at least one supported pathway collection.")
    study = root / uuid.uuid4().hex
    study.mkdir(parents=True)
    template = files("tifzoret").joinpath("templates/minimal/project.yaml")
    config = yaml.safe_load(template.read_text())
    config["project"] = {"id": "study", "title": title}
    config["species"] = {"provider": organism, "scientific_name": scientific_name, "taxonomy_id": taxonomy_id}
    config["reference"] = {"genome_build": build, "annotation_release": None}
    config["analysis"]["design"] = "~ " + (f"{block} + " if block else "") + group
    config["resources"]["providers"] = {
        ("msigdb" if name == "hallmark" else name): True for name in sorted(set(pathways))
    }
    if "hallmark" in pathways:
        config["resources"]["gene_sets"]["collections"] = ["H"]
    config["resources"]["gene_sets"].update(min_size=10, max_size=500)
    config["figures"]["de"]["volcano_style"] = "clipped"
    config["figures"]["group"] = group
    config["figures"]["palette"] = {reference: "#247686", test: "#B85A36"}
    contrast = pd.DataFrame(
        [{"contrast_id": "comparison", "factor": group, "numerator": test, "denominator": reference}]
    )
    if factorial:
        modifier, baseline, changed = factorial
        low = f"({test},{baseline}) - ({reference},{baseline})"
        high = f"({test},{changed}) - ({reference},{changed})"
        label = f"{test} vs {reference}: {changed} minus {baseline}"
        design = f"~ {group} * {modifier}"
        config["analysis"].update(
            design=design,
            families={
                "crossed": {
                    "design": design,
                    "cells": [group, modifier],
                    "estimands": [
                        {
                            "id": "interaction",
                            "role": "primary",
                            "label": label,
                            "expression": f"{high} - ({test},{baseline}) + ({reference},{baseline})",
                        },
                        {"id": "arm_reference", "label": f"{test} vs {reference} within {baseline}", "expression": low},
                        {
                            "id": "arm_comparison",
                            "label": f"{test} vs {reference} within {changed}",
                            "expression": high,
                        },
                    ],
                }
            },
            modules={"factorial": True, "pathways": True, "ontology": False},
            settings={
                "factorial": {
                    "family": "crossed",
                    "arms": ["arm_reference", "arm_comparison"],
                    "interaction": "interaction",
                    "factors": [group, modifier],
                }
            },
        )
        samples = samples.assign(design_cell=samples[group] + "_" + samples[modifier])
        config["figures"]["group"] = "design_cell"
        config["figures"]["palette"] = dict(
            zip(samples.design_cell.unique(), ["#247686", "#b85a36", "#745894", "#a27726"], strict=True)
        )
        contrast = contrast.iloc[:0]
    for name, table in (("counts", counts), ("samples", samples), ("annotation", annotation), ("contrasts", contrast)):
        table.to_csv(study / f"{name}.tsv", sep="\t", index=False)
    (study / "gene_sets.gmt").touch()
    path = study / "project.yaml"
    path.write_text(yaml.safe_dump(config, sort_keys=False))
    try:
        load_project(path)
    except ValueError:
        shutil.rmtree(study)
        raise
    return study


def launch(study, *, resume=False):
    args = [sys.executable, "-m", "tifzoret", "run", str(study / "project.yaml"), "--cores", "4"]
    if os.environ.get("TIFZORET_PREPROVISIONED") == "1":
        args.append("--no-conda")
    # A detached supervisor records the engine exit even after the browser closes.
    with (study / "worker.lock").open("a") as lock, (study / "run.log").open("ab") as log:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError("This analysis is already running.") from None
        if resume:
            if (study / "exit").exists():
                raise ValueError("Only an interrupted analysis can be resumed.")
            args.append("--unlock")
        subprocess.Popen(
            [sys.executable, "-m", "tifzoret.workspace", str(study), *args],
            stdout=log,
            stderr=subprocess.STDOUT,
            start_new_session=True,
            pass_fds=(lock.fileno(),),
        )


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    result = subprocess.run(sys.argv[2:], check=False)
    temporary = directory / "exit.tmp"
    temporary.write_text(str(result.returncode))
    temporary.replace(directory / "exit")
