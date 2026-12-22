"""Attach the Tifzoret genetics audit and its evidence to matching PTEN runs."""

import hashlib
import json
import os
import shutil
from pathlib import Path

import pandas as pd
import yaml


def saved_audit_file(study, kind=None):
    suffix = f"_{kind}.tsv" if kind else ".json"
    current = study / ("genetics_audit" + suffix)
    legacy = study / ("hachlafa" + suffix)
    return legacy if not current.exists() and legacy.exists() else current


def record_pten_audit(study, response, modifier, baseline, comparison):
    repo = Path.home() / "projects/pten-lymphatic-tumor"
    live = (
        Path(os.environ.get("TIFZORET_GENETICS_WORK") or os.environ.get("HACHLAFA_WORK", "/mnt/e/hachlafa_work"))
        / "results/pten_lymphatic/ancestry/contrast_safety.tsv"
    )
    source = live if live.is_file() else repo / "docs/figure_panels/lib/contrast_safety.snapshot.tsv"
    verdicts = pd.read_csv(source, sep="\t", comment="#", dtype=str).set_index("contrast")
    samples = pd.read_csv(study / "samples.tsv", sep="\t", dtype=str).set_index("sample_id")
    labels = pd.read_csv(repo / "pten/hachlafa.samples.tsv", comment="#", sep="\t", dtype=str).set_index("sample")
    if set(samples.index) != set(labels.index):
        raise ValueError("The retained samples differ from the cohort in the Tifzoret genetics audit.")
    labels = labels.loc[samples.index]
    for col, field in (("genotype", "genotype"), ("tumor", "tumor_challenge")):
        expected = {"WT": "flox", "PTEN": "dLEC"} if col == "genotype" else {"yes": "tdln", "no": "baseline"}
        if not samples[col].map(expected).equals(labels[field]):
            raise ValueError("The genetics audit groups differ from the expression groups.")
    lookup = {"interaction": "genotype x tumor_challenge"}
    for key, value in (("arm_reference", baseline), ("arm_comparison", comparison)):
        if response == "tumor" and modifier == "genotype":
            lookup[key] = "tumor_challenge within genotype=" + {"WT": "flox", "PTEN": "dLEC"}[value]
        elif response == "genotype" and modifier == "tumor":
            lookup[key] = "genotype within tumor_challenge=" + {"yes": "tdln", "no": "baseline"}[value]
        else:
            raise ValueError("Use the audited genotype and tumor factors for this PTEN preset.")
    audit = {
        "source": str(source),
        "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "verdicts": {k: {"contrast": name, **verdicts.loc[name].to_dict()} for k, name in lookup.items()},
    }
    audit["figures"] = {
        p.stem: str(p)
        for style in ("figures_incredible", "figures_publication")
        for p in sorted((source.parent.parent / style).glob("*.pdf"))
    }
    for name in ("presence_absence_genes", "block_genes"):
        evidence = source.parent / (name + ".tsv")
        if evidence.is_file():
            shutil.copyfile(evidence, study / ("genetics_audit_" + name + ".tsv"))
            audit.setdefault("gene_sources", {})[name] = {
                "path": str(evidence),
                "sha256": hashlib.sha256(evidence.read_bytes()).hexdigest(),
            }
    (study / "genetics_audit.json").write_text(json.dumps(audit, indent=2))


def attach_pten(study, response, modifier, baseline, comparison):
    record_pten_audit(study, response, modifier, baseline, comparison)
    repo = Path.home() / "projects/pten-lymphatic-tumor"
    shutil.copyfile(repo / "resources/mouse_hallmark_reactome.gmt", study / "gene_sets.gmt")
    config = yaml.safe_load((study / "project.yaml").read_text())
    config["resources"]["providers"] = {}
    (study / "project.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
