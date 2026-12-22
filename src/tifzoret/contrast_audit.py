"""Attach a genetics contrast-safety audit and its evidence to a matching run.

The engine performs the audit; it does not know which study is being audited. A
study supplies an audit profile naming its genetics repository, its evidence
paths, and how its expression factors map onto the genetics cohort's own factor
names and levels. Profiles are discovered from ``TIFZORET_AUDIT_PROFILES`` (a
path-separated list of files or directories) or from
``~/.config/tifzoret/audit-profiles``; the engine ships none.
"""

import hashlib
import json
import os
import shutil
from pathlib import Path

import pandas as pd
import yaml

PROFILE_ENV = "TIFZORET_AUDIT_PROFILES"
PROFILE_HOME = Path.home() / ".config/tifzoret/audit-profiles"
REQUIRED = ("label", "repo", "genetics_samples", "ancestry_subpath", "factors", "interaction")


def profile_paths():
    """Yield every configured profile file, in discovery order."""
    roots = [Path(p) for p in os.environ.get(PROFILE_ENV, "").split(os.pathsep) if p]
    for root in roots or [PROFILE_HOME]:
        if root.is_file():
            yield root
        elif root.is_dir():
            yield from sorted(p for p in root.iterdir() if p.suffix in {".yaml", ".yml"})


def load_profiles():
    """Return every discoverable profile keyed by its stem, validated."""
    profiles = {}
    for path in profile_paths():
        profile = yaml.safe_load(path.read_text()) or {}
        missing = [key for key in REQUIRED if key not in profile]
        if missing:
            raise ValueError(f"{path}: audit profile is missing {', '.join(missing)}")
        profile["name"] = path.stem
        profile["repo"] = Path(profile["repo"]).expanduser()
        profiles[path.stem] = profile
    return profiles


def load_profile(name):
    """Return one profile by name, with a message naming where profiles are read from."""
    profiles = load_profiles()
    if name not in profiles:
        known = ", ".join(sorted(profiles)) or "none"
        raise ValueError(
            f"No audit profile named {name!r}. Configured profiles: {known}. "
            f"Set {PROFILE_ENV} or add a profile under {PROFILE_HOME}."
        )
    return profiles[name]


def work_root(profile):
    """The live genetics working directory, overridable per installation."""
    override = os.environ.get("TIFZORET_GENETICS_WORK")
    return Path(override).expanduser() if override else Path(profile["work"]).expanduser()


def ancestry_dir(profile, root=None):
    return (root or work_root(profile)) / profile["ancestry_subpath"]


def saved_audit_file(study, kind=None):
    suffix = f"_{kind}.tsv" if kind else ".json"
    current = study / ("genetics_audit" + suffix)
    legacy = study / ("hachlafa" + suffix)
    return legacy if not current.exists() and legacy.exists() else current


def _contrast_names(profile, response, modifier, baseline, comparison):
    """Map an expression contrast onto the genetics cohort's contrast labels."""
    factors = profile["factors"]
    if response not in factors or modifier not in factors:
        audited = ", ".join(sorted(factors))
        raise ValueError(f"Audited factors for this profile are {audited}; got {response} and {modifier}.")
    held = factors[modifier]
    names = {"interaction": profile["interaction"]}
    for key, level in (("arm_reference", baseline), ("arm_comparison", comparison)):
        if level not in held["values"]:
            raise ValueError(f"Level {level!r} is not an audited level of {modifier}.")
        names[key] = f"{factors[response]['genetics']} within {held['genetics']}={held['values'][level]}"
    return names


def record_audit(study, profile, response, modifier, baseline, comparison):
    """Write genetics_audit.json for this study from the profile's evidence."""
    live = ancestry_dir(profile) / profile.get("safety_table", "contrast_safety.tsv")
    source = live if live.is_file() else profile["repo"] / profile["snapshot"]
    verdicts = pd.read_csv(source, sep="\t", comment="#", dtype=str).set_index("contrast")
    samples = pd.read_csv(study / "samples.tsv", sep="\t", dtype=str).set_index("sample_id")
    labels = pd.read_csv(
        profile["repo"] / profile["genetics_samples"], comment="#", sep="\t", dtype=str
    ).set_index(profile.get("genetics_sample_column", "sample"))
    if set(samples.index) != set(labels.index):
        raise ValueError("The retained samples differ from the cohort in the Tifzoret genetics audit.")
    labels = labels.loc[samples.index]
    for column, factor in profile["factors"].items():
        if not samples[column].map(factor["values"]).equals(labels[factor["genetics"]]):
            raise ValueError("The genetics audit groups differ from the expression groups.")
    lookup = _contrast_names(profile, response, modifier, baseline, comparison)
    audit = {
        "profile": profile["name"],
        "source": str(source),
        "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "verdicts": {k: {"contrast": name, **verdicts.loc[name].to_dict()} for k, name in lookup.items()},
    }
    audit["figures"] = {
        p.stem: str(p)
        for style in profile.get("figure_styles", ())
        for p in sorted((source.parent.parent / style).glob("*.pdf"))
    }
    for name in profile.get("gene_evidence", ("presence_absence_genes", "block_genes")):
        evidence = source.parent / (name + ".tsv")
        if evidence.is_file():
            shutil.copyfile(evidence, study / ("genetics_audit_" + name + ".tsv"))
            audit.setdefault("gene_sources", {})[name] = {
                "path": str(evidence),
                "sha256": hashlib.sha256(evidence.read_bytes()).hexdigest(),
            }
    (study / "genetics_audit.json").write_text(json.dumps(audit, indent=2))


def attach_audit(study, profile, response, modifier, baseline, comparison):
    """Record the audit, then stage the profile's gene sets for the run."""
    record_audit(study, profile, response, modifier, baseline, comparison)
    if profile.get("gene_sets"):
        shutil.copyfile(profile["repo"] / profile["gene_sets"], study / "gene_sets.gmt")
        config = yaml.safe_load((study / "project.yaml").read_text())
        config["resources"]["providers"] = {}
        (study / "project.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
