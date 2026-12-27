#!/usr/bin/env python3
# ┌─ TIFZORET STAGE ────────────────────────────────────────────────
# │ STAGE:     08_causal / power.py
# │ WHAT:      Mediation power analysis (sample-size requirements)
# │ WHY:       Estimates per-group N needed for 80% power on mediator and outcome
# │            components from observed standardized effects
# │ HOW:       Normal-approximation planning estimate (Z_α/2 + Z_β)² / effect²
# │ INPUTS:    advanced/mediation/tables/mediation_inputs.tsv, config (outcome pathways)
# │ PRODUCES:  advanced/mediation_power/tables/mediation_power.tsv + summary JSON
# │ CALLED BY: rule contrast_mediation_power (workflow/rules/advanced.smk)
# │ ENV:       workflow/envs/core.yaml
# └─────────────────────────────────────────────────────────────────
"""Approximate mediation-component power requirements from observed scores."""

from __future__ import annotations
import argparse
import csv
import json
import math
import sys
from pathlib import Path
from statistics import NormalDist

SOURCE_ROOT = Path(__file__).resolve().parents[4]
if str(SOURCE_ROOT) not in sys.path:
    sys.path.insert(0, str(SOURCE_ROOT))

from tifzoret.config import load_project  # noqa: E402


def main():
    """Estimate the per-group sample size for 80% power for the mediator and for
    every outcome pathway: compute each component's standardized effect between the
    two treatment groups by a normal approximation, then write the power table
    and its summary JSON.

    The outcome pathways are read from the project configuration rather than from a
    column of the inputs table, because the mediation stage fits one model per
    pathway and writes no composite outcome column to stand in for them."""
    p = argparse.ArgumentParser()
    p.add_argument("--project-config", required=True)
    p.add_argument("--inputs", required=True)
    p.add_argument("--outdir", required=True)
    a = p.parse_args()
    rows = list(csv.DictReader(Path(a.inputs).open(), delimiter="\t"))
    project = load_project(a.project_config)
    settings = (project.config.get("analysis", {}).get("settings", {}) or {}).get("mediation", {}) or {}
    components = [("mediator", "mediator")] + [
        (str(pathway), "outcome") for pathway in (settings.get("outcome_pathways") or [])
    ]
    out = Path(a.outdir)
    (out / "tables").mkdir(parents=True, exist_ok=True)
    result = []
    for column, role in components:
        groups = {0: [], 1: []}
        for row in rows:
            try:
                groups[int(float(row["treatment"]))].append(float(row[column]))
            except (ValueError, KeyError):
                pass
        if all(groups.values()):
            means = [sum(values) / len(values) for values in groups.values()]
            pooled = math.sqrt(
                sum(sum((x - sum(v) / len(v)) ** 2 for x in v) for v in groups.values())
                / max(sum(map(len, groups.values())) - 2, 1)
            )
            effect = abs(means[1] - means[0]) / pooled if pooled else 0
            needed = (
                math.ceil(2 * ((NormalDist().inv_cdf(0.975) + NormalDist().inv_cdf(0.8)) / effect) ** 2)
                if effect
                else None
            )
            result.append(
                {
                    "component": column,
                    "role": role,
                    "standardized_effect": effect,
                    "estimated_n_per_group_80_percent_power": needed,
                }
            )
    fields = ["component", "role", "standardized_effect", "estimated_n_per_group_80_percent_power"]
    with (out / "tables/mediation_power.tsv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(result)
    (out / "mediation_power_summary.json").write_text(
        json.dumps(
            {
                "schema_version": 1,
                "method": "normal-approximation planning estimate based on observed standardized effects",
                "results": result,
                "warnings": ["Observed-effect power estimates are exploratory and can be optimistic in small samples."],
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
