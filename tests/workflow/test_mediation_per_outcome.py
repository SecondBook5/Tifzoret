"""Each configured outcome pathway is its own mediation question, so each gets its own fit.

The stage used to average every entry of ``outcome_pathways`` into one composite
outcome with ``rowMeans`` and fit a single model. The schema declares the setting as
a list, so a configuration asking about six pathways looked like six questions and
got one answer about their mean -- and because a mean cancels pathways that move in
opposite directions, the cancellation was reported as a result. On the sorted-LEC
study the composite returned an ACME of +0.354 against an ADE of -0.630, hence a
proportion mediated of -1.19, which is not a quantity anyone can report. Fitted one
pathway at a time the same data separate cleanly: myogenesis is mediated (ACME
p=0.0002, ADE not significant) while the interferon response is not (ACME not
significant, ADE p=0.033) -- opposite conclusions that the mean had cancelled.
"""

from __future__ import annotations

import csv
import json
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
MEDIATION_R = ROOT / "src" / "tifzoret" / "workflow" / "scripts" / "08_causal" / "mediation.R"
POWER_PY = ROOT / "src" / "tifzoret" / "workflow" / "scripts" / "08_causal" / "power.py"
TEMPLATE = ROOT / "src" / "tifzoret" / "templates" / "minimal"

MEDIATOR = "SET_MEDIATOR"
OUTCOMES = ["SET_RISES_WITH_MEDIATOR", "SET_FALLS_AGAINST_IT", "SET_FLAT"]


def _has(package: str) -> bool:
    if shutil.which("Rscript") is None:
        return False
    probe = subprocess.run(
        ["Rscript", "--vanilla", "-e", f'cat(requireNamespace("{package}", quietly=TRUE))'],
        capture_output=True,
        text=True,
    )
    return probe.stdout.strip() == "TRUE"


def _fixture(tmp_path: Path, outcomes: list[str]) -> dict[str, Path]:
    """A six-sample two-group study whose outcome pathways disagree in direction:
    one tracks the mediator up, one moves against it, one is flat. Averaging them is
    what the composite did, and it is what loses the disagreement.

    The project configuration is the shipped minimal template with mediation settings
    added, because both readers validate: ``load_project`` against the full schema and
    ``read_project`` by resolving every configured input path."""
    shutil.copytree(TEMPLATE, tmp_path, dirs_exist_ok=True)
    samples = [f"s{i}" for i in range(1, 13)]
    treated = samples[6:]
    # The mediator spreads within each group, so treatment and mediator are not
    # collinear and the outcome model can tell them apart. One outcome tracks the
    # mediator, one moves against it, one ignores it.
    mediator = [0.2, 0.6, 1.0, 1.4, 1.8, 2.2, 1.4, 1.8, 2.2, 2.6, 3.0, 3.4]
    rows = {
        MEDIATOR: mediator,
        "SET_RISES_WITH_MEDIATOR": [value * 1.5 + 0.1 for value in mediator],
        "SET_FALLS_AGAINST_IT": [5.0 - value * 1.5 for value in mediator],
        "SET_FLAT": [0.5, 0.52, 0.48, 0.51, 0.49, 0.50, 0.53, 0.47, 0.50, 0.49, 0.51, 0.52],
    }
    scores = tmp_path / "mediation_scores.tsv"
    with scores.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["pathway", *samples])
        for pathway, values in rows.items():
            writer.writerow([pathway, *values])

    # Named apart from the template's own samples.tsv and contrasts.tsv: the config
    # declares those and load_project cross-checks them against counts.tsv, while the
    # stage takes these two on the command line.
    sample_table = tmp_path / "mediation_samples.tsv"
    with sample_table.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_id", "genotype"])
        for name in samples:
            writer.writerow([name, "ko" if name in treated else "control"])

    contrasts = tmp_path / "mediation_contrasts.tsv"
    with contrasts.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["contrast_id", "factor", "numerator", "denominator"])
        writer.writerow(["ko_vs_control", "genotype", "ko", "control"])

    config = tmp_path / "project.yaml"
    project = yaml.safe_load(config.read_text(encoding="utf-8"))
    project["analysis"]["random_seed"] = 7
    project["analysis"].setdefault("settings", {})["mediation"] = {
        "mediator_pathway": MEDIATOR,
        "outcome_pathways": outcomes,
        "simulations": 200,
        "minimum_recommended_samples": 2,
    }
    config.write_text(yaml.safe_dump(project, sort_keys=False), encoding="utf-8")
    return {"scores": scores, "samples": sample_table, "contrasts": contrasts, "config": config}


def _run_stage(tmp_path: Path, outcomes: list[str]) -> tuple[dict, list[dict], Path]:
    if shutil.which("Rscript") is None:
        pytest.skip("Rscript not available")
    paths = _fixture(tmp_path, outcomes)
    outdir = tmp_path / "out"
    result = subprocess.run(
        [
            "Rscript",
            "--vanilla",
            str(MEDIATION_R),
            "--project-config",
            str(paths["config"]),
            "--scores",
            str(paths["scores"]),
            "--samples",
            str(paths["samples"]),
            "--contrasts",
            str(paths["contrasts"]),
            "--contrast-id",
            "ko_vs_control",
            "--outdir",
            str(outdir),
        ],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        pytest.fail(result.stderr)
    summary = json.loads((outdir / "mediation_summary.json").read_text(encoding="utf-8"))
    with (outdir / "tables" / "mediation_results.tsv").open() as handle:
        table = list(csv.DictReader(handle, delimiter="\t"))
    return summary, table, outdir


def test_the_inputs_table_carries_each_pathway_and_no_composite(tmp_path):
    """The composite column is the bug made concrete: while it existed, every
    consumer of this table could average the pathways again without noticing."""
    _, _, outdir = _run_stage(tmp_path, OUTCOMES)
    with (outdir / "tables" / "mediation_inputs.tsv").open() as handle:
        columns = next(csv.reader(handle, delimiter="\t"))
    assert "outcome" not in columns, "the composite outcome column is back"
    assert "mediator" in columns and "treatment" in columns
    for pathway in [MEDIATOR, *OUTCOMES]:
        assert pathway in columns, f"{pathway} is not available to fit on its own"


@pytest.mark.skipif(not _has("mediation"), reason="the mediation package is not installed")
def test_every_outcome_pathway_gets_its_own_row(tmp_path):
    summary, table, _ = _run_stage(tmp_path, OUTCOMES)
    assert summary["status"] == "fit"
    assert summary["outcomes_fitted"] == len(OUTCOMES)
    assert [row["outcome_pathway"] for row in table] == OUTCOMES
    assert "outcome_pathways" not in summary, "the joined composite field is back"


@pytest.mark.skipif(not _has("mediation"), reason="the mediation package is not installed")
def test_each_pathway_gets_its_own_estimate(tmp_path):
    """Three pathways, three different indirect effects. Under the composite there was
    one number for all of them, so distinct estimates are the fix made observable --
    and the one tracking the mediator must not report the same effect as the one
    moving against it, which is precisely what their mean used to hide."""
    summary, _, _ = _run_stage(tmp_path, OUTCOMES)
    acme = {row["outcome_pathway"]: row["acme"] for row in summary["results"]}
    assert len(set(acme.values())) == len(OUTCOMES), f"estimates collapsed together: {acme}"
    assert acme["SET_RISES_WITH_MEDIATOR"] != acme["SET_FALLS_AGAINST_IT"]


@pytest.mark.skipif(not _has("mediation"), reason="the mediation package is not installed")
def test_an_estimate_does_not_depend_on_what_else_was_asked(tmp_path):
    """Seeding before every fit, so adding a pathway to the list leaves the rest
    byte-identical; otherwise a sixth question silently rewrites the first five."""
    alone, _, _ = _run_stage(tmp_path / "alone", ["SET_FALLS_AGAINST_IT"])
    together, _, _ = _run_stage(tmp_path / "together", OUTCOMES)
    beside_others = next(r for r in together["results"] if r["outcome_pathway"] == "SET_FALLS_AGAINST_IT")
    assert alone["results"][0] == beside_others


@pytest.mark.skipif(not _has("mediation"), reason="the mediation package is not installed")
def test_one_pathway_raises_no_multiplicity_caveat(tmp_path):
    single, _, _ = _run_stage(tmp_path, ["SET_FLAT"])
    assert not [w for w in single.get("warnings", []) if "each fitted as its own model" in w]
    several, _, _ = _run_stage(tmp_path / "several", OUTCOMES)
    assert [w for w in several["warnings"] if "not adjusted across them" in w]


def test_power_reports_every_outcome_pathway(tmp_path):
    """power.py read the composite column, so it had one outcome to report however
    many were configured. It now takes the pathways from the configuration."""
    paths = _fixture(tmp_path, OUTCOMES)
    inputs = tmp_path / "inputs.tsv"
    with inputs.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_id", "treatment", "mediator", *OUTCOMES])
        for index in range(6):
            treatment = 0 if index < 3 else 1
            writer.writerow([f"s{index + 1}", treatment, 0.1 + treatment, 0.2 + treatment, 1.2 - treatment, 0.5])
    outdir = tmp_path / "power"
    result = subprocess.run(
        [
            "python",
            str(POWER_PY),
            "--project-config",
            str(paths["config"]),
            "--inputs",
            str(inputs),
            "--outdir",
            str(outdir),
        ],
        capture_output=True,
        text=True,
        cwd=ROOT,
    )
    if result.returncode != 0:
        pytest.fail(result.stderr)
    with (outdir / "tables" / "mediation_power.tsv").open() as handle:
        table = list(csv.DictReader(handle, delimiter="\t"))
    assert [row["component"] for row in table] == ["mediator", *OUTCOMES]
    assert [row["role"] for row in table] == ["mediator", "outcome", "outcome", "outcome"]
