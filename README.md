# Tifzoret

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
![Python](https://img.shields.io/badge/python-3.11%2B-blue.svg)
![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A58-039475.svg)
![Version](https://img.shields.io/badge/version-0.2.2-blue.svg)
![Reproducibility](https://img.shields.io/badge/conda%20envs-pinned%20locks-8A2BE2.svg)
[![CI](https://github.com/SecondBook5/Tifzoret/actions/workflows/ci.yml/badge.svg)](https://github.com/SecondBook5/Tifzoret/actions/workflows/ci.yml)
[![Container](https://github.com/SecondBook5/Tifzoret/actions/workflows/container.yml/badge.svg)](https://github.com/SecondBook5/Tifzoret/actions/workflows/container.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23852864.svg)](https://doi.org/10.5281/zenodo.23852864)

Tifzoret is a configuration-driven, end-to-end downstream bulk RNA-seq workflow. It accepts aligned BAMs, nf-core/rnaseq BAM outputs, ZIP/TAR archives containing BAMs, validated integer count matrices, or native gene-level RSEM estimates through tximport. FASTQ processing remains upstream in nf-core/rnaseq.

The stable v1 target is mouse. The analysis contracts are species-neutral, and the human provider implementation is already exercised at the schema boundary while parity fixtures are completed.

For the graphical interface, see the [study workspace guide](docs/study-workspace.md). It covers setup, exploration, figure export, storage, and the source code behind each view.

[Install and start](#install-and-start) · [Author a study](docs/authoring-a-study.md) · [CLI reference](docs/cli.md) · [Figures](docs/figures.md) · [What a run records](#what-a-run-records) · [Documentation](docs/README.md)

## Who this is for

Tifzoret serves two audiences from the same engine:

- **Running an analysis — no code required.** You describe an experiment, its
  contrasts, and its hypotheses in one configuration file and get a
  publication-grade report and figures back. Start with the
  **[study-authoring guide](docs/authoring-a-study.md)**.
- **Developing or extending the engine.** The package is a small Python CLI over
  a Snakemake workflow with per-rule conda environments. See
  [Repository layout](#repository-layout), the
  [CLI reference](docs/cli.md), and [architecture](docs/architecture.md).

## What it runs

`tifzoret run` executes ten phases in order. The [stage index](docs/engine-map.md)
lists every script behind them.

| Phase | What it produces |
| --- | --- |
| 01 Inputs | Canonical counting, GTF-first annotation, length-normalized TPM and FPKM, and a frozen gene-symbol map. Caches MSigDB, GO, KEGG, Reactome, STRING and DoRothEA gene sets, recording the release each was read from. |
| 02 QC | Study-wide quality control and exploratory ordination, optionally with surrogate variables, batch-corrected views and per-covariate variance decomposition. |
| 03 Differential expression | DESeq2 with selectable shrinkage (apeglm, ashr, normal, none) across pairwise, coefficient, factorial-interaction and likelihood-ratio omnibus contrasts, every effect an explicit numerator minus denominator, optionally confirmed with edgeR. |
| 04 Enrichment | fgsea, bidirectional over-representation across GO, KEGG and Reactome, GSVA and ssGSEA, and multi-track GSEA curves, optionally with pathway-topology impact and term-similarity clustering. |
| 05 Composition | Relative cell-state signature scores, optionally with signature-matrix or packaged-preset NNLS cell fractions. |
| 06 Regulators | Transcription-factor activity and gene regulatory networks, with radial figures. |
| 07 Networks | STRING protein-protein interaction networks, functional enrichment and community structure, optionally with co-expression modules, their Ollivier-Ricci curvature and multi-layer triangulation. |
| 08 Causal | Causal mediation analysis and the sample size it would need. |
| 09 Synthesis | Hypothesis evaluation against the configured evidence, optionally with cross-contrast direction consensus. |
| 10 Figures | Publication panels, multi-panel assembly to vector PDF and raster PNG, a navigable offline HTML report, and a checksummed release manifest with numerical run verification. |

### What a profile includes

`analysis.profile` decides which of those phases run. A module in a profile runs
without being asked for; everything else is off until it is named in
`analysis.modules`.

| Profile | Modules |
| --- | --- |
| `standard` | qc, de, pathways, ontology, report |
| `publication` | the above, plus composition, regulators, networks, hypotheses, publication |
| `full` | the above, plus sva, wgcna, mediation, multilayer |

Nine modules belong to no profile and run only when toggled on explicitly:
`batch` and `variance_partition` (phase 02), `de_confirm` and `factorial`
(phase 03), `spia` and `enrichment_map` (phase 04), `deconvolution` (phase 05),
`curvature` (phase 07), and `consensus` (phase 09). So a `full` run is not every
analysis this engine can do, and a result absent from one is distinguishable
from one that was never asked for: `manifest.json` records the modules that ran.

Two capabilities are separate commands rather than phases, because they answer
questions about more than one run or start from different data. `tifzoret
collection` meta-analyses several studies together. `tifzoret genetics` uses
aligned sequencing data to evaluate genetic background, contrast safety and
allele-specific evidence; it is also reachable from the
[study workspace](docs/study-workspace.md#start-a-genetics-audit-from-core-bams)
as a background audit from core BAMs, and documented in the
[genetics command reference](docs/cli.md#cohort-genetics).

Cell-state results are relative signature/composition scores, not estimated cell fractions. Regulatory, co-expression, and STRING association edges remain explicitly distinguished.

## How it works

The CLI compiles `project.yaml` into a Snakemake DAG: any of five input kinds is
normalized to one canonical count boundary, study-scoped QC runs once, and every
declared contrast fans out through the analysis modules its profile enables
before the results converge on figure assembly, an HTML report, and a checksummed
manifest. Nodes below are the workflow rules — per-contrast names drop their shared
`contrast_` prefix — colored by the profile that turns them on.

<p align="center">
  <img src="docs/dag.svg" alt="Tifzoret pipeline: the workflow rules grouped into five phases — input boundary, study scope, per-contrast analysis, advanced modules, and figure assembly plus provenance — with each node colored by the profile that first enables it." width="100%">
</p>

<sub>Regenerate with `python docs/render_dag.py` (needs Graphviz `dot`). The picture is a curated view; a drift guard in that script aborts the render unless every workflow rule is accounted for by a node.</sub>

Each node's colour is the profile that first turns it on, and each profile is a
superset of the one before. [What a profile includes](#what-a-profile-includes)
lists the modules.

| Colour | Turned on by |
| --- | --- |
| Grey | Input, resource and provenance rules, which run under every profile |
| Blue | `standard` |
| Green | `publication` |
| Amber | `full` |

A dashed node is a rule that waits on data or a flag rather than on a profile:
`study_batch`, `contrast_de_confirm`, `contrast_omnibus`, `contrast_spia` and
deconvolution run only when their trigger is present, so a profile that includes
them can still produce nothing from them.

Full stage-by-stage detail is in [architecture.md](docs/architecture.md); the
ordered stage index, with the scientific motivation for every stage, is in
[engine-map.md](docs/engine-map.md).

## Install and start

**Requirements.** Python 3.11+ and [conda or mamba](https://github.com/conda-forge/miniforge).
The Python package itself is small; the scientific stack it runs — R/Bioconductor
(DESeq2, fgsea, GSVA, …), `subread`/`featureCounts`, and the rest — is provisioned
automatically through per-rule conda environments. The default `--use-conda` path
re-solves the pinned env YAMLs (deterministic to the pin, not byte-exact); the
`envs/locks/*.lock.txt` files are the manual byte-exact reproduction record. Pass
`--no-conda` only if you have already provisioned an equivalent environment
yourself (see [`environment.yaml`](environment.yaml)). The pip-installed package
and `--no-conda` mode are cross-platform; the conda locks and container are linux-64.

To reproduce a published analysis, clone the release it names. To develop
against the engine, clone the default branch instead.

```bash
git clone --branch v0.2.2 --depth 1 https://github.com/SecondBook5/Tifzoret.git tifzoret-v0.2.2
cd tifzoret-v0.2.2
python -m pip install -e '.[workflow]'
tifzoret init my-study --input counts
tifzoret validate my-study/project.yaml
tifzoret prepare my-study/project.yaml --cores 4
tifzoret dry-run my-study/project.yaml
tifzoret run my-study/project.yaml --cores 4
tifzoret report my-study/project.yaml
tifzoret figures init my-study/project.yaml
tifzoret figures build my-study/project.yaml --cores 4
tifzoret figures gallery my-study/project.yaml
```

`tifzoret init --input` offers seven scaffolds. Five name an input kind: `counts`,
`rsem`, `bam`, `nfcore-rnaseq` and `archive`. Two start from a design instead and
come with the files that design needs: `publication` carries hypotheses, panels, a
figure recipe, cell-state signatures and regulon edges, and `factorial` carries a
two-factor samples table and contrasts.

The `counts`, `rsem`, `publication` and `factorial` scaffolds validate as
created, because they ship small example data. The `bam`, `nfcore-rnaseq` and
`archive` scaffolds cannot: they describe data only you have, so `validate`
stops and names the environment variable to point at it, `BULK_RNA_GTF` or
`BULK_RNA_ARCHIVE`.
See [the RSEM boundary](docs/rsem-boundary.md) for preserved effective lengths,
import filters, runtime requirements, and optional-module restrictions.
The [CLI reference](docs/cli.md) documents every command and flag.

## Project contract

A study is a small directory that points the engine at its data and choices:

```text
my-study/
├── project.yaml
├── samples.tsv
├── contrasts.tsv
├── hypotheses.yaml          # publication/full profiles
├── hypothesis_panels.yaml   # publication/full profiles
└── figure_recipe.yaml       # publication/full profiles
```

The three publication companion files carry the hypothesis claims, the gene/pathway panels, and the figure recipe. Each may instead be **inlined into `project.yaml`** — as a mapping under `hypotheses.claims`, `hypotheses.panels`, and `publication.recipe` — so an entire study is one self-contained file. This single-file form is what an authoring UI generates and edits; the engine accepts either form interchangeably.

Positive effects always mean `numerator - denominator`. No rule infers direction from group names or sample order.

`analysis.profile` and `analysis.modules` decide which phases run; see
[what a profile includes](#what-a-profile-includes). Small-sample advanced
analyses continue when enabled, and the warning goes into the summaries, the
report and the release manifest rather than only the log.

## Repository layout

For developers extending the engine:

```text
tifzoret/
├── src/tifzoret/            # Python package
│   ├── cli.py               # `tifzoret` command entrypoint
│   ├── config/              # project.yaml load + schema validation (package)
│   ├── figures/             # figure-constructor registry and catalog (package)
│   ├── collection.py        # cross-project collection / meta-analysis
│   ├── verification.py      # `tifzoret verify` golden-reference comparison
│   ├── schemas/             # JSON/YAML schemas for project.yaml + companions
│   ├── templates/           # `tifzoret init` scaffolds (counts/bam/nfcore/archive)
│   ├── data/                # packaged reference data (deconvolution presets + provenance)
│   └── workflow/            # the Snakemake engine
│       ├── Snakefile
│       ├── rules/*.smk      # rule groups: core, providers, modules, advanced, publication, report
│       ├── envs/            # per-rule conda envs + byte-exact locks/
│       └── scripts/         # R and Python analysis + render stages
├── tests/                   # pytest suite + fixtures
├── docs/                    # authoring guide + reference docs
├── environment.yaml         # single-env (`--no-conda`) convenience install
├── pyproject.toml           # package metadata, dependencies, entrypoint
├── Dockerfile / Apptainer.def
└── CITATION.cff · LICENSE · CHANGELOG.md
```

The engine carries no study-specific biology. Each study lives in its own thin
consumer repository and points at the engine through the neutral configuration
contract; see [architecture](docs/architecture.md).

## Commands

Twelve commands, in roughly the order a study uses them. Flag-level detail is in
the [CLI reference](docs/cli.md).

| Command | What it does |
| --- | --- |
| `init` | Create a project scaffold, from an input kind or a ready-made design |
| `validate` | Validate a project and all tabular inputs |
| `migrate-config` | Convert a version 1 project configuration to version 2 |
| `prepare` | Validate and materialize canonical inputs only, stopping there |
| `dry-run` | Print the dependency graph and planned commands without executing |
| `run` | Execute the full analysis workflow |
| `report` | Build the navigable HTML report |
| `figures` | `init`, `catalog`, `build` and `gallery` for hypothesis-driven publication figures |
| `assemble` | Read `figure_recipe.yaml` and write a vector multi-panel PDF, a review PNG and placement metadata |
| `verify` | Compare a project result with a reference run, using declared tolerances |
| `collection` | `validate` or `run` a multi-study collection |
| `genetics` | Cohort genetics, haplotype and contrast-safety workflow |

Every command that runs the workflow takes `--cores` for one machine or
`--profile` for a scheduler, the Snakemake compute-environment profile holding
the executor, job limit and default resources. See
[Run on a cluster](docs/using-the-engine.md#how-do-i-run-part-of-the-workflow-or-resume-from-a-checkpoint).

```bash
tifzoret verify my-study/project.yaml --reference /path/to/golden/results --scope counts
tifzoret verify my-study/project.yaml --reference /path/to/golden/results
```

Legacy migration mode recognizes the established featureCounts and DESeq2
cache layout. It requires exact counts, uses field-specific DE tolerances,
requires identical threshold/direction decisions, and validates PDF/PNG pairs.

## Output contract

```text
results/<project>/<analysis_set>/
├── REPORT.html
├── manifest.json
├── figures/                         # promoted review-facing figures + metadata
├── tables/                          # promoted review-facing displayed data
├── inputs/
├── qc/
├── contrasts/<contrast_id>/analyses/
│   ├── de/
│   ├── pathways/
│   ├── ontology/
│   ├── composition/
│   ├── regulators/
│   ├── networks/
│   ├── hypotheses/
│   ├── publication/
│   └── advanced/
├── publication/<figure_set>/assembled/
└── .cache/{logs,resources}/
```

Every rendered constructor declares PDF, PNG, and displayed-data artifacts.

### What a run records

`manifest.json` is the answer to "what produced this", written once per analysis
set. Checking a result against it needs nothing from this repository: read the
JSON, recompute the checksums of the paths it names, and compare.

| Field | What it holds |
| --- | --- |
| `schema_version` | the manifest format, so a reader can tell which fields to expect |
| `project`, `analysis_set`, `profile`, `strict` | which study ran, which set of it, under which profile, and whether strict mode was on |
| `repository` | the engine commit the run used, and whether that checkout was edited. A commit identifies the code only when `dirty` is false |
| `configuration` | the study configuration as the engine normalized it, which is what ran rather than what was written |
| `inputs` | every input file, with its size and SHA-256 |
| `results` | every result file, with its size and SHA-256 |
| `contrasts`, `contrast_semantics` | each contrast's factor, numerator and denominator, and the arithmetic every signed effect uses |
| `modules` | the analysis modules that ran, so an absent result is distinguishable from one that was never asked for |
| `resource_snapshots` | each external resource a provider stage consulted, with the database release and address it was read from |
| `species`, `reference` | the species provider and taxonomy id, and the genome build and annotation release |
| `tools` | the resolved versions of R, Python, Snakemake, featureCounts and samtools |
| `random_seeds` | the seeds the run used, globally and per stage |
| `environment`, `platform` | the conda prefix or container, and the operating system and libc the run executed on |
| `warnings` | every warning the run raised, with its source and severity, rather than only in the log |
| `generated_utc` | when the manifest was written |

## Documentation

| Document | Read it for |
|----------|-------------|
| [authoring-a-study.md](docs/authoring-a-study.md) | **Start here (no code required)** — describe a study in one file and get a report back. |
| [walkthrough.md](docs/walkthrough.md) | Narrated trace of one complete run, showing how the DAG executes from entry to completion. |
| [using-the-engine.md](docs/using-the-engine.md) | Practical operator guide — configuring inputs, choosing modules, resuming runs, output locations. |
| [cli.md](docs/cli.md) | Complete `tifzoret` command and flag reference — the usage "API". |
| [configuration.md](docs/configuration.md) | Every configuration key, input boundary, profile, and the direction convention. |
| [figures.md](docs/figures.md) | The hypothesis-driven figure system: panel constructors, variants, recipes. |
| [methods.md](docs/methods.md) | The statistical and analytical methods, written for a methods section. |
| [architecture.md](docs/architecture.md) | How the CLI, Snakemake workflow, and rendering stages fit together. |
| [migration.md](docs/migration.md) | Moving an existing project onto the engine and verifying prior results. |
| [troubleshooting.md](docs/troubleshooting.md) | Common failures and how to resolve them. |

## Contributing and support

Problems and questions go to [the issue tracker](https://github.com/SecondBook5/Tifzoret/issues);
[troubleshooting.md](docs/troubleshooting.md) covers the common failures first.
[CONTRIBUTING.md](CONTRIBUTING.md) covers the development install, the checks CI
runs, and the conventions the tests enforce. Participation is governed by the
[code of conduct](CODE_OF_CONDUCT.md).

## Citation

If you use Tifzoret, please cite the release you used. Each release is archived at Zenodo:

- all versions, always resolving to the latest: [10.5281/zenodo.23852864](https://doi.org/10.5281/zenodo.23852864)
- v0.1.1: [10.5281/zenodo.23852865](https://doi.org/10.5281/zenodo.23852865)

Zenodo mints a per-version DOI when a release is published, so each release's
own DOI is added here once it exists. Until then the all-versions DOI above resolves to
it. Cite the release you ran, and record the commit as well: `manifest.json`
carries it for every run.

The same information is in [`CITATION.cff`](CITATION.cff), which GitHub renders as a "Cite this repository" action.

## License

Tifzoret is released under the [MIT License](LICENSE). © 2026 AJ Book.
