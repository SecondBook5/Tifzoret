# Tifzoret documentation

Tifzoret is a project-agnostic engine for publication-grade bulk RNA-seq
hypothesis analysis. A study is one configuration file that points the engine at
its inputs and declares its contrasts, hypotheses, and figure recipe; the engine
supplies the reusable analysis and rendering.

Start with the study-authoring guide, then reach for the reference docs as
needed.

| Document | Read it for |
|----------|-------------|
| [authoring-a-study.md](authoring-a-study.md) | **Start here** — how to write the config that defines a study and spin up a new paper repo. |
| [study-workspace.md](study-workspace.md) | Open the browser workspace, understand storage, and find the code responsible for each feature. |
| [engine-map.md](engine-map.md) | The ordered stage index — entry point through every analysis stage, organized by phase. |
| [walkthrough.md](walkthrough.md) | A single narrated trace of one run from `tifzoret run` to `manifest.json`. |
| [using-the-engine.md](using-the-engine.md) | Operator answers: how to configure inputs, skip/choose stages, resume runs, and find outputs. |
| [cli.md](cli.md) | Complete `tifzoret` command and flag reference — the usage "API". |
| [configuration.md](configuration.md) | Every configuration key, input boundary, profile, and the direction convention. |
| [architecture.md](architecture.md) | How the CLI, Snakemake workflow, and rendering stages fit together. |
| [methods.md](methods.md) | The statistical and analytical methods, written for a methods section. |
| [figures.md](figures.md) | The hypothesis-driven figure system: panel constructors, variants, recipes. |
| [migration.md](migration.md) | Moving an existing project onto the engine and verifying it reproduces prior results. |
| [rsem-boundary.md](rsem-boundary.md) | The `rsem` input kind: importing native gene-level RSEM results through tximport. |
| [normalized-program-observations.md](normalized-program-observations.md) | The observation-only boundary for labeled CPM or TPM matrices, and what it does not do. |
| [troubleshooting.md](troubleshooting.md) | Common failures and how to resolve them. |

For cohort genetics, start with the [operator commands](cli.md#cohort-genetics) or [follow the execution path in the code](architecture.md#following-a-genetics-run).
