# Contributing to Tifzoret

Thanks for your interest. This covers how to set the engine up, how to run its
checks, and the conventions its tests enforce, so a change stays reproducible and
stays general.

## Reporting a problem or asking for help

Open an issue at [the repository's tracker](https://github.com/SecondBook5/Tifzoret/issues).
A report is most useful with the `project.yaml` that triggered it (with paths
redacted), the command you ran, and the contents of
`results/<project>/<analysis_set>/.cache/logs/` for the stage that failed.
[troubleshooting.md](docs/troubleshooting.md) covers the common failures first.

## Setup

```bash
python -m pip install -e '.[workflow,test]'
pytest -q
```

That is the whole development install. The `workflow` extra brings Snakemake, and
`test` brings pytest; `genetics` and `ui` are only needed when working on the
cohort genetics workflow or the study workspace. Running an actual study needs
either conda (per-rule environments, the default) or `--no-conda` against the
single environment in `environment.yaml`.

## Running the checks

```bash
ruff check src tests
ruff format --check src tests
pytest -q
tifzoret validate src/tifzoret/templates/minimal/project.yaml
tifzoret dry-run src/tifzoret/templates/minimal/project.yaml --no-conda
```

These are what CI runs, in the `contracts` job, and they need no data. CI also
parses every R script, builds a wheel, and runs three synthetic end-to-end
acceptance workflows under conda.

The packaging tests build a wheel and install it, which takes a few seconds; they
carry the `slow` marker and run by default. Deselect them with `-m "not slow"`.

## Conventions the tests enforce

**The engine names no study.** `tests/test_repository.py` scans `src/`, `docs/`,
`tests/` and the root metadata for the names of reference projects and fails if it
finds one. A study's cohort labels, factor vocabularies, paths and gene sets
belong in that study's own repository, or in an audit profile under
`~/.config/tifzoret/audit-profiles`, never in the engine. This is the constraint
most likely to catch a well-meant change; see
[architecture.md](docs/architecture.md#the-audit-profile).

**Every stage script carries the header.** Each R and Python file under
`workflow/scripts/` opens with `STAGE:`, `WHAT:`, `WHY:`, `HOW:`, `INPUTS:`,
`PRODUCES:`, `CALLED BY:` and `ENV:` in its first fifteen lines, so a reader can
place a file without reading its body. `WHY:` states the science, not the
mechanics. `tests/workflow/test_stage_headers.py` checks every field, and also
checks the number of stage files, which you update when you add one. Shared
helpers that are not stages are listed in that test's exclusions.

**Configuration has one owner.** A threshold, label or path spelled in two places
is a bug: one copy will be changed and the other will not. Anything a study varies
goes in `project.yaml` against the schema in `src/tifzoret/schemas/`, and anything
derived from a declared output is derived, not restated.

**Formatting is ruff's.** Line length 120, the rule set stated explicitly in
`pyproject.toml` so a newer ruff adds nothing unannounced.

## Adding a stage

1. Write the script under `workflow/scripts/<NN_phase>/`, with the full header.
2. Declare its rule in the matching `workflow/rules/*.smk`, with `log:` and `conda:`.
3. Add its conda environment under `workflow/envs/`, and a byte-exact lock under
   `workflow/envs/locks/`.
4. Raise the stage count in `tests/workflow/test_stage_headers.py`.
5. Add the script's suffix to `[tool.setuptools.package-data]` if it is a new kind,
   then run `pytest tests/test_packaging.py` to confirm the wheel ships it.
6. Record what it produces in [docs/engine-map.md](docs/engine-map.md).

## Adding a figure

Figures are constructors in a registry, not scripts that hardcode a panel. Add the
constructor, declare its PDF, PNG and displayed-data artifacts, and register it so
`tifzoret figures catalog` lists it. [figures.md](docs/figures.md) describes the
hypothesis, program and recipe layers it has to fit.

## Commits

One concern per commit, with a message saying what was wrong and how the change was
verified. Commits are authored solely by the contributor; no co-author trailers.

## Conduct

Participation is governed by [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md).

## Licence

Contributions are made under the [MIT Licence](LICENSE) that covers the project.
