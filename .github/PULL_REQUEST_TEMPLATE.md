## What this changes

<!-- What is different afterwards, and why. If it fixes an issue, link it. -->

## How it was checked

<!--
Paste what you ran and what it said. Verification is the point of this section:
"tests pass" without the output is not a check anyone else can rely on.
-->

```
```

- [ ] The five contract commands pass: `ruff check src tests`,
      `ruff format --check src tests`, `pytest -q`,
      `tifzoret validate src/tifzoret/templates/minimal/project.yaml`,
      `tifzoret dry-run src/tifzoret/templates/minimal/project.yaml --no-conda`.
- [ ] Any behaviour change has a test that fails without it. Say below how you
      confirmed the test is sensitive.

## Conventions

- [ ] No study name reaches the engine (`pytest tests/test_repository.py`).
      Cohort labels, factor vocabularies, paths and gene sets belong to a study.
- [ ] A new or changed stage script carries all eight header fields, and the
      stage count in `tests/workflow/test_stage_headers.py` matches.
- [ ] Nothing is spelled in two places: a threshold, label or path has one owner,
      and anything derivable from a declared output is derived.
- [ ] A new packaged asset ships in the wheel (`pytest tests/test_packaging.py`).
- [ ] One concern per commit, with the reasoning in the commit message rather
      than only in this description.
- [ ] `CHANGELOG.md` records anything that changes a result, an interface or an
      output path.

## Results this moves

<!--
If a number, figure or table changes, say which and by how much, and attach or
reference the before and after. A change that silently alters a published
result is the one failure this project most needs to avoid.
-->
