# Changelog

## 0.3.0 (2026-12-26)

### Mediation fits one model per outcome pathway

`analysis.settings.mediation.outcome_pathways` is a list in the schema, and the
stage averaged every entry of it into one composite outcome with `rowMeans` and
fitted a single model. A configuration naming six pathways looked like six
questions and got one answer about their mean. Because a mean cancels pathways
moving in opposite directions, the cancellation was itself reported as a result:
on a real ten-sample study the composite returned an indirect effect of +0.354
against a direct effect of -0.630, so a proportion mediated of -1.19 -- not a
quantity anyone can report, and the stage emitted it with a warning rather than
a refusal.

Each pathway is now fitted on its own. On that same study the six separate fits
disagree in exactly the way the mean had hidden: myogenesis is mediated (indirect
p=0.0002, direct effect not significant, proportion mediated 0.73) while the
interferon-alpha response is not (indirect p=0.67, direct effect p=0.033). Those
are opposite conclusions, and averaging them produced neither.

- Both models are refitted per pathway and the seed is set before every fit, so
  adding a pathway to the list leaves the others byte-identical. Seeding once and
  looping makes a pathway's estimate depend on its position; that is now a test.
- P values are per pathway and are not adjusted across them, because the pathways
  are pre-specified rather than screened. The run records how many were fitted and
  says that declaring the primary test is the study's call.

### Breaking: mediation output shape

- `mediation_summary.json` carries `outcomes_fitted` and a `results` list with one
  entry per pathway, in place of the flat per-effect fields. The `outcome_pathways`
  field, which joined the names with semicolons, is gone.
- `mediation_results.tsv` has one row per pathway and an `outcome_pathway` column.
- `mediation_inputs.tsv` no longer carries the composite `outcome` column; the
  per-pathway score columns were always there.
- `mediation_power.tsv` reports the mediator and every outcome pathway, with a
  `role` column, where it used to report the mediator and the composite.
- `power.py` requires `--project-config`, which the rule now passes, because the
  pathway names come from the configuration rather than from a composite column.

## 0.2.3 (2026-12-26)

Documentation only; no engine behaviour changed.

### Strict mode described by what it blocks

- The schema comment and `docs/configuration.md` both said a strict run "fails at
  the terminal manifest step if any stage recorded a warning". It fails only on a
  degradation-severity warning; standing scientific caveats are recorded and never
  block, because failing on them would make strict mode unusable on a real study.
- The wrong description had a cost. A study whose clean run emits seven caveats
  reads that sentence and concludes the gate would fail the run, so the setting
  that exists to protect a publication build stays off.

### The shrinkage convergence check was undocumented

- The engine tests every FDR-significant gene for a shrunken effect lying outside
  the unshrunk 95% interval, writes `shrinkage_outside_ci` in `de_results.tsv` and
  reports the count as a caveat. `docs/methods.md` explained none of it, so a
  reader met the column and the warning with nothing to interpret them by.
- Now records what the failure means, that only FDR-significant genes are judged,
  and which results it reaches: significance comes from the unshrunk Wald test and
  over-representation foregrounds from `log2_fold_change_raw`, so what moves is the
  displayed effect alone.

## 0.2.2 (2026-12-25)

Documentation only; no engine behaviour changed.

### A stage that was never listed

- `01_inputs/import_rsem.R` ran whenever a study entered as RSEM and appeared
  nowhere in `docs/engine-map.md`. A reader auditing the engine works from that
  index, so a stage missing from it is a stage they do not know ran. It is
  listed, and `test_stage_index_lists_every_workflow_script` now fails with the
  names of any stages the index omits.
- Three places disagreed about how many stages there are, each counted by hand
  at a different time: the index said 36, the README said 35 scripts, and 42 sit
  in the phase directories. Neither document carries a count now, because the
  count was the part that kept going stale.

### Easier to read

- "How it works" carried a third description of what each profile contains, and
  it already disagreed with the others. It points at the one table.
- The diagram's colour legend is a table naming each colour and the profile it
  marks, matching the palette `render_dag.py` defines, rather than four emoji
  squares that say nothing to a screen reader.
- The dashed nodes are described for what they are: rules waiting on data or a
  flag rather than on a profile, so a profile that includes them can still
  produce nothing from them.

## 0.2.1 (2026-12-25)

Documentation only. No analytical code changed.

### Fixed

- **"What it runs" called four profile modules optional.** SVA, WGCNA, mediation
  and multilayer belong to the `full` profile and run without being asked for;
  nine other modules belong to no profile and run only when named in
  `analysis.modules`. The old wording put them in one bucket and omitted
  `factorial` entirely. Both lists are now checked against `PROFILE_MODULES` and
  `OPT_IN_MODULES`. A `full` run is not every analysis this engine can do, which
  matters before an absent result is read as a negative one.
- **Profiles were listed twice**, in "What it runs" and in the project contract,
  already with different wording. The contract points at the one table, and
  `docs/configuration.md` links to it rather than repeating it.
- **The commands list named eleven of twelve and explained three.** It is a table
  of all twelve with each one's purpose, from the CLI's own help text; the
  missing one was `genetics`.
- **The scaffold line claimed five input kinds.** `tifzoret init --input` offers
  seven: five input kinds plus `publication` and `factorial`, which start from a
  design. All seven were run; four validate as created and three stop with the
  environment variable to set, which the README now states.
- **The first procedure a new operator reads was nine sentences in one
  paragraph.** Receiving a core delivery is four numbered steps, and the
  sentence about opening a finished receipt no longer appears twice.

### Changed

- "What it runs" is organized around the engine's own ten phases, in the order
  `tifzoret run` executes them, so the README and the stage index agree.
- The README gains a navigation line, and `manifest.json`'s twenty-one fields
  are documented and verified against a real manifest.

## 0.2.0 (2026-12-24)

### Results that move

These change numbers or figures produced by earlier versions. A study whose
results came from 0.1.1 should be re-run before any of them is quoted.

- **STRING enrichment, and the release it came from.** Queries went to
  `https://string-db.org/api/tsv`, which always serves whatever STRING is
  current, and the receipt took its release from an `X-STRING-Version` header
  that STRING does not send on its data endpoints. Every receipt ever written
  therefore recorded the placeholder the lookup fell back to, which reads as
  though a release had been reported. Two runs of one study months apart were
  indistinguishable in the record while their enrichment differed, because STRING
  had moved between them: re-running this project's bulk study against STRING
  12.5 reproduced every other result byte for byte and changed the STRING
  enrichment tables, the three STRING figures and the GRN summary. The provider
  now asks the version endpoint, queries the address that serves only that
  release, keys the cache by it, and records it. A plain re-run reads the release
  its results were built with; `refresh` is what moves it, and an offline run
  needs that release cached like any other snapshot. **Any STRING result produced
  before this should be regenerated, and its release recorded, before it is
  quoted.**
- **Deconvolution fills.** A signature with more than eight cell types wrapped
  round the Okabe-Ito palette with a plain modulo, so the ninth, tenth and
  eleventh cell types were drawn in exactly the colours of the first three, in
  both the stack and the legend. Each further cycle now darkens and desaturates
  the base hues a step; the first eight keep their exact Okabe-Ito colours.
- **Mediation with more than one outcome pathway.**
  `analysis.settings.mediation.outcome_pathways` averages every listed pathway
  into one composite outcome and fits one model, but the results table recycled
  that model's scalars against the pathway vector, so a six-pathway config
  produced six rows with identical ACME, ADE, total effect and p values. It now
  carries one row with the pathways joined, and a run listing more than one
  records a warning that they were averaged and that opposing directions cancel.
- **Mitochondrial fraction.** Zero meant either genuinely clean RNA or that the
  mitochondrial genome was never counted, which happens with a reference built
  without the MT contig. The counts cannot tell these apart, so the fraction is
  now NA when nothing was counted and travels through the table, figure and
  summary as not measured; the QC figure drops a metric that is NA throughout
  rather than drawing a facet of zeros, and the summary records
  `mitochondrial_measured`.
- **WGCNA module membership.** kME was the maximum absolute signed correlation
  across every module, so a gene's reported membership could come from a module
  it was not assigned to. It now indexes the gene's own module, which is what
  the hub ranking and membership table are meant to report. Module-trait p
  values were computed against the full sample count even where eigengenes or
  the trait were missing; they are now NA unless more than two paired finite
  values back them, the table records that n, a BH-adjusted column accompanies
  the raw values, and the eigengenes are exported so the correlation can be
  recomputed from published outputs.
- **Identifier columns.** The count and annotation readers let readr guess
  column types, so a `gene_id` whose leading values looked numeric was parsed as
  a number, silently changing the identifiers everything joins on. `gene_id` and
  `gene_symbol` are now declared as character.

### Added

- **`tifzoret genetics`**, a second workflow behind the same executable, with
  its own config schema, sample-sheet reader, preflight and Snakefile, for
  genetic background, contrast safety and allele-specific evidence from aligned
  data. Install with the `genetics` extra; `main` reports that extra rather than
  raising an import error when its runtime is absent.
- **A browser study workspace** over a finished run: study setup, result
  exploration, pathway and expression figure export, background job tracking and
  BAM genetics audits. It re-renders panels through the same scripts the pathway
  stage uses, so an exported figure matches the batch one without refitting.
  Optional, behind the `ui` extra; the engine runs without it.
- **Audit profiles.** A study names its own repository, evidence paths, factor
  mapping and config variables in a profile read from `TIFZORET_AUDIT_PROFILES`
  or `~/.config/tifzoret/audit-profiles`. The engine ships none. Every
  configured profile becomes a preset in the factorial form carrying its own
  organism, pathway collections and genome build, so a preset no longer assumes
  mouse.
- **`--profile` on every command that runs the workflow**, so a study can be
  submitted to a scheduler through the CLI instead of only with `--cores` on one
  machine. It takes a Snakemake compute-environment profile holding the executor,
  job limit and default resources; Snakemake also reads `SNAKEMAKE_PROFILE`, which
  already worked but was undocumented. With a profile the CLI no longer forces
  `--cores`, which would otherwise override what the profile says about local
  execution. One rule declares `threads` and none declares `mem_mb`, so the guide
  explains why `default-resources` is not optional on a cluster and how to raise a
  single stage with `set-resources`.
- `CONTRIBUTING.md` and `CODE_OF_CONDUCT.md`, issue forms that require the log
  and `project.yaml`, and a pull request template listing the contract commands.

### Changed

- **The contrast-safety audit module is now `contrast_audit.py`.** It was named
  after one study's gene, and it had hardcoded that study's absolute repository
  path, evidence and sample-sheet paths and factor vocabularies;
  `genetics_jobs.py` defaulted to the same directory and `web/setup.py` carried a
  second absolute path and a preset keyed on that study's name. None of it
  existed on another installation. A study now records the profile it was
  attached with, and the recompute job and evidence routes read that profile. An
  import of the old module name must become `tifzoret.contrast_audit`.
- The project-agnostic scan covers `.github/` and the container definitions as
  well as `src/`, `docs/`, `tests/` and the root metadata.
- The packaging test asserts sixteen classes of shipped asset, installs the
  wheel and resolves its resources, and builds from a pristine export of the
  tracked tree so a stale `build/` cannot make it pass.
- GSEA curve and pathway heatmap styling moved out of `pathways.R`; publication
  panels merge through `merge_transformed_page`.

### Fixed

- `rule study_factorial` declares `interaction_profile.png` in every case, but a
  project without `analysis.settings.factorial.factors` built the placeholder and
  never saved it, so the job failed on a missing output. The placeholder is now
  written on that path. Its subtitles no longer assert that parallel lines mean
  no interaction, since the interaction test is the estimand's job.
- The publication heatmap z-score legend rendered as `a^'2.0`: a U+2212 minus
  read as Latin-1 and re-encoded. Now an ASCII hyphen-minus, which survives any
  device and locale.
- Mojibake in the factorial stage's header and figure subtitles.
- Scaffold copying skips `.snakemake`, which otherwise followed a template tree
  into a new project.

## 0.1.1

- Continuous integration: ruff is pinned (`ruff==0.8.6`) and its rule set stated in `pyproject.toml`, so a newer ruff cannot fail the build unannounced; the RSEM tests that run `tximport` through `Rscript` skip when R is absent; the container build gives the unprivileged user the working directory that `micromamba` writes to; the container smoke test runs in a non-login shell so the activated environment stays on `PATH`; the weekly live-provider job points at the test file's current path.
- Code style: `src/` and `tests/` are `ruff check` clean and `ruff format` formatted, configured in `pyproject.toml` (line length 120) and enforced in CI. One-line `a; b` statements were split onto separate lines (verified by comparing the parsed syntax tree before and after), unused imports and variables were removed, and two lambda assignments became functions; behaviour is unchanged.
- `analysis.settings.de.shrinkage` and the new `analysis.settings.de.filter` now reach the families desugared from `contrasts.tsv`; since the `de.R` retirement nothing read `shrinkage`, and `normal` was accepted by the schema but rejected by the compiler.
- An estimand that is already a single coefficient of the canonical fit is shrunk in place. Re-deriving it through a releveled refit failed the identity assertion on real data (genes with zero counts in a group have no unique MLE), which silently replaced apeglm with ashr for the whole table.
- DE summaries and `de_results.tsv` record FDR-significant genes whose displayed (shrunken) effect lies outside their unshrunk 95% interval (`shrinkage_outside_ci`), the signature of an apeglm optimiser failure on zero-count genes, and surface the count as a caveat.
- The study-wide QC variance-stabilising transform sees only genes with at least 10 reads in total (31,845 of 56,748 genes in a GRCm39 matrix were constant or near-empty), through `blind_vst`, which uses DESeq2's `vst()` when it has 1,000 informative genes and `varianceStabilizingTransformation()` otherwise. PCA variance, sample distance, composition scores and pathway scores change; library metrics do not.
- A curated GSVA panel (`figures.pathways.gsva_sets`) scores and tests every measured set of the collection it was curated from, so the adjusted P values are over the collection and the listed sets only choose what is drawn. A listed set that is not measured is an error.
- The GO over-representation plot derives its colour and size scales from the displayed terms; fixed limits silently removed terms with -log10(FDR) below 4 or more than 80 genes.
- A static source panel addressed with `..` out of the results root now resolves lexically, so a fresh clone no longer fails at DAG build because the results directory does not exist yet.
- Documentation no longer describes `gene_filter_threshold`, which never existed, and states the real change of filter default.

## 0.1.0 - unreleased mouse v1

- Pathways and ontology now run for every estimand, not only pairwise rows: the GSVA differential reuses the family's fitted design and the DE job's contrast vector (`estimand_score_contrast`), so interactions, main effects and weighted composites get pathway and ontology results.
- `condition_palette` falls back to a colour-blind-safe palette (with a warning) for levels the configured palette does not name, instead of returning `NA` colours.
- `validate` now fails early, in about a second, when BAMs and the GTF use different chromosome names (a `chr` prefix mismatch), instead of after hours of counting.
- The raw featureCounts result is cached per run (keyed on BAMs, GTF, counting settings, tool version), so editing non-counting config no longer recounts the BAMs; `TIFZORET_RECOUNT=1` forces a recount.
- Estimand DE figures no longer show a dangling "versus" or "−", and the volcano legend no longer overflows the panel.
- GSVA heatmaps show GO term names instead of GO ids; ontology figures draw every term and no longer overlap their labels; `ontology_domain_displayed.tsv` no longer splits rows on embedded line breaks.
- The report shows the per-analysis figures when no publication recipe is configured.
- Claims and figure recipes may reference estimands declared in `analysis.families` (families are compiled before claim validation).

- Configuration v2, profiles, four input adapters, canonical contracts, and migration command.
- QC, DE, enrichment, ontology, composition, regulators, STRING/GRN, hypotheses, publication, and systems modules.
- Report, vector assembly, collection meta-analysis, verification, provider caching, and provenance manifests.
- DE shrinkage is selectable (`apeglm`/`ashr`/`normal`/`none`); likelihood-ratio `omnibus` contrasts test multi-level factors; an optional edgeR quasi-likelihood fit confirms pairwise contrasts.
- Length-normalized TPM/FPKM abundance and per-gene exon lengths are emitted on every counting boundary.
- Opt-in modules (no profile, `analysis.modules` only): `batch` (limma batch-corrected PCA/distance), `deconvolution` (signature-matrix NNLS cell fractions), `curvature` (Ollivier-Ricci curvature of the WGCNA co-expression graph), `consensus` (cross-contrast significance/sign concordance with an UpSet intersection plot and signed heatmap), `spia` (SPIA/graphite pathway-topology impact over KEGG, with a graceful skip when the topology database is unavailable), `variance_partition` (per-covariate expression-variance decomposition), and `enrichment_map` (Jaccard gene-overlap network of enriched terms with greedy-modularity communities).
- Enrichment breadth: the `go` provider resolves configurable GO domains (`BP` by default; opt-in `CC`/`MF`) and a `reactome` provider adds MSigDB CP:REACTOME pathways; the bespoke GO-BP outputs are unchanged when the extra domains stay off. fgsea leading-edge genes are exported per pathway.
- `deconvolution` accepts `resources.deconvolution_preset`, a curated marker-panel reference matrix shipped with the package (documented as a relative screen), as an alternative to a supplied signature.
- The single-env `environment.yaml` (`--no-conda` path) is now a complete superset of the per-rule envs — it gained `scipy` and every R package the optional modules need (`viper`, `ComplexHeatmap`, `circlize`, `dendextend`, `igraph`, `ggforce`, `colorspace`, `ashr`, `edgeR`, `nnls`, `variancePartition`, `matrixStats`, `SPIA`, `graphite`) so a full-feature run under `--no-conda` no longer fails on a missing dependency; a test guards the superset invariant.
- Release hardening: the pinned conda lockfiles (`workflow/envs/locks/*.lock.txt`) now ship in the built wheel as well as the sdist, so a `pip install` of the package can reconstruct the exact solved environments. The project-agnostic guard was widened to catch every planned reference-study fingerprint across the whole packaged root (not just the workflow directory), and orphaned relocated bytecode was removed. Execution coverage was added for the pure-Python opt-in modules (`consensus`, `enrichment_map`, `curvature` — the last gated on `scipy`) and for the `coefficient`/`omnibus` contrast validators, DE `shrinkage` prior rejection, and bounded opt-in GO domains.

