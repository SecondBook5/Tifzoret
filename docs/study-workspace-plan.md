# Tifzoret study workspace implementation plan

Proposed architecture and release criteria. The first deployment target is a single lab workstation running the existing engine, with a local browser interface.

The [study usability review](study-usability-review.md) compares eight tools and describes the next screen to test with the PTEN deliveries and their contrast-specific audit findings.

## Product boundary and first release

The scientist starts a new study from processed sequencing-core outputs and sample metadata. Accept engine-supported integer gene counts, aligned genomic BAMs, supported nf-core/rnaseq BAM deliveries, BAM archives, and native gene-level RSEM estimates as their UI adapters are validated. Import accompanying upstream QC when available. Raw FASTQ processing is outside the product scope.

The completed-run explorer is an engineering milestone. The first scientist-facing release must also support creating, validating, running, reviewing, and exporting a new mouse study entirely in the UI, initially through a validated counts route.

## 1. Open a completed mouse study

- Add an optional web package and a proposed `tifzoret browse <project>` command. Keep workflow dependencies out of the browser. Start with a Python API and a TypeScript/React client.
- Introduce a versioned result reader. Resolve the project and manifest, then adapt canonical sample metadata, QC, contrast results, normalized expression, and pathway tables into typed records. Version the reader independently of the UI. For older runs, report absent artifacts per capability and preserve access to supported views.
- Build study overview, sample QC, contrast explorer, and saved panels. The first vertical slice is contrast → volcano → gene → labeled biological replicates → saved panel → export. The next is pathway → leading edge → gene. Persist shareable view state using run, contrast, stable gene or pathway ID, and display settings. A symbol search may match multiple genes.
- Route publication exports through the figure registry and recipe machinery. Verify the interactive selection, transforms, direction, and sample membership against the displayed-data TSV.
- Acceptance: open an existing mouse run without recomputation, reproduce a known panel, and trace every displayed point back to its sample and data column. Test missing optional stages, duplicate symbols, filtered genes, paired samples, and omnibus results without a signed effect.

## 2. Make browsing responsive and reproducible

- Use a rebuildable local index keyed by manifest digest and reader version. Benchmark direct table access against indexed columnar queries on representative runs. Start with SQLite for study metadata and saved views. Add Parquet/DuckDB for large result tables where benchmarks justify it.
- Page, sort, and filter large tables on the server. Fetch one gene’s expression vector on selection. For overplotted volcanoes, use rasterized density or canvas plus a separately queryable exact point layer. Compute filters, counts, and exports against all rows.
- Publish an index atomically after validation. Separate mutable workspace annotations from immutable scientific outputs. Test interrupted indexing, stale requests during contrast switches, and rebuilding an index with saved views present.
- Proposed performance gate on a named lab workstation: measure cold import separately; for a representative 30,000-gene, 100-sample, 20-contrast study, target p95 under 500 ms for a warm gene lookup and under two seconds to interact with a cached contrast. Record hardware, dataset, timings, and browser memory.

## 3. Author and run a study

- Add a sample-sheet editor and design review showing experimental unit, pairing, covariates, exclusions, comparisons, and the samples supporting each contrast. Generate the existing project configuration. Use the package validator and dry run before submission.
- Submit immutable run snapshots to a separate worker invoking the existing CLI/Snakemake entry points. Persist job state, logs, commands, and output paths across browser and service restarts. Prevent duplicate submission, support cancellation and explicit resume, and publish completed runs only after verification.
- Presentation changes update a recipe. Model or sample changes create an analysis revision. Link every figure and manuscript draft to its revision. Before enabling shared hosting, add authentication, study-scoped authorization, workspace path controls, and concurrent-edit handling.

## 4. Qualify human support

- Record support by species, input adapter, and module. Start with a de-identified public human count dataset and a documented comparison. Audit sample identities, reference build, gene IDs, symbol mapping losses, resource organisms, and enrichment backgrounds.
- Compare design, direction, tested genes, and selected coefficients against an independently scripted reference using matching versions and settings. Validate human provider receipts, leading edges, and figure source tables. Exercise offline replay. Add separate fixtures for BAM and RSEM, with RSEM effective lengths checked explicitly.
- Publish the tested support matrix. Use the current mouse release for the initial UI demonstration. Enable human workflows as their individual checks pass.

## 5. Generate manuscript drafts

- Start with deterministic Methods generated from executed stages, resolved settings, actual versions and resource receipts. Label missing experimental details for author entry. Track whether an item came from the run or the author.
- For Results, allow the scientist to select a contrast, gene, pathway, or panel as evidence. Store each claim's entity ID, contrast, sample set, denominator, units, effect, uncertainty and adjusted significance where applicable, table row, figure reference, and run digest. Generate prose only from those records and preserve user edits separately.
- Test against fixtures with asymmetric contrast direction, interaction coefficients, absent confidence intervals, LRTs, and nonsignificant results. Reconcile all reported numbers and citations to the selected run. Flag affected sentences after reruns. Export editable text with an accompanying evidence table.

## 6. Extend analysis coverage

1. Import upstream alignment QC and explain filter/test status per gene. Add replicate-sensitivity analysis where the reduced design remains estimable.
2. Add longitudinal models for explicitly supported sampling designs and phenotype association with measured traits. Require the biological unit and expose individual observations.
3. Add genomic coverage and transcript/exon usage behind input capability checks. Verify genome build and annotation compatibility.
4. Add prospective DE power planning and qPCR concordance. Prioritize survival or held-out signature validation when a clinical cohort provides a concrete acceptance dataset.

For each analysis, ship an input contract, eligibility checks, statistical outputs, inspectable visualization, provenance, manuscript fields, and a reference fixture together.
