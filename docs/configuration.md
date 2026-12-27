# Configuration v2

`project.yaml` is validated before Snakemake builds a DAG. Relative paths are resolved from the configuration directory and unset environment variables fail with their variable names.

The required sections are `project`, `species`, `reference`, `inputs`, `analysis`, `resources`, `figures`, and `output`. BAM, nf-core, and archive boundaries also require `counting`.

`samples.tsv` is keyed by unique `sample_id` and can contain arbitrary design covariates. An optional comma-delimited `analysis_set` column allows one sheet to define multiple selected cohorts. `contrasts.tsv` requires `contrast_id`, `factor`, `numerator`, and `denominator`; the factor must occur in the design formula and both levels must occur in the selected samples.

Publication profiles require claims, panels, signatures, and a figure recipe. Their schemas are installed with the package and cross-file references are checked during `validate`.

Legacy development configurations can be converted without enabling new modules:

```bash
tifzoret migrate-config old.yaml --output project.yaml \
  --species mouse --genome-build GRCm39 --annotation-release 107
```

## Project and species

- `project.id`: filesystem-safe stable identifier; `project.title` and
  `project.description` are display metadata.
- `species.provider`: `mouse`, `human`, or `custom`; pair mouse/human with the
  correct scientific name and taxonomy identifier.
- `reference.genome_build`, `annotation_release`, and optional
  `expected_contigs` describe the reference used upstream.

### Gene-symbol resolution (optional)

When a count-boundary study is built from a GTF, each gene's symbol comes from the
GTF `gene_name` attribute; genes that Ensembl left unnamed keep their
version-stripped accession as the symbol. `reference.symbol_resolution` turns on an
optional, deterministic, provenance-tracked resolution chain for those unnamed
genes. It is **off by default, and default-off output is byte-identical** to the
legacy seven-column `annotation.tsv`.

```yaml
reference:
  genome_build: GRCm39
  annotation_release: 107
  symbol_resolution:
    enabled: true
    # Pinned, offline id->symbol map (see below). Optional: with no map, GTF names
    # still apply and every unnamed gene simply retains its accession.
    secondary_map: resources/org_mm_eg_db_symbols.tsv
    # Optional; omit to use the mouse-oriented defaults (Gm#####, LOC#####, ...Rik).
    provisional_patterns: ["^Gm\\d+$", "^LOC\\d+$", "Rik\\d*$"]
```

The chain is: GTF `gene_name` → a non-placeholder name from the secondary map →
the retained accession. A recovered name that matches a `provisional_pattern`
(predicted/uncharacterised placeholders such as `Gm#####`) is **recorded but never
promoted** to the displayed symbol — a stable accession beats an unstable
placeholder. When enabled, three audit columns are appended to `annotation.tsv`:

- `symbol_source` — `gtf`, `secondary`, or `ensembl_id` (accession retained).
- `provisional_name` — the placeholder that was found but not adopted, if any.
- `provisional` — `TRUE`/`FALSE`.

The secondary map is a version-pinned, two-column TSV (`gene_id`, `symbol`; a
leading `#` provenance line is allowed) that the materialize step reads offline —
no runtime R or network. Build one from a locally installed annotation package
with the author-run helper (the engine ships the generator but bundles no
organism annotation data, and the resulting map is reference data that belongs in
the study repo):

```
Rscript workflow/scripts/01_inputs/export_symbol_map.R \
  --orgdb org.Mm.eg.db --output resources/org_mm_eg_db_symbols.tsv
```

## Inputs

Every input declares `samples` and may declare `analysis_set`.

- `counts`: add `counts` and `annotation`.
- `rsem`: add `annotation` and a `rsem` path per sample; see [rsem-boundary.md](rsem-boundary.md).
- `bam`: add `bam_root`, `gtf`, and a `bam` column in `samples.tsv`.
- `nfcore_rnaseq`: add `root`, `gtf`, and `bam_pattern`; placeholders are
  resolved from metadata columns.
- `archive`: add `archive`, `gtf`, optional `member_root`, and a `bam` column
  containing safe archive-relative member paths.

BAM boundaries require `counting`: threads, feature type, GTF attribute,
paired-end flags, strandedness (`infer`, `unstranded`, `forward`, or `reverse`),
strand test modes, and minimum inference dominance. Every counting boundary also
writes per-gene exon lengths and length-normalized TPM/FPKM matrices next to the
integer counts; the `counts` input carries no exon lengths and so emits no
abundance.

## Analysis

`analysis.design` is an R formula and can include arbitrary covariates.
`analysis.contrasts` points to the explicit contrast table (legacy format:
`contrast_id`, `factor`, `numerator`, `denominator`). Rows from `contrasts.tsv`
are automatically desugared into estimand families at config-load time. For new
studies or complex designs (factorials, interactions), use `analysis.families`
directly (see below). `profile` selects `standard`, `publication`, or `full`;
`analysis.modules` can override each resolved module. For which modules each
profile resolves to, and the nine that belong to no profile, see
[what a profile includes](../README.md#what-a-profile-includes).

### Estimand Families (`analysis.families`)

For factorial designs, interactions, or multiple related comparisons sharing a
design, define families directly in `project.yaml`:

```yaml
analysis:
  families:
    fam_factorial:
      design: "~ treatment * genotype"
      cells: [treatment, genotype]
      estimands:
        - id: main_treatment
          role: primary
          expression: "(treated,wt) + (treated,mutant) - (control,wt) - (control,mutant)"
          label: "Treatment main effect (averaged over genotype)"
        - id: main_genotype
          role: primary
          expression: "(control,mutant) + (treated,mutant) - (control,wt) - (treated,wt)"
          label: "Genotype main effect (averaged over treatment)"
        - id: interaction
          role: primary
          expression: "(treated,mutant) - (treated,wt) - (control,mutant) + (control,wt)"
          label: "Treatment × Genotype interaction"
```

**Required fields:**
- `design`: R formula (e.g., `~ factor_a * factor_b`)
- `cells`: List of factor names that define design cells
- `estimands`: List of estimand specifications

**Estimand fields:**
- `id`: Unique identifier (filesystem-safe)
- `role`: `primary`. A declared family requires exactly one `primary` estimand;
  leave `role` out for every other estimand (no other value is accepted)
- `expression`: Cell-means arithmetic using `(level_a, level_b)` notation
- `label` (optional): Human-readable description

**Desugaring:** Legacy `contrasts.tsv` rows become single-family estimands:
- Pairwise contrast → two-cell estimand: `(numerator) - (denominator)`
- The old `type: coefficient` and `type: omnibus` syntax is deprecated but still
  supported via desugaring

**Knobs (under `analysis.settings.de`):**
- `filter`: the low-expression gene filter shared by DESeq2, edgeR, the pathway
  universe and ORA. `design_aware` (default) is `edgeR::filterByExpr` on the
  design; `total_count` keeps genes with at least 10 reads summed over all
  samples; `none` tests every gene.
- `shrinkage`: `apeglm` (default), `ashr`, or `none`. apeglm is applied in place
  when the comparison is a single coefficient of the fit (a pairwise contrast
  against the reference level) and through a releveled refit otherwise; if that
  refit cannot reproduce the canonical contrast the table falls back to ashr and
  records it per row in the `shrinkage` column.

Both knobs apply to every comparison in `contrasts.tsv`; a family declared under
`analysis.families` sets its own. To make a pairwise contrast shrink against its
denominator, give its `contrasts.tsv` row `reference_levels` (for example
`condition=control`); without it the reference is the alphabetically first level.

Batch correction, edgeR confirmation, signature-matrix
deconvolution, Ollivier-Ricci curvature, cross-contrast consensus, SPIA
pathway-topology impact, variancePartition variance decomposition, and
enrichment-map term clustering belong to no profile and run only when switched
on under `analysis.modules`; batch correction additionally reads
`analysis.batch`, a `samples.tsv` column, curvature requires `wgcna`, consensus
requires at least two pairwise contrasts, and SPIA requires
`resources.providers.kegg`. `random_seed` is inherited by deterministic
selections and layouts.

Optional settings live under `analysis.settings.<module>` (for example
`analysis.settings.de.shrinkage` or `analysis.settings.deconvolution.min_genes`),
namespaced by module:

- composition: minimum matched genes;
- regulators: confidence classes, minimum targets, and display count; an optional
  `views` list scores an arbitrary named set of regulon edge tables in one run
  (see Resources);
- networks: STRING score, display node cap, and layout seed;
- de: `shrinkage` (`apeglm`, `ashr`, `normal`, or `none`) and, for the optional
  confirmatory fit, `confirm_method` (`edger`);
- deconvolution: `method` (`nnls`) and `min_genes`;
- curvature: lazy-random-walk `alpha` and the reported `top_bridges` count;
- consensus: `min_contrasts` (the count in which a gene must agree in direction)
  and displayed `top_genes`;
- spia: DE-subset `fdr` (defaults to `figures.de.fdr`) and displayed
  `top_pathways`;
- variance_partition: `covariates` (defaults to every fixed design term) and
  `top_variable_genes`;
- enrichment_map: edge `min_similarity` (Jaccard) and `top_terms` per direction;
- SVA/WGCNA/mediation: method parameters and recommended-sample warning
  thresholds. WGCNA `network_neighbors` sets the per-gene edge count of the
  co-expression graph exported for curvature.

Dependency errors are reported at validation time. Enabling a module never
silently enables a missing resource or changes contrast direction.

## Execution

The optional top-level `execution` section controls run behavior independent of
which modules run.

```yaml
execution:
  strict: true
```

`execution.strict` is `false` by default (lenient). In lenient mode a stage that
takes a degraded or fallback path — for example scoring regulator activity with
the deterministic proxy when VIPER is absent — records a warning and continues,
byte-identical to the historical engine. In strict mode any such degradation is a
hard failure, and the terminal manifest step fails the run if a stage recorded a
degradation-severity warning, so a publication run cannot silently emit a
degraded result. Standing scientific caveats — the interpretation notes every
clean run emits, such as "STRING edges are associations, not causal edges" — are
recorded in the manifest and never block, so strict mode is usable on a real
study. This is orthogonal to `analysis.profile`, which only selects which
modules run.

## Resources

`resources.gene_sets` always declares a custom GMT and size bounds; optional
collection identifiers select live MSigDB content. Provider switches control
MSigDB, GO, KEGG, Reactome, STRING, DoRothEA, and snapshot-backed GTRD.
`resources.go_domains` selects the GO domains the `go` provider resolves; it
defaults to `["BP"]` so existing GO-BP studies are byte-identical, and `CC`
and/or `MF` add cellular-component and molecular-function breadth. Reactome
pathways are drawn from the MSigDB `CP:REACTOME` subcollection, so the provider
needs no dependency beyond MSigDB. Publication composition also requires
`cell_state_signatures`; custom regulator analysis may use `regulon_edges`.
Signature-matrix deconvolution requires either `resources.deconvolution_signature`,
a gene-by-cell-type reference table (a gene column and at least two cell-type
columns), or `resources.deconvolution_preset` naming a reference matrix shipped
with the package; the two are mutually exclusive. Presets are curated binary
marker panels (see the deconvolution data directory's provenance note), so their
fractions are a relative screen rather than calibrated abundances.

### Cell-state signatures

Publication composition requires `resources.cell_state_signatures`, a YAML file
defining marker gene sets for cell-type or cell-state scoring:

```yaml
signatures:
  - id: signature_a
    label: Transcription program A
    category: cell_state
    description: Core transcription factor signature
    genes:
      - Gene04
      - Gene05
      - Gene06
```

Each signature requires `id`, `label`, `category`, and at least 2 `genes` (symbols
matching `annotation.tsv`). `description` is optional. The composition module
scores these via ssGSEA and reports per-sample enrichment.

### Regulatory networks

Custom regulator analysis requires `resources.regulon_edges`, a TSV defining
transcription-factor regulatory relationships:

```
source	target	mor
Gene01	Gene04	1
Gene01	Gene05	1
Gene02	Gene03	1
Gene04	Gene13	-1
```

- `source` — transcription factor (gene symbol)
- `target` — regulated gene (gene symbol)
- `mor` — mode of regulation: `1` for activation, `-1` for repression

All symbols must exist in `annotation.tsv`. The regulators module infers
transcription-factor activity via VIPER. When `resources.providers.dorothea: true`,
the curated DoRothEA network is used instead and no `regulon_edges` file is required.

Provider resources use explicit species metadata. Mouse is taxonomy 10090;
human is 9606. Cached resource receipts include provider, organism, release,
retrieval time, parameters, upstream license notice, and checksum.
`resources.offline: true` reuses cache entries and fails clearly when one is
absent; `refresh: true` forces retrieval.

GTRD is intentionally snapshot-backed: set `resources.providers.gtrd: true`
and point `resources.regulon_edges` to an exported `source`/`target` table
obtained under the applicable upstream terms. Its checksum is part of the cache
key and resource receipt. Because binding does not establish activation or
repression, edges without `mor` are analyzed as unsigned target-program
evidence.

The regulator stage renders one signed primary view from `regulon_edges` (or the
DoRothEA package) and, when `resources.binding_prior_edges` is set, a second
unsigned binding-prior view in the same run. `analysis.settings.regulators.views`
generalizes that pair to an arbitrary named list, each entry a
`{name, edges, signed}` mapping (with an optional `provider_label`):

```yaml
analysis:
  settings:
    regulators:
      views:
        - {name: primary, edges: resources/regulon_edges.tsv, signed: true}
        - {name: occupancy, edges: resources/binding_prior.tsv, signed: false, provider_label: gtrd}
```

The first view is the primary and keeps the canonical filenames
(`regulon_edges.tsv`, `regulator_differential.tsv`, …) that the GRN, hypothesis,
and figure stages read; every later view writes `<file>_<name>` variants.
`signed: false` collapses target modes to +1 — occupancy, not direction — and
scores that view as unsigned target-program evidence, and `provider_label` tags
its method string (e.g. `VIPER` → `VIPER_unsigned_GTRD`). The `views` list is
mutually exclusive with `resources.regulon_edges` and
`resources.binding_prior_edges`; use one mechanism. All views are co-products of
a single stage invocation, and every edge table is checksummed in the run
manifest.

## Figures and publication files

`figures.group` selects the displayed metadata field and `palette` must cover
every selected level. PCA ellipse confidence, QC selection, DE thresholds and
z-score limit, and pathway display counts are explicit configuration.

Publication/full projects declare:

- `hypotheses.claims`: statements, expected directions, and evidence panels;
- `hypotheses.panels`: first-class biological `programs` (preferred),
  legacy-compatible grouped `gene_panels`, selected pathways, and expected
  effects. Optional `program_annotations` assigns a mutually exclusive
  display program to each top-DE heatmap gene, while `program_colors` and
  `program_order` control its study-owned legend and grouped layout.
  Optional `gsea_programs` is an ordered list of gene-panel identifiers; each
  referenced panel is tested as a user-configured preranked gene program and
  receives a focused multi-track GSEA curve. Database pathways remain the
  automatic fallback when this list is absent;
- `publication.recipe`: registered constructors or custom panel sources,
  variants, contrast IDs, letters, grid positions, dimensions, and legend
  policy.

Each of `hypotheses.claims`, `hypotheses.panels`, and `publication.recipe` may
be given either as a path to a sibling file or as an inline mapping written
directly in `project.yaml`. Inlining all three yields a single self-contained
study file — the form an authoring UI produces — and the engine validates and
runs it identically to the multi-file form.

Run `tifzoret figures init project.yaml` to scaffold all three publication
files. Constructor-based recipes are validated against the enabled modules and
declared contrasts. Run `tifzoret figures catalog` to inspect the available
constructors and `tifzoret figures gallery project.yaml` to compare built
variants. See [hypothesis-driven publication figures](figures.md) for the full
contract.

The recipe selects already declared workflow artifacts. It cannot execute
arbitrary code or make an undeclared analysis direction.

## Output

`output.root` resolves relative to `project.yaml`. A run writes beneath
`<root>/<project.id>/<analysis_set>/`, allowing primary, full, and sensitivity
analyses to coexist without overwriting one another.
