# Architecture

## Design rule

The engine may discover and quantify evidence, but it must never silently
invent a biological story. Automated results and curated story choices are
separate inputs with separate provenance.

## Layers

The packaged Snakefile resolves configuration and output contracts, then loads
separate `core`, `providers`, `modules`, `advanced`, `publication`, and `report`
rule groups. Collection analyses operate across already materialized project
results through the collection CLI rather than nesting project DAGs.

### Input adapters

Adapters convert supported upstream products into the canonical contract:

- integer counts keyed by `gene_id`;
- for native RSEM, an aligned tximport bundle retaining estimated counts, abundance and effective lengths;
- sample metadata keyed by `sample_id`;
- `gene_id` to `gene_symbol` annotation;
- named contrasts with explicit numerator and denominator.

The primary adapter accepts aligned BAMs, validates them, resolves or infers
strandedness, and runs featureCounts with declared settings. The
`nfcore_rnaseq` adapter treats nf-core/rnaseq as an upstream FASTQ-to-BAM
producer and locates its BAMs without reimplementing upstream processing. The
`archive` adapter safely extracts BAMs from ZIP or TAR archives before applying
the same validation and counting contract. The `counts` adapter is an explicit
bypass for previously quantified data.

All adapters materialize the same canonical files beneath the result directory.
Downstream rules never branch on the upstream source type.

### Statistical core

The core owns sample validation, normalization, QC, design matrices, DESeq2,
and directionality. Every signed effect is numerator minus denominator.

### Discovery modules

Discovery modules consume canonical DE and expression contracts. Custom GMT
gene sets are species-independent. Species-backed providers resolve MSigDB,
GO, KEGG, STRING, and regulator resources through explicit organism metadata,
cache each response, and emit provenance receipts. Offline execution requires
the corresponding cache entries rather than silently substituting resources.

### Figure library

Figure constructors consume tables, not hidden global state. Every constructor
emits PDF, PNG, and a displayed-data TSV. Figure selection thresholds and
layout values are configuration, not source-code constants.

### Story recipes

Optional recipes define curated gene programs, program colors, highlighted
pathways, network anchors, panel variants, and figure assembly. They are not
required for exploratory analysis.

### Release layer

The release manifest records project configuration, input and result hashes,
tool versions, and contrast semantics. BAM provenance uses file metadata,
whole-file checksums, samtools header checksums, integrity status, the GTF
checksum, counting options, and assignment rates. Resource receipts record the
provider, organism, release, request, retrieval time, license notice, and hash.

## Repository relationship

The engine is a project-agnostic package. Each study lives in its own thin
consumer repository — sample metadata, hypotheses, gene programs, panel
recipes, and golden-reference results — and points at the engine through the
neutral configuration contract. Analysis code is promoted into the engine only
after its inputs and outputs are expressed through those neutral contracts, so
no study biology enters the engine.

Native gene-level RSEM uses the length-aware contract described in [rsem-boundary.md](rsem-boundary.md).

## Following a genetics run

The expression and genetics workflows share the Tifzoret executable. Each owns its configuration schema and Snakefile. For the commands and installation extra, see [Cohort genetics](cli.md#cohort-genetics).

| When you need to understand or change… | Start here |
|---|---|
| Which workflow a command selects | [Top-level CLI](../src/tifzoret/cli.py). Its main function dispatches the genetics subcommand before the expression CLI parses its arguments. |
| What validate, preflight, and run do | [Genetics CLI](../src/tifzoret/genetics/cli.py). Run loads the configuration and samples, evaluates capabilities, and invokes the packaged Snakefile. |
| Where a setting comes from | [Config loader](../src/tifzoret/genetics/config.py), [packaged defaults](../src/tifzoret/genetics/_bundled/config/config.yaml), and [schema](../src/tifzoret/genetics/_bundled/config/schemas/config.schema.yaml). The study YAML overlays the defaults, and command-line overrides take precedence. |
| Why a module is available or blocked | [Sample-sheet reader](../src/tifzoret/genetics/samples.py) and [preflight](../src/tifzoret/genetics/preflight.py). Check the actual specimen design, available inputs, and module-specific requirements here. |
| Which jobs execute | [Genetics Snakefile](../src/tifzoret/genetics/_bundled/workflow/Snakefile) and [common rules](../src/tifzoret/genetics/_bundled/workflow/rules/common.smk). Follow the target to its numbered rule file, then to the script or shell command named by that rule. The files under **_bundled** ship in the wheel and are the workflow sources used at runtime. |
| Why a pathway carries a contrast-safety warning | [Audit adapter](../src/tifzoret/contrast_audit.py). An audit profile names the study's genetics repository, evidence paths, and how its expression factors map onto the genetics cohort's factor names and levels. The adapter checks sample identities and factor assignments against that profile, maps each expression contrast to a genetics verdict, and records the evidence source and checksum. The [study workspace](study-workspace.md) reads that record for display and export. |

## The audit profile

An audit profile is installation configuration. The engine discovers profiles from
`TIFZORET_AUDIT_PROFILES` (a path-separated list of files or directories) or from
`~/.config/tifzoret/audit-profiles`, and ships none of its own. Each profile the engine
finds becomes one preset in the factorial setup form.

| Key | Meaning |
|---|---|
| `label`, `title`, `resources_note` | What the preset is called in the form, the study title it fills in, and the one-line resource summary shown beside it. |
| `repo` | The study's genetics repository. `~` is expanded, and every relative path below resolves against it. |
| `work` | The live genetics working directory. `TIFZORET_GENETICS_WORK` overrides it. |
| `genetics_config`, `genetics_samples`, `genetics_sample_column` | The study's genetics config, its cohort sample sheet, and the sheet's sample-ID column. |
| `ancestry_subpath`, `safety_table`, `snapshot` | Where contrast-safety evidence is written, its file name, and the committed snapshot used when no live run exists. |
| `factors` | One entry per expression factor: its `genetics` counterpart and a `values` map from expression level to genetics level. Quote `"yes"` and `"no"`, which YAML would otherwise read as booleans. |
| `interaction` | The genetics cohort's own name for the interaction contrast. |
| `organism`, `pathways`, `build` | What the preset assumes, in place of the form's organism and pathway choices. |
| `gene_sets`, `inputs`, `primary_results`, `figure_styles`, `gene_evidence` | Optional: a GMT to stage, a saved input directory for the preset, and which figure and gene-evidence files to record. |
| `env` | Variables the study's genetics config expands. Values may use `{repo}` and `{work}`; a variable already set in the environment wins. |

A profile is validated when it is read: `label`, `repo`, `genetics_samples`,
`ancestry_subpath`, `factors` and `interaction` are required, and a missing key is
reported with the profile's path.

A genetics run writes its evidence under the configured results directory and analysis name. For a background-confounding question, trace the ancestry rules through to **ancestry/contrast_safety.tsv**. The audit adapter consumes that table in a separate step, through the audit profile that maps the cohort's contrasts onto the study's own factors. Any cohort can be attached by supplying such a profile; the engine ships none.