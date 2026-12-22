# =============================================================================
# Shared setup: configuration, sample sheet, preflight, path helpers
# =============================================================================
# Snakemake merges only the file given to --configfile, so the packaged defaults
# are re-loaded here through hachlafa.config. That keeps one source of truth for
# defaults, normalization and validation whether the workflow is invoked through
# the CLI or through Snakemake directly.
# =============================================================================

import json
import os
from pathlib import Path

from tifzoret.genetics.config import load_config
from tifzoret.genetics.preflight import preflight
from tifzoret.genetics.samples import load_samples

if not workflow.configfiles:
    raise WorkflowError(
        "Tifzoret genetics requires an analysis config: "
        "--configfile config/analyses/<name>.yaml"
    )

CFG = load_config(workflow.configfiles[0], overrides=json.loads(os.environ.get("TIFZORET_GENETICS_OVERRIDES", "{}")))
config = CFG.data  # keep Snakemake's conventional `config` name working

if not CFG.get("samples"):
    raise WorkflowError(f"{CFG.path}: 'samples' must name a sample sheet")

SAMPLES = load_samples(CFG["samples"], input_mode=CFG.get("input_mode", "fastq"))
REPORT = preflight(CFG, SAMPLES)

# --- script library ----------------------------------------------------------
# Rules source their shared helpers from here. Exporting into the environment
# (rather than passing a params value to every rule) means a rule body reads
# `source "$HACHLAFA_LIB/common.sh"` regardless of where the workflow was
# invoked from.
SCRIPTS = Path(workflow.basedir) / "scripts"
os.environ["HACHLAFA_LIB"] = str((SCRIPTS / "lib").resolve())

# --- directories -------------------------------------------------------------
RESULTS = Path(CFG.get("results_dir", "results")) / CFG.analysis
RESOURCES = Path(CFG.get("resources_dir", "resources"))
LOGS = RESULTS / "logs"
BENCH = RESULTS / "benchmarks"

BUILD = str(CFG.get("reference.build"))
STYLE = str(CFG.get("reference.contig_style", "ucsc"))

#: Harmonised reference paths. The suffix records the contig convention so a
#: mixed-convention project cannot silently reuse the wrong index.
REF_FASTA = RESOURCES / f"reference/{BUILD}.{STYLE}.fa"
REF_FAI = RESOURCES / f"reference/{BUILD}.{STYLE}.fa.fai"
REF_GTF = RESOURCES / f"reference/{BUILD}.{STYLE}.gtf.gz"
TARGET_BED = RESOURCES / f"reference/{BUILD}.{STYLE}.{CFG.get('variants.target', 'exons')}.bed.gz"
#: Gene id -> symbol and locus, extracted once from the harmonised GTF. Every module that
#: reports a gene carries a `symbol` column and every one of them was writing NA into it,
#: because nothing in the pipeline ever resolved an Ensembl id to a name -- so 155,926 rows of
#: gene_evidence.tsv, the QTL tables and the figure labels all named genes by accession. This
#: is a reference-derived artefact, built once and read by whoever needs a name.
GENE_ANNOTATION = RESOURCES / f"reference/{BUILD}.{STYLE}.genes.tsv.gz"

wildcard_constraints:
    sample="|".join(re.escape(s) for s in SAMPLES.names),
    contig=r"[A-Za-z0-9._-]+",


# --- helpers -----------------------------------------------------------------
def enabled(module):
    """Return whether a module survived preflight and should contribute targets."""
    return REPORT.is_enabled(module)


def log(rule_name, **wildcards):
    """Return a per-rule log path, namespaced by any wildcards supplied."""
    suffix = "".join(f".{v}" for v in wildcards.values())
    return str(LOGS / f"{rule_name}{suffix}.log")


def bench(rule_name, **wildcards):
    """Return a per-rule benchmark path."""
    suffix = "".join(f".{v}" for v in wildcards.values())
    return str(BENCH / f"{rule_name}{suffix}.tsv")


def sample_bam(wildcards):
    """Return the alignment for a sample: supplied directly, or produced by align."""
    if CFG.get("input_mode") == "bam":
        return str(SAMPLES.path_for(wildcards.sample, "bam"))
    return str(RESULTS / f"align/{wildcards.sample}.bam")


def sample_bams():
    """Return every sample's alignment, in sheet order."""
    return [sample_bam(type("W", (), {"sample": s})) for s in SAMPLES.names]


def threads_for(key, default=None):
    """Return a thread count from the config, falling back to threads_default."""
    return int(CFG.get(key) or default or CFG.get("threads_default", 4))


def calling_contigs():
    """Return the contigs to call variants on.

    Autosomes plus the sex and mitochondrial contigs, taken from the config when
    declared and otherwise inferred from the reference index. Unplaced scaffolds
    are excluded: they carry little expressed sequence and a great deal of
    paralogous mismapping, which is exactly the signal a genetics module must not
    absorb.
    """
    def present(names):
        """Keep only contigs the reference actually has, when that is knowable.

        A configuration may legitimately declare sex or mitochondrial contigs that
        a given reference lacks — a single-contig test fixture, or an assembly
        without a Y. Calling on an absent contig fails inside the caller with an
        unhelpful message, so the list is intersected with the reference index
        whenever it exists.
        """
        if not REF_FAI.exists():
            return list(names)
        with REF_FAI.open() as handle:
            have = {line.split("\t", 1)[0] for line in handle}
        keep = [c for c in names if c in have]
        dropped = [c for c in names if c not in have]
        if dropped:
            logger.info(
                f"reference lacks {len(dropped)} declared contig(s), skipping: "
                f"{', '.join(dropped)}"
            )
        return keep

    declared = CFG.get("reference.autosomes")
    if declared:
        extra = list(CFG.get("reference.sex_contigs") or [])
        mito = CFG.get("reference.mito_contig")
        return present(list(declared) + extra + ([mito] if mito else []))

    if not REF_FAI.exists():
        # Before the index exists the DAG cannot be resolved from it; fall back
        # to the conventional mouse/human naming for the declared style.
        prefix = "chr" if STYLE == "ucsc" else ""
        mito = "chrM" if STYLE == "ucsc" else "MT"
        n = 19 if str(CFG.get("reference.species", "")).startswith("mus") else 22
        return (
            [f"{prefix}{i}" for i in range(1, n + 1)]
            + [f"{prefix}X", f"{prefix}Y", mito]
        )

    keep, mito = [], CFG.get("reference.mito_contig")
    sex = set(CFG.get("reference.sex_contigs") or [])
    with REF_FAI.open() as handle:
        for line in handle:
            name = line.split("\t", 1)[0]
            bare = name[3:] if name.startswith("chr") else name
            if bare.isdigit() or name in sex or name == mito:
                keep.append(name)
    return keep


CONTIGS = calling_contigs()


def render_preflight():
    """Print the preflight report from inside a Snakemake run, and return it as text.

    Printed for the person watching and returned for the log, because a capability
    verdict that only ever reached a terminal is lost the moment the terminal closes.
    """
    from tifzoret.genetics.cli import _render, render_text

    _render(REPORT, SAMPLES)
    return render_text(REPORT, SAMPLES)


# --- terminal targets --------------------------------------------------------
def targets():
    """Assemble the terminal output of every admitted module."""
    out = []

    if enabled("reference"):
        out += [str(REF_FASTA), str(REF_FAI), str(TARGET_BED)]
        if CFG.get("input_mode") == "bam" or enabled("align"):
            out.append(str(RESULTS / "reference/contig_concordance.tsv"))

    # Alignment products are terminal only in fastq mode. Under `input_mode: bam`
    # the module is inert: sample_bam() resolves to the supplied alignment, so
    # requesting align outputs would ask the workflow to re-derive an input it was
    # handed -- which is the mistake the input_mode split exists to prevent.
    if enabled("align") and CFG.get("input_mode") == "fastq":
        out.append(str(RESULTS / "align/alignment_qc.tsv"))
        if CFG.get("align.wasp"):
            out += [
                str(RESULTS / f"align/wasp/{s}.wasp.bam") for s in SAMPLES.names
            ]

    # Splicing needs junctions, which only exist in N-CIGAR records. Under
    # `input_mode: bam` preflight refuses the module outright rather than reporting
    # zero junctions as though that were a measurement.
    if enabled("splicing") and CFG.get("input_mode") == "fastq":
        out += [
            str(RESULTS / "splicing/junction_summary.tsv"),
            str(RESULTS / "splicing/junction_clusters.tsv"),
            str(RESULTS / "splicing/differential_junctions.tsv"),
            str(RESULTS / "splicing/junction_evidence.tsv"),
            str(RESULTS / "splicing/splicing_verdict.tsv"),
        ]

    if enabled("variants"):
        out += [
            str(RESULTS / "variants/joint.filtered.vcf.gz"),
            str(RESULTS / "variants/joint.filtered.vcf.gz.tbi"),
            str(RESULTS / "variants/qc/variant_stats.txt"),
            str(RESULTS / "variants/qc/site_summary.tsv"),
        ]

    if enabled("genotype_qc"):
        out += [
            str(RESULTS / "genotype_qc/genotype_qc_summary.tsv"),
            str(RESULTS / "genotype_qc/per_sample_qc.tsv"),
            str(RESULTS / "genotype_qc/feasibility.tsv"),
            str(RESULTS / "genotype_qc/segregating_variants.tsv"),
        ]

    if enabled("ancestry"):
        anc = RESULTS / "ancestry"
        out += [
            str(anc / "divergence_summary.tsv"),
            str(anc / "haplotype_blocks.tsv"),
            str(anc / "recombination_breakpoints.tsv"),
            str(anc / "block_genes.tsv"),
            str(anc / "ancestry_verdict.tsv"),
            str(anc / "contrast_safety.tsv"),
            str(anc / "presence_absence_intervals.tsv"),
            str(anc / "presence_absence_summary.tsv"),
            str(anc / "presence_absence_genes.tsv"),
        ]

    if enabled("annotate"):
        ann = RESULTS / "annotate"
        out += [
            str(ann / "candidate_genes.tsv"),
            str(ann / "consequence_summary.tsv"),
            str(ann / "block_variant_consequences.tsv"),
        ]

    if enabled("ase"):
        a = RESULTS / "ase"
        out += [
            str(a / "allele_count_summary.tsv"),
            str(a / "ase_genes.tsv"),
            str(a / "ase_summary.tsv"),
        ]

    if enabled("qtl"):
        q = RESULTS / "qtl"
        out += [
            str(q / "qtl_input_summary.tsv"),
            str(q / "cis_top_per_gene.tsv"),
            str(q / "haplotype_gene_associations.tsv"),
            str(q / "haplotype_program_associations.tsv"),
        ]

    if enabled("coverage_segments"):
        g = RESULTS / "segments"
        out += [
            str(g / "coverage_segments.tsv"),
            str(g / "segment_summary.tsv"),
            str(g / "segment_genes.tsv"),
        ]

    if enabled("external"):
        e = RESULTS / "external"
        out += [
            str(e / "strain_concordance_by_block.tsv"),
            str(e / "block_strain_assignment_ranked.tsv"),
        ]

    if enabled("integrate"):
        i = RESULTS / "integrate"
        out += [
            str(i / "block_localisation.tsv"),
            str(i / "gene_evidence.tsv"),
            str(i / "integration_summary.tsv"),
            str(i / "integration_verdict.tsv"),
        ]

    if enabled("figures"):
        f = RESULTS / "figures"
        out += [
            # Six figures, one question each; see the header of rules/12_figures.smk.
            str(f / "F1_cohort_structure.pdf"),
            str(f / "F2_contrast_verdict.pdf"),
            str(f / "F3_divergence_landscape.pdf"),
            str(f / "F4_eqtl_manhattan.pdf"),
            str(f / "F5_target_gene_verdict.pdf"),
            str(f / "F6_interpretable_contrast.pdf"),
            str(f / "figure_manifest.tsv"),
            str(f / "png" / ".rendered"),
        ]

    return out
