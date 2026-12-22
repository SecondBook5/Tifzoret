# =============================================================================
# Module 08 — splice-junction usage, and whether a usage difference is genetic
# =============================================================================
# WHY USAGE AND NOT COUNTS. A junction's read count rises and falls with the
# expression of its gene, so comparing counts between groups measures expression
# and calls it splicing. What distinguishes splicing is the SHARE of a locus's
# junction reads that a given junction takes, so every quantity here is a
# proportion within a cluster of competing junctions.
#
# WHY CLUSTERS RATHER THAN JUNCTIONS ALONE. A junction competes with the other
# junctions that share its donor site or its acceptor site — those are the choices
# the splicing machinery actually makes. A junction with no competitor at either end
# has a usage of exactly 1 in every sample by construction and carries no
# information, so it is excluded rather than tested and reported as untestable.
# Clusters are the connected components of "shares a donor or an acceptor", which is
# the grouping LeafCutter introduced and the reason it works on novel junctions.
#
# WHY THE SAME OVERDISPERSION CORRECTION AS MODULE 06. Junction counts within a
# cluster are binomial-like, and between animals of one group they are consistently
# more variable than binomial — biological variation in splicing is real. Testing a
# proportion against a binomial null therefore produces significance from replicate
# spread alone. The dispersion is estimated by the same moment estimator module 06
# uses on allelic counts, for the same reason.
#
# WHY A CONFOUNDING GATE AT ALL, WHICH IS THIS MODULE'S ACTUAL POINT. A variant in a
# donor or acceptor motif changes splicing in cis. So if the groups being compared
# differ genetically, a differential junction is exactly what a divergent haplotype
# PRODUCES, and reporting it as biology is the same error module 11 exists to prevent
# for expression. Every differential junction is therefore checked against the
# haplotype blocks and against fixed differences near its own splice sites, and
# classified on that basis rather than on its p-value.
#
# THIS MODULE REQUIRES READS. Junctions come from N-CIGAR records, and a supplied
# DNA-mode alignment has none at any depth. Preflight refuses the module under
# `input_mode: bam` rather than reporting zero junctions as a finding.
# =============================================================================

SPLICE = RESULTS / "splicing"


rule splicing_junction_matrix:
    """Assemble every sample's junctions into one matrix of unique-read counts.

    Only uniquely-mapping junction reads are counted. Multi-mapping reads at a
    junction are precisely the ones a paralogue can donate, and a splicing claim
    built on them is indistinguishable from a mismapping claim.
    """
    input:
        # No GTF: annotation status comes from STAR's own column 6, which it derived
        # from the GTF at index time. Re-reading the annotation here would be a second
        # source of truth for the same fact.
        sjs=expand(str(RESULTS / "align/{sample}.SJ.out.tab"), sample=SAMPLES.names),
        samples=CFG["samples"],
    output:
        matrix=SPLICE / "junction_counts.tsv.gz",
        summary=SPLICE / "junction_summary.tsv",
    params:
        sample_names=SAMPLES.names,
        min_unique=lambda w: int(CFG.get("splicing.min_unique_reads", 5)),
        min_samples=lambda w: int(CFG.get("splicing.min_samples", 2)),
        min_overhang=lambda w: int(CFG.get("splicing.min_overhang", 6)),
        annotated_only=lambda w: bool(CFG.get("splicing.annotated_only", False)),
        style=STYLE,
        mito=lambda w: CFG.get("reference.mito_contig", "chrM"),
    log:
        log("splicing_junction_matrix"),
    benchmark:
        bench("splicing_junction_matrix")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/splicing_matrix.R"


rule splicing_usage:
    """Cluster competing junctions and compute each one's usage within its cluster."""
    input:
        matrix=SPLICE / "junction_counts.tsv.gz",
        samples=CFG["samples"],
    output:
        clusters=SPLICE / "junction_clusters.tsv",
        usage=SPLICE / "junction_usage.tsv.gz",
    params:
        group_by=lambda w: list(CFG.get("design.group_by") or []),
        min_cluster_reads=lambda w: int(CFG.get("splicing.min_cluster_reads", 20)),
        min_junctions_per_cluster=lambda w: int(
            CFG.get("splicing.min_junctions_per_cluster", 2)
        ),
    log:
        log("splicing_usage"),
    benchmark:
        bench("splicing_usage")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/splicing_usage.R"


rule splicing_test:
    """Test differential junction usage between design cells, overdispersion-aware."""
    input:
        usage=SPLICE / "junction_usage.tsv.gz",
        clusters=SPLICE / "junction_clusters.tsv",
        samples=CFG["samples"],
    output:
        results=SPLICE / "differential_junctions.tsv",
        dispersion=SPLICE / "junction_dispersion.tsv",
    params:
        group_by=lambda w: list(CFG.get("design.group_by") or []),
        fdr=lambda w: float(CFG.get("splicing.fdr", 0.05)),
        min_delta=lambda w: float(CFG.get("splicing.min_delta_psi", 0.1)),
        min_per_cell=lambda w: int(CFG.get("splicing.min_samples_per_cell", 2)),
    log:
        log("splicing_test"),
    benchmark:
        bench("splicing_test")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/splicing_test.R"


rule splicing_evidence:
    """Decide, for every differential junction, whether genetics already explains it.

    Two independent routes to a genetic explanation are checked, because they catch
    different things: the junction lying inside a divergent haplotype block, and a
    fixed difference sitting in or beside its own donor or acceptor motif. The second
    is the mechanistic one and can fire outside any called block, which is why it is
    not folded into the first.
    """
    input:
        results=SPLICE / "differential_junctions.tsv",
        blocks=RESULTS / "ancestry/haplotype_blocks.tsv",
        contrast_safety=RESULTS / "ancestry/contrast_safety.tsv",
        per_variant=RESULTS / "ancestry/divergence_per_variant.tsv.gz",
    output:
        evidence=SPLICE / "junction_evidence.tsv",
        verdict=SPLICE / "splicing_verdict.tsv",
    params:
        window=lambda w: int(CFG.get("splicing.splice_site_window", 10)),
        fdr=lambda w: float(CFG.get("splicing.fdr", 0.05)),
    log:
        log("splicing_evidence"),
    benchmark:
        bench("splicing_evidence")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/splicing_evidence.R"
