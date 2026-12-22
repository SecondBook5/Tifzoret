# =============================================================================
# Module 11 — integration: how much of an expression difference is background?
# =============================================================================
# The question every preceding module exists to make answerable. Modules 04 and 10
# establish that design cells differ genetically, where, and from which donor
# strain. Expression analysis establishes that they differ transcriptionally. This
# module asks how much the second is explained by the first.
#
# THE QUESTION IS LOCALISATION, NOT ASSOCIATION, and the distinction is the whole
# reason this module is separate from module 07. Testing expression against block
# genotype is circular when the block was defined by the cell split (see 07c). But
# asking whether the genes that differ between cells are CONCENTRATED INSIDE the
# blocks is not circular: it conditions on the cell difference rather than
# rediscovering it, and its answer is informative either way.
#
#   Concentrated inside blocks    -> the expression difference is substantially a
#                                    consequence of genetic background at those
#                                    loci, whether through cis effects or
#                                    reference-mapping bias.
#   Spread across the genome      -> the blocks are incidental to it, and the
#                                    expression difference needs another
#                                    explanation - which may be the biology of
#                                    interest, or a cohort effect the genotypes
#                                    happen not to capture.
#
# WHY THE NULL IS A ROTATION, not a Fisher test. Genes inside a block are
# physically adjacent and therefore co-expressed and co-regulated far more than
# chance, so a test that treats them as independent draws is badly
# anticonservative - it will report enrichment for any block placed anywhere. The
# null here rotates the block intervals to random genomic offsets, preserving their
# number, their sizes, and the clustering of gene density they sample. That makes
# the comparison "these blocks versus blocks of the same shape somewhere else",
# which is the honest counterfactual.
# =============================================================================

INT = RESULTS / "integrate"


rule integrate_localisation:
    """Test whether between-cell expression differences concentrate inside blocks."""
    input:
        blocks=RESULTS / "ancestry/haplotype_blocks.tsv",
        bundle=RESULTS / "qtl/qtl_input.rds",
        fai=REF_FAI,
        samples=CFG["samples"],
    output:
        gene_effects=INT / "between_cell_gene_effects.tsv.gz",
        localisation=INT / "block_localisation.tsv",
        null=INT / "localisation_null.tsv.gz",
    params:
        group_by=lambda w: list(CFG.get("design.group_by") or []),
        n_rotations=lambda w: int(CFG.get("integrate.n_rotations", 2000)),
        top_fraction=lambda w: float(CFG.get("integrate.top_fraction", 0.05)),
        seed=lambda w: int(CFG.get("integrate.seed", 1)),
    threads: lambda w: threads_for("integrate.threads", 4)
    log:
        log("integrate_localisation"),
    benchmark:
        bench("integrate_localisation")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/integrate_localisation.R"


rule integrate_evidence:
    """Assemble the per-gene evidence table and classify each gene.

    One row per gene per affected contrast, with each line of evidence in its own
    column and a classification that follows from the combination. Columns rather
    than a score, because the classes differ in kind: a local divergent genotype
    and an external QTL are not interchangeable quantities to be summed.
    """
    input:
        gene_effects=INT / "between_cell_gene_effects.tsv.gz",
        localisation=INT / "block_localisation.tsv",
        blocks=RESULTS / "ancestry/haplotype_blocks.tsv",
        block_genes=RESULTS / "ancestry/block_genes.tsv",
        verdict=RESULTS / "ancestry/ancestry_verdict.tsv",
        contrast_safety=RESULTS / "ancestry/contrast_safety.tsv",
        candidates=lambda w: (
            str(RESULTS / "annotate/candidate_genes.tsv")
            if enabled("annotate")
            else []
        ),
        strain=lambda w: (
            str(RESULTS / "external/block_strain_assignment_ranked.tsv")
            if enabled("external")
            else []
        ),
    output:
        evidence=INT / "gene_evidence.tsv",
        summary=INT / "integration_summary.tsv",
        verdict=INT / "integration_verdict.tsv",
    params:
        fdr=lambda w: float(CFG.get("integrate.fdr", 0.05)),
        evidence_columns=lambda w: list(CFG.get("integrate.evidence") or []),
    log:
        log("integrate_evidence"),
    benchmark:
        bench("integrate_evidence")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/integrate_evidence.R"
