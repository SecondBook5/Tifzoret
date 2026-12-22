# =============================================================================
# Module 07 — molecular QTL: cis, response, and haplotype-level
# =============================================================================
# Relates genotype to expression. Three tests, in increasing order of statistical
# efficiency for a small cohort:
#
#   CIS         expression of a gene against each variant within a window of it.
#               The classical eQTL test, and the least powered here: thousands of
#               correlated tests against a handful of samples.
#   RESPONSE    the same, plus a genotype x condition interaction. Asks whether
#               inherited genotype changes HOW the tissue responds, which is a
#               different and often more interesting question than whether it
#               changes the baseline.
#   HAPLOTYPE   expression against an inherited BLOCK rather than a single
#               variant. Far better powered at small n, because one test replaces
#               the hundreds of correlated SNP tests inside the block, and because
#               a block is the unit that was actually inherited.
#
# TWO GATES, BOTH NON-NEGOTIABLE.
#
# The first is feasibility. A variant fixed-different between design cells is
# collinear with cell membership: regressing expression on it reproduces the group
# difference and calls it an association. Module 03 measures which variants
# actually segregate WITHIN a cell, and only those are eligible. If none are, this
# module refuses rather than emitting a table of restated group differences.
#
# The second is vocabulary. Preflight computes whether the cohort reaches
# discovery scale; below it, every result is labelled a candidate. Eighteen
# animals can support a strong haplotype-level statement and cannot support a
# genome-wide eQTL scan, and the output says which one it is.
# =============================================================================

QTL = RESULTS / "qtl"


def _expression_matrix():
    """Return the configured expression matrix, or None."""
    path = CFG.get("expression.matrix")
    return str(path) if path else None


rule qtl_prepare:
    """Assemble genotypes, expression, gene coordinates, and covariates.

    Produces one aligned bundle so the association rules do no parsing. Sample
    order is unified here and asserted, because a silent mismatch between the
    genotype and expression column orders would produce association statistics
    that look entirely reasonable and mean nothing.
    """
    input:
        vcf=RESULTS / "variants/joint.filtered.vcf.gz",
        tbi=RESULTS / "variants/joint.filtered.vcf.gz.tbi",
        segregating=RESULTS / "genotype_qc/segregating_variants.tsv",
        feasibility=RESULTS / "genotype_qc/feasibility.tsv",
        eigenvec=f"{PLINK_PREFIX}.eigenvec",
        expression=lambda w: _expression_matrix() or [],
        gtf=lambda w: CFG.get("reference.gtf"),
        samples=CFG["samples"],
    output:
        bundle=QTL / "qtl_input.rds",
        report=QTL / "qtl_input_summary.tsv",
    params:
        group_by=lambda w: list(CFG.get("design.group_by") or []),
        id_column=lambda w: str(CFG.get("expression.id_column", "gene_id")),
        symbol_column=lambda w: CFG.get("expression.symbol_column"),
        scale=lambda w: str(CFG.get("expression.scale", "vst")),
        n_pcs=lambda w: int(CFG.get("qtl.n_genotype_pcs", 2)),
        require_within=lambda w: bool(CFG.get("qtl.require_within_group_variation", True)),
        min_group_n=lambda w: int(CFG.get("qtl.min_genotype_group_n", 3)),
        style=STYLE,
        mito=lambda w: CFG.get("reference.mito_contig", "chrM"),
    log:
        log("qtl_prepare"),
    benchmark:
        bench("qtl_prepare")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/qtl_prepare.R"


rule qtl_cis:
    """Test cis association, and the genotype x condition interaction if configured.

    Multiple testing is handled per gene rather than globally: the number of
    variants in a cis window varies by an order of magnitude between genes, and a
    single global correction would let variant-dense genes dominate the discovery
    list for reasons of gene structure rather than biology.
    """
    input:
        bundle=QTL / "qtl_input.rds",
    output:
        cis=QTL / "cis_associations.tsv.gz",
        cis_top=QTL / "cis_top_per_gene.tsv",
        response=QTL / "response_associations.tsv.gz",
    params:
        cis_window=lambda w: int(CFG.get("qtl.cis_window", 1_000_000)),
        interaction=lambda w: CFG.get("qtl.interaction_term"),
        covariates=lambda w: list(CFG.get("qtl.covariates") or []),
        fdr=lambda w: float(CFG.get("qtl.fdr", 0.05)),
        discovery_min_n=lambda w: int(CFG.get("qtl.discovery_min_n", 100)),
        min_class_n=lambda w: int(CFG.get("qtl.min_genotype_group_n", 3)),
    threads: lambda w: threads_for("qtl.threads", 4)
    log:
        log("qtl_cis"),
    benchmark:
        bench("qtl_cis")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/qtl_cis.R"


rule qtl_haplotype:
    """Test expression against inherited haplotype blocks.

    One test per block per gene, rather than one per variant, which is the right
    unit twice over: a block is what was inherited, and collapsing hundreds of
    perfectly correlated variants into one test is the only way a cohort of this
    size has power at all.

    Optional program scores are tested the same way, because a pathway or cell-state
    score is often better powered than any single gene and is what a biological
    claim usually rests on.
    """
    input:
        bundle=QTL / "qtl_input.rds",
        blocks=RESULTS / "ancestry/haplotype_blocks.tsv",
        programs=lambda w: (
            str(CFG.get("qtl.program_scores")) if CFG.get("qtl.program_scores") else []
        ),
    output:
        genes=QTL / "haplotype_gene_associations.tsv",
        programs=QTL / "haplotype_program_associations.tsv",
    params:
        interaction=lambda w: CFG.get("qtl.interaction_term"),
        covariates=lambda w: list(CFG.get("qtl.covariates") or []),
        fdr=lambda w: float(CFG.get("qtl.fdr", 0.05)),
        haplotype_level=lambda w: bool(CFG.get("qtl.haplotype_level", True)),
        min_class_n=lambda w: int(CFG.get("qtl.min_genotype_group_n", 3)),
    log:
        log("qtl_haplotype"),
    benchmark:
        bench("qtl_haplotype")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/qtl_haplotype.R"
