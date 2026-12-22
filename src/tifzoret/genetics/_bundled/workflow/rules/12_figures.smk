# =============================================================================
# Module 12 — figures
# =============================================================================
# Individual panels, each answering one question, sized to be legible rather than
# packed. No composite plates and no captions: a panel that needs a paragraph to
# be understood has not been drawn correctly.
#
# WHERE MAFTOOLS IS AND IS NOT THE RIGHT TOOL. maftools was built for somatic
# mutation data, and this is germline strain variation. Two of its plots transfer
# exactly, because they describe properties of variant sets rather than of tumours:
#
#   titv          transition/transversion spectrum. This is the canonical way to
#                 show the ADAR signature the variant module measured - A>G plus
#                 T>C is a transition excess.

FIG = RESULTS / "figures"


# =============================================================================
# SIX FIGURES, AND WHY THIS MODULE USED TO SHIP NINETEEN.
# Each figure answers one question, in the order the argument depends on itself:
#
#   F1  Are the groups being compared genetically distinct?      cohort structure
#   F2  Which contrasts survive, and can masking rescue the rest? verdict + rotation null
#   F3  Where does the background differ, and is it inherited?    genome scan + LD triangle
#   F4  Does that background drive expression?                    cis-eQTL Manhattan + QQ
#   F5  Is the target gene testable, and what does it show?       target-gene verdict
#   F6  What can the design still answer?                         the interpretable contrast
#
# The panels retired to get here were not wrong; they were views of evidence these six already
# carry -- a rainfall plot of the same density, an ideogram of the same blocks, a circos of the
# same four layers, an oncoplot of the same divergence, two composites of their own members.
# A reader given nineteen figures has no way to tell which four matter, and a figure set is
# judged on the argument it makes rather than on how much it draws.
#
# What went with them: maftools, circlize, karyoploteR, Gviz, trackViewer, ComplexHeatmap and
# the MAF conversion that fed them. Six fewer environments to solve and six fewer ways to fail.
# =============================================================================

rule figures_allele_matrix:
    """Derive the two tables the genome-wide panels cannot compute themselves.

    Split from the drawing rule because these need the reference FASTA and the call set,
    and therefore samtools and bcftools; the drawing rule needs neither and so its
    environment does not have to carry them.
    """
    input:
        vcf=RESULTS / "variants/joint.filtered.vcf.gz",
        tbi=RESULTS / "variants/joint.filtered.vcf.gz.tbi",
        fai=REF_FAI,
        blocks=RESULTS / "ancestry/haplotype_blocks.tsv",
        samples=CFG["samples"],
    output:
        alleles=FIG / "allele_matrix.tsv.gz",
    params:
        group_by=lambda w: list(CFG.get("design.group_by") or []),
        labels=lambda w: dict(CFG.get("design.labels") or {}),
        allele_max_variants=lambda w: int(CFG.get("figures.allele_max_variants", 200)),
        # null selects the densest called block, which is the clearest instance of the
        # pattern the panel exists to show.
        allele_region=lambda w: str(CFG.get("figures.allele_region") or ""),
    log:
        log("figures_allele_matrix"),
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/figures_allele_matrix.R"


rule figures:
    """Draw the panels maftools cannot: divergence, structure, and localisation."""
    input:
        windows=RESULTS / "ancestry/divergence_windows.tsv.gz",
        summary=RESULTS / "ancestry/divergence_summary.tsv",
        blocks=RESULTS / "ancestry/haplotype_blocks.tsv",
        safety=RESULTS / "ancestry/contrast_safety.tsv",
        # F4's stacked tracks: the absent-locus layer an allele-frequency scan cannot see,
        # and the expression layer, aligned on the same genomic axis.
        presence_absence=RESULTS / "ancestry/presence_absence_genes.tsv",
        eqtl=lambda w: (
            str(RESULTS / "qtl/cis_top_per_gene.tsv") if enabled("qtl") else []
        ),
        # F6 needs BOTH evidence classes: fixed differences alone made the panel say that
        # the flox-to-flox pair was cleaner than the one clean pair.
        presence_absence_summary=RESULTS / "ancestry/presence_absence_summary.tsv",
        eigenvec=f"{PLINK_PREFIX}.eigenvec",
        eigenval=f"{PLINK_PREFIX}.eigenval",
        # KING kinship: whether the animals are related in the way a shared-colony
        # explanation requires is half of what F5 is asked to answer.
        kinship=f"{PLINK_PREFIX}.kin0",
        per_sample=RESULTS / "genotype_qc/per_sample_qc.tsv",
        fai=REF_FAI,
        localisation=lambda w: (
            str(RESULTS / "integrate/block_localisation.tsv") if enabled("integrate") else []
        ),
        null=lambda w: (
            str(RESULTS / "integrate/localisation_null.tsv.gz") if enabled("integrate") else []
        ),
        samples=CFG["samples"],
        genes=GENE_ANNOTATION,
        allele_matrix=FIG / "allele_matrix.tsv.gz",
        # F19 needs the per-gene effects for the contrast the safety ranking calls clean.
        gene_effects=lambda w: (
            str(RESULTS / "integrate/between_cell_gene_effects.tsv.gz")
            if enabled("integrate")
            else []
        ),
        # F5 reads the per-gene, per-contrast verdict from here: the target gene's effect in
        # every contrast, its block membership and whether the contrast is confounded. It was
        # missing when the target-gene panel moved into this rule, so the panel reported "no
        # integrate/gene_evidence.tsv" while the file sat on disk -- a declared-input omission
        # the script could only report as an absent file.
        gene_evidence=lambda w: (
            str(RESULTS / "integrate/gene_evidence.tsv") if enabled("integrate") else []
        ),
    output:
        structure=FIG / "F1_cohort_structure.pdf",
        verdict=FIG / "F2_contrast_verdict.pdf",
        landscape=FIG / "F3_divergence_landscape.pdf",
        eqtl=FIG / "F4_eqtl_manhattan.pdf",
        target=FIG / "F5_target_gene_verdict.pdf",
        survives=FIG / "F6_interpretable_contrast.pdf",
        manifest=FIG / "figure_manifest.tsv",
    params:
        group_by=lambda w: list(CFG.get("design.group_by") or []),
        labels=lambda w: dict(CFG.get("design.labels") or {}),
        manhattan_labels=lambda w: int(CFG.get("figures.manhattan_labels", 14)),
        allele_region=lambda w: CFG.get("figures.allele_region"),
        target_gene=lambda w: str(CFG.get("figures.target_gene") or ""),
        target_compartment_fraction=lambda w: CFG.get("figures.target_compartment_fraction"),
        base_size=lambda w: float(CFG.get("figures.base_size", 12.5)),
    log:
        log("figures"),
    conda:
        "../envs/figures.yaml"
    script:
        "../scripts/figures_genetics.R"


rule figures_png:
    """Rasterise every panel to PNG at publication resolution.

    A separate rule rather than a second output on each drawing rule: the panels are vector
    by design and PDF is the archival form, but a PNG is what goes into a slide, an email or
    a GitHub comment, and asking each script to emit both would mean touching every one of
    them and carrying a raster device in five environments. `checkpoint`-free by design --
    the PDFs are all declared outputs of rules above, so the DAG already orders this last.
    """
    input:
        pdfs=[
            FIG / "F1_cohort_structure.pdf",
            FIG / "F2_contrast_verdict.pdf",
            FIG / "F3_divergence_landscape.pdf",
            FIG / "F4_eqtl_manhattan.pdf",
            FIG / "F5_target_gene_verdict.pdf",
            FIG / "F6_interpretable_contrast.pdf",
        ],
    output:
        stamp=FIG / "png/.rendered",
    params:
        dpi=lambda w: int(CFG.get("figures.png_dpi", 300)),
    log:
        log("figures_png"),
    conda:
        "../envs/poppler.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        out="$(dirname {output.stamp:q})"
        mkdir -p "$out"

        # THE DIRECTORY IS CLEARED FIRST. This rule rasterised its declared inputs and left
        # everything else alone, so a PNG of a retired figure stayed behind indefinitely --
        # after consolidating this module there were 25 PNGs beside 6 PDFs, and 14 of them were
        # panels the engine no longer draws. A stale raster in the output directory is worse
        # than a missing one: it looks like a current result, and it is the copy someone pastes
        # into a slide. Only this rule writes here, so clearing it cannot destroy anything else.
        find "$out" -maxdepth 1 -name '*.png' -delete
        n=0
        for pdf in {input.pdfs:q}; do
            stem="$(basename "$pdf" .pdf)"
            # -singlefile so a one-page panel does not get a -1 suffix; every panel here is
            # one page, and a suffix would make the filenames unpredictable to a caller.
            pdftoppm -r {params.dpi} -png -singlefile "$pdf" "$out/$stem"
            printf '  %-40s %s\n' "$stem.png" "$(du -h "$out/$stem.png" | cut -f1)"
            n=$((n+1))
        done
        # Counted in the loop rather than globbed: a `*.png` glob here is read by
        # `snakemake --lint` as an absolute path and fails the gated workflow lint.
        printf 'rendered %d panel(s) at %d dpi\n' "$n" {params.dpi}
        touch {output.stamp:q}
        """


