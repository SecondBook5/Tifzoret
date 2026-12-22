# =============================================================================
# Module 09 — coverage segmentation
# =============================================================================
# Finds contiguous stretches of the genome where one design cell has consistently
# more or less sequence coverage than another.
#
# WHAT THIS IS NOT, and the naming reflects it. On DNA input, segmenting coverage
# gives copy number. On RNA input it does not: coverage over a gene depends on how
# much that gene is transcribed as well as on how many copies of it exist, and
# nothing in the data separates those. A twofold coverage drop across a region is
# equally consistent with one lost copy and with coordinate transcriptional
# downregulation. Calling that "copy-number variation" would assert the first
# explanation without evidence, so the module reports COVERAGE SEGMENTS and states
# the ambiguity in its own output.
#
# WHY IT IS STILL WORTH HAVING. The ambiguity resolves at the extremes and along one
# axis this project cares about. Regional expression changes are usually
# pathway-coherent rather than positional; an inherited deletion or a divergent
# haplotype is positional by construction. So a segment that is contiguous, spans
# many unrelated genes, and is consistent across every animal in a cell is far better
# explained by sequence than by regulation - and that is exactly the signature of a
# large introgressed or deleted segment, which module 04's presence/absence rule
# catches only when coverage falls to essentially zero. This module covers the
# intermediate range: halved, not absent.
#
# CIRCULAR BINARY SEGMENTATION is used (DNAcopy) because the question is where the
# breakpoints are, not whether individual intervals differ. CBS finds change points
# in a noisy sequence without assuming how many there are, which is the right shape
# for a screen. Generalises the segmentation step of AS.410.713 lab 04 from array
# intensities to RNA coverage.
# =============================================================================

SEG = RESULTS / "segments"


rule segments_call:
    """Segment per-cell coverage ratios and report consistent gains and losses."""
    input:
        coverage=RESULTS / "ancestry/target_coverage.tsv.gz",
        depth=RESULTS / "ancestry/library_depth.tsv",
        gtf=lambda w: CFG.get("reference.gtf"),
        samples=CFG["samples"],
    output:
        segments=SEG / "coverage_segments.tsv",
        intervals=SEG / "interval_ratios.tsv.gz",
        summary=SEG / "segment_summary.tsv",
        genes=SEG / "segment_genes.tsv",
    params:
        group_by=lambda w: list(CFG.get("design.group_by") or []),
        min_depth=lambda w: float(CFG.get("segments.min_mean_depth", 1.0)),
        alpha=lambda w: float(CFG.get("segments.cbs_alpha", 0.01)),
        min_intervals=lambda w: int(CFG.get("segments.min_intervals", 10)),
        min_abs_log2=lambda w: float(CFG.get("segments.min_abs_log2", 0.4)),
        consistency=lambda w: float(CFG.get("segments.min_consistency", 1.0)),
        style=STYLE,
        mito=lambda w: CFG.get("reference.mito_contig", "chrM"),
    threads: lambda w: threads_for("segments.threads", 2)
    log:
        log("segments_call"),
    benchmark:
        bench("segments_call")
    conda:
        "../envs/segments.yaml"
    script:
        "../scripts/segments_call.R"
