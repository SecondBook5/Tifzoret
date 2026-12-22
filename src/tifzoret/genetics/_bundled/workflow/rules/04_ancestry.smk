# =============================================================================
# Module 04 — ancestry, divergence scanning, and haplotype block reconstruction
# =============================================================================
# Turns "the groups differ genetically somewhere" into coordinates, boundaries,
# and where possible a donor strain.
#
# Three products, in increasing order of interpretive commitment:
#
#   DIVERGENCE   Per-variant and windowed allele-frequency divergence between
#                every pair of design cells. Purely descriptive.
#   BLOCKS       Contiguous runs of fixed difference, with breakpoints. This is
#                what distinguishes an introgressed haplotype from scattered
#                variants: a passenger block is contiguous, a mapping artefact is
#                not.
#   STRAIN       Comparison of block alleles against the Mouse Genomes Project to
#                name a donor. Requires the external panel and is reported as an
#                assignment with a concordance fraction, never as a certainty.
#
# WHY PAIRWISE CELLS RATHER THAN FACTOR LEVELS. Contrasting factor levels
# (genotype A vs B) cannot distinguish "the two lines differ" from "one cell
# differs from the other three". That distinction is the whole question when a
# confound is suspected, and it is only visible cell by cell. So every pair of
# design cells is scanned and the pattern across pairs is reported.
# =============================================================================

ANC = RESULTS / "ancestry"


rule ancestry_allele_frequencies:
    """Compute per-variant allele frequency within every design cell.

    Frequencies are computed from called genotypes only, and the called count is
    carried alongside, because a cell where a locus is absent must remain
    distinguishable from a cell where it is reference.
    """
    input:
        vcf=RESULTS / "variants/joint.filtered.vcf.gz",
        tbi=RESULTS / "variants/joint.filtered.vcf.gz.tbi",
        samples=CFG["samples"],
    output:
        freq=ANC / "allele_frequencies.tsv.gz",
    params:
        group_by=lambda w: list(CFG.get("design.group_by") or []),
    threads: lambda w: threads_for("ancestry.threads", 2)
    log:
        log("ancestry_allele_frequencies"),
    benchmark:
        bench("ancestry_allele_frequencies")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/ancestry_frequencies.R"


rule ancestry_divergence:
    """Scan windowed divergence between every pair of design cells."""
    input:
        freq=ANC / "allele_frequencies.tsv.gz",
        fai=REF_FAI,
    output:
        per_variant=ANC / "divergence_per_variant.tsv.gz",
        windows=ANC / "divergence_windows.tsv.gz",
        summary=ANC / "divergence_summary.tsv",
    params:
        window=lambda w: int(CFG.get("ancestry.window_size", 1_000_000)),
        step=lambda w: int(CFG.get("ancestry.window_step", 250_000)),
        min_sites=lambda w: int(CFG.get("ancestry.min_sites_per_window", 10)),
        metric=lambda w: str(CFG.get("ancestry.divergence_metric", "fst")),
    log:
        log("ancestry_divergence"),
    benchmark:
        bench("ancestry_divergence")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/ancestry_divergence.R"


rule ancestry_blocks:
    """Call contiguous fixed-difference blocks and their breakpoints.

    A block is a run of variants at which two cells share no allele, allowing
    gaps up to `block.max_gap`. Contiguity is the discriminating feature: an
    introgressed genomic segment is contiguous by descent, whereas paralogous
    mismapping produces isolated sites scattered across the genome.
    """
    input:
        per_variant=ANC / "divergence_per_variant.tsv.gz",
        fai=REF_FAI,
        gtf=lambda w: CFG.get("reference.gtf"),
    output:
        blocks=ANC / "haplotype_blocks.tsv",
        breakpoints=ANC / "recombination_breakpoints.tsv",
        genes=ANC / "block_genes.tsv",
    params:
        min_sites=lambda w: int(CFG.get("ancestry.block.min_sites", 5)),
        min_divergence=lambda w: float(CFG.get("ancestry.block.min_divergence", 0.8)),
        max_gap=lambda w: int(CFG.get("ancestry.block.max_gap", 500_000)),
        style=STYLE,
        mito=lambda w: CFG.get("reference.mito_contig", "chrM"),
    log:
        log("ancestry_blocks"),
    benchmark:
        bench("ancestry_blocks")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/ancestry_blocks.R"


rule ancestry_report:
    """Assemble the ancestry verdict: which cells differ, where, and how much.

    The verdict names the pattern rather than only the coordinates: divergence
    confined to one cell implies that cell is not congenic with the rest, whereas
    divergence tracking a factor implies the two lines differ. Which of those
    holds determines which contrasts remain interpretable, so it is stated
    explicitly and machine-readably for the integrate module to consume.
    """
    input:
        windows=ANC / "divergence_windows.tsv.gz",
        blocks=ANC / "haplotype_blocks.tsv",
        summary=ANC / "divergence_summary.tsv",
        presence_absence=ANC / "presence_absence_summary.tsv",
        samples=CFG["samples"],
    output:
        verdict=ANC / "ancestry_verdict.tsv",
        contrast_safety=ANC / "contrast_safety.tsv",
    params:
        group_by=lambda w: list(CFG.get("design.group_by") or []),
        factors=lambda w: list(CFG.get("design.factors") or []),
    log:
        log("ancestry_report"),
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/ancestry_report.R"


rule ancestry_coverage_sample:
    """Measure one sample's coverage over the target intervals.

    Allele-frequency divergence cannot see a locus that is ABSENT from one group.
    Absence produces no reads, hence no genotype call, hence no allele frequency — the
    site is missing data, not a fixed difference, and every frequency-based statistic
    skips it. That is not a corner case: a divergent haplotype carrying sequence too
    dissimilar to align, or a segment genuinely deleted in one line, is exactly what a
    passenger-locus screen most needs to find, and precisely what a frequency scan is
    blind to. So coverage is measured directly, giving absence a positive signal
    instead of a silence.

    ONE JOB PER SAMPLE, which is a performance decision with a measured reason.
    `samtools bedcov` handed every BAM at once seeks into all of them for each
    interval in turn, so the work is serial in samples and dominated by seek latency
    rather than by throughput: on a 247,654-interval exon set across 18 alignments on
    a network or Windows-drive mount it spent 24 minutes at 23% CPU in
    uninterruptible sleep. Splitting by sample lets Snakemake keep many reads in
    flight at once, which is what hides that latency. The columns are pasted back
    together in the next rule, in sample-sheet order.
    """
    input:
        bed=TARGET_BED,
        bam=lambda w: sample_bam(w),
        fai=REF_FAI,
    output:
        cov=temp(ANC / "coverage/{sample}.bedcov.tsv"),
        depth=temp(ANC / "coverage/{sample}.depth.txt"),
    params:
        min_mapq=lambda w: int(CFG.get("variants.min_mapq", 20)),
    threads: 1
    log:
        log("ancestry_coverage_sample", sample="{sample}"),
    benchmark:
        bench("ancestry_coverage_sample", sample="{sample}")
    conda:
        "../envs/samtools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "coverage {wildcards.sample}"
        mkdir -p "$(dirname {output.cov:q})"

        PLAIN="$(mktemp)"; hl_cleanup_on_exit "$PLAIN"
        zcat {input.bed:q} > "$PLAIN"

        # Column 4 is the summed per-base depth over the interval. Only that column is
        # kept; the coordinates come from the BED once, in the merge rule.
        samtools bedcov -Q {params.min_mapq} "$PLAIN" {input.bam:q} \
          | awk 'BEGIN{{FS=OFS="\t"}} {{print $4}}' > {output.cov:q}

        hl_check_outputs {output.cov:q}
        N_BED=$(wc -l < "$PLAIN"); N_COV=$(wc -l < {output.cov:q})
        [ "$N_BED" -eq "$N_COV" ] || hl_die \
            "bedcov returned $N_COV rows for $N_BED intervals" \
            "the columns are pasted positionally, so a row-count mismatch would \
silently shift every sample's coverage"
        hl_log "$N_COV intervals measured"

        # Library depth normalises coverage between animals, so a lightly sequenced
        # sample is not mistaken for one missing a locus.
        samtools idxstats {input.bam:q} | awk '{{s+=$3}} END{{print s+0}}' > {output.depth:q}
        hl_log "mapped reads: $(cat {output.depth:q})"
        """


rule ancestry_coverage:
    """Paste the per-sample coverage columns into one matrix.

    Positional paste, so the row-count check in the per-sample rule is what makes this
    safe: a short column would shift every sample's coverage rather than fail.
    """
    input:
        bed=TARGET_BED,
        covs=expand(str(ANC / "coverage/{sample}.bedcov.tsv"), sample=SAMPLES.names),
        depths=expand(str(ANC / "coverage/{sample}.depth.txt"), sample=SAMPLES.names),
    output:
        coverage=ANC / "target_coverage.tsv.gz",
        depth=ANC / "library_depth.tsv",
    params:
        samples=SAMPLES.names,
    log:
        log("ancestry_coverage"),
    conda:
        "../envs/samtools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "target coverage"
        mkdir -p "$(dirname {output.coverage:q})"

        HEADER="chrom\tstart\tend"
        for s in {params.samples:q}; do HEADER="${{HEADER}}\t${{s}}"; done

        COORDS="$(mktemp)"; hl_cleanup_on_exit "$COORDS"
        zcat {input.bed:q} | cut -f1,2,3 > "$COORDS"

        {{
          printf "%b\n" "$HEADER"
          paste "$COORDS" {input.covs:q}
        }} | bgzip -c > {output.coverage:q}
        hl_check_outputs {output.coverage:q}

        # The expected width is known -- three coordinate columns plus one per sample --
        # so awk is told it rather than inferring it, and returns a single number.
        #
        # Two things this avoids, both of which bit here first. No `head`: under
        # `set -o pipefail` a reader that exits early sends SIGPIPE to zcat and the
        # whole rule fails with status 141. And no `read a b < <(...)`: common.sh sets
        # IFS to newline and tab in the strict-mode idiom, so read does not split on
        # spaces and both fields land in the first variable.
        N_COL=$(( 3 + $(printf '%s\n' {params.samples:q} | wc -l) ))
        N_BAD=$(zcat {output.coverage:q} \
                  | awk -F'\t' -v want="$N_COL" 'NF != want {{bad++}} END {{print bad + 0}}')
        hl_log "matrix: $N_COL columns, $N_BAD row(s) of the wrong width"
        [ "$N_BAD" -eq 0 ] || hl_die \
            "$N_BAD row(s) are not $N_COL columns wide" \
            "a per-sample coverage column was short or ragged, which would shift every \
later sample's coverage"

        {{
          printf 'sample\tmapped_reads\n'
          i=0
          for s in {params.samples:q}; do
            i=$((i+1))
            f=$(printf '%s\n' {input.depths:q} | sed -n "${{i}}p")
            printf '%s\t%s\n' "$s" "$(cat "$f")"
          done
        }} > {output.depth:q}
        hl_check_outputs {output.depth:q}
        column -t {output.depth:q} >&2
        """


rule ancestry_presence_absence:
    """Detect intervals present in every animal of one cell and absent in another.

    The criterion is deliberately all-or-nothing rather than a fold-change: EVERY
    animal in one cell must exceed the presence threshold and EVERY animal in the
    other must fall below the absence threshold. A locus that is merely lower in one
    group is a expression difference; a locus that is reproducibly absent is a
    difference in what sequence is there to align to, which is a different claim and
    the one this rule is making.
    """
    input:
        coverage=ANC / "target_coverage.tsv.gz",
        depth=ANC / "library_depth.tsv",
        gtf=lambda w: CFG.get("reference.gtf"),
        samples=CFG["samples"],
    output:
        intervals=ANC / "presence_absence_intervals.tsv",
        summary=ANC / "presence_absence_summary.tsv",
        genes=ANC / "presence_absence_genes.tsv",
    params:
        group_by=lambda w: list(CFG.get("design.group_by") or []),
        present_depth=lambda w: float(CFG.get("ancestry.presence_min_depth", 5.0)),
        absent_depth=lambda w: float(CFG.get("ancestry.absence_max_depth", 0.2)),
        min_length=lambda w: int(CFG.get("ancestry.presence_min_length", 100)),
        style=STYLE,
        mito=lambda w: CFG.get("reference.mito_contig", "chrM"),
    log:
        log("ancestry_presence_absence"),
    benchmark:
        bench("ancestry_presence_absence")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/ancestry_presence_absence.R"
