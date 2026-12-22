# =============================================================================
# Module 02 — variant calling
# =============================================================================
# Joint calling across the whole cohort, restricted to expressed intervals and
# parallelised by contig.
#
# Two decisions matter for what the rest of the pipeline can conclude.
#
# JOINT, NOT PER-SAMPLE. A site must be evaluated in every animal at once, so
# that "reference in this group" and "no data in this group" remain
# distinguishable. Merging independently-called per-sample VCFs destroys exactly
# that distinction, and it is the distinction on which presence/absence loci and
# haplotype divergence depend.
#
# FORMAT/AD IS MANDATORY. Per-sample allele depths are what make allele-specific
# expression possible later. Calling without them cannot be retrofitted without
# re-reading every BAM.
# =============================================================================


rule variants_alignment_manifest:
    """Write the alignment list and the sample-name map used for calling.

    bcftools takes sample names from each alignment's @RG SM tag, which is set by
    whatever produced the BAM and frequently differs from the analysis-facing
    name (here, sequencing-core identifiers such as `WT_2_IGO_18572_C_1`). The
    manifest fixes the order and records the intended names so the joint call can
    be reheadered exactly once, keeping VCF sample names identical to the sample
    sheet and therefore joinable to expression data.
    """
    input:
        bams=sample_bams(),
    output:
        bamlist=RESULTS / "variants/alignments.txt",
        names=RESULTS / "variants/sample_names.txt",
    params:
        names=SAMPLES.names,
    log:
        log("variants_alignment_manifest"),
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/variants_manifest.py"


rule variants_split_targets:
    """Split the target intervals by contig so each calling job reads one region file."""
    input:
        bed=TARGET_BED,
    output:
        bed=temp(RESULTS / "variants/targets/{contig}.bed"),
    log:
        log("variants_split_targets", contig="{contig}"),
    conda:
        "../envs/bcftools.yaml"
    shell:
        r"""
        mkdir -p $(dirname {output.bed:q})
        # tabix would fail the whole job on a contig absent from the index, which
        # is legitimate here (a contig may carry no annotated exons).
        if tabix -l {input.bed:q} 2>/dev/null | grep -qx "{wildcards.contig}"; then
            tabix {input.bed:q} {wildcards.contig} > {output.bed:q} 2> {log:q}
        else
            echo "no target intervals on {wildcards.contig}" > {log:q}
            : > {output.bed:q}
        fi
        """


rule variants_call_contig:
    """Call variants jointly across all samples on one contig.

    `--annotate FORMAT/AD` is required by the ASE module; `--redo-BAQ` is
    deliberately not used because base-alignment-quality recalibration is tuned
    for DNA and depresses quality at RNA read ends.
    """
    input:
        bamlist=RESULTS / "variants/alignments.txt",
        bams=sample_bams(),
        bed=RESULTS / "variants/targets/{contig}.bed",
        fasta=REF_FASTA,
        fai=REF_FAI,
        # hard gate: the reference must agree with the alignments on every contig
        concordance=RESULTS / "reference/contig_concordance.tsv",
    output:
        bcf=temp(RESULTS / "variants/per_contig/{contig}.bcf"),
    params:
        min_mapq=lambda w: int(CFG.get("variants.min_mapq", 20)),
        min_baseq=lambda w: int(CFG.get("variants.min_baseq", 20)),
        max_depth=lambda w: int(CFG.get("variants.max_depth", 1000)),
        ploidy=lambda w: int(CFG.get("variants.ploidy", 2)),
    threads: lambda w: threads_for("variants.threads", 2)
    log:
        log("variants_call_contig", contig="{contig}"),
    benchmark:
        bench("variants_call_contig", contig="{contig}")
    conda:
        "../envs/bcftools.yaml"
    shell:
        r"""
        exec 2> >(tee -a {log:q} >&2)
        set -euo pipefail
        mkdir -p $(dirname {output.bcf:q})

        # A contig may be declared in the config but absent from the reference (a
        # test fixture with one contig, an assembly with no Y). Calling on it fails
        # inside bcftools with an opaque message, so it is checked here and skipped
        # the same way an empty interval set is.
        if ! cut -f1 {input.fai:q} | grep -qx "{wildcards.contig}"; then
            echo "{wildcards.contig}: absent from the reference; emitting empty BCF" >&2
            FIRST=$(head -1 {input.fai:q} | cut -f1)
            bcftools mpileup -f {input.fasta:q} -b {input.bamlist:q} \
                -r "${{FIRST}}:1-1" -Ou 2>/dev/null \
              | bcftools call -m -v -Ob -o {output.bcf:q}
            exit 0
        fi

        # An empty region file means this contig carries no target intervals.
        # Emit a valid, header-only BCF so concatenation stays uniform.
        if [ ! -s {input.bed:q} ]; then
            echo "{wildcards.contig}: no target intervals; emitting empty BCF" >&2
            bcftools mpileup -f {input.fasta:q} -b {input.bamlist:q} \
                -r {wildcards.contig}:1-1 -Ou 2>/dev/null \
              | bcftools call -m -v -Ob -o {output.bcf:q}
            exit 0
        fi

        bcftools mpileup \
            --fasta-ref {input.fasta:q} \
            --bam-list {input.bamlist:q} \
            --regions-file {input.bed:q} \
            --min-MQ {params.min_mapq} \
            --min-BQ {params.min_baseq} \
            --max-depth {params.max_depth} \
            --annotate FORMAT/AD,FORMAT/DP,FORMAT/SP,INFO/AD \
            --no-BAQ \
            --output-type u \
          | bcftools call \
            --multiallelic-caller \
            --variants-only \
            --ploidy {params.ploidy} \
            --annotate GQ \
            --output-type b \
            --output {output.bcf:q}
        """


rule variants_concat:
    """Concatenate per-contig calls and apply the sample-name map."""
    input:
        bcfs=expand(str(RESULTS / "variants/per_contig/{contig}.bcf"), contig=CONTIGS),
        names=RESULTS / "variants/sample_names.txt",
    output:
        vcf=RESULTS / "variants/joint.raw.vcf.gz",
        tbi=RESULTS / "variants/joint.raw.vcf.gz.tbi",
    threads: lambda w: threads_for("variants.threads", 4)
    log:
        log("variants_concat"),
    benchmark:
        bench("variants_concat")
    conda:
        "../envs/bcftools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "concatenate and reheader"

        # --allow-overlaps requires an index on every input, and it is what makes
        # the output correctly ordered: the reference index lists contigs as
        # chr1, chr10, chr11, ... so concatenating naively in input order would
        # emit records out of coordinate order and break every downstream range
        # query. Indexing here rather than in the calling rule keeps already-called
        # contigs valid instead of forcing a re-call.
        for bcf in {input.bcfs:q}; do
            if [ ! -e "${{bcf}}.csi" ]; then
                bcftools index --force "$bcf"
            fi
        done
        hl_log "indexed $(ls {input.bcfs:q} | wc -l) per-contig call sets"

        # Two steps rather than one pipeline: bcftools reheader cannot read a
        # streamed BCF from stdin, it needs a seekable file. Concatenating to a
        # compressed file first and reheadering that costs one extra write and
        # nothing else, since reheader rewrites only the header.
        TMP="{output.vcf}.preheader"
        hl_cleanup_on_exit "$TMP"

        bcftools concat --allow-overlaps --output-type z --threads {threads} \
            --output "$TMP" {input.bcfs:q}
        hl_require_file "$TMP" "concatenated call set"

        bcftools reheader --samples {input.names:q} --output {output.vcf:q} "$TMP"
        rm -f "$TMP"

        bcftools index --tbi --force {output.vcf:q}

        # The .csi files are not tracked outputs; remove them so the temp
        # directory does not accumulate orphans.
        for bcf in {input.bcfs:q}; do rm -f "${{bcf}}.csi"; done

        hl_log "concatenated sites: $(bcftools index --nrecords {output.vcf:q})"
        hl_log "samples: $(bcftools query -l {output.vcf:q} | tr '\n' ' ')"
        """


rule variants_filter:
    """Apply hard filters and produce the analysis-ready site set.

    Two of these thresholds are scientific choices rather than defaults, and both
    were set from measurement rather than convention.

    MISSINGNESS. In a cohort where whole loci are absent from one line, a strict
    missingness filter deletes the very sites under study. The tolerance is
    therefore configurable and its value is echoed into the log.

    SPURIOUS HETEROZYGOTES. RNA variant calling manufactures heterozygotes by
    three routes, none of them allelic difference, and depth filtering makes the
    worst of them worse. Measured on this cohort's chr19: the raw heterozygous
    rate was 22% of called genotypes, and after a depth-8 / QUAL-30 filter it rose
    to roughly 50% in every animal - because filtering on depth SELECTS FOR
    paralogous mismapping, where two loci collapse onto one and supply a clean
    balanced allele split at high coverage. Splitting those calls by allelic
    balance separated the mechanisms:

      * calls shared by nearly all animals had a reference fraction of 0.563,
        i.e. balanced -> paralogous mismapping;
      * calls in few animals had a reference fraction of 0.850, i.e. alternate
        allele at ~15% -> not a diploid genotype at all. Their substitution
        spectrum was 45% A>G plus T>C against a 17% uniform expectation, which is
        the ADAR A-to-I editing signature.

    So the two filters target the two mechanisms separately: allelic balance
    removes editing and low-depth error at the GENOTYPE level, leaving homozygous
    calls at the same site usable; cohort-wide het sharing removes paralogs at
    the SITE level, because a genotype-level test cannot see them.
    """
    input:
        vcf=RESULTS / "variants/joint.raw.vcf.gz",
        tbi=RESULTS / "variants/joint.raw.vcf.gz.tbi",
        fasta=REF_FASTA,
    output:
        vcf=RESULTS / "variants/joint.filtered.vcf.gz",
        tbi=RESULTS / "variants/joint.filtered.vcf.gz.tbi",
    params:
        min_qual=lambda w: float(CFG.get("variants.filter.min_qual", 30)),
        min_dp=lambda w: int(CFG.get("variants.filter.min_depth_per_sample", 8)),
        max_missing=lambda w: float(CFG.get("variants.filter.max_missing_rate", 0.10)),
        min_mac=lambda w: int(CFG.get("variants.filter.min_mac", 1)),
        snps_only=lambda w: bool(CFG.get("variants.filter.biallelic_snps_only", True)),
        indel_gap=lambda w: int(CFG.get("variants.filter.exclude_indels_within", 10)),
        bal_lo=lambda w: (CFG.get("variants.filter.het_allelic_balance") or ["", ""])[0],
        bal_hi=lambda w: (CFG.get("variants.filter.het_allelic_balance") or ["", ""])[1],
        max_het_frac=lambda w: (
            "" if CFG.get("variants.filter.max_het_sample_fraction") is None
            else CFG.get("variants.filter.max_het_sample_fraction")
        ),
    threads: lambda w: threads_for("variants.threads", 4)
    log:
        log("variants_filter"),
    benchmark:
        bench("variants_filter")
    conda:
        "../envs/bcftools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "variant filtering"

        hl_log "QUAL >= {params.min_qual}, FMT/DP >= {params.min_dp}"
        hl_log "max missing rate {params.max_missing}, min MAC {params.min_mac}"
        hl_log "SNP gap to indels {params.indel_gap} bp"

        TYPE_FILTER=""
        if [ "{params.snps_only}" = "True" ]; then
            TYPE_FILTER="--types snps --min-alleles 2 --max-alleles 2"
        fi

        # Composed as a string so optional stages can be omitted entirely rather
        # than expressed as no-op filters. The composed command is logged.
        CMD="bcftools norm --fasta-ref {input.fasta:q} --multiallelics -both --output-type u {input.vcf:q}"
        CMD="$CMD | bcftools filter --SnpGap {params.indel_gap} --output-type u"
        CMD="$CMD | bcftools view $TYPE_FILTER --output-type u"
        CMD="$CMD | bcftools filter --include 'QUAL >= {params.min_qual}' --output-type u"

        # Depth floor at the genotype level: a site survives on the animals that
        # do have coverage.
        CMD="$CMD | bcftools +setGT - -- -t q -n . -i 'FMT/DP < {params.min_dp}'"

        if [ -n "{params.bal_lo}" ]; then
            RATIO='(FMT/AD[*:0]) / (FMT/AD[*:0] + FMT/AD[*:1])'
            BAL="GT=\"het\" & ($RATIO < {params.bal_lo} | $RATIO > {params.bal_hi})"
            CMD="$CMD | bcftools +setGT - -- -t q -n . -i '$BAL'"
            hl_log "het allelic balance restricted to [{params.bal_lo}, {params.bal_hi}]"
        else
            hl_log "het allelic-balance filter disabled"
        fi

        CMD="$CMD | bcftools view --include 'F_MISSING <= {params.max_missing} && MAC >= {params.min_mac}' --output-type u"

        if [ -n "{params.max_het_frac}" ]; then
            SHARED="N_PASS(GT=\"het\") > {params.max_het_frac} * N_PASS(GT!=\"mis\")"
            CMD="$CMD | bcftools view --exclude '$SHARED' --output-type u"
            hl_log "dropping sites het in > {params.max_het_frac} of called samples (paralog control)"
        else
            hl_log "shared-heterozygote filter disabled"
        fi

        CMD="$CMD | bcftools view --output-type z --threads {threads} --output {output.vcf:q}"

        hl_log "composed: $CMD"
        eval "$CMD"
        bcftools index --tbi --force {output.vcf:q}

        hl_log "sites retained: $(bcftools index --nrecords {output.vcf:q})"
        """


rule variants_stats:
    """Summarise the filtered call set, per site and per sample."""
    input:
        raw=RESULTS / "variants/joint.raw.vcf.gz",
        vcf=RESULTS / "variants/joint.filtered.vcf.gz",
        tbi=RESULTS / "variants/joint.filtered.vcf.gz.tbi",
    output:
        stats=RESULTS / "variants/qc/variant_stats.txt",
        summary=RESULTS / "variants/qc/site_summary.tsv",
        per_sample=RESULTS / "variants/qc/per_sample.tsv",
    log:
        log("variants_stats"),
    conda:
        "../envs/bcftools.yaml"
    shell:
        r"""
        exec 2> >(tee -a {log:q} >&2)
        set -euo pipefail
        mkdir -p $(dirname {output.stats:q})

        bcftools stats --samples - {input.vcf:q} > {output.stats:q}

        n_raw=$(bcftools index --nrecords {input.raw:q})
        n_kept=$(bcftools index --nrecords {input.vcf:q})
        n_samples=$(bcftools query -l {input.vcf:q} | wc -l)

        {{
          printf 'metric\tvalue\n'
          printf 'samples\t%s\n' "$n_samples"
          printf 'sites_raw\t%s\n' "$n_raw"
          printf 'sites_filtered\t%s\n' "$n_kept"
          printf 'sites_retained_fraction\t%s\n' \
            "$(awk -v a=$n_kept -v b=$n_raw 'BEGIN{{printf (b>0)? "%.4f" : "NA", (b>0)? a/b : 0}}')"
        }} > {output.summary:q}

        # Per-sample zygosity. The heterozygous count is the feasibility gate for
        # the ASE module, so it is reported here rather than assumed.
        {{
          printf 'sample\tn_called\tn_hom_ref\tn_het\tn_hom_alt\thet_rate\n'
          for s in $(bcftools query -l {input.vcf:q}); do
            bcftools query -s "$s" -f '[%GT]\n' {input.vcf:q} \
            | awk -v s="$s" '
                {{ gsub(/\|/, "/") }}
                $0 == "0/0" {{ hr++; called++; next }}
                $0 == "1/1" {{ ha++; called++; next }}
                $0 == "0/1" || $0 == "1/0" {{ het++; called++; next }}
                END {{
                  printf "%s\t%d\t%d\t%d\t%d\t%s\n", s, called+0, hr+0, het+0, ha+0,
                    (called > 0) ? sprintf("%.5f", het/called) : "NA"
                }}'
          done
        }} > {output.per_sample:q}

        cat {output.summary:q} >&2
        """
