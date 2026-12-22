# =============================================================================
# Module 06 — allele-specific expression
# =============================================================================
# Measures whether the two alleles at a heterozygous site are expressed unequally.
# When it works it is the strongest evidence available for a CIS-acting regulatory
# effect, because both alleles sit in the same cell, in the same animal, under the
# same trans environment — so any imbalance is attributable to the alleles
# themselves rather than to anything about the sample.
#
# THREE HAZARDS, AND ALL THREE MUST BE HANDLED OR THE ANSWER IS WORTHLESS.
#
#   REFERENCE-MAPPING BIAS. A read carrying the alternate allele has one more
#   mismatch to the reference than its reference-allele counterpart, so it aligns
#   slightly less readily. The reference allele therefore appears over-expressed at
#   every heterozygous site. The bias is systematic, of the same order as real
#   allelic imbalance, and CANNOT be removed by filtering a finished pileup — the
#   reads that would have shown it are the ones that failed to align. Detecting it
#   requires re-mapping (WASP, module 01), which is why this module reports whether
#   that correction was available and refuses to imply precision it does not have.
#
#   SPURIOUS HETEROZYGOSITY. In an inbred line, apparent heterozygotes are
#   overwhelmingly paralogous mismapping and RNA editing rather than allelic
#   difference (docs/rna-variant-artifacts.md). Allele counts at such sites measure
#   cross-mapping between gene-family members, and they look perfectly well behaved.
#   Module 03's gate exists for this, and this module will not run against its
#   verdict.
#
#   OVERDISPERSION. Read counts at a heterozygous site are not binomial. Technical
#   and biological variation between animals makes the variance exceed binomial
#   expectation substantially, so a binomial test at realistic depth returns
#   vanishing p-values for trivial imbalance. A beta-binomial is the default here,
#   with its overdispersion estimated from the data.
# =============================================================================

ASE = RESULTS / "ase"


def _wasp_pileups():
    """Per-sample WASP-filtered allele counts, when a WASP pass can have produced them.

    Only in fastq mode: WASP needs a second alignment pass, and a bam-mode run has no reads
    to re-align. Returning [] rather than raising keeps the ASE rule's input optional, so a
    run without WASP still produces counts and says they are uncorrected.
    """
    if CFG.get("input_mode") != "fastq" or not CFG.get("align.wasp"):
        return []
    return [str(ASE / f"wasp_counts/{s}.tsv.gz") for s in SAMPLES.names]


rule ase_wasp_pileup:
    """Count alleles at heterozygous sites from the WASP-filtered alignments.

    WHY THIS RULE HAS TO EXIST FOR WASP TO MEAN ANYTHING. Module 01 pass 2 already re-aligns
    with `--waspOutputMode SAMtag`, which tags every read `vW:i:1` when its allele-swapped
    mate maps back to the same place and `vW:i:2..7` when it does not. That is the whole
    correction. But `ase_allele_counts` took its counts from FORMAT/AD in the joint call set,
    and module 02 calls variants on the FIRST-PASS alignments -- so the tag was computed,
    written to disk, and never read by anything. The pipeline paid for two alignment passes
    and used one.

    Reference-mapping bias is not a small effect at heterozygous sites: a read carrying the
    non-reference allele has one more mismatch, so it aligns slightly worse and is lost
    slightly more often, which biases the reference fraction upward at exactly the sites ASE
    is measured on. It is the systematic error allele-specific expression is most exposed to.

    So counts are re-derived here from the WASP BAM with the failing reads removed. mpileup
    rather than re-calling: the genotypes are already decided by module 02 and are not being
    revisited -- only the depths behind them are recounted from unbiased reads, at the sites
    that sample is heterozygous at and nowhere else.
    """
    input:
        bam=RESULTS / "align/wasp/{sample}.wasp.bam",
        bai=RESULTS / "align/wasp/{sample}.wasp.bam.bai",
        vcf=RESULTS / "variants/joint.filtered.vcf.gz",
        tbi=RESULTS / "variants/joint.filtered.vcf.gz.tbi",
        fasta=REF_FASTA,
        fai=REF_FAI,
    output:
        counts=ASE / "wasp_counts/{sample}.tsv.gz",
    params:
        min_mapq=lambda w: int(CFG.get("variants.min_mapq", 255)),
        min_baseq=lambda w: int(CFG.get("variants.min_baseq", 20)),
        max_depth=lambda w: int(CFG.get("variants.max_depth", 8000)),
    threads: lambda w: threads_for("ase.threads", 2)
    log:
        log("ase_wasp_pileup", sample="{sample}"),
    benchmark:
        bench("ase_wasp_pileup", sample="{sample}")
    conda:
        "../envs/bcftools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        set -euo pipefail
        source "$HACHLAFA_LIB/common.sh"
        hl_section "WASP-filtered allele counts {wildcards.sample}"
        mkdir -p "$(dirname {output.counts:q})"

        SITES=$(mktemp); FILTERED=$(mktemp -u --suffix=.bam)
        hl_cleanup_on_exit "$SITES" "$FILTERED" "$FILTERED.bai"

        # The sites this sample is heterozygous at, and only those. Restricting the pileup is
        # what keeps this cheap: a genome-wide mpileup per sample would cost more than the
        # alignment did.
        bcftools query -s {wildcards.sample:q} -i 'GT="het"'             -f '%CHROM	%POS
' {input.vcf:q} > "$SITES"
        N=$(wc -l < "$SITES" || echo 0)
        hl_log "{wildcards.sample}: ${{N}} heterozygous site(s) to recount"
        if [ "$N" -eq 0 ]; then
            # An empty table is the correct output, not a failure: a sample with no
            # heterozygous call contributes nothing to ASE either way.
            printf 'chrom	pos	ref_count	alt_count
' | gzip -c > {output.counts:q}
            hl_log "no heterozygous sites; wrote an empty count table"
            exit 0
        fi

        # vW:i:1 is STAR's "this read survived the allele swap". Anything else failed it, and
        # a read with no vW tag never overlapped a variant so cannot inform a het site.
        # samtools' filter expression is used rather than a grep on the text stream, so the
        # BAM is never decompressed to SAM.
        samtools view -@ {threads} -b -e '[vW]==1' -o "$FILTERED" {input.bam:q}
        samtools index -@ {threads} "$FILTERED"
        KEPT=$(samtools view -c "$FILTERED")
        TOTAL=$(samtools view -c {input.bam:q})
        hl_log "reads passing WASP: ${{KEPT}} of ${{TOTAL}}"

        # -B disables BAQ: it is a realignment-based recalibration that would reintroduce a
        # reference preference at exactly the sites this rule exists to de-bias.
        bcftools mpileup -B -q {params.min_mapq} -Q {params.min_baseq}             -d {params.max_depth} -a AD -f {input.fasta:q} -T "$SITES"             -Ou "$FILTERED"           | bcftools query -f '%CHROM	%POS[	%AD]
'           | awk 'BEGIN{{FS=OFS="	"; print "chrom","pos","ref_count","alt_count"}}
                 {{split($3, a, ","); print $1, $2, (a[1]==""?0:a[1]), (a[2]==""?0:a[2])}}'           | gzip -c > {output.counts:q}

        M=$(zcat {output.counts:q} | tail -n +2 | wc -l)
        hl_log "recounted ${{M}} site(s) from WASP-filtered reads"
        hl_check_outputs {output.counts:q}
        """


rule ase_allele_counts:
    """Extract per-sample allele counts at heterozygous sites.

    Counts come from FORMAT/AD in the joint call set, which is why the variants
    module is required to emit it: recovering allele depths afterwards would mean
    re-reading every alignment.
    """
    input:
        vcf=RESULTS / "variants/joint.filtered.vcf.gz",
        tbi=RESULTS / "variants/joint.filtered.vcf.gz.tbi",
        feasibility=RESULTS / "genotype_qc/feasibility.tsv",
        samples=CFG["samples"],
        # Optional: present only when a WASP pass ran. Absent, the counts come from the joint
        # call set and are reported as uncorrected.
        wasp_counts=lambda w: _wasp_pileups(),
    output:
        counts=ASE / "allele_counts.tsv.gz",
        report=ASE / "allele_count_summary.tsv",
    params:
        group_by=lambda w: list(CFG.get("design.group_by") or []),
        min_total=lambda w: int(CFG.get("ase.min_total_count", 20)),
        min_allele=lambda w: int(CFG.get("ase.min_allele_count", 3)),
        wasp_bam_dir=lambda w: str(RESULTS / "align/wasp"),
        wasp_count_dir=lambda w: str(ASE / "wasp_counts"),
    log:
        log("ase_allele_counts"),
    benchmark:
        bench("ase_allele_counts")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/ase_allele_counts.R"


rule ase_test:
    """Test each site and gene for allelic imbalance.

    Reports per-site and per-gene results separately: a single site can be
    imbalanced by a local artefact, whereas consistent imbalance across several
    sites in one gene is much harder to explain that way.
    """
    input:
        counts=ASE / "allele_counts.tsv.gz",
        gtf=lambda w: CFG.get("reference.gtf"),
    output:
        sites=ASE / "ase_sites.tsv.gz",
        genes=ASE / "ase_genes.tsv",
        summary=ASE / "ase_summary.tsv",
    params:
        test=lambda w: str(CFG.get("ase.test", "betabinomial")),
        fdr=lambda w: float(CFG.get("ase.fdr", 0.05)),
        min_sites_per_gene=lambda w: int(CFG.get("ase.min_sites_per_gene", 1)),
        style=STYLE,
        mito=lambda w: CFG.get("reference.mito_contig", "chrM"),
    log:
        log("ase_test"),
    benchmark:
        bench("ase_test")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/ase_test.R"
