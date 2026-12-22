# =============================================================================
# Module 01 — splice-aware alignment
# =============================================================================
# Two passes, and the reason for the second is the whole point of the module.
#
# PASS 1 aligns reads to produce the alignments everything else consumes. It is
# splice-aware, which is what supplied DNA-mode BAMs are not: without N-CIGAR
# records there are no junction reads, so splice-junction, exon-usage and
# transcript-usage analysis are impossible at any depth.
#
# PASS 2 re-aligns with WASP filtering, and exists solely to make allele-specific
# expression defensible. Reference-mapping bias is the central hazard in ASE: a
# read carrying the alternate allele has one more mismatch to the reference than
# its reference-allele counterpart, so it maps slightly less readily, and the
# reference allele appears over-expressed at every heterozygous site. The bias is
# systematic, is of the same order as real allelic imbalance, and cannot be
# removed by filtering the finished pileup. WASP swaps the alleles in each read
# overlapping a heterozygous site, re-maps, and discards reads that do not return
# to the same position — the only way to detect the bias is to re-run the mapping.
#
# The passes are separate rules rather than an internal loop because pass 2 needs
# the heterozygous sites, which are only known after pass 1 has been called. The
# resulting dependency chain is acyclic:
#
#   pass 1 -> variants -> pass 2 (WASP) -> ase
# =============================================================================

STAR_INDEX = RESOURCES / f"star/{BUILD}.{STYLE}.sjdb{CFG.get('align.sjdb_overhang', 100)}"
ALIGN = RESULTS / "align"


def _fastq_arg(sample, read):
    """Return STAR's comma-separated read list for one sample and read end.

    Lane splits live inside the sample-sheet cell rather than in the DAG, so a
    sample remains one job however many lanes it was sequenced across.
    """
    column = "fastq_1" if read == 1 else "fastq_2"
    if column not in SAMPLES.table.columns:
        return ""
    try:
        paths = SAMPLES.paths_for(sample, column)
    except Exception:
        return ""
    return ",".join(str(p) for p in paths)


def _all_fastqs(wildcards):
    """Every read file for a sample, as rule inputs so staleness is tracked."""
    out = []
    for column in ("fastq_1", "fastq_2"):
        if column in SAMPLES.table.columns:
            try:
                out += [str(p) for p in SAMPLES.paths_for(wildcards.sample, column)]
            except Exception:
                pass
    return out


rule align_star_index:
    """Build the STAR genome index.

    `sjdbOverhang` should be read length minus one; it sets how much sequence
    flanks each annotated junction in the index, and a value well below the read
    length costs junction sensitivity precisely where splicing is measured.
    """
    input:
        fasta=REF_FASTA,
        fai=REF_FAI,
        gtf=lambda w: CFG.get("reference.gtf"),
    output:
        directory(STAR_INDEX),
    params:
        overhang=lambda w: int(CFG.get("align.sjdb_overhang", 100)),
        sparse=lambda w: int(CFG.get("align.genome_sa_sparse", 1)),
        sa_nbases=lambda w: CFG.get("align.genome_sa_index_nbases") or 0,
        style=STYLE,
        mito=lambda w: CFG.get("reference.mito_contig", "chrM"),
    threads: lambda w: threads_for("align.threads", 8)
    resources:
        mem_mb=lambda w, attempt: 40000 * attempt,
    log:
        log("align_star_index"),
    benchmark:
        bench("align_star_index")
    conda:
        "../envs/star.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "STAR index"
        hl_tool_version STAR

        # The GTF must use the same contig names as the FASTA, and the supplied
        # annotation is Ensembl-named while the alignments are UCSC-named.
        GTF=$(mktemp --suffix=.gtf)
        hl_cleanup_on_exit "$GTF"
        awk -v style="{params.style}" -v mito="{params.mito}" 'BEGIN{{FS=OFS="\t"}}
            /^#/ {{ print; next }}
            {{
                if (style == "ucsc") {{
                    if ($1 == "MT" || $1 == "M") $1 = mito
                    else if ($1 ~ /^([0-9]+|X|Y)$/) $1 = "chr" $1
                }} else {{
                    sub(/^chr/, "", $1); if ($1 == "M") $1 = "MT"
                }}
                print
            }}' {input.gtf:q} > "$GTF"
        hl_log "harmonised GTF: $(grep -vc '^#' "$GTF") feature lines"

        # --genomeSAindexNbases MUST scale with the genome. STAR's default of 14
        # assumes a mammalian assembly; on a small reference the pre-index exceeds
        # the genome itself and STAR either dies or writes an index that maps
        # nothing. The documented rule is min(14, log2(length)/2 - 1), computed
        # here from the index so a fixture, a virus or a single chromosome works
        # without the caller having to know this.
        GLEN=$(awk '{{s+=$2}} END{{print s}}' {input.fai:q})
        SA_NBASES={params.sa_nbases}
        if [ "$SA_NBASES" -le 0 ]; then
            SA_NBASES=$(awk -v L="$GLEN" 'BEGIN{{
                n = int(log(L)/log(2)/2 - 1)
                if (n > 14) n = 14
                if (n < 2) n = 2
                print n
            }}')
            hl_log "genome $GLEN bp -> --genomeSAindexNbases $SA_NBASES (derived)"
        else
            hl_log "genome $GLEN bp -> --genomeSAindexNbases $SA_NBASES (configured)"
        fi

        # sjdbOverhang above the read length is wasted index; below it costs
        # junction sensitivity. Warn rather than adjust, because only the caller
        # knows the read length they intend.
        if [ "{params.overhang}" -gt 300 ]; then
            hl_log "note: sjdbOverhang {params.overhang} is unusually large"
        fi

        mkdir -p {output:q}
        STAR --runMode genomeGenerate \
             --runThreadN {threads} \
             --genomeDir {output:q} \
             --genomeFastaFiles {input.fasta:q} \
             --sjdbGTFfile "$GTF" \
             --sjdbOverhang {params.overhang} \
             --genomeSAsparseD {params.sparse} \
             --genomeSAindexNbases "$SA_NBASES" \
             --outFileNamePrefix "{output}/_"

        hl_check_outputs "{output}/SA" "{output}/Genome" "{output}/sjdbList.out.tab"
        rm -f "$GTF"
        """


rule align_star:
    """Pass 1: splice-aware alignment, coordinate-sorted.

    Two-pass junction discovery is enabled because novel junctions in one sample
    should inform every sample: `--twopassMode Basic` re-indexes on the junctions
    found in the first pass, which materially improves the sensitivity that
    splice-usage analysis depends on.
    """
    input:
        index=STAR_INDEX,
        reads=_all_fastqs,
    output:
        bam=ALIGN / "{sample}.bam",
        bai=ALIGN / "{sample}.bam.bai",
        sj=ALIGN / "{sample}.SJ.out.tab",
        star_log=ALIGN / "{sample}.Log.final.out",
    params:
        r1=lambda w: _fastq_arg(w.sample, 1),
        r2=lambda w: _fastq_arg(w.sample, 2),
        prefix=lambda w: str(ALIGN / f"{w.sample}."),
        extra=lambda w: str(CFG.get("align.extra", "")),
        markdup=lambda w: bool(CFG.get("align.mark_duplicates", True)),
    threads: lambda w: threads_for("align.threads", 8)
    resources:
        mem_mb=lambda w, attempt: 40000 * attempt,
    log:
        log("align_star", sample="{sample}"),
    benchmark:
        bench("align_star", sample="{sample}")
    conda:
        "../envs/star.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "align {wildcards.sample}"
        hl_tool_version STAR

        [ -n "{params.r1}" ] || hl_die "no fastq_1 for sample {wildcards.sample}" \
            "add the column, or switch input_mode to bam"

        # Read-group SM must be the analysis-facing sample name, so that variant
        # calling needs no later reheadering.
        STAR --runThreadN {threads} \
             --genomeDir {input.index:q} \
             --readFilesIn {params.r1:q} {params.r2:q} \
             --readFilesCommand zcat \
             --twopassMode Basic \
             --outSAMtype BAM SortedByCoordinate \
             --outSAMattributes NH HI AS nM NM MD \
             --outSAMattrRGline ID:{wildcards.sample} SM:{wildcards.sample} LB:{wildcards.sample} PL:ILLUMINA \
             --outSAMunmapped Within \
             --outFileNamePrefix "{params.prefix}" \
             {params.extra}

        RAW="{params.prefix}Aligned.sortedByCoord.out.bam"
        hl_require_file "$RAW" "STAR output"

        if [ "{params.markdup}" = "True" ]; then
            hl_log "marking duplicates"
            samtools markdup -@ {threads} --no-PG "$RAW" {output.bam:q}
            rm -f "$RAW"
        else
            mv -f "$RAW" {output.bam:q}
        fi

        samtools index -@ {threads} {output.bam:q}

        # STAR names these `<prefix>SJ.out.tab` and `<prefix>Log.final.out`, and the
        # rule declares its outputs with exactly those names, so they are already in
        # place. Moving them would be `mv x x`, which fails -- the reason this is a
        # comment rather than a command.
        hl_require_file {output.sj:q} "STAR splice junctions"
        hl_require_file {output.star_log:q} "STAR final log"

        rm -rf "{params.prefix}_STARpass1" "{params.prefix}_STARgenome" \
               "{params.prefix}Log.progress.out" "{params.prefix}Log.out" \
               "{params.prefix}Log.std.out"

        hl_check_outputs {output.bam:q} {output.bai:q} {output.sj:q} {output.star_log:q}
        # Matched with `$0 ~ "..."` rather than a /regex/ literal: an awk pattern
        # beginning with a slash is indistinguishable from an absolute path to a
        # reader and to the workflow linter alike.
        PCT=$(awk -F'|' '$0 ~ "Uniquely mapped reads %" {{gsub(/[ \t]/,"",$2); print $2; exit}}' \
              {output.star_log:q})
        hl_log "uniquely mapped: ${{PCT}}"
        """


rule align_het_sites:
    """Extract per-sample heterozygous sites for the WASP pass.

    STAR needs a single-sample VCF of heterozygous genotypes; sites that are
    homozygous carry no allelic information and would only slow the pass.
    """
    input:
        vcf=RESULTS / "variants/joint.filtered.vcf.gz",
        tbi=RESULTS / "variants/joint.filtered.vcf.gz.tbi",
    output:
        vcf=ALIGN / "wasp/{sample}.het.vcf",
    log:
        log("align_het_sites", sample="{sample}"),
    conda:
        "../envs/bcftools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        mkdir -p "$(dirname {output.vcf:q})"

        # TWO STAGES, BECAUSE -s AND -i IN ONE CALL DO NOT MEAN WHAT THEY LOOK LIKE. With both
        # on one bcftools view, the expression is evaluated against the record as a whole rather
        # than against the subset, so a site heterozygous in ANY sample was emitted with this
        # sample's genotype written as 0/0. The file then had rows in it and no heterozygous
        # genotype, and STAR aborted with "could not find any SNPs in VCF file" -- while the
        # line-count guard below saw 27 rows and concluded all was well. Subset first, then
        # filter what the subset actually contains.
        bcftools view -s {wildcards.sample} --types snps -m2 -M2 -Ou {input.vcf:q} \
          | bcftools view -i 'GT="het"' -Ov -o {output.vcf:q}

        # COUNTED AS HETEROZYGOUS GENOTYPES, NOT AS LINES. The distinction is the whole of the
        # bug above: a row is not evidence that this sample is heterozygous at it.
        N=$(bcftools query -i 'GT="het"' -f '%POS\n' {output.vcf:q} 2>/dev/null | wc -l || true)
        hl_log "{wildcards.sample}: ${{N}} heterozygous SNPs for WASP"
        # Zero is legitimate for an inbred line; align_star_wasp skips the pass for such a
        # sample rather than letting STAR abort, so this rule reports rather than fails.
        [ "$N" -gt 0 ] || hl_log "note: no heterozygous sites; the WASP pass will be skipped"
        """


rule align_star_wasp:
    """Pass 2: re-align with WASP tags so ASE can be corrected for mapping bias.

    Emits `vW`, which flags each read as passing or failing the allele-swap
    re-mapping test. Only vW==1 reads may be counted for allele-specific
    expression; everything else is measurably biased.

    A SAMPLE WITH NO HETEROZYGOUS SITE CANNOT BE WASP-CORRECTED, and STAR does not treat that
    as a no-op: `--waspOutputMode SAMtag` with a VCF carrying no SNPs exits with
    "FATAL INPUT FILE ERROR: could not find any SNPs in VCF file". The het-extraction rule
    above already logs that zero is legitimate for an inbred line and declines to fail -- and
    then this rule failed anyway, taking the whole run down. That is not hypothetical: it is
    what the toy fixture does, which plants no heterozygous genotype on purpose, and it is why
    this path had never run under test.

    So the pass is skipped for such a sample and the first-pass alignment is placed at the
    output path instead. The first-pass BAM carries no `vW` tag, so the recount in module 06
    finds no passing read, produces an empty count table, and the reported corrected fraction
    stays 0. Nothing downstream can mistake an uncorrected sample for a corrected one, because
    the absence of the tag is the same signal either way.
    """
    input:
        index=STAR_INDEX,
        reads=_all_fastqs,
        het=ALIGN / "wasp/{sample}.het.vcf",
        pass1=ALIGN / "{sample}.bam",
        pass1_bai=ALIGN / "{sample}.bam.bai",
    output:
        bam=ALIGN / "wasp/{sample}.wasp.bam",
        bai=ALIGN / "wasp/{sample}.wasp.bam.bai",
    params:
        r1=lambda w: _fastq_arg(w.sample, 1),
        r2=lambda w: _fastq_arg(w.sample, 2),
        prefix=lambda w: str(ALIGN / f"wasp/{w.sample}.wasp."),
    threads: lambda w: threads_for("align.threads", 8)
    resources:
        mem_mb=lambda w, attempt: 40000 * attempt,
    log:
        log("align_star_wasp", sample="{sample}"),
    benchmark:
        bench("align_star_wasp", sample="{sample}")
    conda:
        "../envs/star.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "WASP pass {wildcards.sample}"

        # Heterozygous GENOTYPES, not lines -- see the note in align_het_sites. Counting lines
        # here is what let a VCF full of homozygous rows reach STAR and kill the run.
        NHET=$(bcftools query -i 'GT="het"' -f '%POS\n' {input.het:q} 2>/dev/null | wc -l || true)
        if [ "$NHET" -eq 0 ]; then
            hl_log "{wildcards.sample}: no heterozygous SNP, so there is nothing for the" \
                   "allele swap to act on; STAR aborts on an empty variant VCF rather than" \
                   "treating it as a no-op, so the first-pass alignment is used instead"
            hl_log "{wildcards.sample}: this sample will be reported as NOT WASP-corrected"
            cp -f {input.pass1:q} {output.bam:q}
            samtools index -@ {threads} {output.bam:q}
            hl_check_outputs {output.bam:q} {output.bai:q}
            exit 0
        fi
        hl_log "{wildcards.sample}: ${{NHET}} heterozygous SNP(s) for the allele swap"

        STAR --runThreadN {threads} \
             --genomeDir {input.index:q} \
             --readFilesIn {params.r1:q} {params.r2:q} \
             --readFilesCommand zcat \
             --outSAMtype BAM SortedByCoordinate \
             --waspOutputMode SAMtag \
             --varVCFfile {input.het:q} \
             --outSAMattributes NH HI AS nM NM MD vA vG vW \
             --outSAMattrRGline ID:{wildcards.sample} SM:{wildcards.sample} LB:{wildcards.sample} PL:ILLUMINA \
             --outFileNamePrefix "{params.prefix}"

        mv -f "{params.prefix}Aligned.sortedByCoord.out.bam" {output.bam:q}
        samtools index -@ {threads} {output.bam:q}
        rm -rf "{params.prefix}_STARgenome" "{params.prefix}Log.progress.out"

        hl_check_outputs {output.bam:q} {output.bai:q}
        PASS=$(samtools view {output.bam:q} 2>/dev/null | head -200000 | grep -c 'vW:i:1' || true)
        hl_log "reads passing WASP in first 200k: ${{PASS}}"
        """


rule align_qc:
    """Collect alignment QC, including the junction counts that gate splicing."""
    input:
        bams=expand(str(ALIGN / "{sample}.bam"), sample=SAMPLES.names),
        logs=expand(str(ALIGN / "{sample}.Log.final.out"), sample=SAMPLES.names),
        sjs=expand(str(ALIGN / "{sample}.SJ.out.tab"), sample=SAMPLES.names),
    output:
        qc=ALIGN / "alignment_qc.tsv",
    params:
        samples=SAMPLES.names,
    log:
        log("align_qc"),
    conda:
        "../envs/samtools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "alignment QC"
        mkdir -p "$(dirname {output.qc:q})"

        {{
          printf 'sample\tinput_reads\tuniquely_mapped\tuniquely_mapped_pct\t'
          printf 'multi_mapped_pct\tsplices_total\tsplices_annotated\tjunctions_observed\n'
          for s in {params.samples}; do
            L="$(dirname {output.qc:q})/${{s}}.Log.final.out"
            J="$(dirname {output.qc:q})/${{s}}.SJ.out.tab"
            get() {{ awk -F'|' -v k="$1" '$0 ~ k {{gsub(/[ \t%]/,"",$2); print $2; exit}}' "$L"; }}
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
              "$s" \
              "$(get 'Number of input reads')" \
              "$(get 'Uniquely mapped reads number')" \
              "$(get 'Uniquely mapped reads %')" \
              "$(get '% of reads mapped to multiple loci')" \
              "$(get 'Number of splices: Total')" \
              "$(get 'Number of splices: Annotated')" \
              "$(wc -l < "$J")"
          done
        }} > {output.qc:q}

        hl_check_outputs {output.qc:q}
        column -t -s$'\t' {output.qc:q} >&2
        """
