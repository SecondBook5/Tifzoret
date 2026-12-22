# =============================================================================
# Module 00 — reference preparation
# =============================================================================
# The alignments are the fixed input, so the reference is harmonised to match
# THEIR contig convention rather than the reverse. Getting this backwards is a
# common and expensive mistake: a caller handed a reference whose contig names
# disagree with the BAM either refuses to run or, worse, silently calls nothing
# on the contigs it cannot match.
#
# Only naming is changed. Sequence is copied byte for byte, and the rule asserts
# that the harmonised index agrees with the alignment header on every shared
# contig name AND length before anything downstream is allowed to use it.
# =============================================================================


rule reference_harmonise_fasta:
    """Rewrite reference FASTA contig names into the alignment convention.

    Ensembl distributes primary assemblies as `1..19,X,Y,MT` plus scaffolds;
    GENCODE and UCSC use `chr1..chr19,chrX,chrY,chrM` with scaffolds unchanged.
    The underlying sequence is identical, so only the header line is touched.
    """
    input:
        fasta=lambda w: CFG.get("reference.fasta"),
    output:
        fasta=REF_FASTA,
    params:
        style=STYLE,
        mito=lambda w: CFG.get("reference.mito_contig", "chrM"),
    log:
        log("reference_harmonise_fasta"),
    benchmark:
        bench("reference_harmonise_fasta")
    conda:
        "../envs/samtools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        set -euo pipefail

        if [ "{params.style}" = "ucsc" ]; then
            # Prefix bare chromosome names; rename MT; leave scaffolds untouched.
            awk -v mito="{params.mito}" '
                /^>/ {{
                    name = substr($1, 2)
                    rest = (length($0) > length($1)) ? substr($0, length($1) + 1) : ""
                    if (name == "MT" || name == "M") {{ name = mito }}
                    else if (name ~ /^([0-9]+|X|Y)$/) {{ name = "chr" name }}
                    print ">" name rest
                    next
                }}
                {{ print }}
            ' {input.fasta:q} > {output.fasta:q}
        else
            awk '
                /^>/ {{
                    name = substr($1, 2)
                    rest = (length($0) > length($1)) ? substr($0, length($1) + 1) : ""
                    sub(/^chr/, "", name)
                    if (name == "M") {{ name = "MT" }}
                    print ">" name rest
                    next
                }}
                {{ print }}
            ' {input.fasta:q} > {output.fasta:q}
        fi
        """


rule reference_index_fasta:
    """Index the harmonised FASTA."""
    input:
        fasta=REF_FASTA,
    output:
        fai=REF_FAI,
    log:
        log("reference_index_fasta"),
    conda:
        "../envs/samtools.yaml"
    shell:
        "samtools faidx {input.fasta:q} 2> {log:q}"


rule reference_verify_against_alignments:
    """Fail loudly if the harmonised reference disagrees with the alignments.

    Compares the reference index with one alignment header and requires that
    every contig shared by name has an identical length, and that the alignment
    declares no contig the reference lacks. A length mismatch means the two were
    built from different assemblies, which no amount of renaming can reconcile.
    """
    input:
        fai=REF_FAI,
        bam=lambda w: sample_bams()[0],
    output:
        report=RESULTS / "reference/contig_concordance.tsv",
    params:
        style=STYLE,
    log:
        log("reference_verify_against_alignments"),
    conda:
        "../envs/samtools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        set -euo pipefail
        mkdir -p $(dirname {output.report:q})

        samtools view -H "{input.bam}" \
          | awk '$1=="@SQ"{{n="";l="";for(i=2;i<=NF;i++){{if($i~/^SN:/)n=substr($i,4);if($i~/^LN:/)l=substr($i,4)}};print n"\t"l}}' \
          | sort -k1,1 > bam_sq.tmp
        cut -f1,2 {input.fai:q} | sort -k1,1 > ref_sq.tmp

        join -t$'\t' -j1 ref_sq.tmp bam_sq.tmp > shared.tmp || true
        n_shared=$(wc -l < shared.tmp)
        n_bad=$(awk -F'\t' '$2!=$3' shared.tmp | wc -l)
        n_bam_only=$(comm -13 <(cut -f1 ref_sq.tmp) <(cut -f1 bam_sq.tmp) | wc -l)

        {{
          printf 'metric\tvalue\n'
          printf 'reference_contigs\t%s\n' "$(wc -l < ref_sq.tmp)"
          printf 'alignment_contigs\t%s\n' "$(wc -l < bam_sq.tmp)"
          printf 'shared_by_name\t%s\n' "$n_shared"
          printf 'length_mismatches\t%s\n' "$n_bad"
          printf 'alignment_only_contigs\t%s\n' "$n_bam_only"
        }} > {output.report:q}

        if [ "$n_bad" -ne 0 ]; then
            echo "FATAL: $n_bad contig(s) shared by name differ in length." >&2
            awk -F'\t' '$2!=$3 {{printf "  %s: reference=%s alignment=%s\n",$1,$2,$3}}' shared.tmp >&2
            echo "The reference and the alignments come from different assemblies." >&2
            exit 1
        fi
        if [ "$n_bam_only" -ne 0 ]; then
            echo "FATAL: the alignments declare $n_bam_only contig(s) absent from the reference:" >&2
            comm -13 <(cut -f1 ref_sq.tmp) <(cut -f1 bam_sq.tmp) | sed 's/^/  /' >&2
            echo "Check reference.contig_style (currently {params.style})." >&2
            exit 1
        fi
        echo "OK: $n_shared contigs agree on name and length; no alignment-only contigs."
        rm -f bam_sq.tmp ref_sq.tmp shared.tmp
        """


rule reference_harmonise_gtf:
    """Harmonise the annotation's contig names, then sort, compress and index it.

    `REF_GTF` was declared in common.smk with nothing producing it, so any rule that
    named it as an input failed with a missing-input error rather than building it.
    It exists for two consumers: VEP can annotate directly from a GTF plus a FASTA,
    which removes a multi-gigabyte cache download, and the alignment module needs the
    same harmonisation, which it currently redoes inline into a temporary file.

    VEP requires the GTF sorted by position, bgzip-compressed and tabix-indexed, so
    that is what this produces rather than a bare copy.
    """
    input:
        gtf=lambda w: CFG.get("reference.gtf"),
    output:
        gtf=REF_GTF,
        tbi=str(REF_GTF) + ".tbi",
    params:
        style=STYLE,
        mito=lambda w: CFG.get("reference.mito_contig", "chrM"),
    log:
        log("reference_harmonise_gtf"),
    benchmark:
        bench("reference_harmonise_gtf")
    conda:
        "../envs/samtools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "harmonise annotation"
        mkdir -p "$(dirname {output.gtf:q})"

        READER=cat
        case "{input.gtf}" in *.gz) READER=zcat ;; esac

        # Only the contig name is touched; every other field is passed through, so the
        # annotation stays byte-identical in content.
        $READER {input.gtf:q} \
          | awk -v style="{params.style}" -v mito="{params.mito}" 'BEGIN{{FS=OFS="\t"}}
              /^#/ {{ print; next }}
              {{
                  if (style == "ucsc") {{
                      if ($1 == "MT" || $1 == "M") $1 = mito
                      else if ($1 ~ /^([0-9]+|X|Y)$/) $1 = "chr" $1
                  }} else {{
                      sub(/^chr/, "", $1); if ($1 == "M") $1 = "MT"
                  }}
                  print
              }}' \
          | grep -v '^#' \
          | sort -k1,1 -k4,4n \
          | bgzip -c > {output.gtf:q}

        tabix -p gff -f {output.gtf:q}
        hl_check_outputs {output.gtf:q} {output.tbi:q}
        hl_log "annotation: $(zcat {output.gtf:q} | wc -l) feature lines"
        hl_log "contigs: $(tabix -l {output.gtf:q} | tr '\n' ' ')"
        """


rule reference_gene_annotation:
    """Extract gene id, symbol and locus from the harmonised GTF.

    WHY THIS EXISTS. Every table that names a gene -- the QTL scans, gene_evidence,
    between_cell_gene_effects -- declares a `symbol` column, and every one of them was
    writing NA into it, because no step ever mapped an Ensembl gene id to a gene name. The
    consequence was not cosmetic: a Manhattan plot labelled ENSMUSG00000031852 instead of
    the gene, and a reader could not tell which gene a hit was without a separate lookup.

    Extracted with awk rather than in R because a mouse GTF is over a gigabyte and parsing it
    per-figure would cost more than the rest of module 12 combined; here it happens once.
    """
    input:
        gtf=REF_GTF,
    output:
        tsv=GENE_ANNOTATION,
    log:
        log("reference_gene_annotation"),
    conda:
        "../envs/bedtools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        set -euo pipefail
        source "$HACHLAFA_LIB/common.sh"
        hl_section "gene annotation"
        mkdir -p "$(dirname {output.tsv:q})"

        # gene_name is optional in the GTF spec, so a gene without one keeps its id as its
        # name rather than becoming an empty cell that reads as missing data downstream.
        {{
          printf 'gene_id\tgene_name\tchrom\tstart\tend\tbiotype\n'
          zcat {input.gtf:q} \
            | awk 'BEGIN{{FS=OFS="\t"}}
                   /^#/ {{ next }}
                   $3 == "gene" {{
                       id = ""; nm = ""; bt = ""
                       if (match($9, /gene_id "[^"]*"/))
                           id = substr($9, RSTART + 9, RLENGTH - 10)
                       if (match($9, /gene_name "[^"]*"/))
                           nm = substr($9, RSTART + 11, RLENGTH - 12)
                       if (match($9, /gene_biotype "[^"]*"/))
                           bt = substr($9, RSTART + 14, RLENGTH - 15)
                       if (id == "") next
                       if (nm == "") nm = id
                       print id, nm, $1, $4, $5, bt
                   }}'
        }} | gzip -c > {output.tsv:q}

        n=$(zcat {output.tsv:q} | tail -n +2 | wc -l)
        hl_log "$n genes annotated"
        [ "$n" -gt 0 ] || hl_die "no genes extracted from {input.gtf}" \
            "check that the GTF has feature type 'gene' in column 3"
        """


rule reference_target_intervals:
    """Build the interval set variant calling is restricted to.

    RNA coverage is concentrated in a few percent of the genome, so calling
    genome-wide wastes almost all of the compute on positions with no reads.
    Exonic intervals are padded to retain variants just outside annotated
    boundaries, then merged so overlapping transcripts are not visited twice.
    """
    input:
        gtf=lambda w: CFG.get("reference.gtf"),
        fai=REF_FAI,
    output:
        bed=TARGET_BED,
        tbi=str(TARGET_BED) + ".tbi",
    params:
        feature=lambda w: {"exons": "exon", "genes": "gene"}.get(
            str(CFG.get("variants.target", "exons")), "exon"
        ),
        padding=lambda w: int(CFG.get("variants.target_padding", 100)),
        style=STYLE,
        mito=lambda w: CFG.get("reference.mito_contig", "chrM"),
    log:
        log("reference_target_intervals"),
    benchmark:
        bench("reference_target_intervals")
    conda:
        "../envs/bedtools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        set -euo pipefail
        mkdir -p $(dirname {output.bed:q})

        # GTF is 1-based inclusive; BED is 0-based half-open.
        case {input.gtf:q} in
            *.gz) reader=gzip ;;
            *) reader=cat ;;
        esac
        read_annotation() {{
            if [ "$reader" = gzip ]; then gzip -dc -- {input.gtf:q}; else cat -- {input.gtf:q}; fi
        }}
        read_annotation | awk -v feat="{params.feature}" -v pad={params.padding} -v style="{params.style}" \
            -v mito="{params.mito}" 'BEGIN{{FS=OFS="\t"}}
            # first file is the FASTA index: record contig lengths so padded
            # intervals can be clamped without a second tool
            NR == FNR {{ len[$1] = $2; next }}
            /^#/ {{ next }}
            $3 == feat {{
                c = $1
                if (style == "ucsc") {{
                    if (c == "MT" || c == "M") c = mito
                    else if (c ~ /^([0-9]+|X|Y)$/) c = "chr" c
                }} else {{
                    sub(/^chr/, "", c); if (c == "M") c = "MT"
                }}
                if (!(c in len)) next          # contig absent from the reference
                s = $4 - 1 - pad; if (s < 0) s = 0
                e = $5 + pad;     if (e > len[c]) e = len[c]
                if (e > s) print c, s, e
            }}' {input.fai:q} - \
          | sort -k1,1 -k2,2n \
          | bedtools merge -i - \
          | bgzip -c > {output.bed:q}

        tabix -p bed {output.bed:q}

        n=$(zcat {output.bed:q} | wc -l)
        bp=$(zcat {output.bed:q} | awk '{{t += $3 - $2}} END {{print t+0}}')
        if [ "$n" -eq 0 ]; then
            echo "No target intervals match the reference; check the GTF build and contig names." >&2
            exit 1
        fi
        echo "target intervals: $n covering $bp bp"
        """
