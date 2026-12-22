# =============================================================================
# Module 03 — genotype QC, population structure, and feasibility gating
# =============================================================================
# Generalises the QC sequence from AS.410.713 lab 02 (marker and sample
# filtering, IBD relationship verification) and lab 03 / HW 2 (MDS-based
# population structure) from a family-based human cohort to any cohort, and adds
# the step those labs did not need: deciding what the observed genotypes make
# possible.
#
# THIS MODULE IS THE FEASIBILITY GATE. Two downstream modules cannot be planned
# statically because their requirements are properties of the data:
#
#   ASE  needs heterozygous sites. Inbred lines may have essentially none, in
#        which case allele-specific analysis is not underpowered — it is
#        undefined, and must be refused rather than attempted.
#   QTL  needs variants that segregate WITHIN a design cell. A variant fixed
#        different between cells is collinear with cell membership, so testing
#        it restates the group difference instead of discovering an association.
#
# Both are measured here and written to feasibility.tsv, which the ASE and QTL
# rules read before doing anything.
# =============================================================================

PLINK_PREFIX = RESULTS / "genotype_qc/plink/cohort"


def _plink_prefix(_wildcards, input=None, output=None):
    """Derive PLINK's ``--out`` prefix from the .bed path the rule declares.

    PLINK writes a family of files sharing one prefix, so the prefix has to be
    passed as a bare string while Snakemake tracks the individual files. Deriving it
    from the declared path rather than repeating the constant makes the two provably
    the same thing: a rule cannot end up writing to a prefix it does not also claim
    as an output.
    """
    bed = (output.bed if output and hasattr(output, "bed") else None) or input.bed
    return str(Path(bed).with_suffix(""))
GT_QC = RESULTS / "genotype_qc"


def _n_autosomes():
    """Return the autosome count PLINK must be told about.

    PLINK assumes a human chromosome set. Mouse has 19 autosomes, and passing
    the wrong count silently reassigns chromosomes rather than erroring, so the
    value is derived from the reference rather than defaulted.
    """
    declared = CFG.get("reference.autosomes")
    if declared:
        return sum(1 for c in declared if str(c).replace("chr", "").isdigit())
    species = str(CFG.get("reference.species", "")).lower()
    return 19 if species.startswith("mus") else 22


rule genotype_qc_to_plink:
    """Convert the filtered joint VCF into PLINK binary format.

    Variant IDs are rebuilt as chrom:pos:ref:alt because VCFs from RNA calling
    frequently carry '.' in the ID column, and PLINK silently collapses
    duplicate IDs, which would merge unrelated sites.
    """
    input:
        vcf=RESULTS / "variants/joint.filtered.vcf.gz",
        tbi=RESULTS / "variants/joint.filtered.vcf.gz.tbi",
    output:
        bed=f"{PLINK_PREFIX}.bed",
        bim=f"{PLINK_PREFIX}.bim",
        fam=f"{PLINK_PREFIX}.fam",
    params:
        prefix=_plink_prefix,
        chr_set=_n_autosomes(),
    threads: lambda w: threads_for("genotype_qc.threads", 4)
    log:
        log("genotype_qc_to_plink"),
    benchmark:
        bench("genotype_qc_to_plink")
    conda:
        "../envs/plink.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "VCF to PLINK"
        hl_tool_version plink2

        mkdir -p "$(dirname "{params.prefix}")"

        # --autosome for two reasons. PLINK refuses to import chrX without sex
        # information, which an RNA cohort does not carry a priori; and genotype
        # PCA, kinship and LD pruning should use autosomes regardless, because
        # sex-chromosome genotypes distort relatedness estimates. Sex is inferred
        # separately from X heterozygosity in genotype_qc_sex_and_mito.
        plink2 \
            --vcf {input.vcf:q} \
            --chr-set {params.chr_set} no-xy \
            --autosome \
            --allow-extra-chr \
            --double-id \
            --set-all-var-ids '@:#:$r:$a' \
            --new-id-max-allele-len 200 missing \
            --make-bed \
            --threads {threads} \
            --out "{params.prefix}"

        hl_check_outputs {output.bed:q} {output.bim:q} {output.fam:q}
        hl_log "variants: $(wc -l < {output.bim:q})  samples: $(wc -l < {output.fam:q})"
        """


rule genotype_qc_metrics:
    """Per-sample and per-variant call rate, and per-sample heterozygosity.

    Heterozygosity is the quantity that decides whether ASE is possible, so it
    is computed here rather than inferred later from the VCF.
    """
    input:
        bed=f"{PLINK_PREFIX}.bed",
        bim=f"{PLINK_PREFIX}.bim",
        fam=f"{PLINK_PREFIX}.fam",
    output:
        smiss=f"{PLINK_PREFIX}.smiss",
        vmiss=f"{PLINK_PREFIX}.vmiss",
        het=f"{PLINK_PREFIX}.het",
    params:
        prefix=_plink_prefix,
        chr_set=_n_autosomes(),
    threads: lambda w: threads_for("genotype_qc.threads", 4)
    log:
        log("genotype_qc_metrics"),
    conda:
        "../envs/plink.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "call rate and heterozygosity"

        plink2 --bfile "{params.prefix}" \
            --chr-set {params.chr_set} no-xy --allow-extra-chr \
            --missing --threads {threads} --out "{params.prefix}"

        # --het needs polymorphic autosomal markers; on a cohort with almost no
        # heterozygosity it can legitimately produce nothing, which is itself the
        # finding, so an empty result is tolerated and reported downstream.
        plink2 --bfile "{params.prefix}" \
            --chr-set {params.chr_set} no-xy --allow-extra-chr \
            --het --threads {threads} --out "{params.prefix}" || \
            hl_log "note: --het produced no output (expected when heterozygosity is near zero)"

        [ -s {output.het:q} ] || printf '#IID\tO(HOM)\tE(HOM)\tOBS_CT\tF\n' > {output.het:q}
        hl_check_outputs {output.smiss:q} {output.vmiss:q}
        """


rule genotype_qc_prune:
    """LD-prune to an approximately independent marker set for structure analysis.

    PCA and relatedness on unpruned markers are dominated by whichever region
    happens to be densest, which in RNA-derived genotypes means the most highly
    expressed locus rather than anything genetic.
    """
    input:
        bed=f"{PLINK_PREFIX}.bed",
        bim=f"{PLINK_PREFIX}.bim",
        fam=f"{PLINK_PREFIX}.fam",
    output:
        prune_in=f"{PLINK_PREFIX}.prune.in",
    params:
        prefix=_plink_prefix,
        chr_set=_n_autosomes(),
        window=lambda w: int(CFG.get("genotype_qc.ld_prune.window", 50)),
        step=lambda w: int(CFG.get("genotype_qc.ld_prune.step", 5)),
        r2=lambda w: float(CFG.get("genotype_qc.ld_prune.r2", 0.2)),
    threads: lambda w: threads_for("genotype_qc.threads", 4)
    log:
        log("genotype_qc_prune"),
    conda:
        "../envs/plink.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "LD pruning"

        # In a small cohort of near-isogenic animals, pruning can remove almost
        # everything. Falling back to the unpruned set is preferable to failing,
        # because structure analysis on few markers is still informative here and
        # the marker count is reported alongside every downstream result.
        if plink2 --bfile "{params.prefix}" \
               --chr-set {params.chr_set} no-xy --allow-extra-chr \
               --indep-pairwise {params.window} {params.step} {params.r2} \
               --threads {threads} --out "{params.prefix}"; then
            hl_log "pruned to $(wc -l < {output.prune_in:q}) markers"
        else
            hl_log "note: pruning failed; falling back to all markers"
            cut -f2 {input.bim:q} > {output.prune_in:q}
        fi

        [ -s {output.prune_in:q} ] || cut -f2 {input.bim:q} > {output.prune_in:q}
        """


rule genotype_qc_structure:
    """Genotype PCA and pairwise relatedness on the pruned marker set.

    PCA replaces the classical-MDS step used in lab 03 and HW 2; on this scale
    the two are near-equivalent, and PCA yields eigenvalues that quantify how
    much structure each axis carries. KING kinship replaces `--genome` IBD
    because it does not assume the cohort is a random population sample.
    """
    input:
        bed=f"{PLINK_PREFIX}.bed",
        prune_in=f"{PLINK_PREFIX}.prune.in",
    output:
        eigenvec=f"{PLINK_PREFIX}.eigenvec",
        eigenval=f"{PLINK_PREFIX}.eigenval",
        kinship=f"{PLINK_PREFIX}.kin0",
    params:
        prefix=_plink_prefix,
        chr_set=_n_autosomes(),
        n_pcs=lambda w: int(CFG.get("genotype_qc.pca_components", 6)),
        n_samples=len(SAMPLES.names),
    threads: lambda w: threads_for("genotype_qc.threads", 4)
    log:
        log("genotype_qc_structure"),
    benchmark:
        bench("genotype_qc_structure")
    conda:
        "../envs/plink.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "population structure"

        # A PCA cannot yield more components than samples minus one.
        NPC={params.n_pcs}
        MAX=$(( {params.n_samples} - 2 ))
        if [ "$NPC" -gt "$MAX" ]; then
            hl_log "reducing PCs from $NPC to $MAX (only {params.n_samples} samples)"
            NPC=$MAX
        fi

        # PLINK refuses to impute allele frequencies from fewer than 50 samples,
        # which every designed experiment has. The frequencies are computed from
        # this cohort and supplied explicitly with --read-freq. That is the correct
        # thing to do here: the alternative PLINK suggests - a large external
        # reference panel - does not exist for a bespoke mouse cross, and the
        # cohort's own frequencies are exactly what the PCA should be centred on.
        plink2 --bfile "{params.prefix}" \
            --chr-set {params.chr_set} no-xy --allow-extra-chr \
            --freq --threads {threads} --out "{params.prefix}"
        hl_require_file "{params.prefix}.afreq" "allele frequencies"

        plink2 --bfile "{params.prefix}" \
            --chr-set {params.chr_set} no-xy --allow-extra-chr \
            --extract {input.prune_in:q} \
            --read-freq "{params.prefix}.afreq" \
            --pca "$NPC" \
            --threads {threads} --out "{params.prefix}"

        plink2 --bfile "{params.prefix}" \
            --chr-set {params.chr_set} no-xy --allow-extra-chr \
            --extract {input.prune_in:q} \
            --read-freq "{params.prefix}.afreq" \
            --make-king-table --king-table-filter 0.0 \
            --threads {threads} --out "{params.prefix}"

        hl_check_outputs {output.eigenvec:q} {output.eigenval:q}
        [ -s {output.kinship:q} ] || printf '#FID1\tIID1\tFID2\tIID2\tNSNP\tHETHET\tIBS0\tKINSHIP\n' > {output.kinship:q}
        """


rule genotype_qc_sex_and_mito:
    """Infer sex from sex-chromosome coverage and summarise the mitochondrial haplotype.

    Sex is checked because a swapped sample is the single most common metadata
    error, and in RNA data it is cheap: Xist and Y-linked transcript abundance
    separate the sexes unambiguously. The mitochondrial haplotype is summarised
    because it is maternally inherited and therefore reports colony origin
    independently of the nuclear genome.
    """
    input:
        vcf=RESULTS / "variants/joint.filtered.vcf.gz",
        tbi=RESULTS / "variants/joint.filtered.vcf.gz.tbi",
    output:
        sex=GT_QC / "sex_check.tsv",
        mito=GT_QC / "mito_haplotype.tsv",
    params:
        mito=lambda w: CFG.get("reference.mito_contig", "chrM"),
        sex_contigs=lambda w: list(CFG.get("reference.sex_contigs") or []),
    log:
        log("genotype_qc_sex_and_mito"),
    conda:
        "../envs/bcftools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "sex check and mitochondrial haplotype"
        mkdir -p "$(dirname {output.sex:q})"

        SEXC=$(printf '%s,' {params.sex_contigs} | sed 's/,$//')
        hl_log "sex contigs: ${{SEXC}}   mito: {params.mito}"

        # Per-sample called-site counts and heterozygosity on each sex contig.
        # A single X with no second copy cannot be heterozygous, so X het rate
        # separates the sexes without needing a reference panel.
        {{
          printf 'sample\tcontig\tn_called\tn_het\thet_rate\n'
          for s in $(bcftools query -l {input.vcf:q}); do
            for c in $(echo "${{SEXC}}" | tr ',' ' '); do
              bcftools query -r "$c" -s "$s" -f '[%GT]\n' {input.vcf:q} 2>/dev/null \
              | awk -v s="$s" -v c="$c" '
                  {{ gsub(/\|/,"/") }}
                  $0=="0/0"||$0=="1/1" {{ hom++; called++; next }}
                  $0=="0/1"||$0=="1/0" {{ het++; called++; next }}
                  END {{ printf "%s\t%s\t%d\t%d\t%s\n", s, c, called+0, het+0,
                          (called>0) ? sprintf("%.5f", het/called) : "NA" }}'
            done
          done
        }} > {output.sex:q}

        {{
          printf 'sample\tn_called\tn_nonref\tnonref_rate\n'
          for s in $(bcftools query -l {input.vcf:q}); do
            bcftools query -r {params.mito} -s "$s" -f '[%GT]\n' {input.vcf:q} 2>/dev/null \
            | awk -v s="$s" '
                {{ gsub(/\|/,"/") }}
                $0=="0/0" {{ called++; next }}
                $0=="1/1"||$0=="0/1"||$0=="1/0" {{ alt++; called++; next }}
                END {{ printf "%s\t%d\t%d\t%s\n", s, called+0, alt+0,
                        (called>0) ? sprintf("%.5f", alt/called) : "NA" }}'
          done
        }} > {output.mito:q}

        hl_check_outputs {output.sex:q} {output.mito:q}
        """


rule genotype_qc_report:
    """Assemble QC into one report and write the feasibility gate.

    The gate is the point of this module: it converts measured properties of the
    genotypes into a machine-readable decision that ASE and QTL rules consume,
    so those modules never run on data that cannot support them.
    """
    input:
        bim=f"{PLINK_PREFIX}.bim",
        fam=f"{PLINK_PREFIX}.fam",
        smiss=f"{PLINK_PREFIX}.smiss",
        vmiss=f"{PLINK_PREFIX}.vmiss",
        het=f"{PLINK_PREFIX}.het",
        eigenvec=f"{PLINK_PREFIX}.eigenvec",
        eigenval=f"{PLINK_PREFIX}.eigenval",
        kinship=f"{PLINK_PREFIX}.kin0",
        sex=GT_QC / "sex_check.tsv",
        mito=GT_QC / "mito_haplotype.tsv",
        vcf=RESULTS / "variants/joint.filtered.vcf.gz",
        samples=CFG["samples"],
    output:
        summary=GT_QC / "genotype_qc_summary.tsv",
        per_sample=GT_QC / "per_sample_qc.tsv",
        feasibility=GT_QC / "feasibility.tsv",
        segregating=GT_QC / "segregating_variants.tsv",
    params:
        group_by=lambda w: list(CFG.get("design.group_by") or []),
        min_het=lambda w: int(CFG.get("genotype_qc.min_het_sites_for_ase", 1000)),
        het_expectation=lambda w: str(CFG.get("genotype_qc.het_expectation", "inbred")),
        min_call_rate=lambda w: float(CFG.get("genotype_qc.min_call_rate", 0.9)),
        min_group_n=lambda w: int(CFG.get("qtl.min_genotype_group_n", 3)),
    log:
        log("genotype_qc_report"),
    benchmark:
        bench("genotype_qc_report")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/genotype_qc.R"
