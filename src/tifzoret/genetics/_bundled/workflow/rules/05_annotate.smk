# =============================================================================
# Module 05 — functional annotation and candidate ranking
# =============================================================================
# Turns coordinates into mechanisms. Module 04 says a block spans chr1:127-132 Mb;
# this module says which variants in it change protein sequence, disrupt splice
# sites, or fall in regulatory annotation, and which genes are therefore worth
# considering as alternative explanations for a downstream expression difference.
#
# WHY RANKING MATTERS MORE THAN ANNOTATION. A megabase-scale introgressed block
# contains hundreds of genes and thousands of variants, essentially all of them
# irrelevant. Reporting the annotation without ordering it converts one hard
# question into a longer list. The ranking therefore combines predicted severity
# with gene-level context, and reports its own inputs so the ordering can be
# argued with rather than trusted.
#
# WHAT THIS MODULE CANNOT DO. Consequence prediction is annotation, not evidence.
# A HIGH-impact variant in a block is a hypothesis about which gene matters; it is
# not a demonstration that the gene explains anything. The candidate table is
# labelled accordingly, and module 11 is where a candidate acquires support from
# allele-specific expression or external QTL data.
# =============================================================================

VEP_DIR = RESOURCES / "vep"
ANNOT = RESULTS / "annotate"


def _vep_cache_dir():
    """Return the VEP cache directory, honouring an existing local cache."""
    declared = CFG.get("annotate.vep_cache")
    return Path(declared) if declared else VEP_DIR


def _vep_species():
    """Return the VEP species name (lower snake case, as VEP expects)."""
    return str(CFG.get("reference.species", "mus_musculus")).lower().replace(" ", "_")


rule annotate_vep_cache:
    """Fetch the VEP cache for this species and assembly.

    A cache is used rather than VEP's database mode because database mode issues a
    network round trip per variant, which is unusable for a call set of any size.
    The cache is large (a few GB for mouse) and version-pinned to the configured
    Ensembl release, so annotation is reproducible rather than dependent on
    whatever the live server currently serves.
    """
    output:
        marker=_vep_cache_dir() / "{species}_{release}_{build}.installed".format(
            species=_vep_species(),
            release=CFG.get("reference.ensembl_release", 107),
            build=CFG.get("reference.build", "GRCm39"),
        ),
    params:
        directory=lambda w: str(_vep_cache_dir()),
        species=_vep_species(),
        release=lambda w: int(CFG.get("reference.ensembl_release", 107)),
        build=lambda w: str(CFG.get("reference.build", "GRCm39")),
    log:
        log("annotate_vep_cache"),
    benchmark:
        bench("annotate_vep_cache")
    conda:
        "../envs/vep.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "VEP cache"
        hl_tool_version vep

        mkdir -p {params.directory}

        # vep_install is idempotent and skips an already-present cache, so a
        # re-run costs a directory listing rather than a multi-gigabyte download.
        vep_install \
            --AUTO cf \
            --SPECIES {params.species} \
            --ASSEMBLY {params.build} \
            --CACHE_VERSION {params.release} \
            --CACHEDIR {params.directory} \
            --CONVERT \
            --NO_UPDATE \
            --NO_BIOPERL

        CACHE="{params.directory}/{params.species}/{params.release}_{params.build}"
        [ -d "$CACHE" ] || hl_die "VEP cache not found after install: $CACHE" \
            "check the release/assembly pair exists on the Ensembl FTP site"

        hl_log "cache size: $(du -sh "$CACHE" | cut -f1)"
        printf 'species\t%s\nrelease\t%s\nassembly\t%s\ncache\t%s\n' \
            "{params.species}" "{params.release}" "{params.build}" "$CACHE" > {output.marker:q}
        """


rule annotate_vep:
    """Annotate the filtered call set with VEP.

    `--pick` is deliberately NOT used: one consequence per variant hides the
    coding change when a variant also touches a longer non-coding transcript, and
    the candidate ranking needs the most severe consequence across all
    transcripts, not a canonical-transcript summary.
    """
    input:
        vcf=RESULTS / "variants/joint.filtered.vcf.gz",
        tbi=RESULTS / "variants/joint.filtered.vcf.gz.tbi",
        # Exactly one annotation source, chosen by `annotate.source`. A GTF plus the
        # reference FASTA is enough for consequence classes, which is what the ranking
        # needs, and it removes a multi-gigabyte cache download. The cache adds the
        # things a GTF cannot carry -- known-variant identifiers, SIFT and PolyPhen --
        # so it stays the default for anyone who wants them.
        cache=lambda w: (
            [str(rules.annotate_vep_cache.output.marker)]
            if str(CFG.get("annotate.source", "cache")) == "cache"
            else []
        ),
        gtf=lambda w: (
            [str(REF_GTF), str(REF_GTF) + ".tbi"]
            if str(CFG.get("annotate.source", "cache")) == "gtf"
            else []
        ),
        fasta=REF_FASTA,
        fai=REF_FAI,
    output:
        tsv=ANNOT / "vep_consequences.tsv.gz",
        stats=ANNOT / "vep_summary.html",
    params:
        directory=lambda w: str(_vep_cache_dir()),
        species=_vep_species(),
        release=lambda w: int(CFG.get("reference.ensembl_release", 107)),
        build=lambda w: str(CFG.get("reference.build", "GRCm39")),
        extra=lambda w: str(CFG.get("annotate.vep_extra", "--everything")),
        source=lambda w: str(CFG.get("annotate.source", "cache")),
        gtf=lambda w: str(REF_GTF),
    threads: lambda w: threads_for("annotate.threads", 4)
    log:
        log("annotate_vep"),
    benchmark:
        bench("annotate_vep")
    conda:
        "../envs/vep.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "VEP annotation"
        hl_tool_version vep
        mkdir -p "$(dirname {output.tsv:q})"

        N=$(zcat {input.vcf:q} | grep -vc '^#' || true)
        hl_log "annotating ${{N}} variants"

        # VEP IS INVOKED THROUGH THE PERL THAT SITS BESIDE IT, not through whatever perl
        # happens to be first on PATH. Its shebang is `#!/usr/bin/env perl`, and GTF mode
        # needs Bio::DB::HTS::Tabix, which is installed alongside VEP and is invisible to
        # any other interpreter. So with a second environment ahead of it on PATH the run
        # dies with "Cannot use format gtf without Bio::DB::HTS::Tabix module installed"
        # even though the module is present -- and ensembl-vep also ships a bcftools from
        # 2013 that breaks every other rule, so putting it first is not the answer either.
        # This makes the rule correct under `--use-conda` and under a shared environment
        # alike.
        VEP_BIN="$(command -v vep)" || hl_die "vep not found" \
            "install it, or run with --use-conda so the rule builds workflow/envs/vep.yaml"
        VEP_PERL="$(dirname "$VEP_BIN")/perl"
        [ -x "$VEP_PERL" ] || VEP_PERL="perl"
        hl_log "interpreter: $VEP_PERL"
        vep() {{ "$VEP_PERL" "$VEP_BIN" "$@"; }}

        OUT="{output.tsv}"
        TMP="${{OUT%.gz}}"
        hl_cleanup_on_exit "$TMP"

        if [ "{params.source}" = "gtf" ]; then
            hl_log "annotation source: GTF ({params.gtf})"
            # --everything requests SIFT, PolyPhen and known-variant lookups, none of
            # which exist without a cache, so it is dropped rather than allowed to fail
            # part way through. Consequence classes, which the ranking uses, are
            # unaffected.
            vep \
                --input_file {input.vcf:q} \
                --output_file "$TMP" \
                --tab \
                --stats_file {output.stats:q} \
                --gtf "{params.gtf}" \
                --fasta {input.fasta:q} \
                --species {params.species} \
                --fork {threads} \
                --force_overwrite \
                --no_check_variants_order
        else
            hl_log "annotation source: VEP cache ({params.directory})"
            vep \
                --input_file {input.vcf:q} \
                --output_file "$TMP" \
                --tab \
                --stats_file {output.stats:q} \
                --cache \
                --dir_cache {params.directory} \
                --species {params.species} \
                --assembly {params.build} \
                --cache_version {params.release} \
                --fasta {input.fasta:q} \
                --offline \
                --fork {threads} \
                --force_overwrite \
                {params.extra}
        fi

        hl_require_file "$TMP" "VEP output"
        bgzip -f "$TMP"
        hl_check_outputs {output.tsv:q}
        hl_log "annotated rows: $(zcat {output.tsv:q} | grep -vc '^#' || true)"
        """


rule annotate_candidates:
    """Rank candidate causal genes inside haplotype blocks.

    Consumes module 04's blocks so ranking is confined to regions that actually
    differ between design cells. Ranking a whole genome by consequence severity
    would return the same list for every experiment.
    """
    input:
        vep=ANNOT / "vep_consequences.tsv.gz",
        blocks=RESULTS / "ancestry/haplotype_blocks.tsv",
        block_genes=RESULTS / "ancestry/block_genes.tsv",
        per_variant=RESULTS / "ancestry/divergence_per_variant.tsv.gz",
    output:
        variants=ANNOT / "block_variant_consequences.tsv",
        candidates=ANNOT / "candidate_genes.tsv",
        summary=ANNOT / "consequence_summary.tsv",
    params:
        gene_sets=lambda w: CFG.get("annotate.gene_sets") or {},
        flag=lambda w: list(CFG.get("annotate.flag_gene_sets") or []),
    log:
        log("annotate_candidates"),
    benchmark:
        bench("annotate_candidates")
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/annotate_candidates.R"
