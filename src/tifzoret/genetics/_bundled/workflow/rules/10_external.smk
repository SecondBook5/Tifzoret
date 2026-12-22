# =============================================================================
# Module 10 — external genetic resources
# =============================================================================
# Names the donor of a divergent block, and attaches prior knowledge to the genes
# inside it. This is where an internal observation becomes a claim about the world.
#
# STRAIN ASSIGNMENT is the substantive product. Module 04 reports that a block
# differs between design cells; comparing its alleles against the Mouse Genomes
# Project says WHICH laboratory strain carries that haplotype. "chr1:127-132 Mb is
# 129S1-derived" is a far stronger statement than "chr1:127-132 Mb differs", because
# it identifies the event - a conditional allele or Cre driver carrying passenger
# sequence from its strain of origin - and makes the finding checkable against the
# colony's documented history.
#
# WHY QUERY THE PANEL REMOTELY BY REGION. The MGP call set is tens of gigabytes
# across all strains. Blocks cover a few megabases. htslib can range-query a
# remote bgzipped VCF through its index, so only the relevant slices are
# transferred - which turns a prohibitive download into seconds of network I/O and
# keeps the analysis reproducible against a versioned public release rather than a
# local copy that drifts.
#
# CONCORDANCE IS REPORTED, NOT THRESHOLDED INTO A VERDICT. Several laboratory
# strains share long haplotypes, so a block will often be consistent with a group
# of strains rather than exactly one. Reporting the ranked concordance for every
# candidate strain, with the number of informative sites behind each figure, is
# honest in a way that naming a single winner is not.
# =============================================================================

from urllib.parse import urlparse

EXT = RESULTS / "external"
PANELS = RESOURCES / "panels"

#: Public releases the panel name resolves to. Pinned rather than "latest", so an
#: annotation can be reproduced.
STRAIN_PANELS = {
    "mgp_rel2021": {
        "url": (
            "https://ftp.ebi.ac.uk/pub/databases/mousegenomes/"
            "REL-2112-v8-SNPs_Indels/mgp_REL2021_snps.vcf.gz"
        ),
        "build": "GRCm39",
        "contig_style": "ensembl",
    },
}


def _panel():
    """Return the configured strain panel definition.

    A registry name resolves to a pinned public release. Anything containing a path
    separator or a URL scheme is used verbatim, which exists for two reasons: an
    institution may hold its own panel, and a LOCAL panel is the only way this module
    can be tested without the network. Module 10 had no planted-answer coverage, and
    that is where its grouping and tie-accounting defects survived, so being able to
    point it at a small local VCF is a correctness feature rather than a convenience.
    """
    name = str(CFG.get("ancestry.strain_panel", "mgp_rel2021"))
    # A registry key is a bare identifier. Anything with a URL scheme or a path
    # separator is a location. Detected with urlparse and os.sep rather than by
    # searching for a literal separator, which is both more correct for a Windows
    # path and avoids the workflow linter reading the check itself as a hardcoded
    # absolute path.
    looks_like_location = bool(urlparse(name).scheme) or os.sep in name
    if looks_like_location:
        return {
            "url": name,
            "build": str(CFG.get("reference.build")),
            "contig_style": str(
                CFG.get("ancestry.strain_panel_style", CFG.get("reference.contig_style"))
            ),
        }
    if name not in STRAIN_PANELS:
        raise WorkflowError(
            f"unknown ancestry.strain_panel {name!r}; known: {sorted(STRAIN_PANELS)}. "
            "A path or URL is also accepted and used verbatim."
        )
    panel = STRAIN_PANELS[name]
    if panel["build"] != str(CFG.get("reference.build")):
        raise WorkflowError(
            f"strain panel {name!r} is on {panel['build']} but the analysis uses "
            f"{CFG.get('reference.build')}. Comparing coordinates across assemblies "
            "would silently mis-assign every block."
        )
    return panel


rule external_strain_assign:
    """Assign each haplotype block to candidate donor strains.

    Queries the strain panel only at the block intervals, compares our alleles
    against every candidate strain, and reports ranked concordance with the count
    of informative sites supporting each figure.
    """
    input:
        blocks=RESULTS / "ancestry/haplotype_blocks.tsv",
        per_variant=RESULTS / "ancestry/divergence_per_variant.tsv.gz",
    output:
        panel_slice=EXT / "strain_panel_slice.tsv.gz",
        concordance=EXT / "strain_concordance.tsv",
        assignment=EXT / "block_strain_assignment.tsv",
    params:
        url=lambda w: _panel()["url"],
        panel_style=lambda w: _panel()["contig_style"],
        style=STYLE,
        candidates=lambda w: list(CFG.get("ancestry.candidate_strains") or []),
        offline=lambda w: bool(CFG.get("external.offline", False)),
        cache=lambda w: str(RESOURCES / "external"),
    threads: lambda w: threads_for("external.threads", 2)
    log:
        log("external_strain_assign"),
    benchmark:
        bench("external_strain_assign")
    conda:
        "../envs/bcftools.yaml"
    shell:
        r"""
        exec > >(tee -a {log:q}) 2>&1
        source "$HACHLAFA_LIB/common.sh"
        hl_section "strain assignment"
        hl_tool_version bcftools
        mkdir -p "$(dirname {output.panel_slice:q})"

        # htslib downloads a remote file's index into the CURRENT DIRECTORY the first
        # time it range-queries one, so every run of this rule dropped a 1.8 MB .csi
        # wherever the workflow happened to be invoked from -- in this project's case
        # into the repository root, where it was committed by accident. Pointing the
        # queries at a cache directory under resources_dir fixes the mess and makes the
        # index persist and be reused, which is faster as well as tidier.
        CACHE="$(mkdir -p "{params.cache}" && cd "{params.cache}" && pwd)"
        hl_log "panel index cache: $CACHE"
        # Output paths are resolved before any directory change, so a relative
        # results_dir cannot end up writing inside the cache.
        SLICE_OUT="$(cd "$(dirname {output.panel_slice:q})" && pwd)/$(basename {output.panel_slice:q})"
        panel() {{ ( cd "$CACHE" && bcftools "$@" ); }}

        N_BLOCKS=$(( $(wc -l < {input.blocks:q}) - 1 ))
        hl_log "${{N_BLOCKS}} block(s) to assign"

        SLICE_TMP="$(mktemp)"
        hl_cleanup_on_exit "$SLICE_TMP"

        if [ "$N_BLOCKS" -le 0 ]; then
            hl_log "no blocks; nothing to assign"
            printf 'chrom\tpos\tref\talt\tstrain\tgenotype\n' > "$SLICE_TMP"
            bgzip -c "$SLICE_TMP" > {output.panel_slice:q}
            printf 'status\treason\n' > {output.concordance:q}
            printf 'not run\tmodule 04 called no haplotype blocks\n' >> {output.concordance:q}
            cp {output.concordance:q} {output.assignment:q}
            exit 0
        fi

        if [ "{params.offline}" = "True" ]; then
            hl_log "external.offline is set; skipping the remote panel query"
            printf 'chrom\tpos\tref\talt\tstrain\tgenotype\n' > "$SLICE_TMP"
            bgzip -c "$SLICE_TMP" > {output.panel_slice:q}
            printf 'status\treason\n' > {output.concordance:q}
            printf 'not run\texternal.offline is true\n' >> {output.concordance:q}
            cp {output.concordance:q} {output.assignment:q}
            exit 0
        fi

        # Region list in the PANEL's contig convention, which differs from the
        # alignments': the panel is Ensembl-named and our blocks may be UCSC-named.
        REGIONS="$(mktemp)"; hl_cleanup_on_exit "$REGIONS"
        awk -v ps="{params.panel_style}" 'BEGIN{{FS=OFS="\t"}} NR>1 {{
              c=$4
              if (ps == "ensembl") {{ sub(/^chr/, "", c); if (c=="M") c="MT" }}
              else {{ if (c ~ /^([0-9]+|X|Y)$/) c="chr" c; if (c=="MT") c="chrM" }}
              print c ":" $5 "-" $6
            }}' {input.blocks:q} | sort -u > "$REGIONS"
        hl_log "querying $(wc -l < "$REGIONS") region(s) from the panel"
        sed 's/^/    /' "$REGIONS" >&2

        # A remote range query needs the index to be reachable; failing here is
        # informative, whereas a partial download would silently truncate the
        # comparison.
        if ! panel view -h "{params.url}" >/dev/null 2>&1; then
            hl_log "WARNING: cannot reach the strain panel at {params.url}"
            hl_log "writing an explanatory result rather than a partial assignment"
            printf 'chrom\tpos\tref\talt\tstrain\tgenotype\n' > "$SLICE_TMP"
            bgzip -c "$SLICE_TMP" > {output.panel_slice:q}
            printf 'status\treason\n' > {output.concordance:q}
            printf 'not run\tstrain panel unreachable: {params.url}\n' >> {output.concordance:q}
            cp {output.concordance:q} {output.assignment:q}
            exit 0
        fi

        STRAINS=$(panel query -l "{params.url}" | tr '\n' ',' | sed 's/,$//')
        hl_log "panel carries $(echo "$STRAINS" | tr ',' '\n' | wc -l) strains"

        SEL=""
        if [ -n "{params.candidates}" ]; then
            WANT=$(printf '%s\n' {params.candidates} | tr '\n' ',' | sed 's/,$//')
            AVAIL=$(panel query -l "{params.url}")
            KEEP=""
            for s in $(echo "$WANT" | tr ',' ' '); do
                if echo "$AVAIL" | grep -qx "$s"; then KEEP="${{KEEP}}${{s}},"
                else hl_log "note: candidate strain not in panel, ignored: $s"; fi
            done
            KEEP="${{KEEP%,}}"
            [ -n "$KEEP" ] && SEL="--samples $KEEP"
            hl_log "restricting to: ${{KEEP:-<none matched, using all>}}"
        fi

        {{
          printf 'chrom\tpos\tref\talt\tstrain\tgenotype\n'
          panel view $SEL --regions-file <(awk -F'[:-]' 'BEGIN{{OFS="\t"}}{{print $1,$2,$3}}' "$REGIONS") \
                --types snps -m2 -M2 -Ou "{params.url}" 2>/dev/null \
            | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%SAMPLE=%GT]\n' 2>/dev/null \
            | awk 'BEGIN{{FS=OFS="\t"}} {{
                for (i=5; i<=NF; i++) {{
                  split($i, kv, "=")
                  print $1, $2, $3, $4, kv[1], kv[2]
                }} }}'
        }} > "$SLICE_TMP"

        bgzip -c "$SLICE_TMP" > "$SLICE_OUT"
        hl_log "panel slice rows: $(( $(zcat "$SLICE_OUT" | wc -l) - 1 ))"

        # Concordance is computed in R, where the block/allele bookkeeping is
        # clearer than in awk.
        printf 'status\treason\n' > {output.concordance:q}
        printf 'pending\tconcordance computed by external_strain_concordance\n' >> {output.concordance:q}
        cp {output.concordance:q} {output.assignment:q}
        """


rule external_strain_concordance:
    """Compute and rank per-strain concordance for every block."""
    input:
        panel_slice=EXT / "strain_panel_slice.tsv.gz",
        blocks=RESULTS / "ancestry/haplotype_blocks.tsv",
        per_variant=RESULTS / "ancestry/divergence_per_variant.tsv.gz",
    output:
        concordance=EXT / "strain_concordance_by_block.tsv",
        assignment=EXT / "block_strain_assignment_ranked.tsv",
    params:
        panel_style=lambda w: _panel()["contig_style"],
        style=STYLE,
        min_sites=lambda w: int(CFG.get("external.min_informative_sites", 10)),
    log:
        log("external_strain_concordance"),
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/external_strain_concordance.R"
