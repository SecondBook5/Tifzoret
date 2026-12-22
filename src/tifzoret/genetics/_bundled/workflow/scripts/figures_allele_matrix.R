#!/usr/bin/env Rscript
# =============================================================================
# Module 12e (prep) — the two tables the genome-wide panels cannot derive themselves
# =============================================================================
# Split from the drawing script because this needs the call set and therefore `bcftools`; the
# drawing script needs neither. Keeping the tool-using half separate means the figure rule's
# environment does not have to declare them, and it makes both halves testable on their own.
#
#   allele_matrix.tsv.gz         one row per (animal, variant) inside one haplotype block:
#                                the nucleotide that animal carries, and its design cell.
#                                Feeds F3's linkage-disequilibrium triangle.
#
# WHY BOTH ARE SAMPLED RATHER THAN EXHAUSTIVE. A logo is a composition estimate -- 5,000
# contexts fix it to well past the precision anyone reads off a letter stack, and the
# genome-wide call set has tens of thousands. The allele matrix is bounded by legibility
# instead: a 3.8 Mb block holds hundreds of fixed differences and a column per variant
# stops being readable long before that, so the most divergent are taken and the caption
# says how many of how many.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))
I <- snakemake@input; O <- snakemake@output; P <- snakemake@params

hl_section("genome-wide panel inputs")
MAX_VARS <- as.integer(P$allele_max_variants)
set.seed(1)

#' Write a data frame as a gzipped TSV.
#'
#' Local rather than in the shared library: the codebase's existing idiom for gzipped
#' tables is an inline gzfile()/write.table()/close() triple (see ase_allele_counts.R),
#' and hoisting it into hachlafa.R would mean changing the shared API and its test suite
#' for a convenience this module happens to need four times.
write_gz <- function(df, path) {
  con <- gzfile(as.character(path), "w")
  on.exit(close(con), add = TRUE)
  utils::write.table(df, con, sep = "\t", quote = FALSE, row.names = FALSE)
}

bcftools <- hl_which("bcftools")
hl_assert_files(as.character(I$vcf), as.character(I$samples))

# THE SUBSTITUTION-CONTEXT HALF IS GONE. It sampled flanking sequence around each variant to
# feed a sequence logo, and that logo was retired with the rest of module 12's overgrowth -- the
# editing signature it showed is a call-set caveat rather than one of the six questions the
# figure set answers. Removing it also removes this script's dependency on the harmonised FASTA
# and on samtools faidx, so the only thing left is a bcftools genotype query.

# --- 2. allele matrix for one block -------------------------------------------

blocks <- utils::read.delim(as.character(I$blocks), stringsAsFactors = FALSE)
region <- as.character(P$allele_region)
if (!nzchar(region) || identical(region, "NULL")) {
  # Auto-pick: the block with the most fixed differences, which is the clearest instance
  # of the pattern the panel exists to show.
  if (!nrow(blocks)) {
    region <- ""
  } else {
    b <- blocks[which.max(blocks$n_fixed), , drop = FALSE]
    region <- sprintf("%s:%d-%d", b$chrom, b$start, b$end)
    hl_log("allele region auto-selected as the densest block: ", region,
           " (", b$n_fixed, " fixed differences, carried by ", b$alt_in, ")")
  }
}

if (!nzchar(region)) {
  write_gz(data.frame(status = "not run", reason = "ancestry called no block"),
              as.character(O$alleles))
} else {
  sn <- hl_capture(bcftools, c("query", "-l", as.character(I$vcf)), "VCF sample names")
  fmt <- "%POS\\t%REF\\t%ALT[\\t%GT]\\n"
  gt <- hl_capture(bcftools, c("query", "-r", region, "-f", fmt, as.character(I$vcf)),
                   paste("genotypes in", region))
  if (!length(gt)) {
    write_gz(data.frame(status = "not run",
                           reason = paste("no genotype call inside", region)),
                as.character(O$alleles))
  } else {
    parts <- strsplit(gt, "\t", fixed = TRUE)
    pos <- as.integer(vapply(parts, `[`, character(1), 1L))
    ref <- vapply(parts, `[`, character(1), 2L)
    alt <- vapply(parts, `[`, character(1), 3L)
    gmat <- t(vapply(parts, function(x) x[-(1:3)], character(length(sn))))
    colnames(gmat) <- sn

    # Rank by how sharply a variant separates the animals: a column where everyone agrees
    # shows nothing, so the most divergent are kept when the block is too wide to draw.
    spread <- apply(gmat, 1, function(g) {
      t <- table(g[g %in% c("0/0", "0|0", "1/1", "1|1")])
      if (length(t) < 2) 0 else min(t) / sum(t)
    })
    ord <- order(-spread, pos)
    keep <- sort(utils::head(ord, MAX_VARS))
    hl_log(length(keep), " of ", length(pos), " variant(s) kept for legibility")

    samples <- hl_read_samples(as.character(I$samples))
    group_by <- as.character(P$group_by)
    cell <- if (length(group_by) && all(group_by %in% colnames(samples))) {
      stats::setNames(apply(samples[, group_by, drop = FALSE], 1, paste, collapse = "_"),
                      samples$sample)
    } else {
      stats::setNames(rep("all", nrow(samples)), samples$sample)
    }

    # 0/0 -> REF, 1/1 -> ALT, anything heterozygous -> "het", anything uncalled -> "."
    # Het is not resolved to a letter on purpose: in a near-isogenic line it usually means
    # paralogous mismapping or editing rather than true heterozygosity, and rendering it as
    # a base would assert something the call does not support.
    to_allele <- function(g, r, a) {
      ifelse(g %in% c("0/0", "0|0"), r,
             ifelse(g %in% c("1/1", "1|1"), a,
                    ifelse(grepl("^[01][/|][01]$", g), "het", ".")))
    }
    out <- do.call(rbind, lapply(keep, function(i) {
      data.frame(sample = sn, pos = pos[i],
                 allele = to_allele(gmat[i, ], ref[i], alt[i]),
                 stringsAsFactors = FALSE)
    }))
    out$cell <- cell[out$sample]
    out <- out[!is.na(out$cell), , drop = FALSE]
    # Carried so the panel can name the locus it drew rather than describing it as
    # "the densest block", which tells a reader nothing they can look up.
    out$region <- region
    write_gz(out, as.character(O$alleles))
    hl_log(length(unique(out$sample)), " animal(s) across ",
           length(unique(out$cell)), " design cell(s)")
  }
}

hl_log("done")
