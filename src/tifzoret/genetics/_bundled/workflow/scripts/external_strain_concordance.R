# =============================================================================
# Module 10b — rank candidate donor strains for each haplotype block
# =============================================================================
# Compares the alleles carried across a block against a laboratory-strain panel,
# and reports ranked concordance per block.
#
# WHAT IS BEING COMPARED, since getting the polarity wrong would invert every
# assignment silently. The reference assembly is C57BL/6J, so a panel genotype of
# 1/1 means "this strain differs from B6 here" and 0/0 means "this strain matches
# B6". Module 04 reports, per fixed-difference site, which design cell carries the
# alternate allele. A candidate strain is concordant at a site when its state
# agrees with the CARRIER cell's state: both alternate, or both reference. So the
# comparison is between two things measured against the same reference, which is
# the only way it is meaningful.
#
# WHY NO SINGLE WINNER IS DECLARED. Laboratory strains share long haplotypes by
# descent - the 129 substrains especially - so a block is routinely consistent with
# a group of strains and cannot discriminate within it. Reporting the ranked table
# with the informative-site count behind each figure lets the reader see whether
# the top strain is separated from the next or merely first in a tie. A single
# assigned strain would imply a resolution the data usually lack.
#
# CONCORDANCE IS NOT SIGNIFICANCE, AND A MAXIMUM IS NOT A MATCH. A high figure over 12
# informative sites is weak; the same figure over 4,000 is strong. But the sharper point
# is that the reported concordance is the BEST of roughly fifty strains: with a dozen
# informative sites, some strain reaching 1.000 is close to certain, and reading that as
# an assignment is the mistake this module has to prevent about its own output. So the
# fraction of the panel that ties for best is computed and reported, and a block whose
# best figure is shared by more than a quarter of the panel is marked NOT ASSIGNABLE with
# the arithmetic stated. That is a statement about resolution rather than a failure: RNA
# gives sparse fixed differences, and laboratory strains share long haplotypes by descent.
#
# ONE ROW PER (BLOCK, PAIR). The same haplotype separates several pairs of design cells,
# so one set of coordinates appears under more than one pair. Grouping on the block string
# alone silently merged them and listed every strain once per pair.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("strain concordance")

PANEL_STYLE <- as.character(P$panel_style)
OUR_STYLE <- as.character(P$style)
MIN_SITES <- as.integer(P$min_sites)

refuse <- function(reason) {
  out <- data.frame(status = "not run", reason = reason, stringsAsFactors = FALSE)
  hl_write(out, as.character(O$concordance))
  hl_write(out, as.character(O$assignment))
  hl_log("NOT RUN: ", reason)
}

blocks <- utils::read.delim(as.character(I$blocks), stringsAsFactors = FALSE)
if (!nrow(blocks) || !"chrom" %in% colnames(blocks)) {
  refuse("module 04 called no haplotype blocks")
  quit(save = "no", status = 0)
}

panel <- utils::read.delim(gzfile(as.character(I$panel_slice)),
                           stringsAsFactors = FALSE)
if (!nrow(panel) || !all(c("chrom", "pos", "strain", "genotype") %in% colnames(panel))) {
  refuse(paste("the strain-panel slice is empty. The panel was unreachable, the",
               "analysis is running offline, or the blocks fall in regions the",
               "panel does not cover."))
  quit(save = "no", status = 0)
}
hl_log(nrow(panel), " panel genotypes across ",
       length(unique(panel$strain)), " strains")

pv <- utils::read.delim(gzfile(as.character(I$per_variant)), stringsAsFactors = FALSE)
pv$fixed_difference <- as.logical(pv$fixed_difference)
pv <- pv[pv$fixed_difference, , drop = FALSE]
if (!nrow(pv)) {
  refuse("no fixed differences were recorded upstream")
  quit(save = "no", status = 0)
}

# --- harmonise contig naming --------------------------------------------------
# The panel and the analysis use different conventions. Translating the panel into
# our convention (rather than the reverse) keeps every coordinate in the report in
# the same namespace as the rest of the analysis.

to_our_style <- function(chrom) {
  chrom <- as.character(chrom)
  if (OUR_STYLE == "ucsc") {
    bare <- chrom %in% c(as.character(1:99), "X", "Y")
    chrom[bare] <- paste0("chr", chrom[bare])
    chrom[chrom %in% c("MT", "M")] <- "chrM"
  } else {
    chrom <- sub("^chr", "", chrom)
    chrom[chrom == "M"] <- "MT"
  }
  chrom
}
panel$chrom <- to_our_style(panel$chrom)

# --- carrier state per fixed-difference site ---------------------------------
# Which allele the block's carrier cell has: alternate (2) or reference (0).

# `alt_in` lives on the block table, so join it in and read the carrier's own AF.
blocks$block_index <- seq_len(nrow(blocks))
assign_block <- function(pair, chrom, pos) {
  hit <- which(blocks$pair == pair & blocks$chrom == chrom &
                 blocks$start <= pos & blocks$end >= pos)
  if (!length(hit)) return(NA_integer_)
  hit[1]
}
pv$block_index <- mapply(assign_block, pv$pair, pv$chrom, pv$pos)
pv <- pv[!is.na(pv$block_index), , drop = FALSE]
if (!nrow(pv)) {
  refuse("no fixed difference could be assigned to a block")
  quit(save = "no", status = 0)
}
pv$alt_in <- blocks$alt_in[pv$block_index]
pv$carrier_af <- ifelse(pv$alt_in == pv$cell_a, pv$af_a, pv$af_b)
# Fixed difference means the carrier is at 0 or 1; anything else indicates the
# block table and the per-variant table disagree.
pv <- pv[pv$carrier_af %in% c(0, 1), , drop = FALSE]
pv$carrier_dosage <- ifelse(pv$carrier_af == 1, 2L, 0L)
hl_log(nrow(pv), " fixed-difference sites assigned to blocks with a carrier state")

# --- panel dosage ------------------------------------------------------------

gt <- gsub("|", "/", panel$genotype, fixed = TRUE)
panel$dosage <- NA_integer_
panel$dosage[gt == "0/0"] <- 0L
panel$dosage[gt == "1/1"] <- 2L
panel$dosage[gt == "0/1" | gt == "1/0"] <- 1L
# Heterozygous calls in an inbred strain panel indicate residual heterozygosity or
# a mis-call; they cannot support a fixed-haplotype comparison and are excluded.
n_het <- sum(panel$dosage == 1L, na.rm = TRUE)
if (n_het) hl_log("excluding ", n_het, " heterozygous panel genotypes")
panel <- panel[!is.na(panel$dosage) & panel$dosage != 1L, , drop = FALSE]

# --- concordance --------------------------------------------------------------

hl_section("per-block concordance")

key_pv <- paste(pv$chrom, pv$pos, sep = ":")
key_panel <- paste(panel$chrom, panel$pos, sep = ":")

rows <- list()
for (b in unique(pv$block_index)) {
  sel <- pv$block_index == b
  sites <- key_pv[sel]
  carrier <- stats::setNames(pv$carrier_dosage[sel], sites)

  sub_panel <- panel[key_panel %in% sites, , drop = FALSE]
  if (!nrow(sub_panel)) {
    hl_log("  block ", b, ": no panel coverage")
    next
  }
  sub_panel$site <- paste(sub_panel$chrom, sub_panel$pos, sep = ":")

  for (strain in unique(sub_panel$strain)) {
    d <- sub_panel[sub_panel$strain == strain, , drop = FALSE]
    ours <- carrier[d$site]
    informative <- !is.na(ours) & !is.na(d$dosage)
    n_inf <- sum(informative)
    if (!n_inf) next
    agree <- sum(ours[informative] == d$dosage[informative])
    rows[[length(rows) + 1L]] <- data.frame(
      block = paste0(blocks$chrom[b], ":",
                     format(blocks$start[b], scientific = FALSE), "-",
                     format(blocks$end[b], scientific = FALSE)),
      pair = blocks$pair[b],
      carrier_cell = blocks$alt_in[b],
      strain = strain,
      n_informative_sites = n_inf,
      n_concordant = agree,
      concordance = round(agree / n_inf, 4),
      stringsAsFactors = FALSE
    )
  }
}

if (!length(rows)) {
  refuse(paste("no block had panel coverage at its fixed-difference sites. The",
               "panel may not include these positions, or coordinates may",
               "disagree between assemblies."))
  quit(save = "no", status = 0)
}

conc <- do.call(rbind, rows)
conc <- conc[order(conc$block, -conc$concordance, -conc$n_informative_sites), ,
             drop = FALSE]
hl_write(conc, as.character(O$concordance),
         params = list(min_informative_sites = MIN_SITES,
                       polarity = "both states measured against the GRCm39 reference"))

hl_log(nrow(conc), " block-strain comparisons")

# --- ranked assignment --------------------------------------------------------

eligible <- conc[conc$n_informative_sites >= MIN_SITES, , drop = FALSE]
if (!nrow(eligible)) {
  refuse(paste0("no block-strain comparison reached ", MIN_SITES,
                " informative sites. Lower external.min_informative_sites, or ",
                "accept that these blocks are too small to assign."))
  quit(save = "no", status = 0)
}

# THE GROUP IS (BLOCK, PAIR), NOT BLOCK. The same haplotype separates several pairs of
# design cells, so one set of coordinates legitimately appears under more than one pair
# -- 44 of 52 blocks did in the cohort this was built on. Splitting on the block string
# alone merged those rows, and every strain was then listed once per pair: fourteen
# names where there were seven strains, with n_tied_strains reporting fourteen.
eligible$group <- paste(eligible$block, eligible$pair, sep = "|")

# The fraction of the panel that ties for best is what "the panel cannot discriminate"
# means quantitatively, and it is the number that stops a best-of-many maximum being
# read as a match. With roughly fifty strains compared per block and a dozen informative
# sites, some strain reaching perfect concordance is close to certain, so a bare
# concordance of 1.0 is not evidence of anything by itself.
UNINFORMATIVE_TIE_FRACTION <- 0.25

assign_rows <- lapply(split(eligible, eligible$group), function(d) {
  d <- d[order(-d$concordance, -d$n_informative_sites), , drop = FALSE]
  best <- d$concordance[1]
  # Strains within a small margin of the best are reported together; naming one would
  # overstate the resolution. Deduplicated defensively, so a future grouping mistake
  # cannot reappear as a repeated name.
  tied <- unique(d$strain[d$concordance >= best - 0.02])
  n_strains <- length(unique(d$strain))
  tie_fraction <- length(tied) / max(n_strains, 1L)
  # The next strain strictly below the tie, if any.
  below <- d[!(d$strain %in% tied), , drop = FALSE]
  data.frame(
    block = d$block[1],
    pair = d$pair[1],
    carrier_cell = d$carrier_cell[1],
    n_informative_sites = stats::median(d$n_informative_sites),
    min_informative_sites = min(d$n_informative_sites),
    max_informative_sites = max(d$n_informative_sites),
    n_strains_compared = n_strains,
    best_concordance = best,
    best_strains = paste(tied, collapse = ","),
    n_tied_strains = length(tied),
    frac_strains_tied = round(tie_fraction, 4),
    runner_up = if (nrow(below)) below$strain[1] else NA_character_,
    runner_up_concordance = if (nrow(below)) below$concordance[1] else NA_real_,
    separated = if (nrow(below)) best - below$concordance[1] >= 0.05 else NA,
    assignable = best >= 0.7 && tie_fraction <= UNINFORMATIVE_TIE_FRACTION,
    interpretation = if (best < 0.7) {
      paste("no candidate strain matches well; the block may derive from a strain",
            "absent from the panel, or from a recombinant haplotype")
    } else if (tie_fraction > UNINFORMATIVE_TIE_FRACTION) {
      sprintf(paste("NOT ASSIGNABLE: %d of the %d strains compared tie at %.3f over a",
                    "median of %g informative sites. A maximum taken over this many",
                    "candidates at this few sites is reached by chance, so the figure",
                    "is not evidence for any of them. More informative sites, not a",
                    "different threshold, is what would separate them"),
              length(tied), n_strains, best, stats::median(d$n_informative_sites))
    } else if (length(tied) > 1L) {
      sprintf(paste("consistent with %d of %d strains, which the panel cannot",
                    "discriminate between at these sites"),
              length(tied), n_strains)
    } else {
      "a single best-matching strain, separated from the next candidate"
    },
    stringsAsFactors = FALSE
  )
})
assignment <- do.call(rbind, assign_rows)
assignment <- assignment[order(-assignment$assignable, -assignment$best_concordance), ,
                         drop = FALSE]

n_assignable <- sum(assignment$assignable)
hl_log(nrow(assignment), " (block, pair) group(s) ranked; ", n_assignable,
       " assignable, ", nrow(assignment) - n_assignable,
       " refused because too much of the panel ties")
if (!n_assignable) {
  hl_log("NO BLOCK IS ASSIGNABLE. This is a statement about resolution, not a ",
         "failure: RNA-derived fixed differences are sparse, and a dozen sites ",
         "cannot separate fifty laboratory strains that share haplotypes by descent.")
}
# How many blocks never reached the ranking at all, which the previous version did
# not report -- a table of 40 rows drawn from 141 blocks reads as 141 assessed.
n_groups_total <- length(unique(paste(conc$block, conc$pair, sep = "|")))
hl_log(n_groups_total - nrow(assignment), " of ", n_groups_total,
       " (block, pair) group(s) had fewer than ", MIN_SITES,
       " informative sites and were not ranked")

hl_write(assignment, as.character(O$assignment),
         params = list(min_informative_sites = MIN_SITES,
                       tie_margin = 0.02, separation_margin = 0.05,
                       uninformative_tie_fraction = UNINFORMATIVE_TIE_FRACTION,
                       grouping = "one row per (block, pair), never per block alone"))

print(utils::head(assignment[, c("block", "pair", "n_informative_sites",
                                "n_strains_compared", "best_concordance",
                                "n_tied_strains", "assignable")], 10),
      row.names = FALSE)
for (i in seq_len(nrow(assignment))) {
  hl_log(assignment$block[i], " -> ", assignment$best_strains[i],
         " (", assignment$best_concordance[i], " over ",
         assignment$n_informative_sites[i], " sites): ",
         assignment$interpretation[i])
}

hl_log("module 10b complete")
