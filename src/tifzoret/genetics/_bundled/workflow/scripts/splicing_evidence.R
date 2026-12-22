# =============================================================================
# Module 08d — is a differential junction genetics, or is it biology?
# =============================================================================
# This is the module's actual contribution, and the reason it is part of Hachlafa
# rather than a standalone splicing tool.
#
# A variant in a donor or acceptor motif changes splicing IN CIS. So when the groups
# being compared differ genetically, a differential junction is not evidence against
# the null of "no biological difference" — it is exactly what a divergent haplotype
# produces. Reporting it as a treatment effect is the same error module 11 exists to
# prevent for expression, with the additional sting that splicing is more directly
# sequence-determined than expression is, so the false-positive rate is higher.
#
# TWO INDEPENDENT ROUTES TO A GENETIC EXPLANATION are checked, and they are kept
# separate because they catch different things:
#
#   IN A BLOCK        the junction lies inside a divergent haplotype block. Positional
#                     and coarse: it says the animals differ genetically across this
#                     region, without naming a mechanism.
#   SPLICE-SITE VARIANT  a fixed difference between the two cells sits within
#                     `splice_site_window` bp of this junction's own donor or acceptor.
#                     Mechanistic and specific, and it can fire OUTSIDE any called
#                     block — a single divergent site is not a haplotype block but is
#                     more than sufficient to move a splice site. Folding this into the
#                     block test would lose exactly the cases where the evidence is
#                     strongest.
#
# A LIMITATION OF THE SECOND ROUTE, stated because it is systematic rather than
# incidental. It reads the frequency-based fixed-difference table, which needs both
# cells genotyped at a site. But a junction whose usage collapses in one cell removes
# the coverage of its own flanking exonic bases in that cell, so the sites this route
# most wants to inspect are disproportionately the ones the frequency scan dropped as
# missing data. Such rows are marked `splice_site_uncallable`, where the ABSENCE of a
# variant call carries no information and the block route is what classifies the
# junction. This is the same blindness module 04e exists to correct for whole loci.
#
# THE CLASSES mirror module 11 deliberately, so a reader who has understood one table
# has understood both:
#
#   BACKGROUND        differential on a confounded contrast, with a genetic explanation
#                     available (in a block, or a splice-site variant, or both).
#   UNRESOLVED        differential on a confounded contrast with no genetic explanation
#                     found. Neither dismissable nor claimable.
#   INTERPRETABLE     differential on a contrast module 04 found clean.
#   NOT_DIFFERENTIAL  no usage difference to explain.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("splicing evidence")

WINDOW <- as.integer(P$window)
FDR <- as.numeric(P$fdr)

res <- utils::read.delim(as.character(I$results), stringsAsFactors = FALSE)
if ("status" %in% colnames(res)) {
  out <- data.frame(status = "not run",
                    reason = "no differential-usage table was produced upstream",
                    stringsAsFactors = FALSE)
  hl_write(out, as.character(O$evidence))
  hl_write(out, as.character(O$verdict))
  hl_log("NOT RUN: nothing to classify")
  quit(save = "no", status = 0)
}
hl_assert_cols(res, c("pair", "junction", "chrom", "start", "end", "differential"),
               "differential junctions")
res$differential <- as.logical(res$differential)
hl_log(nrow(res), " junction-contrast rows, ", sum(res$differential, na.rm = TRUE),
       " differential")

blocks <- utils::read.delim(as.character(I$blocks), stringsAsFactors = FALSE)
safety <- utils::read.delim(as.character(I$contrast_safety), stringsAsFactors = FALSE)

# --- route 1: inside a divergent block ----------------------------------------
# Overlap of the junction's own span with the block, the same rule modules 04 and 11
# use, so every table in the project agrees about what "inside a block" means.

res$in_divergent_block <- FALSE
res$block <- NA_character_
if (nrow(blocks) && "chrom" %in% colnames(blocks)) {
  for (k in seq_len(nrow(blocks))) {
    sel <- res$pair == blocks$pair[k] & res$chrom == blocks$chrom[k] &
      res$end >= blocks$start[k] & res$start <= blocks$end[k]
    res$in_divergent_block[sel] <- TRUE
    res$block[sel] <- paste0(blocks$chrom[k], ":",
                             format(blocks$start[k], scientific = FALSE), "-",
                             format(blocks$end[k], scientific = FALSE))
  }
}
hl_log(sum(res$in_divergent_block), " row(s) inside a divergent haplotype block")

# --- route 2: a fixed difference at this junction's own splice sites -----------

res$splice_site_variant <- NA_character_
res$n_splice_site_variants <- 0L
# A THIRD STATE, distinct from "no variant found". A site where one cell has no
# genotype call at all cannot be judged either way, and conflating that with "no
# fixed difference here" is the same missing-versus-absent error the ancestry module
# exists to correct. It also is not rare in this particular test: a junction whose
# usage collapses in one cell takes the coverage of its own flanking exonic bases with
# it, so the very sites route 2 most wants to inspect are the ones the frequency scan
# is most likely to have dropped. When this is TRUE the absence of a variant call is
# uninformative, and route 1 is what carries the classification.
res$splice_site_uncallable <- FALSE

pv_path <- as.character(I$per_variant)
if (file.exists(pv_path)) {
  pv_all <- utils::read.delim(gzfile(pv_path), stringsAsFactors = FALSE)
  fixed_col <- intersect(c("fixed_difference", "is_fixed_difference"), colnames(pv_all))
  if (length(fixed_col) && all(c("pair", "chrom", "pos") %in% colnames(pv_all))) {
    pv <- pv_all[as.logical(pv_all[[fixed_col[1]]]) %in% TRUE, , drop = FALSE]
    hl_log(nrow(pv), " fixed difference(s) available to check against splice sites")

    # Sites where either cell contributed no called genotype.
    n_cols <- intersect(c("n_a", "n_b"), colnames(pv_all))
    blind <- if (length(n_cols) == 2L) {
      pv_all[pv_all$n_a == 0 | pv_all$n_b == 0, , drop = FALSE]
    } else {
      pv_all[0, , drop = FALSE]
    }
    hl_log(nrow(blind), " site(s) uncalled in one cell, where a variant test is blind")

    in_window <- function(tab, i) {
      # The donor is the intron's first base and the acceptor its last, so a window
      # around each end covers the motif on both sides of the boundary.
      tab$pair == res$pair[i] & tab$chrom == res$chrom[i] &
        (abs(tab$pos - res$start[i]) <= WINDOW | abs(tab$pos - res$end[i]) <= WINDOW)
    }
    for (i in seq_len(nrow(res))) {
      near <- in_window(pv, i)
      n <- sum(near)
      res$n_splice_site_variants[i] <- n
      if (n) {
        res$splice_site_variant[i] <- paste0(
          res$chrom[i], ":", paste(utils::head(sort(pv$pos[near]), 4), collapse = ",")
        )
      }
      if (nrow(blind)) res$splice_site_uncallable[i] <- any(in_window(blind, i))
    }
    hl_log(sum(res$n_splice_site_variants > 0),
           " row(s) with a fixed difference within ", WINDOW, " bp of a splice site")
    hl_log(sum(res$splice_site_uncallable & res$n_splice_site_variants == 0),
           " row(s) where the splice site could not be genotyped in one cell, so the",
           " absence of a variant there is uninformative")
  } else {
    hl_log("per-variant divergence lacks the expected columns; ",
           "splice-site variant evidence unavailable")
  }
} else {
  hl_log("no per-variant divergence table; splice-site variant evidence unavailable")
}

# --- is the contrast confounded? ---------------------------------------------

confounded_pair <- function(pair) {
  parts <- strsplit(pair, "__", fixed = TRUE)[[1]]
  if (length(parts) != 2L) return(NA)
  hit <- grepl(parts[1], safety$cells, fixed = TRUE) &
    grepl(parts[2], safety$cells, fixed = TRUE)
  if (!any(hit)) {
    # A pair with a called block is confounded by construction.
    return(pair %in% blocks$pair)
  }
  any(as.logical(safety$confounded[hit]), na.rm = TRUE)
}
pair_conf <- vapply(unique(res$pair), confounded_pair, logical(1))
res$contrast_confounded <- pair_conf[res$pair]
for (p in names(pair_conf)) {
  hl_log("  ", p, ": ", ifelse(pair_conf[[p]], "CONFOUNDED", "clean"))
}

# --- classify -----------------------------------------------------------------

hl_section("classification")

res$genetic_explanation <- res$in_divergent_block | res$n_splice_site_variants > 0
res$class <- ifelse(
  !res$differential | is.na(res$differential), "NOT_DIFFERENTIAL",
  ifelse(!res$contrast_confounded, "INTERPRETABLE",
         ifelse(res$genetic_explanation, "BACKGROUND", "UNRESOLVED")))

res$class_reason <- ifelse(
  res$class == "NOT_DIFFERENTIAL",
  "no usage difference at this FDR and effect-size floor",
  ifelse(res$class == "INTERPRETABLE",
         "differential on a contrast with no detected background divergence",
         ifelse(res$class == "BACKGROUND",
                ifelse(res$n_splice_site_variants > 0,
                       paste("a fixed difference sits at this junction's own splice",
                             "site, which changes splicing in cis: genetic background",
                             "is a sufficient and mechanistic explanation"),
                       ifelse(res$splice_site_uncallable,
                              paste("inside a divergent haplotype block on a",
                                    "confounded contrast. The splice site itself could",
                                    "not be genotyped in one cell, so no variant was",
                                    "sought there and its absence means nothing"),
                              paste("inside a divergent haplotype block on a confounded",
                                    "contrast: genetic background is a sufficient",
                                    "explanation"))),
                paste("differential on a confounded contrast with no block and no",
                      "splice-site variant found: the usage difference is not",
                      "explained by the genetics detected here, yet the contrast",
                      "remains confounded"))))

res <- res[order(res$pair, factor(res$class,
                                 levels = c("BACKGROUND", "UNRESOLVED",
                                            "INTERPRETABLE", "NOT_DIFFERENTIAL")),
                 res$q_value), , drop = FALSE]
hl_write(res, as.character(O$evidence),
         params = list(fdr = FDR, splice_site_window = WINDOW,
                       routes = "haplotype block overlap; fixed difference at a splice site"))

tab <- table(res$pair, res$class)
for (p in rownames(tab)) {
  hl_log(p, ": ", paste(sprintf("%s=%d", colnames(tab), tab[p, ]), collapse = "  "))
}

# --- verdict ------------------------------------------------------------------

hl_section("verdict")

rows <- list()
for (p in unique(res$pair)) {
  d <- res[res$pair == p, , drop = FALSE]
  n_diff <- sum(d$differential, na.rm = TRUE)
  n_bg <- sum(d$class == "BACKGROUND")
  n_unres <- sum(d$class == "UNRESOLVED")
  n_interp <- sum(d$class == "INTERPRETABLE")
  n_site <- sum(d$differential & d$n_splice_site_variants > 0, na.rm = TRUE)
  rows[[length(rows) + 1L]] <- data.frame(
    pair = p,
    contrast_confounded = isTRUE(pair_conf[[p]]),
    n_tested = nrow(d),
    n_differential = n_diff,
    n_background = n_bg,
    n_unresolved = n_unres,
    n_interpretable = n_interp,
    n_with_splice_site_variant = n_site,
    frac_explained_by_genetics = round(n_bg / max(n_diff, 1), 4),
    interpretation = if (!n_diff) {
      "no differential junction usage at this threshold"
    } else if (!isTRUE(pair_conf[[p]])) {
      sprintf(paste("%d differential junction(s) on a contrast with no detected",
                    "background divergence: reportable as biology"), n_diff)
    } else if (n_bg == n_diff) {
      sprintf(paste("every one of the %d differential junction(s) has a genetic",
                    "explanation (%d with a fixed difference at the splice site",
                    "itself), so none of them is evidence of a biological effect"),
              n_diff, n_site)
    } else {
      sprintf(paste("%d of %d differential junction(s) are explained by background",
                    "genetics; %d remain unresolved on a contrast that is confounded",
                    "regardless, so they can be neither dismissed nor claimed"),
              n_bg, n_diff, n_unres)
    },
    stringsAsFactors = FALSE
  )
}
verdict <- do.call(rbind, rows)
hl_write(verdict, as.character(O$verdict),
         params = list(fdr = FDR, splice_site_window = WINDOW))
print(verdict[, c("pair", "n_differential", "n_background", "n_unresolved",
                  "n_interpretable")], row.names = FALSE)
for (i in seq_len(nrow(verdict))) {
  hl_log(verdict$pair[i], ": ", verdict$interpretation[i])
}
hl_log("module 08d complete")
