# =============================================================================
# Module 04d — ancestry verdict and contrast safety
# =============================================================================
# Names the PATTERN of background divergence, then says which comparisons survive
# it. This is the module's payload: coordinates are useful, but what an analyst
# needs is to know which of their planned contrasts are still interpretable.
#
# Three patterns are distinguished, and they have opposite consequences:
#
#   ONE CELL DIVERGES from the other three. The cell is not congenic with the
#   rest of the cohort. Every contrast touching it is confounded, including both
#   main effects and the interaction, because a single divergent cell loads onto
#   all of them simultaneously. Contrasts avoiding it remain clean.
#
#   DIVERGENCE TRACKS A FACTOR. The two lines are not congenic. Every contrast
#   across that factor is confounded; contrasts WITHIN a level remain clean. This
#   is the classic passenger-locus situation from constructing a conditional
#   allele and a driver on different backgrounds.
#
#   NO DETECTABLE DIVERGENCE. Nothing to correct for, which is worth stating
#   positively rather than by silence.
#
# The two patterns can co-occur, and did in the cohort that motivated Hachlafa:
# one cell carried a divergent MHC haplotype AND the two colonies differed at
# further loci elsewhere. So patterns are reported independently rather than as a
# single classification.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("ancestry verdict")

group_by <- as.character(P$group_by)
factors <- as.character(P$factors)
if (!length(factors)) factors <- group_by

hl_assert_files(c(I$windows, I$blocks, I$summary, I$samples))

# Presence/absence divergence is a SEPARATE evidence class and must be combined
# with the frequency-based count, not compared against it. The two measure different
# things: a fixed difference means both cells were genotyped and share no allele; a
# presence/absence interval means one cell has no sequence to genotype at all. A
# contrast can be clean on one and badly confounded on the other - which is exactly
# what happened in the cohort that motivated Hachlafa, where the original MHC finding
# was entirely presence/absence and the frequency scan called that contrast clean.
pa_path <- if (length(I$presence_absence)) as.character(I$presence_absence)[1] else NA_character_
pa_intervals <- function(pair) 0L
if (!is.na(pa_path) && file.exists(pa_path)) {
  pa <- utils::read.delim(pa_path, stringsAsFactors = FALSE)
  if ("pair" %in% colnames(pa) && "n_intervals" %in% colnames(pa)) {
    pa_lookup <- stats::setNames(as.integer(pa$n_intervals), pa$pair)
    pa_intervals <- function(pair) {
      v <- unname(pa_lookup[pair])
      if (is.null(v) || is.na(v)) 0L else v
    }
    hl_log("presence/absence intervals per pair: ",
           paste(sprintf("%s=%d", pa$pair, pa$n_intervals), collapse = "  "))
  } else {
    hl_log("presence/absence summary present but empty; frequency evidence only")
  }
} else {
  hl_log("no presence/absence summary; frequency evidence only")
}

samples <- hl_read_samples(I$samples)
hl_assert_cols(samples, group_by, "sample sheet")
samples$cell <- apply(samples[, group_by, drop = FALSE], 1, paste, collapse = "_")

summary_tab <- utils::read.delim(I$summary, stringsAsFactors = FALSE)
blocks <- utils::read.delim(I$blocks, stringsAsFactors = FALSE)
hl_assert_cols(summary_tab, c("pair", "cell_a", "cell_b",
                              "total_fixed_differences", "max_fst"), "divergence summary")

cells <- sort(unique(samples$cell))
hl_log(length(cells), " cells, ", nrow(summary_tab), " pairs, ",
       nrow(blocks), " blocks")

# --- what counts as diverged -------------------------------------------------
# The background rate of apparent fixed difference depends on depth, annotation
# and aligner, and is not knowable a priori, so the criterion must be derived from
# the data. But a criterion referenced to the MEDIAN fails exactly when it matters
# most: if half the pairs are diverged, the median sits inside the diverged group
# and a multiple of it exceeds the real divergence, so nothing is flagged. In a
# 2x2 design a single non-congenic cell diverges in 3 of 6 pairs, which is
# precisely that case.
#
# So the split is found rather than assumed: sort the per-pair counts and cut at
# the largest multiplicative gap. This makes no assumption about what fraction of
# pairs is affected, which is the quantity in question. A cut is only accepted if
# the two groups are separated by at least SEPARATION-fold AND the upper group
# clears an absolute floor, so a cohort with no real divergence yields no split
# rather than an arbitrary one.

fixed <- summary_tab$total_fixed_differences
FLOOR <- 10L
SEPARATION <- 3

find_split <- function(counts) {
  ord <- sort(unique(counts))
  if (length(ord) < 2L) return(NA_real_)
  # multiplicative gaps, guarded against zero
  lower <- ord[-length(ord)]
  upper <- ord[-1]
  ratio <- (upper + 1) / (lower + 1)
  k <- which.max(ratio)
  if (ratio[k] < SEPARATION) return(NA_real_)
  upper[k]
}

# A gap-based split needs several pairs to find a gap BETWEEN. A two-cell design
# yields exactly one pairwise comparison and a three-cell design yields three, so
# below MIN_PAIRS_FOR_GAP the relative criterion is undefined and the absolute floor
# is the only available rule. This matters because a simple two-group comparison is
# the commonest design there is: without the fallback, a cohort with a real block
# would be reported as having no detectable divergence.
MIN_PAIRS_FOR_GAP <- 4L

if (length(fixed) < MIN_PAIRS_FOR_GAP) {
  threshold <- FLOOR
  hl_log("only ", length(fixed), " pair(s): too few for a gap-based split, so the ",
         "absolute floor of ", FLOOR, " fixed differences is used instead")
} else {
  split_at <- find_split(fixed)
  if (is.na(split_at) || split_at < FLOOR) {
    # No defensible split among enough pairs to look for one. Setting the threshold
    # above the maximum marks nothing as diverged, which is the correct conclusion
    # rather than a failure.
    threshold <- max(FLOOR, max(fixed, na.rm = TRUE) + 1)
    hl_log("no separable divergence: no pair group is ", SEPARATION,
           "x above another and over the floor of ", FLOOR)
  } else {
    threshold <- split_at
    hl_log("divergence threshold ", threshold,
           " fixed differences, found as the largest multiplicative gap in the ",
           "per-pair counts (separation >= ", SEPARATION, "x, floor ", FLOOR, ")")
  }
}
summary_tab$n_presence_absence <- vapply(summary_tab$pair, pa_intervals, integer(1))

# A pair diverges if EITHER class of evidence says so. Requiring both would let a
# purely presence/absence confound pass as clean, which is the specific failure this
# addition exists to prevent.
PA_FLOOR <- 3L
summary_tab$diverged <- fixed >= threshold |
  summary_tab$n_presence_absence >= PA_FLOOR
summary_tab$divergence_evidence <- ifelse(
  fixed >= threshold & summary_tab$n_presence_absence >= PA_FLOOR, "both",
  ifelse(fixed >= threshold, "fixed differences",
         ifelse(summary_tab$n_presence_absence >= PA_FLOOR,
                "presence/absence only", "none")))
for (i in order(-fixed)) {
  hl_log(sprintf("  %-30s %6d fixed, %4d presence/absence, max Fst %.4f  [%s]%s",
                 summary_tab$pair[i], fixed[i],
                 summary_tab$n_presence_absence[i], summary_tab$max_fst[i],
                 summary_tab$divergence_evidence[i],
                 ifelse(summary_tab$diverged[i], "  <- DIVERGED", "")))
}

div_between <- function(a, b) {
  sel <- (summary_tab$cell_a == a & summary_tab$cell_b == b) |
    (summary_tab$cell_a == b & summary_tab$cell_b == a)
  if (!any(sel)) return(NA_integer_)
  summary_tab$total_fixed_differences[which(sel)[1]]
}

# --- pattern 1: a single divergent cell --------------------------------------

verdict <- list()

for (cell in cells) {
  involving <- summary_tab[summary_tab$cell_a == cell | summary_tab$cell_b == cell, ,
                           drop = FALSE]
  others <- summary_tab[summary_tab$cell_a != cell & summary_tab$cell_b != cell, ,
                        drop = FALSE]
  if (!nrow(involving) || !nrow(others)) next

  mean_in <- mean(involving$total_fixed_differences, na.rm = TRUE)
  mean_out <- mean(others$total_fixed_differences, na.rm = TRUE)
  all_involving_diverged <- all(involving$diverged)
  none_other_diverged <- !any(others$diverged)

  # The signature is asymmetry: every pair touching this cell diverges and no
  # pair among the others does. That is what a non-congenic single group looks
  # like, and it is distinguishable from a factor-level difference only this way.
  is_outlier <- all_involving_diverged && none_other_diverged

  verdict[[length(verdict) + 1L]] <- data.frame(
    pattern = "divergent_cell",
    target = cell,
    supported = is_outlier,
    mean_fixed_involving = round(mean_in, 1),
    mean_fixed_excluding = round(mean_out, 1),
    detail = sprintf(
      paste("every pair involving %s diverges: %s; pairs among the other cells:",
            "%s. %s"),
      cell,
      ifelse(all_involving_diverged, "yes", "no"),
      ifelse(none_other_diverged, "none diverge", "some diverge"),
      if (is_outlier) {
        paste0(cell, " is not congenic with the rest of the cohort. Every contrast ",
               "touching it is confounded, including both main effects and the ",
               "interaction, because one divergent cell loads onto all of them.")
      } else {
        "pattern not supported for this cell."
      }
    ),
    stringsAsFactors = FALSE
  )
}

# --- pattern 2: divergence tracking a factor ---------------------------------

for (fac in factors) {
  if (!fac %in% colnames(samples)) next
  level_of <- stats::setNames(
    samples[[fac]][match(cells, samples$cell)], cells
  )
  if (length(unique(level_of)) < 2L) next

  between <- c()
  within <- c()
  for (i in seq_len(nrow(summary_tab))) {
    a <- summary_tab$cell_a[i]
    b <- summary_tab$cell_b[i]
    if (is.na(level_of[[a]]) || is.na(level_of[[b]])) next
    if (level_of[[a]] == level_of[[b]]) {
      within <- c(within, summary_tab$total_fixed_differences[i])
    } else {
      between <- c(between, summary_tab$total_fixed_differences[i])
    }
  }
  if (!length(between) || !length(within)) next

  # Tracking means EVERY between-level pair diverges and NO within-level pair
  # does. A partial pattern is reported as unsupported rather than as weak
  # evidence, because a factor that only sometimes carries divergence is better
  # explained by the single-cell pattern.
  between_all <- all(between >= threshold)
  within_none <- all(within < threshold)
  tracks <- between_all && within_none

  verdict[[length(verdict) + 1L]] <- data.frame(
    pattern = "factor_tracking",
    target = fac,
    supported = tracks,
    mean_fixed_involving = round(mean(between), 1),
    mean_fixed_excluding = round(mean(within), 1),
    detail = sprintf(
      "between-level pairs %s (mean %.1f fixed); within-level pairs %s (mean %.1f). %s",
      ifelse(between_all, "all diverge", "do not all diverge"), mean(between),
      ifelse(within_none, "none diverge", "include diverging pairs"), mean(within),
      if (tracks) {
        paste0("the levels of '", fac, "' are not congenic. Every contrast across ",
               fac, " is confounded; contrasts within a level remain clean.")
      } else {
        "pattern not supported for this factor."
      }
    ),
    stringsAsFactors = FALSE
  )
}

if (!length(verdict)) {
  any_diverged <- any(summary_tab$diverged, na.rm = TRUE)
  verdict[[1]] <- data.frame(
    pattern = "insufficient_structure",
    target = NA_character_,
    supported = any_diverged,
    mean_fixed_involving = round(mean(fixed, na.rm = TRUE), 1),
    mean_fixed_excluding = NA_real_,
    detail = if (any_diverged) {
      paste0(
        "the cells diverge (", max(fixed, na.rm = TRUE), " fixed differences at ",
        "most), but with ", length(cells), " cell(s) and ", length(fixed),
        " pair(s) there is no way to tell whether one cell is non-congenic or the ",
        "levels of a factor differ: both patterns need additional pairs to ",
        "contrast against. Treat every contrast between these cells as confounded."
      )
    } else {
      "too few cells or factors to test a divergence pattern"
    },
    stringsAsFactors = FALSE
  )
}

vd <- do.call(rbind, verdict)

if (!any(vd$supported)) {
  vd <- rbind(vd, data.frame(
    pattern = "no_detectable_divergence", target = NA_character_, supported = TRUE,
    mean_fixed_involving = round(mean(fixed, na.rm = TRUE), 1),
    mean_fixed_excluding = NA_real_,
    detail = paste("no pair exceeded the divergence threshold in a structured way;",
                   "no background correction is indicated by these data"),
    stringsAsFactors = FALSE
  ))
}

hl_write(vd, as.character(O$verdict),
         params = list(threshold_fixed_differences = threshold,
                       threshold_method = "largest multiplicative gap",
                       separation_required = SEPARATION, floor = FLOOR))

hl_section("patterns")
for (i in seq_len(nrow(vd))) {
  if (!vd$supported[i]) next
  hl_log(toupper(vd$pattern[i]),
         if (!is.na(vd$target[i])) paste0(" [", vd$target[i], "]") else "",
         ": ", vd$detail[i])
}


# --- contrast safety ---------------------------------------------------------
# Enumerate the contrasts a factorial design invites, and mark each as
# interpretable or confounded. This is what downstream modules and the analyst
# consume; it converts a genetics result into an analysis decision.

hl_section("contrast safety")

safety <- list()

# simple effects: within each combination of the other factors, contrast the
# levels of one factor
for (fac in factors) {
  if (!fac %in% colnames(samples)) next
  other <- setdiff(group_by, fac)
  meta <- unique(samples[, c("cell", group_by), drop = FALSE])
  strata <- if (length(other)) {
    unique(meta[, other, drop = FALSE])
  } else {
    data.frame(dummy = 1)
  }

  for (s in seq_len(nrow(strata))) {
    sel <- rep(TRUE, nrow(meta))
    label_parts <- c()
    for (col in other) {
      sel <- sel & meta[[col]] == strata[[col]][s]
      label_parts <- c(label_parts, paste0(col, "=", strata[[col]][s]))
    }
    involved <- meta$cell[sel]
    if (length(involved) < 2L) next

    for (pair in utils::combn(involved, 2L, simplify = FALSE)) {
      worst <- div_between(pair[1], pair[2])
      forward <- paste(pair, collapse = "__")
      reverse <- paste(rev(pair), collapse = "__")
      worst_pa <- pa_intervals(if (forward %in% summary_tab$pair) forward else reverse)
      label <- if (length(label_parts)) paste0(fac, " within ", paste(label_parts, collapse = ", ")) else fac
      if (length(involved) > 2L) label <- paste0(label, " (", paste(pair, collapse = " vs "), ")")
      confounded <- (is.finite(worst) && worst >= threshold) ||
        (is.finite(worst_pa) && worst_pa >= PA_FLOOR)

      safety[[length(safety) + 1L]] <- data.frame(
        contrast = label,
        kind = "simple_effect",
        cells = paste(pair, collapse = " vs "),
        worst_pair_fixed = if (is.finite(worst)) worst else NA_integer_,
        worst_pair_presence_absence = if (is.finite(worst_pa)) worst_pa else NA_integer_,
        confounded = confounded,
        recommendation = if (confounded) {
          if (is.finite(worst) && worst >= threshold) {
            "not interpretable: fixed differences lie on the comparison axis"
          } else {
            paste("not interpretable: presence/absence divergence lies on the",
                  "comparison axis. A frequency-based scan alone would have called",
                  "this contrast clean, because absent sequence yields no genotype")
          }
        } else {
          "interpretable: both cells share genetic background on both evidence classes"
        },
        stringsAsFactors = FALSE
      )
    }
  }
}

# the interaction touches every cell, so it is confounded if ANY pair diverges
worst_any <- suppressWarnings(max(fixed, na.rm = TRUE))
worst_pa_any <- suppressWarnings(max(summary_tab$n_presence_absence, na.rm = TRUE))
if (length(factors) > 1L) safety[[length(safety) + 1L]] <- data.frame(
  contrast = paste(factors, collapse = " x "),
  kind = "interaction",
  cells = paste(cells, collapse = ", "),
  worst_pair_fixed = if (is.finite(worst_any)) worst_any else NA_integer_,
  worst_pair_presence_absence = if (is.finite(worst_pa_any)) worst_pa_any else NA_integer_,
  confounded = (is.finite(worst_any) && worst_any >= threshold) ||
    (is.finite(worst_pa_any) && worst_pa_any >= PA_FLOOR),
  recommendation = if ((is.finite(worst_any) && worst_any >= threshold) ||
                       (is.finite(worst_pa_any) && worst_pa_any >= PA_FLOOR)) {
    paste("not interpretable: an interaction is a difference of differences over",
          "all cells, so divergence anywhere in the design contaminates it")
  } else {
    "interpretable: no cell pair exceeds the divergence threshold"
  },
  stringsAsFactors = FALSE
)

sf <- do.call(rbind, safety)
sf <- sf[order(sf$confounded, sf$kind, sf$contrast), , drop = FALSE]
hl_write(sf, as.character(O$contrast_safety),
         params = list(threshold_fixed_differences = threshold))

print(sf[, c("contrast", "kind", "worst_pair_fixed", "confounded")], row.names = FALSE)

n_ok <- sum(!sf$confounded)
hl_log(n_ok, " of ", nrow(sf), " enumerated contrasts are interpretable")
if (n_ok == 0L) {
  hl_log("WARNING: no enumerated contrast is free of background divergence. ",
         "Littermate controls are the only reliable remedy.")
}

hl_log("module 04d complete")
