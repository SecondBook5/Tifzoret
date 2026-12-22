# =============================================================================
# Module 04b — windowed divergence between design cells
# =============================================================================
# For every pair of design cells, quantifies how different their allele
# frequencies are, per variant and in sliding windows.
#
# WHY EVERY PAIR OF CELLS, NOT EVERY FACTOR LEVEL. Contrasting factor levels
# (genotype A against genotype B) collapses the cells within each level, and so
# cannot distinguish "the two lines differ" from "one cell differs from the other
# three". When a confound is suspected that distinction is the entire question,
# and it is visible only cell by cell. The number of pairs is small, so there is
# no reason to economise here.
#
# WHY HUDSON'S FST. Weir-Cockerham's estimator is defined with many populations
# of comparable size in mind, and is biased when sample sizes are small and
# unequal - which describes essentially every designed experiment. Hudson's
# estimator is unbiased with respect to sample size (Bhatia et al. 2013), and is
# aggregated as a RATIO OF AVERAGES rather than an average of ratios: summing
# numerators and denominators separately across a window. Averaging per-variant
# ratios weights uninformative low-frequency sites equally with informative ones
# and is the more common of the two mistakes.
#
# FIXED DIFFERENCES are tracked separately from Fst. A locus present in one cell
# and absent in another is the signature this module exists to find, and it is
# better described by counting sites that share no allele than by a variance
# ratio that saturates.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("windowed divergence between design cells")

WINDOW <- as.integer(P$window)
STEP <- as.integer(P$step)
MIN_SITES <- as.integer(P$min_sites)
METRIC <- as.character(P$metric)

hl_log("window ", format(WINDOW, big.mark = ","), " bp, step ",
       format(STEP, big.mark = ","), " bp, min ", MIN_SITES, " sites/window")

# --- inputs ------------------------------------------------------------------

hl_assert_files(c(I$freq, I$fai))

fai <- utils::read.table(I$fai, header = FALSE, stringsAsFactors = FALSE)[, 1:2]
colnames(fai) <- c("chrom", "length")
contig_length <- stats::setNames(as.numeric(fai$length), fai$chrom)

freq <- utils::read.delim(gzfile(I$freq), stringsAsFactors = FALSE,
                          check.names = FALSE)
hl_assert_cols(freq, c("chrom", "pos", "ref", "alt"), "allele-frequency table")

cells <- sub("^af_", "", grep("^af_", colnames(freq), value = TRUE))
if (length(cells) < 2L) {
  hl_stop(
    "only ", length(cells), " design cell(s) present; divergence needs at least two",
    fix = "check design.group_by, and that the sample sheet spans more than one cell"
  )
}
hl_log(nrow(freq), " variants across ", length(cells), " cells: ",
       paste(cells, collapse = ", "))

af <- as.matrix(freq[, paste0("af_", cells), drop = FALSE])
nc <- as.matrix(freq[, paste0("n_called_", cells), drop = FALSE])
colnames(af) <- cells
colnames(nc) <- cells

pairs <- utils::combn(cells, 2L, simplify = FALSE)
hl_log(length(pairs), " cell pairs to scan")


# --- per-variant divergence --------------------------------------------------

#' Hudson's Fst numerator and denominator for two populations
#'
#' Returned separately so windows can be aggregated as a ratio of averages.
#' `n` are the counts of called ANIMALS; the allele count is twice that under
#' diploidy, which is the sample size the bias correction requires.
hudson_terms <- function(p1, p2, n1, n2) {
  a1 <- 2 * n1
  a2 <- 2 * n2
  num <- (p1 - p2)^2 -
    (p1 * (1 - p1)) / pmax(a1 - 1, 1) -
    (p2 * (1 - p2)) / pmax(a2 - 1, 1)
  den <- p1 * (1 - p2) + p2 * (1 - p1)
  list(num = num, den = den)
}

per_variant <- vector("list", length(pairs))

for (k in seq_along(pairs)) {
  a <- pairs[[k]][1]
  b <- pairs[[k]][2]

  p1 <- af[, a]
  p2 <- af[, b]
  n1 <- nc[, a]
  n2 <- nc[, b]

  # A frequency is undefined where nothing was called; such a variant is
  # uninformative for THIS pair while remaining usable for others, so it is
  # dropped per pair rather than globally.
  usable <- !is.na(p1) & !is.na(p2) & n1 > 0 & n2 > 0

  terms <- hudson_terms(p1, p2, n1, n2)
  fst <- ifelse(terms$den > 0, terms$num / terms$den, NA_real_)

  per_variant[[k]] <- data.frame(
    pair = paste(a, b, sep = "__"),
    cell_a = a,
    cell_b = b,
    chrom = freq$chrom,
    pos = freq$pos,
    af_a = p1,
    af_b = p2,
    n_a = n1,
    n_b = n2,
    delta_af = abs(p1 - p2),
    fst_num = terms$num,
    fst_den = terms$den,
    # Hudson's estimator is unbiased and so can go slightly negative; truncating
    # at zero for reporting while keeping the raw terms for aggregation.
    fst = pmax(fst, 0),
    # A fixed difference shares no allele between the two cells. Requiring both
    # cells to be called guards against reading absence of data as absence of
    # allele, which is the error this whole module is designed to avoid.
    fixed_difference = usable & ((p1 == 0 & p2 == 1) | (p1 == 1 & p2 == 0)),
    usable = usable,
    stringsAsFactors = FALSE
  )
  hl_log("  ", a, " vs ", b, ": ", sum(usable), " usable variants, ",
         sum(per_variant[[k]]$fixed_difference, na.rm = TRUE), " fixed differences")
}

pv <- do.call(rbind, per_variant)
gz <- gzfile(as.character(O$per_variant), "w")
utils::write.table(pv, gz, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)
hl_log("wrote per-variant divergence: ", nrow(pv), " rows")


# --- windowed aggregation ----------------------------------------------------

hl_section("windowed aggregation")

windows <- list()

for (chrom in unique(pv$chrom)) {
  len <- contig_length[[chrom]]
  if (is.null(len) || is.na(len)) {
    hl_log("skipping ", chrom, ": absent from the reference index")
    next
  }
  starts <- seq(1, max(len - WINDOW + 1, 1), by = STEP)
  sub_chrom <- pv[pv$chrom == chrom & pv$usable, , drop = FALSE]
  if (!nrow(sub_chrom)) next

  for (pair in unique(sub_chrom$pair)) {
    d <- sub_chrom[sub_chrom$pair == pair, , drop = FALSE]
    if (!nrow(d)) next
    # Windows overlap, so a variant belongs to several; membership is therefore
    # resolved per window rather than by assigning each variant to one bin.
    for (w in seq_along(starts)) {
      lo <- starts[w]
      hi <- min(lo + WINDOW - 1, len)
      sel <- d$pos >= lo & d$pos <= hi
      n <- sum(sel)
      if (n < MIN_SITES) next
      num <- sum(d$fst_num[sel], na.rm = TRUE)
      den <- sum(d$fst_den[sel], na.rm = TRUE)
      windows[[length(windows) + 1L]] <- data.frame(
        pair = pair,
        cell_a = d$cell_a[1],
        cell_b = d$cell_b[1],
        chrom = chrom,
        start = lo,
        end = hi,
        n_sites = n,
        # ratio of averages, not average of ratios
        fst = if (den > 0) max(num / den, 0) else NA_real_,
        mean_delta_af = mean(d$delta_af[sel], na.rm = TRUE),
        # per-window counts: windows overlap, so these must NOT be summed
        # across windows to obtain a genome-wide total
        n_fixed = sum(d$fixed_difference[sel], na.rm = TRUE),
        frac_fixed = mean(d$fixed_difference[sel], na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }
  }
  hl_log("  ", chrom, ": ", length(starts), " windows scanned")
}

if (!length(windows)) {
  hl_stop(
    "no window reached the minimum of ", MIN_SITES, " sites",
    fix = paste(
      "lower ancestry.min_sites_per_window, or widen ancestry.window_size;",
      "RNA-derived variants are sparse and clustered in expressed regions"
    )
  )
}

win <- do.call(rbind, windows)
gz <- gzfile(as.character(O$windows), "w")
utils::write.table(win, gz, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)
hl_log("wrote ", nrow(win), " windows passing the site minimum")


# --- summary -----------------------------------------------------------------

hl_section("summary")

metric_col <- switch(METRIC, fst = "fst", delta_af = "mean_delta_af", "fst")

# Fst is UNDEFINED, not zero, for a pair with no polymorphism: Hudson's
# denominator p1(1-p2) + p2(1-p1) vanishes when both cells are fixed for the same
# allele. That is the normal state of an isogenic pair, so the summary must handle
# an all-NA metric rather than treating it as an error, and must not report -Inf
# from max() on empty input.
safe_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
safe_round <- function(x, k) if (is.na(x)) NA_real_ else round(x, k)

# Counts of DISTINCT sites must come from the per-variant table, never from the
# windows: windows overlap by design (a 1 Mb window stepping 250 kb covers each
# position four times), so summing a per-window count multiplies every site by its
# overlap factor. The inflated figure would then be compared against an absolute
# threshold downstream, making that threshold meaningless.
fixed_per_pair <- tapply(pv$fixed_difference, pv$pair, sum, na.rm = TRUE)
usable_per_pair <- tapply(pv$usable, pv$pair, sum, na.rm = TRUE)

summary_tab <- do.call(rbind, lapply(split(win, win$pair), function(d) {
  v <- d[[metric_col]]
  # The outlier window is what a reader wants first: a passenger block is a
  # localised excursion, not a shift in the genome-wide average. With no defined
  # metric anywhere, fall back to the window carrying the most fixed differences,
  # which remains meaningful when Fst does not.
  idx <- if (all(is.na(v))) which.max(d$n_fixed) else which.max(v)
  if (!length(idx) || is.na(idx)) idx <- 1L
  top <- d[idx, , drop = FALSE]

  data.frame(
    pair = d$pair[1],
    cell_a = d$cell_a[1],
    cell_b = d$cell_b[1],
    n_windows = nrow(d),
    median_fst = safe_round(stats::median(d$fst, na.rm = TRUE), 5),
    mean_fst = safe_round(mean(d$fst, na.rm = TRUE), 5),
    max_fst = safe_round(safe_max(d$fst), 5),
    n_windows_fst_defined = sum(!is.na(d$fst)),
    # distinct sites, from the per-variant table
    total_fixed_differences = as.integer(fixed_per_pair[[d$pair[1]]]),
    n_usable_variants = as.integer(usable_per_pair[[d$pair[1]]]),
    frac_fixed_genomewide = round(
      fixed_per_pair[[d$pair[1]]] / max(usable_per_pair[[d$pair[1]]], 1), 6
    ),
    top_window = paste0(top$chrom, ":",
                        format(top$start, scientific = FALSE), "-",
                        format(top$end, scientific = FALSE)),
    top_window_fst = safe_round(top$fst, 5),
    top_window_n_fixed = top$n_fixed,
    stringsAsFactors = FALSE
  )
}))
# Rank by fixed differences when Fst is undefined for some pairs, so the ordering
# is total rather than dependent on NA placement.
summary_tab <- summary_tab[order(-summary_tab$total_fixed_differences,
                                 -ifelse(is.na(summary_tab$max_fst), -1,
                                         summary_tab$max_fst)), , drop = FALSE]

hl_write(summary_tab, as.character(O$summary),
         params = list(window_size = WINDOW, window_step = STEP,
                       min_sites_per_window = MIN_SITES, metric = METRIC,
                       estimator = "Hudson, ratio of averages"))
print(summary_tab, row.names = FALSE)

hl_log("module 04b complete")
