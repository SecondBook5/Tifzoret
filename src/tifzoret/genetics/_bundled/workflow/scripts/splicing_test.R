# =============================================================================
# Module 08c — differential junction usage between design cells
# =============================================================================
# WHY NOT A BINOMIAL TEST ON POOLED COUNTS. Pooling a group's reads and comparing two
# binomial proportions treats every read as an independent observation, which makes the
# effective sample size the read depth rather than the number of animals. At RNA-seq
# depths that yields p-values of 1e-30 for differences well inside the spread between
# replicates of the SAME group. It is the single most common way a splicing analysis
# manufactures significance.
#
# THE MODEL. Usage within a cluster is binomial-like per animal, but between animals
# of one group it is reliably overdispersed, because biological variation in splicing
# is real. So each animal's counts are given a beta-binomial likelihood with a shared
# dispersion, and the two groups are compared by a likelihood-ratio test on the mean.
# rho is estimated ONCE across all junctions by a moment estimator on the observed
# between-animal variance,
#
#     Var(usage) = p(1-p)/n * (1 + (n-1) rho)
#
# because per-junction estimation from three animals is noise.
#
# WHY NOT SHRINK A POOLED COUNT TO AN EFFECTIVE DEPTH. That is the obvious cheap
# correction and it is wrong here: collapsing a group to one pooled count at depth
# n/(1+(n-1)rho) discards the NUMBER of animals, so three animals at depth 200 become
# one animal at depth six, and the test then fails to call a difference of 0.85 against
# 0.15. The likelihood below is a product over animals, so depth and replication both
# contribute.
#
# WHY AN EFFECT-SIZE FLOOR AS WELL AS AN FDR. A usage shift of 0.02 can be real and
# still be uninterpretable: it is within the range that library preparation and 3' bias
# produce, and no downstream claim survives it. The floor is a stated parameter rather
# than a hidden convention.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("differential junction usage")

FDR <- as.numeric(P$fdr)
MIN_DELTA <- as.numeric(P$min_delta)
MIN_PER_CELL <- as.integer(P$min_per_cell)
group_by <- as.character(P$group_by)

u <- utils::read.delim(gzfile(as.character(I$usage)), stringsAsFactors = FALSE,
                       check.names = FALSE)
refuse <- function(reason) {
  df <- data.frame(status = "not run", reason = reason, stringsAsFactors = FALSE)
  hl_write(df, as.character(O$results))
  hl_write(df, as.character(O$dispersion))
  hl_log("NOT RUN: ", reason)
}
if ("status" %in% colnames(u)) {
  refuse("no junction usage was produced upstream")
  quit(save = "no", status = 0)
}
hl_assert_cols(u, c("junction", "cluster", "testable"), "usage table")

u <- u[as.logical(u$testable), , drop = FALSE]
if (!nrow(u)) {
  refuse(paste("no cluster contained competing junctions, so no usage is defined.",
               "This is the expected result when every junction is the only one at",
               "its donor and acceptor"))
  quit(save = "no", status = 0)
}
hl_log(nrow(u), " junction(s) in testable clusters")

samples <- hl_read_samples(as.character(I$samples))
hl_assert_cols(samples, group_by, "sample sheet")
samples$cell <- apply(samples[, group_by, drop = FALSE], 1, paste, collapse = "_")

count_cols <- grep("^count_", colnames(u), value = TRUE)
total_cols <- grep("^clustertotal_", colnames(u), value = TRUE)
sample_names <- sub("^count_", "", count_cols)
if (!length(count_cols) || !identical(sample_names, sub("^clustertotal_", "", total_cols))) {
  hl_stop("count and cluster-total columns disagree",
          fix = "module 08b writes both; they must name the same samples in order")
}
cell_of <- samples$cell[match(sample_names, samples$sample)]
if (anyNA(cell_of)) {
  hl_stop("usage columns absent from the sample sheet: ",
          paste(sample_names[is.na(cell_of)], collapse = ", "))
}
cells <- sort(unique(cell_of))
hl_log("cells: ", paste(sprintf("%s(n=%d)", cells, as.integer(table(cell_of))),
                        collapse = "  "))
if (length(cells) < 2L) {
  refuse(paste("only", length(cells), "design cell; a usage contrast needs two"))
  quit(save = "no", status = 0)
}

K <- as.matrix(u[, count_cols, drop = FALSE])   # junction reads
N <- as.matrix(u[, total_cols, drop = FALSE])   # cluster reads
mode(K) <- "numeric"; mode(N) <- "numeric"
PSI <- ifelse(N > 0, K / N, NA_real_)

# --- overdispersion, pooled across junctions ----------------------------------

hl_section("overdispersion")

within_var <- c()
within_binom <- c()
within_n <- c()
for (cell in cells) {
  cols <- which(cell_of == cell)
  if (length(cols) < 2L) next
  p_hat <- rowMeans(PSI[, cols, drop = FALSE], na.rm = TRUE)
  obs <- apply(PSI[, cols, drop = FALSE], 1, stats::var, na.rm = TRUE)
  n_bar <- rowMeans(N[, cols, drop = FALSE], na.rm = TRUE)
  ok <- is.finite(obs) & is.finite(p_hat) & p_hat > 0 & p_hat < 1 & n_bar > 1
  within_var <- c(within_var, obs[ok])
  within_binom <- c(within_binom, (p_hat * (1 - p_hat) / n_bar)[ok])
  within_n <- c(within_n, n_bar[ok])
}

rho <- 0
if (length(within_var) >= 5L) {
  ratio <- sum(within_var) / sum(within_binom)
  n_bar <- mean(within_n)
  rho <- if (n_bar > 1) max(0, (ratio - 1) / (n_bar - 1)) else 0
  hl_log("observed/binomial variance ratio = ", signif(ratio, 4),
         " at mean cluster depth ", signif(n_bar, 4),
         " -> overdispersion rho = ", signif(rho, 5))
  if (rho > 0) {
    hl_log("usage is more variable between animals than binomial; the likelihood ",
           "widens each animal's count distribution accordingly")
  }
} else {
  hl_log("too few junctions with within-cell variance to estimate overdispersion; ",
         "proceeding with rho = 0, which is ANTICONSERVATIVE and recorded as such")
}

hl_write(data.frame(
  metric = c("rho", "junctions_used", "mean_cluster_depth", "estimator"),
  value = c(signif(rho, 6), length(within_var),
            if (length(within_n)) signif(mean(within_n), 4) else NA_real_,
            "moment estimator on within-cell usage variance"),
  stringsAsFactors = FALSE
), as.character(O$dispersion))

# --- test ---------------------------------------------------------------------

hl_section("tests")

#' Beta-binomial log-likelihood of per-animal counts at usage `p` and dispersion `rho`.
#'
#' Parameterised by mean and dispersion rather than by the two shape parameters,
#' because the mean is the quantity being compared and rho is estimated separately.
#' rho = 0 degenerates to the binomial, which is the correct limit rather than a
#' special case to be avoided.
bb_loglik <- function(k, n, p, rho) {
  p <- min(max(p, 1e-9), 1 - 1e-9)
  use <- n > 0
  if (!any(use)) return(NA_real_)
  k <- k[use]; n <- n[use]
  if (rho <= 0) return(sum(stats::dbinom(k, n, p, log = TRUE)))
  a <- p * (1 - rho) / rho
  b <- (1 - p) * (1 - rho) / rho
  sum(lchoose(n, k) + lbeta(k + a, n - k + b) - lbeta(a, b))
}

#' Compare two groups' junction usage by a beta-binomial likelihood-ratio test.
#'
#' WHY PER-ANIMAL COUNTS AND NOT POOLED ONES. Pooling each group's reads and then
#' shrinking the total to an effective depth throws away the number of animals: three
#' animals at depth 200 become indistinguishable from one animal at the shrunken
#' depth, and the test then refuses even a difference of 0.85 against 0.15. The
#' likelihood here is a product over ANIMALS, so read depth and the number of
#' replicates both enter, and rho accounts for animals of one group disagreeing
#' without discarding the fact that there were several of them.
#'
#' The statistic is 2*(loglik with separate usages - loglik with one shared usage),
#' compared to chi-square on one degree of freedom.
compare <- function(ka, na_, kb, nb) {
  if (!any(na_ > 0) || !any(nb > 0)) return(c(NA_real_, NA_real_))
  pa <- sum(ka) / sum(na_)
  pb <- sum(kb) / sum(nb)
  delta <- pb - pa
  if (!is.finite(delta)) return(c(NA_real_, NA_real_))

  fit_one <- function(k, n) {
    opt <- tryCatch(
      stats::optimize(function(p) -bb_loglik(k, n, p, rho), c(1e-6, 1 - 1e-6)),
      error = function(e) NULL
    )
    if (is.null(opt)) NA_real_ else -opt$objective
  }
  ll_alt <- fit_one(ka, na_) + fit_one(kb, nb)
  ll_null <- fit_one(c(ka, kb), c(na_, nb))
  if (!is.finite(ll_alt) || !is.finite(ll_null)) return(c(delta, NA_real_))

  # Numerical optimisation can leave the alternative a hair below the null when the
  # two groups are identical; the statistic is zero there, not negative.
  lrt <- max(0, 2 * (ll_alt - ll_null))
  c(delta, stats::pchisq(lrt, df = 1, lower.tail = FALSE))
}

pairs <- utils::combn(cells, 2L, simplify = FALSE)
rows <- list()
for (pr in pairs) {
  a <- pr[1]; b <- pr[2]
  ia <- which(cell_of == a); ib <- which(cell_of == b)
  # A cell with one animal gives no estimate of biological spread, so a contrast
  # involving it is refused rather than reported with a dispersion of zero.
  if (length(ia) < MIN_PER_CELL || length(ib) < MIN_PER_CELL) {
    hl_log("  ", a, " vs ", b, ": ", length(ia), " and ", length(ib),
           " samples, below min_samples_per_cell = ", MIN_PER_CELL, "; skipped")
    next
  }

  # Per-animal counts are passed through to the test; the row sums are kept only for
  # reporting the group proportion a reader will want to see.
  res <- t(vapply(
    seq_len(nrow(u)),
    function(i) compare(K[i, ia], N[i, ia], K[i, ib], N[i, ib]),
    numeric(2)
  ))
  ka <- rowSums(K[, ia, drop = FALSE], na.rm = TRUE)
  na_ <- rowSums(N[, ia, drop = FALSE], na.rm = TRUE)
  kb <- rowSums(K[, ib, drop = FALSE], na.rm = TRUE)
  nb <- rowSums(N[, ib, drop = FALSE], na.rm = TRUE)
  df <- data.frame(
    pair = paste(a, b, sep = "__"), cell_a = a, cell_b = b,
    junction = u$junction, cluster = u$cluster,
    chrom = u$chrom, start = u$start, end = u$end,
    motif = u$motif, annotated = u$annotated,
    usage_a = round(ifelse(na_ > 0, ka / na_, NA_real_), 5),
    usage_b = round(ifelse(nb > 0, kb / nb, NA_real_), 5),
    delta_usage = round(res[, 1], 5),
    reads_a = ka, cluster_reads_a = na_,
    reads_b = kb, cluster_reads_b = nb,
    p_value = res[, 2],
    stringsAsFactors = FALSE
  )
  df$q_value <- NA_real_
  ok <- is.finite(df$p_value)
  if (any(ok)) df$q_value[ok] <- stats::p.adjust(df$p_value[ok], "BH")
  df$differential <- !is.na(df$q_value) & df$q_value < FDR &
    abs(df$delta_usage) >= MIN_DELTA
  df$higher_in <- ifelse(is.na(df$delta_usage), NA_character_,
                         ifelse(df$delta_usage > 0, b, a))
  hl_log("  ", a, " vs ", b, ": ", sum(ok), " testable, ",
         sum(df$differential), " differential at FDR ", FDR,
         " and |delta usage| >= ", MIN_DELTA)
  rows[[length(rows) + 1L]] <- df
}

if (!length(rows)) {
  refuse(paste("no pair of cells had at least", MIN_PER_CELL,
               "samples in both, so no usage contrast is estimable"))
  quit(save = "no", status = 0)
}

res <- do.call(rbind, rows)
res <- res[order(res$pair, res$q_value, -abs(res$delta_usage)), , drop = FALSE]
hl_write(res, as.character(O$results),
         params = list(fdr = FDR, min_delta_psi = MIN_DELTA, rho = signif(rho, 6),
                       test = "beta-binomial likelihood-ratio test on per-animal counts",
                       caveat = paste("usage differences are not attributed to biology",
                                      "here; module 08d decides whether genetics",
                                      "already explains them")))

top <- utils::head(res[order(res$q_value), ], 5)
if (nrow(top)) {
  print(top[, c("pair", "junction", "usage_a", "usage_b", "delta_usage",
                "q_value", "differential")], row.names = FALSE)
}
hl_log("module 08c complete")
