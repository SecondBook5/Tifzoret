# =============================================================================
# Module 06b — test allelic imbalance
# =============================================================================
# WHY A BETA-BINOMIAL AND NOT A BINOMIAL. Read counts at a heterozygous site are not
# binomial. Technical variation in capture and amplification, plus real biological
# variation between animals, make the variance substantially exceed binomial
# expectation. A binomial test at realistic depth therefore returns vanishingly
# small p-values for imbalance of no consequence: at 200 reads it calls 0.55 against
# 0.5 at p < 0.05, which is well inside the noise of the assay. The beta-binomial
# estimates that extra dispersion from the data and tests against it, so the null is
# the one the data actually follow.
#
# The overdispersion is estimated once, from all retained sites, by matching the
# observed variance of the reference fraction to the beta-binomial expectation. That
# is a moment estimator rather than a likelihood fit: it is robust, needs no
# optimiser, and its assumptions are visible.
#
# TWO LEVELS ARE REPORTED. A single site can be imbalanced by a local artefact -
# one mismapped paralogue, one edited base. Consistent imbalance across several sites
# in the same gene is far harder to explain that way, so gene-level results combine
# sites and are the level at which a claim should be made.
#
# WHAT NO TEST HERE CAN FIX. These counts are NOT corrected for reference-mapping
# bias, in any configuration. They are read from the joint call set, which module 02
# derives from first-pass alignments; a WASP pass, when one runs, is not consulted.
# Bias therefore inflates the reference fraction at every site and no downstream
# statistic can distinguish that from real imbalance. The caveat travels in the output
# rather than being left to the reader to remember.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))
I <- snakemake@input; O <- snakemake@output; P <- snakemake@params

hl_section("allelic imbalance")

TEST <- as.character(P$test)
FDR <- as.numeric(P$fdr)
MIN_SITES <- as.integer(P$min_sites_per_gene)

refuse <- function(reason) {
  out <- data.frame(status = "not run", reason = reason, stringsAsFactors = FALSE)
  gz <- gzfile(as.character(O$sites), "w")
  utils::write.table(out, gz, sep = "\t", quote = FALSE, row.names = FALSE)
  close(gz)
  hl_write(out, as.character(O$genes))
  hl_write(out, as.character(O$summary))
  hl_log("NOT RUN: ", reason)
}

ac <- utils::read.delim(gzfile(as.character(I$counts)), stringsAsFactors = FALSE)
if (!"ref_count" %in% colnames(ac)) {
  refuse(if ("reason" %in% colnames(ac)) ac$reason[1] else "no allele counts upstream")
  quit(save = "no", status = 0)
}
hl_log(nrow(ac), " heterozygous genotypes across ",
       length(unique(paste(ac$chrom, ac$pos))), " sites")

# UNCONDITIONAL, because there is currently no configuration under which it is false.
# Allele counts are read from the joint call set, which module 02 derives from
# first-pass alignments; the WASP pass-filter tag was never applied. Module 06 now recounts
# from the WASP-filtered BAMs, so the caveat is conditional again -- and conditional on the
# COUNTS, per row, not on whether a directory of WASP BAMs exists. That earlier version read a
# flag set from the directory's mere presence and announced a correction that had not happened;
# the hard stop that replaced it would now abort a correctly corrected run.
#
# Partial correction is reported as partial. A site with no read surviving the allele swap
# keeps its FORMAT/AD depth, so a run can legitimately be corrected at most sites and not all,
# and rounding that up to "corrected" would be the original defect in a quieter form.
frac_corrected <- if ("wasp_corrected" %in% colnames(ac)) {
  mean(as.logical(ac$wasp_corrected) %in% TRUE)
} else {
  0
}
bias_caveat <- if (frac_corrected >= 0.999) {
  paste("counts are WASP-corrected: each was recounted from reads whose allele-swapped mate",
        "realigned to the same position, so reference-mapping bias is removed at source")
} else if (frac_corrected > 0) {
  sprintf(paste("counts are PARTIALLY WASP-corrected (%.1f%% of site-sample pairs); the",
                "remainder had no surviving read over the site and keep their uncorrected",
                "depths, where reference-mapping bias inflates the reference fraction"),
          100 * frac_corrected)
} else {
  paste("counts are NOT WASP-corrected: reference-mapping bias inflates the reference",
        "fraction at every site and cannot be separated from real imbalance by any",
        "downstream test")
}
hl_log(bias_caveat)

# --- overdispersion -----------------------------------------------------------
# Moment estimator: for a beta-binomial with mean p and dispersion rho,
#   Var(fraction) = p(1-p)/n * (1 + (n-1) rho)
# Solving for rho using the observed variance of the reference fraction, pooled over
# sites, gives a single cohort-level estimate.

p_bar <- mean(ac$ref_fraction)
n_bar <- mean(ac$total)
obs_var <- stats::var(ac$ref_fraction)
binom_var <- p_bar * (1 - p_bar) / n_bar
rho <- if (n_bar > 1 && binom_var > 0) {
  max(0, (obs_var / binom_var - 1) / (n_bar - 1))
} else {
  0
}
hl_log("mean reference fraction ", round(p_bar, 4), ", mean depth ", round(n_bar, 1))
hl_log("observed variance ", signif(obs_var, 4), " vs binomial ", signif(binom_var, 4),
       " -> overdispersion rho = ", signif(rho, 4))
if (rho > 0) {
  hl_log("variance is ", round(obs_var / binom_var, 2),
         "x binomial: a binomial test would be anticonservative by roughly that factor")
}

#' Two-sided beta-binomial test of imbalance against a null fraction
#'
#' The effective sample size n / (1 + (n-1) rho) is the depth a binomial test would
#' need to have the same variance, so the test is a binomial test at that reduced
#' depth. This keeps the correction interpretable rather than hiding it inside a
#' likelihood.
bb_test <- function(ref, total, null_p = 0.5, rho = 0) {
  n_eff <- total / (1 + (total - 1) * rho)
  n_eff <- pmax(n_eff, 2)
  ref_eff <- round(n_eff * ref / total)
  stats::pbinom(pmin(ref_eff, n_eff - ref_eff), size = round(n_eff), prob = null_p) * 2
}

if (TEST == "binomial") {
  hl_log("WARNING: ase.test is 'binomial'. Read counts are overdispersed relative ",
         "to binomial, so this will be anticonservative.")
  ac$p_value <- pmin(1, 2 * stats::pbinom(
    pmin(ac$ref_count, ac$alt_count), ac$total, 0.5))
} else {
  ac$p_value <- pmin(1, bb_test(ac$ref_count, ac$total, 0.5, rho))
}
ac$q_value <- stats::p.adjust(ac$p_value, "BH")
ac$imbalanced <- ac$q_value < FDR
ac$effect <- ac$ref_fraction - 0.5
ac$bias_caveat <- bias_caveat

hl_log(sum(ac$imbalanced), " of ", nrow(ac), " genotype-sites imbalanced at q < ", FDR)

gz <- gzfile(as.character(O$sites), "w")
utils::write.table(ac[order(ac$p_value), , drop = FALSE], gz,
                   sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)

# --- gene level ---------------------------------------------------------------

con <- if (grepl("\\.gz$", as.character(I$gtf))) gzfile(I$gtf, "r") else file(I$gtf, "r")
chunks <- list()
repeat {
  ln <- readLines(con, n = 500000L)
  if (!length(ln)) break
  ln <- ln[!startsWith(ln, "#")]
  if (!length(ln)) next
  f3 <- sub("^[^\t]*\t[^\t]*\t([^\t]*)\t.*$", "\\1", ln)
  h <- ln[f3 == "gene"]
  if (length(h)) chunks[[length(chunks) + 1L]] <- h
}
close(con)
pieces <- strsplit(unlist(chunks, use.names = FALSE), "\t", fixed = TRUE)
gf <- data.frame(
  chrom = vapply(pieces, `[`, character(1), 1L),
  start = as.integer(vapply(pieces, `[`, character(1), 4L)),
  end = as.integer(vapply(pieces, `[`, character(1), 5L)),
  attr = vapply(pieces, `[`, character(1), 9L),
  stringsAsFactors = FALSE
)
if (as.character(P$style) == "ucsc") {
  bare <- gf$chrom %in% c(as.character(1:99), "X", "Y")
  gf$chrom[bare] <- paste0("chr", gf$chrom[bare])
  gf$chrom[gf$chrom %in% c("MT", "M")] <- as.character(P$mito)
}
rx <- regexpr('gene_name "[^"]*"', gf$attr)
gf$gene <- NA_character_
hit <- rx > 0L
gf$gene[hit] <- sub('^gene_name "(.*)"$', "\\1", regmatches(gf$attr, rx))
gf <- gf[!is.na(gf$gene), , drop = FALSE]

ac$gene <- NA_character_
for (ch in unique(ac$chrom)) {
  g <- gf[gf$chrom == ch, , drop = FALSE]
  if (!nrow(g)) next
  sel <- which(ac$chrom == ch)
  for (k in seq_len(nrow(g))) {
    inside <- sel[ac$pos[sel] >= g$start[k] & ac$pos[sel] <= g$end[k] &
                    is.na(ac$gene[sel])]
    if (length(inside)) ac$gene[inside] <- g$gene[k]
  }
}
hl_log(sum(!is.na(ac$gene)), " genotype-sites assigned to a gene")

with_gene <- ac[!is.na(ac$gene), , drop = FALSE]
if (nrow(with_gene)) {
  genes <- do.call(rbind, lapply(split(with_gene, with_gene$gene), function(d) {
    # Pooling counts across sites and animals, then testing once, is the right
    # combination here: it weights by depth, which is what the evidence is.
    ref <- sum(d$ref_count); tot <- sum(d$total)
    data.frame(
      gene = d$gene[1], chrom = d$chrom[1],
      n_sites = length(unique(d$pos)), n_samples = length(unique(d$sample)),
      ref_count = ref, total = tot,
      ref_fraction = round(ref / tot, 5),
      effect = round(ref / tot - 0.5, 5),
      p_value = if (TEST == "binomial") {
        min(1, 2 * stats::pbinom(min(ref, tot - ref), tot, 0.5))
      } else {
        min(1, bb_test(ref, tot, 0.5, rho))
      },
      stringsAsFactors = FALSE
    )
  }))
  genes <- genes[genes$n_sites >= MIN_SITES, , drop = FALSE]
  genes$q_value <- stats::p.adjust(genes$p_value, "BH")
  genes$imbalanced <- genes$q_value < FDR
  genes$bias_caveat <- bias_caveat
  genes <- genes[order(genes$p_value), , drop = FALSE]
  hl_write(genes, as.character(O$genes),
           params = list(test = TEST, overdispersion_rho = signif(rho, 5),
                         fdr = FDR,
                         fraction_wasp_corrected = round(frac_corrected, 4)))
  hl_log(sum(genes$imbalanced), " of ", nrow(genes), " genes imbalanced at q < ", FDR)
  if (any(genes$imbalanced)) {
    print(utils::head(genes[genes$imbalanced,
                            c("gene", "n_sites", "ref_fraction", "q_value")], 15),
          row.names = FALSE)
  }
} else {
  hl_write(data.frame(status = "not run",
                      reason = "no heterozygous site fell inside an annotated gene",
                      stringsAsFactors = FALSE), as.character(O$genes))
  genes <- NULL
}

summary_tab <- data.frame(
  metric = c("genotype_sites", "distinct_sites", "samples", "test",
             "overdispersion_rho", "variance_vs_binomial",
             "mean_reference_fraction", "sites_imbalanced",
             "genes_tested", "genes_imbalanced", "fraction_wasp_corrected"),
  value = c(nrow(ac), length(unique(paste(ac$chrom, ac$pos))),
            length(unique(ac$sample)), TEST, signif(rho, 5),
            round(obs_var / max(binom_var, .Machine$double.eps), 3),
            round(p_bar, 5), sum(ac$imbalanced),
            if (is.null(genes)) 0L else nrow(genes),
            if (is.null(genes)) 0L else sum(genes$imbalanced),
            round(frac_corrected, 4)),
  stringsAsFactors = FALSE
)
hl_write(summary_tab, as.character(O$summary),
         params = list(bias_caveat = bias_caveat))
print(summary_tab, row.names = FALSE)
hl_log("module 06b complete")
