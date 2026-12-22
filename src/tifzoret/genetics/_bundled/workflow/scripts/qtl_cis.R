# =============================================================================
# Module 07b — cis and response association
# =============================================================================
# For each gene, tests every eligible variant within a window of it, and - when a
# condition column is configured - the genotype x condition interaction.
#
# WHY MULTIPLE TESTING IS HANDLED PER GENE. The number of variants in a cis window
# varies by an order of magnitude across genes, driven by gene length, exon count
# and local expression rather than by biology. Correcting globally lets
# variant-dense genes dominate the discovery list for structural reasons: a long
# gene with 400 tested variants will produce a smaller nominal p-value than a short
# one with 4, at equal effect size. Correcting within each gene first, then across
# genes on the per-gene minimum, keeps the unit of discovery the gene.
#
# WHY THE INTERACTION IS A SEPARATE OUTPUT. A response QTL asks whether inherited
# genotype changes HOW expression responds to a condition, which is a different
# estimand from whether it shifts the baseline. They are reported separately
# because a significant interaction with no main effect is a real and interesting
# result, and averaging the two into one table would hide it.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("cis association")

WINDOW <- as.integer(P$cis_window)
FDR <- as.numeric(P$fdr)
DISCOVERY_MIN_N <- as.integer(P$discovery_min_n)
# A variant must have this many animals in each of at least two genotype
# classes. With a median MAF near 0.07 most variants are carried by one or two
# animals, and those fits are determined by single observations.
MIN_CLASS_N <- as.integer(P$min_class_n %||% 2L)
interaction_col <- if (is.null(P$interaction)) NA_character_ else as.character(P$interaction)

bundle <- readRDS(as.character(I$bundle))

write_refusal <- function(reason) {
  refusal <- data.frame(
    status = "not run", reason = reason, stringsAsFactors = FALSE
  )
  for (out in c(O$cis, O$response)) {
    gz <- gzfile(as.character(out), "w")
    utils::write.table(refusal, gz, sep = "\t", quote = FALSE, row.names = FALSE)
    close(gz)
  }
  hl_write(refusal, as.character(O$cis_top))
  hl_log("NOT RUN: ", reason)
}

if (!isTRUE(bundle$feasible)) {
  write_refusal(bundle$reason %||% "the QTL input bundle reported infeasible")
  quit(save = "no", status = 0)
}

D <- bundle$dosage
E <- bundle$expression
gene_info <- bundle$gene_info
vi <- bundle$variant_info
covariates <- bundle$covariates
meta <- bundle$samples
n <- bundle$n_samples

discovery <- n >= DISCOVERY_MIN_N
evidence <- if (discovery) "discovery" else "candidate"
hl_log(n, " samples; evidence vocabulary '", evidence, "' (discovery threshold ",
       DISCOVERY_MIN_N, ")")
hl_log(nrow(D), " eligible variants, ", nrow(E), " genes, window +/- ",
       format(WINDOW, big.mark = ","), " bp")

# Condition vector for the interaction, if configured.
z <- NULL
if (!is.na(interaction_col) && nzchar(interaction_col)) {
  if (!interaction_col %in% colnames(meta)) {
    hl_stop("qtl.interaction_term names a column absent from the sample sheet: ",
            interaction_col,
            fix = "use one of: " %||% paste(colnames(meta), collapse = ", "))
  }
  z <- factor(meta[[interaction_col]])
  if (length(levels(z)) < 2L) {
    hl_log("interaction term '", interaction_col, "' has one level; skipping response QTL")
    z <- NULL
  } else {
    hl_log("response QTL on '", interaction_col, "' with levels ",
           paste(levels(z), collapse = ", "))
  }
}

# --- association --------------------------------------------------------------

# Index variants by contig once, so each gene's window is a range lookup rather
# than a scan of the whole variant set.
vi$pos <- as.integer(vi$pos)
by_chrom <- split(seq_len(nrow(vi)), vi$chrom)
for (k in names(by_chrom)) {
  by_chrom[[k]] <- by_chrom[[k]][order(vi$pos[by_chrom[[k]]])]
}

cis_rows <- list()
resp_rows <- list()
n_tested_genes <- 0L

for (gi in seq_len(nrow(gene_info))) {
  chrom <- gene_info$chrom[gi]
  idx <- by_chrom[[chrom]]
  if (is.null(idx) || !length(idx)) next

  lo <- gene_info$start[gi] - WINDOW
  hi <- gene_info$end[gi] + WINDOW
  pos <- vi$pos[idx]
  sel <- idx[pos >= lo & pos <= hi]
  if (!length(sel)) next

  y <- E[gi, ]
  if (all(is.na(y)) || stats::sd(y, na.rm = TRUE) == 0) next
  n_tested_genes <- n_tested_genes + 1L

  for (v in sel) {
    g <- D[v, ]
    fit <- hl_assoc(g, y, covariates = covariates, min_class_n = MIN_CLASS_N)
    if (is.na(fit$p_value)) next
    cis_rows[[length(cis_rows) + 1L]] <- data.frame(
      gene = gene_info$gene[gi], symbol = gene_info$symbol[gi],
      variant = vi$variant[v], chrom = chrom, variant_pos = vi$pos[v],
      distance_bp = if (vi$pos[v] < gene_info$start[gi]) {
        vi$pos[v] - gene_info$start[gi]
      } else if (vi$pos[v] > gene_info$end[gi]) {
        vi$pos[v] - gene_info$end[gi]
      } else {
        0L
      },
      maf = vi$maf[v], n = fit$n, beta = fit$beta, se = fit$se,
      statistic = fit$statistic, p_value = fit$p_value,
      stringsAsFactors = FALSE
    )

    if (!is.null(z)) {
      rfit <- hl_assoc(g, y, covariates = covariates, interaction = z,
                       min_class_n = MIN_CLASS_N)
      if (!is.na(rfit$p_value)) {
        resp_rows[[length(resp_rows) + 1L]] <- data.frame(
          gene = gene_info$gene[gi], symbol = gene_info$symbol[gi],
          variant = vi$variant[v], chrom = chrom, variant_pos = vi$pos[v],
          term = rfit$term, n = rfit$n, beta = rfit$beta, se = rfit$se,
          statistic = rfit$statistic, p_value = rfit$p_value,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (n_tested_genes %% 2000L == 0L) {
    hl_log("  ", n_tested_genes, " genes tested")
  }
}

hl_log(n_tested_genes, " genes had at least one variant in window")

if (!length(cis_rows)) {
  write_refusal(paste(
    "no gene had an eligible variant within", format(WINDOW, big.mark = ","),
    "bp. With few segregating variants this is expected; haplotype-level testing",
    "in module 07c is the better-powered alternative."
  ))
  quit(save = "no", status = 0)
}

cis <- do.call(rbind, cis_rows)

# Per-gene correction first, then across genes on each gene's best variant.
# Written as an explicit loop rather than split/unlist: the latter returns results
# in group order, and reassembling them by index is a well-known way to silently
# permute q-values relative to their rows.
cis$q_within_gene <- NA_real_
for (g in unique(cis$gene)) {
  sel <- cis$gene == g
  cis$q_within_gene[sel] <- stats::p.adjust(cis$p_value[sel], "BH")
}

cis$evidence_class <- evidence
gz <- gzfile(as.character(O$cis), "w")
utils::write.table(cis[order(cis$p_value), , drop = FALSE], gz,
                   sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)
hl_log("wrote ", nrow(cis), " cis tests")

top <- do.call(rbind, lapply(split(cis, cis$gene), function(d) {
  d[which.min(d$p_value), , drop = FALSE]
}))
top$q_across_genes <- stats::p.adjust(top$p_value, "BH")
top <- top[order(top$p_value), , drop = FALSE]
hl_write(top, as.character(O$cis_top),
         params = list(cis_window = WINDOW, fdr = FDR,
                       evidence_class = evidence,
                       correction = "BH within gene, then BH across gene minima"))

n_sig <- sum(top$q_across_genes < FDR, na.rm = TRUE)
hl_log(n_sig, " of ", nrow(top), " genes reach q < ", FDR,
       " on their best cis variant (", evidence, ")")
if (n_sig) {
  print(utils::head(top[, c("gene", "symbol", "variant", "distance_bp", "beta",
                            "p_value", "q_across_genes")], 15), row.names = FALSE)
}

# --- response QTL -------------------------------------------------------------

if (length(resp_rows)) {
  resp <- do.call(rbind, resp_rows)
  resp$q_within_gene <- NA_real_
  for (g in unique(resp$gene)) {
    sel <- resp$gene == g
    resp$q_within_gene[sel] <- stats::p.adjust(resp$p_value[sel], "BH")
  }
  resp$evidence_class <- evidence
  gz <- gzfile(as.character(O$response), "w")
  utils::write.table(resp[order(resp$p_value), , drop = FALSE], gz,
                     sep = "\t", quote = FALSE, row.names = FALSE)
  close(gz)
  best <- resp[which.min(resp$p_value), , drop = FALSE]
  hl_log("wrote ", nrow(resp), " response tests; strongest interaction ",
         best$gene, " x ", best$variant, " p = ", signif(best$p_value, 3))
} else {
  gz <- gzfile(as.character(O$response), "w")
  utils::write.table(
    data.frame(status = "not run",
               reason = if (is.null(z)) {
                 "no interaction term configured (set qtl.interaction_term)"
               } else {
                 "no interaction model was estimable on the eligible variants"
               },
               stringsAsFactors = FALSE),
    gz, sep = "\t", quote = FALSE, row.names = FALSE)
  close(gz)
  hl_log("no response-QTL results written")
}

hl_log("module 07b complete")
