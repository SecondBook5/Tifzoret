# =============================================================================
# Module 07c — haplotype-level association
# =============================================================================
# Tests expression against an inherited BLOCK rather than a single variant. At
# small n this is the only association test with real power: one test replaces the
# hundreds of perfectly correlated SNP tests inside the block, and a block is the
# unit that was actually inherited.
#
# THE TRAP THIS MODULE MUST NOT FALL INTO, stated plainly because it is easy to
# miss and produces a result that looks excellent.
#
# Module 04 defines a block by FIXED DIFFERENCES BETWEEN DESIGN CELLS. So within
# each cell, every animal carries the same block haplotype - which means block
# dosage is, by construction, a relabelling of cell membership. Regressing
# expression on it therefore reproduces the between-cell expression difference and
# reports it as a haplotype association. Every gene that differs between the cells
# comes out significant, the effect sizes are large, and the result is entirely
# circular: the block was DEFINED by the cell split being tested.
#
# The gate is the same one module 03 applies to variants, lifted to blocks: a block
# is testable only if its haplotype dosage VARIES WITHIN at least one design cell.
# Then genotype is not a proxy for cell, and the association is about the
# haplotype. Blocks fixed within every cell are reported as untestable, with the
# reason - and the right analysis for them is not association at all but the
# localisation question module 11 asks: are the genes that differ between cells
# concentrated inside the blocks? That is descriptive, and not circular, because it
# conditions on the cell difference instead of rediscovering it.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("haplotype-level association")

FDR <- as.numeric(P$fdr)
ENABLED <- isTRUE(P$haplotype_level)
MIN_CLASS_N <- as.integer(P$min_class_n %||% 2L)
interaction_col <- if (is.null(P$interaction)) NA_character_ else as.character(P$interaction)

bundle <- readRDS(as.character(I$bundle))

refuse <- function(reason) {
  out <- data.frame(status = "not run", reason = reason, stringsAsFactors = FALSE)
  hl_write(out, as.character(O$genes))
  hl_write(out, as.character(O$programs))
  hl_log("NOT RUN: ", reason)
}

if (!ENABLED) {
  refuse("qtl.haplotype_level is false")
  quit(save = "no", status = 0)
}
if (!isTRUE(bundle$feasible)) {
  refuse(bundle$reason %||% "the QTL input bundle reported infeasible")
  quit(save = "no", status = 0)
}

blocks <- utils::read.delim(as.character(I$blocks), stringsAsFactors = FALSE)
if (!nrow(blocks) || !"chrom" %in% colnames(blocks)) {
  refuse(paste("module 04 called no haplotype blocks, so there is no block to",
               "test. This is the expected result for a cohort with no background",
               "divergence."))
  quit(save = "no", status = 0)
}

D <- bundle$dosage
E <- bundle$expression
gene_info <- bundle$gene_info
vi <- bundle$variant_info
covariates <- bundle$covariates
meta <- bundle$samples
n <- bundle$n_samples
cells <- meta$cell

hl_log(nrow(blocks), " block(s), ", n, " samples, ", nrow(E), " genes")

# --- block haplotype dosage ---------------------------------------------------
# A block's dosage per sample is the MODAL genotype over the variants inside it,
# not their mean.
#
# The mean is unusable here, and the reason is subtle enough to be worth stating:
# coverage is patchy, so each animal has a different subset of the block's variants
# called. A mean over that subset therefore differs slightly between animals even
# when they carry the identical haplotype - and a gate testing "does dosage vary
# within a cell" then answers yes to missing-data noise. That defeats the whole
# purpose of the gate through a back door, and it produces exactly the circular
# result the gate exists to prevent: block dosage reverts to being a relabelling of
# cell membership, and every between-cell expression difference comes back
# significant.
#
# A haplotype is a discrete inherited state, so the modal called genotype is both
# the right summary and robust to which subset was observed.

vi$pos <- as.integer(vi$pos)
block_dosage <- matrix(NA_real_, nrow(blocks), n,
                       dimnames = list(NULL, colnames(D)))
block_n_variants <- integer(nrow(blocks))

modal_dosage <- function(v) {
  v <- v[!is.na(v)]
  if (!length(v)) return(NA_real_)
  tab <- table(v)
  # An ambiguous mode means the animal genuinely carries a mixture across the
  # block - a recombinant - which cannot be summarised by one state.
  if (sum(tab == max(tab)) > 1L) return(NA_real_)
  as.numeric(names(tab)[which.max(tab)])
}

for (b in seq_len(nrow(blocks))) {
  sel <- which(vi$chrom == blocks$chrom[b] &
                 vi$pos >= blocks$start[b] & vi$pos <= blocks$end[b])
  block_n_variants[b] <- length(sel)
  if (!length(sel)) next
  block_dosage[b, ] <- apply(D[sel, , drop = FALSE], 2, modal_dosage)
}

block_id <- paste0(blocks$chrom, ":", blocks$start, "-", blocks$end,
                   " [", blocks$pair, "]")
rownames(block_dosage) <- block_id

hl_log("blocks with at least one eligible variant: ",
       sum(block_n_variants > 0), " of ", nrow(blocks))

# --- the gate: does the block vary WITHIN a cell? -----------------------------

hl_section("block testability")

testable <- logical(nrow(blocks))
reasons <- character(nrow(blocks))

for (b in seq_len(nrow(blocks))) {
  if (block_n_variants[b] == 0L) {
    reasons[b] <- "no eligible variant inside the block"
    next
  }
  d <- block_dosage[b, ]
  if (all(is.na(d))) {
    reasons[b] <- "block dosage is missing in every sample"
    next
  }
  # Real segregation within a cell means at least two distinct modal haplotypes,
  # EACH carried by at least min_class_n animals. Requiring both classes to be
  # populated is what separates genuine within-cell segregation from one unusual
  # animal, whose single observation would determine the slope.
  splits <- tapply(d, cells, function(v) {
    v <- v[!is.na(v)]
    if (length(v) < 2L * MIN_CLASS_N) return(0L)
    sum(table(v) >= MIN_CLASS_N)
  })
  testable[b] <- any(unlist(splits) >= 2L, na.rm = TRUE)
  split_detail <- paste(
    vapply(names(splits), function(cl) {
      v <- d[cells == cl]; v <- v[!is.na(v)]
      if (!length(v)) return(paste0(cl, "=none"))
      paste0(cl, "=", paste(paste0(names(table(v)), "x", as.integer(table(v))),
                            collapse = "/"))
    }, character(1)),
    collapse = "  ")
  reasons[b] <- if (testable[b]) {
    paste0("segregates within a cell (", split_detail, ")")
  } else {
    paste0("no cell contains two modal haplotypes with at least ", MIN_CLASS_N,
           " animals each (", split_detail, "), so block dosage is a relabelling ",
           "of cell membership; an association test would reproduce the ",
           "between-cell difference that defined the block")
  }
}

gate <- data.frame(
  block = block_id, pair = blocks$pair, chrom = blocks$chrom,
  start = blocks$start, end = blocks$end,
  n_eligible_variants = block_n_variants,
  testable = testable, reason = reasons, stringsAsFactors = FALSE
)
for (i in seq_len(nrow(gate))) {
  hl_log("  ", ifelse(gate$testable[i], "TESTABLE   ", "not testable "),
         gate$block[i], " - ", gate$reason[i])
}

if (!any(testable)) {
  refuse(paste0(
    "no block varies within any design cell. Every called block is fixed within ",
    "each cell, so its dosage is a relabelling of cell membership and an ",
    "association test would rediscover the between-cell difference that defined ",
    "the block. The non-circular question for these blocks is localisation - ",
    "whether genes differing between cells are concentrated inside them - which ",
    "module 11 answers. Block testability is tabulated in the params sidecar."
  ))
  hl_write(gate, paste0(as.character(O$genes), ".block_testability.tsv"))
  quit(save = "no", status = 0)
}

# --- association --------------------------------------------------------------

z <- NULL
if (!is.na(interaction_col) && nzchar(interaction_col) &&
      interaction_col %in% colnames(meta)) {
  zz <- factor(meta[[interaction_col]])
  if (length(levels(zz)) >= 2L) z <- zz
}

evidence <- "candidate"

test_matrix <- function(Y, label) {
  rows <- list()
  for (b in which(testable)) {
    g <- block_dosage[b, ]
    for (i in seq_len(nrow(Y))) {
      y <- Y[i, ]
      if (all(is.na(y)) || stats::sd(y, na.rm = TRUE) == 0) next
      fit <- hl_assoc(g, y, covariates = covariates, min_class_n = MIN_CLASS_N)
      if (is.na(fit$p_value)) next
      row <- data.frame(
        block = block_id[b], pair = blocks$pair[b], chrom = blocks$chrom[b],
        block_start = blocks$start[b], block_end = blocks$end[b],
        n_block_variants = block_n_variants[b],
        feature = rownames(Y)[i], n = fit$n, beta = fit$beta, se = fit$se,
        statistic = fit$statistic, p_value = fit$p_value,
        stringsAsFactors = FALSE
      )
      if (!is.null(z)) {
        rf <- hl_assoc(g, y, covariates = covariates, interaction = z,
                       min_class_n = MIN_CLASS_N)
        row$interaction_beta <- rf$beta
        row$interaction_p <- rf$p_value
      }
      rows[[length(rows) + 1L]] <- row
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  # Correct within each block: the blocks are few and independent, and the
  # multiplicity that matters is over features within a block.
  out$q_value <- NA_real_
  for (b in unique(out$block)) {
    sel <- out$block == b
    out$q_value[sel] <- stats::p.adjust(out$p_value[sel], "BH")
  }
  if (!is.null(z)) {
    out$interaction_q <- NA_real_
    for (b in unique(out$block)) {
      sel <- out$block == b
      out$interaction_q[sel] <- stats::p.adjust(out$interaction_p[sel], "BH")
    }
  }
  out$evidence_class <- evidence
  out <- out[order(out$p_value), , drop = FALSE]
  hl_log(label, ": ", nrow(out), " tests, ",
         sum(out$q_value < FDR, na.rm = TRUE), " at q < ", FDR)
  out
}

# Genes outside the block are the informative direction: a gene INSIDE a block is
# expected to associate with it through cis mechanisms including reference-mapping
# effects, so the two are labelled and can be separated by the reader.
gene_rows <- test_matrix(E, "genes")
if (!is.null(gene_rows)) {
  gi_idx <- match(gene_rows$feature, gene_info$gene)
  gene_rows$symbol <- gene_info$symbol[gi_idx]
  gene_rows$gene_chrom <- gene_info$chrom[gi_idx]
  gene_rows$gene_start <- gene_info$start[gi_idx]
  gene_rows$in_block <- !is.na(gi_idx) &
    gene_rows$gene_chrom == gene_rows$chrom &
    gene_rows$gene_start >= gene_rows$block_start &
    gene_rows$gene_start <= gene_rows$block_end
  hl_write(gene_rows, as.character(O$genes),
           params = list(fdr = FDR, evidence_class = evidence,
                         correction = "BH within block",
                         note = "in_block associations may be cis or mapping artefacts"))
  hl_log("of the significant gene associations, ",
         sum(gene_rows$in_block & gene_rows$q_value < FDR, na.rm = TRUE),
         " lie inside their block and ",
         sum(!gene_rows$in_block & gene_rows$q_value < FDR, na.rm = TRUE),
         " outside it")
} else {
  refuse("no gene association was estimable on the testable blocks")
}

hl_write(gate, paste0(as.character(O$genes), ".block_testability.tsv"))

# --- program scores -----------------------------------------------------------

prog_path <- if (length(I$programs)) as.character(I$programs)[1] else NA_character_
if (!is.na(prog_path) && nzchar(prog_path) && file.exists(prog_path)) {
  pr <- utils::read.delim(prog_path, stringsAsFactors = FALSE, check.names = FALSE)
  id_col <- colnames(pr)[1]
  Pm <- as.matrix(pr[, setdiff(colnames(pr), id_col), drop = FALSE])
  rownames(Pm) <- as.character(pr[[id_col]])
  shared <- intersect(colnames(Pm), colnames(block_dosage))
  if (length(shared) < 4L) {
    hl_write(data.frame(status = "not run",
                        reason = paste("program-score columns do not match sample",
                                       "names; only", length(shared), "in common"),
                        stringsAsFactors = FALSE),
             as.character(O$programs))
  } else {
    Pm <- Pm[, shared, drop = FALSE]
    saved <- block_dosage
    block_dosage <- block_dosage[, shared, drop = FALSE]
    cells_saved <- cells
    covariates_saved <- covariates
    if (!is.null(covariates)) covariates <- covariates[shared, , drop = FALSE]
    prog_rows <- test_matrix(Pm, "programs")
    block_dosage <- saved; cells <- cells_saved; covariates <- covariates_saved
    if (!is.null(prog_rows)) {
      hl_write(prog_rows, as.character(O$programs),
               params = list(fdr = FDR, evidence_class = evidence))
    } else {
      hl_write(data.frame(status = "not run",
                          reason = "no program association was estimable",
                          stringsAsFactors = FALSE),
               as.character(O$programs))
    }
  }
} else {
  hl_write(data.frame(status = "not run",
                      reason = "no program scores configured (set qtl.program_scores)",
                      stringsAsFactors = FALSE),
           as.character(O$programs))
  hl_log("no program scores configured")
}

hl_log("module 07c complete")
