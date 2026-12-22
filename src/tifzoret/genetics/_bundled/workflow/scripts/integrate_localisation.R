# =============================================================================
# Module 11a — do between-cell expression differences concentrate inside blocks?
# =============================================================================
# Two steps. First, per gene, the expression difference between the two cells of
# each affected contrast. Second, whether the largest of those differences fall
# inside the haplotype blocks more often than blocks of the same shape placed
# elsewhere would achieve.
#
# THE ROTATION NULL, and why the obvious alternative is wrong. Genes inside a block
# are physically adjacent, hence co-expressed and co-regulated far beyond chance.
# A Fisher or hypergeometric test treats them as independent draws and is therefore
# badly anticonservative: it will report enrichment for a block placed at almost
# any locus, because SOME neighbourhood of correlated genes will always be
# differentially expressed together. Rotating the block set to random genomic
# offsets preserves the number of blocks, their sizes, and the fact that they
# sample clustered gene density - so the comparison becomes "these blocks versus
# equally shaped blocks elsewhere", which is the counterfactual the claim needs.
#
# THE EFFECT IS COMPUTED HERE RATHER THAN IMPORTED, deliberately and with a
# limitation. A linear model on variance-stabilised expression is adequate for
# ranking genes by between-cell difference, which is all the localisation question
# requires. It is NOT a substitute for a count-based differential-expression
# analysis with proper dispersion modelling, and the output says so: these effects
# are for localisation, not for reporting as differential expression.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("block localisation")

N_ROT <- as.integer(P$n_rotations)
TOP_FRAC <- as.numeric(P$top_fraction)
SEED <- as.integer(P$seed)
set.seed(SEED)

refuse <- function(reason) {
  out <- data.frame(status = "not run", reason = reason, stringsAsFactors = FALSE)
  hl_write(out, as.character(O$localisation))
  for (path in c(O$gene_effects, O$null)) {
    gz <- gzfile(as.character(path), "w")
    utils::write.table(out, gz, sep = "\t", quote = FALSE, row.names = FALSE)
    close(gz)
  }
  hl_log("NOT RUN: ", reason)
}

blocks <- utils::read.delim(as.character(I$blocks), stringsAsFactors = FALSE)
if (!nrow(blocks) || !"chrom" %in% colnames(blocks)) {
  refuse(paste("module 04 called no haplotype blocks, so there is no localisation",
               "question to ask. This is the expected result for a cohort with no",
               "background divergence."))
  quit(save = "no", status = 0)
}

bundle <- readRDS(as.character(I$bundle))
if (!isTRUE(bundle$feasible)) {
  refuse(paste0("the QTL input bundle is not usable, so expression is unavailable: ",
                bundle$reason %||% "no reason recorded"))
  quit(save = "no", status = 0)
}

E <- bundle$expression
gene_info <- bundle$gene_info
meta <- bundle$samples
cells <- meta$cell
hl_log(nrow(E), " genes, ", ncol(E), " samples, ", nrow(blocks), " blocks")

fai <- utils::read.table(as.character(I$fai), header = FALSE,
                         stringsAsFactors = FALSE)[, 1:2]
colnames(fai) <- c("chrom", "length")
contig_length <- stats::setNames(as.numeric(fai$length), fai$chrom)

# --- between-cell gene effects ------------------------------------------------

hl_section("between-cell expression effects")

# PAIRS COME FROM THE DESIGN, NOT FROM THE BLOCKS TABLE. `unique(blocks$pair)` enumerates only
# the contrasts that HAVE a divergent block -- which is to say, only the confounded ones. A
# contrast with no called block never entered, so the engine computed gene-level effects for
# exactly the comparisons it declares uninterpretable and produced nothing at all for the one
# it declares safe. On this cohort that meant four confounded cross-colony pairs were tested
# and `dLEC_baseline vs dLEC_tdln` -- 44 fixed differences, zero presence/absence intervals,
# the only usable contrast in the design -- was silently skipped.
#
# That is backwards for a confounder-first engine: the point of ranking contrasts by safety is
# to steer the reader to the usable one, and it had no results to steer them to. Every pair of
# design cells with enough samples is tested now. Localisation still requires blocks and is
# skipped per-pair when there are none, which is the honest outcome for a clean contrast --
# there is nothing to localise into.
all_cells <- sort(unique(cells[!is.na(cells)]))
pairs <- if (length(all_cells) >= 2L) {
  apply(utils::combn(all_cells, 2L), 2L, function(x) paste(x, collapse = "__"))
} else {
  character(0)
}
with_blocks <- intersect(pairs, unique(blocks$pair))
hl_log(length(pairs), " design-cell pair(s) to test: ", paste(pairs, collapse = ", "))
hl_log(length(with_blocks), " of them carry a called block")

effect_rows <- list()

for (pair in pairs) {
  parts <- strsplit(pair, "__", fixed = TRUE)[[1]]
  if (length(parts) != 2L) {
    hl_log("skipping unparseable pair label: ", pair)
    next
  }
  a <- parts[1]; b <- parts[2]
  ia <- which(cells == a); ib <- which(cells == b)
  if (length(ia) < 2L || length(ib) < 2L) {
    hl_log("skipping ", pair, ": ", length(ia), " and ", length(ib), " samples")
    next
  }

  # Welch t on variance-stabilised values: unequal variances are the rule when
  # one cell carries a divergent haplotype affecting a subset of genes.
  ya <- E[, ia, drop = FALSE]
  yb <- E[, ib, drop = FALSE]
  ma <- rowMeans(ya, na.rm = TRUE)
  mb <- rowMeans(yb, na.rm = TRUE)
  va <- apply(ya, 1, stats::var, na.rm = TRUE)
  vb <- apply(yb, 1, stats::var, na.rm = TRUE)
  na_n <- rowSums(!is.na(ya)); nb_n <- rowSums(!is.na(yb))

  se <- sqrt(va / pmax(na_n, 1) + vb / pmax(nb_n, 1))
  tstat <- (mb - ma) / se
  df <- (va / pmax(na_n, 1) + vb / pmax(nb_n, 1))^2 /
    ((va / pmax(na_n, 1))^2 / pmax(na_n - 1, 1) +
       (vb / pmax(nb_n, 1))^2 / pmax(nb_n - 1, 1))
  pval <- 2 * stats::pt(-abs(tstat), df = pmax(df, 1))

  usable <- is.finite(tstat) & is.finite(pval) & se > 0
  effect_rows[[length(effect_rows) + 1L]] <- data.frame(
    pair = pair, cell_a = a, cell_b = b,
    gene = rownames(E), symbol = gene_info$symbol,
    chrom = gene_info$chrom, start = gene_info$start, end = gene_info$end,
    mean_a = ma, mean_b = mb, difference = mb - ma,
    abs_difference = abs(mb - ma), statistic = tstat, p_value = pval,
    usable = usable, stringsAsFactors = FALSE
  )
  hl_log("  ", pair, ": ", sum(usable), " genes with an estimable effect")
}

if (!length(effect_rows)) {
  refuse("no contrast had enough samples in both cells to estimate an effect")
  quit(save = "no", status = 0)
}

eff <- do.call(rbind, effect_rows)
eff$q_value <- NA_real_
for (pair in unique(eff$pair)) {
  sel <- eff$pair == pair & eff$usable
  eff$q_value[sel] <- stats::p.adjust(eff$p_value[sel], "BH")
}
eff$effect_source <- "linear model on variance-stabilised expression; for localisation only"

gz <- gzfile(as.character(O$gene_effects), "w")
utils::write.table(eff, gz, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)
hl_log("wrote ", nrow(eff), " gene-contrast effects")

# --- localisation, with a rotation null ---------------------------------------

hl_section("rotation test")

# Overlap, not containment of the start position, and the same rule module 04 and
# module 11b use - so every table agrees about which genes are inside a block.
# Overlap does favour long genes slightly, but the rotation null is computed under
# the identical rule, so that bias cancels rather than inflating the enrichment.
in_intervals <- function(chrom, start, end, iv) {
  hit <- rep(FALSE, length(start))
  for (k in seq_len(nrow(iv))) {
    hit <- hit | (chrom == iv$chrom[k] & end >= iv$start[k] & start <= iv$end[k])
  }
  hit
}

rotate_blocks <- function(iv, lengths) {
  # Shift each block by a random offset on its own contig, wrapping around. This
  # keeps block count and sizes exactly, and keeps each block on a contig of the
  # same length, so gene-density structure is sampled comparably.
  out <- iv
  for (k in seq_len(nrow(iv))) {
    L <- lengths[[iv$chrom[k]]]
    if (is.null(L) || is.na(L)) next
    span <- iv$end[k] - iv$start[k]
    if (span >= L) next
    offset <- sample.int(as.integer(L), 1L)
    start <- ((iv$start[k] + offset) %% max(L - span, 1)) + 1
    out$start[k] <- start
    out$end[k] <- start + span
  }
  out
}

loc_rows <- list()
null_rows <- list()

for (pair in unique(eff$pair)) {
  d <- eff[eff$pair == pair & eff$usable, , drop = FALSE]
  # Either cell ordering: the pair label is built from sorted cell names above, and the blocks
  # table records whichever order the ancestry step emitted. Matching one way silently dropped
  # localisation for any pair the two steps happened to disagree about.
  rev_pair <- paste(rev(strsplit(pair, "__", fixed = TRUE)[[1]]), collapse = "__")
  iv <- blocks[blocks$pair %in% c(pair, rev_pair), c("chrom", "start", "end"), drop = FALSE]
  if (!nrow(d) || !nrow(iv)) next

  # Genes are ranked by absolute effect; the "top" set is the tail whose
  # localisation is being tested. A rank-based definition avoids depending on a
  # significance threshold that this crude effect estimate cannot support.
  n_top <- max(1L, floor(nrow(d) * TOP_FRAC))
  top <- rank(-d$abs_difference, ties.method = "first") <= n_top

  inside <- in_intervals(d$chrom, d$start, d$end, iv)
  n_inside <- sum(inside)
  if (!n_inside) {
    hl_log("  ", pair, ": no gene falls inside a block; skipping")
    next
  }

  # A continuity-corrected ratio, because the uncorrected one is UNDEFINED exactly
  # when the result is strongest: if every top-effect gene falls inside a block the
  # background fraction is zero and the ratio is infinite. Adding half a count to
  # each numerator and one to each denominator keeps it finite and monotone, and the
  # null below is computed with the identical formula so the comparison is fair.
  enrich <- function(sel_in) {
    n_in <- sum(sel_in); n_out <- sum(!sel_in)
    if (!n_in || !n_out) return(NA_real_)
    p_in <- (sum(top[sel_in]) + 0.5) / (n_in + 1)
    p_out <- (sum(top[!sel_in]) + 0.5) / (n_out + 1)
    p_in / p_out
  }
  observed_frac <- mean(top[inside])
  background_frac <- mean(top[!inside])
  observed_ratio <- enrich(inside)

  # rotation null
  null_ratio <- rep(NA_real_, N_ROT)
  null_frac <- rep(NA_real_, N_ROT)
  for (r in seq_len(N_ROT)) {
    riv <- rotate_blocks(iv, contig_length)
    rin <- in_intervals(d$chrom, d$start, d$end, riv)
    if (!any(rin) || all(rin)) next
    null_frac[r] <- mean(top[rin])
    null_ratio[r] <- enrich(rin)
  }
  valid <- sum(!is.na(null_ratio))
  # One-sided empirical p with the standard +1 correction, so p is never zero.
  p_emp <- (sum(null_ratio >= observed_ratio, na.rm = TRUE) + 1) / (valid + 1)

  loc_rows[[length(loc_rows) + 1L]] <- data.frame(
    pair = pair,
    n_genes = nrow(d),
    n_genes_in_blocks = n_inside,
    n_blocks = nrow(iv),
    top_fraction = TOP_FRAC,
    n_top_genes = n_top,
    frac_top_inside = round(observed_frac, 5),
    frac_top_outside = round(background_frac, 5),
    enrichment_ratio = round(observed_ratio, 4),
    null_median_ratio = round(stats::median(null_ratio, na.rm = TRUE), 4),
    null_q95_ratio = round(stats::quantile(null_ratio, 0.95, na.rm = TRUE), 4),
    n_valid_rotations = valid,
    p_empirical = signif(p_emp, 4),
    interpretation = NA_character_,
    stringsAsFactors = FALSE
  )
  null_rows[[length(null_rows) + 1L]] <- data.frame(
    pair = pair, rotation = seq_len(N_ROT), ratio = null_ratio,
    frac_top_inside = null_frac, stringsAsFactors = FALSE
  )

  hl_log("  ", pair, ": ", n_inside, " genes in blocks, enrichment ",
         round(observed_ratio, 3), " vs null median ",
         round(stats::median(null_ratio, na.rm = TRUE), 3),
         ", empirical p = ", signif(p_emp, 3))
}

if (!length(loc_rows)) {
  refuse("no contrast had genes inside its blocks")
  quit(save = "no", status = 0)
}

loc <- do.call(rbind, loc_rows)
loc$interpretation <- ifelse(
  is.na(loc$enrichment_ratio) | is.na(loc$p_empirical), "not estimable",
  ifelse(loc$p_empirical < 0.05 & loc$enrichment_ratio > 1,
         paste("the largest between-cell expression differences concentrate inside",
               "the blocks more than equally shaped blocks elsewhere would achieve,",
               "so background genotype at these loci substantially explains the",
               "expression difference"),
         ifelse(loc$enrichment_ratio > 1,
                paste("nominally enriched but within the rotation null, so the",
                      "concentration is no greater than block shape and gene",
                      "density alone produce"),
                paste("no concentration inside the blocks; the expression",
                      "difference is spread across the genome and needs an",
                      "explanation other than these loci"))))

hl_write(loc, as.character(O$localisation),
         params = list(n_rotations = N_ROT, top_fraction = TOP_FRAC, seed = SEED,
                       null = "block-position rotation preserving count and size"))

gz <- gzfile(as.character(O$null), "w")
utils::write.table(do.call(rbind, null_rows), gz, sep = "\t", quote = FALSE,
                   row.names = FALSE)
close(gz)

print(loc[, c("pair", "n_genes_in_blocks", "enrichment_ratio",
              "null_median_ratio", "p_empirical")], row.names = FALSE)
for (i in seq_len(nrow(loc))) {
  hl_log(loc$pair[i], ": ", loc$interpretation[i])
}

hl_log("module 11a complete")
