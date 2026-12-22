# =============================================================================
# Module 09 — coverage segmentation between design cells
# =============================================================================
# Segments the log2 coverage ratio between each pair of design cells and reports
# runs that are large, consistent, and positional.
#
# THE RATIO IS BETWEEN CELLS, NOT AGAINST A REFERENCE. A segment is only interesting
# here if it distinguishes the groups being compared, and taking the ratio between
# cells cancels everything shared - gene length, capture efficiency, baseline
# expression - leaving only what differs. Comparing each cell against a cohort mean
# would instead be dominated by how highly each gene is expressed.
#
# CONSISTENCY IS REQUIRED, NOT AVERAGED. A segment must show the same direction in
# EVERY animal of the cell, not merely on average. One animal with unusual expression
# can move a mean by more than a real halving does at this cohort size, and averaging
# would let that through while consistency will not.
#
# WHAT A SEGMENT MEANS IS DELIBERATELY LEFT OPEN. On RNA input, coverage confounds
# copy number with transcription, and nothing here separates them. Every row carries
# that statement. What the module does supply is the evidence that distinguishes the
# two in practice: how many genes the segment spans, and whether the direction holds
# across all of them - because coordinate transcriptional change is usually
# pathway-coherent rather than positional, while sequence loss is positional by
# construction.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))
suppressPackageStartupMessages(library(DNAcopy))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("coverage segmentation")

MIN_DEPTH <- as.numeric(P$min_depth)
ALPHA <- as.numeric(P$alpha)
MIN_INTERVALS <- as.integer(P$min_intervals)
MIN_ABS_LOG2 <- as.numeric(P$min_abs_log2)
CONSISTENCY <- as.numeric(P$consistency)
group_by <- as.character(P$group_by)
STYLE <- as.character(P$style)
MITO <- as.character(P$mito)

hl_log("DNAcopy ", as.character(packageVersion("DNAcopy")))
hl_log("segment criteria: >= ", MIN_INTERVALS, " intervals, |log2 ratio| >= ",
       MIN_ABS_LOG2, ", direction consistent in >= ", 100 * CONSISTENCY, "% of animals")

hl_assert_files(c(I$coverage, I$depth, I$samples))

samples <- hl_read_samples(I$samples)
hl_assert_cols(samples, group_by, "sample sheet")
samples$cell <- apply(samples[, group_by, drop = FALSE], 1, paste, collapse = "_")

depth <- utils::read.delim(as.character(I$depth), stringsAsFactors = FALSE)
cov <- utils::read.delim(gzfile(as.character(I$coverage)), stringsAsFactors = FALSE,
                         check.names = FALSE)
hl_assert_cols(cov, c("chrom", "start", "end"), "coverage table")
sample_cols <- setdiff(colnames(cov), c("chrom", "start", "end"))
cov$length <- cov$end - cov$start
hl_log(nrow(cov), " intervals x ", length(sample_cols), " samples")

rpm <- stats::setNames(depth$mapped_reads[match(sample_cols, depth$sample)] / 1e6,
                       sample_cols)
if (anyNA(rpm) || any(rpm <= 0)) {
  hl_stop("library depth missing or zero for some samples",
          fix = "check samtools idxstats output in the coverage rule")
}

# normalised mean per-base depth
M <- sweep(as.matrix(cov[, sample_cols, drop = FALSE]) / cov$length, 2, rpm, "/")

# Intervals with negligible coverage everywhere carry no information about ratios and
# make the log2 unstable, so they are excluded rather than pseudocounted into
# apparent signal.
usable <- rowMeans(M) >= MIN_DEPTH
hl_log(sum(usable), " intervals with mean normalised depth >= ", MIN_DEPTH)
if (sum(usable) < MIN_INTERVALS * 2L) {
  for (out in c(O$segments, O$summary, O$genes)) {
    hl_write(data.frame(status = "not run",
                        reason = paste("only", sum(usable),
                                       "intervals exceed the depth floor"),
                        stringsAsFactors = FALSE), as.character(out))
  }
  gz <- gzfile(as.character(O$intervals), "w")
  utils::write.table(data.frame(status = "not run"), gz, sep = "\t",
                     quote = FALSE, row.names = FALSE)
  close(gz)
  hl_log("NOT RUN: too few usable intervals")
  quit(save = "no", status = 0)
}
cov <- cov[usable, , drop = FALSE]
M <- M[usable, , drop = FALSE]

cell_of <- samples$cell[match(sample_cols, samples$sample)]
cells <- sort(unique(cell_of))
idx <- lapply(cells, function(c) which(cell_of == c))
names(idx) <- cells
if (length(cells) < 2L) {
  hl_stop("only one design cell; a between-cell ratio needs two",
          fix = "check design.group_by")
}

PSEUDO <- 0.01  # keeps the log finite where one cell is at zero
pairs <- utils::combn(cells, 2L, simplify = FALSE)

interval_rows <- list()
segment_rows <- list()

for (pr in pairs) {
  a <- pr[1]; b <- pr[2]
  A <- M[, idx[[a]], drop = FALSE]
  B <- M[, idx[[b]], drop = FALSE]
  ratio <- log2((rowMeans(B) + PSEUDO) / (rowMeans(A) + PSEUDO))

  # Per-animal ratios against the other cell's mean, used for the consistency
  # requirement: the direction must hold in each animal, not merely on average.
  per_b <- log2((B + PSEUDO) / (rowMeans(A) + PSEUDO))
  per_a <- log2((rowMeans(B) + PSEUDO) / (A + PSEUDO))

  interval_rows[[length(interval_rows) + 1L]] <- data.frame(
    pair = paste(a, b, sep = "__"), chrom = cov$chrom, start = cov$start,
    end = cov$end, mean_depth_a = round(rowMeans(A), 4),
    mean_depth_b = round(rowMeans(B), 4), log2_ratio = round(ratio, 4),
    stringsAsFactors = FALSE
  )

  cna <- CNA(genomdat = ratio, chrom = cov$chrom, maploc = cov$start,
             data.type = "logratio", sampleid = paste(a, b, sep = "__"))
  # Smoothing removes single-interval spikes, which on RNA coverage are usually one
  # unusually expressed gene rather than a change point.
  sm <- smooth.CNA(cna)
  seg <- segment(sm, alpha = ALPHA, verbose = 0)
  out <- seg$output
  hl_log("  ", a, " vs ", b, ": ", nrow(out), " raw segments over ",
         nrow(cov), " intervals")

  for (k in seq_len(nrow(out))) {
    sel <- cov$chrom == out$chrom[k] &
      cov$start >= out$loc.start[k] & cov$start <= out$loc.end[k]
    n_int <- sum(sel)
    if (n_int < MIN_INTERVALS) next
    mean_l2 <- mean(ratio[sel])
    if (abs(mean_l2) < MIN_ABS_LOG2) next

    # consistency: does every animal agree on the direction?
    dir_b <- colMeans(per_b[sel, , drop = FALSE])
    dir_a <- colMeans(per_a[sel, , drop = FALSE])
    want_positive <- mean_l2 > 0
    agree_b <- mean(if (want_positive) dir_b > 0 else dir_b < 0)
    agree_a <- mean(if (want_positive) dir_a > 0 else dir_a < 0)
    consistency <- min(agree_a, agree_b)
    if (consistency < CONSISTENCY) next

    segment_rows[[length(segment_rows) + 1L]] <- data.frame(
      pair = paste(a, b, sep = "__"), cell_a = a, cell_b = b,
      chrom = out$chrom[k], start = out$loc.start[k], end = out$loc.end[k],
      span_bp = out$loc.end[k] - out$loc.start[k] + 1L,
      n_intervals = n_int,
      mean_log2_ratio = round(mean_l2, 4),
      fold_change = round(2^mean_l2, 3),
      higher_in = if (want_positive) b else a,
      direction_consistency = round(consistency, 3),
      interpretation = paste(
        "coverage segment: on RNA input this is consistent with a copy-number",
        "difference OR with coordinate transcriptional change, and the data do",
        "not distinguish them. Positional extent across many genes favours",
        "sequence; pathway coherence favours regulation."
      ),
      stringsAsFactors = FALSE
    )
  }
}

gz <- gzfile(as.character(O$intervals), "w")
utils::write.table(do.call(rbind, interval_rows), gz, sep = "\t",
                   quote = FALSE, row.names = FALSE)
close(gz)

if (!length(segment_rows)) {
  empty <- data.frame(
    pair = character(), cell_a = character(), cell_b = character(),
    chrom = character(), start = integer(), end = integer(), span_bp = integer(),
    n_intervals = integer(), mean_log2_ratio = numeric(), fold_change = numeric(),
    higher_in = character(), direction_consistency = numeric(),
    interpretation = character(), stringsAsFactors = FALSE
  )
  hl_write(empty, as.character(O$segments),
           params = list(cbs_alpha = ALPHA, min_intervals = MIN_INTERVALS,
                         min_abs_log2 = MIN_ABS_LOG2))
  hl_write(do.call(rbind, lapply(pairs, function(pr) data.frame(
    pair = paste(pr[1], pr[2], sep = "__"), n_segments = 0L, total_bp = 0L,
    n_genes = 0L, stringsAsFactors = FALSE))), as.character(O$summary))
  hl_write(data.frame(pair = character(), chrom = character(), start = integer(),
                      end = integer(), higher_in = character(),
                      gene_name = character(), stringsAsFactors = FALSE),
           as.character(O$genes))
  hl_log("no segment met the criteria in any pair")
  hl_log("module 09 complete")
  quit(save = "no", status = 0)
}

seg_tab <- do.call(rbind, segment_rows)
seg_tab <- seg_tab[order(-abs(seg_tab$mean_log2_ratio)), , drop = FALSE]
hl_write(seg_tab, as.character(O$segments),
         params = list(cbs_alpha = ALPHA, min_intervals = MIN_INTERVALS,
                       min_abs_log2 = MIN_ABS_LOG2,
                       min_consistency = CONSISTENCY,
                       ratio = "between cells, not against a reference",
                       caveat = "coverage confounds copy number with transcription on RNA input"))
hl_log(nrow(seg_tab), " segment(s) passing all criteria")
print(seg_tab[, c("pair", "chrom", "start", "end", "n_intervals",
                  "mean_log2_ratio", "fold_change", "higher_in")],
      row.names = FALSE)

# --- genes in segments --------------------------------------------------------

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
if (STYLE == "ucsc") {
  bare <- gf$chrom %in% c(as.character(1:99), "X", "Y")
  gf$chrom[bare] <- paste0("chr", gf$chrom[bare])
  gf$chrom[gf$chrom %in% c("MT", "M")] <- MITO
}
rx <- regexpr('gene_name "[^"]*"', gf$attr)
gf$gene_name <- NA_character_
hit <- rx > 0L
if (any(hit)) gf$gene_name[hit] <- sub('^gene_name "(.*)"$', "\\1", regmatches(gf$attr, rx))
gf <- gf[!is.na(gf$gene_name), , drop = FALSE]

gene_rows <- list()
for (i in seq_len(nrow(seg_tab))) {
  sel <- gf$chrom == seg_tab$chrom[i] & gf$end >= seg_tab$start[i] &
    gf$start <= seg_tab$end[i]
  if (!any(sel)) next
  gene_rows[[length(gene_rows) + 1L]] <- data.frame(
    pair = seg_tab$pair[i], chrom = seg_tab$chrom[i], start = seg_tab$start[i],
    end = seg_tab$end[i], higher_in = seg_tab$higher_in[i],
    gene_name = gf$gene_name[sel], stringsAsFactors = FALSE
  )
}
genes <- if (length(gene_rows)) do.call(rbind, gene_rows) else
  data.frame(pair = character(), chrom = character(), start = integer(),
             end = integer(), higher_in = character(), gene_name = character(),
             stringsAsFactors = FALSE)
hl_write(genes, as.character(O$genes))

summary_tab <- do.call(rbind, lapply(pairs, function(pr) {
  key <- paste(pr[1], pr[2], sep = "__")
  d <- seg_tab[seg_tab$pair == key, , drop = FALSE]
  g <- genes[genes$pair == key, , drop = FALSE]
  data.frame(
    pair = key, n_segments = nrow(d), total_bp = sum(d$span_bp),
    n_genes = length(unique(g$gene_name)),
    max_abs_log2 = if (nrow(d)) round(max(abs(d$mean_log2_ratio)), 4) else 0,
    stringsAsFactors = FALSE
  )
}))
hl_write(summary_tab, as.character(O$summary))
print(summary_tab, row.names = FALSE)
hl_log("module 09 complete")
