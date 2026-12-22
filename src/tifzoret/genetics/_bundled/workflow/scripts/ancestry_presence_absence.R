# =============================================================================
# Module 04e — presence/absence divergence between design cells
# =============================================================================
# The class of divergence an allele-frequency scan cannot see.
#
# WHY THIS EXISTS. Frequency-based divergence needs both cells to be genotyped at a
# site. A locus that is ABSENT from one group produces no reads, hence no call,
# hence no frequency — it registers as missing data and every frequency statistic
# skips it. Yet absence is among the strongest possible evidence of divergence: it
# means the sequence itself is not there to align to, whether because the haplotype
# is too dissimilar to map, or because the segment is genuinely deleted. In the
# cohort that motivated Hachlafa the entire original finding was of this class — six
# genes at hundreds of reads in one group and exactly zero in the rest — and the
# frequency scan reported that contrast as clean.
#
# WHY ALL-OR-NOTHING RATHER THAN A FOLD CHANGE. Reduced coverage is an expression
# difference; reproducible absence is a difference in what sequence exists. The
# criterion therefore requires EVERY animal in one cell to exceed the presence
# threshold and EVERY animal in the other to fall below the absence threshold. That
# is a strong requirement and it is meant to be: it is what separates "this gene is
# lower here" from "this sequence is not present here", and only the second is a
# statement about genotype.
#
# WHY DEPTH IS NORMALISED, AND TO WHAT. A lightly sequenced animal has lower coverage
# everywhere, and without normalisation would look like it were missing loci. So each
# animal's depth is scaled to what it would be at the cohort's MEDIAN library size.
#
# The reference point matters as much as the correction. Scaling to reads per million
# leaves the thresholds in units nobody thinks in: with the 119-million-read libraries
# this project was built on, a typical exon sits at 0.02 per million, so a threshold of
# "present >= 5" excludes all but the top 0.05% of intervals and "absent <= 0.2" catches
# 80% of them. The criterion becomes unsatisfiable, and it fails by reporting nothing --
# which reads as a clean result rather than as a broken one. Scaling to the median
# library instead keeps the thresholds in ordinary coverage units, so "present >= 5"
# means five-fold coverage and means it whatever the sequencing depth.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("presence/absence divergence")

PRESENT <- as.numeric(P$present_depth)
ABSENT <- as.numeric(P$absent_depth)
MIN_LEN <- as.integer(P$min_length)
group_by <- as.character(P$group_by)
STYLE <- as.character(P$style)
MITO <- as.character(P$mito)

hl_log("criterion: present >= ", PRESENT, " and absent <= ", ABSENT,
       " normalised mean depth, intervals >= ", MIN_LEN, " bp")

hl_assert_files(c(I$coverage, I$depth, I$samples))

samples <- hl_read_samples(I$samples)
hl_assert_cols(samples, group_by, "sample sheet")
samples$cell <- apply(samples[, group_by, drop = FALSE], 1, paste, collapse = "_")

depth <- utils::read.delim(as.character(I$depth), stringsAsFactors = FALSE)
hl_assert_cols(depth, c("sample", "mapped_reads"), "library depth")

cov <- utils::read.delim(gzfile(as.character(I$coverage)), stringsAsFactors = FALSE,
                         check.names = FALSE)
hl_assert_cols(cov, c("chrom", "start", "end"), "coverage table")
sample_cols <- setdiff(colnames(cov), c("chrom", "start", "end"))
hl_log(nrow(cov), " intervals x ", length(sample_cols), " samples")

unknown <- setdiff(sample_cols, samples$sample)
if (length(unknown)) {
  hl_stop("coverage columns absent from the sample sheet: ",
          paste(utils::head(unknown, 6), collapse = ", "),
          fix = "the coverage rule names columns from the sample sheet order")
}

# --- normalise ----------------------------------------------------------------
# bedcov reports the SUM of per-base depth over the interval, so dividing by the
# interval length gives mean depth, and dividing by library size makes animals
# comparable.

cov$length <- cov$end - cov$start
keep <- cov$length >= MIN_LEN
hl_log(sum(keep), " intervals at least ", MIN_LEN, " bp")
cov <- cov[keep, , drop = FALSE]
if (!nrow(cov)) {
  for (out in c(O$intervals, O$summary, O$genes)) {
    hl_write(data.frame(status = "not run",
                        reason = paste("no target interval reached", MIN_LEN, "bp"),
                        stringsAsFactors = FALSE), as.character(out))
  }
  hl_log("NOT RUN: no interval long enough")
  quit(save = "no", status = 0)
}

mapped <- stats::setNames(
  as.numeric(depth$mapped_reads[match(sample_cols, depth$sample)]), sample_cols
)
if (anyNA(mapped) || any(mapped <= 0)) {
  hl_stop("library depth missing or zero for some samples",
          fix = "check that samtools idxstats produced a mapped-read count for each BAM")
}
reference_library <- stats::median(mapped)
hl_log("library sizes (millions of mapped reads): ",
       paste(sprintf("%s=%.1f", sample_cols, mapped / 1e6), collapse = "  "))
hl_log("scaling every animal to the median library, ",
       if (reference_library >= 1e6) {
         paste0(sprintf("%.1f", reference_library / 1e6), "M reads")
       } else {
         paste0(format(round(reference_library), big.mark = ","), " reads")
       },
       ", so the thresholds stay in ordinary coverage units")

M <- as.matrix(cov[, sample_cols, drop = FALSE])
# Mean depth per base, then scaled to the median library size. The result is
# comparable between animals and still reads as a coverage figure.
M <- sweep(M / cov$length, 2, reference_library / mapped, "*")
hl_log("normalised depth: median ", signif(stats::median(M), 4),
       ", 99th percentile ", signif(stats::quantile(M, 0.99, names = FALSE), 4),
       ", max ", signif(max(M), 4))

cell_of <- samples$cell[match(sample_cols, samples$sample)]
cells <- sort(unique(cell_of))
if (length(cells) < 2L) {
  hl_stop("only ", length(cells), " design cell(s); a presence/absence contrast needs two",
          fix = "check design.group_by")
}
idx <- lapply(cells, function(c) which(cell_of == c))
names(idx) <- cells
hl_log("cells: ", paste(sprintf("%s(n=%d)", cells, lengths(idx)), collapse = "  "))

# --- detect -------------------------------------------------------------------

pairs <- utils::combn(cells, 2L, simplify = FALSE)
rows <- list()

for (pr in pairs) {
  a <- pr[1]; b <- pr[2]
  A <- M[, idx[[a]], drop = FALSE]
  B <- M[, idx[[b]], drop = FALSE]

  min_a <- apply(A, 1, min); max_a <- apply(A, 1, max)
  min_b <- apply(B, 1, min); max_b <- apply(B, 1, max)

  # Every animal in one cell above the presence threshold, every animal in the
  # other below the absence threshold.
  present_in_a <- min_a >= PRESENT & max_b <= ABSENT
  present_in_b <- min_b >= PRESENT & max_a <= ABSENT
  hit <- present_in_a | present_in_b

  hl_log("  ", a, " vs ", b, ": ", sum(present_in_a), " present only in ", a,
         ", ", sum(present_in_b), " present only in ", b)

  if (!any(hit)) next
  rows[[length(rows) + 1L]] <- data.frame(
    pair = paste(a, b, sep = "__"),
    cell_a = a, cell_b = b,
    chrom = cov$chrom[hit], start = cov$start[hit], end = cov$end[hit],
    length_bp = cov$length[hit],
    present_in = ifelse(present_in_a[hit], a, b),
    mean_depth_a = round(rowMeans(A)[hit], 4),
    mean_depth_b = round(rowMeans(B)[hit], 4),
    min_depth_present = round(pmax(min_a, min_b)[hit], 4),
    max_depth_absent = round(pmin(max_a, max_b)[hit], 4),
    stringsAsFactors = FALSE
  )
}

if (!length(rows)) {
  empty <- data.frame(
    pair = character(), cell_a = character(), cell_b = character(),
    chrom = character(), start = integer(), end = integer(),
    length_bp = integer(), present_in = character(),
    mean_depth_a = numeric(), mean_depth_b = numeric(),
    min_depth_present = numeric(), max_depth_absent = numeric(),
    stringsAsFactors = FALSE
  )
  hl_write(empty, as.character(O$intervals),
           params = list(present_depth = PRESENT, absent_depth = ABSENT))
  summary_tab <- do.call(rbind, lapply(pairs, function(pr) data.frame(
    pair = paste(pr[1], pr[2], sep = "__"), cell_a = pr[1], cell_b = pr[2],
    n_intervals = 0L, total_bp = 0L, n_genes = 0L, stringsAsFactors = FALSE)))
  hl_write(summary_tab, as.character(O$summary))
  hl_write(data.frame(pair = character(), chrom = character(), start = integer(),
                      end = integer(), present_in = character(),
                      gene_name = character(), gene_id = character(),
                      gene_biotype = character(), stringsAsFactors = FALSE),
           as.character(O$genes))
  hl_log("no presence/absence interval found in any pair")
  hl_log("module 04e complete")
  quit(save = "no", status = 0)
}

pa <- do.call(rbind, rows)
pa <- pa[order(pa$pair, pa$chrom, pa$start), , drop = FALSE]
hl_write(pa, as.character(O$intervals),
         params = list(present_depth = PRESENT, absent_depth = ABSENT,
                       min_length = MIN_LEN,
                       normalisation = paste("mean per-base depth scaled to the",
                                             "cohort median library size")))
hl_log(nrow(pa), " presence/absence interval(s) across ",
       length(unique(pa$pair)), " pair(s)")

# --- genes --------------------------------------------------------------------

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
} else {
  gf$chrom <- sub("^chr", "", gf$chrom)
  gf$chrom[gf$chrom == "M"] <- "MT"
}
extract_attr <- function(x, key) {
  rx <- regexpr(paste0(key, ' "[^"]*"'), x)
  out <- rep(NA_character_, length(x))
  hit <- rx > 0L
  if (any(hit)) out[hit] <- sub(paste0('^', key, ' "(.*)"$'), "\\1", regmatches(x, rx))
  out
}
gf$gene_id <- extract_attr(gf$attr, "gene_id")
gf$gene_name <- extract_attr(gf$attr, "gene_name")
gf$gene_biotype <- extract_attr(gf$attr, "gene_biotype")
gf$attr <- NULL

gene_rows <- list()
for (i in seq_len(nrow(pa))) {
  sel <- gf$chrom == pa$chrom[i] & gf$end >= pa$start[i] & gf$start <= pa$end[i]
  if (!any(sel)) next
  gene_rows[[length(gene_rows) + 1L]] <- data.frame(
    pair = pa$pair[i], chrom = pa$chrom[i], start = pa$start[i], end = pa$end[i],
    present_in = pa$present_in[i],
    gene_name = gf$gene_name[sel], gene_id = gf$gene_id[sel],
    gene_biotype = gf$gene_biotype[sel], stringsAsFactors = FALSE
  )
}
genes <- if (length(gene_rows)) do.call(rbind, gene_rows) else
  data.frame(pair = character(), chrom = character(), start = integer(),
             end = integer(), present_in = character(), gene_name = character(),
             gene_id = character(), gene_biotype = character(),
             stringsAsFactors = FALSE)
hl_write(genes, as.character(O$genes))

# --- summary ------------------------------------------------------------------

summary_tab <- do.call(rbind, lapply(pairs, function(pr) {
  key <- paste(pr[1], pr[2], sep = "__")
  d <- pa[pa$pair == key, , drop = FALSE]
  g <- genes[genes$pair == key, , drop = FALSE]
  data.frame(
    pair = key, cell_a = pr[1], cell_b = pr[2],
    n_intervals = nrow(d),
    total_bp = sum(d$length_bp),
    n_genes = length(unique(g$gene_name[!is.na(g$gene_name)])),
    present_in_a = sum(d$present_in == pr[1]),
    present_in_b = sum(d$present_in == pr[2]),
    stringsAsFactors = FALSE
  )
}))
summary_tab <- summary_tab[order(-summary_tab$n_intervals), , drop = FALSE]
hl_write(summary_tab, as.character(O$summary),
         params = list(present_depth = PRESENT, absent_depth = ABSENT))
print(summary_tab, row.names = FALSE)

if (nrow(genes)) {
  named <- unique(genes$gene_name[!is.na(genes$gene_name)])
  hl_log(length(named), " gene(s) in presence/absence intervals: ",
         paste(utils::head(named, 25), collapse = ", "),
         if (length(named) > 25) " ..." else "")
}
hl_log("module 04e complete")
