# =============================================================================
# Module 04c — haplotype blocks, breakpoints, and the genes they contain
# =============================================================================
# Groups fixed differences into contiguous blocks and reports where each ends.
#
# CONTIGUITY IS THE DISCRIMINATING FEATURE, and it is the reason this rule exists
# rather than a simple list of divergent sites. An introgressed genomic segment is
# contiguous by descent: it entered the line as one piece of chromosome and is
# bounded by the recombinations that trimmed it. Paralogous mismapping, reference
# error, and RNA editing produce divergent sites too, but scattered - they have no
# reason to be adjacent. So a run of fixed differences spanning megabases is
# evidence of ancestry in a way that the same number of isolated sites is not.
#
# A DENSITY REQUIREMENT, NOT ONLY A COUNT. A block must also be internally
# consistent: most of the variants that could have distinguished the two cells
# inside its span must actually do so. Without that, a handful of fixed sites
# separated by hundreds of shared ones would be called a block, which is exactly
# the false positive the contiguity argument is supposed to exclude.
#
# BREAKPOINTS ARE INTERVALS, NOT POSITIONS. The recombination that bounded a block
# lies somewhere between the last fixed difference and the first flanking variant
# that is shared, and RNA-derived variants are sparse, so that interval can be
# wide. It is reported as an interval with its width, because quoting a single
# coordinate would imply a precision the data do not support.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("haplotype blocks")

MIN_SITES <- as.integer(P$min_sites)
MIN_DIV <- as.numeric(P$min_divergence)
MAX_GAP <- as.integer(P$max_gap)
STYLE <- as.character(P$style)
MITO <- as.character(P$mito)

hl_log("block criteria: >= ", MIN_SITES, " fixed differences, density >= ",
       MIN_DIV, ", gaps <= ", format(MAX_GAP, big.mark = ","), " bp")

hl_assert_files(c(I$per_variant, I$fai))

pv <- utils::read.delim(gzfile(I$per_variant), stringsAsFactors = FALSE)
hl_assert_cols(pv, c("pair", "cell_a", "cell_b", "chrom", "pos",
                     "fixed_difference", "usable"), "per-variant divergence")
pv$fixed_difference <- as.logical(pv$fixed_difference)
pv$usable <- as.logical(pv$usable)

hl_log(nrow(pv), " pair-variant rows, ",
       sum(pv$fixed_difference, na.rm = TRUE), " fixed differences total")


# --- block calling -----------------------------------------------------------

blocks <- list()
breakpoints <- list()

for (pair in unique(pv$pair)) {
  d_pair <- pv[pv$pair == pair & pv$usable, , drop = FALSE]
  if (!nrow(d_pair)) next

  for (chrom in unique(d_pair$chrom)) {
    d <- d_pair[d_pair$chrom == chrom, , drop = FALSE]
    d <- d[order(d$pos), , drop = FALSE]

    fixed_pos <- d$pos[d$fixed_difference]
    if (length(fixed_pos) < MIN_SITES) next

    # Start a new run whenever the gap to the previous fixed difference exceeds
    # MAX_GAP. Gaps are measured between fixed differences rather than between
    # all variants, because a stretch with no coverage is not evidence that the
    # block ended.
    gaps <- c(0L, diff(fixed_pos))
    run_id <- cumsum(gaps > MAX_GAP)

    for (r in unique(run_id)) {
      in_run <- fixed_pos[run_id == r]
      if (length(in_run) < MIN_SITES) next

      lo <- min(in_run)
      hi <- max(in_run)

      # Density over every variant that COULD have distinguished the cells inside
      # the span, so a sparse scatter of fixed sites cannot masquerade as a block.
      span <- d[d$pos >= lo & d$pos <= hi, , drop = FALSE]
      density <- mean(span$fixed_difference, na.rm = TRUE)
      if (!is.finite(density) || density < MIN_DIV) next

      # Flanking shared variants bound the recombination interval.
      left_flank <- d$pos[d$pos < lo & !d$fixed_difference]
      right_flank <- d$pos[d$pos > hi & !d$fixed_difference]
      left_bound <- if (length(left_flank)) max(left_flank) else NA_integer_
      right_bound <- if (length(right_flank)) min(right_flank) else NA_integer_

      blocks[[length(blocks) + 1L]] <- data.frame(
        pair = pair,
        cell_a = span$cell_a[1],
        cell_b = span$cell_b[1],
        chrom = chrom,
        start = lo,
        end = hi,
        span_bp = hi - lo + 1L,
        n_fixed = length(in_run),
        n_variants_in_span = nrow(span),
        density = round(density, 4),
        # direction: which cell carries the alternate allele across the block
        alt_in = if (mean(span$af_a[span$fixed_difference], na.rm = TRUE) > 0.5) {
          span$cell_a[1]
        } else {
          span$cell_b[1]
        },
        left_bound = left_bound,
        right_bound = right_bound,
        stringsAsFactors = FALSE
      )

      for (side in c("left", "right")) {
        inner <- if (side == "left") lo else hi
        outer <- if (side == "left") left_bound else right_bound
        if (is.na(outer)) next
        breakpoints[[length(breakpoints) + 1L]] <- data.frame(
          pair = pair,
          chrom = chrom,
          side = side,
          block_start = lo,
          block_end = hi,
          interval_start = min(inner, outer),
          interval_end = max(inner, outer),
          interval_width_bp = abs(inner - outer),
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

if (!length(blocks)) {
  hl_log("no block met the criteria; writing empty tables")
  empty_blocks <- data.frame(
    pair = character(), cell_a = character(), cell_b = character(),
    chrom = character(), start = integer(), end = integer(), span_bp = integer(),
    n_fixed = integer(), n_variants_in_span = integer(), density = numeric(),
    alt_in = character(), left_bound = integer(), right_bound = integer(),
    stringsAsFactors = FALSE
  )
  hl_write(empty_blocks, as.character(O$blocks))
  hl_write(data.frame(pair = character(), chrom = character(), side = character(),
                      block_start = integer(), block_end = integer(),
                      interval_start = integer(), interval_end = integer(),
                      interval_width_bp = integer(), stringsAsFactors = FALSE),
           as.character(O$breakpoints))
  hl_write(data.frame(pair = character(), chrom = character(), block_start = integer(),
                      block_end = integer(), gene_id = character(),
                      gene_name = character(), gene_biotype = character(),
                      gene_start = integer(), gene_end = integer(),
                      stringsAsFactors = FALSE),
           as.character(O$genes))
  hl_log("module 04c complete (no blocks)")
  quit(save = "no", status = 0)
}

blk <- do.call(rbind, blocks)
blk <- blk[order(blk$pair, blk$chrom, blk$start), , drop = FALSE]
hl_write(blk, as.character(O$blocks),
         params = list(min_sites = MIN_SITES, min_divergence = MIN_DIV,
                       max_gap = MAX_GAP))

hl_log(nrow(blk), " block(s) called")
print(blk[order(-blk$span_bp), c("pair", "chrom", "start", "end", "span_bp",
                                 "n_fixed", "density", "alt_in")],
      row.names = FALSE)

bpt <- if (length(breakpoints)) do.call(rbind, breakpoints) else
  data.frame(pair = character(), chrom = character(), side = character(),
             block_start = integer(), block_end = integer(),
             interval_start = integer(), interval_end = integer(),
             interval_width_bp = integer(), stringsAsFactors = FALSE)
hl_write(bpt, as.character(O$breakpoints))
if (nrow(bpt)) {
  hl_log("breakpoint intervals: median width ",
         format(round(stats::median(bpt$interval_width_bp)), big.mark = ","), " bp")
}


# --- genes inside blocks -----------------------------------------------------

hl_section("genes within blocks")

gtf_path <- as.character(I$gtf)
hl_assert_files(gtf_path, "GTF")

# Read only gene records, and only the columns needed; a full GTF is large and
# nothing here requires transcript or exon structure.
con <- if (grepl("\\.gz$", gtf_path)) gzfile(gtf_path, "r") else file(gtf_path, "r")
gene_rows <- list()
CHUNK <- 500000L
repeat {
  lines <- readLines(con, n = CHUNK)
  if (!length(lines)) break
  lines <- lines[!startsWith(lines, "#")]
  if (!length(lines)) next
  f3 <- sub("^[^\t]*\t[^\t]*\t([^\t]*)\t.*$", "\\1", lines)
  keep <- lines[f3 == "gene"]
  if (length(keep)) gene_rows[[length(gene_rows) + 1L]] <- keep
}
close(con)

if (!length(gene_rows)) {
  hl_stop("no 'gene' features found in ", gtf_path,
          fix = "confirm the GTF has a gene feature type in column 3")
}
g <- unlist(gene_rows, use.names = FALSE)
parts <- strsplit(g, "\t", fixed = TRUE)
gf <- data.frame(
  chrom = vapply(parts, `[`, character(1), 1L),
  start = as.integer(vapply(parts, `[`, character(1), 4L)),
  end = as.integer(vapply(parts, `[`, character(1), 5L)),
  attr = vapply(parts, `[`, character(1), 9L),
  stringsAsFactors = FALSE
)

# Harmonise GTF contig naming to the alignment convention, as elsewhere.
if (STYLE == "ucsc") {
  bare <- gf$chrom %in% c(as.character(1:99), "X", "Y")
  gf$chrom[bare] <- paste0("chr", gf$chrom[bare])
  gf$chrom[gf$chrom %in% c("MT", "M")] <- MITO
} else {
  gf$chrom <- sub("^chr", "", gf$chrom)
  gf$chrom[gf$chrom == "M"] <- "MT"
}

# regexpr + regmatches returns matches ONLY for elements that matched, so the
# result is shorter than the input and cannot be assigned back positionally. The
# match-position vector is the same length as the input, so it is what drives the
# assignment. Getting this wrong silently shifts every attribute by the number of
# preceding non-matching rows.
extract_attr <- function(x, key) {
  rx <- regexpr(paste0(key, ' "[^"]*"'), x)
  out <- rep(NA_character_, length(x))
  hit <- rx > 0L
  if (any(hit)) {
    out[hit] <- sub(paste0('^', key, ' "(.*)"$'), "\\1", regmatches(x, rx))
  }
  out
}
gf$gene_id <- extract_attr(gf$attr, "gene_id")
gf$gene_name <- extract_attr(gf$attr, "gene_name")
gf$gene_biotype <- extract_attr(gf$attr, "gene_biotype")
stopifnot(length(gf$gene_id) == nrow(gf))
gf$attr <- NULL
hl_log(nrow(gf), " gene records read")

hits <- list()
for (i in seq_len(nrow(blk))) {
  sel <- gf$chrom == blk$chrom[i] & gf$end >= blk$start[i] & gf$start <= blk$end[i]
  if (!any(sel)) next
  hits[[length(hits) + 1L]] <- data.frame(
    pair = blk$pair[i],
    chrom = blk$chrom[i],
    block_start = blk$start[i],
    block_end = blk$end[i],
    gene_id = gf$gene_id[sel],
    gene_name = gf$gene_name[sel],
    gene_biotype = gf$gene_biotype[sel],
    gene_start = gf$start[sel],
    gene_end = gf$end[sel],
    stringsAsFactors = FALSE
  )
}

genes <- if (length(hits)) do.call(rbind, hits) else
  data.frame(pair = character(), chrom = character(), block_start = integer(),
             block_end = integer(), gene_id = character(), gene_name = character(),
             gene_biotype = character(), gene_start = integer(),
             gene_end = integer(), stringsAsFactors = FALSE)
hl_write(genes, as.character(O$genes))

if (nrow(genes)) {
  per_block <- table(paste(genes$pair, genes$chrom, genes$block_start))
  hl_log(nrow(genes), " gene-block overlaps; median ",
         stats::median(as.numeric(per_block)), " genes per block")
  protein <- genes[!is.na(genes$gene_biotype) &
                     genes$gene_biotype == "protein_coding", , drop = FALSE]
  hl_log(nrow(protein), " of them protein-coding")
}

hl_log("module 04c complete")
