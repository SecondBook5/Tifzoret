# =============================================================================
# Module 08a — assemble a junction count matrix from per-sample SJ.out.tab
# =============================================================================
# WHY UNIQUELY-MAPPING READS ONLY. STAR reports both a unique and a multi-mapping
# count per junction. A multi-mapping junction read is exactly what a paralogous copy
# of the locus can donate, so a usage difference built on those counts is
# indistinguishable from a mismapping difference between the groups. Column 7 is used
# and column 8 is carried for inspection but never for inference.
#
# WHY A MINIMUM OVERHANG. STAR's overhang column is the longest anchor any read gave
# the junction. A junction supported only by reads with a few bases on one side is
# usually a misalignment near an indel or a repeat; requiring a real anchor removes a
# class of artefact that no downstream statistic can distinguish from signal.
#
# WHY ANNOTATION STATUS IS KEPT RATHER THAN FILTERED ON. Novel junctions are where
# genuinely interesting splicing lives, so discarding them by default would remove the
# finding. But they are also where artefacts concentrate, so the status travels with
# every junction and `splicing.annotated_only` exists for analyses that want the
# conservative subset.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("junction matrix")

sample_names <- as.character(P$sample_names)
MIN_UNIQUE <- as.integer(P$min_unique)
MIN_SAMPLES <- as.integer(P$min_samples)
MIN_OVERHANG <- as.integer(P$min_overhang)
ANNOTATED_ONLY <- isTRUE(as.logical(P$annotated_only))
STYLE <- as.character(P$style)
MITO <- as.character(P$mito)

sj_paths <- as.character(I$sjs)
hl_assert_files(sj_paths)
if (length(sj_paths) != length(sample_names)) {
  hl_stop(length(sj_paths), " junction files for ", length(sample_names), " samples",
          fix = "the rule expands SJ paths from the sample sheet; they must correspond")
}

hl_log("criterion: >= ", MIN_UNIQUE, " uniquely-mapping reads in >= ", MIN_SAMPLES,
       " sample(s), overhang >= ", MIN_OVERHANG,
       if (ANNOTATED_ONLY) ", annotated junctions only" else "")

# --- read ---------------------------------------------------------------------
# SJ.out.tab columns, which have no header:
#   1 chrom  2 intron start  3 intron end  4 strand  5 motif  6 annotated
#   7 uniquely mapping reads  8 multi-mapping reads  9 maximum spliced overhang

SJ_COLS <- c("chrom", "start", "end", "strand", "motif", "annotated",
             "n_unique", "n_multi", "max_overhang")

read_one <- function(path, sample) {
  if (file.size(path) == 0) {
    hl_log("  ", sample, ": no junctions reported")
    return(NULL)
  }
  d <- utils::read.table(path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  if (ncol(d) < 9L) {
    hl_stop(sample, " junction file has ", ncol(d), " columns, expected 9",
            fix = "this reader expects STAR's SJ.out.tab format")
  }
  colnames(d)[1:9] <- SJ_COLS
  d$sample <- sample
  hl_log("  ", sample, ": ", nrow(d), " junctions, ",
         sum(d$n_unique), " uniquely-mapping junction reads")
  d[, c(SJ_COLS, "sample")]
}

parts <- Map(read_one, sj_paths, sample_names)
parts <- parts[!vapply(parts, is.null, logical(1))]
if (!length(parts)) {
  for (out in c(O$matrix, O$summary)) {
    df <- data.frame(status = "not run",
                     reason = paste("no sample reported any splice junction; the",
                                    "alignments contain no N-CIGAR records"),
                     stringsAsFactors = FALSE)
    if (grepl("\\.gz$", as.character(out))) {
      gz <- gzfile(as.character(out), "w")
      utils::write.table(df, gz, sep = "\t", quote = FALSE, row.names = FALSE)
      close(gz)
    } else {
      hl_write(df, as.character(out))
    }
  }
  hl_log("NOT RUN: no junctions in any sample")
  quit(save = "no", status = 0)
}
sj <- do.call(rbind, parts)

# Contig naming follows the analysis convention, as everywhere else.
if (STYLE == "ucsc") {
  bare <- sj$chrom %in% c(as.character(1:99), "X", "Y")
  sj$chrom[bare] <- paste0("chr", sj$chrom[bare])
  sj$chrom[sj$chrom %in% c("MT", "M")] <- MITO
} else {
  sj$chrom <- sub("^chr", "", sj$chrom)
  sj$chrom[sj$chrom == "M"] <- "MT"
}

sj$junction <- paste0(sj$chrom, ":", sj$start, "-", sj$end)
hl_log(length(unique(sj$junction)), " distinct junctions across ",
       length(sample_names), " samples")

# --- filter -------------------------------------------------------------------

# Overhang and annotation are properties of the junction, taken at their best value
# across samples: a junction well anchored in one animal is a real junction even if
# another animal's reads happened to land badly.
by_junction <- data.frame(
  junction = unique(sj$junction), stringsAsFactors = FALSE
)
agg_max <- function(column) {
  vals <- tapply(sj[[column]], sj$junction, max, na.rm = TRUE)
  as.numeric(vals[by_junction$junction])
}
by_junction$max_overhang <- agg_max("max_overhang")
by_junction$annotated <- agg_max("annotated")
by_junction$motif <- agg_max("motif")
first_of <- function(column) {
  vals <- tapply(sj[[column]], sj$junction, function(x) x[1])
  vals[by_junction$junction]
}
by_junction$chrom <- as.character(first_of("chrom"))
by_junction$start <- as.integer(first_of("start"))
by_junction$end <- as.integer(first_of("end"))
by_junction$strand <- as.integer(first_of("strand"))

n_pass_depth <- tapply(sj$n_unique >= MIN_UNIQUE, sj$junction, sum)
by_junction$n_samples_supported <- as.integer(n_pass_depth[by_junction$junction])

keep <- by_junction$max_overhang >= MIN_OVERHANG &
  by_junction$n_samples_supported >= MIN_SAMPLES
hl_log(sum(by_junction$max_overhang < MIN_OVERHANG), " junction(s) dropped on overhang")
hl_log(sum(by_junction$n_samples_supported < MIN_SAMPLES),
       " junction(s) dropped on support in too few samples")
if (ANNOTATED_ONLY) {
  drop_novel <- by_junction$annotated == 0
  hl_log(sum(drop_novel & keep), " novel junction(s) dropped by annotated_only")
  keep <- keep & !drop_novel
}
by_junction <- by_junction[keep, , drop = FALSE]

if (!nrow(by_junction)) {
  hl_stop("no junction passed filtering",
          fix = paste("lower splicing.min_unique_reads or splicing.min_overhang;",
                      "at very low depth no junction reaches the default of",
                      MIN_UNIQUE, "reads"))
}
hl_log(nrow(by_junction), " junction(s) retained")

# --- matrix -------------------------------------------------------------------

sj <- sj[sj$junction %in% by_junction$junction, , drop = FALSE]
counts <- matrix(0L, nrow = nrow(by_junction), ncol = length(sample_names),
                 dimnames = list(by_junction$junction, sample_names))
idx <- cbind(match(sj$junction, by_junction$junction), match(sj$sample, sample_names))
counts[idx] <- as.integer(sj$n_unique)

multi <- matrix(0L, nrow = nrow(by_junction), ncol = length(sample_names),
                dimnames = list(by_junction$junction, sample_names))
multi[idx] <- as.integer(sj$n_multi)

out <- cbind(
  by_junction[, c("junction", "chrom", "start", "end", "strand", "motif",
                  "annotated", "max_overhang", "n_samples_supported")],
  as.data.frame(counts, stringsAsFactors = FALSE)
)
# Absence in SJ.out.tab means zero junction reads, not missing data: STAR reports
# every junction it observed, so a junction it did not list was not observed.
out$total_unique <- rowSums(counts)
out$total_multi <- rowSums(multi)
out <- out[order(out$chrom, out$start, out$end), , drop = FALSE]

gz <- gzfile(as.character(O$matrix), "w")
utils::write.table(out, gz, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)

MOTIFS <- c("non-canonical", "GT/AG", "CT/AC", "GC/AG", "CT/GC", "AT/AC", "GT/AT")
motif_label <- function(m) {
  ifelse(m >= 0 & m <= 6, MOTIFS[m + 1L], paste0("code ", m))
}
summary_tab <- data.frame(
  metric = c("samples", "junctions_retained", "junctions_annotated",
             "junctions_novel", "junction_reads_unique", "junction_reads_multi",
             "median_reads_per_junction", "canonical_gtag_fraction"),
  value = c(
    length(sample_names),
    nrow(out),
    sum(out$annotated == 1),
    sum(out$annotated == 0),
    sum(out$total_unique),
    sum(out$total_multi),
    round(stats::median(out$total_unique), 2),
    round(mean(out$motif %in% c(1, 2)), 4)
  ),
  stringsAsFactors = FALSE
)
hl_write(summary_tab, as.character(O$summary),
         params = list(min_unique_reads = MIN_UNIQUE, min_samples = MIN_SAMPLES,
                       min_overhang = MIN_OVERHANG, annotated_only = ANNOTATED_ONLY,
                       counted = "uniquely-mapping junction reads only"))
print(summary_tab, row.names = FALSE)
hl_log("motif mix: ",
       paste(sprintf("%s=%d", motif_label(sort(unique(out$motif))),
                     as.integer(table(out$motif))), collapse = "  "))
hl_log("module 08a complete")
