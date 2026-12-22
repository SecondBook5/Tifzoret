# =============================================================================
# Module 08b — cluster competing junctions and compute usage within each cluster
# =============================================================================
# WHY CLUSTERS. A junction's usage is only defined relative to the alternatives it
# competes with, and the alternatives are the junctions sharing its donor site or its
# acceptor site — those are the choices the spliceosome makes at a given position.
# Grouping by donor alone would miss alternative acceptors and vice versa, so the
# clusters here are the CONNECTED COMPONENTS of the relation "shares a donor or an
# acceptor". That is LeafCutter's construction, and its virtue is that it needs no
# transcript model: a novel junction joins the cluster of whatever it competes with.
#
# WHY A JUNCTION ALONE IN ITS CLUSTER IS EXCLUDED RATHER THAN TESTED. Its usage is
# exactly 1 in every sample by construction, so its variance is zero and any test on
# it is either degenerate or spurious. Excluding it is not a loss of power: there was
# no information there. The count of such junctions is reported, because "most of the
# genome has no competing junction" is a fact about the data a reader should see.
#
# WHY A MINIMUM CLUSTER DEPTH PER SAMPLE. A proportion estimated from three reads is
# not a measurement. Samples below the threshold are set missing for that cluster
# rather than counted as zero usage, because zero reads means "not measured here", and
# treating it as usage of zero manufactures a difference.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("junction usage")

MIN_CLUSTER_READS <- as.integer(P$min_cluster_reads)
MIN_PER_CLUSTER <- as.integer(P$min_junctions_per_cluster)
group_by <- as.character(P$group_by)

m <- utils::read.delim(gzfile(as.character(I$matrix)), stringsAsFactors = FALSE,
                       check.names = FALSE)
if ("status" %in% colnames(m)) {
  for (out in c(O$clusters, O$usage)) {
    df <- data.frame(status = "not run",
                     reason = "no junction matrix was produced upstream",
                     stringsAsFactors = FALSE)
    if (grepl("\\.gz$", as.character(out))) {
      gz <- gzfile(as.character(out), "w")
      utils::write.table(df, gz, sep = "\t", quote = FALSE, row.names = FALSE)
      close(gz)
    } else {
      hl_write(df, as.character(out))
    }
  }
  hl_log("NOT RUN: no junctions upstream")
  quit(save = "no", status = 0)
}
hl_assert_cols(m, c("junction", "chrom", "start", "end"), "junction matrix")

samples <- hl_read_samples(as.character(I$samples))
sample_cols <- intersect(samples$sample, colnames(m))
if (length(sample_cols) < 2L) {
  hl_stop("found ", length(sample_cols), " sample column(s) in the junction matrix",
          fix = "the matrix columns must be named from the sample sheet")
}
hl_log(nrow(m), " junctions x ", length(sample_cols), " samples")

# --- cluster ------------------------------------------------------------------
# Union-find over junctions, joining any two that share a donor or an acceptor.
# Iterative path compression rather than recursion, because a chain of alternative
# sites can be long and R's default expression depth is not generous.

parent <- seq_len(nrow(m))
find_root <- function(i) {
  root <- i
  while (parent[root] != root) root <- parent[root]
  while (parent[i] != root) {
    nxt <- parent[i]
    parent[i] <<- root
    i <- nxt
  }
  root
}
union_pair <- function(i, j) {
  ri <- find_root(i); rj <- find_root(j)
  if (ri != rj) parent[rj] <<- ri
}

donor_key <- paste(m$chrom, m$start)
acceptor_key <- paste(m$chrom, m$end)
for (key in list(donor_key, acceptor_key)) {
  groups <- split(seq_len(nrow(m)), key)
  for (g in groups) {
    if (length(g) > 1L) for (k in seq_along(g)[-1]) union_pair(g[1], g[k])
  }
}
m$cluster_id <- vapply(seq_len(nrow(m)), find_root, integer(1))
# Relabel to stable, readable names ordered along the genome.
first_pos <- tapply(m$start, m$cluster_id, min)
order_map <- rank(first_pos[as.character(sort(unique(m$cluster_id)))],
                  ties.method = "first")
names(order_map) <- as.character(sort(unique(m$cluster_id)))
m$cluster <- sprintf("clu_%04d", order_map[as.character(m$cluster_id)])
m$cluster_id <- NULL

cluster_sizes <- table(m$cluster)
hl_log(length(cluster_sizes), " cluster(s); ",
       sum(cluster_sizes >= MIN_PER_CLUSTER), " with at least ", MIN_PER_CLUSTER,
       " competing junction(s)")

testable_clusters <- names(cluster_sizes)[cluster_sizes >= MIN_PER_CLUSTER]
singletons <- sum(cluster_sizes < MIN_PER_CLUSTER)
if (!length(testable_clusters)) {
  hl_log("no cluster contains competing junctions, so no usage is defined")
}

# --- usage --------------------------------------------------------------------

counts <- as.matrix(m[, sample_cols, drop = FALSE])
mode(counts) <- "numeric"
cluster_total <- rowsum(counts, group = m$cluster)          # cluster x sample
totals_for_row <- cluster_total[m$cluster, , drop = FALSE]

usage <- counts / totals_for_row
# Below the depth threshold the proportion is not measured. NA, not zero: zero would
# assert that the junction is unused when in fact nothing was observed either way.
usage[totals_for_row < MIN_CLUSTER_READS] <- NA_real_
colnames(usage) <- sample_cols

n_masked <- sum(totals_for_row < MIN_CLUSTER_READS)
hl_log(n_masked, " junction-sample value(s) set missing below ",
       MIN_CLUSTER_READS, " cluster reads")

out <- cbind(
  m[, c("junction", "cluster", "chrom", "start", "end", "strand", "motif",
        "annotated", "max_overhang")],
  as.data.frame(usage, stringsAsFactors = FALSE)
)
out$cluster_size <- as.integer(cluster_sizes[m$cluster])
out$testable <- out$cluster %in% testable_clusters
out$mean_usage <- round(rowMeans(usage, na.rm = TRUE), 5)
out$cluster_reads_min <- apply(totals_for_row, 1, min)

# Counts travel with usage so the test does not have to re-read the matrix, and so a
# reader can always recover the numerator and denominator behind a proportion.
count_cols <- as.data.frame(counts, stringsAsFactors = FALSE)
colnames(count_cols) <- paste0("count_", sample_cols)
total_cols <- as.data.frame(totals_for_row, stringsAsFactors = FALSE)
colnames(total_cols) <- paste0("clustertotal_", sample_cols)
out <- cbind(out, count_cols, total_cols)

gz <- gzfile(as.character(O$usage), "w")
utils::write.table(out, gz, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)

cl <- data.frame(
  cluster = names(cluster_sizes),
  n_junctions = as.integer(cluster_sizes),
  stringsAsFactors = FALSE
)
cl$chrom <- as.character(tapply(m$chrom, m$cluster, function(x) x[1])[cl$cluster])
cl$start <- as.integer(tapply(m$start, m$cluster, min)[cl$cluster])
cl$end <- as.integer(tapply(m$end, m$cluster, max)[cl$cluster])
cl$testable <- cl$n_junctions >= MIN_PER_CLUSTER
cl$reason <- ifelse(
  cl$testable, "competing junctions present, usage is defined",
  paste("only one junction at this donor and acceptor, so its usage is 1 in every",
        "sample by construction and carries no information")
)
cl <- cl[order(cl$chrom, cl$start), , drop = FALSE]
hl_write(cl, as.character(O$clusters),
         params = list(min_cluster_reads = MIN_CLUSTER_READS,
                       min_junctions_per_cluster = MIN_PER_CLUSTER,
                       clustering = "connected components of shared donor or acceptor",
                       group_by = paste(group_by, collapse = ",")))

hl_log(nrow(cl), " clusters written; ", sum(cl$testable), " testable, ",
       singletons, " single-junction")
hl_log("module 08b complete")
