# =============================================================================
# Module 04a — per-cell allele frequencies
# =============================================================================
# Reads the joint VCF once and reduces it to, per variant and per design cell:
# the alternate allele frequency, the number of animals called, and the number
# heterozygous.
#
# The called count is carried through deliberately. A cell where a locus is
# ABSENT and a cell where it is REFERENCE both contribute zero alternate alleles,
# but they mean entirely different things: the first is a candidate deleted or
# divergent segment, the second is ordinary sequence identity. Collapsing them to
# a bare frequency destroys exactly the signal this module exists to find, so
# frequency and coverage are always reported together.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("per-cell allele frequencies")

samples <- hl_read_samples(I$samples)
group_by <- as.character(P$group_by)

if (!length(group_by)) {
  hl_stop(
    "design.group_by is empty",
    fix = "name the sample-sheet columns whose combination defines a design cell"
  )
}
hl_assert_cols(samples, group_by, "sample sheet")

samples$cell <- apply(samples[, group_by, drop = FALSE], 1, paste, collapse = "_")
cells <- sort(unique(samples$cell))
hl_log(nrow(samples), " samples in ", length(cells), " cells: ",
       paste(cells, collapse = ", "))

bcftools <- hl_which("bcftools")

# Stream genotypes rather than loading the VCF: an exome-scale joint call is
# millions of rows and only GT is needed here.
vcf_samples <- hl_capture(bcftools, c("query", "-l", I$vcf), "VCF sample names")
hl_log("VCF carries ", length(vcf_samples), " samples")

unknown <- setdiff(vcf_samples, samples$sample)
if (length(unknown)) {
  hl_stop(
    "VCF sample(s) absent from the sample sheet: ",
    paste(utils::head(unknown, 8), collapse = ", "),
    fix = paste(
      "the variants module reheaders the joint call to sheet names;",
      "re-run rule variants_concat if the VCF predates that"
    )
  )
}

cell_of <- samples$cell[match(vcf_samples, samples$sample)]
cell_index <- lapply(cells, function(c) which(cell_of == c))
names(cell_index) <- cells
hl_log("cell sizes: ",
       paste(sprintf("%s=%d", cells, lengths(cell_index)), collapse = "  "))

fmt <- "%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT]\\n"
con <- pipe(paste(shQuote(bcftools), "query -f", shQuote(fmt), shQuote(I$vcf)), "r")
on.exit(try(close(con), silent = TRUE), add = TRUE)

out_path <- as.character(O$freq)
dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
gz <- gzfile(out_path, "w")
on.exit(try(close(gz), silent = TRUE), add = TRUE)

header <- c(
  "chrom", "pos", "ref", "alt",
  paste0("af_", cells), paste0("n_called_", cells), paste0("n_het_", cells)
)
writeLines(paste(header, collapse = "\t"), gz)

CHUNK <- 200000L
n_total <- 0L
n_dropped <- 0L
n_field <- length(vcf_samples) + 4L

repeat {
  lines <- readLines(con, n = CHUNK)
  if (!length(lines)) break

  parts <- strsplit(lines, "\t", fixed = TRUE)
  keep <- lengths(parts) == n_field
  if (!all(keep)) {
    n_dropped <- n_dropped + sum(!keep)
    parts <- parts[keep]
    if (!length(parts)) next
  }

  m <- matrix(unlist(parts, use.names = FALSE), ncol = n_field, byrow = TRUE)
  gt <- m[, 5:n_field, drop = FALSE]

  # Normalise phasing before matching, so 0|1 and 0/1 are one class.
  gt <- sub("|", "/", gt, fixed = TRUE)

  is_hom_ref <- gt == "0/0"
  is_het <- gt == "0/1" | gt == "1/0"
  is_hom_alt <- gt == "1/1"
  is_called <- is_hom_ref | is_het | is_hom_alt

  # Alternate allele count per genotype: 0, 1 or 2.
  alt_count <- is_het + 2L * is_hom_alt

  block <- m[, 1:4, drop = FALSE]
  af <- matrix(NA_real_, nrow(m), length(cells))
  nc <- matrix(0L, nrow(m), length(cells))
  nh <- matrix(0L, nrow(m), length(cells))

  for (k in seq_along(cells)) {
    idx <- cell_index[[k]]
    called_k <- rowSums(is_called[, idx, drop = FALSE])
    alt_k <- rowSums(alt_count[, idx, drop = FALSE])
    nc[, k] <- called_k
    nh[, k] <- rowSums(is_het[, idx, drop = FALSE])
    # Frequency is undefined, not zero, where nothing was called.
    af[, k] <- ifelse(called_k > 0L, alt_k / (2L * called_k), NA_real_)
  }

  utils::write.table(
    cbind(block, round(af, 6), nc, nh),
    gz, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
  n_total <- n_total + nrow(m)
  if (n_total %% 1e6 < CHUNK) hl_log("  ", format(n_total, big.mark = ","), " variants")
}

close(gz); on.exit()
close(con)

if (n_dropped) hl_log("dropped ", n_dropped, " malformed line(s)")
if (n_total == 0L) {
  hl_stop(
    "no variants were read from ", I$vcf,
    fix = "confirm the filtered VCF is non-empty (variants_stats reports the count)"
  )
}
hl_log("wrote ", format(n_total, big.mark = ","), " variants x ", length(cells),
       " cells -> ", out_path)
