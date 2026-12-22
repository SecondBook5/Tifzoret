# =============================================================================
# Module 07a — assemble and align the QTL input bundle
# =============================================================================
# Everything the association rules need, aligned once and asserted here: genotype
# dosage, expression, gene coordinates, covariates, and the design.
#
# WHY ALIGNMENT IS ITS OWN STEP WITH ITS OWN ASSERTIONS. Genotypes and expression
# arrive from different pipelines with different sample orderings and, frequently,
# different sample naming. A mismatch does not error - both matrices have the same
# number of columns - it silently permutes the phenotype relative to the genotype
# and yields association statistics of entirely plausible magnitude that mean
# nothing. So the sample intersection is computed explicitly, both matrices are
# reordered to one canonical order, and the result is checked rather than assumed.
#
# WHY THE FEASIBILITY GATE IS READ HERE. Module 03 measured which variants
# segregate WITHIN a design cell. A variant fixed-different between cells is
# collinear with cell membership; testing it restates the group difference. When
# `require_within_group_variation` is set, only segregating variants enter the
# bundle - so the association rules cannot test an ineligible variant even by
# mistake. If nothing is eligible, the bundle records that and the downstream
# rules explain rather than emit an empty table.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("QTL input bundle")

group_by <- as.character(P$group_by)
ID_COL <- as.character(P$id_column)
SYM_COL <- if (is.null(P$symbol_column)) NA_character_ else as.character(P$symbol_column)
N_PCS <- as.integer(P$n_pcs)
REQUIRE_WITHIN <- isTRUE(P$require_within)
MIN_GROUP_N <- as.integer(P$min_group_n)
STYLE <- as.character(P$style)
MITO <- as.character(P$mito)

bundle <- list(
  feasible = FALSE,
  reason = NA_character_,
  scale = as.character(P$scale),
  require_within_group_variation = REQUIRE_WITHIN,
  min_group_n = MIN_GROUP_N
)

report <- list()
note <- function(metric, value) {
  report[[length(report) + 1L]] <<- data.frame(
    metric = metric, value = as.character(value), stringsAsFactors = FALSE
  )
}

# --- expression ---------------------------------------------------------------

expr_path <- if (length(I$expression)) as.character(I$expression)[1] else NA_character_
if (is.na(expr_path) || !nzchar(expr_path)) {
  bundle$reason <- paste(
    "no expression matrix is configured. Set expression.matrix to a",
    "variance-stabilised or log-transformed genes-by-samples table; QTL analysis",
    "relates genotype to expression and cannot proceed without it."
  )
  hl_log("NOT FEASIBLE: ", bundle$reason)
  saveRDS(bundle, as.character(O$bundle))
  note("feasible", FALSE)
  note("reason", bundle$reason)
  hl_write(do.call(rbind, report), as.character(O$report))
  quit(save = "no", status = 0)
}

hl_assert_files(c(expr_path, I$vcf, I$segregating, I$feasibility, I$eigenvec,
                  I$gtf, I$samples))

expr <- utils::read.delim(expr_path, stringsAsFactors = FALSE, check.names = FALSE)
if (!ID_COL %in% colnames(expr)) {
  hl_stop("expression matrix has no column '", ID_COL, "'",
          fix = "set expression.id_column to the identifier column's name")
}
gene_ids <- as.character(expr[[ID_COL]])
symbols <- if (!is.na(SYM_COL) && SYM_COL %in% colnames(expr)) {
  as.character(expr[[SYM_COL]])
} else {
  rep(NA_character_, length(gene_ids))
}
value_cols <- setdiff(colnames(expr), c(ID_COL, if (!is.na(SYM_COL)) SYM_COL))
E <- as.matrix(expr[, value_cols, drop = FALSE])
rownames(E) <- gene_ids
hl_log("expression: ", nrow(E), " genes x ", ncol(E), " columns, scale '",
       bundle$scale, "'")

# Raw counts would violate the homoscedasticity a linear test assumes; a crude
# range check catches the common mistake of pointing this at a count matrix.
if (max(E, na.rm = TRUE) > 1e4) {
  hl_log("WARNING: expression values reach ", signif(max(E, na.rm = TRUE), 3),
         ". expression.scale is '", bundle$scale, "' but this looks like raw ",
         "counts; a linear association test assumes variance-stabilised input.")
}

# --- samples and design -------------------------------------------------------

samples <- hl_read_samples(I$samples)
hl_assert_cols(samples, group_by, "sample sheet")
samples$cell <- apply(samples[, group_by, drop = FALSE], 1, paste, collapse = "_")

# --- genotypes ----------------------------------------------------------------

bcftools <- hl_which("bcftools")
vcf_samples <- hl_capture(bcftools, c("query", "-l", I$vcf), "VCF sample names")

seg <- utils::read.delim(I$segregating, stringsAsFactors = FALSE)
hl_assert_cols(seg, c("variant", "chrom", "pos", "segregates_within_cell"),
               "segregating-variant table")
seg$segregates_within_cell <- as.logical(seg$segregates_within_cell)
n_seg <- sum(seg$segregates_within_cell, na.rm = TRUE)
hl_log("variants: ", nrow(seg), " total, ", n_seg, " segregating within a cell")

feas <- utils::read.delim(I$feasibility, stringsAsFactors = FALSE)
feas$feasible <- as.logical(feas$feasible)
qtl_row <- feas[feas$module == "qtl", , drop = FALSE]
if (nrow(qtl_row) && !isTRUE(qtl_row$feasible[1]) && REQUIRE_WITHIN) {
  bundle$reason <- paste0(
    "module 03 reported QTL as not feasible: ", qtl_row$reason[1],
    " Set qtl.require_within_group_variation to false only if you intend to ",
    "report associations that are collinear with design-cell membership, which ",
    "restate the group difference rather than discovering an association."
  )
  hl_log("NOT FEASIBLE: ", bundle$reason)
  saveRDS(bundle, as.character(O$bundle))
  note("feasible", FALSE)
  note("reason", bundle$reason)
  note("variants_segregating_within_cell", n_seg)
  hl_write(do.call(rbind, report), as.character(O$report))
  quit(save = "no", status = 0)
}

eligible <- if (REQUIRE_WITHIN) {
  seg$variant[seg$segregates_within_cell]
} else {
  seg$variant
}
hl_log(length(eligible), " eligible variant(s) after the segregation gate")

if (!length(eligible)) {
  bundle$reason <- paste(
    "no variant segregates within any design cell, so every variant is collinear",
    "with cell membership. An association test would restate the group difference",
    "rather than discover a QTL."
  )
  hl_log("NOT FEASIBLE: ", bundle$reason)
  saveRDS(bundle, as.character(O$bundle))
  note("feasible", FALSE); note("reason", bundle$reason)
  hl_write(do.call(rbind, report), as.character(O$report))
  quit(save = "no", status = 0)
}

# Read genotypes once, keyed the same way module 03 keyed them.
gt_raw <- hl_capture(bcftools,
                     c("query", "-f", "%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT]\\n",
                       I$vcf), "genotypes")
parts <- strsplit(gt_raw, "\t", fixed = TRUE)
n_field <- length(vcf_samples) + 4L
parts <- parts[lengths(parts) == n_field]
gt <- do.call(rbind, parts)
variant_id <- paste(gt[, 1], gt[, 2], gt[, 3], gt[, 4], sep = ":")

calls <- gt[, 5:n_field, drop = FALSE]
calls[] <- gsub("|", "/", calls, fixed = TRUE)
D <- matrix(NA_integer_, nrow(calls), ncol(calls),
            dimnames = list(variant_id, vcf_samples))
D[calls == "0/0"] <- 0L
D[calls == "0/1" | calls == "1/0"] <- 1L
D[calls == "1/1"] <- 2L

keep <- rownames(D) %in% eligible
D <- D[keep, , drop = FALSE]
hl_log("dosage matrix: ", nrow(D), " variants x ", ncol(D), " samples")

# --- align samples ------------------------------------------------------------

hl_section("sample alignment")

common <- Reduce(intersect, list(colnames(D), colnames(E), samples$sample))
hl_log("samples: ", ncol(D), " genotyped, ", ncol(E), " in expression, ",
       nrow(samples), " in sheet -> ", length(common), " in common")

if (length(common) < 4L) {
  hl_stop(
    "only ", length(common), " sample(s) common to genotypes, expression and sheet",
    fix = paste(
      "sample names must match across all three. Genotype names come from the",
      "sample sheet via the variants module's reheader step; check that the",
      "expression matrix uses the same names"
    )
  )
}
dropped <- setdiff(union(colnames(D), colnames(E)), common)
if (length(dropped)) {
  hl_log("dropping ", length(dropped), " sample(s) present in only one source: ",
         paste(utils::head(dropped, 8), collapse = ", "))
}

D <- D[, common, drop = FALSE]
E <- E[, common, drop = FALSE]
meta <- samples[match(common, samples$sample), , drop = FALSE]

# The assertion this rule exists for.
stopifnot(identical(colnames(D), colnames(E)),
          identical(colnames(D), meta$sample))
hl_log("genotype, expression and metadata columns are aligned and identical")

# --- gene coordinates ---------------------------------------------------------

hl_section("gene coordinates")

con <- if (grepl("\\.gz$", as.character(I$gtf))) gzfile(I$gtf, "r") else file(I$gtf, "r")
rows <- list()
repeat {
  lines <- readLines(con, n = 500000L)
  if (!length(lines)) break
  lines <- lines[!startsWith(lines, "#")]
  if (!length(lines)) next
  f3 <- sub("^[^\t]*\t[^\t]*\t([^\t]*)\t.*$", "\\1", lines)
  hit <- lines[f3 == "gene"]
  if (length(hit)) rows[[length(rows) + 1L]] <- hit
}
close(con)
g <- unlist(rows, use.names = FALSE)
pieces <- strsplit(g, "\t", fixed = TRUE)
gi <- data.frame(
  chrom = vapply(pieces, `[`, character(1), 1L),
  start = as.integer(vapply(pieces, `[`, character(1), 4L)),
  end = as.integer(vapply(pieces, `[`, character(1), 5L)),
  attr = vapply(pieces, `[`, character(1), 9L),
  stringsAsFactors = FALSE
)
if (STYLE == "ucsc") {
  bare <- gi$chrom %in% c(as.character(1:99), "X", "Y")
  gi$chrom[bare] <- paste0("chr", gi$chrom[bare])
  gi$chrom[gi$chrom %in% c("MT", "M")] <- MITO
} else {
  gi$chrom <- sub("^chr", "", gi$chrom)
  gi$chrom[gi$chrom == "M"] <- "MT"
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
gi$gene_id <- extract_attr(gi$attr, "gene_id")
gi$gene_name <- extract_attr(gi$attr, "gene_name")
stopifnot(length(gi$gene_id) == nrow(gi))
gi$attr <- NULL

# Match expression rows to coordinates. Every available key is tried and the one
# matching the MOST rows wins.
#
# Falling through only when a key matches NOTHING would be a bug: a symbol-keyed
# matrix still matches a handful of gene_ids by coincidence, because genes with no
# assigned symbol are named by their Ensembl identifier in both places. A single
# coincidental hit would then lock in the wrong key and silently discard ~95% of
# the genes - which is exactly what happened before this was fixed.
candidates <- list(
  `expression id vs GTF gene_id` = match(rownames(E), gi$gene_id),
  `expression id vs GTF gene_name` = match(rownames(E), gi$gene_name)
)
if (any(!is.na(symbols))) {
  candidates[["symbol column vs GTF gene_name"]] <- match(symbols, gi$gene_name)
  candidates[["symbol column vs GTF gene_id"]] <- match(symbols, gi$gene_id)
}
hits <- vapply(candidates, function(v) sum(!is.na(v)), integer(1))
for (k in names(hits)) hl_log("  key '", k, "': ", hits[[k]], " matches")
best <- names(hits)[which.max(hits)]
hl_log("using '", best, "' (", max(hits), " of ", nrow(E), " rows)")
idx <- candidates[[best]]
matched <- !is.na(idx)
frac <- sum(matched) / max(nrow(E), 1)
hl_log(sum(matched), " of ", nrow(E), " expression rows have coordinates (",
       round(100 * frac, 1), "%)")

# Abort only when NOTHING matched, which means the keys genuinely disagree. A
# partial match is normal and not an error: an expression matrix routinely carries
# genes absent from whichever annotation release is in use, and a fixed minimum
# count would fail on any small or targeted matrix.
if (!any(matched)) {
  hl_stop(
    "no expression row could be located in the GTF",
    fix = paste("expression identifiers and GTF gene_id/gene_name disagree;",
                "set expression.id_column or expression.symbol_column accordingly")
  )
}
if (frac < 0.5) {
  hl_log("WARNING: fewer than half the expression rows have coordinates. ",
         "Check that expression.id_column names the key the GTF uses; genes ",
         "without a position cannot be given a cis window and are excluded.")
}

E <- E[matched, , drop = FALSE]
gene_info <- data.frame(
  gene = rownames(E),
  symbol = symbols[matched],
  chrom = gi$chrom[idx[matched]],
  start = gi$start[idx[matched]],
  end = gi$end[idx[matched]],
  stringsAsFactors = FALSE
)

# --- covariates ---------------------------------------------------------------

hl_section("covariates")

eig <- utils::read.table(I$eigenvec, header = TRUE, comment.char = "",
                         stringsAsFactors = FALSE, check.names = FALSE)
colnames(eig) <- sub("^#", "", colnames(eig))
eig_id <- if ("IID" %in% colnames(eig)) "IID" else colnames(eig)[2]
pc_cols <- grep("^PC[0-9]+$", colnames(eig), value = TRUE)
pc_cols <- utils::head(pc_cols, max(N_PCS, 0))

covariates <- NULL
if (length(pc_cols)) {
  covariates <- as.matrix(eig[match(common, eig[[eig_id]]), pc_cols, drop = FALSE])
  rownames(covariates) <- common
  # Genotype PCs on a near-isogenic cohort can be entirely noise; a constant or
  # all-missing PC would make the design singular, so such columns are dropped.
  keep_pc <- apply(covariates, 2, function(v) {
    !all(is.na(v)) && stats::sd(v, na.rm = TRUE) > 0
  })
  dropped_pc <- pc_cols[!keep_pc]
  if (length(dropped_pc)) {
    hl_log("dropping degenerate genotype PC(s): ", paste(dropped_pc, collapse = ", "))
  }
  covariates <- covariates[, keep_pc, drop = FALSE]
  hl_log("using ", ncol(covariates), " genotype PC(s) as covariates")
} else {
  hl_log("no genotype PCs configured or available; fitting without covariates")
}

# --- variant info and finalise -----------------------------------------------

vi <- seg[match(rownames(D), seg$variant), c("variant", "chrom", "pos"), drop = FALSE]
vi$n_genotypes <- apply(D, 1, function(v) length(unique(v[!is.na(v)])))
vi$maf <- apply(D, 1, function(v) {
  v <- v[!is.na(v)]
  if (!length(v)) return(NA_real_)
  f <- sum(v) / (2 * length(v))
  min(f, 1 - f)
})

bundle$feasible <- TRUE
bundle$dosage <- D
bundle$variant_info <- vi
bundle$expression <- E
bundle$gene_info <- gene_info
bundle$covariates <- covariates
bundle$samples <- meta
bundle$n_samples <- length(common)

saveRDS(bundle, as.character(O$bundle))

note("feasible", TRUE)
note("samples_analysed", length(common))
note("variants_eligible", nrow(D))
note("variants_segregating_within_cell", n_seg)
note("genes_with_coordinates", nrow(E))
note("genotype_pcs_used", if (is.null(covariates)) 0L else ncol(covariates))
note("expression_scale", bundle$scale)
note("median_maf", round(stats::median(vi$maf, na.rm = TRUE), 4))
hl_write(do.call(rbind, report), as.character(O$report))

hl_log("module 07a complete")
