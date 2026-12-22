# =============================================================================
# Module 03 — genotype QC report and feasibility gate
# =============================================================================
# Consumes the PLINK metrics produced by 03_genotype_qc.smk and answers three
# questions, the third of which governs whether two later modules run at all:
#
#   1. Is every sample usable?           call rate, heterozygosity, sex
#   2. Is the cohort structured as the design claims?
#                                        genotype PCA, kinship, mito haplotype
#   3. What do these genotypes make possible?
#                                        heterozygous site count  -> ASE
#                                        within-cell segregation  -> QTL
#
# Question 3 is the reason this script exists. A cohort of near-isogenic animals
# may contain no heterozygous sites and no variant that segregates inside any
# design cell. That is not a small effect size to be reported cautiously; it
# means the estimand is undefined. Writing that verdict to a file the downstream
# rules must read is what stops the pipeline manufacturing empty results.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("genotype QC report")

# --- inputs ------------------------------------------------------------------

hl_assert_files(c(I$bim, I$fam, I$smiss, I$vmiss, I$eigenvec, I$eigenval,
                  I$sex, I$mito, I$samples))

samples <- hl_read_samples(I$samples)
bim <- utils::read.table(I$bim, header = FALSE, stringsAsFactors = FALSE,
                         col.names = c("chrom", "id", "cm", "pos", "a1", "a2"))
fam <- utils::read.table(I$fam, header = FALSE, stringsAsFactors = FALSE)
n_variants <- nrow(bim)
n_samples <- nrow(fam)

hl_log("variants: ", n_variants, "   samples: ", n_samples)

if (n_variants == 0L) {
  hl_stop(
    "the filtered VCF yielded zero variants",
    fix = paste(
      "relax variants.filter in the analysis config; the most common cause is",
      "max_missing_rate being stricter than a cohort with line-specific loci allows"
    )
  )
}
if (n_samples != nrow(samples)) {
  hl_log("note: PLINK has ", n_samples, " samples, sheet has ", nrow(samples))
}

read_plink <- function(path, what) {
  df <- utils::read.table(path, header = TRUE, comment.char = "",
                          stringsAsFactors = FALSE, check.names = FALSE)
  colnames(df) <- sub("^#", "", colnames(df))
  hl_log("read ", what, ": ", nrow(df), " rows")
  df
}

smiss <- read_plink(I$smiss, "sample missingness")
vmiss <- read_plink(I$vmiss, "variant missingness")
eigenvec <- read_plink(I$eigenvec, "eigenvectors")
eigenval <- utils::read.table(I$eigenval, header = FALSE)$V1
sex_tab <- read_plink(I$sex, "sex check")
mito_tab <- read_plink(I$mito, "mito haplotype")

# An empty --het file is a MISSING MEASUREMENT, not a finding of zero heterozygosity.
# It was previously commented as the latter, and the difference is not academic: on the
# real cohort plink emitted no rows at all (its log: "Ignoring --read-freq since no command
# would use the frequencies"), the else branch below then wrote n_het = 0 for all 18
# samples, and per_sample_qc.tsv -- a published table -- asserted a completely homozygous
# cohort. The same script computes heterozygosity independently from the dosage matrix
# further down and gets ~8%, which is the figure module 03 uses to REFUSE ASE. So the two
# halves of one script disagreed, and the half a reader sees was the wrong one.
het <- if (file.info(I$het)$size > 60) read_plink(I$het, "heterozygosity") else NULL
kin <- if (file.info(I$kinship)$size > 80) read_plink(I$kinship, "kinship") else NULL


# --- per-sample table --------------------------------------------------------

hl_section("per-sample QC")

id_col <- if ("IID" %in% colnames(smiss)) "IID" else colnames(smiss)[2]
per_sample <- data.frame(
  sample = as.character(smiss[[id_col]]),
  n_missing = smiss$MISSING_CT,
  n_obs = smiss$OBS_CT,
  stringsAsFactors = FALSE
)
per_sample$call_rate <- 1 - per_sample$n_missing / pmax(per_sample$n_obs, 1)

if (!is.null(het)) {
  het_id <- if ("IID" %in% colnames(het)) "IID" else colnames(het)[2]
  # PLINK reports observed and expected homozygote counts; heterozygotes are the
  # difference, which is what an allele-specific analysis actually needs.
  per_sample$n_het <- (het$OBS_CT - het$`O(HOM)`)[match(per_sample$sample, het[[het_id]])]
  per_sample$inbreeding_f <- het$F[match(per_sample$sample, het[[het_id]])]
} else {
  # NA, not 0. Zero is a measurement; this is the absence of one, and writing 0 asserts
  # something the data does not support -- the same conflation that made a figure report
  # 637 measured zeros as missing data elsewhere in this project.
  per_sample$n_het <- NA_integer_
  per_sample$inbreeding_f <- NA_real_
  hl_log("WARNING: PLINK produced no heterozygosity output, so n_het and inbreeding_f are ",
         "NA rather than 0. Per-sample heterozygosity is unavailable in this table; the ",
         "cohort-level rate computed from the dosage matrix below is unaffected and is what ",
         "the ASE feasibility gate uses.")
}

# attach design factors so the report is interpretable without a second lookup
factor_cols <- setdiff(colnames(samples),
                       c("sample", "fastq_1", "fastq_2", "bam", "bai"))
per_sample <- merge(per_sample, samples[, c("sample", factor_cols), drop = FALSE],
                    by = "sample", all.x = TRUE, sort = FALSE)

if (length(P$group_by)) {
  missing_gb <- setdiff(P$group_by, colnames(per_sample))
  if (length(missing_gb)) {
    hl_stop("design.group_by names columns absent from the sample sheet: ",
            paste(missing_gb, collapse = ", "),
            fix = "add the column, or correct design.group_by")
  }
  per_sample$cell <- apply(per_sample[, P$group_by, drop = FALSE], 1,
                           paste, collapse = "_")
} else {
  per_sample$cell <- "all"
}

# infer sex from X heterozygosity, which requires no reference panel
if (nrow(sex_tab)) {
  x_rows <- sex_tab[grepl("X$", sex_tab$contig), , drop = FALSE]
  y_rows <- sex_tab[grepl("Y$", sex_tab$contig), , drop = FALSE]
  per_sample$x_het_rate <- suppressWarnings(
    as.numeric(x_rows$het_rate[match(per_sample$sample, x_rows$sample)]))
  per_sample$y_called <- y_rows$n_called[match(per_sample$sample, y_rows$sample)]
  per_sample$inferred_sex <- ifelse(
    is.na(per_sample$x_het_rate), NA_character_,
    ifelse(per_sample$x_het_rate < 0.05, "male", "female"))
}
if (nrow(mito_tab)) {
  per_sample$mito_nonref_rate <- suppressWarnings(
    as.numeric(mito_tab$nonref_rate[match(per_sample$sample, mito_tab$sample)]))
}

low_call <- per_sample$sample[per_sample$call_rate < P$min_call_rate]
if (length(low_call)) {
  hl_log("WARNING: ", length(low_call), " sample(s) below call rate ",
         P$min_call_rate, ": ", paste(low_call, collapse = ", "))
}

hl_write(per_sample, O$per_sample,
         params = list(min_call_rate = P$min_call_rate,
                       het_expectation = P$het_expectation))


# --- within-cell segregation -------------------------------------------------
# The QTL gate. Read genotypes once and ask, per variant, whether any design
# cell contains more than one genotype. Variants failing this are collinear with
# cell membership and are recorded as such rather than silently tested.

hl_section("within-cell segregation")

hl_require_bcftools <- hl_which("bcftools")
gt_raw <- hl_capture(
  hl_require_bcftools,
  c("query", "-f", "%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT]\\n", I$vcf),
  "genotypes"
)
vcf_samples <- hl_capture(hl_require_bcftools, c("query", "-l", I$vcf),
                          "VCF sample names")

if (!length(gt_raw)) {
  hl_stop("no genotypes could be read from ", I$vcf,
          fix = "confirm the VCF contains sample columns and FORMAT/GT")
}

parts <- strsplit(gt_raw, "\t", fixed = TRUE)
n_field <- length(vcf_samples) + 4L
ok <- lengths(parts) == n_field
if (!all(ok)) {
  hl_log("dropping ", sum(!ok), " malformed genotype line(s)")
  parts <- parts[ok]
}

gt <- do.call(rbind, parts)
hl_assert_dim(gt, ncol = n_field, what = "genotype matrix")

variant_id <- paste(gt[, 1], gt[, 2], gt[, 3], gt[, 4], sep = ":")
calls <- gt[, 5:n_field, drop = FALSE]
colnames(calls) <- vcf_samples

# Normalise phasing, then collapse to dosage. Anything else is a no-call.
calls[] <- gsub("|", "/", calls, fixed = TRUE)
dosage <- matrix(NA_integer_, nrow = nrow(calls), ncol = ncol(calls),
                 dimnames = list(variant_id, colnames(calls)))
dosage[calls == "0/0"] <- 0L
dosage[calls == "0/1" | calls == "1/0"] <- 1L
dosage[calls == "1/1"] <- 2L

hl_log("dosage matrix: ", nrow(dosage), " variants x ", ncol(dosage), " samples")

cell_of <- per_sample$cell[match(colnames(dosage), per_sample$sample)]
if (anyNA(cell_of)) {
  hl_stop("VCF sample(s) absent from the sample sheet: ",
          paste(colnames(dosage)[is.na(cell_of)], collapse = ", "),
          fix = "the variants module reheaders to sheet names; re-run it")
}

segregates <- apply(dosage, 1, hl_segregates_within,
                    groups = cell_of, min_n = P$min_group_n)
n_seg <- sum(segregates, na.rm = TRUE)
hl_log(n_seg, " of ", nrow(dosage), " variants segregate within at least one cell")

seg_tab <- data.frame(
  variant = variant_id,
  chrom = gt[, 1],
  pos = as.integer(gt[, 2]),
  segregates_within_cell = segregates,
  n_called = rowSums(!is.na(dosage)),
  n_het = rowSums(dosage == 1L, na.rm = TRUE),
  stringsAsFactors = FALSE
)
hl_write(seg_tab, O$segregating,
         params = list(min_group_n = P$min_group_n,
                       group_by = paste(P$group_by, collapse = "+")))


# --- feasibility gate --------------------------------------------------------

hl_section("feasibility")

total_het <- sum(dosage == 1L, na.rm = TRUE)
het_per_sample <- if (nrow(dosage)) colSums(dosage == 1L, na.rm = TRUE) else integer(0)
called_per_sample <- if (nrow(dosage)) colSums(!is.na(dosage)) else integer(0)
max_sample_het <- if (length(het_per_sample)) max(het_per_sample) else 0L
het_rate <- if (sum(called_per_sample) > 0L) {
  sum(het_per_sample) / sum(called_per_sample)
} else {
  NA_real_
}
hl_log("cohort heterozygous rate among called genotypes: ",
       ifelse(is.na(het_rate), "NA", sprintf("%.4f", het_rate)))

# A count threshold alone is not a sufficient gate. In an inbred line, apparent
# heterozygosity is produced far more often by paralogous mismapping, RNA
# editing, and low-depth sequencing error than by genuine allelic difference.
# Allele-specific expression computed on such sites measures cross-mapping
# between gene-family members, not allelic imbalance — and it does so while
# looking entirely well-behaved. So an inbred cohort whose het rate is
# implausibly high FAILS the gate rather than passing it: a high number is
# evidence of artefact, not of feasibility.
INBRED_MAX_HET_RATE <- 0.02
inbred_declared <- identical(P$het_expectation, "inbred")
het_implausible <- inbred_declared && !is.na(het_rate) && het_rate > INBRED_MAX_HET_RATE

ase_ok <- max_sample_het >= P$min_het && !het_implausible
qtl_ok <- n_seg >= 1L

ase_reason <- if (het_implausible) {
  sprintf(paste("heterozygous rate is %.1f%% of called genotypes, far above the %.0f%%",
                "expected for het_expectation='inbred'. In an inbred line this",
                "indicates paralogous mismapping, RNA editing or low-depth error",
                "rather than true heterozygosity; ASE on such sites would quantify",
                "cross-mapping between gene-family members, not allelic imbalance.",
                "ASE is refused. To proceed, re-align from reads with WASP",
                "(input_mode: fastq) and restrict to sites that survive",
                "simulation-based mapping-bias filtering."),
          100 * het_rate, 100 * INBRED_MAX_HET_RATE)
} else if (ase_ok) {
  sprintf(paste("%d heterozygous sites in the best-covered sample (threshold %d),",
                "at a cohort het rate of %.2f%% consistent with",
                "het_expectation='%s'"),
          max_sample_het, P$min_het, 100 * het_rate, P$het_expectation)
} else {
  sprintf(paste("only %d heterozygous sites in the best-covered sample, below the",
                "threshold of %d. With het_expectation='%s' this is the expected",
                "result: allele-specific expression is undefined without two",
                "alleles in the same animal, so it is refused rather than",
                "attempted."),
          max_sample_het, P$min_het, P$het_expectation)
}

qtl_reason <- if (qtl_ok) {
  sprintf(paste("%d variant(s) segregate within a design cell and can support",
                "association independent of cell membership"), n_seg)
} else {
  paste("no variant segregates within any design cell. Every variant is fixed",
        "different between cells and therefore collinear with cell membership;",
        "an association test would restate the group difference rather than",
        "discover a QTL. Cis and response QTL are refused.")
}

feasibility <- data.frame(
  module = c("ase", "qtl"),
  feasible = c(ase_ok, qtl_ok),
  reason = c(ase_reason, qtl_reason),
  stringsAsFactors = FALSE
)
hl_write(feasibility, O$feasibility,
         params = list(min_het_sites_for_ase = P$min_het,
                       min_genotype_group_n = P$min_group_n))

for (i in seq_len(nrow(feasibility))) {
  hl_log(toupper(feasibility$module[i]), ": ",
         ifelse(feasibility$feasible[i], "FEASIBLE", "NOT FEASIBLE"),
         " - ", feasibility$reason[i])
}


# --- cohort summary ----------------------------------------------------------

var_pct <- function(k) 100 * eigenval[k] / sum(eigenval)
kin_max <- if (!is.null(kin) && nrow(kin)) max(kin$KINSHIP, na.rm = TRUE) else NA_real_

summary_tab <- data.frame(
  metric = c(
    "samples", "variants",
    "median_call_rate", "min_call_rate",
    "total_heterozygous_genotypes", "max_heterozygous_sites_per_sample",
    "median_heterozygous_sites_per_sample", "cohort_het_rate",
    "het_rate_plausible_for_expectation",
    "variants_segregating_within_cell", "fraction_segregating_within_cell",
    "pc1_variance_pct", "pc2_variance_pct",
    "max_pairwise_kinship",
    "design_cells", "samples_below_call_rate_threshold"
  ),
  value = c(
    n_samples, n_variants,
    round(stats::median(per_sample$call_rate), 4),
    round(min(per_sample$call_rate), 4),
    total_het, max_sample_het,
    round(stats::median(het_per_sample), 1),
    round(het_rate, 5), as.integer(!het_implausible),
    n_seg, round(n_seg / max(nrow(dosage), 1), 5),
    if (length(eigenval) >= 1) round(var_pct(1), 2) else NA_real_,
    if (length(eigenval) >= 2) round(var_pct(2), 2) else NA_real_,
    round(kin_max, 4),
    length(unique(per_sample$cell)),
    length(low_call)
  ),
  stringsAsFactors = FALSE
)
hl_write(summary_tab, O$summary)
print(summary_tab, row.names = FALSE)

hl_log("module 03 complete")
