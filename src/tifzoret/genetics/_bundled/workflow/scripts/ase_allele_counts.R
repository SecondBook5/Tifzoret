# =============================================================================
# Module 06a — allele counts at heterozygous sites
# =============================================================================
# Reads FORMAT/AD from the joint call set and keeps the genotype-site combinations
# that can support an allelic test at all.
#
# THE GATE IS READ FIRST AND IS NOT ADVISORY. Module 03 measured whether the cohort's
# heterozygosity is consistent with its declared zygosity expectation. In an inbred
# line an implausibly high heterozygous rate means paralogous mismapping and RNA
# editing rather than allelic difference, and allele counts at such sites quantify
# cross-mapping between gene-family members while looking entirely well behaved. If
# the gate is closed this module writes its reason and stops, because a plausible
# wrong answer is worse than none.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))
I <- snakemake@input; O <- snakemake@output; P <- snakemake@params

hl_section("allele counts")

MIN_TOTAL <- as.integer(P$min_total)
MIN_ALLELE <- as.integer(P$min_allele)
group_by <- as.character(P$group_by)

write_refusal <- function(reason) {
  out <- data.frame(status = "not run", reason = reason, stringsAsFactors = FALSE)
  gz <- gzfile(as.character(O$counts), "w")
  utils::write.table(out, gz, sep = "\t", quote = FALSE, row.names = FALSE)
  close(gz)
  hl_write(out, as.character(O$report))
  hl_log("NOT RUN: ", reason)
}

feas <- utils::read.delim(as.character(I$feasibility), stringsAsFactors = FALSE)
feas$feasible <- as.logical(feas$feasible)
row <- feas[feas$module == "ase", , drop = FALSE]
if (nrow(row) && !isTRUE(row$feasible[1])) {
  write_refusal(paste0("module 03 refused ASE: ", row$reason[1]))
  quit(save = "no", status = 0)
}

samples <- hl_read_samples(I$samples)
if (length(group_by)) {
  samples$cell <- apply(samples[, group_by, drop = FALSE], 1, paste, collapse = "_")
} else {
  samples$cell <- "all"
}

# ARE THESE COUNTS CORRECTED FOR REFERENCE-MAPPING BIAS? Now: yes, when a WASP pass ran, and
# stated either way rather than inferred.
#
# WHAT WAS WRONG BEFORE, TWICE OVER. The first version set `wasp_corrected <- TRUE` whenever
# the WASP BAM directory was non-empty, and `ase_test.R` then reported that mapping bias "was
# tested for" about counts that had never been corrected -- on every fastq run, because
# `align.wasp: true` is the shipped default. That was replaced with a hard `FALSE`, which was
# honest and left the correction unimplemented: module 01 paid for a second alignment pass,
# STAR wrote a `vW` tag on every read, and nothing read it. Counts still came from FORMAT/AD in
# the joint call set, which module 02 derives from the FIRST-PASS alignments.
#
# WHY IT MATTERS HERE SPECIFICALLY. A read carrying the non-reference allele has one extra
# mismatch, so it aligns marginally worse and is lost marginally more often. That pushes the
# reference fraction up at precisely the heterozygous sites allele-specific expression is
# measured at -- the systematic error ASE is most exposed to, and one that looks like a real
# allelic imbalance.
#
# Module 06's `ase_wasp_pileup` now recounts each sample's heterozygous sites from its
# WASP-filtered BAM, keeping only reads STAR tagged `vW:i:1`. If those tables are present they
# are authoritative; if not, FORMAT/AD is used and the output says the counts are uncorrected.
# The flag is derived from whether the COUNTS were replaced, not from whether a directory
# exists, so it cannot drift from the fact again.
wasp_dir <- as.character(P$wasp_bam_dir)
wasp_bams_present <- dir.exists(wasp_dir) &&
  length(list.files(wasp_dir, pattern = "\\.bam$")) > 0
wasp_count_dir <- if (length(P$wasp_count_dir)) as.character(P$wasp_count_dir) else NA_character_
wasp_files <- if (!is.na(wasp_count_dir) && dir.exists(wasp_count_dir)) {
  list.files(wasp_count_dir, pattern = "\\.tsv\\.gz$", full.names = TRUE)
} else {
  character(0)
}
hl_log("WASP alignment pass: ", ifelse(wasp_bams_present, "ran", "did not run"),
       "; per-sample WASP count tables found: ", length(wasp_files))

#' Read the WASP-filtered counts, one file per sample, keyed by the file's basename.
read_wasp_counts <- function(paths) {
  out <- list()
  for (f in paths) {
    sm <- sub("\\.tsv\\.gz$", "", basename(f))
    d <- try(utils::read.delim(gzfile(f), stringsAsFactors = FALSE), silent = TRUE)
    if (inherits(d, "try-error") || !nrow(d) ||
        !all(c("chrom", "pos", "ref_count", "alt_count") %in% colnames(d))) {
      hl_log("  ", sm, ": no usable WASP counts, falling back to FORMAT/AD for this sample")
      next
    }
    d$sample <- sm
    out[[length(out) + 1L]] <- d[, c("sample", "chrom", "pos", "ref_count", "alt_count")]
  }
  if (!length(out)) NULL else do.call(rbind, out)
}
wasp_counts <- if (length(wasp_files)) read_wasp_counts(wasp_files) else NULL

bcftools <- hl_which("bcftools")
vcf_samples <- hl_capture(bcftools, c("query", "-l", I$vcf), "VCF sample names")
fmt <- "%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT,%AD]\\n"
# A SITE-LEVEL FILTER, NOT A FORMAT-LEVEL ONE. `-i 'GT="het"'` is a per-sample expression, and
# combined with the `[...]` loop in the format string bcftools emits ONLY the samples that
# satisfy it -- so a site heterozygous in four of six animals produced eight tab fields where the
# parser below expects one per VCF sample. Every row was then discarded by the field-count check,
# `parts` came back empty, and the whole thing died on `strsplit(col, ...): non-character
# argument`. COUNT(GT="het")>0 asks the same question of the SITE and leaves the columns aligned.
#
# This path had never run. The toy fixture is inbred, so module 03 refused ASE before reaching
# here on every test that has ever executed, and the defect sat behind that refusal.
raw <- hl_capture(bcftools, c("query", "-i", "COUNT(GT=\"het\")>0", "-f", fmt, I$vcf),
                  "heterozygous sites")
hl_log(length(raw), " sites with at least one heterozygous genotype")

if (!length(raw)) {
  write_refusal("no heterozygous genotypes remain after filtering")
  quit(save = "no", status = 0)
}

parts <- strsplit(raw, "\t", fixed = TRUE)
nf <- length(vcf_samples) + 4L
n_bad <- sum(lengths(parts) != nf)
parts <- parts[lengths(parts) == nf]
# REFUSE RATHER THAN PARSE NOTHING. Dropping malformed rows silently is what turned a format
# mismatch into an unrelated error twelve lines later; if the query has stopped emitting one
# field per sample, that is a broken assumption and not a data condition to be tolerated.
if (n_bad) {
  hl_log("WARNING: ", n_bad, " of ", length(raw), " rows did not carry ", nf,
         " fields (4 site columns + one per VCF sample)")
}
if (!length(parts)) {
  hl_stop(sprintf(paste0("no row from bcftools carried the expected %d fields; all %d were ",
                         "malformed"), nf, length(raw)),
          fix = paste("the query emits one field per sample in the VCF. A FORMAT-level -i",
                      "expression makes bcftools emit only matching samples, which breaks",
                      "that. Use a site-level expression such as COUNT(GT=\"het\")>0."))
}
m <- do.call(rbind, parts)

rows <- list()
for (j in seq_along(vcf_samples)) {
  col <- m[, 4L + j]
  f <- strsplit(col, ",", fixed = TRUE)
  gt <- vapply(f, function(x) gsub("|", "/", x[1], fixed = TRUE), character(1))
  ref <- suppressWarnings(as.integer(vapply(f, function(x) x[2] %||% NA_character_, character(1))))
  alt <- suppressWarnings(as.integer(vapply(f, function(x) x[3] %||% NA_character_, character(1))))
  het <- gt %in% c("0/1", "1/0") & !is.na(ref) & !is.na(alt)
  if (!any(het)) next
  rows[[length(rows) + 1L]] <- data.frame(
    sample = vcf_samples[j],
    chrom = m[het, 1], pos = as.integer(m[het, 2]),
    ref_allele = m[het, 3], alt_allele = m[het, 4],
    ref_count = ref[het], alt_count = alt[het],
    stringsAsFactors = FALSE
  )
}
if (!length(rows)) {
  write_refusal("no heterozygous genotype carried usable allele depths")
  quit(save = "no", status = 0)
}

ac <- do.call(rbind, rows)

# THE GENOTYPES STAY, THE DEPTHS ARE REPLACED. Which sites are heterozygous was decided by
# module 02 and is not revisited here -- only the read counts behind each of those calls are
# taken from the unbiased alignments instead of from FORMAT/AD. A site the WASP pileup did not
# reach (no surviving read over it) keeps its original counts and is recorded as uncorrected,
# because dropping it would bias the set toward well-covered sites.
wasp_corrected <- FALSE
n_replaced <- 0L
if (!is.null(wasp_counts)) {
  k_ac <- paste(ac$sample, ac$chrom, ac$pos)
  k_wa <- paste(wasp_counts$sample, wasp_counts$chrom, wasp_counts$pos)
  hit <- match(k_ac, k_wa)
  ok <- !is.na(hit) &
    (wasp_counts$ref_count[hit] + wasp_counts$alt_count[hit]) > 0
  ok[is.na(ok)] <- FALSE
  if (any(ok)) {
    ac$ref_count[ok] <- wasp_counts$ref_count[hit[ok]]
    ac$alt_count[ok] <- wasp_counts$alt_count[hit[ok]]
    n_replaced <- sum(ok)
    wasp_corrected <- TRUE
  }
  hl_log(n_replaced, " of ", nrow(ac),
         " site-sample counts replaced with WASP-filtered depths")
  if (n_replaced < nrow(ac)) {
    hl_log("  the remaining ", nrow(ac) - n_replaced,
           " had no surviving read over the site and keep their FORMAT/AD depths")
  }
}
ac$total <- ac$ref_count + ac$alt_count
ac$ref_fraction <- ac$ref_count / pmax(ac$total, 1)
ac$cell <- samples$cell[match(ac$sample, samples$sample)]
#: Per row, so a partially corrected set is not reported as wholly corrected.
ac$wasp_corrected <- if (is.null(wasp_counts)) FALSE else
  !is.na(match(paste(ac$sample, ac$chrom, ac$pos),
               paste(wasp_counts$sample, wasp_counts$chrom, wasp_counts$pos)))
hl_log("counts corrected for reference-mapping bias: ",
       if (wasp_corrected) sprintf("YES for %d of %d site-sample pairs", n_replaced, nrow(ac))
       else "NO -- these come from the joint call set, which is derived from first-pass alignments")
n_all <- nrow(ac)

keep <- ac$total >= MIN_TOTAL &
  pmin(ac$ref_count, ac$alt_count) >= MIN_ALLELE
ac <- ac[keep, , drop = FALSE]
hl_log(nrow(ac), " of ", n_all, " heterozygous genotypes pass depth >= ", MIN_TOTAL,
       " and minor-allele count >= ", MIN_ALLELE)

gz <- gzfile(as.character(O$counts), "w")
utils::write.table(ac, gz, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)

report <- data.frame(
  metric = c("het_genotypes_read", "het_genotypes_retained", "sites", "samples",
             "mean_total_depth", "mean_ref_fraction", "fraction_wasp_corrected",
             "wasp_bams_present"),
  value = c(n_all, nrow(ac), length(unique(paste(ac$chrom, ac$pos))),
            length(unique(ac$sample)), round(mean(ac$total), 2),
            round(mean(ac$ref_fraction), 4),
            # Guarded: mean() over the RETAINED rows is NaN when the depth filter keeps none,
            # and a metric that reads NaN tells a reader nothing about whether the correction
            # ran. Zero retained rows means zero corrected retained rows.
            if (nrow(ac)) round(mean(ac$wasp_corrected), 4) else 0,
            as.integer(wasp_bams_present)),
  stringsAsFactors = FALSE
)
hl_write(report, as.character(O$report),
         params = list(min_total_count = MIN_TOTAL, min_allele_count = MIN_ALLELE,
                       wasp_corrected = wasp_corrected,
                       wasp_bams_present = wasp_bams_present))
print(report, row.names = FALSE)

# A cohort-wide mean reference fraction above 0.5 is the signature of
# reference-mapping bias, and is worth stating numerically whether or not WASP ran.
hl_log("cohort mean reference fraction: ", round(mean(ac$ref_fraction), 4),
       " (0.5 expected without mapping bias)")
hl_log("module 06a complete")
