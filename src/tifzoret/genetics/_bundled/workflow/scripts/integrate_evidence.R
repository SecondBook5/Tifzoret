# =============================================================================
# Module 11b — per-gene evidence table and integration verdict
# =============================================================================
# Assembles every line of evidence into one row per gene per contrast, and
# classifies each gene into what can actually be said about it.
#
# WHY COLUMNS AND NOT A SCORE. The evidence classes differ in kind. "This gene sits
# inside a divergent haplotype block" and "this gene is differentially expressed"
# and "a donor strain was identified for its block" are not commensurable
# quantities to be weighted and summed; a composite score would let a strong signal
# in one column mask the absence of another, and would be impossible to argue with.
# Each column stands, and the classification is a stated rule over them.
#
# THE CLASSES, which are the module's actual output:
#
#   BACKGROUND        differentially expressed, and inside a divergent block on a
#                     confounded contrast. Genetic background is a sufficient
#                     explanation; the gene should not be reported as biology.
#   UNRESOLVED        differentially expressed on a confounded contrast but OUTSIDE
#                     every block. The blocks do not explain it, but the contrast is
#                     still confounded by whatever else distinguishes those animals,
#                     so it can be neither dismissed nor claimed. This class is
#                     usually the largest and the most uncomfortable, which is
#                     exactly why it needs a name.
#   INTERPRETABLE     differentially expressed on a contrast module 04 found clean.
#                     Reportable as biology.
#   NOT_DIFFERENTIAL  no expression difference to explain.
#
# UNRESOLVED existing as a first-class category is the point. A pipeline that sorted
# genes into "confounded" and "clean" would force every gene into one or the other
# and would be wrong about most of them.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("evidence integration")

FDR <- as.numeric(P$fdr)

eff <- utils::read.delim(gzfile(as.character(I$gene_effects)), stringsAsFactors = FALSE)
if (!"gene" %in% colnames(eff)) {
  out <- data.frame(status = "not run",
                    reason = "no between-cell gene effects were produced upstream",
                    stringsAsFactors = FALSE)
  for (path in c(O$evidence, O$summary, O$verdict)) hl_write(out, as.character(path))
  hl_log("NOT RUN: no gene effects")
  quit(save = "no", status = 0)
}
eff$usable <- as.logical(eff$usable)
eff <- eff[eff$usable, , drop = FALSE]
hl_log(nrow(eff), " gene-contrast effects")

blocks <- utils::read.delim(as.character(I$blocks), stringsAsFactors = FALSE)
safety <- utils::read.delim(as.character(I$contrast_safety), stringsAsFactors = FALSE)
verdict_in <- utils::read.delim(as.character(I$verdict), stringsAsFactors = FALSE)
loc <- utils::read.delim(as.character(I$localisation), stringsAsFactors = FALSE)

# --- is the gene inside a block for its own contrast? -------------------------

eff$in_divergent_block <- FALSE
eff$block <- NA_character_
# A gene counts as inside a block when it OVERLAPS it, not merely when its start
# falls inside. Overlap is the biologically meaningful test - a gene spanning an
# introgressed boundary carries introgressed sequence - and it is the rule module
# 04 already uses for block_genes.tsv. Using the start position here instead made
# the two tables disagree about the same gene, which is worse than either rule.
if (nrow(blocks) && "chrom" %in% colnames(blocks)) {
  for (k in seq_len(nrow(blocks))) {
    sel <- eff$pair == blocks$pair[k] & eff$chrom == blocks$chrom[k] &
      eff$end >= blocks$start[k] & eff$start <= blocks$end[k]
    eff$in_divergent_block[sel] <- TRUE
    eff$block[sel] <- paste0(blocks$chrom[k], ":",
                             format(blocks$start[k], scientific = FALSE), "-",
                             format(blocks$end[k], scientific = FALSE))
  }
}
hl_log(sum(eff$in_divergent_block), " gene-contrast rows fall inside a block")

# --- is the contrast confounded? ---------------------------------------------
# A contrast is confounded when the pair of cells it compares diverges. Matching
# by cell membership rather than by label, because the safety table names contrasts
# in design terms and the effect table in cell-pair terms.

#: The cells a safety row compares, as a character vector. The column is prose -- "a vs b" for
#: a simple effect and "a, b, c, d" for an interaction -- so it is split rather than searched.
safety_cells <- lapply(strsplit(as.character(safety$cells), "\\s+vs\\s+|\\s*,\\s*"),
                       function(x) trimws(x[nzchar(trimws(x))]))

confounded_pair <- function(pair) {
  parts <- strsplit(pair, "__", fixed = TRUE)[[1]]
  if (length(parts) != 2L) return(NA)
  # EXACTLY THESE TWO CELLS, NOT A SUBSTRING SEARCH. The previous version asked whether both
  # cell names appeared anywhere in the `cells` field and took any() of the matching rows'
  # verdicts. The interaction row lists EVERY cell in the design, so it matched every pair, and
  # its verdict is confounded by definition -- an interaction is a difference of differences, so
  # it inherits the divergence of all four cells. The consequence was that every contrast came
  # back CONFOUNDED, including `dLEC_baseline vs dLEC_tdln`, which the safety table itself calls
  # "interpretable: both cells share genetic background on both evidence classes".
  #
  # That broke the one thing this flag exists to do. A confounder-first engine earns its keep by
  # steering the reader to the usable contrast, and with the flag true everywhere there was
  # nothing to steer to -- the safe contrast was labelled exactly like the unusable ones.
  #
  # Substring matching was also unsafe on its own terms: a cell named "wt" matches "wt_tumour".
  hit <- vapply(safety_cells, function(cs) setequal(cs, parts), logical(1))
  if (!any(hit)) {
    # No two-cell row for this pair: a pair with a called block is confounded by construction,
    # since the block was defined by fixed differences between exactly these two cells.
    rev_pair <- paste(rev(parts), collapse = "__")
    return(any(c(pair, rev_pair) %in% blocks$pair))
  }
  any(as.logical(safety$confounded[hit]), na.rm = TRUE)
}
pair_conf <- vapply(unique(eff$pair), confounded_pair, logical(1))
eff$contrast_confounded <- pair_conf[eff$pair]
for (p in names(pair_conf)) {
  hl_log("  ", p, ": ", ifelse(pair_conf[[p]], "CONFOUNDED", "clean"))
}

# --- optional evidence columns ------------------------------------------------

candidate_path <- if (length(I$candidates)) as.character(I$candidates)[1] else NA_character_
eff$candidate_rank <- NA_integer_
eff$worst_consequence <- NA_character_
if (!is.na(candidate_path) && file.exists(candidate_path)) {
  cand <- utils::read.delim(candidate_path, stringsAsFactors = FALSE)
  if ("gene" %in% colnames(cand) && "rank" %in% colnames(cand)) {
    key <- paste(eff$pair, eff$symbol)
    ckey <- paste(cand$pair, cand$gene)
    idx <- match(key, ckey)
    eff$candidate_rank <- cand$rank[idx]
    eff$worst_consequence <- cand$worst_consequence[idx]
    hl_log(sum(!is.na(idx)), " rows matched a ranked candidate gene")
  }
} else {
  hl_log("no candidate-gene table (module 05 disabled or not run)")
}

strain_path <- if (length(I$strain)) as.character(I$strain)[1] else NA_character_
eff$block_donor_strain <- NA_character_
if (!is.na(strain_path) && file.exists(strain_path)) {
  st <- utils::read.delim(strain_path, stringsAsFactors = FALSE)
  if ("block" %in% colnames(st) && "best_strains" %in% colnames(st)) {
    eff$block_donor_strain <- st$best_strains[match(eff$block, st$block)]
    hl_log(sum(!is.na(eff$block_donor_strain)), " rows carry a donor-strain assignment")
  }
} else {
  hl_log("no strain assignment (module 10 disabled or not run)")
}

# --- classification -----------------------------------------------------------

hl_section("classification")

eff$differential <- !is.na(eff$q_value) & eff$q_value < FDR

eff$class <- ifelse(
  !eff$differential, "NOT_DIFFERENTIAL",
  ifelse(!eff$contrast_confounded, "INTERPRETABLE",
         ifelse(eff$in_divergent_block, "BACKGROUND", "UNRESOLVED")))

eff$class_reason <- c(
  NOT_DIFFERENTIAL = "no expression difference at this FDR",
  INTERPRETABLE = "differential on a contrast with no detected background divergence",
  BACKGROUND = paste("differential, inside a divergent haplotype block, on a",
                     "confounded contrast: genetic background is a sufficient",
                     "explanation"),
  UNRESOLVED = paste("differential on a confounded contrast but outside every",
                     "block: the blocks do not explain it, yet the contrast remains",
                     "confounded by whatever else distinguishes these animals")
)[eff$class]

eff <- eff[order(eff$pair, factor(eff$class,
                                 levels = c("BACKGROUND", "UNRESOLVED",
                                            "INTERPRETABLE", "NOT_DIFFERENTIAL")),
                 eff$q_value), , drop = FALSE]

keep_cols <- c("pair", "cell_a", "cell_b", "gene", "symbol", "chrom", "start",
               "difference", "p_value", "q_value", "differential",
               "in_divergent_block", "block", "block_donor_strain",
               "candidate_rank", "worst_consequence", "contrast_confounded",
               "class", "class_reason")
hl_write(eff[, intersect(keep_cols, colnames(eff)), drop = FALSE],
         as.character(O$evidence),
         params = list(fdr = FDR,
                       effect_source = "linear model on variance-stabilised expression",
                       note = "effects are for integration, not for reporting as DE"))

tab <- table(eff$pair, eff$class)
summary_rows <- list()
for (p in rownames(tab)) {
  row <- as.list(tab[p, , drop = TRUE])
  lr <- loc[loc$pair == p, , drop = FALSE]
  summary_rows[[length(summary_rows) + 1L]] <- data.frame(
    pair = p,
    contrast_confounded = isTRUE(pair_conf[[p]]),
    n_differential = sum(eff$differential[eff$pair == p]),
    n_background = as.integer(row[["BACKGROUND"]] %||% 0L),
    n_unresolved = as.integer(row[["UNRESOLVED"]] %||% 0L),
    n_interpretable = as.integer(row[["INTERPRETABLE"]] %||% 0L),
    enrichment_ratio = if (nrow(lr)) lr$enrichment_ratio[1] else NA_real_,
    localisation_p = if (nrow(lr)) lr$p_empirical[1] else NA_real_,
    stringsAsFactors = FALSE
  )
}
summary_tab <- do.call(rbind, summary_rows)
# The fraction of the differential signal the blocks account for. Reported as a
# fraction of DIFFERENTIAL genes, not of all genes, because that is the quantity a
# reader is deciding about.
summary_tab$frac_explained_by_blocks <- round(
  summary_tab$n_background / pmax(summary_tab$n_differential, 1), 4)
hl_write(summary_tab, as.character(O$summary))
print(summary_tab, row.names = FALSE)

# --- verdict ------------------------------------------------------------------

hl_section("verdict")

patterns <- verdict_in[as.logical(verdict_in$supported), , drop = FALSE]
pattern_text <- if (nrow(patterns)) {
  paste(paste0(patterns$pattern,
               ifelse(is.na(patterns$target), "", paste0(" [", patterns$target, "]"))),
        collapse = "; ")
} else {
  "none"
}

verdict_rows <- list()
verdict_rows[[1]] <- data.frame(
  item = "background_pattern", value = pattern_text,
  detail = "structural patterns module 04 found supported", stringsAsFactors = FALSE
)
verdict_rows[[2]] <- data.frame(
  item = "confounded_contrasts",
  value = paste(summary_tab$pair[summary_tab$contrast_confounded], collapse = "; "),
  detail = "contrasts whose cells differ genetically; not interpretable as biology",
  stringsAsFactors = FALSE
)
clean <- summary_tab$pair[!summary_tab$contrast_confounded]
verdict_rows[[3]] <- data.frame(
  item = "clean_contrasts",
  value = if (length(clean)) paste(clean, collapse = "; ") else "none",
  detail = if (length(clean)) {
    "contrasts with no detected background divergence; reportable"
  } else {
    paste("no contrast is free of background divergence. Littermate controls are",
          "the only reliable remedy; masking the blocks does not suffice unless",
          "localisation shows the difference is confined to them")
  },
  stringsAsFactors = FALSE
)
for (i in seq_len(nrow(summary_tab))) {
  lr_ratio <- summary_tab$enrichment_ratio[i]
  lr_p <- summary_tab$localisation_p[i]
  verdict_rows[[length(verdict_rows) + 1L]] <- data.frame(
    item = paste0("localisation:", summary_tab$pair[i]),
    value = if (is.na(lr_ratio) || is.na(lr_p)) "not estimable" else {
      sprintf("enrichment %.2f, empirical p %.4g", lr_ratio, lr_p)
    },
    # Both values must be non-missing before either is compared: an if() on NA is an
    # error, not FALSE, so a partially estimable localisation aborted the verdict.
    detail = if (!is.na(lr_p) && !is.na(lr_ratio) && lr_p < 0.05 && lr_ratio > 1) {
      sprintf(paste("the blocks account for %.0f%% of the differential genes and",
                    "the largest effects concentrate in them beyond the rotation",
                    "null: background at these loci substantially explains this",
                    "contrast"),
              100 * summary_tab$frac_explained_by_blocks[i])
    } else if (is.na(lr_ratio) || is.na(lr_p)) {
      sprintf(paste("localisation was not estimable for this contrast (no gene fell",
                    "inside a block, or the rotation null produced no valid draws);",
                    "the blocks contain %.0f%% of the differential genes"),
              100 * summary_tab$frac_explained_by_blocks[i])
    } else {
      sprintf(paste("the blocks contain %.0f%% of the differential genes and show",
                    "no concentration beyond the rotation null: they do not",
                    "explain this contrast, which leaves %d genes unresolved"),
              100 * summary_tab$frac_explained_by_blocks[i],
              summary_tab$n_unresolved[i])
    },
    stringsAsFactors = FALSE
  )
}

verdict <- do.call(rbind, verdict_rows)
hl_write(verdict, as.character(O$verdict))
for (i in seq_len(nrow(verdict))) {
  hl_log(verdict$item[i], ": ", verdict$value[i])
  hl_log("    ", verdict$detail[i])
}

hl_log("module 11b complete")
