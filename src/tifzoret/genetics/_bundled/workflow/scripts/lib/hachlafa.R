# =============================================================================
# Hachlafa — shared R library
# =============================================================================
# House style, enforced by these helpers rather than restated per script:
#
#   1. FAIL EARLY, AND SAY HOW TO FIX IT. Every abort names the offending object
#      or path and follows with a "Fix:" line. A stack trace tells you where the
#      code broke; it does not tell you what to do next.
#   2. RECORD WHICH BINARY RAN. Tool version and the exact command line go into
#      the log, so a result can be reproduced or blamed on a version months on.
#   3. ASSERT SHAPE. Matrix dimensions and required columns are checked at every
#      handoff, because a silently transposed matrix produces plausible numbers.
#   4. WRITE PROVENANCE ALONGSIDE RESULTS. Every table is accompanied by the
#      parameters that produced it.
#
# Source with:  source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))
# =============================================================================


# --- log capture -------------------------------------------------------------
# Snakemake redirects a rule's `log:` automatically for `shell:` directives but NOT
# for `script:` directives - an R script's output goes to the parent's stderr, which
# for a background run goes nowhere. The result is a failed rule reporting
# "message: None" against an empty log file, which is the worst possible
# diagnostic. Capturing it here means every script writes to its declared log
# without any per-script boilerplate to forget.
.hl_log_con <- NULL

hl_capture_log <- function() {
  sm <- tryCatch(get("snakemake", envir = globalenv()), error = function(e) NULL)
  if (is.null(sm) || !methods::.hasSlot(sm, "log")) return(invisible(FALSE))
  paths <- tryCatch(as.character(unlist(sm@log)), error = function(e) character())
  paths <- paths[nzchar(paths)]
  if (!length(paths)) return(invisible(FALSE))

  dir.create(dirname(paths[1]), recursive = TRUE, showWarnings = FALSE)
  con <- file(paths[1], open = "at")
  .hl_log_con <<- con
  # Both streams, so hl_log() output and R's own error messages land together and
  # in order.
  sink(con, type = "message")
  sink(con, type = "output", append = TRUE)
  # Restore on exit however the script ends, so a failure still flushes.
  reg.finalizer(globalenv(), function(...) {
    try(
      {
        sink(type = "message")
        sink(type = "output")
        close(con)
      },
      silent = TRUE
    )
  }, onexit = TRUE)
  invisible(TRUE)
}


# --- messaging ---------------------------------------------------------------

#' Abort with an actionable message
#'
#' @param ... Parts of the problem description, concatenated.
#' @param fix A single sentence telling the caller what to do about it.
hl_stop <- function(..., fix = NULL) {
  msg <- paste0(...)
  if (!is.null(fix)) msg <- paste0(msg, "\n  Fix: ", fix)
  stop(msg, call. = FALSE)
}

#' Emit a timestamped progress line to stderr
hl_log <- function(...) {
  cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "", file = stderr())
}

#' Emit a section banner, so long logs remain navigable
hl_section <- function(title) {
  bar <- strrep("=", max(0, 74 - nchar(title)))
  cat("\n== ", title, " ", bar, "\n", sep = "", file = stderr())
}


# --- assertions --------------------------------------------------------------

#' Require that files exist
#'
#' @param paths Character vector of paths.
#' @param what Human-readable description used in the abort message.
#' @param fix Remedy sentence.
#' @return The paths, invisibly, so calls can be chained.
hl_assert_files <- function(paths, what = "input file", fix = NULL) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    hl_stop(
      "missing ", what, ifelse(length(missing) > 1, "s", ""), ":\n  ",
      paste(missing, collapse = "\n  "),
      fix = fix %||% "check the path, and that the rule producing it ran"
    )
  }
  invisible(paths)
}

#' Require that a data frame carries specific columns
hl_assert_cols <- function(df, cols, what = "table") {
  absent <- setdiff(cols, colnames(df))
  if (length(absent)) {
    hl_stop(
      what, " is missing required column(s): ", paste(absent, collapse = ", "),
      "\n  observed columns: ", paste(colnames(df), collapse = ", "),
      fix = "confirm the upstream tool version writes these columns"
    )
  }
  invisible(df)
}

#' Require exact dimensions
#'
#' Guards the single most costly silent error in matrix work: a transposed
#' result, which produces numbers of entirely plausible magnitude.
hl_assert_dim <- function(x, nrow = NULL, ncol = NULL, what = "matrix") {
  if (!is.null(nrow) && nrow(x) != nrow) {
    hl_stop(
      what, " has ", nrow(x), " rows, expected ", nrow,
      fix = "check whether the matrix needs transposing"
    )
  }
  if (!is.null(ncol) && ncol(x) != ncol) {
    hl_stop(
      what, " has ", ncol(x), " columns, expected ", ncol,
      fix = "check whether the matrix needs transposing"
    )
  }
  invisible(x)
}

`%||%` <- function(a, b) if (is.null(a)) b else a


# --- external tools ----------------------------------------------------------

#' Locate an executable, aborting with installation guidance if absent
hl_which <- function(bin, package = NULL) {
  path <- Sys.which(bin)[[1]]
  if (!nzchar(path)) {
    hl_stop(
      "executable not found on PATH: ", bin,
      fix = paste0(
        "install it, e.g. micromamba install -c conda-forge -c bioconda ",
        package %||% bin
      )
    )
  }
  path
}

#' Run an external tool, logging its version and exact command line
#'
#' @param bin Executable name or path.
#' @param args Character vector of arguments.
#' @param version_args Arguments that elicit a version string.
#' @param echo Whether to print the tool's own output.
#' @param expect Paths the tool must have created; checked on return.
#' @return The captured output, invisibly.
#' Run a tool and capture its standard output, with every argument shell-quoted
#'
#' `system2()` pastes its arguments into a single command line and quotes nothing, so a
#' path containing a space or a parenthesis is split by the shell before the tool sees
#' it. The failure mode is the dangerous one: the tool reports an empty or partial input
#' rather than an error, and the analysis proceeds on nothing. Real delivery directories
#' contain both characters, being routinely named after the experiment in prose -- so
#' quoting is not a defensive nicety here.
#'
#' Arguments are quoted exactly once. Callers must therefore pass values raw, including
#' bcftools format strings; wrapping them in `shQuote()` first would quote them twice.
#'
#' @param bin Executable name or path.
#' @param args Character vector of arguments, unquoted.
#' @param what Label used in an error message.
#' @return Character vector of standard-output lines.
hl_capture <- function(bin, args, what = NULL) {
  path <- if (file.exists(bin)) bin else hl_which(bin)
  quoted <- vapply(as.character(args), shQuote, character(1), USE.NAMES = FALSE)
  # stderr = "" sends the tool's diagnostics to this process's stderr, which the rule's
  # log redirect captures. Discarding it (stderr = FALSE) would throw away exactly the
  # message needed when a tool fails, which is the mistake `hl_capture_log` exists to
  # prevent elsewhere.
  out <- suppressWarnings(
    system2(path, args = quoted, stdout = TRUE, stderr = "")
  )
  status <- attr(out, "status")
  if (!is.null(status) && status != 0L) {
    hl_stop(basename(path), " exited with status ", status,
            if (is.null(what)) "" else paste0(" while reading ", what),
            fix = paste0("reproduce with: ", shQuote(path), " ",
                         paste(quoted, collapse = " ")))
  }
  out
}

# --- genotype handling -------------------------------------------------------

#' Recode numerically coded PED allele pairs into additive dosage
#'
#' The AS.410.713 contract: PED alleles are coded 1/2, so `11` -> 0, `12` or
#' `21` -> 1, `22` -> 2, and `00` -> NA. Because the coding is fixed, this can
#' operate on a single sample's row.
#'
#' For PED files coded A/C/G/T use [hl_ped_to_dosage()] instead. Which allele is
#' the reference cannot be determined from one sample's genotype — a homozygote
#' looks identical either way — so letter-coded files require the allele set
#' across the whole cohort.
#'
#' @param x A row of allele calls: marker 1 allele 1, marker 1 allele 2, ...
#' @return Integer vector of length `length(x) / 2`.
hl_recode_dosage <- function(x) {
  x <- as.character(x)
  if (length(x) %% 2L != 0L) {
    hl_stop(
      "allele vector has odd length (", length(x), ")",
      fix = "each marker must contribute exactly two allele columns"
    )
  }
  a1 <- x[seq(1L, length(x), by = 2L)]
  a2 <- x[seq(2L, length(x), by = 2L)]
  geno <- paste0(a1, a2)

  out <- rep(NA_integer_, length(a1))
  out[geno == "11"] <- 0L
  out[geno == "12" | geno == "21"] <- 1L
  out[geno == "22"] <- 2L

  unexpected <- setdiff(unique(geno), c("11", "12", "21", "22", "00"))
  if (length(unexpected)) {
    hl_stop(
      "unexpected genotype code(s) for a 1/2-coded PED: ",
      paste(utils::head(unexpected, 6), collapse = ", "),
      fix = "for A/C/G/T coded PED files use hl_ped_to_dosage() instead"
    )
  }
  out
}

#' Convert a PED allele matrix to additive dosage, for any allele coding
#'
#' Works marker by marker across the whole cohort, which is what makes arbitrary
#' allele codes safe: the two alleles present at a marker are observed from all
#' samples before any genotype is coded. Dosage counts the alternate allele.
#'
#' @param alleles Samples x (2 * markers) matrix or data frame of allele calls,
#'   ordered marker 1 allele 1, marker 1 allele 2, marker 2 allele 1, ...
#' @param ref Optional character vector of reference alleles, one per marker,
#'   e.g. the A2 column of a PLINK `.bim`. When omitted the first allele in sort
#'   order is treated as reference, which is deterministic but arbitrary — supply
#'   `ref` whenever dosage direction needs to mean something.
#' @param missing_codes Values denoting a no-call.
#' @return Integer samples x markers matrix of 0/1/2/NA.
hl_ped_to_dosage <- function(alleles, ref = NULL,
                             missing_codes = c("0", "N", "-", ".", NA)) {
  alleles <- as.matrix(alleles)
  storage.mode(alleles) <- "character"
  if (ncol(alleles) %% 2L != 0L) {
    hl_stop(
      "allele matrix has an odd number of columns (", ncol(alleles), ")",
      fix = "each marker must contribute exactly two allele columns"
    )
  }
  n_markers <- ncol(alleles) %/% 2L
  if (!is.null(ref) && length(ref) != n_markers) {
    hl_stop(
      "ref has length ", length(ref), " but there are ", n_markers, " markers",
      fix = "supply one reference allele per marker, or omit ref entirely"
    )
  }

  out <- matrix(NA_integer_, nrow(alleles), n_markers,
                dimnames = list(rownames(alleles), NULL))
  n_multiallelic <- 0L

  for (k in seq_len(n_markers)) {
    a1 <- alleles[, 2L * k - 1L]
    a2 <- alleles[, 2L * k]
    no_call <- a1 %in% missing_codes | a2 %in% missing_codes | is.na(a1) | is.na(a2)
    observed <- sort(unique(c(a1[!no_call], a2[!no_call])))
    if (!length(observed)) next

    ref_k <- if (!is.null(ref)) ref[k] else observed[1L]
    alt <- setdiff(observed, ref_k)

    if (!length(alt)) {
      # monomorphic and equal to the reference allele
      out[!no_call, k] <- 0L
      next
    }
    if (length(alt) > 1L) {
      n_multiallelic <- n_multiallelic + 1L
      next
    }
    dose <- (a1 == alt[1L]) + (a2 == alt[1L])
    dose[no_call] <- NA
    out[, k] <- as.integer(dose)
  }

  if (n_multiallelic) {
    hl_log("note: ", n_multiallelic, " multiallelic marker(s) left as NA")
  }
  out
}

#' Convert a PED/MAP marker index to its two PED allele column positions
#'
#' PED layout is six metadata columns followed by two columns per marker, so
#' marker k occupies columns 6 + 2k - 1 and 6 + 2k.
#'
#' @param map_index 1-based marker position in the MAP file.
#' @return Two-column matrix of allele column indices.
hl_ped_columns <- function(map_index) {
  second <- (as.integer(map_index) * 2L) + 6L
  cbind(first = second - 1L, second = second)
}

#' Count genotype classes per sample
#'
#' Heterozygosity is both a QC metric and the feasibility gate for
#' allele-specific analyses, so it is measured rather than assumed.
#'
#' @param dosage Samples x markers matrix of 0/1/2/NA.
#' @return Data frame with one row per sample.
hl_zygosity <- function(dosage) {
  if (is.null(dim(dosage))) hl_stop("dosage must be a matrix, not a vector")
  data.frame(
    sample    = rownames(dosage) %||% seq_len(nrow(dosage)),
    n_markers = ncol(dosage),
    n_called  = rowSums(!is.na(dosage)),
    n_hom_ref = rowSums(dosage == 0L, na.rm = TRUE),
    n_het     = rowSums(dosage == 1L, na.rm = TRUE),
    n_hom_alt = rowSums(dosage == 2L, na.rm = TRUE),
    stringsAsFactors = FALSE
  ) |>
    within({
      call_rate <- n_called / n_markers
      het_rate  <- ifelse(n_called > 0, n_het / n_called, NA_real_)
    })
}


# --- association -------------------------------------------------------------

#' Fit one additive association and return its coefficient table row
#'
#' Generalises the lab's `lin.mod()` from a bare p-value to the full estimate,
#' because an effect size without its magnitude cannot be judged against a
#' design's minimum detectable effect.
#'
#' @param g Numeric genotype dosage.
#' @param y Numeric phenotype.
#' @param covariates Optional data frame of covariates, rows aligned to `y`.
#' @param interaction Optional vector; when supplied a `g * interaction` term is
#'   fitted and the interaction row is returned instead of the main effect.
#' @param min_class_n Minimum samples required in at least two genotype classes.
#'   A variant carried by one or two animals cannot support a stable estimate, and
#'   at small n these dominate any unfiltered result list.
#' @param tol Relative tolerance below which the residual scale is treated as
#'   zero. A zero-residual fit yields SE = 0 and a statistic of Inf, i.e. p = 0 -
#'   which is degeneracy, not evidence, and is common where variance-stabilised
#'   expression is floored to a constant within each genotype class.
#' @return One-row data frame: n, beta, se, statistic, p_value, term.
hl_assoc <- function(g, y, covariates = NULL, interaction = NULL,
                     min_class_n = 2L, tol = 1e-8) {
  g <- suppressWarnings(as.numeric(g))
  y <- suppressWarnings(as.numeric(y))
  if (length(g) != length(y)) {
    hl_stop(
      "genotype length (", length(g), ") does not match phenotype length (",
      length(y), ")",
      fix = "align both to the same sample order before calling"
    )
  }

  dat <- data.frame(y = y, g = g)
  term <- "g"

  if (!is.null(interaction)) {
    dat$z <- interaction
    term <- "g:z"
  }
  if (!is.null(covariates)) {
    covariates <- as.data.frame(covariates)
    names(covariates) <- paste0("cov", seq_len(ncol(covariates)))
    dat <- cbind(dat, covariates)
  }

  dat <- dat[stats::complete.cases(dat), , drop = FALSE]
  na_row <- data.frame(
    n = nrow(dat), beta = NA_real_, se = NA_real_,
    statistic = NA_real_, p_value = NA_real_, term = term,
    stringsAsFactors = FALSE
  )

  # A monomorphic genotype carries no information; returning NA is correct and
  # far safer than letting lm() drop the term and shift which row is read.
  if (nrow(dat) < 3L || length(unique(dat$g)) < 2L) return(na_row)

  # At least two genotype classes must be populated well enough to estimate from.
  # A variant carried by a single animal produces a fit whose slope is determined
  # by that one observation; such variants are numerous when MAF is low and would
  # otherwise dominate the ranked output.
  class_n <- table(dat$g)
  if (sum(class_n >= min_class_n) < 2L) return(na_row)

  form <- if (is.null(interaction)) "y ~ g" else "y ~ g * z"
  if (!is.null(covariates)) {
    form <- paste(form, "+", paste(names(covariates), collapse = " + "))
  }

  fit <- tryCatch(stats::lm(stats::as.formula(form), data = dat),
                  error = function(e) NULL)
  if (is.null(fit)) return(na_row)

  smry <- summary(fit)
  # Reject a fit with no residual variation. Its standard errors are zero, so the
  # statistic is beta/0 = Inf and the p-value is exactly 0 - a perfect fit, not a
  # significant one. The tolerance is relative to the response scale so it holds
  # regardless of the units expression arrives in.
  scale_y <- stats::sd(dat$y, na.rm = TRUE)
  if (!is.finite(smry$sigma) || smry$sigma <= tol * max(scale_y, 1)) return(na_row)
  if (smry$df[2] < 1L) return(na_row)

  tab <- smry$coefficients
  # Interaction rows are named by whichever factor level R chose, so match on
  # prefix rather than assuming the label.
  row <- if (is.null(interaction)) "g" else grep("^g:", rownames(tab), value = TRUE)[1]
  if (is.na(row) || !row %in% rownames(tab)) return(na_row)

  # Final guard: a non-finite statistic or a zero standard error means the estimate
  # is not usable however it arose.
  if (!is.finite(tab[row, 2]) || tab[row, 2] <= 0 ||
        !is.finite(tab[row, 3]) || !is.finite(tab[row, 4])) {
    return(na_row)
  }

  data.frame(
    n = nrow(dat),
    beta = tab[row, 1],
    se = tab[row, 2],
    statistic = tab[row, 3],
    p_value = tab[row, 4],
    term = row,
    stringsAsFactors = FALSE
  )
}

#' Determine whether a marker segregates within every named group
#'
#' A variant fixed-different between groups is collinear with group membership,
#' so an association at that variant restates the group difference rather than
#' discovering a QTL. This is the check that separates the two.
#'
#' @return Logical: TRUE if at least one group contains more than one genotype.
hl_segregates_within <- function(dosage_column, groups, min_n = 3L) {
  keep <- !is.na(dosage_column)
  if (!any(keep)) return(FALSE)
  tab <- split(dosage_column[keep], groups[keep])
  any(vapply(
    tab,
    function(v) length(v) >= min_n && length(unique(v)) > 1L,
    logical(1)
  ))
}


# --- output ------------------------------------------------------------------

#' Write a TSV and a sidecar recording how it was produced
#'
#' @param df Data frame to write.
#' @param path Destination TSV.
#' @param params Named list of parameters to record alongside.
hl_write <- function(df, path, params = NULL) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
  hl_log("wrote ", path, " (", nrow(df), " rows x ", ncol(df), " cols)")

  if (!is.null(params)) {
    side <- paste0(path, ".params.tsv")
    flat <- vapply(
      params,
      function(v) paste(as.character(v), collapse = ","),
      character(1)
    )
    utils::write.table(
      data.frame(parameter = names(flat), value = unname(flat)),
      side, sep = "\t", quote = FALSE, row.names = FALSE
    )
  }
  invisible(path)
}

#' Read the Hachlafa sample sheet
hl_read_samples <- function(path) {
  hl_assert_files(path, "sample sheet")
  df <- utils::read.delim(path, comment.char = "#", stringsAsFactors = FALSE)
  hl_assert_cols(df, "sample", "sample sheet")
  df
}

if (isTRUE(hl_capture_log())) {
  hl_log("Tifzoret genetics library loaded; output captured to the rule log")
} else {
  hl_log("Tifzoret genetics library loaded")
}
