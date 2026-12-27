#!/usr/bin/env Rscript
# ┌─ TIFZORET STAGE ────────────────────────────────────────────────
# │ STAGE:     08_causal / mediation.R
# │ WHAT:      Causal mediation analysis (pathway scores as mediators)
# │ WHY:       Tests whether a mediator pathway accounts for treatment effect on
# │            each outcome pathway; estimates ACME (indirect) and ADE (direct) effects
# │            per pathway, one model each
# │ HOW:       mediation::mediate on treatment → mediator → outcome linear models
# │ INPUTS:    modules/pathways/tables/gsva.tsv, samples.tsv, contrasts.tsv, config (mediator/outcome pathways)
# │ PRODUCES:  advanced/mediation/tables/{mediation_inputs, mediation_results}.tsv + summary JSON
# │ CALLED BY: rule contrast_mediation (workflow/rules/advanced.smk)
# │ ENV:       workflow/envs/r.yaml
# └─────────────────────────────────────────────────────────────────

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "utils.R"), local = FALSE)

args <- parse_cli(c("project-config", "scores", "samples", "contrasts", "contrast-id", "outdir"))
cfg <- read_project(args[["project-config"]]); dirs <- ensure_output_dirs(args$outdir)
settings <- cfg$analysis$settings$mediation
metadata <- readr::read_tsv(args$samples, show_col_types = FALSE) %>% as.data.frame(); rownames(metadata) <- metadata$sample_id
contrasts <- readr::read_tsv(args$contrasts, show_col_types = FALSE); contrast <- contrasts[contrasts$contrast_id == args[["contrast-id"]], , drop = FALSE]
factor_name <- contrast$factor[[1]]; numerator <- contrast$numerator[[1]]; denominator <- contrast$denominator[[1]]
scores <- readr::read_tsv(args$scores, show_col_types = FALSE)
warnings <- list(); result <- list(contrast_id = args[["contrast-id"]], status = "not_configured")
input <- data.frame()
if (is.null(settings$mediator_pathway) || is.null(settings$outcome_pathways)) {
  warnings <- c(warnings, "Mediation was enabled without mediator_pathway and outcome_pathways; no model was fit.")
} else {
  requested <- c(settings$mediator_pathway, unlist(settings$outcome_pathways))
  available <- intersect(requested, scores$pathway)
  if (length(available) != length(requested)) {
    warnings <- c(warnings, paste0("Mediation pathways missing from GSVA scores: ", paste(setdiff(requested, available), collapse = ", ")))
    result$status <- "missing_pathways"
  } else {
    wide <- scores %>% filter(pathway %in% requested) %>% pivot_longer(-pathway, names_to = "sample_id", values_to = "score") %>% pivot_wider(names_from = pathway, values_from = score) %>% left_join(metadata %>% tibble::rownames_to_column("metadata_row") %>% select(-metadata_row), by = "sample_id")
    wide$treatment <- as.numeric(factor(wide[[factor_name]], levels = c(denominator, numerator))) - 1
    wide$mediator <- wide[[settings$mediator_pathway]]
    # One model per outcome pathway. `outcome_pathways` is a list in the schema and
    # each entry is its own mediation question, so each gets its own fit. Averaging
    # them into a composite outcome -- what this stage used to do -- lets pathways
    # moving in opposite directions cancel, and reports the cancellation as a
    # proportion mediated outside [0, 1] that reads as a result.
    outcome_names <- unlist(settings$outcome_pathways)
    input <- wide
    minimum_n <- if (is.null(settings$minimum_recommended_samples)) 20L else as.integer(settings$minimum_recommended_samples)
    if (nrow(wide) < minimum_n) warnings <- c(warnings, sprintf("Mediation n=%d is below the configured recommended minimum n=%d; estimates are exploratory.", nrow(wide), minimum_n))
    if (requireNamespace("mediation", quietly = TRUE)) {
      simulations <- if (is.null(settings$simulations)) 2000L else as.integer(settings$simulations)
      seed <- if (is.null(cfg$analysis$random_seed)) 1L else as.integer(cfg$analysis$random_seed)
      # Both models are refitted on a frame holding this pathway as `outcome`, and
      # the seed is set before every fit, so a pathway's estimate does not depend on
      # how many pathways precede it in the list: adding one leaves the rest alone.
      fit_one <- function(outcome_name) {
        fit_data <- wide
        fit_data$outcome <- fit_data[[outcome_name]]
        set.seed(seed)
        mediator_model <- stats::lm(mediator ~ treatment, data = fit_data)
        outcome_model <- stats::lm(outcome ~ treatment + mediator, data = fit_data)
        summary <- summary(mediation::mediate(mediator_model, outcome_model, treat = "treatment", mediator = "mediator", boot = FALSE, sims = simulations))
        list(outcome_pathway = outcome_name, acme = unname(summary$d.avg), acme_p = unname(summary$d.avg.p), ade = unname(summary$z.avg), ade_p = unname(summary$z.avg.p), total_effect = unname(summary$tau.coef), total_effect_p = unname(summary$tau.p), proportion_mediated = unname(summary$n.avg), proportion_mediated_p = unname(summary$n.avg.p))
      }
      fits <- lapply(outcome_names, fit_one)
      result <- list(contrast_id = args[["contrast-id"]], status = "fit", mediator_pathway = settings$mediator_pathway, samples = nrow(wide), simulations = simulations, outcomes_fitted = length(fits), results = fits)
      if (length(outcome_names) > 1L) {
        warnings <- c(warnings, sprintf(
          "mediation: %d outcome pathways were each fitted as its own model. The P values are per pathway and are not adjusted across them, because the pathways are pre-specified rather than screened; declare which one is the primary test.",
          length(outcome_names)))
      }
    } else {
      result$status <- "package_unavailable"; warnings <- c(warnings, "The mediation package was unavailable; no model was fit.")
    }
  }
}
# One row per fitted outcome pathway, so the table reads the same whether one
# pathway was asked for or six. A run that fitted nothing keeps its single status row.
results_table <- if (identical(result$status, "fit")) {
  do.call(rbind, lapply(result$results, function(fit) data.frame(
    contrast_id = result$contrast_id, status = result$status,
    mediator_pathway = result$mediator_pathway, outcome_pathway = fit$outcome_pathway,
    samples = result$samples, simulations = result$simulations,
    acme = fit$acme, acme_p = fit$acme_p, ade = fit$ade, ade_p = fit$ade_p,
    total_effect = fit$total_effect, total_effect_p = fit$total_effect_p,
    proportion_mediated = fit$proportion_mediated, proportion_mediated_p = fit$proportion_mediated_p,
    stringsAsFactors = FALSE)))
} else {
  as.data.frame(result)
}
readr::write_tsv(input, file.path(dirs$tables, "mediation_inputs.tsv")); readr::write_tsv(results_table, file.path(dirs$tables, "mediation_results.tsv"), na = "NA")
result$warnings <- warnings; write_json_file(result, file.path(args$outdir, "mediation_summary.json"))

