#!/usr/bin/env Rscript
# â”Œâ”€ TIFZORET STAGE â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# â”‚ STAGE:     10_figures / publication.R
# â”‚ WHAT:      Publication-grade figure panels (heatmaps, volcano, boxplots)
# â”‚ WHY:       Renders manuscript-ready figures with study-specific gene panels,
# â”‚            program annotations, and expected-direction validation
# â”‚ HOW:       Reads hypothesis_panels.yaml; generates annotated heatmaps + volcano + program boxplots
# â”‚ INPUTS:    qc/vst.rds, samples.tsv, annotation.tsv, contrasts.tsv, de/de_results.tsv, hypothesis_panels.yaml
# â”‚ PRODUCES:  publication/contrast_id/{panel_id}_{heatmap,volcano,boxplots}.{pdf,png}
# â”‚ CALLED BY: rule contrast_publication (workflow/rules/publication.smk)
# â”‚ ENV:       workflow/envs/r.yaml
# â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "utils.R"), local = FALSE)

suppressPackageStartupMessages(library(patchwork))

args <- parse_cli(c("project-config", "samples", "annotation", "contrasts", "contrast-id", "vst", "de", "panels", "outdir"))
cfg <- read_project(args[["project-config"]])
dirs <- ensure_output_dirs(args$outdir)
metadata <- readr::read_tsv(args$samples, show_col_types = FALSE, progress = FALSE) %>% as.data.frame()
annotation <- read_annotation_contract(args$annotation)
contrasts <- readr::read_tsv(args$contrasts, show_col_types = FALSE, progress = FALSE)
contrast <- contrasts[contrasts$contrast_id == args[["contrast-id"]], , drop = FALSE]
factor_name <- contrast$factor[[1]]; numerator <- contrast$numerator[[1]]; denominator <- contrast$denominator[[1]]
de <- readr::read_tsv(args$de, show_col_types = FALSE, progress = FALSE)
panel_cfg <- yaml::read_yaml(args$panels)
expression <- matrix_to_symbols(SummarizedExperiment::assay(readRDS(args$vst)), annotation)
metadata <- metadata[match(colnames(expression), metadata$sample_id), , drop = FALSE]; rownames(metadata) <- metadata$sample_id
display_samples <- metadata[[factor_name]] %in% c(denominator, numerator)
expression <- expression[, display_samples, drop = FALSE]
symbol_lookup <- setNames(rownames(expression), toupper(rownames(expression)))

OTHER_PROGRAM <- "Other / poorly characterized"
OTHER_PROGRAM_COLOR <- "#969696"
panel_rows <- list(); panel_colors <- c(`Other / poorly characterized` = OTHER_PROGRAM_COLOR)
default_colors <- c("#D97706", "#E9A300", "#0F9D78", "#C76C9E", "#167BB5", "#53A7D8", "#7A5195", "#8C8C8C")
panel_index <- 0L
configured_panels <- configured_gene_panels(panel_cfg)
for (panel_id in names(configured_panels)) {
  panel_index <- panel_index + 1L
  panel <- configured_panels[[panel_id]]
  color <- if (is.null(panel$color)) default_colors[[1 + (panel_index - 1L) %% length(default_colors)]] else panel$color
  for (group in names(panel$groups)) {
    panel_colors[[group]] <- color
    panel_rows[[length(panel_rows) + 1L]] <- data.frame(
      panel = panel_id,
      program = group,
      gene_symbol = unlist(panel$groups[[group]]),
      program_color = color,
      expected_direction = if (is.null(panel$expected_direction)) "not_specified" else panel$expected_direction,
      expected_contrast = if (is.null(panel$contrast)) NA_character_ else panel$contrast
    )
  }
}
panel_definitions <- bind_rows(panel_rows) %>% distinct(gene_symbol, .keep_all = TRUE)
if (!is.null(panel_cfg$program_colors)) {
  configured_program_colors <- unlist(panel_cfg$program_colors, use.names = TRUE)
  panel_colors[names(configured_program_colors)] <- configured_program_colors
}
panel_definitions <- panel_definitions %>%
  mutate(program_color = ifelse(program %in% names(panel_colors), unname(panel_colors[program]), program_color))
configured_program_definitions <- panel_definitions %>%
  mutate(
    configured_gene_symbol = gene_symbol,
    measured_gene_symbol = unname(symbol_lookup[toupper(gene_symbol)]),
    measured = !is.na(measured_gene_symbol)
  )
readr::write_tsv(
  configured_program_definitions,
  file.path(dirs$tables, "program_definitions.tsv"),
  na = "NA"
)
heatmap_definitions <- panel_definitions
if (!is.null(panel_cfg$program_annotations)) {
  annotations <- data.frame(gene_symbol = names(panel_cfg$program_annotations), program = unlist(panel_cfg$program_annotations), stringsAsFactors = FALSE)
  missing_colors <- setdiff(unique(annotations$program), names(panel_colors))
  if (length(missing_colors)) panel_colors[missing_colors] <- scales::hue_pal()(length(missing_colors))
  heatmap_definitions <- bind_rows(
    annotations %>% mutate(panel = "program_annotations", program_color = unname(panel_colors[program])),
    panel_definitions %>% filter(!gene_symbol %in% annotations$gene_symbol)
  )
}
heatmap_definitions <- heatmap_definitions %>%
  mutate(configured_gene_symbol = gene_symbol, gene_symbol = unname(symbol_lookup[toupper(gene_symbol)])) %>%
  filter(!is.na(gene_symbol)) %>% distinct(gene_symbol, .keep_all = TRUE)
panel_definitions <- panel_definitions %>%
  mutate(configured_gene_symbol = gene_symbol, gene_symbol = unname(symbol_lookup[toupper(gene_symbol)])) %>%
  filter(!is.na(gene_symbol)) %>% distinct(gene_symbol, .keep_all = TRUE)
# Optional single-direction selection for the top-DE heatmap (Panel D shows the
# top numerator-up genes). Defaults to both directions when the knob is absent.
heatmap_direction <- cfg$figures$de$heatmap_direction
if (is.null(heatmap_direction)) heatmap_direction <- "both"
top <- de %>% filter(!is.na(adjusted_p_value), gene_symbol %in% rownames(expression))
if (identical(heatmap_direction, "up")) top <- top %>% filter(log2_fold_change > 0)
if (identical(heatmap_direction, "down")) top <- top %>% filter(log2_fold_change < 0)
top <- top %>% arrange(adjusted_p_value, desc(abs(log2_fold_change))) %>% distinct(gene_symbol, .keep_all = TRUE) %>% slice_head(n = cfg$figures$de$top_heatmap_genes)
assignments <- top %>% select(gene_symbol, gene_id, log2_fold_change, adjusted_p_value) %>%
  left_join(heatmap_definitions, by = "gene_symbol") %>%
  mutate(
    program = ifelse(is.na(program), OTHER_PROGRAM, program),
    program_color = dplyr::coalesce(as.character(program_color), OTHER_PROGRAM_COLOR)
  )
readr::write_tsv(assignments, file.path(dirs$tables, "de_gene_program_assignments.tsv"), na = "NA")
# ---------------------------------------------------------------------------
# Panel D -- top differentially-expressed genes as a ComplexHeatmap. Three
# editorial variants share one row-scaled expression matrix and one sample
# dendrogram, differing only in how biological-program membership is shown:
#   global_clustered -- one global row tree, side strip + one-column legend
#   program_grouped  -- rows split by program, side strip + one-column legend
#   compact_direct   -- rows split by program, direct block labels (no strip)
# Colours, program order and short labels all come from the study's panel
# config, so the constructor generalises to any dataset (falls back to a single
# "Other" program when none is configured).
# ---------------------------------------------------------------------------
z <- t(scale(t(expression[assignments$gene_symbol, , drop = FALSE])))
z[!is.finite(z)] <- 0
z_limit <- cfg$figures$de$z_limit

program_levels <- if (is.null(panel_cfg$program_order)) unique(assignments$program) else {
  c(intersect(panel_cfg$program_order, unique(assignments$program)), setdiff(unique(assignments$program), panel_cfg$program_order))
}
program_vector <- factor(assignments$program, levels = program_levels)
names(program_vector) <- assignments$gene_symbol

# Compact per-program labels for the direct-label variant. Optional config map
# (program_short_labels); otherwise the text before the first "/" (e.g.
# "Matrix / remodeling" -> "Matrix").
short_label_cfg <- panel_cfg$program_short_labels
short_label <- function(program) {
  if (!is.null(short_label_cfg) && !is.null(short_label_cfg[[program]])) return(short_label_cfg[[program]])
  trimws(strsplit(program, "/", fixed = TRUE)[[1]][[1]])
}
program_short_levels <- unique(vapply(program_levels, short_label, character(1)))
program_short_vector <- factor(vapply(as.character(program_vector), short_label, character(1)), levels = program_short_levels)
names(program_short_vector) <- assignments$gene_symbol

# Sample dendrogram: Euclidean/complete clustering rotated so the denominator
# samples precede the numerator samples (e.g. denominator -> numerator) for a stable
# left-to-right reading order, without discarding the clustering structure.
ordered_samples <- c(
  colnames(z)[metadata[colnames(z), factor_name] == denominator],
  colnames(z)[metadata[colnames(z), factor_name] == numerator]
)
sample_dend <- dendextend::rotate(
  stats::as.dendrogram(stats::hclust(stats::dist(t(z)), method = "complete")),
  order = ordered_samples
)

condition_levels <- c(denominator, numerator)
condition_vector <- factor(metadata[colnames(z), factor_name], levels = condition_levels)
names(condition_vector) <- colnames(z)
condition_fill <- condition_palette(cfg, condition_levels)

program_colours <- panel_colors[program_levels]
program_colours[is.na(program_colours)] <- OTHER_PROGRAM_COLOR
names(program_colours) <- program_levels

color_function <- circlize::colorRamp2(c(-z_limit, 0, z_limit), c("#356D9A", "#F8F7F3", "#C94F4F"))
column_labels <- sample_display_labels(colnames(z), metadata[colnames(z), factor_name])

render_de_heatmap <- function(row_mode, stem, title, width, height) {
  grouped_mode <- row_mode %in% c("program_grouped", "compact_direct")
  direct_mode  <- row_mode == "compact_direct"

  top_annotation <- ComplexHeatmap::HeatmapAnnotation(
    Condition = condition_vector,
    col = list(Condition = condition_fill),
    show_legend = FALSE,
    simple_anno_size = grid::unit(3.8, "mm"),
    annotation_name_side = "left",
    annotation_name_gp = grid::gpar(fontface = "bold", fontsize = 7.5, col = NAVY)
  )
  program_annotation <- ComplexHeatmap::rowAnnotation(
    Program = program_vector,
    col = list(Program = program_colours),
    simple_anno_size = grid::unit(3.2, "mm"),
    show_annotation_name = FALSE,
    annotation_legend_param = list(Program = list(
      title_gp = grid::gpar(fontface = "bold", fontsize = 7.5, col = NAVY),
      labels_gp = grid::gpar(fontsize = 6.8, col = NAVY),
      ncol = 1, direction = "vertical"
    ))
  )
  row_split <- if (direct_mode) program_short_vector else if (grouped_mode) program_vector else NULL
  left_annotation <- if (direct_mode) NULL else program_annotation

  ht <- ComplexHeatmap::Heatmap(
    z,
    name = "Row\nz-score",
    col = color_function,
    left_annotation = left_annotation,
    top_annotation = top_annotation,
    cluster_columns = sample_dend,
    cluster_rows = TRUE,
    row_split = row_split,
    cluster_row_slices = FALSE,
    row_gap = grid::unit(if (direct_mode) 0.65 else if (grouped_mode) 1.05 else 0, "mm"),
    show_row_dend = !direct_mode,
    show_column_dend = TRUE,
    column_dend_height = grid::unit(11, "mm"),
    row_dend_width = grid::unit(9, "mm"),
    row_names_gp = grid::gpar(fontsize = 6.7, fontface = "italic", col = NAVY),
    column_names_gp = grid::gpar(fontsize = 7.2, col = NAVY),
    column_labels = column_labels,
    column_names_rot = 45,
    row_title = if (direct_mode) "%s" else NULL,
    row_title_side = "left",
    row_title_rot = 0,
    row_title_gp = grid::gpar(fontface = "bold", fontsize = 7, col = NAVY),
    column_title = title,
    column_title_gp = grid::gpar(fontface = "bold", fontsize = 10, col = NAVY),
    border = FALSE,
    rect_gp = grid::gpar(col = "white", lwd = 0.32),
    use_raster = FALSE,
    heatmap_legend_param = list(
      at = c(-z_limit, 0, z_limit),
      labels = c(sprintf("-%.1f", z_limit), "0", sprintf("%.1f", z_limit)),
      direction = if (direct_mode) "horizontal" else "vertical",
      title_gp = grid::gpar(fontface = "bold", fontsize = 7.5, col = NAVY),
      labels_gp = grid::gpar(fontsize = 7, col = NAVY),
      legend_height = grid::unit(23, "mm"),
      legend_width = grid::unit(29, "mm")
    )
  )
  drawn <- save_complexheatmap_pair(
    ht, file.path(dirs$figures, stem), width = width, height = height,
    heatmap_legend_side = if (direct_mode) "bottom" else "right",
    annotation_legend_side = "right"
  )
  ordered_genes <- rownames(z)[complexheatmap_order(ComplexHeatmap::row_order(drawn))]
  ordered_cols <- colnames(z)[complexheatmap_order(ComplexHeatmap::column_order(drawn))]
  table <- as.data.frame(z[ordered_genes, ordered_cols, drop = FALSE], check.names = FALSE) %>%
    tibble::rownames_to_column("gene_symbol") %>%
    pivot_longer(-gene_symbol, names_to = "sample_id", values_to = "row_z_score") %>%
    left_join(assignments %>% select(gene_symbol, program, program_color, log2_fold_change, adjusted_p_value), by = "gene_symbol") %>%
    mutate(
      gene_symbol = factor(gene_symbol, levels = ordered_genes),
      sample_id = factor(sample_id, levels = ordered_cols),
      variant = stem, condition = metadata[as.character(sample_id), factor_name]
    )
  readr::write_tsv(table, file.path(dirs$tables, paste0(stem, "_displayed.tsv")), na = "NA")
}

render_de_heatmap("global_clustered", "de_heatmap_global", "Top DE genes with global hierarchical clustering", 5.7, 7.0)
render_de_heatmap("program_grouped", "de_heatmap_program_grouped", "Top DE genes grouped by biological program", 5.9, 7.0)
render_de_heatmap("compact_direct", "de_heatmap_compact", "Top DE genes grouped by biological program", 5.4, 6.35)

configured_genes <- unique(panel_definitions$gene_symbol)
configured_genes <- configured_genes[configured_genes %in% rownames(expression)]
program_data <- panel_definitions %>% filter(gene_symbol %in% configured_genes) %>% distinct(gene_symbol, .keep_all = TRUE)
program_order_genes <- unlist(lapply(unique(program_data$program), function(program) program_data$gene_symbol[program_data$program == program]))
if (!length(program_order_genes)) {
  stop(
    "No configured biological-program genes matched measured gene symbols. Review tables/program_definitions.tsv and hypothesis_panels.yaml.",
    call. = FALSE
  )
}
# ---------------------------------------------------------------------------
# Panel H: integrated program heatmap + differential-effect forest.
# ---------------------------------------------------------------------------
# The curated gsea_programs are drawn as facet blocks (a gene may appear in more
# than one program -- e.g. Mylk in both contractile and calcium), rows keep
# their configured order, samples keep their natural denominator -> numerator
# order (no clustering), and each gene carries its shrunken-log2FC effect + CI.
gsea_program_ids <- panel_cfg$gsea_programs
if (is.null(gsea_program_ids)) gsea_program_ids <- names(configured_panels)
program_label_overrides <- panel_cfg$gsea_program_labels
program_color_overrides <- panel_cfg$gsea_program_colors
program_default_palette <- c("#D56A24", "#B66A9C", "#2E9C76", "#397EAF", "#B5892E", "#6F7D87")

cond_display <- function(value) {
  stringr::str_replace(as.character(value), "^[:lower:]", toupper)
}

program_rows <- list()
program_h_colors <- character(0)
program_h_levels <- character(0)
program_idx <- 0L
for (program_id in gsea_program_ids) {
  panel <- configured_panels[[program_id]]
  if (is.null(panel)) next
  genes <- unique(unlist(panel$groups, use.names = FALSE))
  measured <- unname(symbol_lookup[toupper(genes)])
  measured <- measured[!is.na(measured) & measured %in% rownames(expression)]
  if (!length(measured)) next
  program_idx <- program_idx + 1L
  label <- if (!is.null(program_label_overrides[[program_id]])) program_label_overrides[[program_id]] else clean_term(program_id)
  color <- if (!is.null(program_color_overrides[[program_id]])) program_color_overrides[[program_id]] else program_default_palette[[1 + (program_idx - 1L) %% length(program_default_palette)]]
  program_h_colors[[label]] <- color
  program_h_levels <- c(program_h_levels, label)
  program_rows[[length(program_rows) + 1L]] <- data.frame(
    program = label, gene_index = seq_along(measured), gene_symbol = measured, stringsAsFactors = FALSE
  )
}
if (!length(program_rows)) {
  stop("No configured gsea_programs matched measured gene symbols for Panel H.", call. = FALSE)
}
program_h_def <- dplyr::bind_rows(program_rows) %>%
  mutate(program = factor(program, levels = program_h_levels), row_id = paste(program, gene_symbol, sep = "__")) %>%
  arrange(program, gene_index)
program_h_levels_row <- program_h_def$row_id                                     # top -> bottom
program_h_row_labels <- setNames(as.character(program_h_def$gene_symbol), program_h_def$row_id)

# Natural sample order: denominator replicates first, then numerator replicates.
h_samples <- colnames(expression)
h_sample_order <- h_samples[order(factor(metadata[h_samples, factor_name], levels = c(denominator, numerator)), h_samples)]
h_fill <- condition_palette(cfg, c(denominator, numerator))

# Per-gene row z-scores over the displayed samples (unclamped; the fill scale
# squishes to the configured z limit for display).
h_genes <- unique(program_h_def$gene_symbol)
h_z <- t(scale(t(expression[h_genes, h_sample_order, drop = FALSE])))
h_z[!is.finite(h_z)] <- 0
program_h_long <- as.data.frame(h_z, check.names = FALSE) %>% tibble::rownames_to_column("gene_symbol") %>%
  pivot_longer(-gene_symbol, names_to = "sample_id", values_to = "row_z_score") %>%
  dplyr::inner_join(program_h_def, by = "gene_symbol", relationship = "many-to-many") %>%
  mutate(row_id = factor(row_id, levels = rev(program_h_levels_row)), sample_id = factor(sample_id, levels = h_sample_order), condition = metadata[as.character(sample_id), factor_name])
readr::write_tsv(program_h_long, file.path(dirs$tables, "program_integrated_displayed.tsv"), na = "NA")

# Differential-effect forest data (one row per program-gene).
program_h_forest <- program_h_def %>%
  left_join(de %>% distinct(gene_symbol, .keep_all = TRUE) %>% select(gene_symbol, log2_fold_change, lfc_se, adjusted_p_value), by = "gene_symbol") %>%
  mutate(
    row_id = factor(row_id, levels = rev(program_h_levels_row)),
    ci_low = log2_fold_change - 1.96 * lfc_se, ci_high = log2_fold_change + 1.96 * lfc_se,
    point_class = dplyr::case_when(
      !is.na(adjusted_p_value) & adjusted_p_value < cfg$figures$de$fdr & log2_fold_change >= 0 ~ "numerator",
      !is.na(adjusted_p_value) & adjusted_p_value < cfg$figures$de$fdr & log2_fold_change < 0 ~ "denominator",
      TRUE ~ "ns"
    )
  )
forest_fill <- c(numerator = unname(h_fill[numerator]), denominator = unname(h_fill[denominator]), ns = "white")

# Persist the exact per-gene effect-size values drawn in the forest (Source Data
# for the right half of the panel): the supplied log2FC, its SE, the interval drawn as
# the segment, the FDR value, and the FDR-class that colours the point.
readr::write_tsv(program_h_forest, file.path(dirs$tables, "program_effects_forest_displayed.tsv"), na = "NA")

# Condition bar over the heatmap columns.
h_condition_bar <- data.frame(
  sample_id = factor(h_sample_order, levels = h_sample_order),
  condition = factor(metadata[h_sample_order, factor_name], levels = c(denominator, numerator))
) %>%
  ggplot(aes(sample_id, 1, fill = condition)) +
  geom_tile(colour = "white", linewidth = 0.45) +
  scale_fill_manual(values = h_fill, breaks = c(denominator, numerator), drop = FALSE) +
  scale_x_discrete(expand = c(0, 0)) +
  labs(title = "Sample expression", x = NULL, y = NULL) +
  theme_void(base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 9, colour = NAVY, hjust = 0.5), legend.position = "none", plot.margin = margin(0, 6, 1, 0))

# Left programme colour strip with wrapped block labels.
program_strip_labels <- program_h_def %>% group_by(program) %>% slice(ceiling(dplyr::n() / 2)) %>% ungroup() %>%
  mutate(row_id = factor(row_id, levels = rev(program_h_levels_row)), program_label = stringr::str_wrap(as.character(program), width = 14))
program_strip_plot <- program_h_def %>% mutate(row_id = factor(row_id, levels = rev(program_h_levels_row))) %>%
  ggplot(aes(1, row_id, fill = program)) +
  geom_tile(width = 1, height = 1, colour = NA) +
  geom_text(data = program_strip_labels, aes(label = program_label, colour = program), lineheight = 0.92, fontface = "bold", size = 2.65) +
  facet_grid(rows = vars(program), scales = "free_y", space = "free_y") +
  scale_fill_manual(values = setNames(scales::alpha(program_h_colors, 0.11), names(program_h_colors))) +
  scale_colour_manual(values = program_h_colors) +
  scale_y_discrete(expand = expansion(add = 0)) +
  coord_cartesian(xlim = c(0.5, 1.5), expand = FALSE) +
  theme_void(base_family = "sans") +
  theme(legend.position = "none", panel.spacing.y = grid::unit(1.8, "mm"), strip.text.y = element_blank(), strip.background.y = element_blank(), plot.margin = margin(0, 0, 4, 0))

program_heat <- ggplot(program_h_long, aes(sample_id, row_id, fill = row_z_score)) +
  geom_tile(colour = "white", linewidth = 0.28) +
  facet_grid(rows = vars(program), scales = "free_y", space = "free_y") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(labels = program_h_row_labels, expand = expansion(add = 0)) +
  scale_fill_gradient2(low = "#356D9A", mid = "#F8F7F3", high = "#C94F4F", midpoint = 0, limits = c(-cfg$figures$de$z_limit, cfg$figures$de$z_limit), oob = scales::squish, name = "Row\nz-score") +
  labs(x = NULL, y = NULL) +
  theme_publication(8.2) +
  theme(panel.grid = element_blank(), panel.spacing.y = grid::unit(1.8, "mm"), axis.text.x = element_text(angle = 55, hjust = 1, size = 6.5), axis.ticks.x = element_blank(), axis.text.y = element_text(face = "italic", size = 7.0), strip.background.y = element_blank(), strip.text.y = element_blank(), legend.position = "bottom", legend.direction = "horizontal") +
  guides(fill = guide_colourbar(title.position = "left", title.hjust = 0.5, barheight = grid::unit(3, "mm"), barwidth = grid::unit(32, "mm"), ticks.colour = NAVY, frame.colour = NA))

forest_title <- paste(cond_display(numerator), "vs", cond_display(denominator))
program_forest_header <- ggplot() +
  annotate("text", x = 0, y = 1, label = forest_title, hjust = 0.5, vjust = 0.5, fontface = "bold", size = 3.2, colour = NAVY) +
  xlim(-1, 1) + ylim(0, 2) + theme_void() + theme(plot.margin = margin(0, 5, 0, 0))

program_forest <- ggplot(program_h_forest, aes(y = row_id)) +
  geom_vline(xintercept = 0, colour = "#84919B", linewidth = 0.45) +
  geom_segment(aes(x = ci_low, xend = ci_high, yend = row_id), linewidth = 0.7, colour = "#52636F") +
  geom_point(aes(x = log2_fold_change, fill = point_class), shape = 21, size = 2.5, stroke = 0.55, colour = "#33434E") +
  facet_grid(rows = vars(program), scales = "free_y", space = "free_y") +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  scale_x_continuous(expand = expansion(mult = c(0.03, 0.04))) +
  scale_fill_manual(values = forest_fill, guide = "none") +
  labs(x = "Log2 fold change (95% interval)", y = NULL) +
  theme_publication(8.2) +
  theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = LIGHT_GREY, linewidth = 0.3), panel.spacing.y = grid::unit(1.8, "mm"), axis.text.y = element_blank(), axis.ticks.y = element_blank(), strip.text.y = element_blank(), strip.background.y = element_blank(), legend.position = "none", plot.margin = margin(0, 5, 4, 0))

integrated <- wrap_plots(plot_spacer(), h_condition_bar, program_forest_header,
                         program_strip_plot, program_heat, program_forest,
                         ncol = 3, widths = c(0.35, 1.35, 1), heights = c(0.05, 1)) +
  plot_annotation(
    title = "Curated gene programs: expression patterns and differential effects",
    subtitle = sprintf("Genes grouped by program. Filled effect-size points denote FDR < %g.", cfg$figures$de$fdr),
    theme = theme(plot.title = element_text(face = "bold", size = 13, colour = NAVY), plot.subtitle = element_text(size = 9, colour = MID_GREY))
  )
integrated_height <- max(4.8, 2.5 + 0.24 * nrow(program_h_def) + 0.10 * length(program_h_levels))
save_plot_pair(integrated, file.path(dirs$figures, "program_integrated"), 10.4, integrated_height)

# ---------------------------------------------------------------------------
# Panel I: per-program violin blocks, bounded to the curated gsea_programs.
# ---------------------------------------------------------------------------
# A biological program is the atomic unit of the panel, never the individual
# gene: each curated program is drawn as its own block with a program-coloured
# title and tinted background, genes faceted within it (<= 8 columns wide). The
# gene set and its order are identical to Panel H (program_h_def), so the panel
# can never grow past (curated programs x their measured genes) no matter how
# many genes pass FDR. Gene repeats across programs are kept (e.g. Mylk in both
# contractile and calcium). Significance is the DESeq2 adjusted p-value -- the
# same statistic as the volcano and heatmaps -- not a separately re-run test.
# Every animal is drawn as a point atop a descriptive violin.
violin_def <- program_h_def %>%
  left_join(
    de %>% distinct(gene_symbol, .keep_all = TRUE) %>% select(gene_symbol, adjusted_p_value),
    by = "gene_symbol"
  ) %>%
  mutate(
    significance = case_when(
      is.na(adjusted_p_value) ~ NA_character_,
      adjusted_p_value < 0.001 ~ "***",
      adjusted_p_value < 0.01 ~ "**",
      adjusted_p_value < 0.05 ~ "*",
      TRUE ~ NA_character_
    )
  )

violin <- as.data.frame(t(expression[unique(violin_def$gene_symbol), h_sample_order, drop = FALSE]), check.names = FALSE) %>%
  tibble::rownames_to_column("sample_id") %>%
  pivot_longer(-sample_id, names_to = "gene_symbol", values_to = "expression") %>%
  inner_join(violin_def, by = "gene_symbol", relationship = "many-to-many") %>%
  mutate(condition = factor(metadata[sample_id, factor_name], levels = c(denominator, numerator)))

readr::write_tsv(violin, file.path(dirs$tables, "program_violins_displayed.tsv"), na = "NA")
readr::write_tsv(
  violin_def %>% select(program, gene_index, gene_symbol, row_id, adjusted_p_value, significance),
  file.path(dirs$tables, "program_violins_tests.tsv"), na = "NA"
)

# Condition fills + darker per-animal point inks (same hue, more saturated).
violin_fill <- condition_palette(cfg, c(denominator, numerator))
violin_ink <- setNames(darken_hex(unname(violin_fill)), names(violin_fill))
MAX_BLOCK_COLS <- 8L

# One block per curated program. block_ncol = min(genes, 8) reproduces the
# hand-tuned reference layout (7,7,8,8 columns) while generalizing to any program
# sizes; the block's height weight is the number of facet rows it needs.
make_violin_block <- function(program_label) {
  block_def <- violin_def %>% filter(as.character(program) == program_label) %>% arrange(gene_index)
  block_def$gene_symbol <- factor(block_def$gene_symbol, levels = block_def$gene_symbol)
  block <- violin %>% filter(as.character(program) == program_label) %>%
    mutate(gene_symbol = factor(gene_symbol, levels = levels(block_def$gene_symbol)))
  block_ncol <- min(nrow(block_def), MAX_BLOCK_COLS)
  program_color <- unname(program_h_colors[[program_label]])

  # Brackets are drawn only where the DESeq2 FDR is significant; ns genes carry
  # no bracket rather than a bare line with no annotation above it.
  y_pos <- block %>% group_by(gene_symbol) %>%
    summarize(y_max = max(expression, na.rm = TRUE), y_min = min(expression, na.rm = TRUE), .groups = "drop") %>%
    mutate(y_span = pmax(y_max - y_min, 0.12), bracket_y = y_max + 0.10 * y_span,
           tick_y = bracket_y - 0.035 * y_span, label_y = bracket_y + 0.035 * y_span)
  sig <- block_def %>% filter(!is.na(significance)) %>%
    left_join(y_pos, by = "gene_symbol") %>% mutate(x1 = 1, x2 = 2)

  ggplot(block, aes(condition, expression)) +
    geom_violin(aes(fill = condition), width = 0.82, trim = TRUE, scale = "width", alpha = 0.42, linewidth = 0.42, colour = NA) +
    geom_boxplot(width = 0.19, outlier.shape = NA, alpha = 0.68, linewidth = 0.36, colour = "#41525E", fill = "white") +
    geom_point(aes(colour = condition), position = position_jitter(width = 0.065, height = 0, seed = 2026), size = 1.25) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 1.65, fill = "white", colour = NAVY, stroke = 0.45) +
    geom_segment(data = sig, aes(x = x1, xend = x2, y = bracket_y, yend = bracket_y), inherit.aes = FALSE, colour = NAVY, linewidth = 0.42) +
    geom_segment(data = sig, aes(x = x1, xend = x1, y = bracket_y, yend = tick_y), inherit.aes = FALSE, colour = NAVY, linewidth = 0.42) +
    geom_segment(data = sig, aes(x = x2, xend = x2, y = bracket_y, yend = tick_y), inherit.aes = FALSE, colour = NAVY, linewidth = 0.42) +
    geom_text(data = sig, aes(x = 1.5, y = label_y, label = significance), inherit.aes = FALSE, colour = NAVY, size = 2.5, fontface = "bold") +
    facet_wrap(vars(gene_symbol), scales = "free_y", ncol = block_ncol) +
    scale_fill_manual(values = violin_fill, breaks = c(denominator, numerator), drop = FALSE, guide = "none") +
    scale_colour_manual(values = violin_ink, breaks = c(denominator, numerator), drop = FALSE, guide = "none") +
    scale_x_discrete(labels = cond_display) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
    labs(title = program_label, x = NULL, y = "VST expression") +
    theme_publication(7.4) +
    theme(
      plot.background = element_rect(fill = scales::alpha(program_color, 0.055), colour = NA),
      panel.background = element_rect(fill = scales::alpha(program_color, 0.025), colour = NA),
      plot.title = element_text(colour = program_color, face = "bold", size = 9.5),
      strip.background = element_rect(fill = scales::alpha(program_color, 0.11), colour = NA),
      strip.text = element_text(face = "italic", size = 6.8),
      axis.text = element_text(size = 5.8),
      axis.text.x = element_text(angle = 30, hjust = 1, size = 6.0),
      legend.position = "none"
    )
}

violin_blocks <- lapply(program_h_levels, make_violin_block)
block_weights <- vapply(program_h_levels, function(lbl) {
  n_genes <- sum(as.character(violin_def$program) == lbl)
  ceiling(n_genes / min(n_genes, MAX_BLOCK_COLS))
}, numeric(1))

violin_plot <- wrap_plots(violin_blocks, ncol = 1, heights = block_weights) +
  plot_annotation(
    title = paste0(forest_title, ": gene-level expression across the curated programs"),
    subtitle = sprintf(
      "%s (n = %d), %s (n = %d). Points show samples, diamonds show means. DESeq2 FDR: * < 0.05  ** < 0.01  *** < 0.001.",
      cond_display(denominator), sum(metadata[h_sample_order, factor_name] == denominator),
      cond_display(numerator), sum(metadata[h_sample_order, factor_name] == numerator)
    ),
    theme = theme(plot.title = element_text(face = "bold", size = 13, colour = NAVY), plot.subtitle = element_text(size = 8.5, colour = MID_GREY))
  )
total_weight <- sum(block_weights)
save_plot_pair(violin_plot, file.path(dirs$figures, "program_violins"), 12.5, max(8.0, 2.4 * total_weight + 1.3))

write_json_file(list(
  contrast_id = args[["contrast-id"]],
  hypothesis_panel_source = normalizePath(args$panels, mustWork = TRUE),
  de_heatmap_variants = c("global", "program_grouped", "compact_direct_labels"),
  registered_constructor_ids = c("de_heatmap", "program_heatmap_effects", "program_violins"),
  configured_program_genes = length(program_order_genes),
  configured_program_genes_requested = nrow(configured_program_definitions),
  configured_program_genes_measured = sum(configured_program_definitions$measured),
  expected_effects = panel_cfg$expected_effects,
  constructor_defaults = panel_cfg$constructor_defaults,
  figures = list(
    de_heatmap_global = list(displayed_data = "tables/de_heatmap_global_displayed.tsv"),
    de_heatmap_program_grouped = list(displayed_data = "tables/de_heatmap_program_grouped_displayed.tsv"),
    de_heatmap_compact = list(displayed_data = "tables/de_heatmap_compact_displayed.tsv"),
    program_integrated = list(displayed_data = "tables/program_integrated_displayed.tsv"),
    program_violins = list(displayed_data = "tables/program_violins_displayed.tsv", tests = "tables/program_violins_tests.tsv")
  )
), file.path(args$outdir, "publication_summary.json"))
