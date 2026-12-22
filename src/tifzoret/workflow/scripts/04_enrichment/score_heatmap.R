# ┌─ TIFZORET STAGE ────────────────────────────────────────────────
# │ STAGE:     04_enrichment / score_heatmap.R
# │ WHAT:      Pathway activity heatmap constructor (sourced, not a rule)
# │ WHY:       One definition of the pathway activity heatmap, so the batch figure
# │            and a single-pathway export share their styling and scale
# │ HOW:       pathway_score_heatmap wraps ComplexHeatmap with the condition strip,
# │            row and column labels, and the diverging z-score ramp
# │ INPUTS:    Called with a score matrix and its condition annotation in memory
# │ PRODUCES:  No files; returns a ComplexHeatmap object to its caller
# │ CALLED BY: pathways.R and export_score_heatmap.R, which source this file
# │ ENV:       workflow/envs/r.yaml
# └─────────────────────────────────────────────────────────────────
# Figure 1F constructor shared by analysis runs and selected-pathway exports.
pathway_score_heatmap <- function(values, conditions, condition_colors, row_labels, column_labels, title, ...) {
  gsva_top_annotation <- ComplexHeatmap::HeatmapAnnotation(
    Condition = conditions,
    col = list(Condition = condition_colors),
    show_legend = FALSE,
    simple_anno_size = grid::unit(3.8, "mm"),
    annotation_name_side = "left",
    annotation_name_gp = grid::gpar(fontface = "bold", fontsize = 7.5, col = NAVY)
  )
  ComplexHeatmap::Heatmap(
    values,
    name = "Row\nz-score",
    col = circlize::colorRamp2(c(-1.5, 0, 1.5), c("#356D9A", "#F8F7F3", "#C94F4F")),
    top_annotation = gsva_top_annotation,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_labels = row_labels,
    row_names_side = "left",
    row_names_gp = grid::gpar(fontsize = 6.7, col = NAVY),
    row_names_max_width = grid::unit(43, "mm"),
    column_labels = column_labels,
    column_names_rot = 45,
    column_names_gp = grid::gpar(fontsize = 7.1, col = NAVY),
    column_title = title,
    column_title_gp = grid::gpar(fontface = "bold", fontsize = 10, col = NAVY),
    ...,
    border = FALSE,
    rect_gp = grid::gpar(col = "white", lwd = 0.35),
    use_raster = FALSE,
    heatmap_legend_param = list(
      at = c(-1.5, 0, 1.5),
      labels = c("−1.5", "0", "1.5"),
      title_gp = grid::gpar(fontface = "bold", fontsize = 7.5, col = NAVY),
      labels_gp = grid::gpar(fontsize = 7, col = NAVY),
      legend_height = grid::unit(24, "mm")
    )
  )
}
