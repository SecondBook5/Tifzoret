# ┌─ TIFZORET STAGE ────────────────────────────────────────────────
# │ STAGE:     04_enrichment / curve_style.R
# │ WHAT:      Shared GSEA curve constructors (sourced, not a rule)
# │ WHY:       Keeps the running-enrichment figure identical between the batch
# │            stage and the interactive export, so a scientist's downloaded
# │            panel matches the published one
# │ HOW:       read_gmt parses the gene sets, running_enrichment walks the ranked
# │            list, build_curve composes the stacked multitrack with patchwork
# │ INPUTS:    Called with a rank vector and gene sets already in memory
# │ PRODUCES:  No files; returns a patchwork object to its caller
# │ CALLED BY: pathways.R and export_curve.R, which source this file
# │ ENV:       workflow/envs/r.yaml
# └─────────────────────────────────────────────────────────────────
read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  fields <- strsplit(lines, "\t", fixed = TRUE)
  sets <- lapply(fields, function(row) unique(row[-c(1, 2)]))
  names(sets) <- vapply(fields, `[[`, character(1), 1L)
  sets
}

running_enrichment <- function(ranks, genes) {
  ranks <- sort(ranks, decreasing = TRUE)
  hit <- names(ranks) %in% genes
  n_hits <- sum(hit)
  n_misses <- length(ranks) - n_hits
  hit_weight <- if (n_hits) abs(ranks) / sum(abs(ranks[hit])) else rep(0, length(ranks))
  increments <- ifelse(hit, hit_weight, if (n_misses) -1 / n_misses else 0)
  data.frame(
    rank = seq_along(ranks),
    gene_symbol = names(ranks),
    metric = unname(ranks),
    hit = hit,
    running_es = cumsum(increments),
    stringsAsFactors = FALSE
  )
}

build_curve <- function(curve_table, pathway_row, numerator = "numerator", denominator = "denominator",
                        numerator_ink = "#B55252", denominator_ink = "#39799C", literal_labels = FALSE) {
  # Presentation parity with the finalized publication panel (Figure 1G): a
  # stacked GSEA multitrack -- running-enrichment ribbon, leading-edge hit rug,
  # ranked-metric colour strip, and signed ranking-statistic profile -- composed
  # with patchwork. Colours, sizes, annotations and layout replicate the
  # reference styling library; every plotted value is read from the already
  # computed curve table, and no statistic is recomputed here.
  label <- if (literal_labels) identity else cond_display

  nes <- pathway_row$NES[[1]]
  n_genes <- nrow(curve_table)
  line_col <- if (nes >= 0) numerator_ink else denominator_ink

  peak_index <- if (nes >= 0) which.max(curve_table$running_es) else which.min(curve_table$running_es)
  peak_rank <- curve_table$rank[[peak_index]]
  es <- curve_table$running_es[[peak_index]]
  zero_cross <- which.min(abs(curve_table$metric))

  mapped_genes <- sum(curve_table$hit)
  leading_count <- sum(curve_table$leading_edge)
  collection_label <- if (identical(pathway_row$gene_set_source[[1]], "configured_gene_program")) {
    "Custom manuscript program"
  } else {
    as.character(pathway_row$gene_set_source[[1]])
  }
  direction_label <- paste0("Enriched toward ", label(if (nes >= 0) numerator else denominator))
  title <- stringr::str_wrap(pathway_row$pathway_label[[1]], width = 46)
  subtitle <- sprintf(
    "%s · %s  |  NES %.2f  |  FDR %s  |  %d mapped genes  |  %d leading-edge",
    collection_label, direction_label, nes,
    formatC(pathway_row$padj[[1]], format = "e", digits = 1),
    mapped_genes, leading_count
  )

  hits <- curve_table %>% filter(hit)
  gene_labs <- hits %>% filter(leading_edge) %>% slice_max(abs(metric), n = 4)

  es_plot <- ggplot(curve_table, aes(rank, running_es)) +
    annotate("rect",
             xmin = if (nes >= 0) 1 else peak_rank,
             xmax = if (nes >= 0) peak_rank else n_genes,
             ymin = -Inf, ymax = Inf, fill = alpha(line_col, 0.08)) +
    geom_hline(yintercept = 0, colour = "#9DA7AF", linewidth = 0.35) +
    geom_vline(xintercept = peak_rank, colour = alpha(line_col, 0.45), linewidth = 0.35, linetype = 3) +
    geom_ribbon(aes(ymin = 0, ymax = running_es), fill = alpha(line_col, 0.17)) +
    geom_line(colour = line_col, linewidth = 0.8) +
    geom_point(data = curve_table[peak_index, , drop = FALSE], colour = line_col,
               fill = "white", shape = 21, size = 2.2, stroke = 0.65) +
    annotate("text", x = peak_rank, y = es, label = sprintf(" ES %.2f", es),
             hjust = if (es > 0) 0 else 1, vjust = if (es > 0) -0.8 else 1.4,
             size = 2.35, fontface = "bold", colour = line_col) +
    labs(title = title, subtitle = subtitle, y = "Running enrichment score", x = NULL) +
    scale_x_continuous(limits = c(1, n_genes), expand = c(0, 0)) +
    theme_publication(8) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.margin = margin(5, 5, 0, 5), panel.grid.major.x = element_blank())
  # Hit lines cluster at one end of the ranked list, so labels placed at their own rank collide.
  # Step them inward from the cluster instead, alternating two heights, with a leader line each.
  hits_at_start <- mean(hits$rank) < n_genes / 2
  label_layout <- gene_labs %>% arrange(if (hits_at_start) rank else desc(rank))
  label_step <- 0.095 * n_genes
  label_index <- seq_len(nrow(label_layout)) - 1L
  label_layout <- label_layout %>% mutate(
    label_x = if (hits_at_start) min(rank) + label_index * label_step else max(rank) - label_index * label_step,
    label_y = 0.62 + (label_index %% 2L) * 0.32
  )
  label_hjust <- if (hits_at_start) 0 else 1
  hits_plot <- ggplot(hits, aes(rank, 0, colour = leading_edge)) +
    geom_segment(aes(xend = rank, y = -0.42, yend = 0.42), linewidth = 0.38) +
    geom_segment(
      data = label_layout, aes(x = rank, xend = label_x, y = 0.42, yend = label_y - 0.06),
      colour = "#AAB3BA", linewidth = 0.3, inherit.aes = FALSE
    ) +
    geom_text(
      data = label_layout, aes(x = label_x, y = label_y, label = gene_symbol),
      colour = line_col, size = 2.25, hjust = label_hjust, vjust = 0, inherit.aes = FALSE
    ) +
    scale_colour_manual(values = c(`FALSE` = "#111111", `TRUE` = line_col)) +
    scale_x_continuous(limits = c(1, n_genes), expand = c(0, 0)) +
    coord_cartesian(ylim = c(-0.48, 1.15), clip = "off") +
    labs(y = "Gene hits", x = NULL) +
    theme_publication(7.4) +
    theme(legend.position = "none", axis.text = element_blank(), axis.ticks = element_blank(),
          panel.grid = element_blank(), plot.margin = margin(0, 5, 0, 5))
  strip_plot <- ggplot(curve_table, aes(rank, 1, fill = metric)) +
    geom_raster() +
    scale_fill_gradient2(low = denominator_ink, mid = "#F7F4EE", high = numerator_ink,
                         midpoint = 0, limits = range(curve_table$metric), guide = "none") +
    geom_vline(xintercept = zero_cross, colour = "#5E6871", linewidth = 0.28, linetype = 3) +
    annotate("text", x = n_genes * 0.02, y = 1, label = if (literal_labels) numerator else paste0(label(numerator), "-correlated"),
             hjust = 0, size = 2.05, colour = "white", fontface = "bold") +
    annotate("text", x = n_genes * 0.98, y = 1, label = if (literal_labels) denominator else paste0(label(denominator), "-correlated"),
             hjust = 1, size = 2.05, colour = "white", fontface = "bold") +
    scale_x_continuous(expand = c(0, 0)) +
    coord_cartesian(xlim = c(1, n_genes), expand = FALSE) +
    theme_void() +
    theme(legend.position = "none", plot.margin = margin(0, 5, 0, 5))
  metric_plot <- ggplot(curve_table, aes(rank, metric)) +
    geom_hline(yintercept = 0, colour = "#9DA7AF", linewidth = 0.3) +
    geom_vline(xintercept = zero_cross, colour = "#6F7B85", linewidth = 0.35, linetype = 3) +
    geom_ribbon(aes(ymin = 0, ymax = pmax(metric, 0)), fill = alpha(numerator_ink, 0.5)) +
    geom_ribbon(aes(ymin = pmin(metric, 0), ymax = 0), fill = alpha(denominator_ink, 0.5)) +
    geom_line(colour = "#65737E", linewidth = 0.25) +
    annotate("text", x = zero_cross, y = 0,
             label = paste0("Zero cross: rank ", comma(zero_cross)),
             vjust = -0.6, hjust = 0.5, size = 2, colour = MID_GREY) +
    scale_x_continuous(limits = c(1, n_genes), expand = c(0, 0), labels = comma) +
    labs(x = "Rank in ordered gene list", y = "Wald statistic") +
    theme_publication(7.4) +
    theme(panel.grid.major.x = element_blank(), plot.margin = margin(0, 5, 4, 5))
  es_plot / hits_plot / strip_plot / metric_plot + patchwork::plot_layout(heights = c(3.2, 0.9, 0.27, 1.25))
}

