# =============================================================================
# Shared figure style
# =============================================================================
# WHY THIS EXISTS. Every panel script in module 12 declared its own palette constants and
# its own `thm()`, so five files carried five near-copies of the same intent and the set
# drifted: some panels left-aligned titles and others centred them, axis text was navy in
# one script and grey in another, and the reds were three different reds. A figure SET reads
# as designed or as assembled, and that difference is almost entirely consistency rather
# than the quality of any single panel.
#
# WHERE THE PALETTE COMES FROM. ColorBrewer RdBu for the diverging pair and Dark2 for the
# qualitative extras, adopted from cosmic-impact's `viz/r_plots.py` so the two projects
# agree. Both are perceptually validated and colourblind-safe, which hand-picked hexes --
# the previous #183B56 / #B22222 / #697783 among them -- are not.
#
# WHY theme_classic AND NOT theme_minimal. theme_minimal's full grey grid competes with the
# marks in a dense panel, and most of these panels are dense. theme_classic draws axes and
# nothing else, with a faint horizontal grid kept because reading a value off a bar or a
# boxplot needs it. Vertical grid is dropped: on a categorical axis it separates nothing.
# =============================================================================

#: ColorBrewer RdBu (diverging) -- for anything with a signed or ordered meaning.
HL_ROYAL_BLUE <- "#2166ac"
HL_BRICK_RED <- "#b2182b"
HL_LIGHT_BLUE <- "#67a9cf"
HL_LIGHT_RED <- "#ef8a62"

#: ColorBrewer Dark2 (qualitative) -- for unordered categories.
HL_EMERALD <- "#1b9e77"
HL_ORANGE <- "#d95f02"
HL_PURPLE <- "#7570b3"

#: Structural greys. Text is black rather than a tinted navy: on a white page a near-black
#: with a hue reads as faded, and axis labels are the last thing that should.
HL_INK <- "black"
HL_MUTED <- "gray30"
HL_GRID <- "gray92"
HL_EMPTY <- "gray88" # "not measured", which must not be confusable with a low value

#: Ordered ramp for a quantity with a meaningful zero.
HL_SEQ <- c("white", HL_LIGHT_RED, HL_BRICK_RED)

#: Diverging ramp, blue-white-red, for a quantity where zero is the midpoint and a measured
#: zero must be visibly a VALUE rather than the absence of one.
HL_DIV <- c(HL_ROYAL_BLUE, "white", HL_BRICK_RED)

#' Categorical fill for design cells, stable across panels.
#'
#' Assigning colours in sorted order means a cell keeps its colour between figures, so a
#' reader who learns that red is dLEC_baseline in one panel is not retrained by the next.
#'
#' @param cells Character vector of design-cell names; sorted internally.
#' @return Named character vector of hex colours.
hl_cell_palette <- function(cells) {
  cells <- sort(unique(as.character(cells)))
  base <- c(HL_BRICK_RED, HL_ROYAL_BLUE, HL_EMERALD, HL_ORANGE, HL_PURPLE,
            HL_LIGHT_RED, HL_LIGHT_BLUE)
  out <- if (length(cells) <= length(base)) {
    base[seq_along(cells)]
  } else {
    grDevices::colorRampPalette(base)(length(cells))
  }
  stats::setNames(out, cells)
}

#' The shared publication theme.
#'
#' @param base_size Base font size in points. Sub-elements are offset from it rather than
#'   scaled by `rel()`, so a panel rendered at a different size keeps its proportions
#'   legible instead of shrinking its labels below readability.
#' @param grid Which grid lines to keep: "y" (default), "x", "both" or "none".
#' @return A ggplot2 theme object.
hl_theme <- function(base_size = 11, grid = c("y", "x", "both", "none")) {
  grid <- match.arg(grid)
  th <- ggplot2::theme_classic(base_size = base_size, base_family = "sans") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 2, hjust = 0),
      plot.subtitle = ggplot2::element_text(size = base_size - 1, colour = HL_MUTED,
                                           hjust = 0, lineheight = 1.15),
      plot.caption = ggplot2::element_text(size = base_size - 2, colour = HL_MUTED,
                                          hjust = 0, lineheight = 1.15),
      axis.title = ggplot2::element_text(size = base_size, colour = HL_INK),
      axis.text = ggplot2::element_text(size = base_size - 1, colour = HL_INK),
      strip.background = ggplot2::element_rect(fill = "white", colour = NA),
      strip.text = ggplot2::element_text(face = "bold", size = base_size - 1,
                                        colour = HL_INK),
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = base_size - 1),
      legend.key = ggplot2::element_rect(fill = "white", colour = NA),
      legend.background = ggplot2::element_rect(fill = "white", colour = NA),
      # Top-left, not floating inside the panel: cosmic-impact pins it at c(0.80, 0.90),
      # which works for a single sparse scatter and collides with the marks in a dense one.
      legend.position = "top",
      legend.justification = "left",
      plot.margin = ggplot2::margin(10, 15, 10, 10)
    )
  th + switch(grid,
    y = ggplot2::theme(
      panel.grid.major.y = ggplot2::element_line(colour = HL_GRID, linewidth = 0.3)),
    x = ggplot2::theme(
      panel.grid.major.x = ggplot2::element_line(colour = HL_GRID, linewidth = 0.3)),
    both = ggplot2::theme(
      panel.grid.major = ggplot2::element_line(colour = HL_GRID, linewidth = 0.3)),
    none = ggplot2::theme()
  )
}

#' Theme for a panel whose marks fill the plotting area, such as a heatmap or a matrix.
#'
#' A grid line drawn under an opaque tile is ink that renders nowhere, and the axis line
#' along the edge of a matrix reads as a stray rule.
hl_theme_matrix <- function(base_size = 11) {
  hl_theme(base_size, grid = "none") +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    )
}


# =============================================================================
# Display labels
# =============================================================================
# WHY THIS IS CONFIG-DRIVEN AND NOT A LOOKUP TABLE IN THE CODE. Design-cell names come from
# the sample sheet, so they are whatever the experimenter typed: "flox" and "dLEC" here,
# something else in the next cohort. Those are correct as data keys and unreadable as axis
# labels -- "flox" is short for "floxed", meaning the gene is flanked by LoxP sites and
# therefore INTACT unless Cre is present, so the flox animals are the controls and nothing
# in the string says so.
#
# The engine cannot know that mapping. Hard-coding flox -> "Control" would be the same
# defect as the study config that used to live in this package: correct for one cohort and
# wrong for every other. So the analysis declares `design.labels` and the figures apply it,
# falling back to the raw key when no label is given -- an unlabelled cell shows its real
# name rather than a guess.

#' Map raw design-cell or factor values to display labels.
#'
#' @param x Character vector of raw values.
#' @param labels Named character vector or list from `design.labels`; names are raw values.
#'   An empty or NULL map returns `x` unchanged.
#' @return Character vector the same length as `x`.
#'
#' @examples
#' hl_relabel(c("flox_tdln", "other"), list(flox_tdln = "Control, tumour"))
hl_relabel <- function(x, labels = NULL) {
  x <- as.character(x)
  if (is.null(labels) || !length(labels)) return(x)
  labels <- unlist(labels)
  hit <- x %in% names(labels)
  x[hit] <- unname(labels[x[hit]])
  x
}

#' Relabel a factor, preserving level order.
#'
#' Applied to a factor rather than to its values so a panel that has already ordered its
#' categories -- by effect size, or by design -- keeps that order under new names.
hl_relabel_factor <- function(f, labels = NULL) {
  if (!is.factor(f)) f <- factor(f)
  levels(f) <- hl_relabel(levels(f), labels)
  f
}

#' Relabel a CONTRAST identifier, which names two design cells at once.
#'
#' The ancestry and integration tables identify a comparison as the two cell names joined by a
#' separator -- "dLEC_baseline__flox_baseline". `hl_relabel` cannot touch that: the whole
#' string is not a key in `design.labels` and never will be, because the map is declared per
#' cell and there are O(n^2) pairs. So the panels that facet or axis-label by contrast kept
#' showing raw keys even in analyses that had declared a label for every cell -- and a facet
#' strip is where a reader's eye lands first, so it is the worst place to leave a raw key.
#'
#' Splits, relabels each side, and rejoins with a readable separator.
#'
#' @param x Character vector of contrast identifiers.
#' @param labels Named character vector or list from `design.labels`.
#' @param sep Separator in the identifier. Default matches the pipeline's own convention.
#' @param join Separator in the OUTPUT. " vs " rather than "__", because the label is prose.
#' @return Character vector the same length as `x`.
#'
#' @examples
#' hl_relabel_contrast("a_x__b_y", list(a_x = "Treated", b_y = "Control"))
#' # "Treated vs Control"
hl_relabel_contrast <- function(x, labels = NULL, sep = "__", join = " vs ") {
  x <- as.character(x)
  if (is.null(labels) || !length(labels)) return(x)
  vapply(x, function(one) {
    if (is.na(one)) return(NA_character_)
    parts <- strsplit(one, sep, fixed = TRUE)[[1]]
    # Not a pair in the expected shape: relabel it whole and leave it otherwise untouched
    # rather than mangling an identifier this function does not understand.
    if (length(parts) < 2L) return(hl_relabel(one, labels))
    paste(hl_relabel(parts, labels), collapse = join)
  }, character(1), USE.NAMES = FALSE)
}
