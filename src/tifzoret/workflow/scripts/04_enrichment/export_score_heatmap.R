#!/usr/bin/env Rscript
# ┌─ TIFZORET STAGE ────────────────────────────────────────────────
# │ STAGE:     04_enrichment / export_score_heatmap.R
# │ WHAT:      Render one pathway's activity heatmap from a finished run
# │ WHY:       Lets the browser workspace export a selected pathway's activity panel
# │            with the same renderer the batch stage used
# │ HOW:       Reads the saved sample-score matrix, takes the requested row, and
# │            draws it through score_heatmap.R with the supplied options
# │ INPUTS:    The saved score matrix, a pathway term, a JSON options file carrying
# │            groups, scale and caption, and a destination path
# │ PRODUCES:  The requested heatmap figure at the destination path
# │ CALLED BY: The study workspace pathway view (src/tifzoret/web/pathways.py)
# │ ENV:       workflow/envs/r.yaml
# └─────────────────────────────────────────────────────────────────
# Render a selected row of the saved pathway activity matrix with the Figure 1F constructor.
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
source(file.path(dirname(script), "..", "utils.R"))
source(file.path(dirname(script), "score_heatmap.R"))
matrix_path <- args[1]; term <- args[2]; options <- jsonlite::read_json(args[3], simplifyVector=TRUE)
design <- options$samples
scores <- readr::read_tsv(matrix_path, col_types=readr::cols(.default=readr::col_character()),
                          name_repair="check_unique", show_col_types=FALSE)
row <- scores[scores$pathway == term, , drop=FALSE]
stopifnot(nrow(row) == 1L, !anyDuplicated(design$sample), all(design$sample %in% names(scores)))
raw <- matrix(as.numeric(unlist(row[,design$sample], use.names=FALSE)), nrow=1,
              dimnames=list(term, design$sample))
stopifnot(all(is.finite(raw)))
z <- row_zscore(raw, 1.5)
condition <- setNames(design$label, design$sample)
palette <- setNames(design$color, design$label)
palette <- palette[!duplicated(names(palette))]
labels <- if (options$ids) design$sample else rep("", nrow(design))
width <- max(8, ncol(raw) * .43 + 2.2)
caption <- unlist(lapply(strsplit(options$caption, "\n", fixed=TRUE)[[1]], function(line) {
  strwrap(line, width=floor(width * 15))
}))
ht <- pathway_score_heatmap(z, condition, palette, options$method, labels, unique(design$label),
  column_split=factor(design$label, levels=unique(design$label)), column_gap=grid::unit(2, "mm"),
  height=grid::unit(11, "mm"),
  cell_fun=function(j, i, x, y, width, height, fill) {
    grid::grid.text(sprintf("%.4f", raw[i,j]), x, y,
      gp=grid::gpar(fontsize=7, col=if (abs(z[i,j]) > 1.05) "white" else NAVY))
  })
title <- stringr::str_wrap(options$title, width=floor(width * 8))
title_lines <- length(strsplit(title, "\n", fixed=TRUE)[[1]])
height <- 2.85 + (title_lines - 1) * .18 + length(caption) * .15 + if (options$ids) max(nchar(labels)) * .035 else 0
save_complexheatmap_pair(ht, args[4], width, height, dpi=600, caption=caption, title=title)
