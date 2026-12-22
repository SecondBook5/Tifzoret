#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
source(file.path(dirname(script_path), "..", "utils.R"))
source(file.path(dirname(script_path), "curve_style.R"))
suppressPackageStartupMessages(library(patchwork))
folder <- args[1]; term <- args[2]; destination <- args[3]; verdict <- args[4]
table <- readr::read_tsv(file.path(folder, "fgsea.tsv"), show_col_types=FALSE)
row <- table[table$pathway == term, ,drop=FALSE]
stopifnot(nrow(row)==1)
inputs <- readRDS(file.path(folder, "curve_inputs.rds"))
curve <- running_enrichment(inputs$ranks, inputs$sets[[term]])
curve$leading_edge <- curve$gene_symbol %in% strsplit(row$leadingEdge[[1]], ";", fixed=TRUE)[[1]]
if (length(args) >= 9L) {
  if (nzchar(args[7])) row$pathway_label <- args[7]
  plot <- build_curve(curve, row, args[5], args[6], args[8], args[9], literal_labels=TRUE)
} else {
  plot <- build_curve(curve, row, inputs$numerator, inputs$denominator)
}
if (nzchar(verdict)) plot <- plot + patchwork::plot_annotation(caption=paste(
  stringr::str_wrap(strsplit(verdict, "\n", fixed=TRUE)[[1]], 100), collapse="\n"),
  theme=theme(plot.caption=element_text(size=8, hjust=0, colour=NAVY)))
save_plot_pair(plot, destination, 8, 6.8, dpi=600)
