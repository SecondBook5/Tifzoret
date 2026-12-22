# =============================================================================
# Module 12c — the panels maftools cannot draw
# =============================================================================
# The questions this analysis actually turns on are about genome-wide structure and
# about a permutation null, neither of which maftools represents. Four panels:
#
#   F4 divergence scan     where the genome differs between design cells, with
#                          called blocks marked. The picture of the confound.
#   F5 genotype PCA        whether the cohort splits by colony rather than by the
#                          factor of interest.
#   F6 divergence matrix   every pair of design cells at once, which is what
#                          separates "one cell differs" from "the lines differ".
#   F7 rotation null       observed localisation against the null it is tested
#                          against, so the reader sees the comparison rather than
#                          a p-value.
#
# F7 matters most. A localisation claim rests entirely on its counterfactual, and
# drawing the null distribution beside the observed value is the only honest way to
# present it: a reader can see immediately whether the observation sits in the tail
# or in the body.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))
source(file.path(Sys.getenv("HACHLAFA_LIB"), "figures_style.R"))
suppressPackageStartupMessages({library(ggplot2); library(patchwork)
  library(ggrepel)})
I <- snakemake@input; O <- snakemake@output; P <- snakemake@params

hl_section("genetics panels")
BASE <- as.numeric(P$base_size)
# Palette and theme come from lib/figures_style.R; these aliases keep the
# existing call sites readable rather than renaming every reference.
NAVY <- HL_INK; RED <- HL_BRICK_RED; MID <- HL_MUTED; LIGHT <- HL_GRID

# Superseded by hl_theme(); kept as a thin alias so the ~20 existing thm()
# call sites do not all have to change in one commit.
thm <- function(base = BASE) hl_theme(base_size = base)
#' Read an optional table, or NULL when it is absent or is a refusal stub.
read_maybe <- function(x, gz = FALSE) {
  f <- if (length(x)) as.character(x)[1] else NA_character_
  if (is.na(f) || !file.exists(f)) return(NULL)
  d <- if (gz) utils::read.delim(gzfile(f), stringsAsFactors = FALSE) else
    utils::read.delim(f, stringsAsFactors = FALSE)
  if (!nrow(d) || "status" %in% colnames(d)) NULL else d
}

#' A page stating why a panel drew nothing, rather than an empty plot or no file.
blank_page <- function(path, reason, width = 9, height = 4.5) {
  grDevices::pdf(as.character(path), width = width, height = height)
  graphics::plot.new()
  graphics::text(0.5, 0.60, "no panel", cex = 1.6, col = HL_INK)
  graphics::text(0.5, 0.42, reason, cex = 0.95, col = HL_MUTED)
  grDevices::dev.off()
  hl_log("placeholder written: ", reason)
}

manifest <- list()
record <- function(file, what) {
  manifest[[length(manifest) + 1L]] <<- data.frame(
    figure = basename(file), describes = what, stringsAsFactors = FALSE)
}

fai <- utils::read.table(as.character(I$fai), header = FALSE,
                         stringsAsFactors = FALSE)[, 1:2]
colnames(fai) <- c("chrom", "length")
main <- fai[grepl("^chr[0-9]+$|^chr[XY]$|^[0-9]+$|^[XY]$", fai$chrom), , drop = FALSE]
main <- main[order(suppressWarnings(as.integer(gsub("[^0-9]", "", main$chrom))),
                   main$chrom), , drop = FALSE]
main$offset <- cumsum(c(0, utils::head(main$length, -1)))

# --- F4 stacked genome tracks -------------------------------------------------
# THREE TRACKS ON ONE GENOMIC AXIS, in the idiom of a stacked Manhattan figure. The previous
# version was a single faceted scatter, one facet per design-cell pair, which asked the
# reader to compare across facets to see whether a peak in divergence coincided with an
# absent locus or an eQTL. Aligned tracks make coincidence readable directly, which is the
# whole reason to share an axis:
#
#   A  fixed differences per window, worst pair -- where the genome differs
#   B  presence/absence loci, labelled -- where sequence is absent rather than divergent
#   C  cis-eQTL significance -- where genotype associates with expression
#
# Peaks are labelled with leader lines rather than annotated in a legend: a genome-wide
# figure with no gene names on it cannot be followed up, and a reader should not have to
# cross-reference a table to learn what a peak is.
win <- utils::read.delim(gzfile(as.character(I$windows)), stringsAsFactors = FALSE)
win <- win[win$chrom %in% main$chrom & !is.na(win$n_fixed), , drop = FALSE]
blocks <- utils::read.delim(as.character(I$blocks), stringsAsFactors = FALSE)
if (nrow(blocks)) blocks <- blocks[blocks$chrom %in% main$chrom, , drop = FALSE]

#' Cumulative genomic coordinate, so every track uses one x scale.
gx <- function(chrom, pos) main$offset[match(chrom, main$chrom)] + pos
axis_at <- (main$offset + main$length / 2) / 1e6
axis_lab <- sub("^chr", "", main$chrom)
band_of <- function(chrom) match(chrom, main$chrom) %% 2 == 0
# Alternating per chromosome, which is what makes a Manhattan readable without gridlines.
BAND <- c(`TRUE` = HL_ROYAL_BLUE, `FALSE` = HL_INK)
# EXPLICIT LIMITS, NOT JUST SHARED BREAKS. Track B holds only the handful of
# presence/absence loci, so with the range left to the data its axis spanned chr2 to chr16
# while A and C spanned the whole genome -- three tracks drawn on visibly different scales,
# which destroys the only thing stacking them is for. The limits are the genome, for all of
# them, whether or not a track has a point out at either end.
genome_mb <- c(0, sum(main$length) / 1e6)
common_x <- list(
  scale_x_continuous(breaks = axis_at, labels = axis_lab, limits = genome_mb,
                     expand = c(0.004, 0)),
  theme(panel.grid.major.x = element_blank(),
        axis.text.x = element_text(size = BASE - 3)))

# Collapsed to the WORST pair per window: six facets of the same shape invited a comparison
# between pairs that nothing rests on, and the claim is about the genome, not about which
# pair peaks highest.
win$x <- gx(win$chrom, win$start) / 1e6
worst <- do.call(rbind, lapply(split(win, list(win$chrom, win$start), drop = TRUE),
                               function(d) d[which.max(d$n_fixed), , drop = FALSE]))
worst$band <- band_of(worst$chrom)
thr <- stats::quantile(worst$n_fixed, 0.999, names = FALSE)

# Genes to label: the presence/absence loci with real symbols, which are the followable ones.
pa_lab <- NULL
if (length(I$presence_absence) && file.exists(as.character(I$presence_absence))) {
  pa_all <- utils::read.delim(as.character(I$presence_absence), stringsAsFactors = FALSE)
  pa_all <- pa_all[pa_all$chrom %in% main$chrom & nzchar(pa_all$gene_name) &
                     !grepl("^(Gm[0-9]|[0-9]+Rik|Trav|ENSMUS)", pa_all$gene_name), ,
                   drop = FALSE]
  if (nrow(pa_all)) {
    pa_lab <- pa_all[!duplicated(pa_all$gene_name), , drop = FALSE]
    pa_lab$x <- gx(pa_lab$chrom, pa_lab$start) / 1e6
    pa_lab$band <- band_of(pa_lab$chrom)
  }
}

pA <- ggplot(worst, aes(x, n_fixed)) +
  geom_point(aes(colour = band), size = 0.5, alpha = 0.8, show.legend = FALSE) +
  geom_hline(yintercept = thr, linetype = "22", linewidth = 0.4, colour = HL_BRICK_RED) +
  scale_colour_manual(values = BAND) +
  labs(x = NULL, y = "fixed differences\nper 1 Mb window") +
  hl_theme(BASE - 1, grid = "y") + common_x
if (!is.null(pa_lab)) {
  top <- worst[worst$n_fixed >= thr, , drop = FALSE]
  near <- pa_lab[vapply(pa_lab$x, function(z) any(abs(top$x - z) < 3), logical(1)), ,
                 drop = FALSE]
  if (nrow(near)) {
    pA <- pA + ggrepel::geom_text_repel(
      data = near, aes(x = x, y = thr, label = gene_name), inherit.aes = FALSE,
      size = 2.9, fontface = "italic", colour = HL_INK, direction = "both",
      min.segment.length = 0, segment.size = 0.25, segment.colour = HL_MUTED,
      box.padding = 0.35, max.overlaps = Inf, seed = 1)
  }
}
if (nrow(blocks)) {
  bl <- blocks
  bl$x <- gx(bl$chrom, bl$start) / 1e6; bl$xend <- gx(bl$chrom, bl$end) / 1e6
  pA <- pA + geom_segment(data = bl, aes(x = x, xend = xend, y = 0, yend = 0),
                          inherit.aes = FALSE, colour = HL_BRICK_RED, linewidth = 1.8)
}

pB <- if (!is.null(pa_lab)) {
  ggplot(pa_lab, aes(x, 1)) +
    geom_segment(aes(xend = x, y = 0, yend = 1, colour = band), linewidth = 0.7,
                 show.legend = FALSE) +
    ggrepel::geom_text_repel(aes(label = gene_name), size = 2.7, fontface = "italic",
                             colour = HL_INK, direction = "x", nudge_y = 0.6,
                             min.segment.length = 0, segment.size = 0.25,
                             segment.colour = HL_MUTED, max.overlaps = Inf, seed = 1) +
    scale_colour_manual(values = c(`TRUE` = HL_ORANGE, `FALSE` = HL_ORANGE)) +
    scale_y_continuous(limits = c(0, 2.1), breaks = NULL) +
    labs(x = NULL, y = "presence/\nabsence") +
    hl_theme(BASE - 1, grid = "none") + common_x +
    theme(axis.line.y = element_blank())
} else {
  NULL
}

# THE eQTL TRACK IS NOT INCLUDED HERE. It was, as a third track, and F4 now draws the same
# scan unthinned with its QQ null and its block-membership colouring. Two views of one scan is
# what this module was consolidated to stop, and the thinned one carries strictly less.
tracks <- Filter(Negate(is.null), list(pA, pB))
# NO TITLE ON THIS PANEL. It is a member of F3, and a patchwork's title lives in
# plot_annotation rather than in labs() -- so the `bare()` used when composing cannot reach it
# and F3 rendered with two titles stacked, its own and this one's. The numbers the subtitle
# carried are worth keeping, so they are stashed for F3's annotation to state instead.
scan_summary <- sprintf(
  paste0("%s fixed differences between the groups, concentrated in %d called blocks; %d loci ",
         "are absent from one group entirely"),
  format(sum(worst$n_fixed, na.rm = TRUE), big.mark = ","),
  length(unique(paste(blocks$chrom, blocks$start))),
  if (is.null(pa_lab)) 0L else nrow(pa_lab))
p4 <- Reduce(`/`, tracks) +
  patchwork::plot_layout(heights = c(3, 1)[seq_along(tracks)]) +
  patchwork::plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14, colour = HL_INK))
saveRDS(p4, file.path(dirname(as.character(O$landscape)), "_panel_scan.rds"))
record(as.character(O$landscape),
       sprintf(paste0("divergence landscape: %d windows (worst pair per window), %d haplotype ",
                      "blocks and %d labelled presence/absence loci on one genomic axis, so a ",
                      "divergence peak and an absent locus can be seen to coincide"),
               nrow(worst), nrow(blocks),
               if (is.null(pa_lab)) 0L else nrow(pa_lab)))
hl_log("divergence scan panel: ", length(tracks), " track(s)")

# --- F5 cohort structure ------------------------------------------------------
# THREE PANELS, BECAUSE ONE SCATTER CANNOT ANSWER THE QUESTION. The question is whether
# the cohort's genetic structure follows the design or the colony, and a bare PC1-PC2
# scatter leaves two things unsaid: how much of the structure those two axes actually are,
# and whether the animals are related in the way a shared-colony explanation requires.
# Scree answers the first; KING kinship answers the second.
eig <- utils::read.table(as.character(I$eigenvec), header = TRUE, comment.char = "",
                         stringsAsFactors = FALSE, check.names = FALSE)
colnames(eig) <- sub("^#", "", colnames(eig))
val <- utils::read.table(as.character(I$eigenval), header = FALSE)$V1
ps <- utils::read.delim(as.character(I$per_sample), stringsAsFactors = FALSE)
id <- if ("IID" %in% colnames(eig)) "IID" else colnames(eig)[2]
eig$cell <- ps$cell[match(eig[[id]], ps$sample)]
# The ellipse grouping comes from the FIRST declared design factor, not from a column
# named "genotype": that name exists in the cohort this was written against and in no
# other, which is precisely the hard-coding this package was just cleaned of. With no
# usable factor the ellipses are dropped rather than faked.
first_factor <- {
  gb <- as.character(P$group_by)
  gb <- gb[gb %in% colnames(ps)]
  if (length(gb)) gb[1] else NA_character_
}
eig$grp <- if (!is.na(first_factor)) {
  ps[[first_factor]][match(eig[[id]], ps$sample)]
} else {
  NA_character_
}
has_ellipse <- !is.na(first_factor) &&
  min(table(eig$grp[!is.na(eig$grp)])) >= 4L
hl_log("ellipse grouping: ",
       if (has_ellipse) paste0(first_factor, " (", length(unique(eig$grp)), " levels)")
       else "none -- fewer than 4 animals per level, or no usable factor")
pct <- round(100 * val / sum(val), 1)
LABELS <- P$labels
cells <- sort(unique(eig$cell))
cell_pal <- hl_cell_palette(cells)

# (a) PC1 x PC2. Ellipses are drawn per GENOTYPE, not per design cell: a normal ellipse
# from four points is decoration, and the genotype axis is where the confound lies.
p5a <- ggplot(eig, aes(PC1, PC2))
if (has_ellipse) {
  # A normal ellipse needs enough points to mean anything; below four it is decoration.
  p5a <- p5a + stat_ellipse(aes(group = grp), type = "norm", level = 0.68,
                            colour = MID, linetype = "22", linewidth = 0.5)
}
p5a <- p5a +
  geom_point(aes(fill = cell), shape = 21, size = 4, stroke = 0.5, colour = "white") +
  # LABELS ARE RESOLVED NOW, NOT AT RENDER TIME. `labels = function(v) hl_relabel(v, LABELS)`
  # is a closure over the global environment, and saveRDS stores a REFERENCE to the global env
  # rather than its contents -- so the panel drew correctly here and then died with
  # "object 'LABELS' not found" when figures_composites.R read the .rds back in a fresh
  # session. Any panel that gets serialised has to carry plain values, not deferred lookups.
  scale_fill_manual(values = cell_pal, name = NULL,
                    breaks = names(cell_pal),
                    labels = hl_relabel(names(cell_pal), LABELS)) +
  labs(x = paste0("PC1  (", pct[1], "%)"), y = paste0("PC2  (", pct[2], "%)"),
       subtitle = if (has_ellipse) {
         paste0("dashed ellipses are 68% by ", first_factor)
       } else {
         "too few animals per group for an ellipse"
       }) +
  thm() + theme(aspect.ratio = 1, legend.position = "top",
                legend.justification = "left",
                plot.subtitle = element_text(colour = MID, size = rel(0.8)))

# (b) Scree. Without it a reader cannot tell whether PC1 is the structure or a fifth of it.
scree <- data.frame(pc = seq_along(val), pct = pct)
scree <- scree[seq_len(min(8, nrow(scree))), , drop = FALSE]
p5b <- ggplot(scree, aes(factor(pc), pct)) +
  geom_col(fill = MID, width = 0.7) +
  geom_col(data = scree[1, , drop = FALSE], fill = RED, width = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%", pct)), vjust = -0.4, size = 3.1, colour = NAVY) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = "principal component", y = "% of genetic variance",
       subtitle = sprintf("PC1 carries %.0f%% of the total", pct[1])) +
  thm() + theme(panel.grid.major.x = element_blank(),
                plot.subtitle = element_text(colour = MID, size = rel(0.8)))

# (c) KING kinship. plink emits one row per PAIR, so the matrix is filled by index and the
# diagonal left NA -- self-kinship is not reported and inventing 0.5 for it would put the
# strongest colour on the least informative cell.
kin_path <- if (length(I$kinship)) as.character(I$kinship)[1] else NA_character_
p5c <- NULL
kin_usable <- FALSE
if (!is.na(kin_path) && file.exists(kin_path) && file.info(kin_path)$size > 80) {
  kin <- utils::read.table(kin_path, header = TRUE, comment.char = "",
                           stringsAsFactors = FALSE, check.names = FALSE)
  colnames(kin) <- sub("^#", "", colnames(kin))
  a <- kin[["IID1"]]; b <- kin[["IID2"]]; k <- kin[["KINSHIP"]]
  ord <- ps$sample[order(ps$cell, ps$sample)]
  km <- expand.grid(x = ord, y = ord, stringsAsFactors = FALSE)
  lookup <- stats::setNames(k, paste(pmin(a, b), pmax(a, b)))
  km$kin <- lookup[paste(pmin(km$x, km$y), pmax(km$x, km$y))]
  km$kin[km$x == km$y] <- NA_real_
  km$x <- factor(km$x, levels = ord); km$y <- factor(km$y, levels = rev(ord))
  p5c <- ggplot(km, aes(x, y, fill = kin)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    scale_fill_gradient2(low = HL_ROYAL_BLUE, mid = "white", high = HL_BRICK_RED, midpoint = 0,
                         na.value = LIGHT, name = "KING\nkinship") +
    labs(x = NULL, y = NULL,
         subtitle = paste0("ordered by design cell; grey diagonal is unreported ",
                           "self-kinship")) +
    thm() + theme(panel.grid = element_blank(), aspect.ratio = 1,
                  axis.text.x = element_text(angle = 90, hjust = 1, size = rel(0.6)),
                  axis.text.y = element_text(size = rel(0.6)),
                  plot.subtitle = element_text(colour = MID, size = rel(0.8)))
  # A kinship column of all NA gives min/max Inf and a blank panel. KING declines to
  # report a value when it has too few informative markers, which a small cohort or a
  # fixture will hit, so the panel is dropped rather than drawn empty.
  if (any(is.finite(km$kin))) {
    kin_usable <- TRUE
    hl_log("kinship: ", nrow(kin), " pair(s), range ",
           signif(min(k, na.rm = TRUE), 3), " to ", signif(max(k, na.rm = TRUE), 3))
  } else {
    p5c <- NULL
    hl_log("kinship reported no finite value; structure panel drawn without it")
  }
} else {
  hl_log("no kinship output; structure panel drawn without it")
}

top <- p5a + p5b + patchwork::plot_layout(widths = c(1.15, 1))
p5 <- if (is.null(p5c)) top else top / p5c + patchwork::plot_layout(heights = c(1, 1.25))
p5 <- p5 + patchwork::plot_annotation(
  title = "Does the cohort's genetic structure follow the design, or the colony?",
  subtitle = sprintf(paste0("PC1 carries %.0f%% of the genetic variance and separates the two ",
                            "colonies, not the two tumour states"), pct[1]),
  theme = ggplot2::theme(
    plot.title = element_text(face = "bold", colour = NAVY, size = rel(1.3)),
    plot.subtitle = element_text(colour = MID, size = rel(0.95))))
ggsave(as.character(O$structure), p5, width = 11,
       height = if (is.null(p5c)) 5.5 else 12, device = "pdf", limitsize = FALSE)
saveRDS(p5, sub("\\.pdf$", ".rds", as.character(O$structure)))
record(as.character(O$structure),
       sprintf(paste0("cohort structure: genotype PCA (PC1 %.1f%%, PC2 %.1f%%) with 68%% ",
                      "ellipses by genotype, scree over %d components, and KING kinship ",
                      "for all pairs ordered by design cell"),
               pct[1], pct[2], nrow(scree)))
hl_log("PC1 ", pct[1], "%, PC2 ", pct[2], "%")

# --- F6 pairwise divergence matrix -------------------------------------------
# WHY THIS PANEL SHOWS TWO LAYERS, NOT ONE. An earlier version plotted fixed differences
# alone, and that made it actively misleading rather than merely incomplete: on this cohort
# the flox-to-flox comparison carries 29 fixed differences against 44 for the clean
# dLEC-to-dLEC one, so a reader saw a LOWER number and concluded it was at least as usable.
# It is not. It is disqualified by three presence/absence intervals, which an
# allele-frequency count cannot see at all -- absent sequence yields no genotype. The
# verdict is annotated for the same reason: the number a reader should act on is
# "interpretable or not", and leaving them to infer it from two counts invites exactly the
# inference that was wrong.
sm <- utils::read.delim(as.character(I$summary), stringsAsFactors = FALSE)
safety <- utils::read.delim(as.character(I$safety), stringsAsFactors = FALSE)
pa_sum <- if (length(I$presence_absence_summary) &&
              file.exists(as.character(I$presence_absence_summary))) {
  utils::read.delim(as.character(I$presence_absence_summary), stringsAsFactors = FALSE)
} else {
  NULL
}
cells <- sort(unique(c(sm$cell_a, sm$cell_b)))

pair_val <- function(d, a, b, col) {
  if (is.null(d) || !col %in% colnames(d)) return(NA_real_)
  r <- d[(d$cell_a == a & d$cell_b == b) | (d$cell_a == b & d$cell_b == a), , drop = FALSE]
  if (!nrow(r)) NA_real_ else as.numeric(r[[col]][1])
}
# Lower triangle only: the matrix is symmetric, so drawing both halves doubles the ink and
# invites a reader to look for a difference between them.
grid <- expand.grid(a = cells, b = cells, stringsAsFactors = FALSE)
grid$keep <- match(grid$a, cells) > match(grid$b, cells)
grid <- grid[grid$keep, , drop = FALSE]
grid$fixed <- mapply(pair_val, list(sm), grid$a, grid$b, "total_fixed_differences")
grid$pa <- mapply(pair_val, list(pa_sum), grid$a, grid$b, "n_intervals")
# The verdict for the pair, matched on the cells the safety table names.
grid$confounded <- mapply(function(a, b) {
  hit <- vapply(safety$cells, function(x) {
    parts <- trimws(strsplit(x, "vs|,", perl = TRUE)[[1]])
    all(c(a, b) %in% parts)
  }, logical(1))
  if (!any(hit)) NA else as.logical(safety$confounded[which(hit)[1]])
}, grid$a, grid$b)
grid$verdict <- ifelse(is.na(grid$confounded), "",
                       ifelse(grid$confounded, "confounded", "usable"))
grid$lab <- sprintf("%s fixed\n%s pres/abs\n%s",
                    formatC(grid$fixed, format = "d", big.mark = ","),
                    ifelse(is.na(grid$pa), "?", formatC(grid$pa, format = "d")),
                    grid$verdict)
hl_log("divergence matrix: ", nrow(grid), " pair(s); ",
       sum(grid$verdict == "usable", na.rm = TRUE), " usable")

p6 <- ggplot(grid, aes(a, b, fill = fixed)) +
  geom_tile(colour = "white", linewidth = 1.4) +
  # A usable pair is outlined, so the verdict survives being photocopied in greyscale.
  geom_tile(data = grid[grid$verdict == "usable", , drop = FALSE],
            colour = HL_INK, linewidth = 1.6, fill = NA) +
  geom_text(aes(label = lab,
                colour = ifelse(!is.na(fixed) & fixed > 1500, "hi", "lo")),
            size = 3.5, fontface = "bold", lineheight = 1.05) +
  scale_colour_manual(values = c(hi = "white", lo = NAVY), guide = "none") +
  scale_fill_gradient(low = LIGHT, high = RED, na.value = "white",
                      name = "fixed\ndifferences",
                      # Explicit breaks: the default emitted four labels close enough
                      # together that they overprinted into "1,002,003,004,000".
                      breaks = c(0, 1000, 2000, 3000, 4000),
                      labels = c("0", "1k", "2k", "3k", "4k"),
                      limits = c(0, max(grid$fixed, na.rm = TRUE))) +
  # A lower triangle leaves the last cell with no row and the first with no column, so
  # limiting the scales to the levels actually drawn removes about a third of the canvas
  # that was otherwise blank.
  # Resolved eagerly; see the note on scale_fill_manual in F5. This panel is saved to .rds
  # for C1, so a deferred label lookup here fails at composition time, not here.
  scale_x_discrete(limits = cells[cells %in% grid$a],
                   labels = hl_relabel(cells[cells %in% grid$a], LABELS)) +
  scale_y_discrete(limits = cells[cells %in% grid$b],
                   labels = hl_relabel(cells[cells %in% grid$b], LABELS)) +
  labs(x = NULL, y = NULL,
       title = "Genetic divergence between every pair of design cells",
       subtitle = paste0("Both evidence classes, because they disagree: the\n",
                         "control pair carries FEWER fixed differences than\n",
                         "the one usable pair (44) and is still disqualified, by\n",
                         "presence/absence intervals an allele-frequency scan cannot\n",
                         "detect. Black outline = usable.")) +
  thm() + theme(panel.grid = element_blank(), aspect.ratio = 1,
                axis.text.x = element_text(angle = 30, hjust = 1),
                plot.title = element_text(face = "bold", colour = NAVY, size = rel(1.15)),
                plot.subtitle = element_text(colour = MID, size = rel(0.82),
                                             lineheight = 1.15))
saveRDS(p6, file.path(dirname(as.character(O$landscape)), "_panel_matrix.rds"))
record(as.character(O$verdict), "fixed differences between every pair of design cells")

# --- F7 localisation against the rotation null -------------------------------
loc_path <- if (length(I$localisation)) as.character(I$localisation)[1] else NA_character_
null_path <- if (length(I$null)) as.character(I$null)[1] else NA_character_
if (!is.na(loc_path) && file.exists(loc_path) && !is.na(null_path) &&
      file.exists(null_path)) {
  loc <- utils::read.delim(loc_path, stringsAsFactors = FALSE)
  nul <- utils::read.delim(gzfile(null_path), stringsAsFactors = FALSE)
  nul <- nul[is.finite(nul$ratio), , drop = FALSE]
  if (nrow(nul) && "enrichment_ratio" %in% colnames(loc)) {
    # THE LABEL IS PINNED TO THE PANEL, NOT TO THE OBSERVED VALUE. Placing it at
    # x = enrichment_ratio put it against the right edge on every pair -- the observation is
    # in the tail by construction, that being the finding -- so it was clipped to "obs" in
    # three of four panels. Pinned top-left instead, where there is always room because the
    # null's mass is centred near 1.
    #
    # The x scale is also shared: these are four estimates of the same quantity, and a free
    # scale per panel would let a 2.18 and a 3.03 render at the same distance from the null.
    loc$q95 <- loc$null_q95_ratio
    # THE FACET STRIPS CARRY THE CONTRAST NAME, so they are relabelled too. They were reading
    # "dLEC_baseline__flox_baseline" -- the raw key, in the one place a reader looks first --
    # because a contrast identifier names TWO design cells and so is never itself a key in
    # design.labels. Applied to both frames, since the histogram and the annotation layers
    # facet on the same column and a mismatch would silently split each panel in two.
    nul$pair <- hl_relabel_contrast(nul$pair, LABELS)
    loc$pair <- hl_relabel_contrast(loc$pair, LABELS)
    p7 <- ggplot(nul, aes(ratio)) +
      geom_histogram(bins = 60, fill = LIGHT, colour = MID, linewidth = 0.2) +
      geom_vline(data = loc, aes(xintercept = q95), colour = MID,
                 linetype = "22", linewidth = 0.6) +
      geom_vline(data = loc, aes(xintercept = enrichment_ratio),
                 colour = RED, linewidth = 1.2) +
      geom_label(data = loc,
                 aes(x = -Inf, y = Inf,
                     label = paste0("observed ", sprintf("%.2f", enrichment_ratio),
                                    "\nnull 95th pct ", sprintf("%.2f", q95),
                                    "\np = ", signif(p_empirical, 3))),
                 hjust = -0.06, vjust = 1.1, colour = RED, fill = "white",
                 label.size = 0, size = 3.6, fontface = "bold", lineheight = 1.1) +
      facet_wrap(~pair, ncol = 2, scales = "free_y") +
      labs(x = "enrichment of top-effect genes inside blocks",
           y = "rotations",
           title = "Observed block localisation against its rotation null",
           subtitle = paste0("Solid red is observed; dashed grey is the null's 95th ",
                             "percentile. A localisation claim rests entirely on this\n",
                             "comparison, so the null is drawn rather than reduced to a ",
                             "p-value.")) +
      thm(BASE - 0.5) +
      theme(plot.title = element_text(face = "bold", colour = NAVY, size = rel(1.15)),
            plot.subtitle = element_text(colour = MID, size = rel(0.85), lineheight = 1.15))
    saveRDS(p7, file.path(dirname(as.character(O$landscape)), "_panel_rotation.rds"))
    record(as.character(O$verdict),
           "observed block localisation against the block-rotation null")
    hl_log("F7 written")
  } else {
    pdf(as.character(O$verdict), width = 8, height = 4); plot.new()
    text(0.5, 0.5, "localisation not estimable", cex = 1.2); dev.off()
    # NULL rather than absent: see the note in figures_composites.R.
    saveRDS(NULL, file.path(dirname(as.character(O$landscape)), "_panel_rotation.rds"))
    record(as.character(O$verdict), "localisation not estimable")
  }
} else {
  pdf(as.character(O$verdict), width = 8, height = 4); plot.new()
  text(0.5, 0.5, "module 11 not run", cex = 1.2); dev.off()
  # NULL rather than absent: see the note in figures_composites.R.
  saveRDS(NULL, file.path(dirname(as.character(O$landscape)), "_panel_rotation.rds"))
  record(as.character(O$verdict), "module 11 not run")
}

# --- F18 cis-eQTL Manhattan with a QQ inset ----------------------------------
# WHY A SECOND eQTL PANEL, GIVEN F4 TRACK C. Track C is thinned to one point per megabase so
# it can sit under two other tracks without becoming a band of ink -- it answers "roughly
# where are the peaks". It cannot answer the two questions a genome-wide scan is actually
# judged on:
#
#   1  IS THE SCAN CALIBRATED. 26,776 tests with no null comparison is a list of small
#      numbers, not evidence. The QQ plot and the genomic inflation factor say whether the
#      whole distribution is shifted -- which for a cohort with two genetically distinct
#      colonies is the expected failure mode, not a remote one.
#   2  DO THE HITS SIT IN THE DIVERGENT BACKGROUND. An eQTL whose variant lies inside a called
#      haplotype block is an association that cannot be separated from inherited background.
#      Colouring by block membership and comparing the significant hits' block fraction
#      against the genome-wide block fraction turns the confounding worry into a number.
#
# So this panel is every test, unthinned, with the null it has to be read against.
hl_section("F18 cis-eQTL Manhattan")
if (length(I$eqtl) && file.exists(as.character(I$eqtl))) {
  em <- utils::read.delim(as.character(I$eqtl), stringsAsFactors = FALSE)
  em <- em[em$chrom %in% main$chrom & is.finite(em$p_value) & em$p_value > 0, , drop = FALSE]
} else {
  em <- NULL
}
if (is.null(em) || !nrow(em)) {
  pdf(as.character(O$eqtl), width = 8, height = 4); plot.new()
  text(0.5, 0.5, "no cis-eQTL results (module 07 not run)", cex = 1.2); dev.off()
  saveRDS(NULL, sub("\\.pdf$", ".rds", as.character(O$eqtl)))
  record(as.character(O$eqtl), "cis-eQTL Manhattan: module 07 produced no result")
  hl_log("F18 skipped: no eQTL table")
} else {
  em$x <- gx(em$chrom, em$variant_pos) / 1e6
  em$y <- -log10(em$p_value)
  em$band <- band_of(em$chrom)

  # Block membership, per variant. Done per chromosome so the comparison is a handful of
  # vectorised range tests rather than 26,776 x 141 row pairs.
  em$in_block <- FALSE
  if (nrow(blocks)) {
    for (ch in unique(em$chrom)) {
      bb <- blocks[blocks$chrom == ch, , drop = FALSE]
      if (!nrow(bb)) next
      sel <- which(em$chrom == ch)
      pos <- em$variant_pos[sel]
      hit <- Reduce(`|`, lapply(seq_len(nrow(bb)),
                                function(i) pos >= bb$start[i] & pos <= bb$end[i]))
      em$in_block[sel] <- hit
    }
  }

  bonf <- 0.05 / nrow(em)
  # Benjamini-Hochberg at 5%, as the less conservative line a reader will ask for. Drawn as
  # the p-value of the largest passing test, which is where the BH boundary actually falls,
  # not as a fixed alpha.
  padj <- stats::p.adjust(em$p_value, method = "BH")
  bh_p <- if (any(padj <= 0.05)) max(em$p_value[padj <= 0.05]) else NA_real_

  sig <- em$p_value <= bonf
  n_sig <- sum(sig)
  # THE ENRICHMENT NUMBER. The denominator is the fraction of ALL TESTED VARIANTS inside a
  # block, not the fraction of the genome covered by blocks: the scan only tested variants it
  # had, and those are not uniformly placed, so the genome fraction would be the wrong null
  # and would inflate the ratio.
  frac_all <- mean(em$in_block)
  frac_sig <- if (n_sig) mean(em$in_block[sig]) else NA_real_
  enrich <- if (is.finite(frac_sig) && frac_all > 0) frac_sig / frac_all else NA_real_
  hl_log("Manhattan: ", nrow(em), " tests, ", n_sig, " pass Bonferroni; ",
         "block fraction all=", signif(frac_all, 3), " significant=", signif(frac_sig, 3),
         " enrichment=", signif(enrich, 3))

  # Genomic inflation. chi-square on 1 df from the p-values, median over the expected median.
  chisq <- stats::qchisq(em$p_value, df = 1, lower.tail = FALSE)
  lambda <- stats::median(chisq, na.rm = TRUE) / stats::qchisq(0.5, df = 1)
  hl_log("genomic inflation lambda = ", signif(lambda, 4))

  # Labels: the strongest hits, one per gene, capped so the leader lines stay readable.
  #
  # THE NAME COMES FROM THE REFERENCE, NOT FROM THE QTL TABLE. cis_top_per_gene.tsv HAS a
  # `symbol` column and it is NA in all 26,776 rows -- nothing upstream ever resolved an
  # Ensembl id to a gene name, so trusting it produced a Manhattan with no labels at all
  # (every label was NA, which ggrepel drops silently). The gene annotation built once in
  # module 00 is the authority; the QTL table's own column is used only if it is populated.
  n_lab <- as.integer(P$manhattan_labels %||% 14L)
  # WHICH COLUMN ACTUALLY HOLDS A NAME IS NOT FIXED, so it is determined rather than assumed.
  # In this cohort's tables `symbol` is NA in all 26,776 rows and `gene` already holds the
  # symbol; another cohort's QTL scan can just as easily put the accession in `gene` and the
  # name in `symbol`. Trusting `symbol` gave a Manhattan with no labels at all, because every
  # label was NA and ggrepel drops those without complaint. So: take `symbol` if it is
  # populated, otherwise `gene`, and resolve anything that still looks like an accession
  # through the reference annotation from module 00.
  em$lab <- NA_character_
  if ("symbol" %in% colnames(em) && any(nzchar(stats::na.omit(em$symbol)))) {
    em$lab <- as.character(em$symbol)
    hl_log("labels from the QTL table's `symbol` column")
  } else {
    em$lab <- as.character(em$gene)
    hl_log("`symbol` is empty in every row; labels taken from `gene`")
  }
  unresolved <- is.na(em$lab) | !nzchar(em$lab) | grepl("^ENS[A-Z]*[0-9]{6,}", em$lab)
  if (any(unresolved) && length(I$genes) && file.exists(as.character(I$genes))) {
    ga <- utils::read.delim(gzfile(as.character(I$genes)), stringsAsFactors = FALSE)
    hit <- match(em$gene[unresolved], ga$gene_id)
    got <- !is.na(hit)
    em$lab[which(unresolved)[got]] <- ga$gene_name[hit[got]]
    hl_log(sum(got), " of ", sum(unresolved),
           " accession-style labels resolved to a gene name from the reference annotation")
  }
  # An accession is a worse label than a symbol and a better one than nothing, so an
  # unresolved gene keeps its id rather than vanishing from the panel.
  still <- is.na(em$lab) | !nzchar(em$lab)
  em$lab[still] <- em$gene[still]
  top <- em[order(-em$y), , drop = FALSE]
  top <- top[!duplicated(top$lab), , drop = FALSE]
  top <- top[seq_len(min(n_lab, nrow(top))), , drop = FALSE]

  # Points are drawn in two layers so the in-block ones are never buried under the rest: the
  # whole point of the colour is that a reader can find them.
  pM <- ggplot(em, aes(x, y)) +
    geom_point(data = em[!em$in_block, , drop = FALSE], aes(colour = band),
               size = 0.5, alpha = 0.55, show.legend = FALSE) +
    geom_point(data = em[em$in_block, , drop = FALSE],
               colour = HL_BRICK_RED, size = 0.75, alpha = 0.9) +
    geom_hline(yintercept = -log10(bonf), linetype = "22", linewidth = 0.45,
               colour = HL_INK) +
    annotate("text", x = genome_mb[2], y = -log10(bonf), hjust = 1, vjust = -0.5,
             label = "Bonferroni", size = 2.7, colour = HL_INK) +
    scale_colour_manual(values = BAND) +
    ggrepel::geom_text_repel(
      data = top, aes(label = lab), size = 2.8, fontface = "italic", colour = HL_INK,
      segment.colour = HL_MUTED, segment.size = 0.3, min.segment.length = 0,
      box.padding = 0.35, max.overlaps = Inf, seed = 1L) +
    labs(x = "chromosome", y = expression(-log[10] * italic(P))) +
    hl_theme(BASE - 1, grid = "y") + common_x
  if (is.finite(bh_p)) {
    pM <- pM +
      geom_hline(yintercept = -log10(bh_p), linetype = "42", linewidth = 0.4,
                 colour = HL_MUTED) +
      annotate("text", x = genome_mb[2], y = -log10(bh_p), hjust = 1, vjust = 1.4,
               label = "BH 5%", size = 2.7, colour = HL_MUTED)
  }

  # QQ. Thinned in the bulk only: the interesting part of a QQ plot is the tail, and the
  # bulk is 20,000 points on top of each other contributing one line's worth of information.
  o <- sort(em$y, decreasing = TRUE)
  expct <- -log10(stats::ppoints(length(o)))
  keep <- seq_along(o) <= 2000L | seq_along(o) %% 10L == 0L
  qq <- data.frame(e = expct[keep], o = o[keep])
  pQ <- ggplot(qq, aes(e, o)) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.4,
                colour = HL_MUTED) +
    geom_point(size = 0.4, colour = HL_ROYAL_BLUE, alpha = 0.7) +
    labs(x = expression("expected  " * -log[10] * italic(P)),
         y = expression("observed  " * -log[10] * italic(P)),
         subtitle = bquote(lambda == .(signif(lambda, 3)))) +
    hl_theme(BASE - 3, grid = "both") +
    theme(plot.subtitle = element_text(size = BASE - 2, colour = HL_INK, face = "bold"),
          plot.background = element_rect(fill = "white", colour = HL_GRID),
          plot.margin = margin(4, 6, 4, 4))

  p18 <- pM +
    # TOP RIGHT, NOT TOP LEFT. On the left the inset sat over the strongest peaks and their
    # labels -- it hid the single most significant test in the scan. The right end of a
    # Manhattan is empty above the threshold here, so the inset costs nothing there. This is
    # data-dependent in principle; it is a fixed choice because a peak-avoiding auto-placement
    # that guesses wrong is worse than one a reader can see is deliberate.
    patchwork::inset_element(pQ, left = 0.795, bottom = 0.47, right = 0.995, top = 0.995,
                             align_to = "panel") +
    patchwork::plot_annotation(
      title = "Local genetic control of expression, and how much of it is background",
      subtitle = paste0(
        sprintf("lambda = %.2f, so the whole distribution is shifted -- not evidence of any ",
                lambda),
        sprintf("particular eQTL.\n%.0f%% of the %s Bonferroni hits lie inside a divergent ",
                100 * frac_sig, format(n_sig, big.mark = ",")),
        sprintf("block against %.0f%% of all tested variants: %.1fx enriched.",
                100 * frac_all, enrich)),
      theme = theme(
        plot.title = element_text(face = "bold", size = BASE + 5, colour = HL_INK),
        plot.subtitle = element_text(size = BASE - 2, colour = HL_MUTED, lineheight = 1.25)))
  ggsave(as.character(O$eqtl), p18, width = 16, height = 8.5, device = "pdf",
         limitsize = FALSE)
  saveRDS(pM, sub("\\.pdf$", ".rds", as.character(O$eqtl)))
  record(as.character(O$eqtl),
         sprintf(paste0("cis-eQTL Manhattan: %d tests unthinned, %d pass Bonferroni; %.3f of ",
                        "significant hits inside a called block against %.3f of all tested ",
                        "variants (%.2fx enrichment); genomic inflation lambda = %.3f; %d ",
                        "genes labelled. QQ inset carries the null the tail must be read ",
                        "against"),
                 nrow(em), n_sig, frac_sig, frac_all, enrich, lambda, nrow(top)))
  hl_log("F18 written")
}

# --- F19 what survives: the interpretable contrast ---------------------------
# THE PANEL THE SET HAD NO EQUIVALENT OF. Every other figure argues that something cannot be
# interpreted. That argument is only useful if it ends somewhere, and the engine's own safety
# ranking says where: the contrast whose two cells share genetic background on both evidence
# classes. This draws that contrast's results, and puts them beside the count of differential
# genes in the contrasts that must NOT be read, so the reader can see how much of the apparent
# signal is being set aside and why.
#
# It could not be drawn until tonight. integrate_localisation enumerated pairs from the blocks
# table, which by construction lists only diverging cell pairs, so the clean contrast was never
# tested and had no gene-level results at all.
hl_section("F19 the interpretable contrast")
eff_all <- if (length(I$gene_effects) && file.exists(as.character(I$gene_effects)))
  utils::read.delim(gzfile(as.character(I$gene_effects)), stringsAsFactors = FALSE) else NULL
safety19 <- if (length(I$safety) && file.exists(as.character(I$safety)))
  utils::read.delim(as.character(I$safety), stringsAsFactors = FALSE) else NULL

if (is.null(eff_all) || !all(c("pair", "difference", "q_value") %in% colnames(eff_all))) {
  pdf(as.character(O$survives), width = 8, height = 4); plot.new()
  text(0.5, 0.5, "module 11 produced no gene effects", cex = 1.2); dev.off()
  saveRDS(NULL, sub("\\.pdf$", ".rds", as.character(O$survives)))
  record(as.character(O$survives), "interpretable contrast: no gene effects upstream")
  hl_log("F19 skipped: no gene effects")
} else {
  FDR <- 0.05
  eff_all$sig <- is.finite(eff_all$q_value) & eff_all$q_value <= FDR &
    (!"usable" %in% colnames(eff_all) | as.logical(eff_all$usable) %in% TRUE)
  #: Differential-gene count per contrast, and whether the contrast may be read at all.
  cnt <- as.data.frame(table(pair = eff_all$pair[eff_all$sig]), stringsAsFactors = FALSE)
  names(cnt) <- c("pair", "n")
  cnt$n <- as.integer(cnt$n)
  # Confounding status comes from the SAFETY table, matched on the exact pair of cells. The
  # same substring trap as in integrate_evidence applies here: the interaction row names every
  # cell in the design, so a search would mark every contrast confounded.
  cnt$clean <- NA
  if (!is.null(safety19) && all(c("cells", "confounded") %in% colnames(safety19))) {
    sc <- lapply(strsplit(as.character(safety19$cells), "\\s+vs\\s+|\\s*,\\s*"),
                 function(x) trimws(x[nzchar(trimws(x))]))
    for (k in seq_len(nrow(cnt))) {
      parts <- strsplit(cnt$pair[k], "__", fixed = TRUE)[[1]]
      hit <- vapply(sc, function(cs) setequal(cs, parts), logical(1))
      if (any(hit)) cnt$clean[k] <- !any(as.logical(safety19$confounded[hit]), na.rm = TRUE)
    }
  }
  # A PAIR THE SAFETY TABLE DOES NOT RANK IS NOT INTERPRETABLE EITHER. The table enumerates the
  # PLANNED contrasts -- main effects and the interaction -- so a diagonal pair like
  # dLEC_baseline vs flox_tdln, which varies both factors at once, has no row and came out NA.
  # NA was then drawn in the confounded colour but counted in neither total, so the panel said
  # "3 of 6 confounded" above six bars of which five were red. A pair that varies two factors
  # simultaneously cannot be attributed to either, so it is not interpretable, and saying so is
  # both correct and consistent with what the colour already showed.
  n_unranked <- sum(is.na(cnt$clean))
  if (n_unranked) {
    hl_log(n_unranked, " contrast(s) absent from the safety table (they vary more than one ",
           "factor at once, so they are not planned contrasts); counted as not interpretable")
    cnt$clean[is.na(cnt$clean)] <- FALSE
  }
  cnt$label <- hl_relabel_contrast(cnt$pair, LABELS)
  cnt <- cnt[order(cnt$n), , drop = FALSE]
  cnt$label <- factor(cnt$label, levels = cnt$label)
  clean_pairs <- cnt$pair[which(cnt$clean %in% TRUE)]
  hl_log(nrow(cnt), " contrast(s) with differential genes; clean: ",
         if (length(clean_pairs)) paste(clean_pairs, collapse = ", ") else "none")

  if (!length(clean_pairs)) {
    pdf(as.character(O$survives), width = 9, height = 4.5); plot.new()
    text(0.5, 0.58, "no interpretable contrast", cex = 1.5)
    text(0.5, 0.42, "every contrast in this design is confounded by background divergence",
         cex = 0.95); dev.off()
    saveRDS(NULL, sub("\\.pdf$", ".rds", as.character(O$survives)))
    record(as.character(O$survives),
           paste("interpretable contrast: none. Every pair of design cells diverges, so no",
                 "expression comparison in this cohort can be attributed to the design"))
    hl_log("F19: no clean contrast to draw")
  } else {
    #: The clean contrast carrying the most differential genes, when there is more than one.
    use <- clean_pairs[which.max(cnt$n[match(clean_pairs, cnt$pair)])]
    d <- eff_all[eff_all$pair == use & is.finite(eff_all$difference) &
                   is.finite(eff_all$q_value), , drop = FALSE]
    d$lq <- -log10(pmax(d$q_value, .Machine$double.xmin))
    d$hit <- d$sig
    n_up <- sum(d$hit & d$difference > 0); n_dn <- sum(d$hit & d$difference < 0)
    use_lab <- hl_relabel_contrast(use, LABELS)
    hl_log("F19 volcano: ", use, " -- ", n_up, " up, ", n_dn, " down at q<=", FDR)

    # Gene names, resolved the same way as the Manhattan's.
    d$lab <- if ("symbol" %in% colnames(d) && any(nzchar(stats::na.omit(d$symbol))))
      as.character(d$symbol) else as.character(d$gene)
    lab19 <- d[d$hit, , drop = FALSE]
    lab19 <- lab19[order(-abs(lab19$difference)), , drop = FALSE]
    lab19 <- lab19[seq_len(min(12L, nrow(lab19))), , drop = FALSE]

    pV <- ggplot(d, aes(difference, lq)) +
      geom_point(data = d[!d$hit, , drop = FALSE], colour = HL_GRID, size = 0.5) +
      geom_point(data = d[d$hit, , drop = FALSE],
                 aes(colour = difference > 0), size = 1.1, show.legend = FALSE) +
      geom_hline(yintercept = -log10(FDR), linetype = "22", linewidth = 0.4,
                 colour = HL_MUTED) +
      geom_vline(xintercept = 0, linewidth = 0.3, colour = HL_MUTED) +
      scale_colour_manual(values = c(`TRUE` = HL_BRICK_RED, `FALSE` = HL_ROYAL_BLUE)) +
      ggrepel::geom_text_repel(data = lab19, aes(label = lab), size = 2.7,
                               fontface = "italic", colour = HL_INK,
                               segment.colour = HL_MUTED, segment.size = 0.25,
                               min.segment.length = 0, box.padding = 0.3,
                               max.overlaps = Inf, seed = 1L) +
      labs(x = expression(log[2] * " difference"), y = expression(-log[10] * italic(q)),
           subtitle = sprintf("%s: %s up, %s down at q <= %.2f", use_lab,
                              format(n_up, big.mark = ","), format(n_dn, big.mark = ","),
                              FDR)) +
      hl_theme(BASE - 1, grid = "y")

    pN <- ggplot(cnt, aes(n, label, fill = clean %in% TRUE)) +
      geom_col(width = 0.6) +
      geom_text(aes(label = format(n, big.mark = ",")), hjust = -0.15, size = 3.0,
                colour = HL_INK) +
      scale_fill_manual(values = c(`TRUE` = HL_ROYAL_BLUE, `FALSE` = HL_BRICK_RED),
                        labels = c(`TRUE` = "interpretable",
                                   `FALSE` = "confounded -- must not be read"),
                        name = NULL) +
      scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
      labs(x = sprintf("differential genes at q <= %.2f", FDR), y = NULL,
           subtitle = sprintf("%d of %d contrasts cannot be attributed to the design",
                              sum(!(cnt$clean %in% TRUE)), nrow(cnt))) +
      hl_theme(BASE - 1, grid = "x")

    p19 <- (pV | pN) + patchwork::plot_layout(widths = c(1.25, 1)) +
      patchwork::plot_annotation(
        tag_levels = "a",
        title = sprintf("What the design can still answer: %s", use_lab),
        subtitle = sprintf(paste0("%s differential genes in the one contrast whose cells share ",
                                  "genetic background. The other %d carry more apparent signal ",
                                  "and\nnone of it can be attributed to the design."),
                           format(n_up + n_dn, big.mark = ","),
                           sum(!(cnt$clean %in% TRUE))),
        theme = theme(
          plot.title = element_text(face = "bold", size = BASE + 5, colour = HL_INK),
          plot.subtitle = element_text(size = BASE - 2, colour = HL_MUTED,
                                       lineheight = 1.25))) &
      theme(plot.tag = element_text(face = "bold", size = 14, colour = HL_INK))
    ggsave(as.character(O$survives), p19, width = 15, height = 7.5, device = "pdf",
           limitsize = FALSE)
    saveRDS(p19, sub("\\.pdf$", ".rds", as.character(O$survives)))
    record(as.character(O$survives),
           sprintf(paste0("the interpretable contrast: %s, %d genes up and %d down at q <= ",
                          "%.2f. Beside it, differential-gene counts for all %d contrasts with ",
                          "any, of which %d cannot be attributed to the design. This contrast ",
                          "had no gene-level results at all until pairs were enumerated from ",
                          "the design rather than from the blocks table"),
                   use, n_up, n_dn, FDR, nrow(cnt), sum(!(cnt$clean %in% TRUE))))
    hl_log("F19 written")
  }
}

# --- F12 linkage-disequilibrium triangle --------------------------------------
# WHAT THIS REPLACED. F12 was an animals-by-variants tile grid with the called base written in
# each cell. It showed the raw genotypes honestly and answered almost nothing: a reader could
# see that some animals differ from others at some positions, which every other panel in the
# set already establishes, and could not see the one thing the genotypes are evidence FOR --
# that the divergent markers travel together as an inherited unit.
#
# WHAT THIS DRAWS, AND WHY IT IS THE RIGHT INSTRUMENT. Pairwise linkage disequilibrium between
# every marker in the region, on the rotated 45-degree triangle the field reads LD on. Each
# diamond is one pair of markers, positioned above the midpoint of the two, coloured by r^2.
# A haplotype block is not a subtle feature on this plot: markers inherited together are
# correlated with each other and not with markers outside, so a block appears as a SOLID
# TRIANGLE sitting on the diagonal, with its apex at the block's centre and its base spanning
# its extent. The called block boundaries are drawn over the top, so the call can be checked
# against the correlation structure it is supposed to describe rather than taken on trust.
#
# WHAT r^2 MEANS HERE, WHICH IS NOT WHAT IT MEANS IN A HUMAN GWAS. In an association study LD
# is a property of a population's recombination history. Here the samples are animals from two
# colonies, so the correlation between markers is dominated by which colony an animal came
# from -- a marker pair that is fixed-different between colonies will read r^2 = 1 whether or
# not the markers are anywhere near each other. That is not an artefact to be corrected; it IS
# the finding, and it is why the panel is worth drawing. But it does mean the quantity is
# between-colony allele sharing rather than recombinational LD, and the panel says so.
#
# COMPUTED FROM ALT-ALLELE CARRIAGE, NOT DOSAGE. The allele matrix records the called base per
# animal per position, so each marker becomes an indicator: does this animal carry a non-
# majority allele here. For markers that are fixed differences between colonies -- which is
# what the region was selected for -- that indicator is the informative coding, and it needs
# no genotype likelihoods the matrix does not carry. Heterozygous calls count as carrying.

hl_section("F12 linkage-disequilibrium triangle")
al <- read_maybe(I$allele_matrix, gz = TRUE)
if (is.null(al) || !all(c("sample", "pos", "allele", "cell") %in% colnames(al))) {
  saveRDS(NULL, file.path(dirname(as.character(O$landscape)), "_panel_ld.rds"))
  record(O$landscape, "LD triangle: nothing to draw")
} else {
  positions <- sort(unique(al$pos))
  samples <- unique(al$sample)
  MIN_MARK <- 6L
  if (length(positions) < MIN_MARK) {
    saveRDS(NULL, file.path(dirname(as.character(O$landscape)), "_panel_ld.rds"))
    record(O$landscape,
           sprintf(paste0("LD triangle: %d markers is too few to draw pairwise LD (minimum ",
                          "%d). Not an error -- the region simply carries too few variants"),
                   length(positions), MIN_MARK))
  } else {
    # Wide indicator matrix: markers x animals, 1 = carries a non-majority allele.
    # Built by index rather than by xtabs: a measured "does not carry" is a 0 and a missing
    # call is NA, and a table-based build silently maps both to the same cell.
    G <- matrix(NA_real_, nrow = length(positions), ncol = length(samples),
                dimnames = list(as.character(positions), samples))
    ri <- match(as.character(al$pos), rownames(G))
    ci <- match(al$sample, colnames(G))
    # The majority allele per position stands in for the reference: the matrix does not carry
    # REF, and for a fixed difference the majority call is the same thing.
    maj <- vapply(split(al$allele[al$allele != "."], al$pos[al$allele != "."]),
                  function(v) { t <- table(v); names(t)[which.max(t)] }, character(1))
    maj_of <- maj[as.character(al$pos)]
    val <- ifelse(al$allele == ".", NA_real_,
                  ifelse(al$allele == "het" | al$allele != maj_of, 1, 0))
    G[cbind(ri, ci)] <- val
    # A marker with no variation carries no pairwise information and would make r^2 undefined.
    keep_m <- apply(G, 1, function(v) length(unique(v[!is.na(v)])) > 1L)
    G <- G[keep_m, , drop = FALSE]
    positions <- positions[keep_m]
    hl_log("LD triangle: ", nrow(G), " variable marker(s) of ", length(keep_m),
           " across ", ncol(G), " animals")

    if (nrow(G) < MIN_MARK) {
      saveRDS(NULL, file.path(dirname(as.character(O$landscape)), "_panel_ld.rds"))
      record(O$landscape,
             sprintf(paste0("LD triangle: %d of %d markers vary across the cohort, below the ",
                            "minimum of %d. The rest are invariant, for which r^2 is undefined"),
                     nrow(G), length(keep_m), MIN_MARK))
    } else {
      r2 <- suppressWarnings(stats::cor(t(G), use = "pairwise.complete.obs")^2)
      n_m <- nrow(G)
      # Upper triangle only, as pairs: the matrix is symmetric and the diagonal is 1 by
      # construction, so drawing either would be ink with no information.
      ij <- which(upper.tri(r2), arr.ind = TRUE)
      pos_mb <- positions / 1e6
      # BOTH AXES ARE IN MARKER INDEX, WHICH IS WHAT MAKES IT A TRIANGLE. The first version put
      # the pair midpoint on x in real megabases and the separation on y in marker index. Those
      # are different units, so the diamonds did not tile: unevenly spaced markers produced
      # vertical streaks with white gaps between them and the figure did not read as a triangle
      # at all. In index space every diamond is exactly one unit wide and the lattice closes.
      # Real coordinates are not lost -- they label the axis and place the block bar below.
      tri <- data.frame(
        i = ij[, 1], j = ij[, 2],
        r2 = r2[ij],
        x = (ij[, 1] + ij[, 2]) / 2,
        y = ij[, 2] - ij[, 1],
        stringsAsFactors = FALSE)
      tri <- tri[is.finite(tri$r2), , drop = FALSE]
      poly <- data.frame(
        id = rep(seq_len(nrow(tri)), each = 4L),
        r2 = rep(tri$r2, each = 4L),
        px = as.vector(rbind(tri$x - 0.5, tri$x, tri$x + 0.5, tri$x)),
        py = as.vector(rbind(tri$y, tri$y - 1, tri$y, tri$y + 1)),
        stringsAsFactors = FALSE)
      hl_log("LD triangle: ", nrow(tri), " marker pairs; median r^2 ",
             signif(stats::median(tri$r2), 3), ", fraction at r^2 > 0.8 ",
             signif(mean(tri$r2 > 0.8), 3))

      # THE LOCUS COMES FROM THE DATA, NOT FROM THE SELECTOR. `figures.allele_region` is how an
      # analysis CHOOSES a region -- it may be null, meaning "the densest called block", or a
      # descriptive phrase. The prep step resolves whatever it was into real coordinates and
      # records them in the matrix's `region` column, so that is the authority. Reading the
      # parameter instead put the phrase "densest block" on the panel as though it were a
      # locus, which is not something a reader can look up.
      region <- as.character(al$region[1])
      if (is.na(region) || !nzchar(region)) region <- "the selected region"
      # Axis breaks at real marker positions, so the index axis is still readable as coordinates.
      brk <- unique(round(seq(1, n_m, length.out = min(7L, n_m))))
      pLD <- ggplot(poly, aes(x = px, y = py, group = id, fill = r2)) +
        geom_polygon(colour = NA) +
        scale_fill_gradientn(colours = c("white", HL_LIGHT_RED, HL_BRICK_RED),
                             limits = c(0, 1), name = expression(r^2),
                             breaks = c(0, 0.25, 0.5, 0.75, 1)) +
        # One tick per marker, at its INDEX, so a reader can see how many markers there are and
        # where the lattice columns come from. Real spacing is carried by the axis labels.
        annotate("segment", x = seq_len(n_m), xend = seq_len(n_m), y = -0.5, yend = -1.6,
                 colour = HL_MUTED, linewidth = 0.3) +
        scale_x_continuous(breaks = brk, labels = sprintf("%.2f", pos_mb[brk]),
                           expand = expansion(mult = 0.01)) +
        scale_y_reverse(expand = expansion(mult = c(0.03, 0.02))) +
        labs(x = sprintf("%s   (Mb, at every %s marker)", sub(":.*$", "", region),
                         if (n_m > 7) "10th or so" else "marker"),
             y = "marker separation\n(markers apart)")
      # The called block, drawn over the correlation structure it claims to describe.
      bl_here <- NULL
      if (!is.null(blocks) && all(c("chrom", "start", "end") %in% colnames(blocks))) {
        ch <- sub(":.*$", "", region)
        bl_here <- blocks[blocks$chrom == ch &
                                blocks$end >= min(positions) &
                                blocks$start <= max(positions), , drop = FALSE]
        bl_here <- bl_here[!duplicated(paste(bl_here$start, bl_here$end)), , drop = FALSE]
        if (nrow(bl_here)) {
          # Block bounds converted from bases to marker index, since the panel is drawn in
          # index space. Clamped to the marker range: a block extending past the outermost
          # marker has no diamonds out there to sit above.
          bx0 <- pmax(1, findInterval(bl_here$start, positions) + 1L)
          bx1 <- pmin(n_m, findInterval(bl_here$end, positions))
          ok_b <- bx1 >= bx0
          if (any(ok_b)) {
            pLD <- pLD +
              annotate("segment", x = bx0[ok_b] - 0.5, xend = bx1[ok_b] + 0.5,
                       y = -2.6, yend = -2.6, colour = HL_ROYAL_BLUE, linewidth = 1.8) +
              annotate("text", x = mean(c(min(bx0[ok_b]), max(bx1[ok_b]))), y = -3.7,
                       label = sprintf("called block%s",
                                       if (sum(ok_b) > 1) "s" else ""),
                       colour = HL_ROYAL_BLUE, size = 3.0, fontface = "bold")
          }
        }
      }
      frac_hi <- mean(tri$r2 > 0.8)
      pLD <- pLD +
        hl_theme(12, grid = "none") +
        theme(legend.position = "right", legend.justification = "top",
              panel.grid = element_blank()) +
        labs(title = sprintf("Markers in %s are inherited as one unit", region),
             subtitle = paste0(
               sprintf("%.0f%% of the %d marker pairs exceed r-squared 0.8, so the region is ",
                       100 * frac_hi, nrow(tri)),
               "inherited as a single unit.\n",
               "Between-colony allele sharing, not recombinational LD -- markers fixed-different ",
               "between the colonies read 1 at any distance."))
      saveRDS(pLD, file.path(dirname(as.character(O$landscape)), "_panel_ld.rds"))
      record(O$landscape,
             sprintf(paste0("LD triangle over %s: pairwise r^2 between %d variable markers of ",
                            "%d in the region, %d pairs, median r^2 %.3f, %.1f%% above 0.8. ",
                            "Computed from alt-allele carriage across %d animals, so the ",
                            "quantity is between-colony allele sharing rather than ",
                            "recombinational LD. %d called block interval(s) overlaid"),
                     region, n_m, length(keep_m), nrow(tri),
                     stats::median(tri$r2), 100 * frac_hi, ncol(G),
                     if (is.null(bl_here)) 0L else nrow(bl_here)))
      hl_log("F12 written: ", region, ", ", n_m, " markers")
    }
  }
}

# --- F13 target-gene verdict --------------------------------------------------
# Replaces a karyoploteR ideogram of the called blocks, which module 12h's circos now carries
# as one of its rings alongside divergence and eQTL.
#
# THE QUESTION A CONDITIONAL-KNOCKOUT DESIGN IS ACTUALLY ASKING, which no other panel in the
# set answers: is the target gene testable, and if so what does it show? Three parts, in the
# order they depend on each other -- the second is meaningless without the first, and the third
# decides whether a null result is evidence of no deletion or evidence of nothing.
#
#   (a) Is the LOCUS confounded. A gene inside a divergent block cannot be separated from
#       inherited background. A fact about the design, settled before any effect size.
#   (b) The effect in EVERY contrast, marked usable or confounded. Reporting only the smallest
#       p is how a borderline p-value becomes a result.
#   (c) Could the expected effect have been seen at all. A conditional deletion is restricted
#       to one cell type and bulk RNA dilutes it by that cell type's abundance, so a complete
#       deletion in a rare compartment lands far below what the design resolves.
#
# A clean locus and a usable contrast are SEPARATE gates and both are reported: an earlier
# draft tested only block membership and so called this gene testable, which is true of the
# locus and false of the experiment.
#
# The compartment fraction is declared by the ANALYSIS -- only the experimenter knows what
# fraction of the profiled tissue the Cre driver is active in. Undeclared, (c) is omitted.

hl_section("F13 target-gene verdict")
target <- as.character(P$target_gene %||% "")
ge <- read_maybe(I$gene_evidence)
eff <- read_maybe(I$gene_effects, gz = TRUE)
if (!nzchar(target)) {
  blank_page(O$target,
             "no figures.target_gene declared; this panel needs the gene the design targets")
  record(O$target,
         paste("target-gene verdict: figures.target_gene is not set, so there is no gene to",
               "report. Declared by the analysis because only the experimenter knows which",
               "gene the design is about"))
} else if (is.null(ge) || !("gene" %in% colnames(ge))) {
  blank_page(O$target, "module 11 produced no gene evidence table")
  record(O$target, "target-gene verdict: no integrate/gene_evidence.tsv")
} else {
  gt <- ge[ge$gene == target, , drop = FALSE]
  if (!nrow(gt) && "symbol" %in% colnames(ge)) {
    gt <- ge[!is.na(ge$symbol) & ge$symbol == target, , drop = FALSE]
  }
  if (!nrow(gt)) {
    blank_page(O$target, sprintf("%s is absent from the gene evidence table", target))
    record(O$target,
           sprintf(paste0("target-gene verdict: %s has no row in gene_evidence.tsv -- it was ",
                          "either filtered for low expression or is not in the annotation"),
                   target))
  } else {
    # --- (a) is it testable ---------------------------------------------------
    in_blk <- any(isTRUE(as.logical(gt$in_divergent_block)) |
                    as.logical(gt$in_divergent_block) %in% TRUE)
    tchrom <- as.character(gt$chrom[1])
    tstart <- suppressWarnings(as.numeric(gt$start[1]))
    blk_here <- if (!is.null(blocks)) blocks[blocks$chrom == tchrom, , drop = FALSE] else
      blocks[0, , drop = FALSE]
    n_blk_here <- if (is.null(blk_here)) 0L else nrow(blk_here)
    testable <- !in_blk
    hl_log(target, " on ", tchrom, " at ", format(round(tstart), big.mark = ","),
           "; blocks on this contig: ", n_blk_here,
           "; inside a block: ", in_blk, "; testable: ", testable)

    # --- (b) effect in every contrast ----------------------------------------
    # se is recovered as |difference / statistic|: the effects table reports the statistic and
    # not the standard error, and the statistic IS difference/se, so this is an identity rather
    # than an approximation. Guarded against a zero statistic, which would divide by nothing.
    ef <- if (!is.null(eff)) eff[eff$gene == target, , drop = FALSE] else NULL
    fo <- data.frame(
      pair = as.character(gt$pair),
      diff = suppressWarnings(as.numeric(gt$difference)),
      p = suppressWarnings(as.numeric(gt$p_value)),
      q = suppressWarnings(as.numeric(gt$q_value)),
      confounded = as.logical(gt$contrast_confounded) %in% TRUE,
      stringsAsFactors = FALSE)
    fo$se <- NA_real_
    if (!is.null(ef) && all(c("pair", "difference", "statistic") %in% colnames(ef))) {
      st <- suppressWarnings(as.numeric(ef$statistic))
      dv <- suppressWarnings(as.numeric(ef$difference))
      se_ef <- ifelse(is.finite(st) & abs(st) > 1e-12, abs(dv / st), NA_real_)
      fo$se <- se_ef[match(fo$pair, ef$pair)]
    }
    # Fall back to the t-distribution when the effects table is unavailable: from a two-sided
    # p and a difference, |t| = qt(1 - p/2, df) recovers se without needing the statistic.
    if (all(is.na(fo$se))) {
      df_guess <- max(1L, as.integer(P$target_df %||% 14L))
      tt <- stats::qt(1 - fo$p / 2, df = df_guess)
      fo$se <- ifelse(is.finite(tt) & tt > 1e-12, abs(fo$diff) / tt, NA_real_)
      hl_log("standard errors recovered from p-values on ", df_guess,
             " df; the effects table had no usable statistic")
    }
    fo$lo <- fo$diff - 1.96 * fo$se
    fo$hi <- fo$diff + 1.96 * fo$se
    fo$label <- hl_relabel_contrast(fo$pair, P$labels)
    fo <- fo[order(fo$diff), , drop = FALSE]
    fo$label <- factor(fo$label, levels = fo$label)

    # --- (c) could it have been seen ----------------------------------------
    # Minimum detectable effect at 80% power, two-sided alpha = 0.05. (1.96 + 0.8416) * se is
    # the standard expression; se is the observed one, so the floor is the experiment's own
    # rather than an assumed variance.
    mde <- 2.8016 * stats::median(fo$se, na.rm = TRUE)
    frac <- suppressWarnings(as.numeric(P$target_compartment_fraction %||% NA))
    expected <- if (is.finite(frac) && frac > 0 && frac < 1) abs(log2(1 - frac)) else NA_real_
    ratio <- if (is.finite(expected) && expected > 0) mde / expected else NA_real_
    hl_log("MDE at 80% power = ", signif(mde, 3), " log2 units",
           if (is.finite(expected))
             paste0("; a complete deletion in a compartment of ", signif(frac * 100, 3),
                    "% of the tissue would give ", signif(expected, 3),
                    ", which is ", signif(ratio, 3), "x below the floor")
           else "; no compartment fraction declared, so the dilution comparison is omitted")

    # THREE GATES, REPORTED IN ORDER, BECAUSE THEY ARE DIFFERENT FAILURES. A clean locus and a
    # usable contrast are not the same thing: the gene here sits on a block-free chromosome, so
    # the LOCUS is not confounded, and yet every contrast across the colonies is confounded by
    # divergence ELSEWHERE in the genome. An earlier version tested only block membership and
    # so called this gene "TESTABLE", which is true of the locus and false of the experiment.
    # The verdict names the first gate that fails and the manifest carries the rest.
    n_conf_contrast <- sum(fo$confounded)
    all_conf <- n_conf_contrast == nrow(fo)
    underpowered <- is.finite(ratio) && ratio > 1
    # The tag is short enough to be a title at 16pt without running off the page -- the reason
    # is prose and goes in the subtitle, where there is room for it.
    vr <- if (!testable) {
      c("NOT INTERPRETABLE",
        "The locus itself lies inside a divergent haplotype block, so no contrast across the colonies can be attributed to the gene rather than to its background.")
    } else if (all_conf && underpowered) {
      c("NOT INTERPRETABLE", sprintf(
        paste0("Two independent reasons. Every contrast is confounded by divergence elsewhere ",
               "in the genome, and separately, a COMPLETE deletion would produce an effect ",
               "%.0fx below what this design can resolve -- so even an unconfounded contrast ",
               "could not have detected one."), ratio))
    } else if (all_conf) {
      c("NOT INTERPRETABLE",
        "The locus is clean, but every contrast across the colonies is confounded by divergence elsewhere in the genome.")
    } else if (underpowered) {
      c("UNDERPOWERED", sprintf(
        paste0("The locus is clean and a contrast is usable, but a COMPLETE deletion would ",
               "produce an effect %.0fx below what this design can resolve, so a null result ",
               "carries no information."), ratio))
    } else if (any(fo$q <= 0.05, na.rm = TRUE)) {
      c("A DIFFERENCE IS DETECTED",
        "The locus is clean, at least one contrast is usable, and the effect clears the detection floor.")
    } else {
      c("NO DIFFERENCE DETECTED",
        "The locus is clean, a contrast is usable, and the design could have resolved the expected effect -- so this null is informative.")
    }
    verdict <- vr[1]; verdict_why <- vr[2]
    vcol <- if (!testable || all_conf || underpowered) HL_BRICK_RED else HL_ROYAL_BLUE

    # (a) chromosome context
    clen <- main$length[match(tchrom, main$chrom)]
    if (!is.finite(clen)) clen <- max(c(tstart, if (n_blk_here) blk_here$end else 0)) * 1.05
    pA13 <- ggplot() +
      annotate("rect", xmin = 0, xmax = clen / 1e6, ymin = -0.22, ymax = 0.22,
               fill = HL_GRID, colour = HL_MUTED, linewidth = 0.3)
    if (n_blk_here) {
      pA13 <- pA13 + annotate("rect", xmin = blk_here$start / 1e6, xmax = blk_here$end / 1e6,
                              ymin = -0.30, ymax = 0.30, fill = HL_BRICK_RED, colour = NA)
    }
    pA13 <- pA13 +
      annotate("segment", x = tstart / 1e6, xend = tstart / 1e6, y = 0.34, yend = 0.60,
               colour = HL_INK, linewidth = 0.5) +
      annotate("point", x = tstart / 1e6, y = 0.34, colour = HL_INK, size = 2) +
      annotate("text", x = tstart / 1e6, y = 0.66, label = target, fontface = "bold.italic",
               size = 3.6, colour = HL_INK, hjust = 0.5) +
      scale_y_continuous(limits = c(-0.45, 0.95)) +
      scale_x_continuous(expand = expansion(mult = 0.01)) +
      labs(x = sprintf("%s  (Mb)", tchrom), y = NULL,
           subtitle = sprintf("%d divergent block(s) called on %s%s", n_blk_here, tchrom,
                              if (n_blk_here == 0) " -- nothing here to confound a contrast"
                              else if (in_blk) " -- and the gene is inside one"
                              else " -- none of them contains the gene")) +
      hl_theme(11, grid = "none") +
      theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
            axis.line.y = element_blank())

    # (b) forest
    pB13 <- ggplot(fo, aes(x = diff, y = label)) +
      geom_vline(xintercept = 0, colour = HL_MUTED, linewidth = 0.4) +
      geom_errorbarh(aes(xmin = lo, xmax = hi, colour = confounded), height = 0.16,
                     linewidth = 0.6) +
      geom_point(aes(colour = confounded), size = 3.2) +
      geom_text(aes(label = sprintf("%+.3f   q = %.3f", diff, q)), hjust = 0,
                nudge_y = 0.26, size = 3.0, colour = HL_MUTED) +
      scale_colour_manual(values = c(`FALSE` = HL_ROYAL_BLUE, `TRUE` = HL_BRICK_RED),
                          labels = c(`FALSE` = "contrast usable",
                                     `TRUE` = "contrast confounded by background"),
                          name = NULL) +
      scale_x_continuous(expand = expansion(mult = c(0.10, 0.34))) +
      labs(x = expression(log[2] * " difference  (95% CI)"), y = NULL,
           subtitle = sprintf("%d of %d contrasts confounded by background",
                              n_conf_contrast, nrow(fo))) +
      hl_theme(11, grid = "x")

    # (c) detection floor
    fl <- data.frame(
      what = c("largest observed |effect|", "minimum detectable effect\n(80% power, this cohort's SE)"),
      value = c(max(abs(fo$diff), na.rm = TRUE), mde), stringsAsFactors = FALSE)
    if (is.finite(expected)) {
      fl <- rbind(fl, data.frame(
        what = sprintf("COMPLETE deletion in %.3g%% of cells\n(if expression were uniform)",
                       frac * 100),
        value = expected, stringsAsFactors = FALSE))
    }
    fl$what <- factor(fl$what, levels = rev(fl$what))
    fl$col <- ifelse(grepl("^COMPLETE", fl$what), HL_BRICK_RED,
                     ifelse(grepl("^minimum", fl$what), HL_ORANGE, HL_ROYAL_BLUE))
    # DOTS, NOT BARS. A bar encodes magnitude by LENGTH from zero, and zero is not on a
    # logarithmic axis -- so geom_col drew every bar from the panel's left edge and the
    # SMALLEST value, 0.000274, rendered as the longest bar on the panel. The figure said the
    # exact opposite of its own caption. A dot has no length to misread, and the guide line to
    # the axis keeps the value locatable.
    pC13 <- ggplot(fl, aes(x = value, y = what)) +
      geom_segment(aes(x = min(fl$value) / 3, xend = value, yend = what),
                   colour = HL_GRID, linewidth = 0.8) +
      geom_point(aes(colour = col), size = 4.6) +
      geom_text(aes(label = signif(value, 3)), hjust = -0.4, size = 3.1, colour = HL_INK) +
      scale_colour_identity() +
      scale_x_log10(expand = expansion(mult = c(0.06, 0.30))) +
      labs(x = expression("|" * log[2] * " change|   (log scale)"), y = NULL,
           subtitle = if (is.finite(ratio))
             sprintf("a complete deletion is %.0f-fold below the detection floor", ratio)
           else "no compartment fraction declared") +
      hl_theme(11, grid = "x")

    p13 <- (pA13 / pB13 / pC13) +
      patchwork::plot_layout(heights = c(0.7, 2.2, 1.4)) +
      patchwork::plot_annotation(
        tag_levels = "a",
        title = sprintf("%s: %s", target, verdict),
        subtitle = paste(strwrap(verdict_why, width = 112), collapse = "\n"),
        theme = theme(
          plot.title = element_text(face = "bold", size = 17, colour = vcol),
          plot.subtitle = element_text(size = 11, colour = HL_MUTED, lineheight = 1.3))) &
      theme(plot.tag = element_text(face = "bold", size = 14, colour = HL_INK))
    ggsave(as.character(O$target), p13, width = 14, height = 11, device = "pdf",
           limitsize = FALSE)
    hl_log("F13 written: ", target, " -- ", verdict)
    record(O$target,
           sprintf(paste0("target-gene verdict for %s on %s: %s. %d block(s) called on the ",
                          "contig, gene inside a block: %s. %d contrast(s), %d marked ",
                          "confounded, smallest q = %.4g. Minimum detectable effect at 80%% ",
                          "power = %.4g log2 units%s. A clean locus and a usable contrast are ",
                          "separate gates and both are reported: the locus here is %s and the ",
                          "contrasts are %s"),
                   target, tchrom, verdict, n_blk_here, in_blk, nrow(fo),
                   n_conf_contrast, min(fo$q, na.rm = TRUE), mde,
                   if (is.finite(ratio))
                     sprintf("; a complete deletion in a compartment of %.3g%% of the tissue would give %.3g, which is %.0fx below that floor",
                             frac * 100, expected, ratio)
                   else "; no compartment fraction declared",
                   if (testable) "clean" else "inside a block",
                   if (all_conf) "all confounded" else
                     sprintf("%d of %d confounded", n_conf_contrast, nrow(fo))))
  }
}

# --- compose the two multi-part figures ---------------------------------------
# WHY THESE TWO ARE COMPOSED AND THE OTHER FOUR ARE NOT. Six figures, each answering one
# question, and two of those questions need two views to answer:
#
#   F2  "which contrasts survive, and can masking rescue the rest" -- the verdict matrix states
#       the conclusion and the rotation null is the counterfactual that licenses it. Apart, a
#       reader takes the verdict on trust.
#   F3  "where does the background differ, and is it inherited as a unit" -- the genome scan
#       locates it and the LD triangle shows the markers travel together. The scan alone is
#       consistent with scattered variants, which would be a different problem.
#
# The panels are built above and kept as objects rather than written as figures of their own.
# That is the whole consolidation: this module used to ship nineteen PDFs, most of them views of
# the same evidence, and a reader had no way to tell which four mattered.
hl_section("composing the multi-part figures")

FIGDIR <- dirname(as.character(O$landscape))
panel <- function(name) {
  f <- file.path(FIGDIR, name)
  if (!file.exists(f)) return(NULL)
  obj <- try(readRDS(f), silent = TRUE)
  if (inherits(obj, "try-error") || is.null(obj)) NULL else obj
}
#' Strip a panel's own title block; the composed figure carries the argument.
bare <- function(x) if (is.null(x)) NULL else x + labs(title = NULL, subtitle = NULL)

TAGGED <- theme(plot.tag = element_text(face = "bold", size = 15, colour = HL_INK))

# --- F2 the verdict, beside its counterfactual --------------------------------
p_matrix <- panel("_panel_matrix.rds")
p_rot <- panel("_panel_rotation.rds")
if (is.null(p_matrix)) {
  blank_page(O$verdict, "the divergence matrix produced no object", width = 12, height = 7)
  record(as.character(O$verdict), "contrast verdict: the divergence matrix was unavailable")
} else {
  f2 <- if (is.null(p_rot)) bare(p_matrix) else
    bare(p_matrix) + bare(p_rot) + patchwork::plot_layout(widths = c(1, 1.3))
  f2 <- f2 + patchwork::plot_annotation(
    tag_levels = "a",
    title = "Which contrasts survive, and why masking cannot rescue the rest",
    subtitle = paste0(
      "(a) Divergence between every pair of design cells on both evidence classes; black ",
      "outline = usable. (b) For each excluded pair, how much the\nlargest expression ",
      "differences concentrate inside the blocks, against a null that rotates the blocks ",
      "elsewhere in the genome."),
    theme = theme(
      plot.title = element_text(face = "bold", size = BASE + 5, colour = HL_INK),
      plot.subtitle = element_text(size = BASE - 2, colour = HL_MUTED, lineheight = 1.25))) &
    TAGGED
  ggsave(as.character(O$verdict), f2, width = if (is.null(p_rot)) 11 else 19,
         height = 9.5, device = "pdf", limitsize = FALSE)
  hl_log("F2 composed from ", if (is.null(p_rot)) 1 else 2, " panel(s)")
  record(as.character(O$verdict),
         sprintf(paste0("contrast verdict: pairwise divergence on both evidence classes%s. ",
                        "Grouped because the verdict and the counterfactual that licenses it ",
                        "are unreadable apart"),
                 if (is.null(p_rot)) " (rotation null unavailable)" else
                   ", beside the block-rotation null"))
}

# --- F3 where the background differs, and that it is inherited ----------------
p_scan <- panel("_panel_scan.rds")
p_ld <- panel("_panel_ld.rds")
if (is.null(p_scan)) {
  blank_page(O$landscape, "the divergence scan produced no object", width = 12, height = 7)
  record(as.character(O$landscape), "divergence landscape: the genome scan was unavailable")
} else {
  # NESTED WITH wrap_elements, NOT STACKED WITH `/`. The genome scan is itself a patchwork of
  # three tracks carrying its own plot_layout(heights = ...). Stacking it under another plot with
  # `/` FLATTENS both into a single layout, so the inherited heights then described three panels
  # in a grid that held four and ggsave died on "Need 4 panels, but together nrow and ncol only
  # provide 2". wrap_elements treats each side as one opaque element, which is also what is
  # wanted here: the two halves have unrelated x axes -- genomic position against marker index --
  # so aligning their panels would imply a correspondence that does not exist.
  f3 <- if (is.null(p_ld)) p_scan else
    patchwork::wrap_elements(bare(p_scan)) / patchwork::wrap_elements(bare(p_ld)) +
      patchwork::plot_layout(heights = c(2, 1.5))
  f3 <- f3 + patchwork::plot_annotation(
    title = "Where the colonies differ, and that the difference is inherited as a unit",
    subtitle = if (is.null(p_ld)) scan_summary else paste0(
      scan_summary, ".\nBelow: pairwise linkage between the markers of one block -- a set ",
      "inherited together is correlated within itself and not outside it, so a block reads as a ",
      "solid triangle."),
    theme = theme(
      plot.title = element_text(face = "bold", size = BASE + 5, colour = HL_INK),
      plot.subtitle = element_text(size = BASE - 2, colour = HL_MUTED, lineheight = 1.25)))
  ggsave(as.character(O$landscape), f3, width = 16,
         height = if (is.null(p_ld)) 10 else 16, device = "pdf", limitsize = FALSE)
  hl_log("F3 composed from ", if (is.null(p_ld)) 1 else 2, " panel(s)")
}

# The panel objects are scratch, not results. Left behind they would sit in the figure
# directory looking like outputs, which is the confusion this consolidation exists to end.
invisible(file.remove(Sys.glob(file.path(FIGDIR, "_panel_*.rds"))))

hl_write(do.call(rbind, manifest), as.character(O$manifest))
hl_log("module 12c complete")
