# =============================================================================
# Module 05b — rank candidate causal genes inside haplotype blocks
# =============================================================================
# A megabase block contains hundreds of genes and thousands of variants, nearly
# all irrelevant. The ranking's job is to put the few worth arguing about at the
# top, and to expose its own inputs so the ordering can be disputed rather than
# trusted.
#
# THREE INGREDIENTS, DELIBERATELY SEPARATE COLUMNS:
#
#   SEVERITY   the most severe predicted consequence of any variant in the gene,
#              on the standard Ensembl ordering. Predicted, not observed.
#   BURDEN     how many distinct fixed-difference variants the gene carries. A
#              gene with twenty divergent coding variants is a better candidate
#              than one with a single missense, and burden captures that without
#              conflating it with severity.
#   CONTEXT    membership of user-supplied gene sets, e.g. immune genes or
#              transcription factors. Optional, and absent by default: shipping a
#              curated list would embed one field's assumptions into the engine.
#
# They are combined into a rank but never collapsed into a single opaque score,
# because the three answer different objections. A reviewer asking "why this gene"
# needs to see which ingredient carried it.
#
# WHAT A HIGH RANK MEANS: that a gene is worth investigating as an alternative
# explanation for a downstream expression difference. It is annotation, not
# evidence. Module 11 is where a candidate acquires support.
# =============================================================================

source(file.path(Sys.getenv("HACHLAFA_LIB"), "hachlafa.R"))

I <- snakemake@input
O <- snakemake@output
P <- snakemake@params

hl_section("candidate gene ranking")

# Ensembl consequence severity, most severe first. Kept explicit rather than
# relying on VEP's IMPACT field alone, because IMPACT collapses to four levels and
# cannot separate a stop_gained from a missense.
SEVERITY <- c(
  "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant",
  "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
  "transcript_amplification", "inframe_insertion", "inframe_deletion",
  "missense_variant", "protein_altering_variant", "splice_region_variant",
  "incomplete_terminal_codon_variant", "start_retained_variant",
  "stop_retained_variant", "synonymous_variant", "coding_sequence_variant",
  "mature_miRNA_variant", "5_prime_UTR_variant", "3_prime_UTR_variant",
  "non_coding_transcript_exon_variant", "intron_variant",
  "NMD_transcript_variant", "non_coding_transcript_variant",
  "upstream_gene_variant", "downstream_gene_variant", "TFBS_ablation",
  "TFBS_amplification", "TF_binding_site_variant",
  "regulatory_region_ablation", "regulatory_region_amplification",
  "feature_elongation", "regulatory_region_variant", "feature_truncation",
  "intergenic_variant"
)
severity_rank <- stats::setNames(seq_along(SEVERITY), SEVERITY)

#: Consequences that alter protein sequence or splicing. Used to separate "this
#: block contains a gene with a coding change" from "this block contains genes".
CODING_OR_SPLICE <- SEVERITY[1:13]

hl_assert_files(c(I$vep, I$blocks, I$block_genes, I$per_variant))

blocks <- utils::read.delim(I$blocks, stringsAsFactors = FALSE)
# Declared as an input and, until now, never read. It carries the gene_id to gene_name
# mapping used below when VEP could not supply a symbol.
block_genes <- utils::read.delim(as.character(I$block_genes), stringsAsFactors = FALSE)
if (!nrow(blocks)) {
  hl_log("no haplotype blocks; writing empty candidate tables")
  empty <- data.frame()
  for (out in c(O$variants, O$candidates, O$summary)) {
    hl_write(data.frame(note = "no haplotype blocks were called upstream",
                        stringsAsFactors = FALSE), as.character(out))
  }
  hl_log("module 05b complete (no blocks)")
  quit(save = "no", status = 0)
}
hl_log(nrow(blocks), " block(s) to annotate")


# --- VEP output --------------------------------------------------------------
# VEP's tab output carries a variable number of '##' comment lines followed by a
# '#Uploaded_variation' header, so the header is located rather than assumed.

con <- gzfile(I$vep, "r")
header_line <- NULL
skip <- 0L
repeat {
  line <- readLines(con, n = 1L)
  if (!length(line)) break
  if (startsWith(line, "#Uploaded_variation")) {
    header_line <- line
    break
  }
  skip <- skip + 1L
}
close(con)

if (is.null(header_line)) {
  hl_stop("could not find the '#Uploaded_variation' header in ", I$vep,
          fix = "confirm VEP was run with --tab")
}
cols <- strsplit(sub("^#", "", header_line), "\t", fixed = TRUE)[[1]]

vep <- utils::read.delim(gzfile(I$vep), skip = skip, header = TRUE,
                         stringsAsFactors = FALSE, check.names = FALSE,
                         comment.char = "", na.strings = c("-", "NA", ""))
colnames(vep) <- cols
hl_log("VEP rows: ", nrow(vep), ", columns: ", length(cols))
hl_assert_cols(vep, c("Location", "Consequence"), "VEP output")

gene_col <- if ("SYMBOL" %in% cols) "SYMBOL" else "Gene"
hl_log("using '", gene_col, "' as the gene label")

# RESOLVE SYMBOLS WHEN VEP COULD NOT. Annotating from a GTF rather than a cache is what
# makes this module usable without a multi-gigabyte download, but VEP's GTF parser does
# not populate SYMBOL, so the gene label falls back to a stable identifier. A candidate
# table of ENSMUSG accessions is correct and unreadable, and nobody writes one into a
# paper. Module 04's block_genes table already carries gene_id alongside gene_name, so
# the mapping is available without a new input or a network call.
resolve_symbols <- function(ids, block_genes) {
  if (!all(c("gene_id", "gene_name") %in% colnames(block_genes))) return(ids)
  map <- block_genes[!is.na(block_genes$gene_name) & nzchar(block_genes$gene_name), ,
                     drop = FALSE]
  lookup <- stats::setNames(map$gene_name, map$gene_id)
  hit <- lookup[ids]
  # Anything unmapped keeps its accession: a wrong symbol is worse than an ugly one.
  ifelse(is.na(hit), ids, unname(hit))
}

# Location is chrom:pos or chrom:start-end; take the start so it can be matched
# against variant coordinates.
loc <- strsplit(vep$Location, ":", fixed = TRUE)
vep$chrom <- vapply(loc, `[`, character(1), 1L)
vep$pos <- as.integer(sub("-.*$", "",
                          vapply(loc, function(x) if (length(x) > 1) x[2] else NA_character_,
                                 character(1))))

# A variant may carry several comma-separated consequences; keep the most severe.
most_severe <- function(x) {
  terms <- strsplit(x, ",", fixed = TRUE)
  vapply(terms, function(t) {
    r <- severity_rank[t]
    if (all(is.na(r))) return(NA_character_)
    t[which.min(r)]
  }, character(1))
}
vep$worst_consequence <- most_severe(vep$Consequence)
vep$severity_rank <- severity_rank[vep$worst_consequence]


# --- restrict to fixed differences inside blocks -----------------------------

pv <- utils::read.delim(gzfile(I$per_variant), stringsAsFactors = FALSE)
pv$fixed_difference <- as.logical(pv$fixed_difference)
fixed <- pv[pv$fixed_difference, c("pair", "chrom", "pos"), drop = FALSE]
fixed <- unique(fixed)
hl_log(nrow(fixed), " fixed-difference pair-variant records")

# Assign each fixed difference to the block containing it.
assign_block <- function(chrom, pos) {
  hit <- which(blocks$chrom == chrom & blocks$start <= pos & blocks$end >= pos)
  if (!length(hit)) return(NA_integer_)
  hit[1]
}
fixed$block <- mapply(assign_block, fixed$chrom, fixed$pos)
in_block <- fixed[!is.na(fixed$block), , drop = FALSE]
hl_log(nrow(in_block), " of them fall inside a called block")

if (!nrow(in_block)) {
  hl_stop(
    "no fixed difference falls inside any called block",
    fix = "blocks and per-variant divergence disagree; re-run module 04"
  )
}

annot <- merge(
  unique(in_block[, c("chrom", "pos", "block")]),
  vep[, c("chrom", "pos", gene_col, "worst_consequence", "severity_rank",
          intersect(c("IMPACT", "BIOTYPE", "Existing_variation"), cols)),
      drop = FALSE],
  by = c("chrom", "pos"), all.x = TRUE
)
annot$block_chrom <- blocks$chrom[annot$block]
annot$block_start <- blocks$start[annot$block]
annot$block_end <- blocks$end[annot$block]
annot$pair <- blocks$pair[annot$block]
annot$gene_id <- annot[[gene_col]]
annot$gene <- resolve_symbols(annot$gene_id, block_genes)
n_resolved <- sum(annot$gene != annot$gene_id, na.rm = TRUE)
if (gene_col != "SYMBOL") {
  hl_log(n_resolved, " of ", nrow(annot),
         " rows given a gene symbol from the block-gene table; the rest keep their ",
         "accession")
}

hl_write(annot[order(annot$severity_rank, annot$chrom, annot$pos), , drop = FALSE],
         as.character(O$variants))

unannotated <- sum(is.na(annot$severity_rank))
if (unannotated) {
  hl_log("note: ", unannotated, " of ", nrow(annot),
         " block variants carry no VEP consequence (typically intergenic)")
}


# --- optional gene-set context -----------------------------------------------

gene_sets <- P$gene_sets
flag <- as.character(P$flag)
membership <- list()

if (length(gene_sets) && length(flag)) {
  for (name in flag) {
    path <- gene_sets[[name]]
    if (is.null(path) || !nzchar(path) || !file.exists(path)) {
      hl_log("gene set '", name, "' not supplied or not found; context column omitted")
      next
    }
    genes <- readLines(path, warn = FALSE)
    genes <- trimws(genes[nzchar(genes) & !startsWith(genes, "#")])
    membership[[name]] <- genes
    hl_log("gene set '", name, "': ", length(genes), " genes")
  }
} else {
  hl_log("no gene sets configured; ranking uses severity and burden only. ",
         "Supply annotate.gene_sets to add context columns.")
}


# --- per-gene candidate table ------------------------------------------------

hl_section("ranking")

with_gene <- annot[!is.na(annot$gene) & nzchar(annot$gene), , drop = FALSE]
if (!nrow(with_gene)) {
  hl_stop("no block variant could be assigned to a gene",
          fix = "check that VEP emitted a SYMBOL or Gene column")
}

split_key <- paste(with_gene$pair, with_gene$gene, sep = "\r")
cands <- do.call(rbind, lapply(split(with_gene, split_key), function(d) {
  best <- d[which.min(d$severity_rank), , drop = FALSE]
  data.frame(
    pair = d$pair[1],
    gene = d$gene[1],
    chrom = d$chrom[1],
    block = paste0(d$block_chrom[1], ":",
                   format(d$block_start[1], scientific = FALSE), "-",
                   format(d$block_end[1], scientific = FALSE)),
    n_fixed_variants = nrow(unique(d[, c("chrom", "pos")])),
    n_coding_or_splice = sum(d$worst_consequence %in% CODING_OR_SPLICE, na.rm = TRUE),
    worst_consequence = if (nrow(best)) best$worst_consequence[1] else NA_character_,
    severity_rank = if (nrow(best)) best$severity_rank[1] else NA_integer_,
    impact = if ("IMPACT" %in% colnames(d) && nrow(best)) best$IMPACT[1] else NA_character_,
    biotype = if ("BIOTYPE" %in% colnames(d) && nrow(best)) best$BIOTYPE[1] else NA_character_,
    stringsAsFactors = FALSE
  )
}))

for (name in names(membership)) {
  cands[[paste0("in_", name)]] <- cands$gene %in% membership[[name]]
}

# Rank on severity first, then burden. Ordering rather than a weighted score,
# because any weighting would be arbitrary and would obscure which ingredient
# placed a gene where it is.
context_hits <- if (length(membership)) {
  rowSums(as.matrix(cands[, paste0("in_", names(membership)), drop = FALSE]))
} else {
  rep(0L, nrow(cands))
}
cands$context_hits <- context_hits
cands <- cands[order(cands$severity_rank,
                     -cands$n_coding_or_splice,
                     -cands$n_fixed_variants,
                     -cands$context_hits), , drop = FALSE]
cands$rank <- seq_len(nrow(cands))
cands$evidence_class <- "candidate: annotation only, not demonstrated"

hl_write(cands, as.character(O$candidates),
         params = list(severity_ordering = "Ensembl consequence severity",
                       gene_sets = paste(names(membership), collapse = ","),
                       note = "rank is annotation, not evidence"))

hl_log(nrow(cands), " candidate gene-block records")
show <- utils::head(cands[, c("rank", "pair", "gene", "block", "worst_consequence",
                              "n_coding_or_splice", "n_fixed_variants")], 20)
print(show, row.names = FALSE)


# --- consequence summary -----------------------------------------------------

tab <- table(annot$worst_consequence, useNA = "ifany")
summary_tab <- data.frame(
  consequence = names(tab),
  n_variants = as.integer(tab),
  stringsAsFactors = FALSE
)
summary_tab$severity_rank <- severity_rank[summary_tab$consequence]
summary_tab$coding_or_splice <- summary_tab$consequence %in% CODING_OR_SPLICE
summary_tab <- summary_tab[order(summary_tab$severity_rank,
                                 -summary_tab$n_variants), , drop = FALSE]
hl_write(summary_tab, as.character(O$summary))

hl_log(sum(summary_tab$n_variants[summary_tab$coding_or_splice], na.rm = TRUE),
       " block variants alter coding sequence or splicing")
hl_log("module 05b complete")
