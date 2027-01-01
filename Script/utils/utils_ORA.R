# =============================================================================
# utils_ORA.R: over-representation analysis.
#
# Sourced by:
#   Script/ora/run_ORA_H23_CALU.R
#   Script/ora/run_ORA_MEM_MEP.R
#
# Provides:
#   ORA(gene_identifier, gene_set_list, ...)   → long ORA table
#   add_DOSE_measure_to_ORA(y, ...)            → adds DOSE-style derived cols
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(clusterProfiler)
  library(DOSE)
})

# ORA() — run clusterProfiler::enricher across a *named list* of TERM2GENE
# tables (one per ontology) and concatenate the result tables into a single
# data.frame, tagging each row with its ontology.
#
# Args:
#   gene_identifier : character vector of gene IDs (must match the type
#                     stored in the TERM2GENE tables).
#   gene_set_list   : named list of TERM2GENE data.frames. Each element's
#                     first two columns are passed to enricher (term, gene).
#   uni             : optional character vector — universe / background.
#   quiet           : suppress per-ontology progress printing.
#   unique_gene     : drop duplicates in `gene_identifier` before testing
#                     (TRUE by default, matches the original behaviour).
#
# Returns: a data.frame with the enricher@result columns plus a `rank`
# column (rank by p.adjust within ontology) and an `ontology` column.
ORA <- function(gene_identifier, gene_set_list, uni = NULL,
                quiet = FALSE, unique_gene = TRUE) {

  enrich_one <- function(genes_in, term2gene) {
    if (!is.null(uni)) {
      enricher(genes_in, TERM2GENE = term2gene,
               pAdjustMethod = "BH",
               pvalueCutoff  = 1, qvalueCutoff = 1,
               universe      = uni)
    } else {
      enricher(genes_in, TERM2GENE = term2gene,
               pAdjustMethod = "BH",
               pvalueCutoff  = 1, qvalueCutoff = 1)
    }
  }

  enr <- list()
  for (i in names(gene_set_list)) {
    if (!quiet) print(i)
    genes_in <- if (unique_gene) unique(gene_identifier) else gene_identifier
    y <- enrich_one(genes_in, gene_set_list[[i]])
    if (!is.null(y)) {
      y <- y@result
      y$Description <- fct_reorder(
        y$Description,
        as.numeric(sub("/\\d+", "", y$GeneRatio)),
        .desc = FALSE)
      y$rank <- rank(y$p.adjust)
    }
    enr[[i]] <- y
  }

  enrx <- mapply(function(x, y) { x$ontology <- y; x },
                 enr, names(enr), SIMPLIFY = FALSE)
  do.call(rbind, enrx)
}


# add_DOSE_measure_to_ORA() — augment an ORA result table with DOSE-style
# derived columns: Count, geneRatio, richFactor, FoldEnrichment, ES.
#
# Args:
#   y       : data.frame returned by ORA().
#   pattern : (deprecated, kept for back-compat) — no longer used.
#
# Returns: `y` with the added columns and rows ordered by `rank` ascending.
add_DOSE_measure_to_ORA <- function(y, pattern = "chr") {
  y <- mutate(y,
              Count          = as.numeric(sapply(strsplit(GeneRatio, "/"),
                                                  `[`, 1)),
              geneRatio      = parse_ratio(GeneRatio),
              richFactor     = as.numeric(sapply(strsplit(GeneRatio, "/"),
                                                  `[`, 1)) /
                               as.numeric(sub("/\\d+", "", BgRatio)),
              FoldEnrichment = parse_ratio(GeneRatio) / parse_ratio(BgRatio))
  y$ES <- y$FoldEnrichment / y$p.adjust
  y    <- y[order(y$rank, decreasing = FALSE), ]
  y$ID <- factor(y$ID, levels = unique(y$ID))
  y
}
