#!/usr/bin/env Rscript
# =============================================================================
# run_ORA_MEM_MEP.R
# Mouse counterpart of run_ORA_H23_CALU.R for the MEF lines MEM and MEP.
#
# Over-representation analysis on the MEM / MEP DEG set, split by contrast
# and direction (up / down / all). Mouse gene-set lists are built from
# msigdbr (species = "Mus musculus") on the first run and frozen in input/
# (see GO_MOUSE_FILE below); later runs read the frozen copy, as the human
# ORA does with input/go_list__20260214.rds.
#
# DEG filter: |log2FoldChange| > 0.5 AND padj < 0.01 (NA padj dropped).
# Identifier:  unversioned ENSMUSG (deg$gene_id_nv).
#
# Inputs   : input/MEM_MEP_deg.rds
#            input/go_list_mouse.rds (written on the first run)
# Outputs  : ora_MEM.rds, ora_MEP.rds at the project root
#
# Background: all genes annotated in the collection tested (the default of
# clusterProfiler::enricher), not the genes tested for differential expression.
#
# Sources Script/utils/utils_ORA.R for ORA() and add_DOSE_measure_to_ORA().
# =============================================================================

.script_dir <- local({
  cargs <- commandArgs(trailingOnly = FALSE)
  f <- cargs[grepl("^--file=", cargs)]
  if (length(f)) {
    normalizePath(dirname(sub("^--file=", "", f[1])), mustWork = FALSE)
  } else {
    # Not started with Rscript (e.g. sourced in RStudio): walk up from the
    # working directory to the folder that holds PanRAS.Rproj and point at
    # Script/utils, so the "two levels up" rule below still finds the root.
    d <- normalizePath(getwd(), mustWork = FALSE)
    while (!file.exists(file.path(d, "PanRAS.Rproj")) && dirname(d) != d)
      d <- dirname(d)
    file.path(d, "Script", "utils")
  }
})
.project_root <- normalizePath(file.path(.script_dir, "..", ".."), mustWork = FALSE)
if (!dir.exists(file.path(.project_root, "input")))
  stop("PanRAS project root not found: no input/ folder under ", .project_root,
       ". Run with Rscript, or set the working directory inside the project.")
INPUT_DIR <- file.path(.project_root, "input")

source(file.path(.script_dir, "..", "utils", "utils_ORA.R"))

suppressPackageStartupMessages({
  library(DOSE)
  library(stringi)
  library(msigdbr)
})

# ---- mouse gene-set list ----------------------------------------------------
# Five collections: kegg, hallmarks, go-bp, reactome, wiki. Each value is a 2-column tibble of
# (gs_name cleaned, ENSMUSG) — the format ORA() / clusterProfiler::enricher
# expects via TERM2GENE.
build_mouse_go <- function() {
  # One msigdbr call for every collection, then subset. msigdbr 26.1.0 caches
  # its human-to-mouse ortholog table on the first call of a session, built
  # only from the genes of the collection requested first; every later
  # collection is then silently cut down to those genes (with KEGG first,
  # GO:BP falls from about 16,000 genes to 5,000). Requesting everything at
  # once builds the table from all genes.
  all_sets <- msigdbr(species = "Mus musculus")
  pull_set <- function(coll, sub = NULL) {
    d <- all_sets[all_sets$gs_collection == coll, ]
    if (!is.null(sub)) d <- d[d$gs_subcollection == sub, ]
    if (!nrow(d))
      stop("No gene sets returned by msigdbr for collection ", coll,
           if (!is.null(sub)) paste0(" / ", sub))
    d %>%
      transmute(gs_name = gs_name, ensembl_gene = ensembl_gene) %>%
      distinct()
  }
  list(
    kegg      = pull_set("C2", "CP:KEGG_LEGACY") %>%
                  mutate(gs_name = sub("^KEGG_", "", gs_name)),
    hallmarks = pull_set("H") %>%
                  mutate(gs_name = sub("^HALLMARK_", "", gs_name)),
    `go-bp`   = pull_set("C5", "GO:BP") %>%
                  mutate(gs_name = sub("^GOBP_", "", gs_name)),
    reactome  = pull_set("C2", "CP:REACTOME") %>%
                  mutate(gs_name = sub("^REACTOME_", "", gs_name)),
    wiki      = pull_set("C2", "CP:WIKIPATHWAYS") %>%
                  mutate(gs_name = sub("^WP_", "", gs_name))
  )
}

deg <- readRDS(file.path(INPUT_DIR, "MEM_MEP_deg.rds"))

# Frozen mouse gene sets. msigdbr fetches its mouse data over the network (and
# the result follows the installed msigdbr release), so the list is built once
# and then read from input/. To refresh it on purpose, move the file away and
# rerun; go_list_mouse.provenance.txt records when and how it was built.
GO_MOUSE_FILE <- file.path(INPUT_DIR, "go_list_mouse.rds")
if (file.exists(GO_MOUSE_FILE)) {
  go <- readRDS(GO_MOUSE_FILE)
  message("Mouse gene sets: frozen copy ", basename(GO_MOUSE_FILE))
} else {
  go <- build_mouse_go()
  saveRDS(go, GO_MOUSE_FILE)
  writeLines(c(
    sprintf("file: %s", basename(GO_MOUSE_FILE)),
    sprintf("built: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
    sprintf("msigdbr: %s", as.character(packageVersion("msigdbr"))),
    "species: Mus musculus",
    "collections: C2 CP:KEGG_LEGACY, H, C5 GO:BP, C2 CP:REACTOME, C2 CP:WIKIPATHWAYS"
  ), sub("\\.rds$", ".provenance.txt", GO_MOUSE_FILE))
  message("Mouse gene sets: built from msigdbr and frozen as ",
          basename(GO_MOUSE_FILE))
}

message(sprintf("DEG rows: %d   contrasts: %s",
                nrow(deg),
                paste(sort(unique(deg$contrast)), collapse = ", ")))
message(sprintf("Gene-set collections (mouse, msigdbr): %s",
                paste(names(go), collapse = ", ")))
message("Per-collection set counts:")
for (nm in names(go)) {
  message(sprintf("  %-10s  %5d sets   %5d (set, gene) pairs",
                  nm,
                  dplyr::n_distinct(go[[nm]]$gs_name),
                  nrow(go[[nm]])))
}

sig <- deg %>%
  filter(!is.na(padj),
         padj < 0.01,
         abs(log2FoldChange) > 0.5)

message(sprintf("\nAfter filter (|log2FC|>0.5 & padj<0.01): %d rows", nrow(sig)))

ora.list <- list()
for (con in sort(unique(sig$contrast))) {
  sub <- sig[sig$contrast == con, , drop = FALSE]
  up   <- unique(sub$gene_id_nv[sub$log2FoldChange >  0])
  down <- unique(sub$gene_id_nv[sub$log2FoldChange <  0])
  all  <- unique(sub$gene_id_nv)
  ora.list[[con]] <- list(up = up, down = down, all = all)
  message(sprintf("  %-28s up = %5d   down = %5d   all = %5d",
                  con, length(up), length(down), length(all)))
}

ora <- lapply(ora.list, function(x) {
  lapply(x, function(y) {
    ora <- ORA(y, gene_set_list = go)
    ora <- add_DOSE_measure_to_ORA(ora)
    ora$Description <- gsub('KEGG_|HALLMARK_|REACTOME_|BIOCARTA_|WP_|GOBP_',
                            '', ora$Description)
    ora$Description <- gsub('_', ' ', ora$Description)
    ora$Description <- stringi::stri_trans_totitle(ora$Description)
    ora
  }) %>% bind_rows(.id = 'de.status')
})

ora.mem <- bind_rows(ora[grepl('MEM', names(ora))], .id = 'contrast')
ora.mep <- bind_rows(ora[grepl('MEP', names(ora))], .id = 'contrast')

out_mem <- file.path(.project_root, "ora_MEM.rds")
out_mep <- file.path(.project_root, "ora_MEP.rds")
saveRDS(ora.mem, out_mem)
saveRDS(ora.mep, out_mep)

message(sprintf("\nWrote %s (%d rows)", out_mem, nrow(ora.mem)))
message(sprintf("Wrote %s (%d rows)",     out_mep, nrow(ora.mep)))

cat("\n=== MEM ORA: hits at p.adjust<0.05 by contrast/de.status/ontology ===\n")
print(ora.mem %>% filter(p.adjust < 0.05) %>%
        count(contrast, de.status, ontology))
cat("\n=== MEP ORA: hits at p.adjust<0.05 by contrast/de.status/ontology ===\n")
print(ora.mep %>% filter(p.adjust < 0.05) %>%
        count(contrast, de.status, ontology))
