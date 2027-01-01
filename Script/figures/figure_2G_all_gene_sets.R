#!/usr/bin/env Rscript
# =============================================================================
# figure_2G_all_gene_sets.R
#
# Panel G of Figure 2 without the limit of ten gene sets per collection: every
# KEGG and Hallmark gene set over-represented (adjusted P <= 0.1) among the upregulated
# or the downregulated DEGs of at least one resistant population, the two directions
# tested apart. Order, colours and symbols are those of panel G in
# Script/figures/figure_2.R; both use
# Script/utils/utils_ora_split.R.
#
# Run, from the project folder (the script takes no argument and has no option):
#       Rscript Script/ora/run_ORA_H23_CALU.R                writes ora_H23.rds and ora_CALU.rds; needed once
#       Rscript Script/figures/figure_2G_all_gene_sets.R     a few seconds
#
# Inputs   the two files listed under INPUTS below
# Outputs  Figures/manuscript/Figure_2G_all_gene_sets.pdf
#          Figures/manuscript/Figure_2G_all_gene_sets.csv              the values behind the symbols, with the adjusted P
#          Figures/manuscript/Figure_2G_all_gene_sets_run_record.txt   the inputs of the run with their MD5, R and package versions
#
# Reproducibility. No step is random: two runs on the same inputs with the same package versions give the same page.
# INPUTS holds the MD5 of each file the figure was made from; a file that differs gives a warning.
# Text is set in Helvetica, which macOS provides; on a system without it cairo takes another font and text moves.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(grid)
})

# -----------------------------------------------------------------------------
# PARAMETERS
# -----------------------------------------------------------------------------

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
.project_root <- normalizePath(file.path(.script_dir, "..", ".."),
                               mustWork = FALSE)
if (!dir.exists(file.path(.project_root, "input")))
  stop("PanRAS project root not found: no input/ folder under ", .project_root,
       ". Run with Rscript, or set the working directory inside the project.")
if (length(commandArgs(trailingOnly = TRUE))) stop("figure_2G_all_gene_sets.R takes no argument")
OUT_DIR     <- file.path(.project_root, "Figures", "manuscript")
OUT_PDF     <- file.path(OUT_DIR, "Figure_2G_all_gene_sets.pdf")
OUT_CSV     <- file.path(OUT_DIR, "Figure_2G_all_gene_sets.csv")
OUT_RECORD  <- file.path(OUT_DIR, "Figure_2G_all_gene_sets_run_record.txt")

# ---- inputs: the files the figure was made from, with their MD5; both are written by Script/ora/run_ORA_H23_CALU.R
INPUTS <- c(
  "ora_H23.rds"  = "58f8b7e88df20bde830c361233f61f49",
  "ora_CALU.rds" = "4c9c19953068ee7e944554bf057e4901")

# ---- page, type, names, colours, threshold (as in the Figure 2 script) ---------------
W_MM <- 150
H_MM <- 225
FONT <- "Helvetica"
FS   <- 7
LINES <- c(H23 = "H23", CALU = "Calu-1")
DRUG  <- c(AMG510 = "Sotorasib", MRTX = "Adagrasib")
ORA_PADJ <- 0.1

# -----------------------------------------------------------------------------
# DATA
# -----------------------------------------------------------------------------
in_path <- setNames(file.path(.project_root, names(INPUTS)), names(INPUTS))
if (any(!file.exists(in_path)))
  stop("missing input: ", paste(names(INPUTS)[!file.exists(in_path)], collapse = ", "),
       " (ora_H23.rds and ora_CALU.rds are written by Script/ora/run_ORA_H23_CALU.R)")
IN_MD5 <- unname(tools::md5sum(in_path))
if (any(IN_MD5 != INPUTS))
  warning("not the file the figure was made from, so the page may differ: ",
          paste(names(INPUTS)[IN_MD5 != INPUTS], collapse = ", "), call. = FALSE, immediate. = TRUE)

source(file.path(.project_root, "Script", "utils", "utils_ora_split.R"))
ORA <- split_ora(bind_rows(readRDS(in_path[["ora_H23.rds"]]) %>% mutate(cell_line = "H23"),
                           readRDS(in_path[["ora_CALU.rds"]]) %>% mutate(cell_line = "CALU")),
                 DRUG, LINES, top = Inf, extra = character(0), padj = ORA_PADJ)

# ---- what the page holds: the numbers to compare between two runs --------------------
message(sprintf("%d gene sets (KEGG %d, Hallmarks %d), %d symbols", nrow(ORA$sets), sum(ORA$sets$collection == "KEGG"),
                sum(ORA$sets$collection == "Hallmarks"), nrow(ORA$points)))

# ---- the values behind the symbols ----------------------------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
write.csv(ORA$points %>% mutate(row = match(paste(collection, term), paste(ORA$sets$collection, ORA$sets$term))) %>% arrange(row, line, drug, direction) %>%
            transmute(collection, gene_set = term, population = line, inhibitor = drug, direction, DEGs_in_set = Count,
                      rich_factor = signif(abs(x), 4), adjusted_P = signif(p.adjust, 4)),
          OUT_CSV, row.names = FALSE, fileEncoding = "UTF-8")
message("Wrote ", OUT_CSV)

# ---- the page -----------------------------------------------------------------------
g <- plot_ora_split(ORA, tick = 0.5, size = c(1.6, 2.4), fs = FS, font = FONT) +
  labs(title = "Over-represented gene sets among up- and downregulated DEGs (all sets, adjusted P \u2264 0.1)") +
  theme(plot.title = element_text(size = FS), plot.title.position = "plot")
grDevices::cairo_pdf(OUT_PDF, width = W_MM / 25.4, height = H_MM / 25.4, pointsize = FS, family = FONT, bg = "white")
print(g)
invisible(dev.off())
message("Wrote ", OUT_PDF)

# ---- the record of this run -----------------------------------------------------------
writeLines(c(
  "Figure_2G_all_gene_sets.pdf and .csv, written by Script/figures/figure_2G_all_gene_sets.R",
  paste("date:      ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste("script MD5:", unname(tools::md5sum(file.path(.project_root, "Script", "figures", "figure_2G_all_gene_sets.R")))),
  "", "Inputs with their MD5 (an asterisk marks a file that is not the one the figure was made from):",
  sprintf("  %s %s %s", IN_MD5, ifelse(IN_MD5 != INPUTS, "*", " "), names(INPUTS)),
  "", capture.output(sessionInfo())), OUT_RECORD)
message("Wrote ", OUT_RECORD)
