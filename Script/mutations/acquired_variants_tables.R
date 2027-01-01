#!/usr/bin/env Rscript
# =============================================================================
# acquired_variants_tables.R
#
# Supplementary tables of the acquired variants of high and moderate predicted impact. Panel B of Figures 2 and 5 draws
# the high-impact ones.
#
# Run, from the project folder (the script takes no argument; it needs writexl 2.0.0 or later):
#       Rscript Script/mutations/acquired_variants_tables.R     a few seconds
#
# Input    input/acquired_variants.tsv, written by Script/mutations/acquired_variants_build.R
# Outputs  Tables/Supplementary_Table_acquired_variants_H23_Calu-1.xlsx    H23 and Calu-1
#          Tables/Supplementary_Table_acquired_variants_mouse.xlsx         mouse cells, +4OHT
#          Each holds the sheet "Variants", one row per variant, and the sheet "Legend", the selection and the columns.
# =============================================================================
if (!requireNamespace("writexl", quietly = TRUE) || packageVersion("writexl") < "2.0.0") stop("writexl 2.0.0 or later is needed")
suppressPackageStartupMessages(library(writexl))
ROOT <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); d <- if (length(f)) dirname(f[1]) else file.path(getwd(), "Script", "mutations")
  normalizePath(file.path(d, "..", ".."), mustWork = FALSE) })
if (length(commandArgs(trailingOnly = TRUE))) stop("acquired_variants_tables.R takes no argument")
IN <- file.path(ROOT, "input", "acquired_variants.tsv"); if (!file.exists(IN)) stop("missing input: input/acquired_variants.tsv")
OUT <- file.path(ROOT, "Tables"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
V <- read.delim(IN, stringsAsFactors = FALSE, na.strings = "", quote = "")
DRUGS <- c("Sotorasib", "Adagrasib"); yes <- function(x) ifelse(x == 1, "yes", "no")

make_table <- function(lines) {
  v <- V[V$line %in% lines, ]; key <- paste(v$line, v$id); f <- v[!duplicated(key), ]; k <- paste(f$line, f$id); human <- f$species[1] == "human"
  at <- function(p, col) v[[col]][match(paste(k, p), paste(key, v$population))]            # the value of a column in one population
  s <- !is.na(at("Sotorasib", "mutect2_af")); a <- !is.na(at("Adagrasib", "mutect2_af")); p <- do.call(rbind, strsplit(f$id, "_", fixed = TRUE)); stopifnot(ncol(p) == 4, s | a)
  d <- data.frame("Cell line" = ifelse(f$line == "MEF", "Mouse, +4OHT", f$line), "Gene" = f$SYMBOL, check.names = FALSE)
  if (!human) d[["Human orthologue"]] <- f$human_gene
  d[["Protein change"]] <- sub("^[^:]*:", "", f$HGVSp); d[["Consequence"]] <- gsub("_", " ", gsub(",", ", ", f$Consequence)); d[["Impact"]] <- tolower(f$IMPACT)
  d[["Acquired with"]] <- ifelse(s & a, "both inhibitors", ifelse(s, "sotorasib", "adagrasib"))
  d[["Chromosome"]] <- p[, 1]; d[["Position"]] <- as.integer(p[, 2]); d[["Reference"]] <- p[, 3]; d[["Alternate"]] <- p[, 4]
  for (x in DRUGS) { d[[paste0(x, ", allele fraction (Mutect2)")]] <- round(at(x, "mutect2_af"), 3); d[[paste0(x, ", variant reads (Mutect2)")]] <- at(x, "mutect2_alt"); d[[paste0(x, ", depth (Mutect2)")]] <- at(x, "mutect2_depth")
    d[[paste0(x, ", allele fraction (Strelka2)")]] <- round(at(x, "strelka_af"), 3); d[[paste0(x, ", variant reads (Strelka2)")]] <- at(x, "strelka_alt"); d[[paste0(x, ", depth (Strelka2)")]] <- at(x, "strelka_depth") }
  d[["MAPK/ERK signature"]] <- yes(f$mapk_erk); d[["RAS84 signature"]] <- yes(f$ras); d[["MPAS signature"]] <- yes(f$mpas); d[["Cancer gene (NCG)"]] <- yes(f$ncg)
  if (human) { d[["Known variant id"]] <- gsub(",", ", ", f$Existing_variation); d[["Highest population frequency"]] <- as.numeric(f$MAX_AF) }
  d[["Coding change"]] <- sub("^[^:]*:", "", f$HGVSc); d[["Transcript"]] <- sub(":.*$", "", f$HGVSc); d[["Ensembl gene"]] <- f$Gene
  d[order(match(f$line, lines), f$IMPACT != "HIGH", match(d[["Acquired with"]], c("both inhibitors", "sotorasib", "adagrasib")), -pmax(at("Sotorasib", "mutect2_af"), at("Adagrasib", "mutect2_af"), na.rm = TRUE), f$label), ]
}
legend <- function(d, human) {
  if (any(d[["RAS84 signature"]] == "yes")) stop("a variant lies in a RAS84 gene: the legend says that none does")
  about <- c("Content" = sprintf("Variants of high or moderate predicted impact called in sotorasib- or adagrasib-resistant cells and not in the parental cells: %s. One row per variant.",
      paste(vapply(unique(d[["Cell line"]]), function(l) { x <- d[["Impact"]][d[["Cell line"]] == l]; sprintf("%s, %d variants (%d high, %d moderate)", l, length(x), sum(x == "high"), sum(x == "moderate")) }, ""), collapse = "; ")),
    "Genome" = if (human) "GRCh38; Ensembl release 116" else "GRCm39; Ensembl release 116",
    "Calls" = "Mutect2 and Strelka2 against the normal sample, on the alignments at full depth. Both callers PASS, allele fraction of 0.05 or more and depth of 10 or more in each caller.",
    "Not in the parental cells" = "Neither caller reports the allele with 2 or more reads in the parental cells, whether or not that call passes the filters.",
    "Impact" = "Ensembl VEP, one consequence per variant, protein-coding genes. High: stop gained, frameshift, splice acceptor or donor and the like. Moderate: missense, in-frame insertion or deletion.",
    if (!human) c("Known polymorphisms" = "Variants with a dbSNP id are left out."))
  col <- c("Cell line" = "Cell line of the resistant populations.", "Gene" = "Gene symbol.", "Human orthologue" = "Human gene used to match the gene sets.", "Protein change" = "HGVS, on the protein of the transcript. Empty for splice-site variants.",
    "Consequence" = "Consequence given by VEP.", "Impact" = "Predicted impact, high or moderate.", "Acquired with" = "Inhibitor under which the variant is called by both callers.", "Chromosome" = "", "Position" = "First base, 1-based.",
    "Reference" = "Reference allele, forward strand.", "Alternate" = "Variant allele, forward strand.", "allele fraction (Mutect2)" = "Empty where the variant is not called in that population. The same for the other columns of the two callers.",
    "variant reads (Mutect2)" = "Reads with the variant.", "depth (Mutect2)" = "Reads at the position.", "allele fraction (Strelka2)" = "Variant reads over reference and variant reads (tier 1).", "variant reads (Strelka2)" = "Reads with the variant.",
    "depth (Strelka2)" = "Reference and variant reads.", "MAPK/ERK signature" = "Gene of the MAPK/ERK signature.", "RAS84 signature" = "RAS-family gene or gene of the RAS84 signature. None in this table.",
    "MPAS signature" = "Gene of the MAPK Pathway Activity Score.", "Cancer gene (NCG)" = "Cancer gene of the Network of Cancer Genes.", "Known variant id" = "dbSNP (rs) or COSMIC (COSV) id at the position.",
    "Highest population frequency" = "Highest allele frequency in the populations of 1000 Genomes and gnomAD.", "Coding change" = "HGVS, on the transcript.", "Transcript" = "Ensembl transcript.", "Ensembl gene" = "Ensembl gene id.")
  h <- unique(sub("^(Sotorasib|Adagrasib), ", "", names(d))); stopifnot(h %in% names(col))
  data.frame(Item = c(names(about), "Columns", h), Description = c(unname(about), "", unname(col[h])), stringsAsFactors = FALSE)
}
write_table <- function(lines, file, title) {
  d <- make_table(lines); human <- lines[1] != "MEF"; g <- legend(d, human); n <- names(d)
  w <- ifelse(n %in% c("Consequence", "Known variant id"), 30, ifelse(n %in% c("Protein change", "Coding change", "Transcript", "Ensembl gene"), 22, ifelse(n %in% c("Cell line", "Gene", "Human orthologue", "Acquired with", "Position"), 15, 12.5)))
  cols <- lapply(seq_along(n), function(i) xl_col_spec(i, width = w[i], format = if (grepl("allele fraction", n[i])) xl_num_format("0.000") else if (n[i] == "Position") xl_num_format("#,##0") else if (n[i] == "Highest population frequency") xl_num_format("0.000000") else NULL))
  left <- xl_align(horizontal = "left", vertical = "top", wrap = TRUE)
  sheets <- list(Variants = xl_sheet(d, cols = cols, freeze = list(row = 1, col = 2), autofilter = TRUE),
                 Legend = xl_sheet(g, cols = list(xl_col_spec(1, width = 32, format = xl_font(bold = TRUE) + left), xl_col_spec(2, width = 110, format = left))))
  p <- xl_properties(title = title, default_format = xl_font(name = "Arial", size = 9), header_format = xl_font(name = "Arial", size = 9, bold = TRUE) + xl_align(horizontal = "left", vertical = "top", wrap = TRUE) + xl_fill(background = "#E6E6E6"), header_row_height = 50)
  f <- file.path(OUT, file); write_xlsx(xl_workbook(sheets, properties = p), f)
  message(sprintf("Wrote Tables/%s: %d variants (%d high, %d moderate), %d columns", file, nrow(d), sum(d$Impact == "high"), sum(d$Impact == "moderate"), ncol(d)))
}
write_table(c("H23", "Calu-1"), "Supplementary_Table_acquired_variants_H23_Calu-1.xlsx", "Acquired variants of high or moderate impact, H23 and Calu-1")
write_table("MEF", "Supplementary_Table_acquired_variants_mouse.xlsx", "Acquired variants of high or moderate impact, mouse cells")
