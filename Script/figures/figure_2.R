#!/usr/bin/env Rscript
# =============================================================================
# figure_2.R
#
# Draws Figure 2 of the manuscript: "Genomic landscape and transcriptomic
# rewiring in KRAS G12C cell lines under selective inhibitor pressure".
# One page, 183 x 246.6 mm, vector PDF with text kept as text. Every panel is
# drawn at its final size from the project inputs.
#
#   A  circos, parental H23 and Calu-1
#   B  acquired high-impact variants, marked for MAPK/ERK and cancer genes: input/acquired_variants.tsv, written by
#      Script/mutations/acquired_variants_build.R (all acquired variants: Script/mutations/acquired_variants_tables.R)
#   C  genes with a copy-number gain or loss
#   D  Jaccard index of the gain-or-loss gene sets (gains and losses together)
#   E  MAPK-cascade genes with a gain or loss only in resistant cells; a population without one is left blank
#   F  DEGs, sotorasib against adagrasib
#   G  over-representation, KEGG and Hallmark gene sets, up- and downregulated DEGs tested apart;
#      sets and their order from the test on all DEGs of a contrast
#   H  MAPK-cascade DEGs, up and down
#   I  top-20 up and top-20 down MAPK-cascade DEGs
#
# Run, from the project folder (the script takes no argument and has no option):
#       Rscript Script/ora/run_ORA_H23_CALU.R     writes ora_H23.rds and ora_CALU.rds; needed once
#       Rscript Script/figures/figure_2.R         about three minutes
#
# Inputs   the eight files listed under INPUTS below
# Outputs  Figures/manuscript/Figure_2.pdf
#          Figures/manuscript/Figure_2_run_record.txt   the inputs of the run with their MD5, R and package versions
#
# Reproducibility. No step is random: two runs on the same inputs with the same package versions give the same page.
# INPUTS holds the MD5 of each file the manuscript figure was made from; a file that differs gives a warning.
# Text is set in Helvetica, which macOS provides; on a system without it cairo takes another font and text moves.
#
# One colour, one meaning across the page:
#   cell population   parental grey, sotorasib blue, adagrasib amber
#   copy number       blue-violet <-> red around two copies: loss/gain, deletion/duplication
#   expression        purple <-> green around 0: down/up (panels F, G, H, I)
#   Jaccard index     white -> teal, 0.5 to 1 (panel D)
#   expression level  pale yellow -> orange -> dark brown: mean TPM of the nine samples, log10 scale (panel I)
#   no call           light grey in panel C, blank in panel E;  markers (MAPK/ERK, MPAS, cancer gene,
#                     both lines)  dark cell
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(stringr); library(purrr)
  library(ggplot2); library(ggalluvial); library(grid)
  library(circlize); library(ComplexHeatmap)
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
if (length(commandArgs(trailingOnly = TRUE))) stop("figure_2.R takes no argument")
OUT_DIR     <- file.path(.project_root, "Figures", "manuscript")
OUT_PDF     <- file.path(OUT_DIR, "Figure_2.pdf")
OUT_RECORD  <- file.path(OUT_DIR, "Figure_2_run_record.txt")
source(file.path(.project_root, "Script", "utils", "utils_signatures.R"))   # MPAS_GENES
source(file.path(.project_root, "Script", "utils", "utils_ora_split.R"))    # split_ora, plot_ora_split

# ---- inputs: the files the manuscript figure was made from, with their MD5 ---------------
# A file that differs gives a warning, because the figure may then differ too. The two ORA tables are
# written by Script/ora/run_ORA_H23_CALU.R from input/H23_CALU_deg.rds and input/go_list__20260214.rds.
INPUTS <- c(
  "input/h23_cnv_snv_sv.rds"                      = "0be451ac90542d258e97102343c71bb6",
  "input/calu_cnv_snv_sv.rds"                     = "77552785fac866870948e4786ea097cc",
  "input/H23_CALU_deg.rds"                        = "14f69e4f70f0f45c1255fd3624b40f3d",
  "input/H23_CALU_counts.rds"                     = "1a0dec902bdd47d7ecc3b9123f8e2afc",
  "input/mapk_erk_signature_East_NatCom_2022.rds" = "a14d2d160a256434e6ff73989e18fafc",
  "input/acquired_variants.tsv"                   = "87d2eff190541ec4841d63c07b2c979a",
  "ora_H23.rds"                                   = "58f8b7e88df20bde830c361233f61f49",
  "ora_CALU.rds"                                  = "4c9c19953068ee7e944554bf057e4901")

# ---- page and type ------------------------------------------------------------
W_MM <- 183                 # double-column width
H_MM <- 246.6
CIRCOS_MM <- 62             # side of each circos square
CIRCOS_LAP_MM <- 2          # the two squares overlap by this much: each drawing leaves about 5 mm free at the right of its square
LAYOUT <- list(             # panel boxes, mm from the top-left corner of the page
  A = c(x = 0,     y = 0,      w = 118.5, h = 75),
  B = c(x = 119.6, y = 0,      w = 62.4,  h = 49.1),
  C = c(x = 119.6, y = 51.6347, w = 62.4,  h = 23.3653),
  D = c(x = 0,   y = 78,    w = 37,  h = 46.6),
  E = c(x = 40,  y = 78,    w = 142, h = 46.6),
  F = c(x = 0,   y = 127.6, w = 95,  h = 28),
  G = c(x = 0,   y = 158.6, w = 95,  h = 88),
  H = c(x = 99,  y = 127.6, w = 83,  h = 21),
  I = c(x = 99,  y = 151.6, w = 83,  h = 95))
FONT <- "Helvetica"
FS        <- 7              # all text
FS_GENE   <- 6              # gene and variant names where many share a panel (A, B, E, I)
FS_LETTER <- 9              # panel letters, bold

# ---- names ----------------------------------------------------------------------
LINES <- c(H23 = "H23", CALU = "Calu-1")
COND  <- c("000" = "Parental", "010" = "Sotorasib", "020" = "Adagrasib")
DRUG  <- c(AMG510 = "Sotorasib", MRTX = "Adagrasib")
RAS_FAMILY <- c("KRAS", "HRAS", "NRAS", "MRAS")
BOLD_GENES <- c(RAS_FAMILY, "TP53", "MYC")          # circos labels the text names

# ---- colours ----------------------------------------------------------------------
COL_COND <- c(Parental = "#8C8C8C", Sotorasib = "#0072B2", Adagrasib = "#D17A00")
COL_LESS <- "#3B4CC0"       # copy number: loss, deletion
COL_MORE <- "#B40426"       # copy number: gain, duplication
COL_DOWN <- "#762A83"       # expression: down (purple)
COL_UP   <- "#1B7837"       # expression: up (green)
COL_MID  <- "#F7F7F7"
COL_NONE <- "#D9D9D9"       # no call
COL_REST <- "#B8B8B8"       # DEG with the other inhibitor only
COL_MARK <- c(yes = "grey15", no = "grey93")     # marker cells: MAPK/ERK, MPAS, both lines
COL_CNV  <- c(Amplification = COL_MORE, Loss = COL_LESS, LOH = "#4D4D4D", Neutral = "#D2D2D2")
COL_SV   <- c(DEL = COL_LESS, DUP = COL_MORE)
COL_BND  <- "#333333"
z_ramp   <- colorRamp2(c(-2.5, 0, 2.5), c(COL_DOWN, COL_MID, COL_UP))
COL_JAC  <- "#01665E"       # Jaccard index: teal, a hue that no other code of the page uses
JAC_LIM  <- c(0.5, 1)       # ends of the Jaccard colour scale (panel D); the script stops if an index is below the lower end
jac_ramp <- colorRamp2(JAC_LIM, c("#FFFFFF", COL_JAC))
COL_TPM  <- c("#FFF2B8", "#F08C2E", "#6B1D0A")   # expression level: pale yellow -> orange -> dark brown (panel I)
TPM_LIM  <- c(0.1, 1000)    # ends of the TPM colour scale, a log10 scale; a gene outside it takes the end colour
tpm_ramp <- colorRamp2(seq(log10(TPM_LIM[1]), log10(TPM_LIM[2]), length.out = 3), COL_TPM)

# ---- thresholds --------------------------------------------------------------------
PADJ_MAX <- 0.01
LFC_MIN  <- 0.5
TOP_N    <- 20
ORA_PADJ <- 0.1
ORA_TOP  <- 10                                   # sets per collection, by best adjusted P of the test on all DEGs
ORA_EXTRA <- c(kegg = "Mapk Signaling Pathway")  # shown below the top terms when enriched; character(0) to drop
B_IMPACT <- "HIGH"                                # panel B: impact class drawn; acquired_variants_tables.R lists high and moderate
B_MARKS  <- c(mapk = "MAPK/ERK", ncg = "Cancer gene")
# panel B: marker rows, in this order. mapk = MAPK/ERK signature, ncg = Network of Cancer Genes. No variant of
# the panel lies in a RAS (RAS family, RAS84) or MPAS gene, so these two have no row; the script stops if that changes.

# -----------------------------------------------------------------------------
# DATA
# -----------------------------------------------------------------------------
in_path <- setNames(file.path(.project_root, names(INPUTS)), basename(names(INPUTS)))
if (!all(file.exists(in_path)))
  stop("missing: ", paste(names(INPUTS)[!file.exists(in_path)], collapse = ", "),
       " (ora_H23.rds and ora_CALU.rds are written by Script/ora/run_ORA_H23_CALU.R)")
IN_MD5 <- unname(tools::md5sum(in_path))
for (i in which(IN_MD5 != INPUTS))
  warning(names(INPUTS)[i], " is not the file the manuscript figure was made from: MD5 ", IN_MD5[i], ", expected ", INPUTS[[i]], call. = FALSE)
dat <- list(H23  = readRDS(in_path[["h23_cnv_snv_sv.rds"]]),
            CALU = readRDS(in_path[["calu_cnv_snv_sv.rds"]]))
deg       <- readRDS(in_path[["H23_CALU_deg.rds"]])
counts_df <- readRDS(in_path[["H23_CALU_counts.rds"]])
mapk_erk  <- readRDS(in_path[["mapk_erk_signature_East_NatCom_2022.rds"]])
ora <- bind_rows(readRDS(in_path[["ora_H23.rds"]]) %>% mutate(cell_line = "H23"),
                 readRDS(in_path[["ora_CALU.rds"]]) %>% mutate(cell_line = "CALU"))
.nz <- function(x) x[!is.na(x) & nzchar(x)]
mapk_sym  <- .nz(unique(mapk_erk$gene_symbol[mapk_erk$gs_name == "GOBP_MAPK_CASCADE"]))
mapk_ensg <- .nz(unique(mapk_erk$human_ensembl_gene[mapk_erk$gs_name == "GOBP_MAPK_CASCADE"]))

# ---- A: circos (condition 000) -----------------------------------------------------
CANON <- c(paste0("chr", 1:22), "chrX", "chrY")
HG38  <- data.frame(chr = CANON, start = 1L,
  end = c(248956422L, 242193529L, 198295559L, 190214555L, 181538259L, 170805979L, 159345973L, 145138636L,
          138394717L, 133797422L, 135086622L, 133275309L, 114364328L, 107043718L, 101991189L, 90338345L,
          83257441L, 80373285L, 58617616L, 64444167L, 46709983L, 50818468L, 156040895L, 57227415L))
prep_circos <- function(key) {
  cnv <- as_tibble(dat[[key]]$CNV) %>% filter(as.character(condition) == "000")
  barcode <- unique(as.character(cnv$barcode)); stopifnot(length(barcode) == 1)
  sv <- as_tibble(dat[[key]]$SV, rownames = "._rn") %>% filter(startsWith(._rn, .env$barcode)) %>% select(-._rn)
  seg <- cnv %>% distinct(chromosome, start.pos, end.pos, .keep_all = TRUE) %>%
    transmute(chr = as.character(chromosome), start = as.integer(start.pos), end = as.integer(end.pos),
              CNt = as.integer(CNt), category = as.character(category)) %>%
    filter(chr %in% CANON)
  cap <- ceiling(quantile(seg$CNt, 0.95, na.rm = TRUE)); if (!is.finite(cap) || cap < 4) cap <- 6
  seg$CNt_plot <- pmin(seg$CNt, cap)
  sv_u <- sv %>% filter(IMPACT == "HIGH") %>% distinct(CHROM, POS, REF, ALT, .keep_all = TRUE) %>%
    mutate(POS = as.integer(POS), TUMOR_AF = as.numeric(TUMOR_AF)) %>% filter(CHROM %in% CANON)
  mate <- str_match(sv_u$ALT, "[\\[\\]]([^:\\[\\]]+):([0-9]+)[\\[\\]]")
  bnd <- sv_u %>% mutate(mate_chr = mate[, 2], mate_pos = suppressWarnings(as.integer(mate[, 3]))) %>%
    filter(SVTYPE == "BND", !is.na(mate_chr), !is.na(mate_pos), mate_chr %in% CANON) %>%
    mutate(pair = pmap_chr(list(CHROM, POS, mate_chr, mate_pos), function(a, b, c, d)
      paste(sort(c(paste(a, b, sep = ":"), paste(c, d, sep = ":"))), collapse = "|"))) %>%
    distinct(pair, .keep_all = TRUE)
  tick <- sv_u %>% filter(SVTYPE %in% c("DEL", "DUP"))
  gene_sig <- cnv %>%
    transmute(gene_name, chr_g = as.character(chr), start_g = as.integer(start), end_g = as.integer(end),
              ras84 = isRAS84 == "RAS84") %>%
    group_by(gene_name, chr_g, start_g, end_g) %>% summarise(ras84 = any(ras84), .groups = "drop") %>%
    filter(chr_g %in% CANON)
  amp  <- unique(cnv$gene_name[cnv$category == "Amplification"])
  loss <- unique(cnv$gene_name[cnv$category == "Loss"])
  svg  <- unique(sv$gene_name[sv$IMPACT == "HIGH"])
  hit  <- c(amp, loss, svg)
  ras84_hit <- gene_sig$gene_name[which(gene_sig$ras84 & gene_sig$gene_name %in% hit)]
  plotted <- unique(c(intersect(c("MYC", "TP53"), hit), ras84_hit, intersect(RAS_FAMILY, hit)))
  genes <- gene_sig %>% filter(gene_name %in% plotted) %>%
    mutate(hit_amp = gene_name %in% amp, hit_loss = gene_name %in% loss, hit_sv = gene_name %in% svg) %>%
    arrange(match(chr_g, CANON), start_g)
  lab <- distinct(bind_rows(genes %>% filter(hit_amp | hit_loss), genes %>% filter(hit_sv)), gene_name, .keep_all = TRUE)
  list(seg = seg, cap = cap, bnd = bnd, tick = tick, lab = lab)
}

# ---- B: acquired high-impact variants --------------------------------------------------------
# The table is written by Script/mutations/acquired_variants_build.R from the Mutect2 and Strelka2 calls at full depth.
prep_mut <- function(line) {                    # B: variants of the B_IMPACT classes called in a resistant population and absent from the parental cells
  v <- read.delim(in_path[["acquired_variants.tsv"]], stringsAsFactors = FALSE, na.strings = "")
  v <- v[v$line == line & v$IMPACT %in% B_IMPACT, ]; id <- unique(v$id); f <- v[match(id, v$id), ]
  af  <- matrix(v$mutect2_af[match(paste(rep(id, 2), rep(c("Sotorasib", "Adagrasib"), each = length(id))), paste(v$id, v$population))], ncol = 2)
  pat <- ifelse(!is.na(af[, 1]) & !is.na(af[, 2]), 1L, ifelse(!is.na(af[, 1]), 2L, 3L))         # 1 both inhibitors, 2 sotorasib only, 3 adagrasib only
  o <- order(pat, f$IMPACT != "HIGH", -pmax(af[, 1], af[, 2], na.rm = TRUE), f$label)            # in each of the three groups: high impact first, then by allele fraction
  list(af = af[o, , drop = FALSE], labels = f$label[o], high = (f$IMPACT == "HIGH")[o], ras = (f$ras == 1)[o], mapk = (f$mapk_erk == 1)[o],
       mpas = (f$mpas == 1)[o], ncg = (f$ncg == 1)[o], pat = pat[o])
}

# ---- C, D, E: gene-level copy number ---------------------------------------------------
# A gene is altered where the gene-level table calls it Amplification or Loss. Values are copies from two: CNt - 2.
cnv_events <- function(key) {                   # Amplification and Loss rows of the gene-level table
  as_tibble(dat[[key]]$CNV) %>%
    transmute(gene_name = as.character(gene_name), condition = as.character(condition),
              category = as.character(category), CNt = as.integer(CNt)) %>%
    filter(!is.na(gene_name), nzchar(gene_name), condition %in% names(COND),
           category %in% c("Amplification", "Loss"))
}
prep_cnv_all <- function(key) {                 # C: genes x populations, CNt - 2 where the gene is altered
  ev <- cnv_events(key)
  amp <- ev %>% filter(category == "Amplification") %>% group_by(gene_name, condition) %>% summarise(a = max(CNt), .groups = "drop")
  del <- ev %>% filter(category == "Loss") %>% group_by(gene_name, condition) %>% summarise(d = min(CNt), .groups = "drop")
  ag <- full_join(amp, del, by = c("gene_name", "condition")) %>%
    mutate(CNt = case_when(!is.na(a) & !is.na(d) ~ ifelse(abs(a - 2) >= abs(d - 2), a, d), !is.na(a) ~ a, TRUE ~ d),
           delta = CNt - 2L)
  genes <- sort(unique(ag$gene_name))
  m <- matrix(NA_real_, length(genes), length(COND), dimnames = list(genes, names(COND)))
  m[cbind(match(ag$gene_name, genes), match(ag$condition, names(COND)))] <- ag$delta
  m
}
prep_jaccard <- function(key) {                 # D: genes with a gain or a loss, per population
  ev <- cnv_events(key)
  sets <- lapply(names(COND), function(k) unique(ev$gene_name[ev$condition == k])); names(sets) <- unname(COND)
  j <- function(a, b) length(intersect(a, b)) / length(union(a, b))
  list(m = outer(seq_along(sets), seq_along(sets), Vectorize(function(i, k) j(sets[[i]], sets[[k]]))),
       n = lengths(sets))
}
prep_drug_only <- function(key) {               # E: MAPK-cascade genes altered in a resistant line and not in parental
  ag <- cnv_events(key) %>% group_by(gene_name, condition) %>%
    summarise(delta = CNt[which.max(abs(CNt - 2))] - 2L, .groups = "drop")
  d <- ag %>% filter(gene_name %in% mapk_sym)
  genes <- setdiff(unique(d$gene_name[d$condition %in% c("010", "020")]), unique(d$gene_name[d$condition == "000"]))
  m <- matrix(NA_real_, 2, length(genes), dimnames = list(c("010", "020"), genes))
  for (k in rownames(m)) { s <- ag %>% filter(gene_name %in% genes, condition == k); m[k, s$gene_name] <- s$delta }
  mc <- m; mc[is.na(mc)] <- 0
  list(m = m, order = if (length(genes) > 1) hclust(dist(t(mc)), method = "complete")$order else seq_along(genes))
}

# ---- F, H, I: expression ---------------------------------------------------------------
deg_status <- function(contrast_name) {
  deg %>% filter(contrast == contrast_name) %>%
    mutate(status = case_when(!is.na(padj) & padj < PADJ_MAX & log2FoldChange >  LFC_MIN ~ "up",
                              !is.na(padj) & padj < PADJ_MAX & log2FoldChange < -LFC_MIN ~ "down",
                              TRUE ~ "rest")) %>%
    select(gene_id_nv, status) %>% distinct(gene_id_nv, .keep_all = TRUE)
}
prep_alluvial <- function(key) {                # F: status under sotorasib against status under adagrasib
  full_join(deg_status(sprintf("%s__AMG510_vs_NAIVE", key)) %>% rename(A = status),
            deg_status(sprintf("%s__MRTX_vs_NAIVE", key)) %>% rename(B = status), by = "gene_id_nv") %>%
    mutate(A = ifelse(is.na(A), "rest", A), B = ifelse(is.na(B), "rest", B)) %>%
    filter(!(A == "rest" & B == "rest")) %>%
    mutate(A = factor(A, levels = c("up", "rest", "down")), B = factor(B, levels = c("up", "rest", "down"))) %>%
    count(A, B, .drop = FALSE) %>% mutate(line = LINES[[key]])
}
prep_mapk_bar <- function() {                   # H: MAPK-cascade DEGs by direction
  deg %>% filter(gene_id_nv %in% mapk_ensg, !is.na(padj), padj < PADJ_MAX, abs(log2FoldChange) > LFC_MIN) %>%
    separate(contrast, into = c("key", "drug"), sep = "__") %>%
    mutate(drug = factor(unname(DRUG[sub("_vs_NAIVE$", "", drug)]), levels = unname(DRUG)),
           key = factor(key, levels = names(LINES)),
           direction = factor(ifelse(log2FoldChange > 0, "up", "down"), levels = c("up", "down"))) %>%
    count(key, drug, direction, .drop = FALSE) %>% group_by(key, drug) %>%
    mutate(total = sum(n), pct = 100 * n / total) %>% ungroup()
}
top_picks <- function(key) {                    # top-N MAPK-cascade DEGs by the most extreme log2FC of the two contrasts
  d <- deg %>% filter(grepl(paste0("^", key, "__"), contrast), gene_id_nv %in% mapk_ensg, !is.na(padj),
                      !is.na(log2FoldChange), padj < PADJ_MAX, abs(log2FoldChange) > LFC_MIN) %>%
    group_by(gene_id_nv) %>% summarise(max_lfc = max(log2FoldChange), min_lfc = min(log2FoldChange), .groups = "drop")
  union(d %>% filter(max_lfc > 0) %>% slice_max(max_lfc, n = TOP_N) %>% pull(gene_id_nv),
        d %>% filter(min_lfc < 0) %>% slice_min(min_lfc, n = TOP_N) %>% pull(gene_id_nv))
}
prep_top <- function(key, picks) {              # I: log2(CPM + 1), row z-score over the nine samples of the line
  tag <- c(H23 = "h2301", CALU = "cal01")[[key]]
  cols <- grep(tag, colnames(counts_df), value = TRUE)
  treat <- unname(c("0" = "Parental", "1" = "Sotorasib", "2" = "Adagrasib")[substr(sub(".*-", "", cols), 2, 2)])
  smp <- data.frame(sample = cols, treatment = factor(treat, levels = unname(COND))) %>% arrange(treatment, sample)
  raw <- as.matrix(counts_df[, smp$sample]); rownames(raw) <- sub("\\..*$", "", counts_df$Geneid)
  norm <- log2(t(t(raw) / colSums(raw)) * 1e6 + 1)
  rate <- raw / counts_df$Length                  # TPM: reads per base, then scaled to a million per sample
  tpm  <- rowMeans(t(t(rate) / colSums(rate)) * 1e6)
  i <- intersect(rownames(norm), picks)
  m <- norm[i, , drop = FALSE]
  sym <- counts_df$gene_name[match(i, rownames(raw))]
  sym[is.na(sym) | !nzchar(sym)] <- i[is.na(sym) | !nzchar(sym)]
  rownames(m) <- sym
  list(z = t(scale(t(m))), tpm = setNames(unname(tpm[i]), sym), treatment = smp$treatment, ensg = i)
}


# -----------------------------------------------------------------------------
# DRAWING HELPERS  (inside a panel: millimetres from the panel's top-left corner)
# -----------------------------------------------------------------------------
mm <- function(x) unit(x, "mm")
gp <- function(fs = FS, col = "black", face = "plain") gpar(fontsize = fs, fontfamily = FONT, col = col, fontface = face)
.ph <- 0
open_panel <- function(p, letter) {
  .ph <<- p[["h"]]
  pushViewport(viewport(x = mm(p[["x"]]), y = unit(1, "npc") - mm(p[["y"]]), width = mm(p[["w"]]), height = mm(p[["h"]]),
                        just = c("left", "top")))
  grid.text(letter, mm(0), mm(.ph), just = c("left", "top"), gp = gp(FS_LETTER, face = "bold"))
}
close_panel <- function() popViewport()
tx <- function(label, x, y, hjust = 0, vjust = 0.5, fs = FS, col = "black", face = "plain", rot = 0)
  grid.text(label, mm(x), mm(.ph - y), hjust = hjust, vjust = vjust, rot = rot, gp = gp(fs, col, face))
bx <- function(x, y, w, h, fill = NA, col = NA, lwd = 0.5)
  grid.rect(mm(x), mm(.ph - y), mm(w), mm(h), just = c("left", "top"), gp = gpar(fill = fill, col = col, lwd = lwd))
ln <- function(x0, y0, x1, y1, col = "black", lwd = 0.6, lty = 1)
  grid.segments(mm(x0), mm(.ph - y0), mm(x1), mm(.ph - y1), gp = gpar(col = col, lwd = lwd, lty = lty, lineend = "butt"))
tw <- function(label, fs = FS, face = "plain") convertWidth(grobWidth(textGrob(label, gp = gp(fs, face = face))), "mm", valueOnly = TRUE)
text_on <- function(fill) {                     # black or white, whichever reads better on the fill
  v <- col2rgb(fill)[, 1] / 255; v <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4)
  L <- sum(c(0.2126, 0.7152, 0.0722) * v); if (1.05 / (L + 0.05) >= (L + 0.05) / 0.05) "white" else "black"
}
comma <- function(x) format(x, big.mark = ",", trim = TRUE)

# a row of keys starting at x; returns the x where it ends
key_row <- function(items, x, y, sq = 2.1, gap = 2.6) {
  for (it in items) {
    if (it$kind == "title") { tx(it$label, x, y); x <- x + tw(it$label) + 1.6 }
    else if (it$kind == "sq") { bx(x, y - sq / 2, sq, sq, fill = it$col); tx(it$label, x + sq + 0.8, y); x <- x + sq + 0.8 + tw(it$label) + gap }
    else if (it$kind == "line") { ln(x, y, x + 3.6, y, col = it$col, lwd = it$lwd); tx(it$label, x + 4.4, y); x <- x + 4.4 + tw(it$label) + gap }
    else if (it$kind == "word") { tx(it$label, x, y, col = it$col); x <- x + tw(it$label) + gap }
    else if (it$kind == "space") x <- x + it$w
  }
  x
}
sq_key <- function(label, col) list(kind = "sq", label = label, col = col)
pop_items <- function() lapply(names(COL_COND), function(k) sq_key(k, COL_COND[[k]]))
pop_key_w <- function(gap = 2.2) sum(sapply(names(COL_COND), function(k) 2.1 + 0.8 + tw(k))) + 2 * gap
pop_key <- function(x, y) key_row(pop_items(), x, y, gap = 2.2)
# population bars above groups of `n_per` columns of width cw
cond_bars <- function(x, y, cw, n_per = 1, gap = 0, h = 1.2)
  for (i in seq_along(COL_COND)) bx(x + (i - 1) * (n_per * cw + gap), y, n_per * cw, h, fill = COL_COND[[i]])
# colour bar; `at` in data units
colourbar <- function(x, y, w, h, ramp, lim, at, labels = at, horizontal = FALSE, fs = FS) {
  cols <- ramp(seq(lim[1], lim[2], length.out = 128))
  img <- if (horizontal) matrix(cols, nrow = 1) else matrix(rev(cols), ncol = 1)
  grid.raster(img, mm(x), mm(.ph - y), mm(w), mm(h), just = c("left", "top"), interpolate = TRUE)
  bx(x, y, w, h, col = "black", lwd = 0.4)
  f <- (at - lim[1]) / (lim[2] - lim[1])
  for (i in seq_along(at)) {
    if (horizontal) { ln(x + f[i] * w, y + h, x + f[i] * w, y + h + 0.6, lwd = 0.4); tx(labels[i], x + f[i] * w, y + h + 2.1, hjust = 0.5, fs = fs) }
    else { ln(x + w, y + (1 - f[i]) * h, x + w + 0.6, y + (1 - f[i]) * h, lwd = 0.4); tx(labels[i], x + w + 1.1, y + (1 - f[i]) * h, fs = fs) }
  }
}
# horizontal colour key on one text line: low label, bar with the centre label inside, high label
colourkey_inline <- function(x, y, w, h, ramp, lim, lab_lo, lab_mid, lab_hi, fs = FS) {
  tx(lab_lo, x, y, fs = fs); x <- x + tw(lab_lo, fs) + 0.8
  grid.raster(matrix(ramp(seq(lim[1], lim[2], length.out = 128)), nrow = 1), mm(x), mm(.ph - (y - h / 2)), mm(w), mm(h),
              just = c("left", "top"), interpolate = TRUE)
  bx(x, y - h / 2, w, h, col = "black", lwd = 0.4)
  tx(lab_mid, x + w / 2, y, hjust = 0.5, fs = FS_GENE)
  tx(lab_hi, x + w + 0.8, y, fs = fs)
}
# dendrogram segments of an hclust: leaf rank along the leaf axis, height scaled to 0..1
dend_segments <- function(hc) {
  n <- length(hc$order); pos <- numeric(n); pos[hc$order] <- seq_len(n)
  np <- numeric(n - 1); out <- vector("list", n - 1)
  for (i in seq_len(n - 1)) {
    a <- hc$merge[i, 1]; b <- hc$merge[i, 2]
    pa <- if (a < 0) pos[-a] else np[a]; ha <- if (a < 0) 0 else hc$height[a]
    pb <- if (b < 0) pos[-b] else np[b]; hb <- if (b < 0) 0 else hc$height[b]
    np[i] <- (pa + pb) / 2
    out[[i]] <- rbind(c(pa, ha, pa, hc$height[i]), c(pb, hb, pb, hc$height[i]), c(pa, hc$height[i], pb, hc$height[i]))
  }
  s <- do.call(rbind, out); s[, c(2, 4)] <- s[, c(2, 4)] / max(hc$height); s
}
# row order and dendrogram as ComplexHeatmap gives them for a row-clustered heatmap
ch_rows <- function(m, ...) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  ht <- draw(Heatmap(m, cluster_rows = TRUE, cluster_columns = FALSE, show_row_names = FALSE, use_raster = FALSE, ...))
  hc <- as.hclust(row_dend(ht)); stopifnot(identical(as.integer(hc$order), as.integer(row_order(ht))))
  list(order = hc$order, hc = hc)
}

# -----------------------------------------------------------------------------
# PANELS
# -----------------------------------------------------------------------------

# ---- A: circos of the parental lines ------------------------------------------------
bnd_lwd <- function(af) pmax(0.25, pmin(1.6, 0.25 + 1.35 * af))    # link width, linear in allele fraction
CHR_NO_NAME <- c("chr19", "chr21", "chrY")                         # sectors too narrow for a name at this size
draw_circos <- function(P, x, y, s) {           # square of side s (mm), top-left corner at x, y on the page
  par(fig = c(x / W_MM, (x + s) / W_MM, 1 - (y + s) / H_MM, 1 - y / H_MM), new = TRUE, mar = c(0, 0, 0, 0),
      xaxs = "i", yaxs = "i", xpd = NA, family = FONT, ps = FS, cex = 1)
  circos.clear()
  circos.par(gap.after = c(rep(1.2, length(CANON) - 1), 14), start.degree = 90, cell.padding = c(0, 0, 0, 0),
             track.margin = c(0.004, 0.004), points.overflow.warning = FALSE)
  circos.genomicInitialize(HG38, plotType = NULL)
  lab <- P$lab; mid <- as.integer((lab$start_g + lab$end_g) %/% 2L)
  col <- rep("grey25", nrow(lab)); col[lab$hit_loss] <- COL_LESS; col[lab$hit_amp] <- COL_MORE
  circos.genomicLabels(data.frame(chr = lab$chr_g, start = mid, end = mid + 1L,
                                  gene = ifelse(lab$hit_sv, paste0(lab$gene_name, "*"), lab$gene_name)),
                       labels.column = 4, side = "outside", cex = FS_GENE / FS, col = col,
                       font = ifelse(lab$gene_name %in% BOLD_GENES, 2L, 1L), line_col = "grey55", line_lwd = 0.4,
                       padding = 0.2, connection_height = convert_height(1.6, "mm"))
  circos.track(ylim = c(0, 1), track.height = convert_height(2.5, "mm"), bg.border = NA,
               panel.fun = function(x, y) if (!CELL_META$sector.index %in% CHR_NO_NAME)
                 circos.text(CELL_META$xcenter, 0.5, gsub("^chr", "", CELL_META$sector.index),
                             facing = "inside", cex = FS_GENE / FS, niceFacing = TRUE))
  circos.genomicTrack(as.data.frame(P$seg[, c("chr", "start", "end", "CNt_plot", "category")]), ylim = c(0, P$cap),
                      track.height = convert_height(4.6, "mm"), bg.border = "grey85", bg.lwd = 0.3,
                      panel.fun = function(region, value, ...) {
                        circos.genomicRect(region, value, ytop = value$CNt_plot, ybottom = 0,
                                           col = unname(COL_CNV[value$category]), border = NA)
                        circos.lines(CELL_META$cell.xlim, c(2, 2), col = "white", lwd = 0.5)   # two copies
                      })
  circos.yaxis(side = "left", at = c(0, P$cap), sector.index = CANON[1], labels.cex = FS_GENE / FS, lwd = 0.4)
  circos.track(ylim = c(0, 1), track.height = convert_height(1.3, "mm"), bg.border = "grey85", bg.lwd = 0.3,
               panel.fun = function(x, y) {
                 t <- P$tick[P$tick$CHROM == CELL_META$sector.index, , drop = FALSE]
                 if (nrow(t)) circos.segments(t$POS, rep(0.05, nrow(t)), t$POS, rep(0.95, nrow(t)),
                                              col = unname(COL_SV[t$SVTYPE]), lwd = 0.9)
               })
  for (i in seq_len(nrow(P$bnd)))
    circos.link(P$bnd$CHROM[i], P$bnd$POS[i], P$bnd$mate_chr[i], P$bnd$mate_pos[i],
                col = adjustcolor(COL_BND, alpha.f = 0.7), lwd = bnd_lwd(P$bnd$TUMOR_AF[i]), h.ratio = 0.65)
  circos.clear()
}
draw_A <- function(p) {
  open_panel(p, "A")
  s <- CIRCOS_MM; xs <- c(H23 = 0.5, CALU = 0.5 + s - CIRCOS_LAP_MM)
  yl <- p[["h"]] - 4.6; y0 <- (3.4 + yl - 2 - s) / 2          # the two key rows end the panel; the squares sit midway between the titles and the keys
  for (k in names(LINES))
    tx(LINES[[k]], xs[[k]] + s / 2, 1.8, hjust = 0.5)
  key_row(list(list(kind = "title", label = "Copy number"),
               sq_key("Gain", COL_CNV[["Amplification"]]), sq_key("Loss", COL_CNV[["Loss"]]),
               sq_key("LOH", COL_CNV[["LOH"]]), sq_key("Neutral", COL_CNV[["Neutral"]]), list(kind = "space", w = 2),
               list(kind = "title", label = "SV"), sq_key("Duplication", COL_SV[["DUP"]]), sq_key("Deletion", COL_SV[["DEL"]])), 0.5, yl)
  key_row(list(list(kind = "title", label = "Gene labels"), list(kind = "word", label = "gain", col = COL_MORE),
               list(kind = "word", label = "loss", col = COL_LESS), list(kind = "word", label = "* high-impact SV", col = "black"),
               list(kind = "space", w = 2), list(kind = "title", label = "Breakend allele fraction"),
               list(kind = "line", label = "0.1", col = COL_BND, lwd = bnd_lwd(0.1)),
               list(kind = "line", label = "1", col = COL_BND, lwd = bnd_lwd(1))), 0.5, yl + 3)
  close_panel()
  for (k in names(LINES)) draw_circos(CIRC[[k]], p[["x"]] + xs[[k]], p[["y"]] + y0, s)
}

# ---- B: acquired high-impact variants -----------------------------------------------
draw_B <- function(p) {                         # one column per variant: a bar per inhibitor, marker rows below, the label under them
  open_panel(p, "B")
  tx("Acquired high-impact variants", 4.5, 1.8)
  pop_key(p[["w"]] - pop_key_w(), 5.1)
  n <- sapply(MUT, function(B) nrow(B$af)); x0 <- 11.2; gap <- 3        # left edge of the columns; space between the cell lines
  cw <- min(4, (p[["w"]] - x0 - gap * (sum(n > 0) - 1)) / max(1, sum(n)))
  yt <- 11; ph <- 14; yz <- yt + ph              # allele fraction 1 at yt, 0 at yz
  ym <- yz + 1; mh <- 1.8; mg <- 0.436; nm <- length(B_MARKS)        # marker rows from ym: 1.8 mm tall, 0.436 mm apart
  yl <- ym + nm * mh + (nm - 1) * mg + 0.6      # top of the rotated variant labels
  if (yl + max(0, vapply(unlist(lapply(MUT, `[[`, "labels")), tw, 0, fs = FS_GENE)) > p[["h"]])
    warning("panel B: a variant label is longer than the panel and reaches panel C", call. = FALSE)
  tx("Allele fraction", 1.3, yt + ph / 2, hjust = 0.5, rot = 90)
  tx(c("0", "0.5", "1"), x0 - 1.2, yz - c(0, 0.5, 1) * ph, hjust = 1)
  tx(unname(B_MARKS), x0 - 0.9, ym + (seq_len(nm) - 0.5) * mh + (seq_len(nm) - 1) * mg, hjust = 1, fs = FS_GENE)
  bw <- min(0.36 * cw, 0.95); x <- x0
  for (k in names(LINES)) {
    B <- MUT[[k]]; nk <- nrow(B$af); if (!nk) next
    wk <- nk * cw; xc <- x + (seq_len(nk) - 0.5) * cw
    tx(LINES[[k]], min(x + wk / 2, p[["w"]] - tw(LINES[[k]]) / 2), 8.1, hjust = 0.5)
    for (v in c(0.5, 1)) ln(x, yz - v * ph, x + wk, yz - v * ph, col = "grey85", lwd = 0.3)
    for (j in 1:2) {                            # sotorasib bar left of the column centre, adagrasib bar right
      a <- B$af[, j]; ok <- which(!is.na(a)); if (!length(ok)) next
      grid.rect(mm(xc[ok] + (if (j == 1) -bw - 0.05 else 0.05)), mm(.ph - (yz - a[ok] * ph)), mm(bw), mm(a[ok] * ph),
                just = c("left", "top"), gp = gpar(fill = COL_COND[[j + 1]], col = NA))
    }
    ln(x, yz, x + wk, yz, lwd = 0.5)
    for (r in seq_len(nm))
      grid.rect(mm(x + (seq_len(nk) - 1) * cw), mm(.ph - (ym + (r - 1) * (mh + mg))), mm(cw), mm(mh), just = c("left", "top"),
                gp = gpar(fill = unname(COL_MARK[ifelse(B[[names(B_MARKS)[r]]], "yes", "no")]), col = "white", lwd = 0.4))
    grid.text(B$labels, mm(xc), mm(.ph - yl), hjust = 1, vjust = 0.5, rot = 90, gp = gp(FS_GENE))
    x <- x + wk + gap
  }
  close_panel()
}

# ---- C: all genes with a copy-number gain or loss -----------------------------------
cn_image <- function(m, ord, rows_out = 700) {  # colours of the ordered matrix, averaged over blocks of rows
  v <- m[ord, , drop = FALSE]
  col <- matrix(ifelse(is.na(v), COL_NONE, cn_ramp(v)), nrow(v))
  blk <- ceiling(seq_len(nrow(v)) / ceiling(nrow(v) / rows_out))
  as.raster(sapply(seq_len(ncol(v)), function(j) {
    rgbv <- col2rgb(col[, j])
    rgb(tapply(rgbv[1, ], blk, mean), tapply(rgbv[2, ], blk, mean), tapply(rgbv[3, ], blk, mean), maxColorValue = 255)
  }))
}
draw_C <- function(p) {
  open_panel(p, "C")
  tx("Gene-level copy number", 4.5, 1.8)
  cw <- min(6, (p[["w"]] - 21.6) / 6); yb <- 8.4; hb <- p[["h"]] - yb - 4     # the two heatmaps and the colour bar take the width of the panel
  xs <- c(H23 = 2, CALU = 2 + 3 * cw + 3.2)
  for (k in names(LINES)) {
    tx(LINES[[k]], xs[[k]] + 1.5 * cw, 5, hjust = 0.5)
    cond_bars(xs[[k]], 6.6, cw)
    grid.raster(cn_image(CNV_ALL[[k]], CNV_ORD[[k]]), mm(xs[[k]]), mm(.ph - yb), mm(3 * cw), mm(hb), just = c("left", "top"), interpolate = FALSE)
    bx(xs[[k]], yb, 3 * cw, hb, col = "black", lwd = 0.5)
    tx(sprintf("n = %s", comma(nrow(CNV_ALL[[k]]))), xs[[k]] + 1.5 * cw, yb + hb + 2.2, hjust = 0.5)
  }
  xb <- xs[["CALU"]] + 3 * cw + 3.4
  at <- as.integer(c(seq(-2, CN_CAP - 1, by = 2), CN_CAP)); lo <- head(at, -1)
  lab <- c(lo + 2L, sprintf("\u2265%d", CN_CAP + 2L))                # the scale is in copies from two; its labels are CNt
  tx("CNt", xb, 6.2)
  colourbar(xb, yb, 1.8, hb, cn_ramp, c(-2, CN_CAP), at, lab)
  bx(xb, yb + hb + 1.15, 1.8, 2.1, fill = COL_NONE); tx("No call", xb + 2.9, yb + hb + 2.2)     # on the line of the gene counts
  close_panel()
}

# ---- D: Jaccard index between populations -------------------------------------------
draw_D <- function(p) {
  open_panel(p, "D")
  tx(c("Jaccard index of the genes", "with a gain or loss"), 4.5, c(1.8, 4.9))
  cw <- 11.6; ch <- 5.2; x0 <- p[["w"]] - 2 * cw; y1 <- 12.5
  block <- function(J, name, y0) {
    tx(name, 0, y0 - 2.1)
    for (j in 1:2) tx(unname(COND)[j], x0 + (j - 0.5) * cw, y0 - 2.1, hjust = 0.5)
    for (i in 2:3) {
      yy <- y0 + (i - 2) * ch
      tx(unname(COND)[i], x0 - 0.9, yy + ch / 2, hjust = 1)
      for (j in 1:(i - 1)) {
        fill <- jac_ramp(J$m[i, j])
        bx(x0 + (j - 1) * cw, yy, cw, ch, fill = fill, col = "white", lwd = 0.8)
        tx(sprintf("%.2f", J$m[i, j]), x0 + (j - 0.5) * cw, yy + ch / 2, hjust = 0.5, col = text_on(fill))
      }
    }
  }
  block(JAC$H23, LINES[["H23"]], y1)
  block(JAC$CALU, LINES[["CALU"]], y1 + 2 * ch + 7.5)
  yk <- y1 + 4 * ch + 7.5 + 3.4                 # colour key on one line under the two blocks
  tx("Jaccard index", 0, yk)
  colourkey_inline(tw("Jaccard index") + 1.2, yk, 10, 2.4, jac_ramp, JAC_LIM, format(JAC_LIM[1]), format(mean(JAC_LIM)), format(JAC_LIM[2]))
  close_panel()
}

# ---- E: MAPK-cascade genes with a gain or loss only in resistant cells ---------------
draw_E <- function(p) {
  open_panel(p, "E")
  x0 <- 13; n_max <- max(1, sapply(DRUG_ONLY, function(E) ncol(E$m))); cw <- min(2.6, (p[["w"]] - x0) / n_max)
  rh <- 2.7; mh <- 1.6; bh <- p[["h"]] / 2
  for (b in seq_along(LINES)) {
    k <- names(LINES)[b]; E <- DRUG_ONLY[[k]]; y0 <- (b - 1) * bh; n <- ncol(E$m); o <- E$order
    ttl <- if (b > 1) sprintf("%s: %d genes", LINES[[k]], n)
           else sprintf("%s: %d MAPK-cascade genes with a copy-number gain or loss in resistant cells only (CNt scale as in C)", LINES[[k]], n)
    tx(ttl, if (b == 1) 4.5 else 0, y0 + 1.8)
    yb <- y0 + 3.8; ymk <- yb + 2 * rh + 0.3
    tx(unname(COND)[2:3], x0 - 0.9, yb + (1:2 - 0.5) * rh, hjust = 1)
    tx("MPAS", x0 - 0.9, ymk + mh / 2, hjust = 1, fs = FS_GENE)
    if (!n) next
    xl <- x0 + (seq_len(n) - 1) * cw; genes <- colnames(E$m)[o]
    for (i in 1:2) {                            # a cell where the gene has a gain or a loss in that population; blank otherwise
      v <- E$m[i, o]; ok <- !is.na(v)
      if (any(ok)) grid.rect(mm(xl[ok]), mm(.ph - (yb + (i - 1) * rh)), mm(cw), mm(rh), just = c("left", "top"),
                             gp = gpar(fill = cn_ramp(v[ok]), col = "white", lwd = 0.4))
    }
    grid.rect(mm(xl), mm(.ph - ymk), mm(cw), mm(mh), just = c("left", "top"),
              gp = gpar(fill = unname(COL_MARK[ifelse(genes %in% MPAS_GENES, "yes", "no")]), col = "white", lwd = 0.4))
    grid.text(genes, mm(xl + cw / 2), mm(.ph - (ymk + mh + 0.5)), hjust = 1, vjust = 0.5, rot = 90, gp = gp(FS_GENE))
  }
  close_panel()
}

# ---- F: DEGs under sotorasib against adagrasib ---------------------------------------
gg_theme <- theme_classic(base_size = FS, base_family = FONT) +
  theme(text = element_text(size = FS, colour = "black"), axis.text = element_text(size = FS, colour = "black"),
        axis.title = element_text(size = FS), axis.line = element_line(linewidth = 0.3, colour = "black"),
        axis.ticks = element_line(linewidth = 0.3, colour = "black"), axis.ticks.length = unit(0.7, "mm"),
        strip.text = element_text(size = FS, colour = "black"), strip.background = element_blank(),
        legend.text = element_text(size = FS), legend.title = element_text(size = FS),
        plot.margin = margin(0, 0, 0, 0), plot.background = element_blank(), panel.background = element_blank())
STATUS_COL <- c(up = COL_UP, rest = COL_REST, down = COL_DOWN)
draw_F <- function(p) {
  open_panel(p, "F")
  tx("Differentially expressed genes", 4.5, 1.8)
  d <- bind_rows(ALLUVIAL) %>% mutate(line = factor(line, levels = unname(LINES)))
  mid <- d %>% group_by(line) %>%
    summarise(N = sum(n), uu = n[A == "up" & B == "up"], dd = n[A == "down" & B == "down"], .groups = "drop")
  lab <- bind_rows(mid %>% transmute(line, y = N - uu / 2, label = comma(uu)), mid %>% transmute(line, y = dd / 2, label = comma(dd)))
  g <- ggplot(d %>% filter(n > 0), aes(axis1 = A, axis2 = B, y = n)) +
    geom_alluvium(aes(fill = A), width = 0.42, alpha = 0.5, knot.pos = 0.35) +
    geom_stratum(aes(fill = after_stat(stratum)), width = 0.42, colour = "white", linewidth = 0.3) +
    geom_text(stat = "stratum", aes(label = after_stat(format(count, big.mark = ",", trim = TRUE)),
                                    colour = after_stat(ifelse(stratum == "rest", "black", "white"))), size = FS / .pt, family = FONT) +
    geom_text(data = lab, aes(x = 1.5, y = y, label = label), inherit.aes = FALSE, size = FS / .pt, family = FONT, colour = "black") +
    scale_fill_manual(values = STATUS_COL, guide = "none") + scale_colour_identity() +
    scale_x_discrete(limits = unname(DRUG), expand = expansion(add = c(0.28, 0.28))) +
    scale_y_continuous(name = "Genes (n)", breaks = c(0, 2000, 4000, 6000), labels = c("0", "2,000", "4,000", "6,000"),
                       expand = expansion(mult = c(0, 0.02))) +
    facet_wrap(~line, nrow = 1) + labs(x = NULL) + gg_theme +
    theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(), panel.spacing = unit(3, "mm"),
          strip.text = element_text(margin = margin(0, 0, 1, 0)))
  # the two axes share their levels (up, rest, down) on purpose; ggalluvial warns about that and nothing else is silenced
  withCallingHandlers(
    print(g, vp = viewport(x = mm(0), y = mm(.ph - 3.6), width = mm(p[["w"]] - 23), height = mm(.ph - 3.6), just = c("left", "top"))),
    warning = function(w) if (grepl("Some strata appear at multiple axes", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning"))
  xk <- p[["w"]] - 21.5
  bx(xk, 7.4, 2.1, 2.1, fill = COL_UP); tx("Up", xk + 2.9, 8.45)
  bx(xk, 11.2, 2.1, 2.1, fill = COL_DOWN); tx("Down", xk + 2.9, 12.25)
  bx(xk, 15, 2.1, 2.1, fill = COL_REST); tx(c("DEG with the", "other inhibitor", "only"), xk + 2.9, c(16.05, 18.95, 21.85))
  close_panel()
}

# ---- G: over-representation of DEGs --------------------------------------------------
draw_G <- function(p) {
  open_panel(p, "G")
  tx("Over-represented gene sets among DEGs", 4.5, 1.8)
  g <- plot_ora_split(ORA, tick = 0.5, size = c(1.5, 2.2), fs = FS, font = FONT)
  print(g, vp = viewport(x = mm(0), y = mm(.ph - 3.6), width = mm(p[["w"]]), height = mm(.ph - 3.6), just = c("left", "top")))
  close_panel()
}

# ---- H: MAPK-cascade DEGs by direction ------------------------------------------------
draw_H <- function(p) {
  open_panel(p, "H")
  key_row(list(list(kind = "title", label = "MAPK-cascade DEGs"), list(kind = "space", w = 1.4),
               sq_key("Up", COL_UP), sq_key("Down", COL_DOWN)), 4.5, 1.8)
  d <- MAPK_BAR; xb <- 24.5; wb <- p[["w"]] - xb - 13.5; bh <- 3.4
  ys <- c(5, 8.8, 13.6, 17.4); i <- 0
  for (k in names(LINES)) {
    tx(LINES[[k]], 0, mean(ys[i + 1:2]) + bh / 2)
    for (dr in unname(DRUG)) {
      i <- i + 1; r <- d[d$key == k & d$drug == dr, ]; up <- r[r$direction == "up", ]; dn <- r[r$direction == "down", ]
      tx(dr, xb - 0.9, ys[i] + bh / 2, hjust = 1)
      bx(xb, ys[i], wb * up$pct / 100, bh, fill = COL_UP); bx(xb + wb * up$pct / 100, ys[i], wb * dn$pct / 100, bh, fill = COL_DOWN)
      tx(sprintf("%d (%.0f%%)", up$n, up$pct), xb + wb * up$pct / 200, ys[i] + bh / 2, hjust = 0.5, col = "white")
      tx(sprintf("%d (%.0f%%)", dn$n, dn$pct), xb + wb * (up$pct + dn$pct / 2) / 100, ys[i] + bh / 2, hjust = 0.5, col = "white")
      tx(sprintf("n = %d", up$total), xb + wb + 1, ys[i] + bh / 2)
    }
  }
  close_panel()
}

# ---- I: top up and down MAPK-cascade DEGs ----------------------------------------------
draw_I <- function(p) {
  open_panel(p, "I")
  ttl <- sprintf("Top %d up and top %d down MAPK-cascade DEGs", TOP_N, TOP_N)
  tx(ttl, 4.5, 1.8)
  ka <- 5; fk <- FS_GENE                          # the key of the TPM column, at the right of the title line
  xk <- p[["w"]] - (tw("TPM", fk) + 1 + tw("0.1", fk) + 0.8 + ka + 0.8 + tw("1000", fk))
  stopifnot(xk >= 4.5 + tw(ttl) + 1.5)            # it must clear the title
  tx("TPM", xk, 1.8, fs = fk)
  colourkey_inline(xk + tw("TPM", fk) + 1, 1.8, ka, 2.4, tpm_ramp, log10(TPM_LIM), "0.1", "10", "1000", fs = fk)
  dw <- 3; mw <- 2; cw <- 2; gg <- 0.5; nw <- 12; aw <- 2; rh <- 2; yb <- 11.2
  bw <- 9 * cw + 2 * gg; blockw <- dw + 2 * mw + aw + 0.6 + bw + 0.6 + nw
  stopifnot(2 * blockw <= p[["w"]])      # the two blocks must fit the panel
  for (b in seq_along(LINES)) {
    k <- names(LINES)[b]; tp <- TOP[[k]]; o <- tp$order; n <- length(o); x0 <- (b - 1) * (p[["w"]] - blockw)
    xm <- x0 + dw; xa <- xm + 2 * mw; xh <- xa + aw + 0.6; xn <- xh + bw + 0.6
    tx(LINES[[k]], xh + bw / 2, 6.6, hjust = 0.5)
    cond_bars(xh, 9.4, cw, n_per = 3, gap = gg)
    tx(c("both", "MPAS"), xm + c(0.5, 1.5) * mw, yb - 0.6, hjust = 0, rot = 90, fs = FS_GENE)
    tx("TPM", xa + 0.5 * aw, yb - 0.6, hjust = 0, rot = 90, fs = FS_GENE)
    s <- dend_segments(tp$hc)
    grid.segments(mm(x0 + dw - 0.3 - s[, 2] * (dw - 0.4)), mm(.ph - (yb + (s[, 1] - 0.5) * rh)),
                  mm(x0 + dw - 0.3 - s[, 4] * (dw - 0.4)), mm(.ph - (yb + (s[, 3] - 0.5) * rh)),
                  gp = gpar(lwd = 0.4, col = "grey30", lineend = "square"))
    genes <- rownames(tp$z)[o]; yy <- yb + (seq_len(n) - 1) * rh
    grid.rect(mm(xm), mm(.ph - yy), mm(mw), mm(rh), just = c("left", "top"),
              gp = gpar(fill = unname(COL_MARK[ifelse(genes %in% SHARED, "yes", "no")]), col = "white", lwd = 0.4))
    grid.rect(mm(xm + mw), mm(.ph - yy), mm(mw), mm(rh), just = c("left", "top"),
              gp = gpar(fill = unname(COL_MARK[ifelse(genes %in% MPAS_GENES, "yes", "no")]), col = "white", lwd = 0.4))
    for (j in 1:9)
      grid.rect(mm(xh + (j - 1) * cw + ((j - 1) %/% 3) * gg), mm(.ph - yy), mm(cw), mm(rh), just = c("left", "top"),
                gp = gpar(fill = z_ramp(pmax(-2.5, pmin(2.5, tp$z[o, j]))), col = "white", lwd = 0.25))
    grid.text(genes, mm(xn), mm(.ph - (yy + rh / 2)), hjust = 0, vjust = 0.5, gp = gp(FS_GENE))
    grid.rect(mm(xa), mm(.ph - yy), mm(aw), mm(rh), just = c("left", "top"),
              gp = gpar(fill = tpm_ramp(pmax(log10(TPM_LIM[1]), pmin(log10(TPM_LIM[2]), log10(tp$tpm[o])))), col = "white", lwd = 0.4))
  }
  yk <- yb + max(sapply(TOP, function(tp) length(tp$order))) * rh + 2.4
  tx("z-score", 0, yk)
  colourkey_inline(tw("z-score") + 1.2, yk, 12, 2.4, z_ramp, c(-2.5, 2.5), "\u22122.5", "0", "2.5")
  pop_key(p[["w"]] - pop_key_w(), yk)
  close_panel()
}

# -----------------------------------------------------------------------------
# MAIN
# -----------------------------------------------------------------------------
keys      <- setNames(names(LINES), names(LINES))
CIRC      <- lapply(keys, prep_circos)
MUT       <- lapply(LINES, prep_mut)
CNV_ALL   <- lapply(keys, prep_cnv_all)
CN_CAP    <- local({ v <- unlist(lapply(CNV_ALL, as.numeric)); as.integer(ceiling(max(quantile(v[!is.na(v)], 0.99), 2))) })   # one scale for both lines
cn_ramp   <- colorRamp2(c(-2, 0, CN_CAP), c(COL_LESS, COL_MID, COL_MORE))
na_as_zero <- function(m) { m[is.na(m)] <- 0; m }                    # for clustering only: no call counts as two copies
CNV_ORD   <- lapply(CNV_ALL, function(m)                             # clustered row order of panel C; most of the run time
  ch_rows(m, clustering_distance_rows = function(x) dist(na_as_zero(x)), clustering_method_rows = "complete")$order)
JAC       <- lapply(keys, prep_jaccard)
if (any(unlist(lapply(JAC, function(J) J$m[lower.tri(J$m)])) < JAC_LIM[1]))
  stop("panel D: a Jaccard index is below ", JAC_LIM[1], ", the lower end of its colour scale (JAC_LIM)")
DRUG_ONLY <- lapply(keys, prep_drug_only)
ALLUVIAL  <- lapply(keys, prep_alluvial)
ORA       <- split_ora(ora, DRUG, LINES, ORA_TOP, ORA_EXTRA, ORA_PADJ)
MAPK_BAR  <- prep_mapk_bar()
PICKS     <- lapply(keys, top_picks)
TOP       <- lapply(keys, function(k) { tp <- prep_top(k, PICKS[[k]]); c(tp, ch_rows(tp$z)) })
SHARED    <- local({ id <- sub("\\..*$", "", counts_df$Geneid); counts_df$gene_name[match(intersect(PICKS$H23, PICKS$CALU), id)] })

for (m in setdiff(c("ras", "mpas"), names(B_MARKS)))                 # panel B has no marker row for these genes
  if (any(unlist(lapply(MUT, `[[`, m)))) stop("panel B: an acquired variant lies in a ", toupper(m), " gene; give B_MARKS a row for it")

# ---- what the page holds: the numbers to compare between two runs --------------------
for (k in keys) message(sprintf(
  "%-4s A: %d breakend pairs, %d deletions, %d duplications, %d gene labels (%d gain, %d loss) | B: %d acquired variants (MAPK/ERK genes %d, cancer genes %d) | C: %s genes | D: %s | E: %d genes | I: %d genes",
  k, nrow(CIRC[[k]]$bnd), sum(CIRC[[k]]$tick$SVTYPE == "DEL"), sum(CIRC[[k]]$tick$SVTYPE == "DUP"),
  nrow(CIRC[[k]]$lab), sum(CIRC[[k]]$lab$hit_amp), sum(CIRC[[k]]$lab$hit_loss),
  nrow(MUT[[k]]$af), sum(MUT[[k]]$mapk), sum(MUT[[k]]$ncg),
  comma(nrow(CNV_ALL[[k]])), paste(sprintf("%.2f", JAC[[k]]$m[lower.tri(JAC[[k]]$m)]), collapse = " / "), ncol(DRUG_ONLY[[k]]$m), nrow(TOP[[k]]$z)))
for (k in keys) message(sprintf("%-4s B, left to right: %s", k, paste(MUT[[k]]$labels, collapse = "; ")))
for (k in keys) message(sprintf("%-4s I: mean TPM %.2f to %.0f, median %.1f; %d of %d genes below %.1f TPM, drawn at the end of the scale",
  k, min(TOP[[k]]$tpm), max(TOP[[k]]$tpm), median(TOP[[k]]$tpm), sum(TOP[[k]]$tpm < TPM_LIM[1]), length(TOP[[k]]$tpm), TPM_LIM[1]))
message(sprintf("C, E: copy-number scale %d to %d copies from two | G: %d sets, %d points | I: genes in both top lists: %s",
                -2L, CN_CAP, nrow(ORA$sets), nrow(ORA$points), paste(sort(SHARED), collapse = ", ")))

# ---- the page -----------------------------------------------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
grDevices::cairo_pdf(OUT_PDF, width = W_MM / 25.4, height = H_MM / 25.4, pointsize = FS, family = FONT, bg = "white")
par(mar = c(0, 0, 0, 0)); plot.new()          # base graphics start the page; grid then draws on the same page
draw_A(LAYOUT$A); draw_B(LAYOUT$B); draw_C(LAYOUT$C); draw_D(LAYOUT$D); draw_E(LAYOUT$E)
draw_F(LAYOUT$F); draw_G(LAYOUT$G); draw_H(LAYOUT$H); draw_I(LAYOUT$I)
invisible(dev.off())
message("Wrote ", OUT_PDF)

# ---- the record of this run -----------------------------------------------------------
writeLines(c(
  "Figure_2.pdf, written by Script/figures/figure_2.R",
  paste("date:      ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste("script MD5:", unname(tools::md5sum(file.path(.project_root, "Script", "figures", "figure_2.R")))),
  "", "Inputs with their MD5 (an asterisk marks a file that is not the one the manuscript figure was made from):",
  sprintf("  %s %s %s", IN_MD5, ifelse(!is.na(INPUTS) & IN_MD5 != INPUTS, "*", " "), names(INPUTS)),
  "", capture.output(sessionInfo())), OUT_RECORD)
message("Wrote ", OUT_RECORD)
