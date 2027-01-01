#!/usr/bin/env Rscript
# =============================================================================
# figure_5.R
#
# Draws Figure 5 of the manuscript: "Genomic landscape and transcriptomic
# rewiring in KRas-lox KRAS G12C cell lines under selective inhibitor pressure".
# One page, 183 x 246.6 mm, vector PDF with text kept as text. It is the mouse
# counterpart of Figure 2 (Script/figures/figure_2.R), with the same panels
# and one more, panel C, after which the letters are one ahead of those of
# Figure 2, and is drawn the same way: every panel at its final
# size from the project inputs.
#
# The cells are KRas-lox KRAS G12C mouse embryonic fibroblasts in two settings:
#   -4OHT   endogenous wild-type KRas expressed      MEM in the project files
#   +4OHT   endogenous KRas removed ("Rasless")      MEP in the project files
# Whole-genome data exist for +4OHT only (panels A to F); expression data for both (G to J).
#
#   A  circos, parental +4OHT cells, with two hand-made changes (see prep_circos)
#   B  acquired high-impact variants, marked for MAPK/ERK and cancer genes: input/acquired_variants.tsv, written by
#      Script/mutations/acquired_variants_build.R (all acquired variants: Script/mutations/acquired_variants_tables.R)
#   C  coding variants of the human KRAS-G12C transgene, each stem as tall as its allele fraction
#   D  genes with a copy-number gain or loss
#   E  Jaccard index of the gain-or-loss gene sets (gains and losses together)
#   F  MAPK-cascade genes with a gain or loss only in resistant cells; a population without one is left blank
#   G  DEGs, sotorasib against adagrasib
#   H  over-representation, KEGG and Hallmark gene sets, up- and downregulated DEGs tested apart;
#      sets and their order from the test on all DEGs of a contrast
#   I  MAPK-cascade DEGs, up and down
#   J  top-20 up and top-20 down MAPK-cascade DEGs
#
# Run, from the project folder (the script takes no argument and has no option):
#       Rscript Script/ora/run_ORA_MEM_MEP.R      writes ora_MEM.rds and ora_MEP.rds; needed once
#       Rscript Script/figures/figure_5.R         about two minutes
#
# Inputs   the eight files listed under INPUTS below, and the two scripts listed under SOURCED
# Outputs  Figures/manuscript/Figure_5.pdf
#          Figures/manuscript/Figure_5_run_record.txt   the inputs of the run with their MD5, R and package versions
#
# Reproducibility. No step is random: two runs on the same inputs with the same package versions give the same page.
# INPUTS holds the MD5 of each file the manuscript figure was made from; a file that differs gives a warning.
# Text is set in Helvetica, which macOS provides; on a system without it cairo takes another font and text moves.
#
# One colour, one meaning across the page, as in Figure 2:
#   cell population   parental grey, sotorasib blue, adagrasib amber
#   copy number       blue-violet <-> red around two copies: loss/gain, deletion/duplication
#   expression        purple <-> green around 0: down/up (panels G, H, I, J)
#   Jaccard index     white -> teal, 0.5 to 1 (panel E)
#   expression level  pale yellow -> orange -> dark brown: mean TPM of the nine samples, log10 scale (panel J)
#   no call           light grey in panel D, blank in panel F;  markers (MAPK/ERK, cancer gene, both settings; MPAS
#                     where a panel holds an MPAS gene)  dark cell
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
if (length(commandArgs(trailingOnly = TRUE))) stop("figure_5.R takes no argument")
OUT_DIR     <- file.path(.project_root, "Figures", "manuscript")
OUT_PDF     <- file.path(OUT_DIR, "Figure_5.pdf")
OUT_RECORD  <- file.path(OUT_DIR, "Figure_5_run_record.txt")
SOURCED <- c("Script/utils/utils_signatures.R",          # MPAS_GENES, MPAS_GENES_MOUSE
             "Script/utils/utils_ora_split.R")           # split_ora, plot_ora_split
for (f in SOURCED) source(file.path(.project_root, f))

# ---- inputs: the files the manuscript figure was made from, with their MD5 ---------------
# A file that differs gives a warning, because the figure may then differ too. The two ORA tables are
# written by Script/ora/run_ORA_MEM_MEP.R from input/MEM_MEP_deg.rds and input/go_list_mouse.rds.
INPUTS <- c(
  "input/mep_cnv_snv_sv.rds"                      = "2532f2b9e507f5e05b0a9dc6415e268b",
  "input/MEM_MEP_deg.rds"                         = "95f7c3a63dd2fd2ff5c9695958db6bc3",
  "input/MEM_MEP_counts.rds"                      = "11491d2e32589a2feb6de26498580a59",
  "input/mapk_erk_signature_East_NatCom_2022.rds" = "a14d2d160a256434e6ff73989e18fafc",
  "input/acquired_variants.tsv"                   = "87d2eff190541ec4841d63c07b2c979a",
  "input/kras_variants_cell_lines.tsv"            = "ab0df7a9b83de59fcfe4005a9f55e21b",
  "ora_MEM.rds"                                   = "2e3a4503e072bdbae0c70fa52371a380",
  "ora_MEP.rds"                                   = "18eabf0e7effbbe76e954b961785ee73")

# ---- page and type ------------------------------------------------------------
W_MM <- 183                 # double-column width
H_MM <- 246.6
CIRCOS_MM <- 90             # side of the circos square
LAYOUT <- list(             # panel boxes, mm from the top-left corner of the page
  A = c(x = 0,   y = 0,    w = 92, h = 108),
  B = c(x = 95,  y = 0,    w = 88, h = 54),
  C = c(x = 95,  y = 56.8, w = 88, h = 21),
  D = c(x = 95,  y = 80.5, w = 48, h = 27.5),
  E = c(x = 145, y = 80.5, w = 38, h = 27.5),
  F = c(x = 0,   y = 111,  w = 95, h = 25),
  G = c(x = 0,   y = 139,  w = 95, h = 28),
  H = c(x = 0,   y = 170,  w = 95, h = 76.6),
  I = c(x = 99,  y = 111,  w = 83, h = 21),
  J = c(x = 99,  y = 135,  w = 83, h = 111.6))
FONT <- "Helvetica"
FS        <- 7              # all text
FS_GENE   <- 6              # gene and variant names where many share a panel (A, B, C, F, J)
FS_LETTER <- 9              # panel letters, bold

# ---- names ----------------------------------------------------------------------
LINES <- c(MEM = "\u22124OHT", MEP = "+4OHT")       # the two settings, by their names in the project files
WGS   <- "MEP"                                      # the setting with whole-genome data (panels A to F)
COND  <- c("000" = "Parental", "010" = "Sotorasib", "020" = "Adagrasib")
DRUG  <- c(AMG510 = "Sotorasib", MRTX = "Adagrasib")
RAS_FAMILY <- c("Kras", "Hras", "Nras", "Mras")
BOLD_GENES <- c(RAS_FAMILY, "Trp53", "Myc")         # circos labels the text names

# ---- colours ----------------------------------------------------------------------
COL_COND <- c(Parental = "#8C8C8C", Sotorasib = "#0072B2", Adagrasib = "#D17A00")
COL_LESS <- "#3B4CC0"       # copy number: loss, deletion
COL_MORE <- "#B40426"       # copy number: gain, duplication
COL_DOWN <- "#762A83"       # expression: down (purple)
COL_UP   <- "#1B7837"       # expression: up (green)
COL_MID  <- "#F7F7F7"
COL_NONE <- "#D9D9D9"       # no call
COL_REST <- "#B8B8B8"       # DEG with the other inhibitor only
COL_MARK <- c(yes = "grey15", no = "grey93")     # marker cells: MAPK/ERK, cancer gene, MPAS, both settings
COL_CNV  <- c(Amplification = COL_MORE, Loss = COL_LESS, LOH = "#4D4D4D", Neutral = "#D2D2D2")
COL_SV   <- c(DEL = COL_LESS, DUP = COL_MORE)
COL_BND  <- "#333333"
z_ramp   <- colorRamp2(c(-2.5, 0, 2.5), c(COL_DOWN, COL_MID, COL_UP))
COL_JAC  <- "#01665E"       # Jaccard index: teal, a hue that no other code of the page uses
JAC_LIM  <- c(0.5, 1)       # ends of the Jaccard colour scale (panel E); the script stops if an index is below the lower end
jac_ramp <- colorRamp2(JAC_LIM, c("#FFFFFF", COL_JAC))
COL_TPM  <- c("#FFF2B8", "#F08C2E", "#6B1D0A")   # expression level: pale yellow -> orange -> dark brown (panel J)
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
# panel B: marker rows, in this order. mapk = MAPK/ERK signature, ncg = Network of Cancer Genes (through the
# human orthologue). No variant of
# the panel lies in a RAS (RAS family, RAS84) or MPAS gene, so these two have no row; the script stops if that changes.
# The calls in the KRAS-G12C transgene are in a table of their own: panel C.
KRAS_AA      <- 189                              # panel C: codons of KRAS, and its domains as in figure_KRAS_mutations.R
KRAS_DOMAINS <- data.frame(from = c(10, 30, 60, 86, 116), to = c(17, 40, 76, 104, 119),
                           name = c("P-loop", "Switch I", "Switch II", "\u03b13 helix", "NKxD"))

# -----------------------------------------------------------------------------
# DATA
# -----------------------------------------------------------------------------
in_path <- setNames(file.path(.project_root, names(INPUTS)), basename(names(INPUTS)))
if (!all(file.exists(in_path)))
  stop("missing: ", paste(names(INPUTS)[!file.exists(in_path)], collapse = ", "),
       " (ora_MEM.rds and ora_MEP.rds are written by Script/ora/run_ORA_MEM_MEP.R)")
IN_MD5 <- unname(tools::md5sum(in_path))
for (i in which(IN_MD5 != INPUTS))
  warning(names(INPUTS)[i], " is not the file the manuscript figure was made from: MD5 ", IN_MD5[i], ", expected ", INPUTS[[i]], call. = FALSE)
dat <- setNames(list(readRDS(in_path[["mep_cnv_snv_sv.rds"]])), WGS)
deg       <- readRDS(in_path[["MEM_MEP_deg.rds"]])
counts_df <- readRDS(in_path[["MEM_MEP_counts.rds"]])
mapk_erk  <- readRDS(in_path[["mapk_erk_signature_East_NatCom_2022.rds"]])
ora <- bind_rows(readRDS(in_path[["ora_MEM.rds"]]) %>% mutate(cell_line = "MEM"),
                 readRDS(in_path[["ora_MEP.rds"]]) %>% mutate(cell_line = "MEP"))
.nz <- function(x) x[!is.na(x) & nzchar(x)]
# MAPK cascade: GOBP_MAPK_CASCADE of the signature table, which holds human symbols.
#   copy number   the +4OHT table names each gene by its human orthologue (gene_name, upper case), which is
#                 matched as it is: mapk_sym
#   expression    mouse genes: the human symbol in title case
#                 (ABCA7 -> Abca7), then the Ensembl id that the counts table gives for that symbol: mapk_ensg
mapk_sym  <- .nz(unique(mapk_erk$gene_symbol[mapk_erk$gs_name == "GOBP_MAPK_CASCADE"]))
to_mouse_sym <- function(s) paste0(substr(s, 1, 1), tolower(substr(s, 2, nchar(s))))
sym2ensg <- local({
  d <- data.frame(id = sub("\\..*$", "", counts_df$Geneid), sym = as.character(counts_df$gene_name), stringsAsFactors = FALSE)
  d <- d[!is.na(d$sym) & nzchar(d$sym), ]; d <- d[!duplicated(d$sym), ]; setNames(d$id, d$sym)
})
mapk_ensg <- unname(.nz(sym2ensg[to_mouse_sym(mapk_sym)]))
# mouse symbol for a gene of the copy-number table (panel F): its mouse gene; where the human orthologue has several,
# the one spelled like it, else the first by name
mouse_name <- local({
  d <- as.data.frame(dat[[WGS]]$CNV)[, c("gene_name", "mouse_gene_name")]; d[] <- lapply(d, as.character)
  d <- unique(d[!is.na(d$gene_name) & !is.na(d$mouse_gene_name), ])
  s <- split(d$mouse_gene_name, d$gene_name)
  look <- mapply(function(h, m) { m <- sort(m); k <- match(toupper(h), toupper(m)); if (is.na(k)) m[1] else m[k] }, names(s), s)
  function(g) { out <- unname(look[g]); out[is.na(out)] <- to_mouse_sym(g[is.na(out)]); out }
})

# ---- A: circos (condition 000) -----------------------------------------------------
CANON  <- c(paste0("chr", 1:19), "chrX", "chrY")
GENOME <- data.frame(chr = CANON, start = 1L,       # GRCm39 (mm39)
  end = c(195154279L, 181755017L, 159745316L, 156860686L, 151758149L, 149588044L, 144995196L, 130127694L,
          124359700L, 130530862L, 121973369L, 120092757L, 120883175L, 125139656L, 104073951L, 98008968L,
          95294699L, 90720763L, 61420004L, 169476592L, 91455967L))
prep_circos <- function(key) {
  cnv <- as_tibble(dat[[key]]$CNV) %>% filter(as.character(condition) == "000")
  barcode <- unique(as.character(cnv$barcode)); stopifnot(length(barcode) == 1)
  sv <- as_tibble(dat[[key]]$SV, rownames = "._rn") %>% filter(startsWith(._rn, .env$barcode)) %>% select(-._rn)   # .env: the SV table has a barcode column of its own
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
  tick <- sv_u %>% filter(SVTYPE %in% c("DEL", "DUP")) %>% transmute(CHROM = as.character(CHROM), POS, SVTYPE = as.character(SVTYPE))
  # gene labels take the mouse symbols of the two tables: CNV$mouse_gene_name and SV$SYMBOL
  gene_sig <- cnv %>% filter(!is.na(mouse_gene_name)) %>%
    transmute(gene_name = as.character(mouse_gene_name), chr_g = as.character(chr), start_g = as.integer(start), end_g = as.integer(end),
              ras84 = isRAS84 == "RAS84") %>%
    group_by(gene_name, chr_g, start_g, end_g) %>% summarise(ras84 = any(ras84), .groups = "drop") %>%
    filter(chr_g %in% CANON)
  amp  <- .nz(unique(as.character(cnv$mouse_gene_name[cnv$category == "Amplification"])))
  loss <- .nz(unique(as.character(cnv$mouse_gene_name[cnv$category == "Loss"])))
  svg  <- .nz(unique(as.character(sv$SYMBOL[sv$IMPACT == "HIGH"])))
  hit  <- c(amp, loss, svg)
  ras84_hit <- gene_sig$gene_name[which(gene_sig$ras84 & gene_sig$gene_name %in% hit)]
  plotted <- unique(c(intersect(c("Myc", "Trp53"), hit), ras84_hit, intersect(RAS_FAMILY, hit)))
  genes <- gene_sig %>% filter(gene_name %in% plotted) %>%
    mutate(hit_amp = gene_name %in% amp, hit_loss = gene_name %in% loss, hit_sv = gene_name %in% svg)
  # Two hand-made changes. The cells are HRas-/-; NRas-/-, and the tables do not show the two knockouts:
  # 1. the genes of MEP_STRIP_CNV_LABELS lose their copy-number label and are labelled as SV hits only;
  # 2. each event of MEP_MANUAL_SV, which stands for the genotype of the model and not for a call, is drawn as a tick at the start of its gene, and the gene is labelled as an SV hit.
  MEP_STRIP_CNV_LABELS <- c("Hras", "Nras")
  MEP_MANUAL_SV <- list(
    list(symbol = "Nras", human_symbol = "NRAS", SVTYPE = "DEL", ALT = "<DEL>")
  )
  genes$hit_amp[genes$gene_name %in% MEP_STRIP_CNV_LABELS] <- FALSE
  genes$hit_loss[genes$gene_name %in% MEP_STRIP_CNV_LABELS] <- FALSE
  manual <- character(0)
  for (ev in MEP_MANUAL_SV) {
    g <- gene_sig[gene_sig$gene_name == ev$symbol, , drop = FALSE]; if (!nrow(g)) next
    g <- g[1, ]; manual <- c(manual, ev$symbol)
    tick <- bind_rows(tick, tibble(CHROM = g$chr_g, POS = g$start_g, SVTYPE = ev$SVTYPE))
    if (ev$symbol %in% genes$gene_name) genes$hit_sv[genes$gene_name == ev$symbol] <- TRUE
    else genes <- bind_rows(genes, mutate(g, hit_amp = FALSE, hit_loss = FALSE, hit_sv = TRUE))
  }
  genes <- genes %>% arrange(match(chr_g, CANON), start_g)
  lab <- distinct(bind_rows(genes %>% filter(hit_amp | hit_loss), genes %>% filter(hit_sv)), gene_name, .keep_all = TRUE)
  list(seg = seg, cap = cap, bnd = bnd, tick = tick, lab = lab, manual = manual)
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

# ---- C: coding variants of the KRAS-G12C transgene ---------------------------------------
# The transgene is a contig of its own, without gene annotation and without a counterpart in the mouse normal, so its calls
# (Mutect2, resistant against parental cells) are not in the variant table of panel B. They rest on 5 and 6 reads.
prep_transgene <- function() {
  v <- read.delim(in_path[["kras_variants_cell_lines.tsv"]], stringsAsFactors = FALSE, na.strings = "")
  v <- v[v$locus == "transgene" & v$region == "coding" & v$acquired == 1, ]
  stopifnot(nrow(v) > 0, v$population %in% names(COL_COND), !anyDuplicated(v$protein))
  v <- data.frame(protein = v$protein, codon = as.integer(gsub("[^0-9]", "", v$protein)), population = v$population,
                  alt = v$mutect2_alt, depth = v$mutect2_depth, af = v$mutect2_alt / v$mutect2_depth)
  stopifnot(!is.na(v$af), v$af <= 1, v$codon <= KRAS_AA)
  v[order(v$codon), ]
}

# ---- D, E, F: gene-level copy number ---------------------------------------------------
# A gene is altered where the gene-level table calls it Amplification or Loss. Values are copies from two: CNt - 2.
# Genes go by gene_name, the human orthologue.
cnv_events <- function(key) {                   # Amplification and Loss rows of the gene-level table
  as_tibble(dat[[key]]$CNV) %>%
    transmute(gene_name = as.character(gene_name), condition = as.character(condition),
              category = as.character(category), CNt = as.integer(CNt)) %>%
    filter(!is.na(gene_name), nzchar(gene_name), condition %in% names(COND),
           category %in% c("Amplification", "Loss"))
}
prep_cnv_all <- function(key) {                 # D: genes x populations, CNt - 2 where the gene is altered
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
prep_jaccard <- function(key) {                 # E: genes with a gain or a loss, per population
  ev <- cnv_events(key)
  sets <- lapply(names(COND), function(k) unique(ev$gene_name[ev$condition == k])); names(sets) <- unname(COND)
  j <- function(a, b) length(intersect(a, b)) / length(union(a, b))
  list(m = outer(seq_along(sets), seq_along(sets), Vectorize(function(i, k) j(sets[[i]], sets[[k]]))),
       n = lengths(sets))
}
prep_drug_only <- function(key) {               # F: MAPK-cascade genes altered in a resistant line and not in parental
  ag <- cnv_events(key) %>% group_by(gene_name, condition) %>%
    summarise(delta = CNt[which.max(abs(CNt - 2))] - 2L, .groups = "drop")
  d <- ag %>% filter(gene_name %in% mapk_sym)
  genes <- setdiff(unique(d$gene_name[d$condition %in% c("010", "020")]), unique(d$gene_name[d$condition == "000"]))
  m <- matrix(NA_real_, 2, length(genes), dimnames = list(c("010", "020"), genes))
  for (k in rownames(m)) { s <- ag %>% filter(gene_name %in% genes, condition == k); m[k, s$gene_name] <- s$delta }
  mc <- m; mc[is.na(mc)] <- 0
  list(m = m, order = if (length(genes) > 1) hclust(dist(t(mc)), method = "complete")$order else seq_along(genes))
}

# ---- G, I, J: expression ---------------------------------------------------------------
deg_status <- function(contrast_name) {
  deg %>% filter(contrast == contrast_name) %>%
    mutate(status = case_when(!is.na(padj) & padj < PADJ_MAX & log2FoldChange >  LFC_MIN ~ "up",
                              !is.na(padj) & padj < PADJ_MAX & log2FoldChange < -LFC_MIN ~ "down",
                              TRUE ~ "rest")) %>%
    select(gene_id_nv, status) %>% distinct(gene_id_nv, .keep_all = TRUE)
}
prep_alluvial <- function(key) {                # G: status under sotorasib against status under adagrasib
  full_join(deg_status(sprintf("%s__AMG510_vs_NAIVE", key)) %>% rename(A = status),
            deg_status(sprintf("%s__MRTX_vs_NAIVE", key)) %>% rename(B = status), by = "gene_id_nv") %>%
    mutate(A = ifelse(is.na(A), "rest", A), B = ifelse(is.na(B), "rest", B)) %>%
    filter(!(A == "rest" & B == "rest")) %>%
    mutate(A = factor(A, levels = c("up", "rest", "down")), B = factor(B, levels = c("up", "rest", "down"))) %>%
    count(A, B, .drop = FALSE) %>% mutate(line = LINES[[key]])
}
prep_mapk_bar <- function() {                   # I: MAPK-cascade DEGs by direction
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
prep_top <- function(key, picks) {              # J: log2(CPM + 1), row z-score over the nine samples of the setting
  tag <- c(MEM = "mem01", MEP = "mep01")[[key]]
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

# ---- A: circos of the parental cells -------------------------------------------------
bnd_lwd <- function(af) pmax(0.25, pmin(1.6, 0.25 + 1.35 * af))    # link width, linear in allele fraction
CHR_NO_NAME <- character(0)                                        # sectors too narrow for a name at this size: none
draw_circos <- function(P, x, y, s) {           # square of side s (mm), top-left corner at x, y on the page
  par(fig = c(x / W_MM, (x + s) / W_MM, 1 - (y + s) / H_MM, 1 - y / H_MM), new = TRUE, mar = c(0, 0, 0, 0),
      xaxs = "i", yaxs = "i", xpd = NA, family = FONT, ps = FS, cex = 1)
  circos.clear()
  circos.par(gap.after = c(rep(1.2, length(CANON) - 1), 14), start.degree = 90, cell.padding = c(0, 0, 0, 0),
             track.margin = c(0.004, 0.004), points.overflow.warning = FALSE)
  circos.genomicInitialize(GENOME, plotType = NULL)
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
  s <- CIRCOS_MM; x0 <- (p[["w"]] - s) / 2; y0 <- 3.4; yl <- y0 + s + 1.8     # three key rows under the square
  tx(sprintf("%s, parental cells", LINES[[WGS]]), x0 + s / 2, 1.8, hjust = 0.5)
  key_row(list(list(kind = "title", label = "Copy number"),
               sq_key("Gain", COL_CNV[["Amplification"]]), sq_key("Loss", COL_CNV[["Loss"]]),
               sq_key("LOH", COL_CNV[["LOH"]]), sq_key("Neutral", COL_CNV[["Neutral"]])), 0.5, yl)
  key_row(list(list(kind = "title", label = "SV"), sq_key("Duplication", COL_SV[["DUP"]]), sq_key("Deletion", COL_SV[["DEL"]]),
               list(kind = "space", w = 2), list(kind = "title", label = "Breakend allele fraction"),
               list(kind = "line", label = "0.1", col = COL_BND, lwd = bnd_lwd(0.1)),
               list(kind = "line", label = "1", col = COL_BND, lwd = bnd_lwd(1))), 0.5, yl + 3)
  key_row(list(list(kind = "title", label = "Gene labels"), list(kind = "word", label = "gain", col = COL_MORE),
               list(kind = "word", label = "loss", col = COL_LESS), list(kind = "word", label = "* high-impact SV", col = "black")), 0.5, yl + 6)
  close_panel()
  draw_circos(CIRC, p[["x"]] + x0, p[["y"]] + y0, s)
}

# ---- B: acquired high-impact variants -----------------------------------------------------------
draw_B <- function(p) {                         # one column per variant: a bar per inhibitor, marker rows below, the label under them
  open_panel(p, "B")
  tx(sprintf("Acquired high-impact variants, %s", LINES[[WGS]]), 4.5, 1.8)
  pop_key(p[["w"]] - pop_key_w(), 5.1)
  B <- MUT; gap <- 2; ph <- 14; mh <- 1.8; mg <- 0.436; nm <- length(B_MARKS)
  x0 <- max(vapply(unname(B_MARKS), tw, 0, fs = FS_GENE)) + 1.4      # left of the columns: room for the names of the marker rows
  grp <- list(which(B$pat == 1L), which(B$pat == 2L), which(B$pat == 3L)); caps <- c("Both", "Sotorasib only", "Adagrasib only")
  cw <- min(2.6, (p[["w"]] - x0 - gap * (sum(lengths(grp) > 0) - 1)) / max(1, sum(lengths(grp)))); bw <- 0.36 * cw
  yt <- 12; yz <- yt + ph; ym <- yz + 1; yl <- ym + nm * mh + (nm - 1) * mg + 0.6      # allele fraction 1 at yt, 0 at yz; marker rows from ym; top of the rotated labels
  if (yl + max(0, vapply(B$labels, tw, 0, fs = FS_GENE)) > p[["h"]]) warning("panel B: a variant label is longer than the panel and reaches panel C", call. = FALSE)
  tx("Allele fraction", 1.3, yt + ph / 2, hjust = 0.5, rot = 90)
  tx(c("0", "0.5", "1"), x0 - 1.2, yz - c(0, 0.5, 1) * ph, hjust = 1)
  tx(unname(B_MARKS), x0 - 0.9, ym + (seq_len(nm) - 0.5) * mh + (seq_len(nm) - 1) * mg, hjust = 1, fs = FS_GENE)
  x <- x0
  for (g in seq_along(grp)) {
    idx <- grp[[g]]; nk <- length(idx); if (!nk) next
    wk <- nk * cw; xc <- x + (seq_len(nk) - 0.5) * cw
    tx(caps[g], x + wk / 2, yt - 2.4, hjust = 0.5)
    for (v in c(0.5, 1)) ln(x, yz - v * ph, x + wk, yz - v * ph, col = "grey85", lwd = 0.3)
    for (j in 1:2) {                            # sotorasib bar left of the column centre, adagrasib bar right
      a <- B$af[idx, j]; ok <- which(!is.na(a)); if (!length(ok)) next
      grid.rect(mm(xc[ok] + (if (j == 1) -bw - 0.05 else 0.05)), mm(.ph - (yz - a[ok] * ph)), mm(bw), mm(a[ok] * ph),
                just = c("left", "top"), gp = gpar(fill = COL_COND[[j + 1]], col = NA))
    }
    ln(x, yz, x + wk, yz, lwd = 0.5)
    for (m in seq_len(nm))
      grid.rect(mm(x + (seq_len(nk) - 1) * cw), mm(.ph - (ym + (m - 1) * (mh + mg))), mm(cw), mm(mh), just = c("left", "top"),
                gp = gpar(fill = unname(COL_MARK[ifelse(B[[names(B_MARKS)[m]]][idx], "yes", "no")]), col = "white", lwd = 0.4))
    grid.text(B$labels[idx], mm(xc), mm(.ph - yl), hjust = 1, vjust = 0.5, rot = 90, gp = gp(FS_GENE))
    x <- x + wk + gap
  }
  close_panel()
}

# ---- C: coding variants of the KRAS-G12C transgene --------------------------------------
draw_C <- function(p) {
  open_panel(p, "C")
  tx(sprintf("Coding variants in the KRAS-G12C transgene, %s", LINES[[WGS]]), 4.5, 1.8)
  x0 <- 17; w <- p[["w"]] - x0 - 2; px <- function(a) x0 + (a - 0.5) / KRAS_AA * w
  hmax <- 7; yb <- 15.2; h <- 2.2                 # stem at an allele fraction of 1; foot of the stems, the top of the protein bar; its height
  tx(KRAS_DOMAINS$name, (px(KRAS_DOMAINS$from) + px(KRAS_DOMAINS$to)) / 2, 5.4, hjust = 0.5, fs = FS_GENE)
  bx(x0, yb, w, h, fill = "grey93")
  bx(px(KRAS_DOMAINS$from - 0.5), yb, (KRAS_DOMAINS$to - KRAS_DOMAINS$from + 1) / KRAS_AA * w, h, fill = "grey72")
  tx(c("Allele", "fraction"), 0, yb - hmax / 2 + c(-1.5, 1.5))
  ln(x0 - 1.5, yb, x0 - 1.5, yb - hmax, lwd = 0.4)
  for (a in c(0, 0.5, 1)) { ln(x0 - 2.1, yb - a * hmax, x0 - 1.5, yb - a * hmax, lwd = 0.4); tx(a, x0 - 2.6, yb - a * hmax, hjust = 1) }
  # G12C is part of the construct and has no allele fraction of its own: dashed stem of full height, open circle
  m <- rbind(data.frame(label = "G12C (construct)", codon = 12L, af = 1, col = COL_COND[["Parental"]], called = FALSE),
             data.frame(label = sprintf("%s (%.2f; %d/%d reads)", TRANSGENE$protein, TRANSGENE$af, TRANSGENE$alt, TRANSGENE$depth), codon = TRANSGENE$codon, af = TRANSGENE$af,
                        col = unname(COL_COND[TRANSGENE$population]), called = TRUE))
  for (i in seq_len(nrow(m))) {
    cx <- px(m$codon[i]); ct <- yb - m$af[i] * hmax
    ln(cx, yb, cx, ct + 0.9, col = m$col[i], lwd = 1, lty = if (m$called[i]) 1 else 2)
    grid.circle(mm(cx), mm(.ph - ct), mm(0.9), gp = gpar(fill = if (m$called[i]) m$col[i] else "white", col = m$col[i], lwd = 1))
    tx(m$label[i], cx + 1.6, ct, fs = FS_GENE)
  }
  for (a in c(1, 50, 100, 150, KRAS_AA)) { ln(px(a), yb + h, px(a), yb + h + 0.6, lwd = 0.4); tx(a, px(a), yb + h + 2.1, hjust = 0.5, fs = FS_GENE) }
  tx("Codon", px(125), yb + h + 2.1, hjust = 0.5, fs = FS_GENE)
  close_panel()
}

# ---- D: all genes with a copy-number gain or loss -----------------------------------
cn_image <- function(m, ord, rows_out = 700) {  # colours of the ordered matrix, averaged over blocks of rows
  v <- m[ord, , drop = FALSE]
  col <- matrix(ifelse(is.na(v), COL_NONE, cn_ramp(v)), nrow(v))
  blk <- ceiling(seq_len(nrow(v)) / ceiling(nrow(v) / rows_out))
  as.raster(sapply(seq_len(ncol(v)), function(j) {
    rgbv <- col2rgb(col[, j])
    rgb(tapply(rgbv[1, ], blk, mean), tapply(rgbv[2, ], blk, mean), tapply(rgbv[3, ], blk, mean), maxColorValue = 255)
  }))
}
draw_D <- function(p) {
  open_panel(p, "D")
  tx(sprintf("Gene-level copy number, %s", LINES[[WGS]]), 4.5, 1.8)
  cw <- 10; x0 <- 2; yb <- 8.4; hb <- p[["h"]] - yb - 4
  tx(unname(COND), x0 + (1:3 - 0.5) * cw, 5, hjust = 0.5, fs = FS_GENE)
  cond_bars(x0, 6.6, cw)
  grid.raster(cn_image(CNV_ALL, CNV_ORD), mm(x0), mm(.ph - yb), mm(3 * cw), mm(hb), just = c("left", "top"), interpolate = FALSE)
  bx(x0, yb, 3 * cw, hb, col = "black", lwd = 0.5)
  tx(sprintf("n = %s", comma(nrow(CNV_ALL))), x0 + 1.5 * cw, yb + hb + 2.2, hjust = 0.5)
  xb <- x0 + 3 * cw + 3.4
  at <- as.integer(c(seq(-2, CN_CAP - 2, by = 2), CN_CAP)); lo <- head(at, -1)   # a tick every two copies, and the upper end
  lab <- c(lo + 2L, sprintf("\u2265%d", CN_CAP + 2L))                # the scale is in copies from two; its labels are CNt
  tx("CNt", xb, 6.2)
  colourbar(xb, yb, 1.8, hb, cn_ramp, c(-2, CN_CAP), at, lab)
  bx(xb, yb + hb + 1.15, 1.8, 2.1, fill = COL_NONE); tx("No call", xb + 2.9, yb + hb + 2.2)     # on the line of the gene count
  close_panel()
}

# ---- E: Jaccard index between populations -------------------------------------------
draw_E <- function(p) {
  open_panel(p, "E")
  tx(c("Jaccard index of the genes", sprintf("with a gain or loss, %s", LINES[[WGS]])), 4.5, c(1.8, 4.9))
  cw <- 11.6; ch <- 5.2; x0 <- p[["w"]] - 2 * cw; y1 <- 12
  for (j in 1:2) tx(unname(COND)[j], x0 + (j - 0.5) * cw, y1 - 2.1, hjust = 0.5)
  for (i in 2:3) {
    yy <- y1 + (i - 2) * ch
    tx(unname(COND)[i], x0 - 0.9, yy + ch / 2, hjust = 1)
    for (j in 1:(i - 1)) {
      fill <- jac_ramp(JAC$m[i, j])
      bx(x0 + (j - 1) * cw, yy, cw, ch, fill = fill, col = "white", lwd = 0.8)
      tx(sprintf("%.2f", JAC$m[i, j]), x0 + (j - 0.5) * cw, yy + ch / 2, hjust = 0.5, col = text_on(fill))
    }
  }
  yk <- y1 + 2 * ch + 3.4                       # colour key on one line under the block
  lab <- vapply(c(JAC_LIM[1], mean(JAC_LIM), JAC_LIM[2]), format, ""); kw <- 10     # the ends and the middle of the scale, each as short as it goes
  xk <- p[["w"]] - (tw("Jaccard index") + 1.2 + tw(lab[1]) + 0.8 + kw + 0.8 + tw(lab[3]))   # the key ends at the right edge of the panel
  tx("Jaccard index", xk, yk)
  colourkey_inline(xk + tw("Jaccard index") + 1.2, yk, kw, 2.4, jac_ramp, JAC_LIM, lab[1], lab[2], lab[3])
  close_panel()
}

# ---- F: MAPK-cascade genes with a gain or loss only in resistant cells ---------------
draw_F <- function(p) {
  open_panel(p, "F")
  E <- DRUG_ONLY; n <- ncol(E$m); o <- E$order
  tx(c(sprintf("%s: %d MAPK-cascade genes with a copy-number gain or loss", LINES[[WGS]], n),
       "in resistant cells only (CNt scale as in D)"), 4.5, c(1.8, 4.9))
  x0 <- 14; cw <- min(4, (p[["w"]] - x0) / max(1, n)); rh <- 3; mh <- 1.6
  yb <- 7.9; ymk <- yb + 2 * rh + 0.3
  tx(unname(COND)[2:3], x0 - 0.9, yb + (1:2 - 0.5) * rh, hjust = 1)
  if (n) {
    xl <- x0 + (seq_len(n) - 1) * cw; genes <- colnames(E$m)[o]
    for (i in 1:2) {                            # a cell where the gene has a gain or a loss in that population; blank otherwise
      v <- E$m[i, o]; ok <- !is.na(v)
      if (any(ok)) grid.rect(mm(xl[ok]), mm(.ph - (yb + (i - 1) * rh)), mm(cw), mm(rh), just = c("left", "top"),
                             gp = gpar(fill = cn_ramp(v[ok]), col = "white", lwd = 0.4))
    }
    yt <- ymk + 0.3                             # top of the gene names
    if (any(genes %in% MPAS_GENES)) {           # MPAS marker row, drawn when one of the genes is an MPAS gene
      tx("MPAS", x0 - 0.9, ymk + mh / 2, hjust = 1, fs = FS_GENE)
      grid.rect(mm(xl), mm(.ph - ymk), mm(cw), mm(mh), just = c("left", "top"),
                gp = gpar(fill = unname(COL_MARK[ifelse(genes %in% MPAS_GENES, "yes", "no")]), col = "white", lwd = 0.4))
      yt <- ymk + mh + 0.5
    }
    grid.text(mouse_name(genes), mm(xl + cw / 2), mm(.ph - yt), hjust = 1, vjust = 0.5, rot = 90, gp = gp(FS_GENE))
  }
  close_panel()
}

# ---- G: DEGs under sotorasib against adagrasib ---------------------------------------
gg_theme <- theme_classic(base_size = FS, base_family = FONT) +
  theme(text = element_text(size = FS, colour = "black"), axis.text = element_text(size = FS, colour = "black"),
        axis.title = element_text(size = FS), axis.line = element_line(linewidth = 0.3, colour = "black"),
        axis.ticks = element_line(linewidth = 0.3, colour = "black"), axis.ticks.length = unit(0.7, "mm"),
        strip.text = element_text(size = FS, colour = "black"), strip.background = element_blank(),
        legend.text = element_text(size = FS), legend.title = element_text(size = FS),
        plot.margin = margin(0, 0, 0, 0), plot.background = element_blank(), panel.background = element_blank())
STATUS_COL <- c(up = COL_UP, rest = COL_REST, down = COL_DOWN)
draw_G <- function(p) {
  open_panel(p, "G")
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

# ---- H: over-representation of DEGs --------------------------------------------------
draw_H <- function(p) {
  open_panel(p, "H")
  tx("Over-represented gene sets among DEGs", 4.5, 1.8)
  s <- lapply(ORA, function(d) mutate(d, term = sub("^Metabolism of xenobiotics by cytochrome P450", "Xenobiotic metabolism by P450", term)))   # the panel is narrow
  g <- plot_ora_split(s, tick = 0.3, size = c(1.4, 1.9), fs = FS, font = FONT)
  print(g, vp = viewport(x = mm(0), y = mm(.ph - 3.6), width = mm(p[["w"]]), height = mm(.ph - 3.6), just = c("left", "top")))
  close_panel()
}

# ---- I: MAPK-cascade DEGs by direction ------------------------------------------------
draw_I <- function(p) {
  open_panel(p, "I")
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

# ---- J: top up and down MAPK-cascade DEGs ----------------------------------------------
draw_J <- function(p) {
  open_panel(p, "J")
  ttl <- sprintf("Top %d up and top %d down MAPK-cascade DEGs", TOP_N, TOP_N)
  tx(ttl, 4.5, 1.8)
  ka <- 5; fk <- FS_GENE                          # the key of the TPM column, at the right of the title line
  xk <- p[["w"]] - (tw("TPM", fk) + 1 + tw("0.1", fk) + 0.8 + ka + 0.8 + tw("1000", fk))
  stopifnot(xk >= 4.5 + tw(ttl) + 1.5)            # it must clear the title
  tx("TPM", xk, 1.8, fs = fk)
  colourkey_inline(xk + tw("TPM", fk) + 1, 1.8, ka, 2.4, tpm_ramp, log10(TPM_LIM), "0.1", "10", "1000", fs = fk)
  dw <- 3; mw <- 2; gg <- 0.5; nw <- 12; aw <- 2; rh <- 2.4; yb <- 11.2
  nmk <- if (any(unlist(lapply(TOP, function(tp) rownames(tp$z))) %in% MPAS_GENES_MOUSE)) 2 else 1   # marker columns: "both", and "MPAS" when one of the genes is an MPAS gene
  cw <- if (nmk == 2) 2 else 2.2          # narrower cells where the MPAS column is drawn too, so that the two blocks still fit
  bw <- 9 * cw + 2 * gg; blockw <- dw + nmk * mw + aw + 0.6 + bw + 0.6 + nw
  stopifnot(2 * blockw <= p[["w"]])      # the two blocks must fit the panel
  for (b in seq_along(LINES)) {
    k <- names(LINES)[b]; tp <- TOP[[k]]; o <- tp$order; n <- length(o); x0 <- (b - 1) * (p[["w"]] - blockw)
    xm <- x0 + dw; xa <- xm + nmk * mw; xh <- xa + aw + 0.6; xn <- xh + bw + 0.6
    tx(LINES[[k]], xh + bw / 2, 6.6, hjust = 0.5)
    cond_bars(xh, 9.4, cw, n_per = 3, gap = gg)
    tx(c("both", "MPAS")[seq_len(nmk)], xm + (seq_len(nmk) - 0.5) * mw, yb - 0.6, hjust = 0, rot = 90, fs = FS_GENE)
    tx("TPM", xa + 0.5 * aw, yb - 0.6, hjust = 0, rot = 90, fs = FS_GENE)
    s <- dend_segments(tp$hc)
    grid.segments(mm(x0 + dw - 0.3 - s[, 2] * (dw - 0.4)), mm(.ph - (yb + (s[, 1] - 0.5) * rh)),
                  mm(x0 + dw - 0.3 - s[, 4] * (dw - 0.4)), mm(.ph - (yb + (s[, 3] - 0.5) * rh)),
                  gp = gpar(lwd = 0.4, col = "grey30", lineend = "square"))
    genes <- rownames(tp$z)[o]; yy <- yb + (seq_len(n) - 1) * rh
    grid.rect(mm(xm), mm(.ph - yy), mm(mw), mm(rh), just = c("left", "top"),
              gp = gpar(fill = unname(COL_MARK[ifelse(genes %in% SHARED, "yes", "no")]), col = "white", lwd = 0.4))
    if (nmk == 2) grid.rect(mm(xm + mw), mm(.ph - yy), mm(mw), mm(rh), just = c("left", "top"),
              gp = gpar(fill = unname(COL_MARK[ifelse(genes %in% MPAS_GENES_MOUSE, "yes", "no")]), col = "white", lwd = 0.4))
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
keys      <- setNames(names(LINES), names(LINES))           # the two settings of the expression panels
CIRC      <- prep_circos(WGS)
MUT       <- prep_mut("MEF")
for (m in setdiff(c("ras", "mpas"), names(B_MARKS)))         # panel B has no marker row for these genes
  if (any(MUT[[m]])) stop("panel B: an acquired variant lies in a ", toupper(m), " gene; give B_MARKS a row for it")
TRANSGENE <- prep_transgene()
CNV_ALL   <- prep_cnv_all(WGS)
CN_CAP    <- as.integer(ceiling(max(quantile(CNV_ALL[!is.na(CNV_ALL)], 0.99), 2)))   # upper end of the copy-number scale
cn_ramp   <- colorRamp2(c(-2, 0, CN_CAP), c(COL_LESS, COL_MID, COL_MORE))
na_as_zero <- function(m) { m[is.na(m)] <- 0; m }                    # for clustering only: no call counts as two copies
CNV_ORD   <- ch_rows(CNV_ALL, clustering_distance_rows = function(x) dist(na_as_zero(x)),   # clustered row order of panel D; most of the run time
                     clustering_method_rows = "complete")$order
JAC       <- prep_jaccard(WGS)
if (any(JAC$m[lower.tri(JAC$m)] < JAC_LIM[1]))
  stop("panel E: a Jaccard index is below ", JAC_LIM[1], ", the lower end of its colour scale (JAC_LIM)")
DRUG_ONLY <- prep_drug_only(WGS)
ALLUVIAL  <- lapply(keys, prep_alluvial)
ORA       <- split_ora(ora, DRUG, LINES, ORA_TOP, ORA_EXTRA, ORA_PADJ)
MAPK_BAR  <- prep_mapk_bar()
PICKS     <- lapply(keys, top_picks)
TOP       <- lapply(keys, function(k) { tp <- prep_top(k, PICKS[[k]]); c(tp, ch_rows(tp$z)) })
SHARED    <- local({ id <- sub("\\..*$", "", counts_df$Geneid); counts_df$gene_name[match(intersect(PICKS$MEM, PICKS$MEP), id)] })

# ---- what the page holds: the numbers to compare between two runs --------------------
message(sprintf(
  "%s (%s) A: %d breakend pairs, %d deletions, %d duplications, %d gene labels (%d gain, %d loss, %d SV hits; by hand: %s) | B: %d acquired variants (both inhibitors %d, sotorasib only %d, adagrasib only %d; MAPK/ERK genes %d, cancer genes %d) | D: %s genes | E: %s | F: %d genes",
  WGS, LINES[[WGS]], nrow(CIRC$bnd), sum(CIRC$tick$SVTYPE == "DEL"), sum(CIRC$tick$SVTYPE == "DUP"),
  nrow(CIRC$lab), sum(CIRC$lab$hit_amp), sum(CIRC$lab$hit_loss), sum(CIRC$lab$hit_sv), paste(CIRC$manual, collapse = ", "),
  nrow(MUT$af), sum(MUT$pat == 1L), sum(MUT$pat == 2L), sum(MUT$pat == 3L), sum(MUT$mapk), sum(MUT$ncg),
  comma(nrow(CNV_ALL)), paste(sprintf("%.2f", JAC$m[lower.tri(JAC$m)]), collapse = " / "), ncol(DRUG_ONLY$m)))
for (g in 1:3) message(sprintf("B, %s, left to right: %s", c("both inhibitors", "sotorasib only", "adagrasib only")[g], paste(MUT$labels[MUT$pat == g], collapse = "; ")))
message(sprintf("C, transgene: %s", paste(sprintf("%s %s %d/%d reads", TRANSGENE$protein, TRANSGENE$population, TRANSGENE$alt, TRANSGENE$depth), collapse = "; ")))
message(sprintf("F, left to right: %s", paste(mouse_name(colnames(DRUG_ONLY$m)[DRUG_ONLY$order]), collapse = ", ")))
for (k in keys) message(sprintf("%s (%s) G: %s | I: %s | J: %d genes", k, LINES[[k]],
  paste(with(ALLUVIAL[[k]], sprintf("%s>%s %d", A, B, n)), collapse = ", "),
  paste(with(MAPK_BAR[MAPK_BAR$key == k, ], sprintf("%s %s %d", drug, direction, n)), collapse = ", "), nrow(TOP[[k]]$z)))
for (k in keys) message(sprintf("%-4s J: mean TPM %.2f to %.0f, median %.1f; %d of %d genes below %.1f TPM, drawn at the end of the scale",
  k, min(TOP[[k]]$tpm), max(TOP[[k]]$tpm), median(TOP[[k]]$tpm), sum(TOP[[k]]$tpm < TPM_LIM[1]), length(TOP[[k]]$tpm), TPM_LIM[1]))
message(sprintf("D, F: copy-number scale %d to %d copies from two | H: %d sets, %d points | MAPK-cascade genes: %d symbols, %d in the counts table | J: genes in both top lists: %s",
                -2L, CN_CAP, nrow(ORA$sets), nrow(ORA$points), length(mapk_sym), length(unique(mapk_ensg)), paste(sort(SHARED), collapse = ", ")))

# ---- the page -----------------------------------------------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
grDevices::cairo_pdf(OUT_PDF, width = W_MM / 25.4, height = H_MM / 25.4, pointsize = FS, family = FONT, bg = "white")
par(mar = c(0, 0, 0, 0)); plot.new()          # base graphics start the page; grid then draws on the same page
draw_A(LAYOUT$A); draw_B(LAYOUT$B); draw_C(LAYOUT$C); draw_D(LAYOUT$D); draw_E(LAYOUT$E); draw_F(LAYOUT$F)
draw_G(LAYOUT$G); draw_H(LAYOUT$H); draw_I(LAYOUT$I); draw_J(LAYOUT$J)
invisible(dev.off())
message("Wrote ", OUT_PDF)

# ---- the record of this run -----------------------------------------------------------
writeLines(c(
  "Figure_5.pdf, written by Script/figures/figure_5.R",
  paste("date:      ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste("script MD5:", unname(tools::md5sum(file.path(.project_root, "Script", "figures", "figure_5.R")))),
  sprintf("sourced:    %s %s", unname(tools::md5sum(file.path(.project_root, SOURCED))), SOURCED),
  "", "Inputs with their MD5 (an asterisk marks a file that is not the one the manuscript figure was made from):",
  sprintf("  %s %s %s", IN_MD5, ifelse(!is.na(INPUTS) & IN_MD5 != INPUTS, "*", " "), names(INPUTS)),
  "", capture.output(sessionInfo())), OUT_RECORD)
message("Wrote ", OUT_RECORD)
