#!/usr/bin/env Rscript
# =============================================================================
# figure_3A.R
#
# Draws panel A of Figure 3 of the manuscript: expression of the RAS family
# (KRAS, HRAS, NRAS, MRAS) in parental and resistant H23 and Calu-1 cells.
# The other panels of Figure 3 (dose response, western blots, proliferation)
# are bench data and are not made in this project.
# One small page at the final size of the panel, vector PDF with text kept as
# text, drawn with the type, the colours and the helpers of the Figure 2 script
# (Script/figures/figure_2.R).
#
#   heatmap        log2(CPM + 1) of each gene, row z-score over the 18 samples of the two cell lines
#   log2FC         resistant against parental, from the DEG table, printed in its cell;
#                  an asterisk marks a DEG (adjusted P < PADJ_MAX and |log2FC| > LFC_MIN)
#
# Run, from the project folder (the script takes no argument and has no option):
#       Rscript Script/figures/figure_3A.R        a few seconds
#
# Inputs   the two files listed under INPUTS below
# Outputs  Figures/manuscript/Figure_3A.pdf
#          Figures/manuscript/Figure_3A_run_record.txt   the inputs of the run with their MD5, R and package versions
#
# Reproducibility. No step is random: two runs on the same inputs with the same package versions give the same page.
# INPUTS holds the MD5 of each file the manuscript panel was made from; a file that differs gives a warning.
# Text is set in Helvetica, which macOS provides; on a system without it cairo takes another font and text moves.
#
# Colours. The z-score and the fold change have two different codes:
#   cell population   parental grey, sotorasib blue, adagrasib amber, as in Figures 2 and 5
#   z-score           purple <-> green around 0: lower/higher, the z-score code of panel I of Figures 2 and 5
#   log2FC            blue <-> red around 0: down/up
# =============================================================================

suppressPackageStartupMessages({
  library(grid)
  library(circlize)            # colorRamp2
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
if (length(commandArgs(trailingOnly = TRUE))) stop("figure_3A.R takes no argument")
OUT_DIR     <- file.path(.project_root, "Figures", "manuscript")
OUT_PDF     <- file.path(OUT_DIR, "Figure_3A.pdf")
OUT_RECORD  <- file.path(OUT_DIR, "Figure_3A_run_record.txt")

# ---- inputs: the files the manuscript panel was made from, with their MD5 ----------------
# A file that differs gives a warning, because the panel may then differ too.
INPUTS <- c(
  "input/H23_CALU_deg.rds"    = "14f69e4f70f0f45c1255fd3624b40f3d",
  "input/H23_CALU_counts.rds" = "1a0dec902bdd47d7ecc3b9123f8e2afc")

# ---- page and type ------------------------------------------------------------
W_MM <- 61                  # the page is the panel, at its final size
H_MM <- 47.5
FONT <- "Helvetica"
FS        <- 7              # all text
FS_GENE   <- 6              # numbers in the fold-change cells, centre label of a colour key
FS_LETTER <- 9              # panel letter, bold

# ---- names ----------------------------------------------------------------------
LINES <- c(H23 = "H23", CALU = "Calu-1")
TAG   <- c(H23 = "h2301", CALU = "cal01")           # the cell line in the sample names of the counts table
DRUG  <- c(AMG510 = "Sotorasib", MRTX = "Adagrasib")   # the drug in the contrast names of the DEG table
RAS_FAMILY <- c("KRAS", "HRAS", "NRAS", "MRAS")     # rows, in this order
LFC_LAB <- expression(log[2] * "FC")

# ---- colours ----------------------------------------------------------------------
COL_COND <- c(Parental = "#8C8C8C", Sotorasib = "#0072B2", Adagrasib = "#D17A00")
COL_DOWN <- "#762A83"       # z-score: lower (purple), as in panel I of Figures 2 and 5
COL_UP   <- "#1B7837"       # z-score: higher (green)
COL_MID  <- "#F7F7F7"
COL_FC   <- c(down = "#2166AC", up = "#B2182B")   # log2FC: down (blue), up (red); a code of its own, not that of the z-score
COL_NONE <- "#D9D9D9"       # no row in the DEG table
Z_LIM    <- 2.5             # ends of the z-score colour scale, as in panel I of Figures 2 and 5; values beyond take the end colour
LFC_LIM  <- 1.5             # ends of the log2FC colour scale; the script stops if a fold change lies beyond
z_ramp   <- colorRamp2(c(-Z_LIM, 0, Z_LIM), c(COL_DOWN, COL_MID, COL_UP))
lfc_ramp <- colorRamp2(c(-LFC_LIM, 0, LFC_LIM), c(COL_FC[["down"]], COL_MID, COL_FC[["up"]]))

# ---- thresholds --------------------------------------------------------------------
PADJ_MAX <- 0.01
LFC_MIN  <- 0.5

# -----------------------------------------------------------------------------
# DATA
# -----------------------------------------------------------------------------
in_path <- setNames(file.path(.project_root, names(INPUTS)), basename(names(INPUTS)))
if (!all(file.exists(in_path)))
  stop("missing: ", paste(names(INPUTS)[!file.exists(in_path)], collapse = ", "))
IN_MD5 <- unname(tools::md5sum(in_path))
for (i in which(IN_MD5 != INPUTS))
  warning(names(INPUTS)[i], " is not the file the manuscript panel was made from: MD5 ", IN_MD5[i], ", expected ", INPUTS[[i]], call. = FALSE)
deg       <- readRDS(in_path[["H23_CALU_deg.rds"]])
counts_df <- readRDS(in_path[["H23_CALU_counts.rds"]])

# Expression and fold changes of the RAS family.
#   z     genes x 18 samples: log2(CPM + 1), then the row z-score over all 18 samples. One scale for the two cell
#         lines, so that a difference between the lines shows as well as a difference between populations.
#   lfc   per cell line, genes x drugs: log2 fold change of the resistant population against parental (DEG table)
#   padj  the adjusted P of that contrast;  deg  true where adjusted P < PADJ_MAX and |log2FC| > LFC_MIN
prep_ras <- function() {
  id  <- sub("\\..*$", "", counts_df$Geneid)
  ens <- setNames(id[match(RAS_FAMILY, counts_df$gene_name)], RAS_FAMILY)
  if (anyNA(ens)) stop("not in the counts table: ", paste(RAS_FAMILY[is.na(ens)], collapse = ", "))
  smp <- do.call(rbind, lapply(names(LINES), function(k) {
    cols  <- grep(TAG[[k]], colnames(counts_df), value = TRUE)
    treat <- unname(c("0" = "Parental", "1" = "Sotorasib", "2" = "Adagrasib")[substr(sub(".*-", "", cols), 2, 2)])   # second digit of the last code
    d <- data.frame(sample = cols, line = k, treatment = factor(treat, levels = names(COL_COND)), stringsAsFactors = FALSE)
    d[order(d$treatment, d$sample), ]
  }))
  if (!all(table(smp$line, smp$treatment) == 3)) stop("the counts table does not hold three samples of each population of each cell line")
  raw  <- as.matrix(counts_df[, smp$sample]); rownames(raw) <- id
  norm <- log2(t(t(raw) / colSums(raw)) * 1e6 + 1)                   # log2(CPM + 1)
  m <- norm[ens, , drop = FALSE]; rownames(m) <- names(ens)
  z <- t(scale(t(m)))
  deg_id <- sub("\\..*$", "", as.character(deg$gene_id_nv))
  one <- function(k, d, g, what) {                                   # one value of the DEG table
    r <- deg[as.character(deg$contrast) == sprintf("%s__%s_vs_NAIVE", k, d) & deg_id == ens[[g]], , drop = FALSE]
    if (nrow(r) > 1) stop("more than one row of the DEG table for ", g, " in ", k, ", ", d)
    if (nrow(r)) r[[what]] else NA_real_
  }
  tab <- function(what) lapply(setNames(names(LINES), names(LINES)), function(k)
    matrix(vapply(names(DRUG), function(d) vapply(RAS_FAMILY, function(g) one(k, d, g, what), 0), numeric(length(RAS_FAMILY))),
           length(RAS_FAMILY), length(DRUG), dimnames = list(RAS_FAMILY, unname(DRUG))))
  lfc <- tab("log2FoldChange"); padj <- tab("padj")
  list(z = z, smp = smp, lfc = lfc, padj = padj,
       deg = Map(function(l, p) !is.na(p) & p < PADJ_MAX & !is.na(l) & abs(l) > LFC_MIN, lfc, padj))
}

# -----------------------------------------------------------------------------
# DRAWING HELPERS  (inside the panel: millimetres from its top-left corner)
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
pop_key <- function(x, y) key_row(pop_items(), x, y, gap = 2.2)
# population bars above groups of `n_per` columns of width cw
cond_bars <- function(x, y, cw, n_per = 1, gap = 0, h = 1.2)
  for (i in seq_along(COL_COND)) bx(x + (i - 1) * (n_per * cw + gap), y, n_per * cw, h, fill = COL_COND[[i]])
# horizontal colour key on one text line: low label, bar with the centre label inside, high label
colourkey_inline <- function(x, y, w, h, ramp, lim, lab_lo, lab_mid, lab_hi) {
  tx(lab_lo, x, y); x <- x + tw(lab_lo) + 0.8
  grid.raster(matrix(ramp(seq(lim[1], lim[2], length.out = 128)), nrow = 1), mm(x), mm(.ph - (y - h / 2)), mm(w), mm(h),
              just = c("left", "top"), interpolate = TRUE)
  bx(x, y - h / 2, w, h, col = "black", lwd = 0.4)
  tx(lab_mid, x + w / 2, y, hjust = 0.5, fs = FS_GENE)
  tx(lab_hi, x + w + 0.8, y)
}

# -----------------------------------------------------------------------------
# PANEL
# -----------------------------------------------------------------------------
num <- function(v, digits = NULL) sub("-", "\u2212", if (is.null(digits)) format(v) else sprintf(paste0("%.", digits, "f"), v), fixed = TRUE)   # a number with a true minus sign
draw_A <- function(p) {
  open_panel(p, "A")
  tx("RAS-family expression", 4.5, 1.8)
  ng <- length(RAS_FAMILY)
  cw <- 3; gg <- 0.5; rh <- 3.2; bw <- 9 * cw + 2 * gg      # heatmap: nine columns in three groups
  lw <- 8.2                                                 # width of a fold-change column
  x0 <- 4.6 + max(tw(RAS_FAMILY)) + 0.9                     # left edge of the heatmap, after the cell line, the rule and the gene names
  xl <- x0 + bw + 2.2                                       # left edge of the two fold-change columns
  yb <- 7.4; bgap <- 2.2                                    # top of the first block; gap between the two blocks
  if (xl + length(DRUG) * lw > p[["w"]]) warning("the fold-change columns reach past the right edge of the page", call. = FALSE)
  cond_bars(x0, yb - 2, cw, n_per = 3, gap = gg)
  for (j in seq_along(DRUG)) bx(xl + (j - 1) * lw, yb - 2, lw, 1.2, fill = COL_COND[[DRUG[[j]]]])   # the resistant population of each fold-change column
  tx(LFC_LAB, xl + length(DRUG) * lw / 2, yb - 4, hjust = 0.5)
  for (b in seq_along(LINES)) {
    k <- names(LINES)[b]; y0 <- yb + (b - 1) * (ng * rh + bgap); yy <- y0 + (seq_len(ng) - 1) * rh
    tx(LINES[[k]], 1.7, y0 + ng * rh / 2, hjust = 0.5, rot = 90)
    ln(3.4, y0, 3.4, y0 + ng * rh, lwd = 0.5)
    tx(RAS_FAMILY, x0 - 0.9, yy + rh / 2, hjust = 1)
    z <- RAS$z[RAS_FAMILY, RAS$smp$line == k, drop = FALSE]
    for (j in 1:9)
      grid.rect(mm(x0 + (j - 1) * cw + ((j - 1) %/% 3) * gg), mm(.ph - yy), mm(cw), mm(rh), just = c("left", "top"),
                gp = gpar(fill = z_ramp(pmax(-Z_LIM, pmin(Z_LIM, z[, j]))), col = "white", lwd = 0.25))
    for (j in seq_along(DRUG)) for (i in seq_len(ng)) {
      v <- RAS$lfc[[k]][i, j]; fill <- if (is.na(v)) COL_NONE else lfc_ramp(v)
      bx(xl + (j - 1) * lw, yy[i], lw, rh, fill = fill, col = "white", lwd = 0.4)
      if (is.na(v)) next
      xr <- xl + j * lw - 2.3                               # the numbers end here, so that the decimal points line up; the asterisk follows
      tx(num(v, 2), xr, yy[i] + rh / 2, hjust = 1, fs = FS_GENE, col = text_on(fill))
      if (RAS$deg[[k]][i, j]) tx("*", xr + 0.25, yy[i] + rh / 2, fs = FS, col = text_on(fill))
    }
  }
  yk <- yb + length(LINES) * ng * rh + (length(LINES) - 1) * bgap + 2.8
  pop_key(0, yk)
  tx("z-score", 0, yk + 3.4)
  colourkey_inline(tw("z-score") + 1.2, yk + 3.4, 9, 2.4, z_ramp, c(-Z_LIM, Z_LIM), num(-Z_LIM), "0", num(Z_LIM))
  tx("* DEG", xl + length(DRUG) * lw, yk + 3.4, hjust = 1)   # ends with the fold-change columns
  lab <- expression(log[2] * "FC against parental")
  tx(lab, 0, yk + 6.8)
  colourkey_inline(tw(lab) + 1.2, yk + 6.8, 9, 2.4, lfc_ramp, c(-LFC_LIM, LFC_LIM), num(-LFC_LIM), "0", num(LFC_LIM))
  close_panel()
}

# -----------------------------------------------------------------------------
# MAIN
# -----------------------------------------------------------------------------
RAS <- prep_ras()
if (any(abs(unlist(RAS$lfc)) > LFC_LIM, na.rm = TRUE))
  stop("a fold change lies beyond ", LFC_LIM, ", the end of its colour scale (LFC_LIM)")

# ---- what the page holds: the numbers to compare between two runs --------------------
for (k in names(LINES)) for (g in RAS_FAMILY) message(sprintf(
  "%-4s %s  z-score (parental, sotorasib, adagrasib): %s | %s", k, g,
  paste(sprintf("%.2f", RAS$z[g, RAS$smp$line == k]), collapse = " "),
  paste(sprintf("%s log2FC %.2f, adjusted P %.2g%s", unname(DRUG), RAS$lfc[[k]][g, ], RAS$padj[[k]][g, ], ifelse(RAS$deg[[k]][g, ], " *", "")), collapse = "; ")))
message(sprintf("z-score over %d samples, from %.2f to %.2f | DEG cells: %d of %d", ncol(RAS$z), min(RAS$z), max(RAS$z), sum(unlist(RAS$deg)), length(unlist(RAS$deg))))

# ---- the page -----------------------------------------------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
grDevices::cairo_pdf(OUT_PDF, width = W_MM / 25.4, height = H_MM / 25.4, pointsize = FS, family = FONT, bg = "white")
grid.newpage()
draw_A(c(x = 0, y = 0, w = W_MM, h = H_MM))
invisible(dev.off())
message("Wrote ", OUT_PDF)

# ---- the record of this run -----------------------------------------------------------
writeLines(c(
  "Figure_3A.pdf, written by Script/figures/figure_3A.R",
  paste("date:      ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste("script MD5:", unname(tools::md5sum(file.path(.project_root, "Script", "figures", "figure_3A.R")))),
  "", "Inputs with their MD5 (an asterisk marks a file that is not the one the manuscript panel was made from):",
  sprintf("  %s %s %s", IN_MD5, ifelse(!is.na(INPUTS) & IN_MD5 != INPUTS, "*", " "), names(INPUTS)),
  "", capture.output(sessionInfo())), OUT_RECORD)
message("Wrote ", OUT_RECORD)
