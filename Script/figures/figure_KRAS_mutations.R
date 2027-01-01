#!/usr/bin/env Rscript
# =============================================================================
# figure_KRAS_mutations.R
#
# Supplementary figure on the mutations of KRAS itself in the sequenced populations: H23 and Calu-1
# (endogenous KRAS) and the mouse cells with 4OHT (human KRAS-G12C transgene, endogenous Kras).
# These calls are not in the variant tables behind Figures 2B and 5B: the transgene is a contig of its own,
# with no gene annotation and no counterpart in the mouse normal, and its calls rest on fewer than ten reads.
#
#   A  coding variants on the KRAS protein, each stem as tall as that variant's allele fraction: the founder
#      G12C and the variants acquired in resistant cells
#   B  reads behind each coding variant (Mutect2 counts), and what each call passes: PASS in Mutect2, PASS in
#      Strelka2, at least MIN_READS reads
#   C  non-coding calls at the endogenous KRAS / Kras locus found in a resistant population and not in the parental
#      one (allele fraction >= 0.05 and depth >= 5 in one caller, population frequency <= 0.01), as variant reads / depth;
#      Calu-1 and mouse: for the H23 samples only the exonic calls are on file
#
# Run, from the project folder (the script takes no argument and has no option):
#       Rscript Script/figures/figure_KRAS_mutations.R     a few seconds
#
# Inputs   the two files listed under INPUTS below; input/kras_variants.provenance.txt says how they were made
# Outputs  Figures/manuscript/Figure_KRAS_mutations.pdf
#          Figures/manuscript/Figure_KRAS_mutations_run_record.txt   the inputs of the run with their MD5, R and package versions
#
# No step is random. A file that differs from the one the figure was made from gives a warning.
# =============================================================================

suppressPackageStartupMessages(library(grid))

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
if (length(commandArgs(trailingOnly = TRUE))) stop("figure_KRAS_mutations.R takes no argument")
OUT_DIR    <- file.path(.project_root, "Figures", "manuscript")
OUT_PDF    <- file.path(OUT_DIR, "Figure_KRAS_mutations.pdf")
OUT_RECORD <- file.path(OUT_DIR, "Figure_KRAS_mutations_run_record.txt")
INPUTS <- c(
  "input/kras_variants_cell_lines.tsv" = "ab0df7a9b83de59fcfe4005a9f55e21b",
  "input/kras_gene_models.tsv"         = "b3da908742a4991c26c914b6b10d2686")

# ---- page, type, colours (those of Figures 2 and 5) ------------------------------------
W_MM <- 183; H_MM <- 128
FONT <- "Helvetica"; FS <- 7; FS_GENE <- 6; FS_LETTER <- 9
COL <- c(Parental = "#8C8C8C", Sotorasib = "#0072B2", Adagrasib = "#D17A00")
COL_MARK <- c(yes = "grey15", no = "grey93")
MIN_READS <- 10                                 # depth asked of the variants of Figures 2B and 5B
DOMAINS <- data.frame(from = c(10, 30, 60, 86, 116), to = c(17, 40, 76, 104, 119),
                      name = c("P-loop", "Switch I", "Switch II", "\u03b13 helix", "NKxD"))
AA <- 189
LINES <- c("H23", "Calu-1", "MEF")
NONCODING <- c("Calu-1", "MEF")                  # the lines with non-coding calls on file (panel C)
LINE_LAB <- c(H23 = "H23", "Calu-1" = "Calu-1", MEF = "Mouse, +4OHT")

# ---- data ------------------------------------------------------------------------------
in_path <- file.path(.project_root, names(INPUTS))
if (any(!file.exists(in_path))) stop("missing input: ", paste(names(INPUTS)[!file.exists(in_path)], collapse = ", "))
IN_MD5 <- unname(tools::md5sum(in_path))
if (any(IN_MD5 != INPUTS))
  warning("not the file the figure was made from, so the page may differ: ", paste(names(INPUTS)[IN_MD5 != INPUTS], collapse = ", "), call. = FALSE, immediate. = TRUE)
V <- read.delim(in_path[1], stringsAsFactors = FALSE, na.strings = "", colClasses = c(ref = "character", alt = "character"))
G <- read.delim(in_path[2], stringsAsFactors = FALSE)
stopifnot(all(V$cell_line %in% LINES), all(V$population %in% names(COL)))
V$codon <- as.integer(gsub("[^0-9]", "", V$protein))
COD <- V[V$region == "coding", ]; NON <- V[V$region != "coding", ]
NON$af <- pmax(NON$mutect2_alt / NON$mutect2_depth, NON$strelka_alt / NON$strelka_depth, na.rm = TRUE)   # variant reads / depth, so that a multiallelic site is not inflated
stopifnot(!anyNA(NON$af), NON$af <= 1)
NON$pass <- NON$mutect2_filter %in% "PASS" & NON$strelka_filter %in% "PASS"
stopifnot(all(NON$cell_line %in% NONCODING))
for (k in LINES) message(sprintf("%-6s coding: %s%s", k, paste(unique(paste0(COD$protein[COD$cell_line == k], ifelse(COD$acquired[COD$cell_line == k] == 1, " acquired", " founder"))), collapse = ", "),
  if (!k %in% NONCODING) " | non-coding calls not on file" else ""))
for (k in NONCODING) message(sprintf("%-6s coding: %s | non-coding acquired calls: %d (sotorasib %d, adagrasib %d), PASS in both callers %d", k,
  paste(unique(paste0(COD$protein[COD$cell_line == k], ifelse(COD$acquired[COD$cell_line == k] == 1, " acquired", " founder"))), collapse = ", "),
  nrow(unique(NON[NON$cell_line == k, c("pos", "ref", "alt")])), sum(NON$cell_line == k & NON$population == "Sotorasib"),
  sum(NON$cell_line == k & NON$population == "Adagrasib"), sum(NON$cell_line == k & NON$pass)))

# ---- drawing helpers: millimetres from the panel's top-left corner ------------------------
mm <- function(x) unit(x, "mm")
gp <- function(fs = FS, col = "black", face = "plain") gpar(fontsize = fs, fontfamily = FONT, col = col, fontface = face)
.ox <- 0; .oy <- 0
X <- function(x) mm(.ox + x); Y <- function(y) mm(H_MM - .oy - y)
tx <- function(l, x, y, hjust = 0, fs = FS, col = "black", face = "plain", rot = 0) grid.text(l, X(x), Y(y), hjust = hjust, vjust = 0.5, rot = rot, gp = gp(fs, col, face))
bx <- function(x, y, w, h, fill = NA, col = NA, lwd = 0.5) grid.rect(X(x), Y(y), mm(w), mm(h), just = c("left", "top"), gp = gpar(fill = fill, col = col, lwd = lwd))
ln <- function(x0, y0, x1, y1, col = "black", lwd = 0.6, lty = 1) grid.segments(X(x0), Y(y0), X(x1), Y(y1), gp = gpar(col = col, lwd = lwd, lty = lty, lineend = "butt"))
pt <- function(x, y, r, fill, col, lwd = 0.8) grid.circle(X(x), Y(y), mm(r), gp = gpar(fill = fill, col = col, lwd = lwd))
tw <- function(l, fs = FS) convertWidth(grobWidth(textGrob(l, gp = gp(fs))), "mm", valueOnly = TRUE)
panel <- function(x, y, letter, title) { .ox <<- x; .oy <<- y; tx(letter, 0, 1.6, fs = FS_LETTER, face = "bold"); tx(title, 4.5, 1.8) }

# ---- A: coding variants on the protein, each stem as tall as its allele fraction ------------
draw_A <- function() {
  panel(0, 0, "A", "Coding variants in KRAS; stem height = allele fraction")
  stopifnot(4.5 + tw("Coding variants in KRAS; stem height = allele fraction") + 3 <= W_MM - sum(vapply(names(COL), tw, 0)) - 3 * 2.9 - 2 * 2.6)   # it must clear the key
  x0 <- 40; w <- 141; px <- function(a) x0 + (a - 0.5) / AA * w
  hmax <- 9                                       # the height of a stem at an allele fraction of 1
  for (i in seq_len(nrow(DOMAINS))) tx(DOMAINS$name[i], (px(DOMAINS$from[i]) + px(DOMAINS$to[i])) / 2, 6.6, hjust = 0.5, fs = FS_GENE)
  y <- 24; h <- 2.6; step <- 16
  for (k in LINES) {
    tx(LINE_LAB[[k]], 0, y); tx(if (k == "MEF") "KRAS-G12C transgene" else "endogenous KRAS", 0, y + 3, fs = FS_GENE, col = "grey35")
    bx(px(0.5), y - h / 2, w, h, fill = "grey93")
    for (i in seq_len(nrow(DOMAINS))) bx(px(DOMAINS$from[i] - 0.5), y - h / 2, (DOMAINS$to[i] - DOMAINS$from[i] + 1) / AA * w, h, fill = "grey72")
    yb <- y - h / 2                                 # the foot of every stem: the top of the protein bar
    ln(x0 - 3, yb, x0 - 3, yb - hmax, lwd = 0.4)    # the allele-fraction axis of this row
    for (a in c(0, 0.5, 1)) { ln(x0 - 3.8, yb - a * hmax, x0 - 3, yb - a * hmax, lwd = 0.4)
      tx(a, x0 - 4.4, yb - a * hmax, hjust = 1, fs = FS_GENE) }
    d <- COD[COD$cell_line == k, ]
    acq <- unique(d[d$acquired == 1, c("protein", "codon", "population", "mutect2_alt", "mutect2_depth")])
    fnd <- d[d$acquired == 0 & d$population == "Parental", ]
    m <- if (nrow(fnd))                             # the founder, as the parental cells measure it
      data.frame(protein = fnd$protein[1], codon = fnd$codon[1], af = fnd$mutect2_alt[1] / fnd$mutect2_depth[1],
                 col = unname(COL[["Parental"]]), called = TRUE)
    else                                            # in the mouse cells G12C is part of the construct: no allele fraction of its own
      data.frame(protein = "G12C", codon = 12L, af = 1, col = unname(COL[["Parental"]]), called = FALSE)
    if (nrow(acq)) m <- rbind(m, data.frame(protein = acq$protein, codon = acq$codon,
      af = acq$mutect2_alt / acq$mutect2_depth, col = unname(COL[acq$population]), called = TRUE))
    stopifnot(!is.na(m$af), m$af >= 0, m$af <= 1)
    m <- m[order(m$codon), ]
    for (i in seq_len(nrow(m))) {
      cx <- px(m$codon[i]); ct <- yb - m$af[i] * hmax
      ln(cx, yb, cx, ct + 0.9, col = m$col[i], lwd = 1, lty = if (m$called[i]) 1 else 2)
      if (m$called[i]) pt(cx, ct, 1, m$col[i], m$col[i]) else pt(cx, ct, 1, "white", m$col[i], lwd = 1)
      tx(if (m$called[i]) sprintf("%s (%.2f)", m$protein[i], m$af[i]) else paste(m$protein[i], "(construct)"), cx + 1.8, ct)
    }
    if (!nrow(acq)) tx("no acquired coding variant called", px(125), yb - 0.75 * hmax, hjust = 0.5, fs = FS_GENE, col = "grey35")
    y <- y + step
  }
  y <- y - step + h / 2
  for (a in c(1, 50, 100, 150, 189)) { ln(px(a), y, px(a), y + 0.8, lwd = 0.5); tx(a, px(a), y + 2.5, hjust = 0.5, fs = FS_GENE) }
  tx("codon", px(125), y + 2.5, hjust = 0.5, fs = FS_GENE)
}

# ---- B: reads and filters --------------------------------------------------------------------
draw_B <- function() {
  panel(0, 62, "B", "Reads supporting each coding variant")
  g <- list(c("H23", "G12C"), c("Calu-1", "G12C"), c("MEF", "K117N"), c("MEF", "H95R"))
  xb <- 34; wb <- 24; xr <- xb + wb + 1.6; xf <- 77; cw <- 4; rh <- 3.2; y <- 14
  tx("variant / all", xr, 11.2, fs = FS_GENE)
  tx(c("Mutect2 PASS", "Strelka2 PASS", sprintf("\u2265%d reads", MIN_READS)), xf + (1:3 - 0.5) * cw, 12.6, rot = 60, fs = FS_GENE)
  ytop <- y
  for (it in g) {
    d <- COD[COD$cell_line == it[1] & COD$protein == it[2], ]
    tx(it[2], 0, y + 1.6, face = "bold"); tx(LINE_LAB[[it[1]]], 0, y + 1.6 + 3.1, fs = FS_GENE)
    for (p in names(COL)) {
      r <- d[d$population == p, ]
      tx(p, xb - 1, y + rh / 2, hjust = 1, fs = FS_GENE)
      if (nrow(r)) n <- c(r$mutect2_alt, r$mutect2_ref)
      else if (p == "Parental") n <- c(d$normal_alt[1], d$normal_ref[1]) else n <- NULL
      if (is.null(n)) { tx("no variant called", xb + 0.8, y + rh / 2, fs = FS_GENE, col = "grey35") } else {
        bx(xb, y + 0.3, wb, rh - 0.6, fill = "grey93"); if (n[1] > 0) bx(xb, y + 0.3, wb * n[1] / sum(n), rh - 0.6, fill = COL[[p]])
        tx(sprintf("%d / %d", n[1], sum(n)), xr, y + rh / 2, fs = FS_GENE)
      }
      if (nrow(r)) { ok <- c(r$mutect2_filter %in% "PASS", r$strelka_filter %in% "PASS", sum(n) >= MIN_READS)
        for (j in 1:3) bx(xf + (j - 1) * cw, y, cw, rh, fill = COL_MARK[[if (ok[j]) "yes" else "no"]], col = "white", lwd = 0.6) }
      y <- y + rh
    }
    y <- y + 1.8
  }
  y <- y - 1.2
  for (a in c(0, 0.5, 1)) { ln(xb + a * wb, y, xb + a * wb, y + 0.8, lwd = 0.5); tx(a, xb + a * wb, y + 2.4, hjust = 0.5, fs = FS_GENE) }
  tx("Allele fraction", xb + wb / 2, y + 5.2, hjust = 0.5)
}

# ---- C: non-coding calls at the endogenous locus -------------------------------------------------
draw_C <- function() {
  panel(96, 62, "C", "Non-coding calls absent from parental cells, endogenous locus")
  x0 <- 23; w <- 61; hp <- 17; y <- 7.5; nl <- length(NONCODING)
  for (k in NONCODING) {
    e <- G[G$species == (if (k == "MEF") "mouse" else "human"), ]; d <- NON[NON$cell_line == k, ]
    lim <- range(c(e$start, e$end, d$pos)); pad <- diff(lim) * 0.02; lim <- lim + c(-pad, pad)
    px <- function(p) x0 + (lim[2] - p) / diff(lim) * w                                          # both genes lie on the minus strand: 5' on the left
    tx(if (k == "MEF") "Mouse" else k, 0, y + 3); tx(if (k == "MEF") "Kras" else "KRAS", 0, y + 6, fs = FS_GENE, face = "italic", col = "grey35"); if (k == "MEF") tx("+4OHT", 0, y + 9, fs = FS_GENE, col = "grey35")
    py <- function(a) y + (1 - a) * hp
    for (a in c(0, 0.5, 1)) { ln(x0, py(a), x0 + w, py(a), col = "grey91", lwd = 0.5); tx(a, x0 - 1, py(a), hjust = 1, fs = FS_GENE) }
    d <- d[order(d$pass, d$pos), ]
    for (i in seq_len(nrow(d))) pt(px(d$pos[i]), py(d$af[i]), 0.65, if (d$pass[i]) COL[[d$population[i]]] else "white", COL[[d$population[i]]])
    yg <- y + hp + 2.4; ln(px(max(e$end)), yg, px(min(e$start)), yg, lwd = 0.6)
    for (i in seq_len(nrow(e))) { cds <- e$part[i] == "CDS"; hh <- if (cds) 2 else 1.1
      bx(px(e$end[i]), yg - hh / 2, max(px(e$start[i]) - px(e$end[i]), 0.25), hh, fill = if (cds) "grey15" else "grey60") }
    tx("5\u2032", px(max(e$end)) - 0.6, yg, hjust = 1, fs = FS_GENE); tx("3\u2032", px(min(e$start)) + 0.6, yg, fs = FS_GENE)
    y <- y + hp + 6.6
  }
  tx("Allele fraction", 15.5, 7.5 + (nl * hp + (nl - 1) * 6.6) / 2, hjust = 0.5, rot = 90, fs = FS_GENE)
  x <- x0; yk <- y - 0.4
  pt(x + 0.7, yk, 0.65, "grey35", "grey35"); tx("PASS in both callers", x + 2, yk, fs = FS_GENE); x <- x + 2 + tw("PASS in both callers", FS_GENE) + 4
  pt(x + 0.7, yk, 0.65, "white", "grey35"); tx("not PASS in both", x + 2, yk, fs = FS_GENE)
}
key <- function() {
  .ox <<- 0; .oy <<- 0; x <- W_MM - sum(vapply(names(COL), tw, 0)) - 3 * 2.9 - 2 * 2.6
  for (p in names(COL)) { bx(x, 0.75, 2.1, 2.1, fill = COL[[p]]); tx(p, x + 2.9, 1.8); x <- x + 2.9 + tw(p) + 2.6 }
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
grDevices::cairo_pdf(OUT_PDF, width = W_MM / 25.4, height = H_MM / 25.4, pointsize = FS, family = FONT, bg = "white")
grid.newpage(); draw_A(); draw_B(); draw_C(); key()
invisible(dev.off())
message("Wrote ", OUT_PDF)

writeLines(c("Figure_KRAS_mutations.pdf, written by Script/figures/figure_KRAS_mutations.R",
  paste("date:      ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste("script MD5:", unname(tools::md5sum(file.path(.project_root, "Script", "figures", "figure_KRAS_mutations.R")))),
  "", "Inputs with their MD5 (an asterisk marks a file that is not the one the figure was made from):",
  sprintf("  %s %s %s", IN_MD5, ifelse(IN_MD5 != INPUTS, "*", " "), names(INPUTS)), "", capture.output(sessionInfo())), OUT_RECORD)
message("Wrote ", OUT_RECORD)
