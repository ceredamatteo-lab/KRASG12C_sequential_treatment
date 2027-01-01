# Over-representation split by direction (Script/utils/utils_ora_split.R)
#   Rscript -e 'testthat::test_file("Script/tests/test_ora_split.R")'      from the project root
library(testthat)
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
source(file.path("..", "utils", "utils_ora_split.R"))

row <- function(ontology, set, drug, status, p, rf = 0.2, n = 20L, line = "H23")
  data.frame(ontology = ontology, Description = set, contrast = paste0("x__", drug, "_vs_NAIVE"), de.status = status,
             p.adjust = p, richFactor = rf, Count = n, cell_line = line)
ORA <- rbind(
  row("hallmarks", "Hypoxia",   "AMG510", "all", 0.001),  row("hallmarks", "Hypoxia",   "AMG510", "up",   0.01, 0.30, 30L),
  row("hallmarks", "Hypoxia",   "AMG510", "down", 0.5),
  row("hallmarks", "Apoptosis", "MRTX",   "all", 0.01),   row("hallmarks", "Apoptosis", "MRTX",   "down", 1e-9, 0.40, 40L),
  row("hallmarks", "Myogenesis", "MRTX",  "all", 0.02),   row("hallmarks", "Myogenesis", "MRTX",  "up",   0.3),
  row("hallmarks", "E2f Targets", "MRTX", "all", 0.5),    row("hallmarks", "E2f Targets", "MRTX", "up",   0.05),
  row("kegg", "Ribosome", "AMG510", "all", 1e-5),         row("kegg", "Ribosome", "AMG510", "down", 1e-6, 0.60, 50L, "CALU"),
  row("kegg", "Mapk Signaling Pathway", "AMG510", "all", 0.09), row("kegg", "Mapk Signaling Pathway", "AMG510", "up", 0.08),
  row("kegg", "Dna Replication", "MRTX", "all", 0.02),    row("kegg", "Dna Replication", "MRTX", "up", 0.03),
  row("go_bp", "Ignored", "MRTX", "all", 1e-9),           row("go_bp", "Ignored", "MRTX", "up", 1e-9))
run <- function(top) split_ora(ORA, drugs = c(AMG510 = "Sotorasib", MRTX = "Adagrasib"), lines = c(H23 = "H23", CALU = "Calu-1"),
                               top = top, extra = c(kegg = "Mapk Signaling Pathway"))
rows <- function(s, k) as.character(s$sets$term[s$sets$collection == k])

test_that("sets follow the pooled test, not the stronger directional one", {
  expect_equal(rows(run(10), "Hallmarks"), c("Hypoxia", "Apoptosis"))
})
test_that("a set that passes in neither direction gets no row", {
  expect_true("Hypoxia" %in% run(10)$sets$term)
  expect_false("Myogenesis" %in% run(10)$sets$term)
})
test_that("the top panel leaves out a set that fails the pooled test, the full panel keeps it, last", {
  expect_equal(rows(run(10), "Hallmarks"), c("Hypoxia", "Apoptosis"))
  expect_equal(rows(run(Inf), "Hallmarks"), c("Hypoxia", "Apoptosis", "E2F targets"))
})
test_that("the extra pathway is added with a dagger below the top sets", {
  expect_equal(rows(run(1), "KEGG"), c("Ribosome", "MAPK signalling pathway\u2020"))
})
test_that("the extra pathway carries no dagger when it is among the top sets", {
  expect_equal(rows(run(3), "KEGG"), c("Ribosome", "DNA replication", "MAPK signalling pathway"))
})
test_that("upregulated genes lie right of zero and downregulated genes left, at the rich factor", {
  p <- run(10)$points
  expect_equal(p$x[p$term == "Hypoxia"], 0.30)
  expect_equal(p$x[p$term == "Apoptosis"], -0.40)
})
test_that("only a direction that passes the threshold is drawn", {
  p <- run(10)$points
  expect_equal(as.character(p$direction[p$term == "Hypoxia"]), "up")
})
test_that("each point names its inhibitor, model and number of DEGs", {
  p <- run(10)$points; p <- p[p$term == "Ribosome", ]
  expect_equal(c(as.character(p$drug), as.character(p$line), p$Count), c("Sotorasib", "Calu-1", "50"))
})
test_that("a contrast with an unknown inhibitor stops the script", {
  bad <- ORA; bad$contrast[1] <- "x__XYZ_vs_NAIVE"
  expect_error(split_ora(bad, c(AMG510 = "Sotorasib", MRTX = "Adagrasib"), c(H23 = "H23", CALU = "Calu-1"), 10, character(0)), "inhibitor")
})
test_that("gene-set names are written in the house style", {
  got <- vapply(c("Tnfa Signaling Via Nfkb", "Uv Response Dn", "Tgf Beta Signaling Pathway", "Il2 Stat5 Signaling", "Long Term Potentiation",
                  "Aminoacyl Trna Biosynthesis", "Epithelial Mesenchymal Transition", "Il6 Jak Stat3 Signaling",
                  "Drug Metabolism Cytochrome P450", "Circadian Rhythm Mammal", "Chronic Myeloid Leukemia",
                  "Hypertrophic Cardiomyopathy Hcm"), gene_set_label, "", USE.NAMES = FALSE)
  expect_equal(got, c("TNF\u03b1 signalling via NF-\u03baB", "UV response down", "TGF-\u03b2 signalling pathway", "IL2\u2013STAT5 signalling",
                      "Long-term potentiation", "Aminoacyl-tRNA biosynthesis", "Epithelial\u2013mesenchymal transition", "IL6\u2013JAK\u2013STAT3 signalling",
                      "Drug metabolism cytochrome P450", "Circadian rhythm (mammal)", "Chronic myeloid leukaemia", "Hypertrophic cardiomyopathy"))
})

built <- function() ggplot_build(plot_ora_split(run(10), tick = 0.5, size = c(1.5, 2.2)))
layer_of <- function(b, geom) { i <- which(vapply(b$plot$layers, function(l) inherits(l$geom, geom), NA)); if (length(i)) b$data[[i[1]]] else NULL }
test_that("the x axis has three labels, with zero in the middle of every panel", {
  b <- built(); px <- b$layout$panel_params
  expect_gt(length(px), 1)
  for (q in px) {
    expect_equal(q$x$get_labels(), c("0.5", "0", "0.5"))
    expect_equal(sum(q$x.range), 0)
  }
})
test_that("all segments look the same, whatever the direction or inhibitor", {
  g <- layer_of(built(), "GeomSegment")
  expect_equal(nrow(g), 5L)
  expect_equal(nrow(unique(g[, c("colour", "linewidth")])), 1L)
})
test_that("points keep a readable minimum size and grow with the number of DEGs", {
  g <- layer_of(built(), "GeomPoint")
  expect_equal(range(g$size), c(1.5, 2.2))
  expect_equal(abs(g$x[which.max(g$size)]), 0.60)         # Ribosome, 50 DEGs
})
test_that("colour tells the direction and shape the inhibitor", {
  g <- layer_of(built(), "GeomPoint")
  expect_equal(unique(g$fill[g$x > 0]), "#1B7837")
  expect_equal(unique(g$fill[g$x < 0]), "#762A83")
  expect_equal(g$shape[abs(g$x) == 0.30], 21)             # Hypoxia, sotorasib
  expect_equal(g$shape[abs(g$x) == 0.40], 23)             # Apoptosis, adagrasib
})
test_that("rows run from the top in the order of the sets", {
  p <- run(10)
  b <- ggplot_build(plot_ora_split(p, tick = 0.5, size = c(1.5, 2.2)))
  lab <- unlist(lapply(b$layout$panel_params, function(q) q$y$get_labels()[order(-q$y$breaks)]))
  expect_equal(unique(lab), c("Ribosome", "DNA replication", "MAPK signalling pathway", "Hypoxia", "Apoptosis"))
})
test_that("a name present in both collections is drawn on the row of its own collection", {
  twice <- rbind(ORA, row("kegg", "Apoptosis", "AMG510", "all", 1e-8), row("kegg", "Apoptosis", "AMG510", "up", 0.01, 0.10))
  s <- split_ora(twice, c(AMG510 = "Sotorasib", MRTX = "Adagrasib"), c(H23 = "H23", CALU = "Calu-1"), 10, character(0))
  b <- ggplot_build(plot_ora_split(s, tick = 0.5, size = c(1.5, 2.2)))
  g <- layer_of(b, "GeomPoint"); panel <- b$layout$layout
  at <- function(x) { i <- which(abs(g$x - x) < 1e-9); q <- b$layout$panel_params[[as.integer(g$PANEL[i])]]$y
                      c(as.character(panel$collection[as.integer(g$PANEL[i])]), q$get_labels()[which.min(abs(q$breaks - g$y[i]))]) }
  expect_equal(at(0.10), c("KEGG", "Apoptosis"))
  expect_equal(at(-0.40), c("Hallmarks", "Apoptosis"))
})
