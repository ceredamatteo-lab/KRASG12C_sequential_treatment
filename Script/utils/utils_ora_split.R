# Over-representation split by direction, shared by panel G of Figure 2, panel H of Figure 5 and their
# supplementary versions with all gene sets. Tested by Script/tests/test_ora_split.R.

.ORA_WORDS <- c(Ecm = "ECM", P53 = "p53", Cams = "(CAMs)", Abc = "ABC", Tnfa = "TNF\u03b1", Nfkb = "NF-\u03baB", Uv = "UV", Dn = "down",
                Mtorc1 = "mTORC1", Mapk = "MAPK", Kras = "KRAS", Tgf = "TGF", Il2 = "IL2", Il6 = "IL6", Jak = "JAK", Stat3 = "STAT3",
                Stat5 = "STAT5", G2m = "G2M", E2f = "E2F", Myc = "MYC", V1 = "V1", Erbb = "ErbB", Gnrh = "GnRH", Trna = "tRNA",
                Dna = "DNA", P450 = "P450", Signaling = "signalling")
.ORA_PHRASES <- c("Epithelial mesenchymal" = "Epithelial\u2013mesenchymal", "Long term" = "Long-term", "TGF beta" = "TGF-\u03b2",
                  "IL2 STAT5" = "IL2\u2013STAT5", "IL6 JAK STAT3" = "IL6\u2013JAK\u2013STAT3", "Aminoacyl tRNA" = "Aminoacyl-tRNA",
                  "Dorso ventral" = "Dorso-ventral", "leukemia" = "leukaemia", "rhythm mammal" = "rhythm (mammal)",
                  "cardiomyopathy (arvc|hcm)" = "cardiomyopathy")
# the name of an MSigDB gene set as it is printed: sentence case, acronyms restored
gene_set_label <- function(x) {
  w <- strsplit(x, " ", fixed = TRUE)[[1]]
  w <- ifelse(w %in% names(.ORA_WORDS), .ORA_WORDS[w], ifelse(seq_along(w) == 1, w, tolower(w)))
  x <- paste(w, collapse = " ")
  for (p in names(.ORA_PHRASES)) x <- sub(p, .ORA_PHRASES[[p]], x)
  x
}

# ora    tables of run_ORA_*.R bound together, with cell_line; rows with de.status "all", "up" and "down"
# drugs  code in the contrast name -> inhibitor;  lines  cell_line -> model
# top    sets per collection, by the lowest adjusted P of the test on all DEGs; Inf keeps every set drawn
# extra  collection -> a set shown even below the top ones, marked with a dagger
# sets   one row per set, in the order they are drawn from the top;  points  one row per set, population and direction
#        with an adjusted P of at most padj when the DEGs of that direction are tested alone
split_ora <- function(ora, drugs, lines, top, extra, padj = 0.1) {
  d <- ora %>% filter(ontology %in% c("kegg", "hallmarks"), !is.na(p.adjust)) %>%
    mutate(Description = as.character(Description),
           drug = factor(unname(drugs[sub("_vs_NAIVE$", "", sub("^.*__", "", contrast))]), unname(drugs)),
           line = factor(unname(lines[cell_line]), unname(lines)),
           collection = factor(ontology, c("kegg", "hallmarks"), c("KEGG", "Hallmarks")))
  if (anyNA(d$drug)) stop("split_ora: a contrast names an unknown inhibitor")
  drawn <- d %>% filter(de.status %in% c("up", "down"), p.adjust <= padj)
  sets <- d %>% filter(de.status == "all") %>% group_by(collection, ontology, Description) %>%
    summarise(best = min(p.adjust), .groups = "drop") %>% arrange(collection, best) %>%
    group_by(collection) %>% mutate(rank = row_number()) %>% ungroup() %>%
    mutate(extra = rank > top & paste(ontology, Description) %in% paste(names(extra), extra)) %>%
    filter(is.infinite(top) | (best <= padj & (rank <= top | extra))) %>%
    semi_join(drawn, by = c("collection", "Description")) %>%
    mutate(term = paste0(vapply(Description, gene_set_label, ""), ifelse(extra, "\u2020", "")))
  points <- drawn %>% inner_join(select(sets, collection, Description, term), by = c("collection", "Description")) %>%
    transmute(collection, term, line, drug, direction = de.status, x = ifelse(de.status == "up", 1, -1) * richFactor, Count, p.adjust)
  list(sets = select(sets, collection, term, best), points = points)
}

# Two-sided lollipops of split_ora(): rich factor to the right for upregulated and to the left for downregulated genes.
# tick   the value labelled on either side of zero;  size  point size at the smallest and the largest number of DEGs
plot_ora_split <- function(s, tick, size, fs = 7, font = "Helvetica") {
  up <- "#1B7837"; down <- "#762A83"                              # COL_UP and COL_DOWN of the figure scripts
  # rows count from the bottom; KEGG rows start at 101, so that one scale names the rows of both collections
  sets <- s$sets %>% group_by(collection) %>% mutate(row = rev(row_number())) %>% ungroup() %>%
    mutate(row = row + ifelse(collection == "KEGG", 100, 0))
  d <- s$points %>% inner_join(select(sets, collection, term, row), by = c("collection", "term")) %>%
    mutate(y = row + ifelse(as.integer(drug) == 1, 0.25, -0.25))
  grid <- tidyr::expand_grid(sets, line = factor(levels(d$line), levels(d$line)))
  lim <- max(abs(d$x), tick) * 1.1
  ggplot(d) +
    geom_rect(data = grid, aes(xmin = -Inf, xmax = Inf, ymin = row - 0.5, ymax = row + 0.5, alpha = row %% 2 == 1), fill = "grey95") +
    geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.3) +
    geom_segment(aes(x = 0, xend = x, y = y, yend = y), colour = "grey45", linewidth = 0.35) +
    geom_point(aes(x, y, fill = direction, shape = drug, size = Count), colour = "white", stroke = 0.2) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0), guide = "none") +
    scale_fill_manual(values = c(up = up, down = down), guide = "none") +
    scale_shape_manual(values = setNames(c(21, 23), levels(d$drug)), name = NULL,
                       guide = guide_legend(order = 1, override.aes = list(size = 2, fill = "grey25"))) +
    scale_size_continuous(range = size, breaks = c(25, 50, 75), name = "DEGs in the set (n)",
                          guide = guide_legend(order = 2, override.aes = list(shape = 21, fill = "grey25"))) +
    scale_x_continuous(name = "\u2190 Down     Rich factor     Up \u2192", limits = c(-lim, lim), breaks = c(-tick, 0, tick),
                       labels = function(b) as.character(abs(b)), expand = c(0, 0)) +
    scale_y_continuous(breaks = sets$row, labels = sets$term, expand = c(0, 0)) +
    facet_grid(collection ~ line, scales = "free_y", space = "free_y") +
    theme_classic(base_size = fs, base_family = font) +
    theme(text = element_text(size = fs, colour = "black"), axis.text = element_text(size = fs, colour = "black"),
          axis.title.y = element_blank(), axis.line = element_blank(), axis.ticks.y = element_blank(),
          axis.ticks.x = element_line(linewidth = 0.3, colour = "black"), strip.background = element_blank(),
          strip.text = element_text(size = fs, margin = margin(1, 1, 1, 1)), strip.text.y = element_text(angle = 270),
          panel.border = element_rect(fill = NA, colour = "grey35", linewidth = 0.3), panel.spacing = unit(1.4, "mm"),
          legend.position = "bottom", legend.box = "horizontal", legend.location = "plot", legend.justification = "right",
          legend.text = element_text(size = fs, margin = margin(0, 0, 0, 1)), legend.title = element_text(size = fs),
          legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(3, "mm"), legend.spacing.x = unit(3, "mm"),
          legend.box.spacing = unit(1, "mm"), plot.margin = margin(1, 1, 1, 1))
}
