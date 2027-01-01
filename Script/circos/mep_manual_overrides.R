# =============================================================================
# mep_manual_overrides.R
# The two hand-made changes of the circos plot of the +4OHT mouse cells.
#
# The cells are HRas-/-; NRas-/-; KRas lox/lox fibroblasts. The tables do not show the two
# knockouts: both genes have a copy-number call (parental cells: Hras 6 copies, Nras 7) and Nras has no row in the SV table.
#   1. Hras and Nras get no copy-number label.
#   2. Nras is drawn as a deletion. The mark stands for the genotype of the model; it is not a variant call.
# =============================================================================

# Genes whose copy-number label is removed from the outside (CNV) layer, so
# that they are shown only on the SV side.
MEP_STRIP_CNV_LABELS <- c("Hras", "Nras")

# Events drawn from the genotype of the model, with no row in the SV table. Each is drawn as a tick at the start
# coordinate of the gene and labelled on the SV side.
#   symbol       : mouse symbol (as in CNV$mouse_gene_name / SV$SYMBOL)
#   human_symbol : upper-case human orthologue (as in SV$gene_name)
MEP_MANUAL_SV <- list(
  list(symbol = "Nras", human_symbol = "NRAS", SVTYPE = "DEL", ALT = "<DEL>")
)
