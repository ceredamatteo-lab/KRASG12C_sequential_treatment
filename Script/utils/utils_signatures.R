# =============================================================================
# utils_signatures.R
# Small gene signatures shared by several scripts, and the heatmap annotation
# that marks them. Sourced by the scripts that mark these genes.
# =============================================================================

# MPAS, the MAPK Pathway Activity Score: ten transcriptional targets of the
# MAPK pathway (Wagle et al., npj Precision Oncology 2018, 2:7,
# doi:10.1038/s41698-018-0051-4).
MPAS_GENES       <- c("CCND1", "DUSP4", "DUSP6", "EPHA2", "EPHA4",
                      "ETV4", "ETV5", "PHLDA1", "SPRY2", "SPRY4")
# Mouse symbols of the same ten genes.
MPAS_GENES_MOUSE <- c("Ccnd1", "Dusp4", "Dusp6", "Epha2", "Epha4",
                      "Etv4", "Etv5", "Phlda1", "Spry2", "Spry4")

MPAS_STRIP_MM <- 2.5   # width of the strip, as for the "in both" strip

# Row annotation marking the MPAS genes among the rows of a heatmap: a strip
# named "MPAS", coloured for an MPAS gene and grey otherwise.
# Returns NULL when none of `row_syms` is an MPAS gene, so that the strip is
# added only when there is something to show.
# Its legend entry is titled "MPAS genes" (MPAS / other);
# `show_legend = FALSE` drops it.
mpas_row_annotation <- function(row_syms, mpas_genes = MPAS_GENES,
                                show_legend = TRUE) {
  in_mpas <- row_syms %in% mpas_genes
  if (!any(in_mpas)) return(NULL)
  ComplexHeatmap::rowAnnotation(
    MPAS = factor(ifelse(in_mpas, "MPAS", "other"), levels = c("MPAS", "other")),
    col = list(MPAS = c(MPAS = "#AA4499", other = "grey88")),
    annotation_legend_param = list(
      MPAS = list(title     = "MPAS genes",
                  title_gp  = grid::gpar(fontsize = 8),
                  labels_gp = grid::gpar(fontsize = 8))),
    annotation_name_gp   = grid::gpar(fontsize = 7),
    annotation_name_rot  = 90,
    annotation_name_side = "top",
    simple_anno_size     = grid::unit(MPAS_STRIP_MM, "mm"),
    show_legend          = show_legend
  )
}

# Offset for the label of the top annotation bar ("treatment"), so that it
# ends left of `n_strips` left annotation strips instead of running over the
# names written above them.
left_strips_name_offset <- function(n_strips, strip_mm = MPAS_STRIP_MM)
  grid::unit(1 + n_strips * (strip_mm + 0.8), "mm")

# Height that the MPAS legend entry adds to a legend column, in inches
# (title, two keys and the gap to the next legend).
MPAS_LEGEND_IN <- 0.65

# TRUE when a heatmap built by the summary scripts carries the MPAS strip.
has_mpas_strip <- function(hm) {
  la <- hm@left_annotation
  !is.null(la) && "MPAS" %in% names(la@anno_list)
}

# Extra page height, in inches, for a summary panel whose heatmaps carry the
# MPAS strip, so that the longer legend column still fits. The heatmap row
# takes `row_share` of the panel height, hence the division. 0 when no
# heatmap of the panel has the strip.
mpas_panel_extra_in <- function(heatmaps, row_share = 3 / 4) {
  has <- any(vapply(heatmaps,
                    function(h) !is.null(h) && has_mpas_strip(h), logical(1)))
  if (has) MPAS_LEGEND_IN / row_share else 0
}
