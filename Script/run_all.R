#!/usr/bin/env Rscript
# =============================================================================
# run_all.R
# Makes every figure and supplementary table of this repository from input/, in order.
#
#   Rscript Script/run_all.R                  # everything, about eight minutes
#   Rscript Script/run_all.R figures tables   # only the named groups
#
# "figures" reads the four ora_*.rds that "ora" writes. The run stops at the first script that fails.
# =============================================================================
GROUPS <- list(
  ora     = c("ora/run_ORA_H23_CALU.R", "ora/run_ORA_MEM_MEP.R"),
  figures = c("figures/figure_2.R", "figures/figure_3A.R", "figures/figure_5.R",
              "figures/figure_2G_all_gene_sets.R", "figures/figure_5G_all_gene_sets.R", "figures/figure_KRAS_mutations.R"),
  tables  = c("mutations/acquired_variants_tables.R"))
f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (!length(f)) stop("start this script with Rscript")
here <- normalizePath(dirname(f[1]))
sel <- commandArgs(trailingOnly = TRUE); if (!length(sel)) sel <- names(GROUPS)
if (length(bad <- setdiff(sel, names(GROUPS)))) stop("unknown group: ", paste(bad, collapse = ", "), "; the groups are ", paste(names(GROUPS), collapse = ", "))
for (s in unlist(GROUPS[names(GROUPS) %in% sel], use.names = FALSE)) {
  message("\n==== Script/", s); t0 <- Sys.time()
  if (system2(file.path(R.home("bin"), "Rscript"), shQuote(file.path(here, s))) != 0) stop("Script/", s, " failed")
  message(sprintf("==== done in %.0f s", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
