# environment.R: folders used by the processing scripts (cnv, structural_variants, circos, rna). Set them before a run, in the
# shell or here. The scripts that draw the figures do not read this file.
#   KRAS_DATA_DIR   the project folder, with Script/, Results/, Rdata/ and Tables/
#   KRAS_GIT_DIR    the folder of the lab repositories with the gene lists (Network of Cancer Genes, RAS84, gene categories, GO sets)
DATA_DIR      <- Sys.getenv("KRAS_DATA_DIR")
GIT_LOCAL_DIR <- Sys.getenv("KRAS_GIT_DIR")
if (!nzchar(DATA_DIR) || !nzchar(GIT_LOCAL_DIR)) stop("set KRAS_DATA_DIR and KRAS_GIT_DIR (see Script/utils/environment.R)")
DATA_DIR      <- sub("/*$", "/", DATA_DIR)
GIT_LOCAL_DIR <- sub("/*$", "/", GIT_LOCAL_DIR)
