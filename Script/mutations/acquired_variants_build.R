#!/usr/bin/env Rscript
# =============================================================================
# acquired_variants_build.R
#
# Builds input/acquired_variants.tsv: the variants of high or moderate predicted impact that are called in
# sotorasib- or adagrasib-resistant cells and not in the parental cells of the same line. Panel B of Figures 2 and 5
# and their supplementary figures read that table.
#
# Calls: Mutect2 and Strelka2 against the normal sample, on the alignments at full depth (no downsampling),
#   input/mutations/mutect2/<sample>_vs_<normal>.mutect2.filtered.vcf.gz
#   input/mutations/strelka/<sample>_vs_<normal>.strelka.somatic_{snvs,indels}.vcf.gz
# Rule, for a variant in a resistant population:
#   1. called by both callers with FILTER = PASS, and in each caller allele fraction >= AF_MIN and depth >= DP_MIN
#   2. Ensembl VEP (one consequence per variant, --pick, the most severe first and, among equals, the canonical transcript):
#      protein-coding transcript, impact HIGH or MODERATE, missense included
#   3. absent from the parental cells: neither caller reports the same allele there, whatever its FILTER, with
#      PAR_ALT or more reads
#   4. mouse only: no dbSNP id. The normal does not hold every polymorphism of the strains of the cells, so an inherited one can pass 1 to 3
# Gene sets, by the human gene or orthologue: MAPK/ERK signature, RAS family and RAS84, MPAS, Network of Cancer Genes.
# The variants that rule 4 leaves out go to acquired_variants_excluded.tsv in the work folder.
#
# Run, from the project folder, with bcftools on the path and a VEP installation with its cache (release 116):
#       Rscript Script/mutations/acquired_variants_build.R <VEP folder> <VEP cache folder> <work folder>
# The figure scripts do not need this step: input/acquired_variants.tsv is in the project.
# =============================================================================
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE); if (length(a) != 3) stop("three arguments: VEP folder, VEP cache folder, work folder")
VEP_DIR <- a[1]; CACHE <- a[2]; WORK <- a[3]; dir.create(WORK, recursive = TRUE, showWarnings = FALSE)
ROOT <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]); normalizePath(file.path(dirname(f), "..", "..")) })
IN <- Sys.getenv("PANRAS_CALLS", file.path(ROOT, "input", "mutations"))
AF_MIN <- 0.05; DP_MIN <- 10; PAR_ALT <- 2
LINES <- list(
  H23      = list(species = "human", normal = "mgpf-af001-10-050-000", samples = c(Parental = "caks-h2301-50-050-000", Sotorasib = "caks-h2301-50-050-010", Adagrasib = "caks-h2301-50-050-020")),
  "Calu-1" = list(species = "human", normal = "mgpf-ib001-10-050-000", samples = c(Parental = "caks-cal01-51-050-000", Sotorasib = "caks-cal01-51-050-010", Adagrasib = "caks-cal01-51-050-020")),
  MEF      = list(species = "mouse", normal = "mef_BL6Nx129s1",        samples = c(Parental = "caks-mep01-53-050-000", Sotorasib = "caks-mep01-53-050-010", Adagrasib = "caks-mep01-53-050-020")))
sh  <- function(x) { rc <- system(paste("bash -c", shQuote(paste("set -o pipefail;", x)))); if (rc != 0) stop("command failed: ", substr(x, 1, 300)) }
vcf <- function(kind, s, n) file.path(IN, if (kind == "mutect2") "mutect2" else "strelka", sprintf("%s_vs_%s.%s.vcf.gz", s, n, c(mutect2 = "mutect2.filtered", snv = "strelka.somatic_snvs", indel = "strelka.somatic_indels")[[kind]]))
# reads of one caller, one row per allele. Multiallelic records are split and every allele is trimmed and left-aligned on the reference
# genome (bcftools norm), so that one allele has one name in both callers and in all populations. Assembled chromosomes only: calls on
# unplaced contigs and on the KRAS-G12C transgene are not read here.
chromosomes <- function(species) c(seq_len(if (species == "human") 22 else 19), "X", "Y")
genome <- function(species) file.path(CACHE, "fasta", if (species == "human") "Homo_sapiens.GRCh38.dna.toplevel.fa.gz" else "Mus_musculus.GRCm39.dna.toplevel.fa.gz")
read_calls <- function(kind, s, n, tag, species, pass = FALSE) {
  f <- vcf(kind, s, n); if (!file.exists(f)) stop("missing ", f)
  out <- file.path(WORK, paste(tag, kind, if (pass) "pass" else "any", "txt", sep = "."))
  tum <- if (kind == "mutect2") grep(s, system(paste("bcftools query -l", shQuote(f)), intern = TRUE), value = TRUE, fixed = TRUE) else "TUMOR"
  stopifnot(length(tum) == 1)
  fmt <- c(mutect2 = "[%AD]\\t[%AF]\\t[%DP]", snv = "[%AU]\\t[%CU]\\t[%GU]\\t[%TU]", indel = "[%TAR]\\t[%TIR]")[[kind]]
  chr <- chromosomes(species); map <- file.path(WORK, paste0(species, ".chromosomes.txt")); writeLines(paste0("chr", chr, "\t", chr), map)   # the genome file names them without "chr"
  sh(sprintf("bcftools view %s -t %s -s %s %s | bcftools annotate --rename-chrs %s | bcftools norm -f %s -m-any 2> %s | bcftools query -f 'chr%%CHROM\\t%%POS\\t%%REF\\t%%ALT\\t%%FILTER\\t%s\\n' > %s",
             if (pass) "-f PASS" else "", paste0("chr", chr, collapse = ","), shQuote(tum), shQuote(f), shQuote(map), shQuote(genome(species)), shQuote(sub("txt$", "norm.log", out)), fmt, shQuote(out)))
  if (!file.size(out)) return(data.table(id = character(), filter = character(), ref_n = numeric(), alt_n = numeric(), af = numeric(), dp = numeric()))
  d <- fread(out, header = FALSE, sep = "\t", colClasses = "character", na.strings = NULL)
  first <- function(x) as.numeric(sub(",.*$", "", x))
  if (kind == "mutect2") { setnames(d, c("chr","pos","ref","alt","filter","ad","af","dp"))
    d[, `:=`(ref_n = first(ad), alt_n = as.numeric(sub("^[^,]*,", "", ad)), af = as.numeric(af), dp = as.numeric(dp))]
  } else if (kind == "snv") { setnames(d, c("chr","pos","ref","alt","filter","A","C","G","T"))
    m <- cbind(A = first(d$A), C = first(d$C), G = first(d$G), T = first(d$T)); ok <- d$ref %in% colnames(m) & d$alt %in% colnames(m); d <- d[ok]; m <- m[ok, , drop = FALSE]
    d[, `:=`(ref_n = m[cbind(seq_len(.N), match(ref, colnames(m)))], alt_n = m[cbind(seq_len(.N), match(alt, colnames(m)))])]; d[, dp := ref_n + alt_n][, af := alt_n / dp]
  } else { setnames(d, c("chr","pos","ref","alt","filter","tar","tir")); d[, `:=`(ref_n = first(tar), alt_n = first(tir))]; d[, dp := ref_n + alt_n][, af := alt_n / dp] }
  d[, id := paste(chr, pos, ref, alt, sep = "_")]; unique(d[order(-alt_n), .(id, filter, ref_n, alt_n, af, dp)], by = "id")   # an allele in two records: the one with more reads
}
res <- list()
for (L in names(LINES)) { x <- LINES[[L]]; message("== ", L)
  good <- rbindlist(lapply(c("Sotorasib", "Adagrasib"), function(p) {
    s <- x$samples[[p]]; tag <- paste(L, p, sep = ".")
    m <- read_calls("mutect2", s, x$normal, tag, x$species, pass = TRUE)[af >= AF_MIN & dp >= DP_MIN]
    t <- rbind(read_calls("snv", s, x$normal, tag, x$species, pass = TRUE), read_calls("indel", s, x$normal, tag, x$species, pass = TRUE))[af >= AF_MIN & dp >= DP_MIN]
    g <- merge(m, t[, .(id, strelka_alt = alt_n, strelka_depth = dp, strelka_af = af)], by = "id")
    message(sprintf("  %s: Mutect2 %d, Strelka2 %d, both %d", p, nrow(m), nrow(t), nrow(g)))
    g[, .(id, population = p, mutect2_alt = alt_n, mutect2_depth = dp, mutect2_af = af, strelka_alt, strelka_depth, strelka_af)] }))
  # reads of the same alleles in the parental cells, whatever the FILTER
  s <- x$samples[["Parental"]]; tag <- paste0(L, ".Parental")
  pm <- read_calls("mutect2", s, x$normal, tag, x$species); ps <- rbind(read_calls("snv", s, x$normal, tag, x$species), read_calls("indel", s, x$normal, tag, x$species))
  good <- merge(good, pm[, .(id, par_mutect2_filter = filter, par_mutect2_alt = alt_n, par_mutect2_depth = dp)], by = "id", all.x = TRUE)
  good <- merge(good, ps[, .(id, par_strelka_filter = filter, par_strelka_alt = alt_n, par_strelka_depth = dp)], by = "id", all.x = TRUE)
  good[, `:=`(line = L, species = x$species)]
  good[, acquired := as.integer(pmax(fcoalesce(par_mutect2_alt, 0), fcoalesce(par_strelka_alt, 0)) < PAR_ALT)]
  message(sprintf("  variants in a resistant population %d; without the allele in the parental cells %d", uniqueN(good$id), uniqueN(good[acquired == 1]$id)))
  res[[L]] <- good
}
res <- rbindlist(res)
# ---- VEP -------------------------------------------------------------------------------------------------------------
res <- res[acquired == 1]; ann <- list()
for (sp in unique(res$species)) {
  k <- unique(res[species == sp]$id); p <- tstrsplit(k, "_", fixed = TRUE); v <- data.table(sub("^chr", "", p[[1]]), as.integer(p[[2]]), k, p[[3]], p[[4]], ".", ".", ".")[order(V1, V2)]
  f <- file.path(WORK, paste0(sp, ".vcf")); writeLines(c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"), f); fwrite(v, f, sep = "\t", append = TRUE, col.names = FALSE)
  h <- sp == "human"; fa <- genome(sp); o <- file.path(WORK, paste0(sp, ".vep.tsv"))
  message(sprintf("== VEP %s: %d variants", sp, nrow(v)))
  Sys.setenv(PERL5LIB = paste(VEP_DIR, file.path(VEP_DIR, "modules"), sep = ":"))
  sh(paste("perl", shQuote(file.path(VEP_DIR, "vep")), "--offline --cache --dir_cache", shQuote(CACHE), "--cache_version 116 --format vcf --tab --no_stats --force_overwrite --fork 6",
    "--pick --pick_order rank,canonical,appris,tsl,biotype,ccds,length --hgvs --symbol --canonical --biotype --numbers --protein --check_existing --variant_class",
    if (h) "--species homo_sapiens --assembly GRCh38 --max_af" else "--species mus_musculus --assembly GRCm39", "--fasta", shQuote(fa),
    "--fields Uploaded_variation,SYMBOL,Gene,BIOTYPE,Consequence,IMPACT,Protein_position,Amino_acids,Codons,HGVSc,HGVSp,Existing_variation,CANONICAL,VARIANT_CLASS,MAX_AF -i", shQuote(f), "-o", shQuote(o)))
  d <- fread(cmd = paste("grep -v '^##'", shQuote(o)), sep = "\t", header = TRUE, quote = "", colClasses = "character"); setnames(d, 1, "id"); if (!"MAX_AF" %in% names(d)) d[, MAX_AF := "-"]
  ann[[sp]] <- d[BIOTYPE == "protein_coding" & IMPACT %in% c("HIGH", "MODERATE")][, species := sp]
}
out <- merge(res, rbindlist(ann, use.names = TRUE), by = c("species", "id"))
out[, acquired := NULL]; for (cc in names(out)) if (is.character(out[[cc]])) set(out, which(out[[cc]] == "-"), cc, NA_character_)
out[, excluded := fifelse(species == "mouse" & grepl("(^|,)rs[0-9]", Existing_variation), "dbSNP id", NA_character_)]
# ---- gene sets, by human gene name ---------------------------------------------------------------------------------------
ind <- function(f) file.path(ROOT, "input", f); source(file.path(ROOT, "Script", "utils", "utils_signatures.R"))
cnv <- rbindlist(lapply(c("h23", "calu", "mep"), function(k) { x <- as.data.frame(readRDS(ind(paste0(k, "_cnv_snv_sv.rds")))$CNV)
  data.table(human = as.character(x$gene_name), mouse = if ("mouse_gene_name" %in% names(x)) as.character(x$mouse_gene_name) else NA_character_, ncg = as.character(x$isNCG_cg), r84 = as.character(x$isRAS84)) }))
m2h <- unique(cnv[!is.na(mouse) & !is.na(human), .(mouse, human)]); m2h <- m2h[order(mouse, toupper(mouse) != human, human)][!duplicated(mouse)]   # the orthologue spelled like the mouse gene, else the first by name
out[, human_gene := fifelse(species == "human", SYMBOL, fcoalesce(m2h$human[match(SYMBOL, m2h$mouse)], toupper(SYMBOL)))]
flag <- function(set) as.integer(out$human_gene %in% set)
out[, `:=`(mapk_erk = flag(as.character(readRDS(ind("mapk_erk_signature_East_NatCom_2022.rds"))$gene_symbol)), ras = flag(c("KRAS", "HRAS", "NRAS", "MRAS", cnv[r84 == "RAS84"]$human)),
           mpas = flag(MPAS_GENES), ncg = flag(cnv[ncg == "NCG_cg"]$human))]
# ---- label: "<gene> p.<ref><position><alt>", else the consequence (s.a., s.d.: splice acceptor, donor; fs: frameshift; del, ins: in frame)
out[, label := { aa <- tstrsplit(Amino_acids, "/", fixed = TRUE); pos <- sub("[^0-9].*$", "", Protein_position); one <- !is.na(aa[[2]]) & nchar(aa[[1]]) == 1 & nchar(aa[[2]]) == 1
  w <- fcase(grepl("splice_acceptor", Consequence), "s.a.", grepl("splice_donor_variant", Consequence), "s.d.", grepl("frameshift", Consequence), "fs", grepl("start_lost", Consequence), "start lost",
             grepl("stop_lost", Consequence), "stop lost", one, paste0("p.", aa[[1]], pos, aa[[2]]), grepl("stop_gained", Consequence), "stop gained", grepl("inframe_deletion", Consequence), "del",
             grepl("inframe_insertion", Consequence), "ins", default = gsub("_", " ", sub(",.*$", "", Consequence)))
  paste(SYMBOL, w) }]
setcolorder(out, c("line", "population", "id", "SYMBOL", "label", "Consequence", "IMPACT")); setorder(out, line, id, population)
fwrite(out[!is.na(excluded)], file.path(WORK, "acquired_variants_excluded.tsv"), sep = "\t", na = "", quote = FALSE)
print(out[!is.na(excluded), .(variants = uniqueN(id)), by = .(line, excluded, IMPACT)]); out <- out[is.na(excluded)][, excluded := NULL]
fwrite(out, file.path(WORK, "acquired_variants.tsv"), sep = "\t", na = "", quote = FALSE)
print(out[, .(variants = uniqueN(id), mapk_erk = uniqueN(id[mapk_erk == 1]), ras = uniqueN(id[ras == 1]), mpas = uniqueN(id[mpas == 1]), ncg = uniqueN(id[ncg == 1])), by = .(line, IMPACT)][order(line, IMPACT)])
message("Wrote ", file.path(WORK, "acquired_variants.tsv"))
