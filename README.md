# KRAS-G12C sequential treatment

Code and input tables for Figure 2, Figure 3A, Figure 5 and the related supplementary figures and tables of Vietti et al., on
resistance to the KRAS-G12C(OFF) inhibitors sotorasib (AMG510) and adagrasib (MRTX849).

Cells: the human lung adenocarcinoma lines H23 and Calu-1, and KRas-lox KRAS-G12C mouse embryonic fibroblasts without and with
4-hydroxytamoxifen (−4OHT, endogenous KRas present; +4OHT, endogenous KRas removed). Each has a parental, a sotorasib-resistant
and an adagrasib-resistant population.

## Run

R 4.4 or later, on a system with cairo (on macOS, XQuartz).

```r
install.packages(c("dplyr", "tidyr", "tibble", "stringr", "purrr", "forcats", "stringi", "ggplot2", "ggalluvial",
                   "circlize", "msigdbr", "data.table", "writexl", "BiocManager"))
BiocManager::install(c("ComplexHeatmap", "clusterProfiler", "DOSE"))
```

```bash
Rscript Script/run_all.R      # everything, about eight minutes
```

Each script also runs on its own from the project folder, takes no argument and has no option. A run writes over the `ora_*.rds`
tables, the figures, the run records and the supplementary tables of the repository. With other package versions the `ora_*.rds`
files can differ in their bytes, and the figure scripts then warn that an input is not the file the figure was made from.

| Script | Output |
|---|---|
| `Script/ora/run_ORA_H23_CALU.R` | `ora_H23.rds`, `ora_CALU.rds`: over-representation tables, human cells |
| `Script/ora/run_ORA_MEM_MEP.R` | `ora_MEM.rds`, `ora_MEP.rds`: the same, mouse cells |
| `Script/figures/figure_2.R` | `Figures/manuscript/Figure_2.pdf` |
| `Script/figures/figure_3A.R` | `Figures/manuscript/Figure_3A.pdf` |
| `Script/figures/figure_5.R` | `Figures/manuscript/Figure_5.pdf` |
| `Script/figures/figure_2G_all_gene_sets.R` | `Figures/manuscript/Figure_2G_all_gene_sets.pdf`, `.csv`: panel 2G with every enriched gene set |
| `Script/figures/figure_5G_all_gene_sets.R` | `Figures/manuscript/Figure_5G_all_gene_sets.pdf`, `.csv`: panel 5H with every enriched gene set |
| `Script/figures/figure_KRAS_mutations.R` | `Figures/manuscript/Figure_KRAS_mutations.pdf`: mutations of KRAS itself |
| `Script/mutations/acquired_variants_tables.R` | `Tables/Supplementary_Table_acquired_variants_H23_Calu-1.xlsx`, `Tables/Supplementary_Table_acquired_variants_mouse.xlsx` |

Panels 2G and 5H and their supplementary versions are drawn by `Script/utils/utils_ora_split.R`.

The figure scripts read the `ora_*.rds` tables, so the two ORA scripts come first; the tables are also in the repository. The
other panels of Figure 3 are bench data.

## Inputs

| File in `input/` | Content |
|---|---|
| `h23_cnv_snv_sv.rds`, `calu_cnv_snv_sv.rds`, `mep_cnv_snv_sv.rds` | gene-level copy number (`$CNV`) and structural variants (`$SV`), from alignments downsampled to the depth of the normal; `$SNV` is not used (see below) |
| `acquired_variants.tsv` | acquired variants of high or moderate impact |
| `kras_variants_cell_lines.tsv`, `kras_gene_models.tsv` | calls at KRAS and in the KRAS-G12C transgene; exons of KRAS and Kras |
| `H23_CALU_counts.rds`, `MEM_MEP_counts.rds` | featureCounts read counts |
| `H23_CALU_deg.rds`, `MEM_MEP_deg.rds` | DESeq2 results of each resistant population against parental cells |
| `go_list__20260214.rds`, `go_list_mouse.rds` | gene sets of the over-representation analysis |
| `mapk_erk_signature_East_NatCom_2022.rds` | genes of the MAPK and ERK cascades |

The files `*.provenance.txt` say how a table was made. In the file names, MEM and MEP are the mouse cells −4OHT and +4OHT. In
the sample names of the counts tables the second digit of the last code is the population: 0 parental, 1 sotorasib, 2 adagrasib.

## Reproducibility

No step is random. Each figure script holds the MD5 of its inputs, warns when a file differs, and writes a record of the run
(inputs, R and package versions) beside the figure. Two runs with the same versions give the same page; the PDF files differ in
their creation date.

The published files were made with R 4.4.2 on macOS and dplyr 1.2.1, tidyr 1.3.2, tibble 3.3.1, stringr 1.6.0, purrr 1.2.2,
forcats 1.0.1, stringi 1.8.9, ggplot2 4.0.3, ggalluvial 0.12.6, circlize 0.4.18, ComplexHeatmap 2.22.0, clusterProfiler 4.14.6,
DOSE 4.0.1, msigdbr 26.1.0, data.table 1.18.2.1 and writexl 2.0.0. Text is set in Helvetica; on a system without it another
font is used and text moves.

## Raw data

NCBI Sequence Read Archive. H23: PRJNA1459620 (WGS), PRJNA1459493 (RNA-seq). Calu-1: PRJNA1460373 (WGS), PRJNA1459383 (RNA-seq).
KRas-lox KRAS-G12C cells: PRJNA1459619 (WGS), PRJNA1459625 (RNA-seq).

## Licence

MIT, see `LICENSE`.
