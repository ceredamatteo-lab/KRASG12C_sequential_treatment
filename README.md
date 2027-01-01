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
                   "circlize", "msigdbr", "data.table", "writexl", "testthat", "BiocManager"))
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

Panels 2G and 5H and their supplementary versions are drawn by `Script/utils/utils_ora_split.R`. Its tests run with
`Rscript -e 'testthat::test_file("Script/tests/test_ora_split.R")'`.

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

## Rules

- **Differentially expressed gene (DEG):** adjusted P < 0.01 and |log2 fold change| > 0.5.
- **Copy number:** gain, more than two copies; loss, fewer than two.
- **Over-representation:** `clusterProfiler::enricher`, KEGG and Hallmark gene sets, adjusted P ≤ 0.1. The test runs on all DEGs of
  a comparison, on the upregulated ones and on the downregulated ones. The background is all genes annotated in the collection.
- **Panels 2G and 5H:** the test on all DEGs chooses the gene sets (the ten KEGG and the ten Hallmark sets with the lowest
  adjusted P in any population) and sets their order. The symbols show the two separate tests, upregulated to the right and
  downregulated to the left, where the adjusted P is ≤ 0.1. The supplementary versions show every gene set that is enriched in
  at least one separate test.
- **Acquired variant:** all of the following hold.
  1. Mutect2 and Strelka2, each against the normal sample and at full depth, both call it PASS in the resistant cells, with
     allele fraction ≥ 0.05 and depth ≥ 10 in each caller. The depth is the one that Mutect2 reports, and for Strelka2 the
     reference and variant reads together. Alleles are split, trimmed and left-aligned on the reference genome before they are
     compared. Assembled chromosomes only.
  2. Ensembl VEP 116 gives one consequence per variant (`--pick`, the most severe first and, among equals, the canonical
     transcript). It lies in a protein-coding transcript and has high or moderate impact. Missense variants are included.
  3. Neither caller reports the allele with two or more reads in the parental cells, whatever the filter of that call.
  4. Mouse only: no dbSNP id.

  Two kinds of variant escape the rule. Adjacent substitutions are one record in Mutect2 and separate ones in Strelka2, and do not
  match. A variant whose most severe consequence falls on a transcript of another type (for example nonsense-mediated decay) is left
  out, also when a protein-coding transcript of the gene is changed. Among the human calls no protein-changing variant is lost in this way. Among the mouse calls five are, all
  missense (Or2y1f, Or2ak5, Or8w1, Fam83d and Ndufv2).

| | H23 | Calu-1 | mouse, +4OHT |
|---|---|---|---|
| high impact (panels 2B and 5B) | 4 | 7 | 31 |
| moderate impact (supplementary tables) | 17 | 28 | 256 |

- **Mouse copy number:** genes go by their human orthologue. Mouse genes without one are not in panels 5D to 5F, and mouse genes
  that share one are counted once.
- **Hand-made marks:** in the circos plot of Figure 5A, Nras is drawn as deleted and Hras and Nras have no copy-number label.
  This stands for the genotype of the model (HRas-/-; NRas-/-) and is not a call (`Script/circos/mep_manual_overrides.R`).

## How the inputs were made

`Script/mutations/acquired_variants_build.R` makes `acquired_variants.tsv` from the Mutect2 and Strelka2 VCF files. It needs
bcftools and Ensembl VEP 116 with its cache. The VCF files are not in the repository because of their size (3.2 GB).

These scripts are a record of the processing on our cluster. They read the folders set in `Script/utils/environment.R` and gene
lists of other repositories of the lab, and do not run from this repository alone:

- `Script/cnv/cnv__01_segment2gene_levels.R`, `cnv__02_signatures.R`: gene-level copy number from the Sequenza segments. For the
  adagrasib-resistant mouse cells the segments are those of an alternative Sequenza solution (folder `altsol2`), for the other
  eight samples those of the first solution
- `Script/structural_variants/`: structural variants. The `SV__01` scripts read three functions (`parse_manta_info`,
  `add_kegg_info`, `add_hallmarks_info`) from a file that is not here. `SV__02_signatures.R` reads the tables that `SV__01` writes
  before its own filters and applies PASS, high impact and protein coding
- `Script/circos/WGS_collecting_model_CNV_SNV_SV.R`: collection into the `*_cnv_snv_sv.rds` files
- `Script/rna/KRASi_models_DESeq.R`, `KRASi_mouse_model_DESeq.R`: differential expression, protein-coding genes only, in human cells
  with more than five counts in at least nine samples. One model per species, with line (or 4OHT), treatment and their interaction.
  Fitted again on the counts tables of `input/` with DESeq2 1.46.0, these models give the DEGs of the `*_deg.rds` tables, with no
  gene that differs
- `Script/utils/config_signatures.R`, `utils_RNA.R`: gene lists and helpers of the scripts above

These steps have no script here:

- alignment, duplicate marking, base recalibration, Mutect2, Strelka2, Manta and TIDDIT (nf-core/sarek 3.5.1)
- downsampling to the depth of the normal, removal of the ENCODE blacklist, SVDB merge, VEP 115 on the structural variants
- VarScan2, bcftools merge and Sequenza
- STAR and featureCounts
- the tables `kras_variants_cell_lines.tsv`, `kras_gene_models.tsv`, `go_list__20260214.rds` and
  `mapk_erk_signature_East_NatCom_2022.rds`. The last one holds the Gene Ontology sets GO:0000165 (MAPK cascade) and GO:0070371
  (ERK1 and ERK2 cascade)

The `$SNV` tables inside the `*_cnv_snv_sv.rds` files come from an earlier selection, on alignments downsampled to the depth of
the normal and without missense variants. No script here reads them.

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
