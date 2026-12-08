# xCell manuscript analysis of whole-blood responses to respiratory viral challenge

This repository contains the xCell v1.1 and xCell2 LM22 code used in the manuscript **Temporal High-Resolution Atlas of Human Blood Leukocyte Composition in Response to Respiratory Virus Inoculation**. The workflow estimates differences in whole-blood leukocyte enrichment between symptomatic infected and asymptomatic uninfected participants and generates Figures 1–7 and Supplementary Figures S3–S5. The analysis covers nine challenge cohorts across H1N1, H3N2, human rhinovirus (HRV), and respiratory syncytial virus (RSV).

## Obtain the manuscript inputs

The source expression data and sample metadata are available from [HR-VILAGE-3K3M on Hugging Face](https://huggingface.co/datasets/xuejun72/HR-VILAGE-3K3M). The dataset's Files tab contains the [bulk expression files](https://huggingface.co/datasets/xuejun72/HR-VILAGE-3K3M/tree/main/bulk_gene_expr) and [study metadata](https://huggingface.co/datasets/xuejun72/HR-VILAGE-3K3M/tree/main/meta).

For an exact manuscript rerun, use the separately provided prepared expression matrices and matching metadata. The public expression tables have samples in rows and genes in columns. The scoring scripts start **after** harmonization and quantile normalization, with genes in rows and samples in columns. The preparation of those inputs takes place upstream of this repository.

From the `xCell_v3` folder, create the input directories:

```bash
mkdir -p data/expression data/metadata
```

Place each prepared expression CSV in `data/expression/` and its corresponding metadata CSV in `data/metadata/`. For example, the first cohort uses `data/expression/GSE61754_gene_expr_clean.csv` and `data/metadata/GSE61754_meta.csv`. Apply the same suffixes to each cohort ID below. The checksums identify the exact expression files used for manuscript scoring.

| Cohort ID | Prepared expression file MD5 |
| --- | --- |
| GSE61754 | `19068ed787fc406a2c28753528b38c8e` |
| GSE90732 | `7b1b6b70ec49a22062ebfd524bbdb68a` |
| GSE73072_H1N1_DEE3 | `312e861f31cb99a07c57f72b376dc069` |
| GSE73072_H1N1_DEE4 | `b4728aef120364aa75dbce8f01680c82` |
| GSE73072_H3N2_DEE2 | `429db84285df6c7c95790d91598be3dc` |
| GSE73072_H3N2_DEE5 | `de5740a32ed6ded79fa10ebcd0d49563` |
| GSE73072_HRV_DUKE | `b547b4306447b4bf4bd5638d3328841e` |
| GSE73072_HRV_UVA | `0888bfd6d56f19d5b6b2ceb5535096ab` |
| GSE73072_RSV_DEE1 | `f57ff06e6defcd36b350ce050b9f4f44` |

In each expression file, the first column holds gene symbols and the remaining column headers are sample accessions. In each metadata file, `geo_accession` matches those headers. The analysis also reads `timepoint` (days, or hours with explicit units), `infection_group`, `symptom_group`, and `pathogen`. A participant identifier (`ID`, `subject_id`, or `participant_id`) allows the script to flag repeat samples within a time interval.

## Run the workflow

The manuscript workflow was developed with R 4.4.0, xCell 1.1.0 and xCell2 1.3.0. Scoring also requires `BiocParallel`. Figure export requires an R build with Cairo PDF support and the packages `ggplot2`, `cowplot`, and `ragg`. The manuscript figure run recorded versions 3.5.2, 1.1.3 and 1.4.0, respectively. For installation instructions, see [xCell](https://github.com/dviraran/xCell) and [xCell2](https://github.com/AlmogAngel/xCell2).

From `xCell_v3`, run these two commands in order:

```bash
Rscript 01_prepare_reference.R
bash 02_run_pipeline.sh all
```

1. **Verify the reference.** Step 01 checks the included `reference/LM22.xCell2Ref.rds` against the manuscript reference MD5 (`d6083ff7854caf58906f73004007f7d0`). If the file is missing, the script retrieves it from the [xCell2 reference repository](https://github.com/dviraran/xCell2refs).
2. **Run the manuscript analysis.** Step 02 calls `02_run_pipeline.R`, which reads `00_config.R` and loads the three modules below. The shell launcher uses the active R installation. To submit the same job through Slurm, run `sbatch 02_run_pipeline.sh all` from the repository root. The supplied job requests four CPUs, 64 GB of memory, and 12 hours.

| Module | Role in the manuscript workflow |
| --- | --- |
| `R/01_scoring.R` | Compute xCell v1 and xCell2 LM22 enrichment scores for each cohort. |
| `R/02_analysis.R` | Match scores to metadata, define clinical groups and time bins, fit study contrasts, and pool estimates. |
| `R/03_figures.R` | Generate the main and supplementary figures, captions, panel map, and source-data tables. |

The R driver can also run individual stages:

| Command | Required inputs | Result |
| --- | --- | --- |
| `Rscript 02_run_pipeline.R scores` | Prepared expression matrices and LM22 reference | Eighteen score matrices under `output/scores/` |
| `Rscript 02_run_pipeline.R analysis` | Saved score matrices and metadata | Study and pooled estimates and manuscript figures |
| `Rscript 02_run_pipeline.R figures` | Pooled results in `output/primary/meta_fixed_by_virus_halfday_celltype.csv` | Regenerated figures and figure source data |

Paths default to this repository. To recalculate scores while keeping a previous run, use an unused output folder, for example `XCELL_V3_OUT_DIR=output_repeat bash 02_run_pipeline.sh all`. Scoring stops if a destination score matrix already exists.

## Analysis settings

Both methods score each cohort's microarray data against their full reference sets. The statistical analysis then selects the 28 xCell v1 leukocyte signatures from Supplementary Table 1 and six xCell2 LM22 states. The outcomes are enrichment scores. xCell v1 uses microarray mode, scaling and spillover correction with `alpha = 0.5`. xCell2 uses the pretrained human microarray LM22 reference, `rawScores = FALSE`, `spillover = TRUE`, `spilloverAlpha = 0.5`, and `minSharedGenes = 0`.

The primary contrast is symptomatic infected minus asymptomatic uninfected. Day 0 forms its own bin. Later samples enter right-closed half-day intervals through day 16, with H1N1 DEE3 and H3N2 DEE2 restricted to day 4.5. Figures place each estimate at the right endpoint of its interval. For example, the point at day 3 summarizes samples taken in (2.5, 3] days. Within each cohort, signature and time bin, the analysis fits a sample-level ordinary least squares contrast. It pools estimable contrasts for the same pathogen, signature and bin by inverse-variance fixed-effect meta-analysis. A single contributing cohort supplies its own estimate. Figures show nominal 95% normal confidence intervals. Tables also report Benjamini–Hochberg adjusted p-values within each scoring method.

## Manuscript figures and results

| Manuscript figure | Panels in display order |
| --- | --- |
| Fig. 1 | DC, pDC, aDC, resting DC |
| Fig. 2 | Monocytes, neutrophils |
| Fig. 3 | NK cells, resting NK cells, activated NK cells |
| Fig. 4 | CD8 T cells, naive CD8 T cells, CD8 Tcm, CD8 Tem |
| Fig. 5 | CD4 T cells, Th1 cells, Th2 cells |
| Fig. 6 | Naive CD4 T cells, resting CD4 memory T cells, activated CD4 memory T cells, CD4 Tcm, CD4 Tem |
| Fig. 7 | B cells, naive B cells, memory B cells, plasma cells |
| S3 Fig. | cDC, iDC |
| S4 Fig. | CD4 memory T cells, Tregs, NKT, gamma-delta T cells |
| S5 Fig. | Class-switched memory B cells |

The 32 plotted signatures comprise 27 xCell v1 signatures and five xCell2 LM22 states. The primary tables additionally include xCell v1 pro B-cells and xCell2 activated dendritic cells. The manuscript uses separate workflows for the batch-effect assessment (S1), NNLS deconvolution (S2), and migration/residency analysis (S6).

Find the per-study and pooled estimates in `output/primary/`. The figure script writes TIFF, PDF, and PNG files under `output/figures/`. Each figure has a matching CSV under `output/figures/source_data/`, for example `Fig1.csv`. The file `figure_panel_map.csv` identifies the method and signature for every panel.
