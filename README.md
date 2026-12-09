# Blood immune cell dynamics after respiratory viral challenge

How do circulating immune cell signatures change after exposure to a respiratory virus, and which responses are shared across viruses? We analyzed serial whole-blood gene expression from nine human challenge cohorts covering influenza A(H1N1), influenza A(H3N2), human rhinovirus (HRV), and respiratory syncytial virus (RSV). By aligning blood samples to the time of inoculation, we could compare when innate and adaptive immune cell signatures differed between participants who developed symptomatic infection and those who remained asymptomatic and uninfected.

This repository contains the analysis code for **Temporal High-Resolution Atlas of Human Blood Leukocyte Composition in Response to Respiratory Virus Inoculation**. The main workflow generates Figures 1–7 and Supplementary Figures S3–S5. A separate script recreates Supplementary Figure S1.

## Data

The source data are available from [HR-VILAGE-3K3M](https://huggingface.co/datasets/xuejun72/HR-VILAGE-3K3M). The [bulk expression files](https://huggingface.co/datasets/xuejun72/HR-VILAGE-3K3M/tree/main/bulk_gene_expr) and [study metadata](https://huggingface.co/datasets/xuejun72/HR-VILAGE-3K3M/tree/main/meta) are organized by study.

To reproduce the manuscript analysis, use the separately provided harmonized, quantile-normalized expression matrices and matching metadata. The public expression tables have one sample per row. The prepared matrices used here have gene symbols in the first column and sample accessions as the remaining column headers.

From the repository root, create the input directories.

```bash
mkdir -p data/expression data/metadata
```

Each cohort needs two files. For example, GSE61754 uses `data/expression/GSE61754_gene_expr_clean.csv` and `data/metadata/GSE61754_meta.csv`. The nine cohorts are listed in `00_config.R`. For each `DATASETS` entry, append `_clean.csv` for the expression filename and replace `_gene_expr` with `_meta.csv` for the metadata filename.

Metadata must include `geo_accession` (matching the expression column headers), `timepoint`, `infection_group`, `symptom_group`, and `pathogen`. The main analysis accepts time in days or explicitly labeled hours. The standalone PCA script for S1 expects numeric days. A participant identifier (`ID`, `subject_id`, or `participant_id`) allows the main analysis to flag repeated samples within a time interval.

## Run the workflow

From the repository root, check the reference and run the analysis.

```bash
Rscript 01_prepare_reference.R
bash 02_run_pipeline.sh all
```

The first command checks the bundled LM22 reference and downloads it if missing. The second runs `02_run_pipeline.R` using the settings in `00_config.R`. To run the same analysis through Slurm, use `sbatch 02_run_pipeline.sh all` from the repository root with R loaded. The job requests four CPUs, 64 GB of memory, and 12 hours.

| Module | Purpose |
| --- | --- |
| `R/01_scoring.R` | Estimate immune cell enrichment in each blood sample. |
| `R/02_analysis.R` | Compare clinical groups within each cohort and time interval, then pool estimates by virus. |
| `R/03_figures.R` | Plot the group differences over time and export the estimates underlying each figure. |

To run a single stage, use one of the following commands.

| Command | Required inputs | Output |
| --- | --- | --- |
| `Rscript 02_run_pipeline.R scores` | Prepared expression matrices and LM22 reference | Eighteen score matrices in `output/scores/` |
| `Rscript 02_run_pipeline.R analysis` | Saved score matrices and metadata | Cohort and pooled estimates, figures, and figure source data |
| `Rscript 02_run_pipeline.R figures` | Pooled estimates in `output/primary/meta_fixed_by_virus_halfday_celltype.csv` | Regenerated figures and figure source data |

To recreate Supplementary Figure S1, run `Rscript 03_supp_figure_1.R` from the repository root, or submit `sbatch 03_supp_figure_1.R` with R loaded. The script runs principal component analysis separately for H1N1 DEE3 and H3N2 DEE2, colors samples by clinical group and collection time, and saves `S1_Fig.tif` and `S1_Fig.png` in `output/figures/`.

Scoring stops if a destination score matrix already exists. To keep an earlier run, choose a new output directory, for example `XCELL_V3_OUT_DIR=output_repeat bash 02_run_pipeline.sh all`.

## Methods

For each cohort, we estimated enrichment for 28 leukocyte signatures using [xCell v1.1.0](https://github.com/dviraran/xCell) and six resting or activated cell states using [xCell2 v1.3.0](https://github.com/AlmogAngel/xCell2) with the pretrained human microarray LM22 reference. The workflow used R 4.4.0 and requires `BiocParallel` for scoring. Figure export used `ggplot2` 3.5.2, `cowplot` 1.1.3, and `ragg` 1.4.0. PDF export requires Cairo support in R. The scoring settings are in [R/01_scoring.R](R/01_scoring.R).

For each signature, we compared enrichment between symptomatic infected and asymptomatic uninfected participants. A positive estimate indicates higher enrichment in the symptomatic infected group. We analyzed day 0 separately and grouped subsequent samples into half-day intervals through day 16. Follow-up for H1N1 DEE3 and H3N2 DEE2 was restricted to day 4.5. Each point is plotted at the end of its interval. For example, the point at day 3 represents samples collected after day 2.5 through day 3.

Within each cohort and interval, we estimated the group difference by ordinary least squares. When multiple cohorts contributed to the same virus, signature, and interval, we combined their estimates by inverse-variance fixed-effect meta-analysis. When one cohort contributed, we reported its estimate directly. Figures show nominal 95% normal confidence intervals. Tables also report Benjamini–Hochberg adjusted p-values within each scoring method.
