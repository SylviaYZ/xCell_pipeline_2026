# Cohorts, cell signatures and follow-up windows used in the manuscript.
# H1N1 DEE3 and H3N2 DEE2 use a shorter follow-up window (4.5 days).

env_or <- function(key, default) {
  x <- Sys.getenv(key, unset = "")
  if (nzchar(x)) path.expand(x) else default
}
EXPR_DIR <- env_or("XCELL_V3_EXPR_DIR", file.path("data", "expression"))
META_DIR <- env_or("XCELL_V3_META_DIR", file.path("data", "metadata"))
OUT_DIR <- env_or("XCELL_V3_OUT_DIR", "output")
SCORE_DIR <- file.path(OUT_DIR, "scores")
REFERENCE_RDS <- env_or("XCELL_V3_REFERENCE_RDS", file.path("reference", "LM22.xCell2Ref.rds"))
REFERENCE_URL <- "https://dviraran.github.io/xCell2refs/references/LM22.xCell2Ref.rds"
REFERENCE_MD5 <- "d6083ff7854caf58906f73004007f7d0"

DATASETS <- c("GSE61754_gene_expr", "GSE90732_gene_expr",
  "GSE73072_H1N1_DEE3_gene_expr", "GSE73072_H1N1_DEE4_gene_expr",
  "GSE73072_H3N2_DEE2_gene_expr", "GSE73072_H3N2_DEE5_gene_expr",
  "GSE73072_HRV_DUKE_gene_expr", "GSE73072_HRV_UVA_gene_expr",
  "GSE73072_RSV_DEE1_gene_expr")
SPECIAL <- c("GSE73072_H1N1_DEE3_gene_expr", "GSE73072_H3N2_DEE2_gene_expr")
VIRUSES <- c("H1N1", "H3N2", "HRV", "RSV")
MAX_DAY <- 16
SPECIAL_MAX_DAY <- 4.5
METHODS <- c("xCell_v1", "xCell2_LM22")
NUMERICAL_FLOOR_XCELL2 <- 1e-12
WORKERS <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
if (!is.finite(WORKERS) || WORKERS < 1L) WORKERS <- 1L
SEED <- 20261104L

# The 28 xCell v1 leukocyte signatures listed in Supplemental Table 1.
XCELL1_CELLS <- c("aDC", "B-cells", "CD4+ memory T-cells", "CD4+ naive T-cells",
  "CD4+ T-cells", "CD4+ Tcm", "CD4+ Tem", "CD8+ naive T-cells",
  "CD8+ T-cells", "CD8+ Tcm", "CD8+ Tem", "cDC",
  "Class-switched memory B-cells", "DC", "iDC", "Memory B-cells",
  "Monocytes", "naive B-cells", "Neutrophils", "NK cells", "NKT",
  "pDC", "Plasma cells", "pro B-cells", "Tgd cells", "Th1 cells", "Th2 cells", "Tregs")
XCELL2_CELLS <- c("Dendritic cells activated", "Dendritic cells resting",
  "NK cells activated", "NK cells resting", "T cells CD4 memory activated",
  "T cells CD4 memory resting")

# S1/S2 are reserved for existing non-xCell supplementary figures in the manuscript.
SUPPLEMENT_START <- 3L
FIGURE_DPI <- 300
FIGURE_FONT <- Sys.getenv("XCELL_V3_FONT", unset = "sans")
