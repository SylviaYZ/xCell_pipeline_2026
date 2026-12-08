#!/usr/bin/env bash
# Run the xCell analysis locally with bash or submit it to Slurm with sbatch.
# From the project folder, run: sbatch 02_run_pipeline.sh all

#SBATCH --job-name=xCell_v3
#SBATCH --output=xCell_v3.%j.out
#SBATCH --error=xCell_v3.%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=12:00:00
#SBATCH --mem=64G

set -euo pipefail
# sbatch copies the script into a spool directory. Use the submission directory,
# or explicitly supply XCELL_V3_WORKFLOW_DIR when submitting from elsewhere.
if [[ -n "${SLURM_JOB_ID:-}" && -n "${SLURM_SUBMIT_DIR:-}" ]]; then
  workflow_dir="${XCELL_V3_WORKFLOW_DIR:-$SLURM_SUBMIT_DIR}"
else
  workflow_dir="${XCELL_V3_WORKFLOW_DIR:-$(dirname -- "${BASH_SOURCE[0]}")}"
fi
stage="${1:-all}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
exec Rscript "${workflow_dir}/02_run_pipeline.R" "${stage}"
