#!/usr/bin/env bash
#SBATCH --job-name=qx_midpoint_ensemble
#SBATCH --account=pn29se
#SBATCH --partition=micro
#SBATCH --time=01:00:00
#SBATCH --nodes=8
#SBATCH --ntasks=64
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=1
#SBATCH --no-requeue
#SBATCH --export=NONE
#SBATCH --output=laplace_static/validation/qx_midpoint_clover/slurm_ensemble_%A_%a.out
#SBATCH --error=laplace_static/validation/qx_midpoint_clover/slurm_ensemble_%A_%a.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from the Masterarbeit root}"
source env/supermuc.sh
module load slurm_setup
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_NUM_THREADS=1 MKL_DYNAMIC=FALSE
python3 -B laplace_static/validation/qx_midpoint_clover/ensemble.py run "$@"
