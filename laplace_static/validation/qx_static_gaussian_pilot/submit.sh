#!/usr/bin/env bash
#SBATCH --job-name=qx_gauss650
#SBATCH --account=pn29se
#SBATCH --partition=micro
#SBATCH --time=01:00:00
#SBATCH --nodes=8
#SBATCH --ntasks=64
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=1
#SBATCH --no-requeue
#SBATCH --export=NONE
#SBATCH --output=laplace_static/validation/qx_static_gaussian_pilot/slurm_%j.out
#SBATCH --error=laplace_static/validation/qx_static_gaussian_pilot/slurm_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from the Masterarbeit root}"
source env/supermuc.sh
module load slurm_setup
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_NUM_THREADS=1 MKL_DYNAMIC=FALSE
python3 laplace_static/validation/qx_static_gaussian_pilot/pilot.py run
