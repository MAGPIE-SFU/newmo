#!/bin/bash
#SBATCH --job-name=sa_nfds_workflow
#SBATCH --account=def-ccolijn
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=8
#SBATCH --output=sl_logs/sa_nfds_paper-%j.out
#SBATCH --error=sl_logs/sa_nfds_paper-%j.err

module load apptainer

cd "$SLURM_SUBMIT_DIR"

apptainer run --bind $PWD:/repo --pwd /repo projects/sa_nfds_paper/sa_nfds_paper.sif
