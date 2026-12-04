#!/bin/bash
#SBATCH --job-name=sa_nfds
#SBATCH --account=def-ccolijn
#SBATCH --time=12:00:00
#SBATCH --mem=20G
#SBATCH --cpus-per-task=12
#SBATCH --output=sl_logs/sa_nfds-%j.out
#SBATCH --error=sl_logs/sa_nfds-%j.err

module load apptainer

cd "$SLURM_SUBMIT_DIR"

apptainer run --bind $PWD:/repo --pwd /repo projects/sa_nfds_paper/sa_nfds_paper.sif
