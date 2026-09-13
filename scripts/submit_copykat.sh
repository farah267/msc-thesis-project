#!/bin/bash
#SBATCH --job-name=copykat
#SBATCH --array=1-12
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --account=<your BlueBEAR project code>
#SBATCH --output=logs/copykat_%A_%a.out
#SBATCH --error=logs/copykat_%A_%a.err

module purge
module load R/<your usual R module version>

GROUPS=(HCC01 HCC02 HCC03 HCC04 HCC05 HCC06 HCC07 HCC08 HCC09 HCC10 GSE156625 GSE166635)
GROUP_ID=${GROUPS[$SLURM_ARRAY_TASK_ID-1]}

mkdir -p logs
Rscript 05b-copykat-run.R "$GROUP_ID"
