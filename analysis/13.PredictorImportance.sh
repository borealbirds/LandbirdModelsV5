#!/bin/bash
#SBATCH --account=def-bayne
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --job-name=NM5_model_products
#SBATCH --mail-user=ecknight@ualberta.ca
#SBATCH --mail-type=ALL

module load StdEnv/2023
module load gcc/12.3
module load r/4.4.0

export BAM_ROOT="${BAM_ROOT:-/scratch/ecknight/NationalModels}"
export BAM_N_WORKERS="${BAM_N_WORKERS:-${SLURM_CPUS_PER_TASK}}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
Rscript --vanilla "${SCRIPT_DIR}/13.PredictorImportance.R"
