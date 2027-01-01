#!/bin/bash
#SBATCH --job-name=sf-mlip-summary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
source ./.env
source "$SIMSFORGE_ENV_FILE"
python3 aggregate.py "runs/${SF_RUN_ID:?}"
