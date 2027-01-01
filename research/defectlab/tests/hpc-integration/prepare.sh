#!/bin/bash
#SBATCH --job-name=sf-mlip-prep
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
source ./.env
[[ -r "$SIMSFORGE_ENV_FILE" ]] || { echo "Missing shared activation: $SIMSFORGE_ENV_FILE"; exit 2; }
source "$SIMSFORGE_ENV_FILE"
R="runs/${SF_RUN_ID:?}"
# Evaluate identical real bulk structure in each engine and convert only once.
(cd "$R/cases/bulk-initial/lammps"; bash preflight.sh)
(cd "$R/cases/bulk-initial/ase"; bash preflight.sh)
printf 'PASS\n' > "$R/preflight.txt"
