#!/bin/bash
#SBATCH --job-name=sf-mlip-pair
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=08:00:00
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
source ./.env
source "$SIMSFORGE_ENV_FILE"
R="runs/${SF_RUN_ID:?}"
[[ -r "$R/preflight.txt" ]]
mapfile -t cases < cases.txt
i="${SLURM_ARRAY_TASK_ID:?}"
[[ "$i" =~ ^[0-9]+$ && "$i" -lt "${#cases[@]}" ]] || exit 2
case_id="${cases[i]}"
rc=0
for d in "$R/cases/$case_id"/*; do
 e=$(basename "$d")

 echo "=== $case_id / $e ==="
 if (cd "$d"; bash preflight.sh && bash run.sh); then code=0; else code=$?; rc=1; fi
 printf '%s\n' "$code" > "$d/.exit.tmp"
 mv "$d/.exit.tmp" "$d/exit.code"
done
exit "$rc"
