#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ./.env
[[ $# == 0 || ( $# == 1 && "$1" == --dry-run ) ]] || { echo 'Usage: bash submit.sh [--dry-run]'; exit 2; }
[[ -z "${SLURM_JOB_ID:-}" ]] || { echo 'Submit from login node'; exit 2; }
mapfile -t cases < cases.txt
limit="${SF_MAX_CONCURRENT:-4}"
[[ "$limit" =~ ^[1-9][0-9]*$ ]] || exit 2
id="$(date +%Y%m%d-%H%M%S)-$$"
R="runs/$id"
args=(--parsable "--export=ALL,SF_RUN_ID=$id" "--partition=${SF_SLURM_PARTITION:-mit_normal}")
[[ -z "${SF_SLURM_ACCOUNT:-}" ]] || args+=("--account=$SF_SLURM_ACCOUNT")
range="0-$((${#cases[@]}-1))%$limit"
if [[ "${1:-}" == --dry-run ]]; then
 printf 'sbatch '; printf '%q ' "${args[@]}"; printf '%s\n' ' prepare.sh'
 printf '  afterok preparation: sbatch --array=%s worker.sh\n' "$range"
 printf '  afterany array: sbatch aggregate.sh\n'
 printf '  %s workflow case groups\n' "${#cases[@]}"
 printf '  %s\n' "${cases[@]}"
 exit 0
fi
command -v sbatch >/dev/null
mkdir -p "$R/logging"
cp -R cases "$R/cases"
cp -R preflight "$R/preflight"
# Per-run shared converted library. Model is stored only once.
mkdir -p "$R/potentials"
ln -s "$(realpath potentials/mace.model)" "$R/potentials/mace.model"
for d in "$R"/cases/*/*; do ln -s ../../../potentials "$d/potentials"; done
for d in "$R"/preflight/*; do ln -s ../../potentials "$d/potentials"; done
submit(){ local j; j=$(sbatch "${args[@]}" "$@"); j=${j%%;*}; [[ "$j" =~ ^[0-9]+$ ]] || return 2; printf '%s\n' "$j"; }
P=$(submit "--output=$R/logging/preparation-%j.out" prepare.sh)
printf 'preparation\t%s\n' "$P" > "$R/submitted.tsv"
A=$(submit "--dependency=afterok:$P" --kill-on-invalid-dep=yes "--array=$range" "--output=$R/logging/case-%A_%a.out" worker.sh)
printf 'array\t%s\n' "$A" >> "$R/submitted.tsv"
G=$(submit "--dependency=afterany:$A" "--output=$R/logging/aggregate-%j.out" aggregate.sh)
printf 'aggregate\t%s\n' "$G" >> "$R/submitted.tsv"
cat "$R/submitted.tsv"; echo "Results: $R"
