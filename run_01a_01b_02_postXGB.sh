#!/usr/bin/env bash
# Run from 2026_Variance with Bash. Requires Rscript, lme4, ggplot2 and data.table.
# One R process at a time to limit memory while the pruned GWAS runs.
set -euo pipefail

scripts=(
    code_filtered_postXGB/02_Describe_panel_postXGB.R
    code_filtered_postXGB/01a_Repeatability_variance_postXGB.R
    code_filtered_postXGB/01b_Repeatability_mean_postXGB.R
)

command -v Rscript >/dev/null || { echo "Rscript is missing from PATH" >&2; exit 1; }
for file in RData/Preparatory_GLMM_postXGB.RData "${scripts[@]}"; do
    if [[ ! -r "$file" || ! -s "$file" ]]; then
        echo "Missing, empty or unreadable $file. Run from 2026_Variance." >&2
        exit 1
    fi
done

mkdir -p output plots
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export R_DATATABLE_NUM_THREADS=1
failed=()
for script in "${scripts[@]}"; do
    step=$(basename "$script")
    log="output_${step%%_*}_postXGB.txt"
    echo "$(date -Is) Starting $step  ($log)"
    if Rscript "$script" > "$log" 2>&1; then
        echo "$(date -Is) Finished $step"
    else
        rc=$?
        echo "$(date -Is) FAILED $step (exit $rc). See $log" >&2
        failed+=("$step")
    fi
done
if (( ${#failed[@]} )); then
    echo "Failed scripts: ${failed[*]}" >&2
    exit 1
fi
echo "$(date -Is) All three analyses finished successfully."
