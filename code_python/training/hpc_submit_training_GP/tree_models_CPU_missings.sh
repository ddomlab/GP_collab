#!/bin/bash
set -euo pipefail

# Run the missing polymer electrolyte tree-model results locally.

training_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
paper="Chemistry-Informed Machine Learning for Polymer Electrolyte Discovery"
dataset="cleaned_poly_Electrolyte_conductivity"
target="conductivity"
results_dir="${training_dir}/../../results/${paper}/target_${target}"

trained=0
skipped=0

for representation in OHE Mordred LE; do
    for model in RF XGBR NGB; do
        result_prefix="${results_dir}/(${representation}-COUNT)_${model}_hypOFF_Standard_Standard"
        scores="${result_prefix}_scores.json"
        predictions="${result_prefix}_predictions.csv"

        if [[ -s "$scores" && -s "$predictions" ]]; then
            printf 'Skipping %s / %s (results exist)\n' "$representation" "$model"
            skipped=$((skipped + 1))
            continue
        fi

        printf '\nRunning %s / %s / %s\n' "$target" "$representation" "$model"
        python -u "${training_dir}/train_structure_numerical.py" \
            --regressor_type "$model" \
            --representation "$representation" \
            --dataset "$dataset" \
            --paper "$paper" \
            --target_features "$target"

        if [[ ! -s "$scores" || ! -s "$predictions" ]]; then
            printf 'Expected score and prediction files for %s / %s.\n' "$representation" "$model" >&2
            exit 1
        fi
        trained=$((trained + 1))
    done
done

printf 'Trained %d run(s), skipped %d with existing results.\n' "$trained" "$skipped"
