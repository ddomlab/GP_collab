#!/bin/bash
set -euo pipefail

# Submit the missing polymer-electrolyte tree-model runs to the LSF cluster.

DATE=$(date +%Y%m%d)
paper="Chemistry-Informed Machine Learning for Polymer Electrolyte Discovery"
dataset="cleaned_poly_Electrolyte_conductivity"
target="conductivity"
models=("RF" "XGBR" "NGB")
representations=("OHE" "Mordred" "LE")

output_root="/share/ddomlab/sdehgha2/working_space/GP_collab/results/HPC_history/hpc_${DATE}"
output_dir="${output_root}/${paper}"
dataset_tag=${dataset// /_}
job_index=0

mkdir -p "$output_dir"

for representation in "${representations[@]}"; do
    for model in "${models[@]}"; do
        job_index=$((job_index + 1))

        bsub <<EOT
#BSUB -n 6
#BSUB -W 20:00
#BSUB -R span[hosts=1]
#BSUB -R "rusage[mem=32GB]"
#BSUB -J "tree_missing_${DATE}_${job_index}"
#BSUB -o "${output_dir}/${model}_${representation}_${dataset_tag}_CPU.out"
#BSUB -e "${output_dir}/${model}_${representation}_${dataset_tag}_CPU.err"

source ~/.bashrc
conda activate /usr/local/usrapps/ddomlab/sdehgha2/env12

python ../train_structure_numerical.py --regressor_type "$model" \
                                      --representation "$representation" \
                                      --dataset "$dataset" \
                                      --paper "$paper" \
                                      --target_features "$target"
EOT
    done
done

echo "Submitted ${job_index} missing tree-model jobs."
