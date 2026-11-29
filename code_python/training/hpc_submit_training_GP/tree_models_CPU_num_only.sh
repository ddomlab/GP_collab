#!/bin/bash

# Submit numerical-only RF, XGBR, and NGB runs for polymer-electrolyte conductivity.

DATE=$(date +%Y%m%d)
paper="Chemistry-Informed Machine Learning for Polymer Electrolyte Discovery"
dataset="cleaned_poly_Electrolyte_conductivity"
target="conductivity"
models=("RF" "XGBR" "NGB")

output_root="/share/ddomlab/sdehgha2/working_space/GP_collab/results/HPC_history/hpc_${DATE}"
output_dir="${output_root}/${paper}"
job_index=0

mkdir -p "$output_dir"

for model in "${models[@]}"; do
    job_index=$((job_index + 1))

    bsub <<EOT
#BSUB -n 6
#BSUB -W 20:00
#BSUB -R span[hosts=1]
#BSUB -R "rusage[mem=32GB]"
#BSUB -J "tree_selected_${DATE}_${job_index}"
#BSUB -o "${output_dir}/${model}_${dataset}_CPU.out"
#BSUB -e "${output_dir}/${model}_${dataset}_CPU.err"

source ~/.bashrc
conda activate /usr/local/usrapps/ddomlab/sdehgha2/env12

python ../train_numerical.py --regressor_type "$model" \
                            --dataset "$dataset" \
                            --paper "$paper" \
                            --target_features "$target"
EOT
done
