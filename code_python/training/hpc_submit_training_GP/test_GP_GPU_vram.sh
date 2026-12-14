#!/bin/bash
set -euo pipefail

DATE=$(date +%Y%m%d)
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
paper="Machine Learning for Polymer Design to Enhance Pervaporation-Based Organic Recovery"
dataset="separation_data_imputed"
target="log (Separation factor)"
output_dir="/share/ddomlab/sdehgha2/working_space/GP_collab/results/HPC_history/hpc_${DATE}/${paper}"
mkdir -p "$output_dir"

models=("GPytorchMAP" "GpyroHMC")
fp_kernel="Matern32"
count_kernel="Matern32"
mixing_method="product"

for model in "${models[@]}"; do
    log_prefix="${output_dir}/${model}_${dataset}_${fp_kernel}_${count_kernel}_${mixing_method}_VRAM.%J"

    bsub <<EOT
#BSUB -n 1
#BSUB -W 1:59
#BSUB -q gpu
#BSUB -gpu "num=1:mode=shared:mps=no"
#BSUB -R "rusage[mem=32GB]"
#BSUB -R "select[a10 || a30 || a100 || l40 || h100]"
#BSUB -J "gp_vram_${DATE}_${model}"
#BSUB -o "${log_prefix}.out"
#BSUB -e "${log_prefix}.err"

source ~/.bashrc
module load cuda/12.1
module load gcc/9.3.0
conda activate /usr/local/usrapps/ddomlab/sdehgha2/env12

GP_COLLAB_VRAM_TEST=1 python -u "${script_dir}/../train_structure_numerical.py" \
    --K_fp "$fp_kernel" \
    --K_count "$count_kernel" \
    --Kernel_mixing_method "$mixing_method" \
    --paper "$paper" \
    --dataset "$dataset" \
    --target_features "$target" \
    --regressor_type "$model"
EOT
done
