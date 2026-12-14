#!/bin/bash

DATE=$(date +%Y%m%d)
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
paper="Beyond molecular structure_ critically assessing machine learning for designing organic photovoltaic materials and devices"
dataset="Beyond molecular structure_seifrid_imputed"
target="calculated PCE (%)"
output_dir="/share/ddomlab/sdehgha2/working_space/GP_collab/results/HPC_history/hpc_${DATE}/${paper}"
mkdir -p "$output_dir"

for model in GPytorchMAP GpyroHMC; do
    log_prefix="${output_dir}/${model}_${dataset}_VRAM.%j"

    sbatch <<EOT
#!/bin/bash
#SBATCH --job-name=gp_vram_${model}
#SBATCH --partition=gpu_partners
#SBATCH --qos=short_gpu
#SBATCH --gres=gpu:a10:1
#SBATCH --ntasks=1
#SBATCH --time=01:59:00
#SBATCH --mem=8G
#SBATCH --output="${log_prefix}.out"
#SBATCH --error="${log_prefix}.err"

source ~/.bashrc
module load cuda/12.1
module load gcc/9.3.0
conda activate /usr/local/usrapps/ddomlab/sdehgha2/env12

GP_COLLAB_VRAM_TEST=1 python "${script_dir}/../train_structure_numerical.py" \
    --K_fp Matern32 \
    --K_count Matern32 \
    --Kernel_mixing_method product \
    --paper "$paper" \
    --dataset "$dataset" \
    --target_features "$target" \
    --regressor_type "$model"
EOT
done
