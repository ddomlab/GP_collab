#!/bin/bash
set -euo pipefail

DATE=$(date +%Y%m%d)
model="GpyroHMC"
submit_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
output_root="/share/ddomlab/sdehgha2/working_space/GP_collab/results/HPC_history/hpc_${DATE}"
job_index=0

# Hazel requires a specific model per job. Use a snapshot of the GPU partition
# and count each submission against it as we assign jobs.
gpu_types=()
declare -A gpu_capacity gpu_used
if [[ -z ${GPU_TYPE:-} ]] && gpu_status=$(si --gpus -p gpu --qos gpu); then
    while read -r partition gpu _qos_limit _qos_used available _allocated total; do
        [[ ${partition%\*} == gpu && $available =~ ^[0-9]+$ && $total =~ ^[0-9]+$ ]] || continue
        ((total > 0)) || continue
        gpu=${gpu,,}
        case "$gpu" in
            a10|a30|a100|l40|l40s|h100|h200) ;;
            *) continue ;;
        esac
        gpu_types+=("$gpu")
        gpu_capacity[$gpu]=$total
        gpu_used[$gpu]=$((total - available))
    done <<< "$gpu_status"
fi

if [[ -z ${GPU_TYPE:-} ]] && ((${#gpu_types[@]} == 0)); then
    echo "Could not read Hazel GPU availability. Using A100 for all jobs." >&2
    GPU_TYPE=a100
fi

k_fps=("TanimotoRBF" "TanimotoMatern32" "TanimotoMatern52" "Tanimoto")
k_counts=("Matern52")
k_mixing_methods=("sum" "product" "(count:+)x(fp:x)" "(count:x)+(fp:x)")

submit_job() {
    local paper="$1"
    local dataset="$2"
    local target_feature="$3"
    local fp_kernel="$4"
    local count_kernel="$5"
    local mixing_method="$6"
    local output_dir="${output_root}/${paper}"
    local dataset_tag=${dataset// /_}
    local target_tag=${target_feature// /_}
    target_tag=${target_tag//\//_}
    local log_prefix="${output_dir}/${model}_${dataset_tag}_${target_tag}_${fp_kernel}_${count_kernel}_${mixing_method}_GPU"
    log_prefix=${log_prefix//%/%%}

    local training_command
    printf -v training_command '%q ' python ../train_structure_numerical.py \
        --K_fp "$fp_kernel" \
        --K_count "$count_kernel" \
        --Kernel_mixing_method "$mixing_method" \
        --paper "$paper" \
        --dataset "$dataset" \
        --target_features "$target_feature" \
        --regressor_type "$model"

    local gpu_type=${GPU_TYPE:-}
    if [[ -z $gpu_type ]]; then
        gpu_type=${gpu_types[0]}
        local candidate
        for candidate in "${gpu_types[@]}"; do
            # Compare projected utilization after adding this job to each model.
            if (((gpu_used[$candidate] + 1) * gpu_capacity[$gpu_type] <
                 (gpu_used[$gpu_type] + 1) * gpu_capacity[$candidate])); then
                gpu_type=$candidate
            fi
        done
        gpu_used[$gpu_type]=$((gpu_used[$gpu_type] + 1))
    fi

    job_index=$((job_index + 1))
    mkdir -p "$output_dir"

    sbatch --partition=gpu \
        --gres="gpu:${gpu_type}:1" \
        --ntasks=1 \
        --cpus-per-task=1 \
        --mem=32G \
        --time=20:59:00 \
        --chdir="$submit_dir" \
        --job-name="gpyrohmc_missing_${DATE}_${job_index}" \
        --output="${log_prefix}.out" \
        --error="${log_prefix}.err" <<EOT
#!/bin/bash

source ~/.bashrc
set -e
module load cuda/12.1
module load gcc/9.3.0
conda activate /usr/local/usrapps/ddomlab/sdehgha2/env12

exec $training_command
EOT
}

# Each entry is paper|dataset|target. Every target is submitted with the exact
# Cartesian product defined by k_fps, k_counts, and k_mixing_methods above.
missing_targets=(
    "Machine Learning for Polymer Design to Enhance Pervaporation-Based Organic Recovery|separation_data_imputed|log (Separation factor)"
    "Machine Learning for Polymer Design to Enhance Pervaporation-Based Organic Recovery|flux_data_imputed|log (Total flux)"
    "Machine Learning-Enabled Prediction and High-Throughput Screening of Polymer Membranes for Pervaporation Separation|cleaned_dataset_pervaporation_membranes_wang|log (Separation factor)"
    "Machine Learning-Enabled Prediction and High-Throughput Screening of Polymer Membranes for Pervaporation Separation|cleaned_dataset_pervaporation_membranes_wang|log (Total flux)"
    "Robust Learning from Literature Data_Model Generalizability and Uncertainty for Predicting Conjugated Polymer Solution Conformation|Rg data with clusters aging imputed|log Rg (nm)"
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning|cleaned_dataset_Ultrafiltration Membrane_imputed|flux decline ratio (%)"
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning|cleaned_dataset_Ultrafiltration Membrane_imputed|flux recovery ratio (%)"
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning|cleaned_dataset_Ultrafiltration Membrane_imputed|irreversible fouling ratio(%)"
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning|cleaned_dataset_Ultrafiltration Membrane_imputed|organic compound removal (%)"
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning|cleaned_dataset_Ultrafiltration Membrane_imputed|reversible fouling ratio (%)"
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning|cleaned_dataset_Ultrafiltration Membrane_imputed|water permeability (LMH/bar)"
)

for target_config in "${missing_targets[@]}"; do
    IFS='|' read -r paper dataset target_feature <<< "$target_config"

    for fp_kernel in "${k_fps[@]}"; do
        for count_kernel in "${k_counts[@]}"; do
            for mixing_method in "${k_mixing_methods[@]}"; do
                submit_job \
                    "$paper" \
                    "$dataset" \
                    "$target_feature" \
                    "$fp_kernel" \
                    "$count_kernel" \
                    "$mixing_method"
            done
        done
    done
done

echo "Submitted ${job_index} missing GpyroHMC GPU jobs."
