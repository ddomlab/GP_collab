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

# Submit only the listed SK configurations with missing R² in the GPU master CSV.
# Each configuration is fingerprint kernel|count kernel|mixing method.
submit_missing_target() {
    local paper="$1"
    local dataset="$2"
    local target_feature="$3"
    shift 3

    local config fp_kernel count_kernel mixing_method
    for config in "$@"; do
        IFS='|' read -r fp_kernel count_kernel mixing_method <<< "$config"
        submit_job "$paper" "$dataset" "$target_feature" "$fp_kernel" "$count_kernel" "$mixing_method"
    done
}

submit_missing_target \
    "Machine Learning for Polymer Design to Enhance Pervaporation-Based Organic Recovery" \
    "separation_data_imputed" \
    "log (Separation factor)" \
    "TanimotoMatern32|Matern52|(count:x)+(fp:x)" \
    "TanimotoMatern32|RBF|sum" \
    "TanimotoMatern52|Matern32|sum" \
    "TanimotoMatern52|Matern32|(count:+)x(fp:x)" \
    "TanimotoMatern52|Matern32|(count:x)+(fp:x)" \
    "TanimotoMatern52|Matern52|(count:x)+(fp:x)" \
    "TanimotoRBF|Matern32|sum" \
    "TanimotoRBF|Matern32|product" \
    "TanimotoRBF|Matern32|(count:+)x(fp:x)" \
    "TanimotoRBF|Matern32|(count:x)+(fp:x)" \
    "TanimotoRBF|Matern52|(count:x)+(fp:x)" \
    "Tanimoto|Matern32|sum" \
    "Tanimoto|Matern32|(count:+)x(fp:x)" \
    "Tanimoto|Matern32|(count:x)+(fp:x)" \
    "Tanimoto|Matern52|(count:x)+(fp:x)" \
    "Tanimoto|RBF|(count:x)+(fp:x)"

submit_missing_target \
    "Machine Learning for Polymer Design to Enhance Pervaporation-Based Organic Recovery" \
    "flux_data_imputed" \
    "log (Total flux)" \
    "TanimotoMatern32|Matern52|sum" \
    "TanimotoMatern32|Matern52|(count:x)+(fp:x)" \
    "TanimotoMatern32|RBF|(count:+)x(fp:x)" \
    "TanimotoMatern52|Matern32|product" \
    "TanimotoMatern52|Matern32|(count:+)x(fp:x)" \
    "TanimotoMatern52|Matern32|(count:x)+(fp:x)" \
    "TanimotoMatern52|Matern52|sum" \
    "TanimotoMatern52|Matern52|(count:x)+(fp:x)" \
    "TanimotoRBF|Matern32|product" \
    "TanimotoRBF|Matern32|(count:+)x(fp:x)" \
    "TanimotoRBF|Matern32|(count:x)+(fp:x)" \
    "TanimotoRBF|Matern52|sum" \
    "TanimotoRBF|Matern52|(count:x)+(fp:x)" \
    "Tanimoto|Matern32|sum" \
    "Tanimoto|Matern32|product" \
    "Tanimoto|Matern32|(count:+)x(fp:x)" \
    "Tanimoto|Matern32|(count:x)+(fp:x)" \
    "Tanimoto|Matern52|(count:x)+(fp:x)" \
    "Tanimoto|RBF|sum" \
    "Tanimoto|RBF|(count:x)+(fp:x)"

submit_missing_target \
    "Machine Learning-Enabled Prediction and High-Throughput Screening of Polymer Membranes for Pervaporation Separation" \
    "cleaned_dataset_pervaporation_membranes_wang" \
    "log (Separation factor)" \
    "TanimotoMatern32|Matern52|sum" \
    "TanimotoMatern32|Matern52|(count:x)+(fp:x)" \
    "TanimotoMatern32|RBF|sum" \
    "TanimotoMatern52|Matern32|sum" \
    "TanimotoMatern52|Matern32|product" \
    "TanimotoMatern52|Matern32|(count:+)x(fp:x)" \
    "TanimotoMatern52|Matern32|(count:x)+(fp:x)" \
    "TanimotoMatern52|Matern52|sum" \
    "TanimotoMatern52|Matern52|(count:x)+(fp:x)" \
    "TanimotoMatern52|RBF|sum" \
    "TanimotoRBF|Matern32|sum" \
    "TanimotoRBF|Matern32|product" \
    "TanimotoRBF|Matern32|(count:+)x(fp:x)" \
    "TanimotoRBF|Matern32|(count:x)+(fp:x)" \
    "TanimotoRBF|Matern52|sum" \
    "TanimotoRBF|Matern52|(count:x)+(fp:x)" \
    "TanimotoRBF|RBF|sum" \
    "Tanimoto|Matern32|sum" \
    "Tanimoto|Matern32|product" \
    "Tanimoto|Matern32|(count:+)x(fp:x)" \
    "Tanimoto|Matern32|(count:x)+(fp:x)" \
    "Tanimoto|Matern52|sum" \
    "Tanimoto|Matern52|(count:x)+(fp:x)" \
    "Tanimoto|RBF|sum" \
    "Tanimoto|RBF|(count:x)+(fp:x)"

submit_missing_target \
    "Machine Learning-Enabled Prediction and High-Throughput Screening of Polymer Membranes for Pervaporation Separation" \
    "cleaned_dataset_pervaporation_membranes_wang" \
    "log (Total flux)" \
    "TanimotoMatern32|Matern52|sum" \
    "TanimotoMatern32|Matern52|(count:x)+(fp:x)" \
    "TanimotoMatern32|RBF|sum" \
    "TanimotoMatern52|Matern32|sum" \
    "TanimotoMatern52|Matern32|product" \
    "TanimotoMatern52|Matern32|(count:+)x(fp:x)" \
    "TanimotoMatern52|Matern32|(count:x)+(fp:x)" \
    "TanimotoMatern52|Matern52|sum" \
    "TanimotoMatern52|Matern52|(count:x)+(fp:x)" \
    "TanimotoMatern52|RBF|sum" \
    "TanimotoRBF|Matern32|sum" \
    "TanimotoRBF|Matern32|product" \
    "TanimotoRBF|Matern32|(count:+)x(fp:x)" \
    "TanimotoRBF|Matern32|(count:x)+(fp:x)" \
    "TanimotoRBF|Matern52|sum" \
    "TanimotoRBF|Matern52|(count:x)+(fp:x)" \
    "TanimotoRBF|RBF|sum" \
    "Tanimoto|Matern32|sum" \
    "Tanimoto|Matern32|product" \
    "Tanimoto|Matern32|(count:+)x(fp:x)" \
    "Tanimoto|Matern32|(count:x)+(fp:x)" \
    "Tanimoto|Matern52|sum" \
    "Tanimoto|Matern52|(count:x)+(fp:x)" \
    "Tanimoto|RBF|sum" \
    "Tanimoto|RBF|(count:x)+(fp:x)"

submit_missing_target \
    "Robust Learning from Literature Data_Model Generalizability and Uncertainty for Predicting Conjugated Polymer Solution Conformation" \
    "Rg data with clusters aging imputed" \
    "log Rg (nm)" \
    "TanimotoMatern32|Matern52|sum" \
    "TanimotoMatern52|Matern32|sum" \
    "TanimotoRBF|Matern52|sum" \
    "TanimotoRBF|RBF|sum"

submit_missing_target \
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning" \
    "cleaned_dataset_Ultrafiltration Membrane_imputed" \
    "flux decline ratio (%)" \
    "TanimotoMatern52|Matern32|(count:+)x(fp:x)"

submit_missing_target \
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning" \
    "cleaned_dataset_Ultrafiltration Membrane_imputed" \
    "flux recovery ratio (%)" \
    "TanimotoMatern52|Matern32|(count:+)x(fp:x)"

submit_missing_target \
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning" \
    "cleaned_dataset_Ultrafiltration Membrane_imputed" \
    "irreversible fouling ratio(%)" \
    "TanimotoMatern52|Matern32|(count:+)x(fp:x)"

submit_missing_target \
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning" \
    "cleaned_dataset_Ultrafiltration Membrane_imputed" \
    "organic compound removal (%)" \
    "TanimotoMatern52|Matern32|(count:+)x(fp:x)"

submit_missing_target \
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning" \
    "cleaned_dataset_Ultrafiltration Membrane_imputed" \
    "reversible fouling ratio (%)" \
    "TanimotoMatern52|Matern32|(count:+)x(fp:x)"

submit_missing_target \
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning" \
    "cleaned_dataset_Ultrafiltration Membrane_imputed" \
    "water permeability (LMH/bar)" \
    "TanimotoMatern52|Matern32|(count:+)x(fp:x)"

echo "Submitted ${job_index} missing GpyroHMC SK GPU jobs."
