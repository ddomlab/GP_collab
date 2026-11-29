#!/bin/bash
set -euo pipefail

# Submit structure-only tree-model runs for the validation suite.
# Submit each target as its own LSF job.
DATE=$(date +%Y%m%d)
models=("RF" "XGBR" "NGB")
representations=("OHE" "ECFP" "LE" "Mordred" "HDF")
hdf_depth=2
hdf_bits=512

# One entry per paper|dataset|target combination.
training_targets=(
    "Beyond molecular structure_ critically assessing machine learning for designing organic photovoltaic materials and devices|Beyond molecular structure_seifrid_imputed|calculated PCE (%)"
    "Machine Learning for Polymer Design to Enhance Pervaporation-Based Organic Recovery|flux_data_imputed|log (Total flux)"
    "Machine Learning for Polymer Design to Enhance Pervaporation-Based Organic Recovery|separation_data_imputed|log (Separation factor)"
    "Machine Learning-Enabled Prediction and High-Throughput Screening of Polymer Membranes for Pervaporation Separation|cleaned_dataset_pervaporation_membranes_wang|log (Total flux)"
    "Machine Learning-Enabled Prediction and High-Throughput Screening of Polymer Membranes for Pervaporation Separation|cleaned_dataset_pervaporation_membranes_wang|log (Separation factor)"
    "Miniaturization of Popular Reactions from the Medicinal Chemists Toolbox for Ultrahigh_Throughput Experimentation|cleaned_suzuki_synthesis|Approx Conv (%)"
    "Robust Learning from Literature Data_Model Generalizability and Uncertainty for Predicting Conjugated Polymer Solution Conformation|Rg data with clusters aging imputed|log Rg (nm)"
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning|cleaned_dataset_Ultrafiltration Membrane_imputed|water permeability (LMH/bar)"
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning|cleaned_dataset_Ultrafiltration Membrane_imputed|organic compound removal (%)"
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning|cleaned_dataset_Ultrafiltration Membrane_imputed|flux decline ratio (%)"
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning|cleaned_dataset_Ultrafiltration Membrane_imputed|flux recovery ratio (%)"
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning|cleaned_dataset_Ultrafiltration Membrane_imputed|reversible fouling ratio (%)"
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning|cleaned_dataset_Ultrafiltration Membrane_imputed|irreversible fouling ratio(%)"
    "Chemistry-Informed Machine Learning for Polymer Electrolyte Discovery|cleaned_poly_Electrolyte_conductivity|conductivity"
)

output_root="/share/ddomlab/sdehgha2/working_space/GP_collab/results/HPC_history/hpc_${DATE}"
job_index=0

for training_target in "${training_targets[@]}"; do
    IFS='|' read -r paper dataset target <<< "$training_target"
    output_dir="${output_root}/${paper}"
    dataset_tag=${dataset// /_}
    target_tag=${target//[^[:alnum:]_.-]/_}
    mkdir -p "$output_dir"

    for representation in "${representations[@]}"; do
        representation_args=(--representation "$representation")
        representation_tag=$representation
        if [[ "$representation" == "HDF" ]]; then
            representation_args+=(--radius "$hdf_depth" --n_bits "$hdf_bits")
            representation_tag="HDF_depth${hdf_depth}_${hdf_bits}bit"
        fi

        for model in "${models[@]}"; do
            job_index=$((job_index + 1))
            printf -v training_command '%q ' python ../train_structure_only.py \
                --regressor_type "$model" "${representation_args[@]}" \
                --dataset "$dataset" --paper "$paper" --target_features "$target"
            job_name="tree_structure_only_${model}_${representation_tag}_${DATE}_${job_index}"
            log_name="${model}_${representation_tag}_structure_only_${dataset_tag}_${target_tag}_CPU"

            bsub <<EOT
#BSUB -n 6
#BSUB -W 20:00
#BSUB -R span[hosts=1]
#BSUB -R "rusage[mem=32GB]"
#BSUB -J "${job_name}"
#BSUB -o "${output_dir}/${log_name}.out"
#BSUB -e "${output_dir}/${log_name}.err"

source ~/.bashrc
conda activate /usr/local/usrapps/ddomlab/sdehgha2/env12

${training_command}
EOT
        done
    done
done
