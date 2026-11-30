#!/usr/bin/env bash
#SBATCH --job-name=ht29-celsius-pyviper
#SBATCH --cpus-per-task=1
#SBATCH --mem=120G
#SBATCH --time=48:00:00
#SBATCH --output=/groups/ac2248_gp/pd2853/projects/HT29_TReK/logs/ht29-celsius-pyviper-%j.out
#SBATCH --error=/groups/ac2248_gp/pd2853/projects/HT29_TReK/logs/ht29-celsius-pyviper-%j.err

set -euo pipefail

# Match the guide-level dataset displayed in notebook 05b; SOURCE_DATASET can be overridden.
PROJECT_ROOT="${PROJECT_ROOT:-/groups/ac2248_gp/pd2853/projects/HT29_TReK}"
export SOURCE_DATASET="${SOURCE_DATASET:-HT29_TReK_AJ065G_salvaged}"
export INTERACTOME_PATH="/groups/ac2248_gp/pd2853/data/MDA---Colon-Cancer-Colab/Celsius/pyviper/Celsius/Putative_Malignant/interactomes/pyviper_interactome_Celsius_Putative_Malignant_integrated_top100.tsv"
export OUTPUT_FILENAME="HT29_TReK_metacell_Celsius_Putative_Malignant_integrated_top100_pyviper_activity.h5ad"

# Reuse the standard log2FC job's environment, threading and uncentered aREA call.
exec bash "${PROJECT_ROOT}/slurms/run_ht29_trek_metacell_pyviper_activity.sh" \
    --allow-external-interactome \
    --run-name "${SOURCE_DATASET}_Celsius_Putative_Malignant_integrated_top100"
