#!/bin/bash

# ==============================================================================
# Example Wrapper Script for Subsetting and Sorting
# Demonstrates calling AgriSeq_Subset_and_Sort.sh with command line flags.
# ==============================================================================

# Determine pipeline directory and repository root directory
PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REPO_DIR="$(cd "$PIPELINE_DIR/.." && pwd)"

# 1. Activate the required Conda environment
echo "Activating conda environment..."
source ~/miniconda3/etc/profile.d/conda.sh 2>/dev/null || eval "$(conda shell.bash hook 2>/dev/null)"
conda activate agriseq_vcf_env

# 2. Define input parameters using public example templates
INPUT_VCF="Multiplexed_AllSites.vcf.gz"
OUTPUT_VCF="Multiplexed_Multiallelic.vcf.gz"
TARGETS_FILE="$REPO_DIR/target_manifests/Wheat_AgSeqv2_Targets_Manifest.txt" # Or example: $REPO_DIR/example_inputs/example_target_manifest.txt
LINES_FILE="$REPO_DIR/example_inputs/example_lines_list.txt"
SORT_MEMORY="16g"
BIALLELIC_FLAG="" # Leave "" for non-destructive multiallelic target output, or set "-b" for strict biallelic standardization

# 3. Execute the subsetting and sorting pipeline
echo "Executing AgriSeq_Subset_and_Sort.sh pipeline... (Output is being saved to subset_and_sort.log)"
"$PIPELINE_DIR/AgriSeq_Subset_and_Sort.sh" \
  --input "$INPUT_VCF" \
  --output "$OUTPUT_VCF" \
  --targets "$TARGETS_FILE" \
  --lines "$LINES_FILE" \
  --memory "$SORT_MEMORY" \
  $BIALLELIC_FLAG &> subset_and_sort.log

echo "Job completed. Log written to subset_and_sort.log"
