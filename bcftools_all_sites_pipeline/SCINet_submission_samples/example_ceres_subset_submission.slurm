#!/bin/bash
#SBATCH --job-name=AgriSeq_Subset_Sort
#SBATCH --output=agriseq_subset_sort_%j.out
#SBATCH --error=agriseq_subset_sort_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --partition=medium
#SBATCH --account=your_project_account
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=your.name@usda.gov

# Print start time and job details
echo "Job started on $(hostname) at $(date)"

# Determine repository root directory and bcftools pipeline directory
# (Submit from repository root via: sbatch bcftools_all_sites_pipeline/SCINet_submission_samples/example_ceres_subset_submission.slurm)
if [ -n "$SLURM_SUBMIT_DIR" ]; then
    REPO_DIR="$SLURM_SUBMIT_DIR"
else
    REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
fi
PIPELINE_DIR="$REPO_DIR/bcftools_all_sites_pipeline"

# Environment Configuration (Choose Method 1 or Method 2):
# Method 1 (Recommended on Ceres): Use pre-installed cluster modules
module purge
module load bcftools
module load htslib

# Method 2 (Alternative): Activate custom Conda environment via Ceres miniconda module
# module load miniconda
# source activate agriseq_vcf_env

# Define input parameters (should be realpath of each input)
INPUT_VCF="Multiplexed_AllSites.vcf.gz"
OUTPUT_VCF="Multiplexed_Multiallelic.vcf.gz"
TARGETS_FILE="$REPO_DIR/target_manifests/Wheat_AgSeqv2_Targets_Manifest.txt" # Or example: $REPO_DIR/example_inputs/example_target_manifest.txt
LINES_FILE="$REPO_DIR/example_inputs/example_lines_list.txt"
SORT_MEMORY="28g"
BIALLELIC_FLAG="" # Leave "" for non-destructive multiallelic target output, or set "-b" for strict biallelic standardization

# Run the subsetting and sorting pipeline
"$PIPELINE_DIR/AgriSeq_Subset_and_Sort.sh" \
  --input "$INPUT_VCF" \
  --output "$OUTPUT_VCF" \
  --targets "$TARGETS_FILE" \
  --lines "$LINES_FILE" \
  --memory "$SORT_MEMORY" \
  $BIALLELIC_FLAG

# Print finish time
echo "Job completed at $(date)"
