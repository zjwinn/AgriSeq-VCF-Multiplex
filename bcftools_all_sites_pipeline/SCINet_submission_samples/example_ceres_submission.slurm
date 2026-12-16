#!/bin/bash
#SBATCH --job-name=AgriSeq_Merger
#SBATCH --output=agriseq_merge_%j.out
#SBATCH --error=agriseq_merge_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --partition=medium
#SBATCH --account=your_project_account
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=your.name@usda.gov

# Print start time and job details
echo "Job started on $(hostname) at $(date)"

# Determine repository root directory and bcftools pipeline directory
# (Submit from repository root via: sbatch bcftools_all_sites_pipeline/SCINet_submission_samples/example_ceres_submission.slurm)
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

# Define input parameters (should be realpath of any input files)
ZIP_DIR="raw_zip_files"
REF_INDEX="CHS21_OT"
CONTIGS="Chr1A,Chr1B,Chr1D,Chr2A,Chr2B,Chr2D,Chr3A,Chr3B,Chr3D,Chr4A,Chr4B,Chr4D,Chr5A,Chr5B,Chr5D,Chr6A,Chr6B,Chr6D,Chr7A,Chr7B,Chr7D"
OUTPUT_VCF="Multiplexed_AllSites.vcf.gz"
MAP_FILE="$REPO_DIR/example_inputs/example_sample_map.txt" # Replace with your real barcode-to-line map
BATCH_SIZE=100
NON_NATIVE_PREFIX="OT"
DEDUP_FLAG="-d" # Deduplicate concatenated marker IDs

# Run the AgriSeq all-sites bcftools merger pipeline
"$PIPELINE_DIR/AgriSeq_Merger.sh" \
  --zip-dir "$ZIP_DIR" \
  --ref-index "$REF_INDEX" \
  --contigs "$CONTIGS" \
  --output "$OUTPUT_VCF" \
  --batch-size "$BATCH_SIZE" \
  --map-file "$MAP_FILE" \
  --non-native "$NON_NATIVE_PREFIX" \
  $DEDUP_FLAG

# Print finish time
echo "Job completed at $(date)"
