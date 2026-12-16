# All-Sites & Multiallelic Discovery Pipeline (`bcftools`)

This directory contains the two-step `bcftools merge` workflow for use cases that require **all discovered amplicon variants** (including off-target polymorphisms) or **multiallelic target records** rather than strict canonical biallelic standardization.

> For routine quantitative genetics (T3/Breedbase upload, TASSEL, GAPIT, GWAS, and standard genomic selection), use the primary fast manifest-driven biallelic pipeline in the repository root (`../AgriSeq_Merge_Subset_Sort_Quick.sh`).

---

## When to Use This Workflow

1. **All-Sites Discovery (`AgriSeq_Merger.sh` -> `Multiplexed_AllSites.vcf.gz`)**
   - Merges **every site and every variant** observed across raw single-sample VCFs using hierarchical batch `bcftools merge`.
   - Useful for alien introgression/segment tracking, amplicon diversity studies, novel variant discovery, and deep exploratory analyses.
2. **Multiallelic Target Subsetting (`AgriSeq_Subset_and_Sort.sh` without `-b` -> `Multiplexed_Multiallelic.vcf.gz`)**
   - Subsets the merged all-sites VCF to canonical target coordinates and IDs (removing duplicated/overlapping off-target amplicon records) while **preserving all multiallelic `ALT` alleles and full TVC `FORMAT`/`INFO` fields untouched**.
   - Useful for diagnostic MAS loci where secondary alternate alleles carry biological information (e.g., distinguishing a known negative allele from missing data).
3. **Optional Post-Merge Biallelic Standardization (`AgriSeq_Subset_and_Sort.sh` with `-b`)**
   - Trims `bcftools merge` padding, enforces canonical manifest `REF`/`ALT`, and writes a `<output>_biallelic_qc.tsv` audit table including `MASKED_OFFTARGET_GENOTYPES`.

---

## Command-Line Usage

Run commands from the repository root (with the `agriseq_vcf_env` Conda environment active or HPC `bcftools`/`htslib` modules loaded).

### Step 1: Merge All Sites & All Variants (`Multiplexed_AllSites.vcf.gz`)

```bash
./bcftools_all_sites_pipeline/AgriSeq_Merger.sh \
  --zip-dir "raw_zip_files" \
  --ref-index "CHS21_OT" \
  --contigs "Chr1A,Chr1B,Chr1D,Chr2A,Chr2B,Chr2D,Chr3A,Chr3B,Chr3D,Chr4A,Chr4B,Chr4D,Chr5A,Chr5B,Chr5D,Chr6A,Chr6B,Chr6D,Chr7A,Chr7B,Chr7D" \
  --output "Multiplexed_AllSites.vcf.gz" \
  --batch-size 100 \
  --map-file "example_inputs/example_sample_map.txt" \
  --non-native "OT" \
  -d
```

### Step 2: Subset to Target Loci Preserving Multiallelic Calls (`Multiplexed_Multiallelic.vcf.gz`)

Omit `-b` to retain all multiallelic `ALT` alleles and deep genotype metrics:

```bash
./bcftools_all_sites_pipeline/AgriSeq_Subset_and_Sort.sh \
  --input "Multiplexed_AllSites.vcf.gz" \
  --output "Multiplexed_Multiallelic.vcf.gz" \
  --targets "target_manifests/Wheat_AgSeqv2_Targets_Manifest.txt" \
  --lines "example_inputs/example_lines_list.txt" \
  --memory "16g"
```

Add `-b` (`--biallelic-targets`) if you also want strict post-merge canonical biallelic standardization from the `bcftools merge` output.

---

## Submission Templates

- **Workstation / Local:**
  - `bcftools_all_sites_pipeline/non_HPC_submission_samples/run_example.sh`
  - `bcftools_all_sites_pipeline/non_HPC_submission_samples/run_subset_example.sh`
- **USDA SCINet Ceres (SLURM):**
  - `bcftools_all_sites_pipeline/SCINet_submission_samples/example_ceres_submission.slurm`
  - `bcftools_all_sites_pipeline/SCINet_submission_samples/example_ceres_subset_submission.slurm`

Submit SLURM scripts from the repository root:

```bash
sbatch bcftools_all_sites_pipeline/SCINet_submission_samples/example_ceres_submission.slurm
sbatch bcftools_all_sites_pipeline/SCINet_submission_samples/example_ceres_subset_submission.slurm
```
