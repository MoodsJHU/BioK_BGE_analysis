#!/bin/bash
#SBATCH --job-name=vcf_qc_plink2
#SBATCH --output=/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/logs/vcf_qc_%j.log
#SBATCH --error=/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/logs/vcf_qc_%j.err
#SBATCH --time=08:00:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=4

set -euo pipefail
threads="${SLURM_CPUS_PER_TASK:-4}"

# Tools
ml bzip2 zlib xz tabix
BCFTOOLS=/home/fgoes1/data_fgoes1/bge/bge_FSG/bin/bcftools/bcftools
export BCFTOOLS_PLUGINS=/home/fgoes1/data_fgoes1/bge/bge_FSG/bin/bcftools/plugins
PLINK2=/home/fgoes1/data_fgoes1/bge/bge_FSG/bin/plink2_linux_avx2_20251026/plink2

# I/O
IN_DIR="/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/original_vcf"
INFO_DIR="/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/vcf_updated_INFO"
OUT_DIR="/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/qc_vcf"
PHENO_FILE="/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/remission_pheno.txt"
SEX_FILE="/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/sex_update.tsv"

mkdir -p "$OUT_DIR"
mkdir -p "$INFO_DIR"


# Generate INFO + ID for autosomes #
for chr in {1..22}; do
  IN_VCF="${IN_DIR}/merged_chr${chr}.vcf.gz"
  OUT_VCF="${INFO_DIR}/merged_chr${chr}.INFO.vcf.gz"
  [ -f "$IN_VCF" ] || continue

  "$BCFTOOLS" +impute-info "$IN_VCF" -Ou | \
    "$BCFTOOLS" annotate -x ID -I '+%CHROM:%POS:%REF:%ALT' -Oz -o "$OUT_VCF"
  tabix -f -p vcf "$OUT_VCF"
done


# Generate INFO + ID for chrX concat   #
# (ignore non_par, par1, par2 inputs)  #


X_CONCAT_IN="${IN_DIR}/merged_chrX_concat.vcf.gz.sorted.vcf.gz"
X_CONCAT_INFO="${INFO_DIR}/merged_chrX_concat.vcf.gz.sorted.INFO.vcf.gz"

if [ -f "$X_CONCAT_IN" ]; then
  "$BCFTOOLS" +impute-info "$X_CONCAT_IN" -Ou | \
    "$BCFTOOLS" annotate -x ID -I '+%CHROM:%POS:%REF:%ALT' -Oz -o "$X_CONCAT_INFO"
  tabix -f -p vcf "$X_CONCAT_INFO"
fi


# Autosomes 1..22: run PLINK2 QC + frequencies

for chr in {1..22}; do
  IN_VCF="${INFO_DIR}/merged_chr${chr}.INFO.vcf.gz"
  [ -f "$IN_VCF" ] || continue

  OUT_PREFIX="${OUT_DIR}/merged_chr${chr}_qc"

  "$PLINK2" \
    --vcf "$IN_VCF" \
    --extract-if-info 'INFO>=0.80' \
    --maf 0.001 \
    --hwe 1e-5 \
    --geno 0.02 \
    --pheno "$PHENO_FILE" \
    --update-sex "$SEX_FILE" \
    --threads "$threads" \
    --export vcf bgz \
    --out "$OUT_PREFIX"

  "$PLINK2" --vcf "${OUT_PREFIX}.vcf.gz" --freq --out "$OUT_PREFIX"
done


### chrX: run PLINK2 QC + frequencies on the concat INFO VCF only

if [ -f "$X_CONCAT_INFO" ]; then
  base="merged_chrX_concat.vcf.gz.sorted"
  OUT_PREFIX="${OUT_DIR}/${base}_qc"

  "$PLINK2" \
    --vcf "$X_CONCAT_INFO" \
    --extract-if-info 'INFO>=0.80' \
    --maf 0.001 \
    --hwe 1e-5 \
    --geno 0.02 \
    --pheno "$PHENO_FILE" \
    --update-sex "$SEX_FILE" \
    --impute-sex \
    --split-par hg38 \
    --threads "$threads" \
    --export vcf bgz \
    --out "$OUT_PREFIX"

  "$PLINK2" --vcf "${OUT_PREFIX}.vcf.gz" --freq --out "$OUT_PREFIX"
fi