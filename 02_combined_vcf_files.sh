salloc -J interact -N 1-1 -n 8 --mem=100G --time=10:00:00  srun --pty bash

module load bcftools
ml tabix
cd /home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/qc_vcf/


# Interactive allocation line (commented out by default)
# salloc -J interact -N 1-1 -n 8 --mem=100G --time=10:00:00  srun --pty bash


# Ensure all candidate inputs are indexed (silently skip missing)

# Index all VCF and VCF.GZ files in this directory
for v in *.vcf *.vcf.gz; do
  [[ -f "$v" ]] || continue
  echo "Indexing $v"
  tabix -f -p vcf "$v"
done


# Build explicit concat list
FILES=()

for f in \
  merged_chr1_qc.vcf.gz \
  merged_chr2_qc.vcf.gz \
  merged_chr3_qc.vcf.gz \
  merged_chr4_qc.vcf.gz \
  merged_chr5_qc.vcf.gz \
  merged_chr6_qc.vcf.gz \
  merged_chr7_qc.vcf.gz \
  merged_chr8_qc.vcf.gz \
  merged_chr9_qc.vcf.gz \
  merged_chr10_qc.vcf.gz \
  merged_chr11_qc.vcf.gz \
  merged_chr12_qc.vcf.gz \
  merged_chr13_qc.vcf.gz \
  merged_chr14_qc.vcf.gz \
  merged_chr15_qc.vcf.gz \
  merged_chr16_qc.vcf.gz \
  merged_chr17_qc.vcf.gz \
  merged_chr18_qc.vcf.gz \
  merged_chr19_qc.vcf.gz \
  merged_chr20_qc.vcf.gz \
  merged_chr21_qc.vcf.gz \
  merged_chr22_qc.vcf.gz \
  merged_chrX_concat.vcf.gz.sorted_qc.vcf.gz; do
    [[ -f "$f" ]] && FILES+=("$f")
done

if (( ${#FILES[@]} == 0 )); then
  echo "ERROR: No *_qc.vcf.gz files found to concatenate." >&2
  exit 1
fi

echo "Concatenating ${#FILES[@]} files in genomic order..."
printf '  - %s\n' "${FILES[@]}"

# Produce unsorted concat, then run bcftools sort to guarantee coordinate order
UNSORTED=BioK_qc_111825.unsorted.vcf.gz
OUT=BioK_qc_111825.vcf.gz
TMPDIR=./tmp_sort
mkdir -p "$TMPDIR"

bcftools concat --threads 8 -Oz -o "$UNSORTED" "${FILES[@]}"

# Sort and index
bcftools sort -T "$TMPDIR" -m 4G -Oz -o "$OUT" "$UNSORTED"
rm -f "$UNSORTED"

tabix -f -p vcf "$OUT"

echo "Done: $OUT and $OUT.tbi"

cd ../plink_files/

PLINK2=/home/fgoes1/data_fgoes1/bge/bge_FSG/bin/plink2_linux_avx2_20251026/plink2

PHENO_FILE="/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/remission_pheno.txt"
SEX_FILE="/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/sex_update_plink.tsv"
awk 'BEGIN{print "FID\tIID\tSEX"} NR>1{print 0"\t"$1"\t"$2}' $SEX_FILE > sex_update_plink.tsv


