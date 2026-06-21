# Working directory for VEP-related VCF processing.
cd /home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/VEP/


# PLINK2 binary used for genotype conversion and allele-frequency calculations.
plink2=/home/fgoes1/data_fgoes1/bge/bge_FSG/bin/plink2_linux_avx2_20251026/plink2

cd /home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/VEP
### FREQ

# Shared output directory and input QC VCF for genotype-derived summaries.
out="/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket/genotype/"
vcf="/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket/genotype/BioK_qc_111425.vcf.gz"

### freq only european ancestry samples

# Calculate allele frequencies after sex updates, pseudoautosomal-region splitting,
# and removal of non-European ancestry participants.
 plink2 --vcf "$vcf" \
  --update-sex  /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket/genotype/sex_update_plink.tsv \
  --split-par hg38 \
  --remove /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket/non_EA_participants.txt \
  --freq \
  --out "$out/BioK_EA_qc_111425"


### convert to bed files

# Convert the QC VCF into PLINK binary BED/BIM/FAM files for downstream analyses.
plink2 --vcf "$vcf" \
  --update-sex /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket/genotype/sex_update_plink.tsv \
  --split-par hg38 \
  --make-bed \
  --out "$out/BioK_qc_111425"

## annotate with dbsnp
# Load compression/indexing tools required by bcftools and tabix on the cluster.
module load bcftools
module load tabix
ml bzip2
ml zlib
ml xz

# ---- Paths (EDIT these to your environment) ----

cd /home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/qc_vcf/
# Paths for local bcftools, the hg38 reference, dbSNP source VCF, and input QC VCF.
BCFTOOLS=/home/fgoes1/data_fgoes1/bge/bge_FSG/bin/bcftools/bcftools
REF=/home/fgoes1/data_fgoes1/bge/bge_FSG/fasta/Homo_sapiens_assembly38.fasta
DBSNP=/home/fgoes1/data_fgoes1/bge/bge_FSG/GCF_000001405.40.clean.dedup.vcf.gz
in_vcf=/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/qc_vcf/BioK_qc_111825.vcf.gz
#in_vcf=/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/qc_vcf/BioK_qc_111425.vcf.gz

# Step 1: Add "chr" to chromosome names
# Build a chromosome rename map, rewrite contig names to chr-prefixed format,
# and index the renamed VCF so it can be queried efficiently.
$BCFTOOLS query -f '%CHROM\n' "$in_vcf" | sort -u > chroms.txt
awk '{print $1"\tchr"$1}' chroms.txt > chr_map.txt
$BCFTOOLS annotate --rename-chrs chr_map.txt -Oz -o BioK_qc_111825.chr.vcf.gz "$in_vcf"
tabix -p vcf BioK_qc_111825.chr.vcf.gz

# Transfer dbSNP IDs into the renamed VCF ID field.
$BCFTOOLS annotate -a "$DBSNP" -c ID -Oz -o "/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/qc_vcf/BioK_qc_111825.rsid.vcf.gz" "BioK_qc_111825.chr.vcf.gz"



PLINK2=/home/fgoes1/data_fgoes1/bge/bge_FSG/bin/plink2_linux_avx2_20251026/plink2

# Create a PLINK binary dataset from the rsID-annotated VCF, including phenotype
# data and a Hardy-Weinberg equilibrium filter.
$PLINK2 --vcf "BioK_qc_111825.rsid.vcf.gz" \
  --update-sex /home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/sex_update_plink.tsv \
  --pheno /home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/remission_pheno.txt \
  --hwe 1e-5 \
  --split-par hg38 \
  --make-bed \
  --out BioK_qc_111825_chr_rsid



# Create the same PLINK binary dataset after removing non-European ancestry samples.
$PLINK2 --vcf "BioK_qc_111825.rsid.vcf.gz" \
  --update-sex /home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/sex_update_plink.tsv \
  --pheno /home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/remission_pheno.txt \
  --remove /home/fgoes1/data_fgoes1/bge/bge_FSG/non_EA_participants.txt \
  --split-par hg38 \
  --make-bed \
  --out BioK_qc_111825_chr_rsid_EA


sftp://login.rockfish.jhu.edu/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/
### RUN VEP on web server 
# Load tools needed for compressed VCF manipulation before preparing VEP inputs.
ml bzip2 zlib xz tabix
BCFTOOLS=/home/fgoes1/data_fgoes1/bge/bge_FSG/bin/bcftools/bcftools
export BCFTOOLS_PLUGINS=/home/fgoes1/data_fgoes1/bge/bge_FSG/bin/bcftools/plugins
PLINK2=/home/fgoes1/data_fgoes1/bge/bge_FSG/bin/plink2_linux_avx2_20251026/plink2

# Input VCF intended for chromosome-level VEP submission/preparation.
input="/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/qc_vcf/BioK_qc_111425.vcf.gz"


# R packages used to read VEP tables, manipulate annotations, and handle variants.
library(data.table)
library(tidyverse)
library(VariantAnnotation)



# Read BioK allele frequencies and join with VEP annotations

# Read PLINK allele-frequency output calculated from the European ancestry subset.
afreq_path <- "/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket/genotype/BioK_EA_qc_111425.afreq"
afreq <- fread(afreq_path)
str(afreq)
# Keep variant ID, alternate allele frequency, and chromosome for plotting.
afreq <- afreq |> dplyr::select(ID, ALT_FREQS, `#CHROM`) |> dplyr::rename(CHROM = `#CHROM`) 



## make plots by chromosome

# Restrict plotting to chromosomes 1-22 and X, with chromosome order preserved.
VEP_afreq <- VEP_afreq %>%
  dplyr::mutate(
    CHROM = as.character(CHROM)
  ) %>%
  dplyr::filter(CHROM %in% c(as.character(1:22), "X")) %>%
  dplyr::mutate(
    CHROM = factor(CHROM, levels = c(as.character(1:22), "X"))
  )

plot_dir <- "/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket/plots"

# Use factor levels from the filtered data as the chromosome order.
chrom_levels <- levels(VEP_afreq$CHROM)

# Write chromosome plots as numbered PNG files (6 chromosomes per page)

# Plot BioK alternate allele frequencies against gnomAD non-Finnish European
# allele frequencies across all retained chromosomes.
outfile_png <- file.path(plot_dir, "BioK_vs_gnomAD_AF_all_chr.png")
png(outfile_png, width = 5000, height = 3500, res = 150)

ggplot(VEP_afreq,
  aes(x = ALT_FREQS, y = gnomADg_NFE_AF)) +
  geom_point(alpha = 0.4, size = 0.4) +
  facet_wrap(~ CHROM, ncol = 6) +
  labs(title = "BioK vs gnomAD allele frequencies (all chromosomes)",
    x = "BioK allele frequency (ALT_FREQS)",
    y = "gnomAD NFE AF") +
  theme_bw()

dev.off()

