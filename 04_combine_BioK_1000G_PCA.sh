


#### Merge BioK with 1000G EUR unrelated samples and run PCA
PLINK2=/home/fgoes1/data_fgoes1/bge/bge_FSG/bin/plink2_linux_avx2_20251026/plink2

$PLINK2 \
  --pfile /home/fgoes1/data_fgoes1/bge/bge_FSG/1000G/all_hg38 vzs \
  --remove /home/fgoes1/data_fgoes1/bge/bge_FSG/1000G/deg2_hg38.king.cutoff.out.id \
  --exclude all_hg38_EUR_unrelated_patch_snps.txt \
  --set-all-var-ids chr@:#:\$r:\$a \
  --snps-only just-acgt \
  --rm-dup force-first \
  --max-alleles 2 \
  --make-bed \
  --out /home/fgoes1/data_fgoes1/bge/bge_FSG/1000G/all_hg38_unrelated


### now both plink files have chr@:#:\$r:\$a ids
PLINK2=/home/fgoes1/data_fgoes1/bge/bge_FSG/bin/plink2_linux_avx2_20251026/plink2

$PLINK2 --vcf /home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/qc_vcf/BioK_qc_111825.vcf.gz \
  --update-sex /home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/sex_update_plink.tsv \
  --pheno /home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/remission_pheno.txt \
  --split-par hg38 \
  --make-bed --out /home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/qc_vcf/BioK_qc_111825

cd /home/fgoes1/data_fgoes1/bge/bge_FSG/1000G

 
ml plink/1.90b6.4 
all_hg38="/home/fgoes1/data_fgoes1/bge/bge_FSG/1000G/all_hg38_unrelated"
biok="/home/fgoes1/data_fgoes1/bge/bge_FSG/vcf_files/qc_vcf/BioK_qc_111825"
bioK_1000G="/home/fgoes1/data_fgoes1/bge/bge_FSG/1000G/bioK_1000G_111825"


plink --bfile $all_hg38 --bmerge $biok --maf 0.05 --geno 0.02 --allow-extra-chr --make-bed --out bioK_1000G_111825 

# LD-prune merged 1000G+BioK before PCA
$PLINK2 \
  --bfile $bioK_1000G \
  --indep-pairwise 200 50 0.1 \
  --out bioK_1000G_ld_INFO80

# Run PCA on pruned SNP set
$PLINK2 \
  --bfile $bioK_1000G \
  --extract bioK_1000G_ld_INFO80.prune.in \
  --pca 10 allele-wts  \
  --out bioK_1000G_pruned_pca_info80




#### PLOT PCA PLOT in R
    ml r/4.2.0
    library(dplyr)
    library(ggplot2)
    library(ggrepel)

    # 1000G PCs from PLINK2 PCA
    bioK_1000G <- read.table(
      "/home/fgoes1/data_fgoes1/bge/bge_FSG/1000G/bioK_1000G_pruned_pca_info80.eigenvec",
      header = FALSE
    )

    # Rename columns: FID, IID, PC1...PC10
    colnames(bioK_1000G)[1:2] <- c("FID", "IID")
    colnames(bioK_1000G)[3:ncol(bioK_1000G)] <- paste0("PC", 1:(ncol(bioK_1000G) - 2))

    # 1000G population info (your corrected .psam)
    fam <- read.table(
      "/home/fgoes1/data_fgoes1/bge/bge_FSG/1000G/hg38_corrected.psam",
      header = FALSE
    )
    colnames(fam) <- c("IID","PAT","MAT","SEX","SuperPop","Population")

    # Merge PCs with population labels
    bioK_1000G <- left_join(bioK_1000G, fam, by = "IID")

     
  ##### add outlier names: 

     bioK_1000G %>% filter(SuperPop == "BioK") |> filter(abs(scale(PC1)) > 1 | abs(scale(PC2)) > 1)

      bioK_1000G <- bioK_1000G %>%
      group_by(SuperPop) %>%                             # scale within each ancestry group
      mutate(
        zPC1 = as.numeric(scale(PC1)),
        zPC2 = as.numeric(scale(PC2)),
        outlier = SuperPop == "BioK" &                  # only show BioK outliers
                  (abs(zPC1) > 1 | abs(zPC2) > 1)
      ) %>%
      ungroup()

    table(bioK_1000G$outlier, useNA = "ifany")

    ##### Make PCA PLot
  
    p <- ggplot(bioK_1000G, aes(PC1, PC2)) +
      geom_point(data = ~subset(.x, SuperPop != "BioK"),
                color = "gray80", size = 1.8, alpha = 0.6) +
      geom_point(data = ~subset(.x, SuperPop == "BioK"),
                color = "red", size = 2, alpha = 0.9) +
      geom_text_repel(data = ~subset(.x, outlier),
                      aes(label = IID), color = "red", size = 3) +
      scale_y_reverse() +
      labs(x = "PC1", y = "PC2") +
      theme_minimal()

    ggsave("/home/fgoes1/data_fgoes1/bge/bge_FSG/plots/BioK_PCA_plot_111825_info08.pdf",
          p, height = 8.5, width = 8.5)
