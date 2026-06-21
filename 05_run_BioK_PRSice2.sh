

# Base directories
PRSICE_DIR=/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/
BASE_DIR="/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG"
SUMSTATS_DIR="$BASE_DIR/GWAS_sumstats/PRSice_sumstats"  
TARGET="$BASE_DIR/Ket/genotype/BioK_qc_111825_chr_rsid"

LD_REF="$BASE_DIR/1000G/all_hg38.EUR.filtered"

cd "$BASE_DIR/Ket/PRSice/" || exit 1

# Array of traits and corresponding GWAS files
declare -A TRAITS=(
  ["SCZ"]="SCZ3_european_PRSice.txt"
  ["BD"]="BP_PGC3_eur_PRSice.txt"
  ["MDD"]="MDD_PGC3_eur_PRSice_rsid.txt"
  ["EA"]="EA_PRSice.txt"
  ["EA_OKBAY"]="EA_OKBAY.txt"
  ["Cognitive"]="Cognitive_ebi_PRSice.txt"
  ["PTSD"]="PTSD_PRSice.txt"
  ["ADHD"]="ADHD_PRSice.txt"
  ["INSOMNIA"]="Insomnia_for_PRSice.txt"
  ["ASD"]="ASD_for_PRSice.txt"
)

#no covariate file for now will add in logistic regression step 
ml conda_R/4.5

# Loop through each trait
for TRAIT in "${!TRAITS[@]}"; do
  echo "============================"
  echo "Running PRSice for $TRAIT..."
  echo "============================"

  mkdir -p "out/$TRAIT"

  "$PRSICE_DIR/PRSice.R" \
    --prsice "$PRSICE_DIR/PRSice_linux" \
    --base "$SUMSTATS_DIR/${TRAITS[$TRAIT]}" \
    --target "$TARGET" \
    --thread 1 \
    --binary-target T \
    --ld "$LD_REF" \
    --quantile 3 \
    --out "out/$TRAIT/${TRAIT}_BioK_PRSice_1000Gld"

  echo "✅ Finished $TRAIT"
done



## output files


# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/INSOMNIA/INSOMNIA_BioK_PRSice_1000Gld.best
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/SCZ/SCZ_BioK_PRSice_1000Gld.best
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/PTSD/PTSD_BioK_PRSice_1000Gld.best
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/MDD/MDD_BioK_PRSice_1000Gld.best
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/BD/BD_BioK_PRSice_1000Gld.best
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/EA/EA_BioK_PRSice_1000Gld.best
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/ADHD/ADHD_BioK_PRSice_1000Gld.best
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/ASD/ASD_BioK_PRSice_1000Gld.best
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/Cognitive/Cognitive_BioK_PRSice_1000Gld.best

# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/INSOMNIA/INSOMNIA_BioK_PRSice_1000Gld.summary
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/SCZ/SCZ_BioK_PRSice_1000Gld.summary
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/PTSD/PTSD_BioK_PRSice_1000Gld.summary
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/MDD/MDD_BioK_PRSice_1000Gld.summary
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/BD/BD_BioK_PRSice_1000Gld.summary
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/EA/EA_BioK_PRSice_1000Gld.summary
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/ADHD/ADHD_BioK_PRSice_1000Gld.summary
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/ASD/ASD_BioK_PRSice_1000Gld.summary
# /dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out/Cognitive/Cognitive_BioK_PRSice_1000Gld.summary













