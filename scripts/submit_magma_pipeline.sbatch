#!/bin/bash
#SBATCH --job-name=magma_omni_pd
#SBATCH --output=/sc/kzd/home/abdullah/bioinformatics/PK-multiomics/results/magma/magma_%j.out
#SBATCH --error=/sc/kzd/home/abdullah/bioinformatics/PK-multiomics/results/magma/magma_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00

echo "=========================================================="
echo " OmniRepurpose-PD: Stage 3 MAGMA Multi-Omics Pipeline"
echo " Started on: $(date)"
echo " Running on: $(hostname)"
echo "=========================================================="

set -euo pipefail

# 1. Activate Environment
source /sc/kzd/home/abdullah/miniconda/etc/profile.d/conda.sh
conda activate bioinfo-notebook

# 2. Set Paths
PROJECT_DIR="/sc/kzd/home/abdullah/bioinformatics/PK-multiomics"
cd "${PROJECT_DIR}"

REF_DIR="${PROJECT_DIR}/references/magma"
OUT_DIR="${PROJECT_DIR}/results/magma"
GWAS_FILE="${PROJECT_DIR}/PD_EUR_Nalls2019/PD_EUR_Nalls2019/b37/PD_EUR_Nalls2019.EUR.input_b38.output_hg19.gwaslab.qc.tsv.gz"

mkdir -p "${OUT_DIR}"

# 3. Check Prepared SNP Location & P-value Files (Step 0 already done)
SNP_LOC="${OUT_DIR}/nalls2019_snploc.tsv"
PVAL_FILE="${OUT_DIR}/nalls2019_pvals.tsv"

if [[ ! -s "${SNP_LOC}" ]]; then
    echo "[Step 0/3] Extracting SNP locations..."
    zcat "${GWAS_FILE}" | awk 'NR>1 && $2 ~ /^rs/ {print $2, $3, $4}' > "${SNP_LOC}"
fi

if [[ ! -s "${PVAL_FILE}" ]]; then
    echo "[Step 0/3] Extracting P-values and N..."
    zcat "${GWAS_FILE}" | awk 'NR==1 {print "rsID\tP\tN"} NR>1 && $2 ~ /^rs/ {print $2"\t"$12"\t"$16}' > "${PVAL_FILE}"
fi

# 4. Stage 1: SNP-to-Gene Annotation (35kb upstream, 10kb downstream)
echo "[Step 1/3] Running MAGMA Annotation..."
magma \
    --annotate window=35,10 \
    --snp-loc "${SNP_LOC}" \
    --gene-loc "${REF_DIR}/NCBI37.3.gene.loc" \
    --out "${OUT_DIR}/step1_nalls_annot"

# 5. Stage 2: Gene-Level Analysis (LD Correction with 1000G EUR)
echo "[Step 2/3] Running MAGMA Gene-Level Test (SNP-wise mean model)..."
magma \
    --bfile "${REF_DIR}/g1000_eur" \
    --gene-annot "${OUT_DIR}/step1_nalls_annot.genes.annot" \
    --pval "${PVAL_FILE}" use=rsID,P ncol=N \
    --gene-model snp-wise=mean \
    --out "${OUT_DIR}/step2_nalls_genes"

# 6. Stage 3: Cell-Type Specificity Enrichment Analysis
echo "[Step 3/3] Running MAGMA Gene-Property Analysis..."
SPEC_FILE="${PROJECT_DIR}/results/specificity.txt"
if [[ ! -f "${SPEC_FILE}" ]]; then
    SPEC_FILE="${PROJECT_DIR}/results/celltype_specificity/specificity.txt"
fi

magma \
    --gene-results "${OUT_DIR}/step2_nalls_genes.genes.raw" \
    --gene-covar "${SPEC_FILE}" \
    --model direction=greater \
    --out "${OUT_DIR}/step3_celltype_association"

echo "=========================================================="
echo " MAGMA Pipeline Finished Successfully on: $(date)"
echo "=========================================================="
