#!/bin/bash

set -euo pipefail

# ==================================================
# Somalier kinship analysis using BAM files
# Reference: GRCh38
# ==================================================

# ---------------- USER SETTINGS ----------------

BAM_DIR="/media/praged/IBDC/13_Code_WES_FIles/somalier_kinship"

# Update these paths.
REFERENCE="/media/praged/LXM/samarpita/compare_bad_samp_gud_samp/alignment/fastaH38/Homo_sapiens_assembly38.fasta"
SITES="/media/praged/IBDC/13_Code_WES_FIles/somalier_kinship/sites.hg38.vcf.gz"

SOMALIER="somalier"

OUTDIR="${BAM_DIR}/somalier_results"
EXTRACT_DIR="${OUTDIR}/extracted"

# ------------------------------------------------

# Check dependencies
command -v "$SOMALIER" >/dev/null 2>&1 || {
    echo "ERROR: Somalier executable not found."
    exit 1
}

command -v samtools >/dev/null 2>&1 || {
    echo "ERROR: samtools not found."
    exit 1
}

[[ -f "$REFERENCE" ]] || {
    echo "ERROR: Reference FASTA not found: $REFERENCE"
    exit 1
}

[[ -f "$SITES" ]] || {
    echo "ERROR: Sites VCF not found: $SITES"
    exit 1
}

mkdir -p "$EXTRACT_DIR"

shopt -s nullglob
BAMS=("$BAM_DIR"/*.bam)

if [[ ${#BAMS[@]} -eq 0 ]]; then
    echo "ERROR: No BAM files found."
    exit 1
fi

echo "Found ${#BAMS[@]} BAM files."

# ------------------------------------------------
# STEP 1: Extract genotype information from BAMs
# ------------------------------------------------

for BAM in "${BAMS[@]}"; do

    SAMPLE=$(basename "$BAM" .bam)

    echo
    echo "=========================================="
    echo "Processing: $SAMPLE"
    echo "=========================================="

    # Check BAM integrity.
    samtools quickcheck -v "$BAM"

    # Check BAM index.
    if [[ ! -f "${BAM}.bai" && ! -f "${BAM%.bam}.bai" ]]; then
        echo "Index missing. Creating index..."
        samtools index "$BAM"
    fi

    # Skip extraction if output already exists.
    if [[ -f "${EXTRACT_DIR}/${SAMPLE}.somalier" ]]; then
        echo "Extraction already exists. Skipping."
        continue
    fi

    "$SOMALIER" extract \
        -d "$EXTRACT_DIR" \
        --sites "$SITES" \
        -f "$REFERENCE" \
        "$BAM"

done

# ------------------------------------------------
# STEP 2: Perform pairwise relatedness analysis
# ------------------------------------------------

echo
echo "Running Somalier relate..."

"$SOMALIER" relate \
    --sites "$SITES" \
    -o "${OUTDIR}/kinship" \
    "${EXTRACT_DIR}"/*.somalier

echo
echo "=========================================="
echo "Somalier analysis completed."
echo "=========================================="

echo "Output files:"
ls -lh "${OUTDIR}"/kinship*
