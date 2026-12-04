#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# WES-based preliminary genetic sex inference
# Uses mean sequencing depth over capture-target BED regions.
#
# Reference assembly: GRCh38
# BED coordinates: 0-based, half-open
# ============================================================

# -------- USER SETTINGS --------

# Provide the path to your exome capture BED file here.
BED="/media/praged/LXM/samarpita/annovar/hg38_exome_comp_spikein_v2.0.2_targets_sorted.re_annotated.bed"

# Directory containing BAM files.
BAM_DIR="."

# Output directory.
OUTDIR="sex_coverage_results"

# Minimum mapping quality.
MAPQ=30

# Exclude unmapped, secondary, QC-failed, duplicate,
# and supplementary alignments.
EXCLUDE_FLAGS=3844

# --------------------------------

# Check dependencies
for cmd in samtools python3 awk; do
    command -v "$cmd" >/dev/null 2>&1 || {
        echo "ERROR: $cmd is not installed."
        exit 1
    }
done

if [[ ! -f "$BED" ]]; then
    echo "ERROR: BED file not found: $BED"
    exit 1
fi

mkdir -p "$OUTDIR"/{bed,depth}

# Check that at least one BAM exists.
shopt -s nullglob
BAMS=("$BAM_DIR"/*.bam)

if [[ ${#BAMS[@]} -eq 0 ]]; then
    echo "ERROR: No BAM files found in $BAM_DIR"
    exit 1
fi

# ------------------------------------------------------------
# STEP 1: Split capture BED into autosomal, non-PAR X and Y
#         targets. Merge overlapping intervals.
# ------------------------------------------------------------

echo "Preparing target BED files..."

python3 - "$BED" "$OUTDIR/bed" <<'PYTHON'
import sys
from collections import defaultdict

bed_file, outdir = sys.argv[1:3]

# GRCh38 PAR coordinates: 0-based, half-open.
par = {
    "X": [(10000, 2781479), (155701382, 156030895)],
    "Y": [(10000, 2781479), (56887902, 57217415)]
}

targets = defaultdict(list)

def subtract_par(start, end, par_regions):
    """Return portions of an interval outside PAR regions."""
    segments = [(start, end)]

    for pstart, pend in par_regions:
        new_segments = []

        for left, right in segments:
            if right <= pstart or left >= pend:
                new_segments.append((left, right))
            else:
                if left < pstart:
                    new_segments.append((left, pstart))
                if right > pend:
                    new_segments.append((pend, right))

        segments = new_segments

    return segments

with open(bed_file) as handle:
    for line in handle:
        if not line.strip() or line.startswith("#"):
            continue

        fields = line.split()

        if len(fields) < 3:
            continue

        chrom = fields[0]
        try:
            start, end = int(fields[1]), int(fields[2])
        except ValueError:
            continue

        # Standardise chromosome names.
        chrom_clean = chrom[3:] if chrom.startswith("chr") else chrom

        if start < 0 or end <= start:
            continue

        if chrom_clean in {str(i) for i in range(1, 23)}:
            targets["autosomal"].append((chrom, start, end))

        elif chrom_clean == "X":
            for left, right in subtract_par(start, end, par["X"]):
                if right > left:
                    targets["X_nonPAR"].append((chrom, left, right))

        elif chrom_clean == "Y":
            for left, right in subtract_par(start, end, par["Y"]):
                if right > left:
                    targets["Y_nonPAR"].append((chrom, left, right))


def merge_intervals(intervals):
    """Merge overlapping or adjacent intervals per chromosome."""
    grouped = defaultdict(list)

    for chrom, start, end in intervals:
        grouped[chrom].append((start, end))

    merged = []

    for chrom in sorted(grouped):
        items = sorted(grouped[chrom])
        current_start, current_end = items[0]

        for start, end in items[1:]:
            if start <= current_end:
                current_end = max(current_end, end)
            else:
                merged.append((chrom, current_start, current_end))
                current_start, current_end = start, end

        merged.append((chrom, current_start, current_end))

    return merged


for category in ("autosomal", "X_nonPAR", "Y_nonPAR"):
    intervals = merge_intervals(targets[category])
    output = f"{outdir}/{category}.bed"

    with open(output, "w") as handle:
        for chrom, start, end in intervals:
            handle.write(f"{chrom}\t{start}\t{end}\n")

    total_bases = sum(end - start for _, start, end in intervals)

    print(
        f"{category}: {len(intervals)} intervals, "
        f"{total_bases:,} target bases"
    )

PYTHON

# ------------------------------------------------------------
# STEP 2: Calculate mean depth for each target category.
# ------------------------------------------------------------

SUMMARY="$OUTDIR/sex_coverage_summary.tsv"

echo -e "Sample\tAutosomal_mean_depth\tX_nonPAR_mean_depth\tY_nonPAR_mean_depth\tX_autosomal_ratio\tY_autosomal_ratio" > "$SUMMARY"

for BAM in "${BAMS[@]}"; do

    SAMPLE=$(basename "$BAM" .bam)

    echo
    echo "Processing: $SAMPLE"

    if [[ ! -f "${BAM}.bai" && ! -f "${BAM%.bam}.bai" ]]; then
        echo "WARNING: BAM index not found for $BAM"
        echo "Run: samtools index $BAM"
        continue
    fi

    declare -A MEAN_DEPTH

    for CATEGORY in autosomal X_nonPAR Y_nonPAR; do

        TARGET_BED="$OUTDIR/bed/${CATEGORY}.bed"
        DEPTH_FILE="$OUTDIR/depth/${SAMPLE}.${CATEGORY}.depth"

        if [[ ! -s "$TARGET_BED" ]]; then
            MEAN_DEPTH[$CATEGORY]="NA"
            echo "  $CATEGORY: no target intervals"
            continue
        fi

        echo "  Calculating $CATEGORY depth..."

        samtools depth \
            -a \
            -s \
            -q 0 \
            -Q "$MAPQ" \
            -G "$EXCLUDE_FLAGS" \
            -b "$TARGET_BED" \
            "$BAM" > "$DEPTH_FILE"

        # Mean depth = sum of per-base depths / number of target bases.
        VALUE=$(awk '
            {
                sum += $3
                bases++
            }
            END {
                if (bases > 0)
                    printf "%.6f", sum / bases
                else
                    print "NA"
            }
        ' "$DEPTH_FILE")

        MEAN_DEPTH[$CATEGORY]="$VALUE"

        echo "    Mean depth: $VALUE"

    done

    AUTO=${MEAN_DEPTH[autosomal]}
    X=${MEAN_DEPTH[X_nonPAR]}
    Y=${MEAN_DEPTH[Y_nonPAR]}

    # Calculate normalized depth ratios.
    X_RATIO=$(awk -v x="$X" -v a="$AUTO" '
        BEGIN {
            if (a != "NA" && x != "NA" && a > 0)
                printf "%.4f", x/a
            else
                print "NA"
        }')

    Y_RATIO=$(awk -v y="$Y" -v a="$AUTO" '
        BEGIN {
            if (a != "NA" && y != "NA" && a > 0)
                printf "%.4f", y/a
            else
                print "NA"
        }')

    echo -e "$SAMPLE\t$AUTO\t$X\t$Y\t$X_RATIO\t$Y_RATIO" >> "$SUMMARY"

    unset MEAN_DEPTH

done

echo
echo "=========================================="
echo "Analysis completed."
echo "Summary: $SUMMARY"
echo "=========================================="
