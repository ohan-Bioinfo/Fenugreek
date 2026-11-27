#!/bin/bash
# ═══════════════════════════════════════════════════════════════
# PIPELINE CONFIGURATION — Edit for Each New Crop
# ═══════════════════════════════════════════════════════════════
#
# To set up a new crop:
#   1. Copy the entire scripts/ folder to <new-crop>/analysis-Local/scripts/
#   2. Edit ONLY the 3 lines below (BASE_DIR, CROP_NAME, CROP_PREFIX)
#   3. Ensure pop.vcf.gz exists (or symlink) in analysis-Local/
#   4. Run scripts in order: 01 → 02 → 03 → [04] → 05 → 06 → 07 → 08
#      → [09] → 10 → 11 → 12 → 13 → 14 → 15 → 16 → 17a → 17 → 18 → 19
#      Scripts in [brackets] require passport data.
#
# ═══════════════════════════════════════════════════════════════

export BASE_DIR="/path/to/analysis-Local"   # project root (holds 02_QC_Filtering, 03_Population_Genetics, ...)
export CROP_NAME="Fenugreek"
export CROP_PREFIX="fenugreek"
export THREADS=55

# ── Derived paths (do not edit) ──
export VCF_INPUT="$BASE_DIR/pop.vcf.gz"
export FILTERED_BED="$BASE_DIR/02_QC_Filtering/${CROP_PREFIX}_filtered"
export LD_PRUNE_DIR="$BASE_DIR/04_DNA_Fingerprinting"
export FINGERPRINT_DIR="$BASE_DIR/05_DNA_Fingerprinting"
export TABLE_DIR="$BASE_DIR/tables"

# ── Company / external QC data (optional — leave empty if unavailable) ──
export COMPANY_DATA_DIR="$BASE_DIR/company_data"
export COMPANY_MAP_STATS="$COMPANY_DATA_DIR/wgs/data/03.mappingStat/all.summary.stats.xls"
export COMPANY_SNP_STATS="$COMPANY_DATA_DIR/wgs/data/04.snpIndel/snp/snp.stat.xls"
