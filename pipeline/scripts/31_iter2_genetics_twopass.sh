#!/bin/bash
# 31 — Iter-2 genetic layer: two-pass QC so all 25 sequenced accessions are kept
#
# Why: Iter-1 (script 01) passed --geno and --mind in ONE plink call. plink applies
# --mind BEFORE --geno, so sample missingness was judged over all ~435k raw sites,
# most of which --geno was about to discard. Fen17 and Fen20 failed (--mind 0.2).
# Measured over the 103,646 SNPs that pass variant QC, they are 7.1% and 6.5%
# missing (Fen7 = 5.9%) — not outliers. Here variants are filtered first, then
# samples with the SAME --mind 0.2 threshold.
#
# Everything else mirrors scripts 01/02/03/06/12 exactly (same flags, same
# LD-prune parameters 50 5 0.2 for IBD, ADMIXTURE K=2..10 with --cv).
# Outputs: 02_QC_Filtering/Iter-2/, 03_Population_Genetics/Iter-2/{pca,distance,kinship_ibd,admixture,diversity}
# Iter-1 files are not touched.
set -euo pipefail
source "$(dirname "$0")/config.sh"

# pop.vcf.gz symlink in analysis-Local is broken (target folder renamed to vcf/)
VCF="${VCF_IN:-$BASE_DIR/../vcf/01.vcf_filter/Raw/pop.vcf.gz}"
GI="${GENO_OUT_ITER:-Iter-2}"; GENO_THR="${GENO_THR:-0.1}"
QC="$BASE_DIR/02_QC_Filtering/$GI"
PG="$BASE_DIR/03_Population_Genetics/$GI"
mkdir -p "$QC" "$PG"/{pca,distance,kinship_ibd,admixture,diversity}
P="${CROP_PREFIX}"

echo "== pass 1: variant QC"
plink --vcf "$VCF" --double-id --allow-extra-chr --set-missing-var-ids @:# \
      --vcf-filter --snps-only just-acgt --maf 0.05 --geno $GENO_THR \
      --threads $THREADS --make-bed --out "$QC/${P}_pass1"
echo "== pass 2: sample QC (--mind 0.2) on the QC'd variant set"
plink --bfile "$QC/${P}_pass1" --allow-extra-chr --mind ${MIND_THR:-0.2} \
      --threads $THREADS --make-bed --out "$QC/${P}_filtered"
plink --bfile "$QC/${P}_filtered" --allow-extra-chr --missing --threads $THREADS --out "$QC/${P}_filtered"
B="$QC/${P}_filtered"

echo "== diversity / PCA / IBS"
plink --bfile "$B" --allow-extra-chr --freq  --out "$PG/diversity/$P"
plink --bfile "$B" --allow-extra-chr --hardy --out "$PG/diversity/$P"
plink --bfile "$B" --allow-extra-chr --threads $THREADS --pca 10 'header' --out "$PG/pca/${P}_pca"
plink --bfile "$B" --allow-extra-chr --threads $THREADS --distance square ibs --out "$PG/distance/${P}_ibs_distance"

echo "== IBD on LD-pruned SNPs (same params as script 05)"
plink --bfile "$B" --allow-extra-chr --threads $THREADS --indep-pairwise 50 5 0.2 --out "$PG/kinship_ibd/${P}_pruning"
plink --bfile "$B" --allow-extra-chr --threads $THREADS --extract "$PG/kinship_ibd/${P}_pruning.prune.in" \
      --genome --out "$PG/kinship_ibd/${P}_ibd"
plink --bfile "$B" --allow-extra-chr --threads $THREADS --make-rel square --out "$PG/kinship_ibd/${P}_kinship"

echo "== ADMIXTURE K=2..10"
A="$PG/admixture/${P}_admixture"
cp "$B.bed" "$A.bed"; cp "$B.fam" "$A.fam"
awk 'BEGIN{next_chr=9} { if ($1 ~ /^[0-9]+$/) { print } else {
       if (!($1 in map)) { map[$1] = next_chr; next_chr++ }
       $1 = map[$1]; print $1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6 } }' OFS="\t" "$B.bim" > "$A.bim"
cd "$PG/admixture"
for K in {2..10}; do
  admixture --cv -j$THREADS "$A.bed" $K > "admixture_K${K}_log.txt"
done
grep -h CV admixture_K*_log.txt | sed 's/CV error (K=//g; s/): /\t/g' | sort -n -k1 > admixture_cv_errors.txt
cat admixture_cv_errors.txt
echo "== done: $(wc -l < "$B.fam") samples, $(wc -l < "$B.bim") SNPs"
