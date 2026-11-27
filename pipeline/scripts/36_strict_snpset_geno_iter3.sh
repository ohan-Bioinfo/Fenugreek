#!/bin/bash
# 36 — Geno Iter-3: strict SNP set that removes the excess-heterozygosity artefact
#
# Why: each accession is ONE plant (confirmed by user 2026-11-26), yet every sample is 56–63 % het
# (F −0.55 to −0.73) on the Iter-2 set. Diagnostics (session 15):
#   - 30 % of sites are het in ≥80 % of samples (62 % of all het calls) -> paralog / collapsed-copy signature
#   - outside those sites, het calls are allele-skewed in every sample (mean alt AB 0.36, ~70 % outside 0.3–0.7)
#   - sample het rate correlates with ADMIXTURE K=2 Q1 (r = 0.82)
# Filters (selfing diploid):
#   genotype: DP < 3 or GQ < 10 -> missing; het with alt AB < 0.2 or > 0.8 -> missing
#   site    : biallelic SNP, PASS, observed het fraction among called genotypes < 0.1
# Then script 31 (two-pass PLINK QC, PCA, IBS, IBD, kinship, ADMIXTURE) with --geno 0.3 --mind 0.4.
# Threshold scan (session 15): het-frac < 0.2 left sample F ~ +0.3; < 0.1 gives F median +0.86 (selfer-like)
# on ~3.5k SNPs; < 0.05 gives +0.96 on ~2k SNPs. Strict DP>=8/GQ>=20 left only 1.2k SNPs and dropped 7 samples.
# Output: 02_QC_Filtering/Iter-3/, 03_Population_Genetics/Iter-3/   (Iter-2 untouched)
set -euo pipefail
source "$(dirname "$0")/config.sh"
RAW="$BASE_DIR/../vcf/01.vcf_filter/Raw/pop.vcf.gz"
QC="$BASE_DIR/02_QC_Filtering/Iter-3"; mkdir -p "$QC"
OUTV="$QC/strict_snps.vcf.gz"

bcftools view --threads $THREADS -f PASS -v snps -m2 -M2 "$RAW" -Ou |
  bcftools +setGT -Ou -- -t q -n . -i 'FMT/DP<3 | FMT/GQ<10' |
  bcftools +setGT -Ou -- -t q -n . \
     -i 'GT="het" & (FMT/AD[:1]/(FMT/AD[:0]+FMT/AD[:1])<0.2 | FMT/AD[:1]/(FMT/AD[:0]+FMT/AD[:1])>0.8)' |
  bcftools filter --threads $THREADS -i 'N_PASS(GT!="mis")>0 && COUNT(GT="het")/N_PASS(GT!="mis") < 0.1' \
     -Oz -o "$OUTV"
bcftools index -f --threads $THREADS "$OUTV"
echo "strict VCF: $(bcftools index -n "$OUTV") SNPs"

VCF_IN="$OUTV" GENO_OUT_ITER=Iter-3 GENO_THR=0.3 MIND_THR=0.4 bash "$(dirname "$0")/31_iter2_genetics_twopass.sh"

# heterozygosity check on the final set
B="$QC/fenugreek_filtered"
plink --bfile "$B" --allow-extra-chr --het --hardy --out "$QC/het_check" --threads $THREADS > /dev/null
awk 'NR>1{s+=$6;n++} END{printf "median-free summary: mean sample F = %.3f (n=%d)\n", s/n, n}' "$QC/het_check.het"
