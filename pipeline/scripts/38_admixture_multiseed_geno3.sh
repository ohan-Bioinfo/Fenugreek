#!/bin/bash
# 38 — ADMIXTURE K stability on the strict SNP set (geno Iter-3): K=2..8 x 10 seeds, 5-fold CV.
# Why: a single run on 3,474 SNPs / 25 inbred lines gave erratic CV (K=8 lowest). Report mean±sd CV per K
# and Q-matrix agreement across seeds for K=2.
# Output: 03_Population_Genetics/Iter-3/admixture_multiseed/{K*_s*.Q, cv_by_seed.tsv}
set -euo pipefail
source "$(dirname "$0")/config.sh"
PG="$BASE_DIR/03_Population_Genetics/Iter-3"; O="$PG/admixture_multiseed"; mkdir -p "$O"; cd "$O"
ln -sf "$PG/admixture/fenugreek_admixture.bed" a.bed; ln -sf "$PG/admixture/fenugreek_admixture.bim" a.bim; ln -sf "$PG/admixture/fenugreek_admixture.fam" a.fam
: > cv_by_seed.tsv
for K in 2 3 4 5 6 7 8; do for s in $(seq 1 10); do
  admixture --cv -s $((s*7919)) -j$THREADS a.bed $K > log_K${K}_s${s}.txt
  mv a.$K.Q K${K}_s${s}.Q; mv a.$K.P K${K}_s${s}.P
  printf "%s\t%s\t%s\t%s\n" $K $s "$(grep 'CV error' log_K${K}_s${s}.txt | awk '{print $4}')" \
     "$(grep '^Loglikelihood' log_K${K}_s${s}.txt | awk '{print $2}')" >> cv_by_seed.tsv
done; done
echo done
