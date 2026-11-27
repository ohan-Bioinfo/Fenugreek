#!/usr/bin/env python3
"""
45 — DNA fingerprinting on the strict SNP set (geno Iter-3): genome-wide core panel, discrimination power,
pairwise identity and duplicate screening for the 25 sequenced accessions.

Why a new panel: the Iter-1 150-SNP panel (05_DNA_Fingerprinting/) was built on the lenient SNP set that
carries the excess-heterozygosity artefact, and `head -n 150` of the pruned list put all SNPs on chr1.

Steps
  1. candidates from 02_QC_Filtering/Iter-3 (3,474 SNPs): call rate >= 0.8, MAF >= 0.15, het fraction <= 0.05
  2. LD pruning (PLINK --indep-pairwise 50 10 0.2) on the candidates
  3. panel selection, balanced across the 8 pseudochromosomes:
       a) greedy forward selection maximising the minimum pairwise number of discriminating SNPs
          until every accession pair differs at >= MIN_DIFF SNPs (minimum discriminating panel)
       b) filled up to PANEL_N SNPs by PIC, round-robin over chromosomes
  4. statistics: PIC per SNP, cumulative probability of identity (PI = prod_l sum_g f_g^2),
     pairwise genotype identity (whole set and panel), duplicate screen (identity >= 0.98)
Outputs: 05_DNA_Fingerprinting/Iter-3/
  panel_snps.txt, panel_snp_stats.csv, panel_genotypes_012.csv, panel_basepairs.csv,
  pairwise_identity_all3474.csv, pairwise_identity_panel.csv, closest_pairs.csv,
  discrimination_curve.csv, fingerprint_summary.txt, plink files (panel.bed/.raw/.vcf)
Run: python3 scripts/45_fingerprint_panel_geno3.py
"""
import subprocess
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
QC = BASE / "02_QC_Filtering" / "Iter-3"
PG = BASE / "03_Population_Genetics" / "Iter-3"
OUT = BASE / "05_DNA_Fingerprinting" / "Iter-3"; OUT.mkdir(parents=True, exist_ok=True)
THREADS = 55
PANEL_N, MIN_DIFF = 96, 3
CR_MIN, MAF_MIN, HET_MAX = 0.8, 0.15, 0.05   # strict set has 10-34 % missingness per sample; 0.9 left only 46 SNPs
B = QC / "fenugreek_filtered"


def plink(*args):
    subprocess.run(["plink", "--bfile", str(B), "--allow-extra-chr", "--threads", str(THREADS), *args],
                   check=True, stdout=subprocess.DEVNULL)


raw = pd.read_csv(PG / "popgen" / "strict.raw", sep=r"\s+")
G = raw.iloc[:, 6:]; G.index = raw.IID
G.columns = [c.rsplit("_", 1)[0] for c in G.columns]          # chr:pos
bim = pd.read_csv(f"{B}.bim", sep=r"\s+", header=None, names=["chr", "id", "cm", "pos", "a1", "a2"])
bim["key"] = bim.chr.astype(str) + ":" + bim.pos.astype(str)
bim = bim.set_index("id")
idmap = dict(zip(bim.key, bim.index)) if not set(G.columns) <= set(bim.index) else {c: c for c in G.columns}
G.columns = [idmap.get(c, c) for c in G.columns]
X = G.to_numpy(dtype=float)                                     # 0/1/2 count of A1 (minor), NaN missing
n = X.shape[0]

# ---- per-SNP statistics ----------------------------------------------------------
called = ~np.isnan(X)
cr = called.mean(0)
p = np.nanmean(X, 0) / 2
maf = np.minimum(p, 1 - p)
het = np.nansum(X == 1, 0) / called.sum(0)
pic = 1 - (p ** 2 + (1 - p) ** 2) - 2 * p ** 2 * (1 - p) ** 2


def geno_freq_PI(col):
    v = col[~np.isnan(col)]
    f = np.array([(v == g).mean() for g in (0, 1, 2)])
    return (f ** 2).sum()


PI = np.array([geno_freq_PI(X[:, j]) for j in range(X.shape[1])])
stats = pd.DataFrame({"snp": G.columns, "chr": bim.loc[G.columns, "chr"].astype(str).values,
                      "pos": bim.loc[G.columns, "pos"].values, "call_rate": cr, "MAF": maf,
                      "het_frac": het, "PIC": pic, "PI": PI})

# ---- candidates + LD pruning -------------------------------------------------------
cand = stats[(stats.call_rate >= CR_MIN) & (stats.MAF >= MAF_MIN) & (stats.het_frac <= HET_MAX) &
             stats.chr.str.match(r"^(chr)?[1-8]$")]
(OUT / "candidates.txt").write_text("\n".join(cand.snp) + "\n")
plink("--extract", str(OUT / "candidates.txt"), "--indep-pairwise", "50", "10", "0.2", "--out", str(OUT / "ld"))
pruned = set((OUT / "ld.prune.in").read_text().split())
pool = cand[cand.snp.isin(pruned)].copy()

# ---- panel selection -----------------------------------------------------------------
col = {s: i for i, s in enumerate(G.columns)}
pairs = list(combinations(range(n), 2))


def diff_vec(j):
    v = X[:, j]
    return np.array([(not np.isnan(v[a]) and not np.isnan(v[b]) and v[a] != v[b]) for a, b in pairs], dtype=int)


D = {s: diff_vec(col[s]) for s in pool.snp}
sel, cover = [], np.zeros(len(pairs), dtype=int)
curve = []
while len(sel) < len(pool):
    # pick the SNP that most increases the number of pairs reaching MIN_DIFF; tie-break by PIC
    best, best_gain = None, (-1, -1)
    for s in pool.snp:
        if s in sel:
            continue
        newc = cover + D[s]
        gain = (int((np.minimum(newc, MIN_DIFF)).sum()), float(pool.loc[pool.snp == s, "PIC"].iloc[0]))
        if gain > best_gain:
            best, best_gain = s, gain
    sel.append(best); cover += D[best]
    curve.append({"n_snps": len(sel), "pairs_distinguished_ge1": int((cover >= 1).sum()),
                  f"pairs_distinguished_ge{MIN_DIFF}": int((cover >= MIN_DIFF).sum()), "min_diff": int(cover.min())})
    if cover.min() >= MIN_DIFF:
        break
n_min = len(sel)
n_min1 = next(c["n_snps"] for c in curve if c["pairs_distinguished_ge1"] == len(pairs)) \
    if any(c["pairs_distinguished_ge1"] == len(pairs) for c in curve) else None
# fill to PANEL_N, round-robin over chromosomes by PIC
rest = pool[~pool.snp.isin(sel)].sort_values("PIC", ascending=False)
queues = {c: list(g.snp) for c, g in rest.groupby("chr")}
order = sorted(queues, key=lambda c: int(str(c).replace("chr", "")))
while len(sel) < min(PANEL_N, len(pool)):
    for c in order:
        if queues[c] and len(sel) < PANEL_N:
            s = queues[c].pop(0); sel.append(s); cover += D[s]
            curve.append({"n_snps": len(sel), "pairs_distinguished_ge1": int((cover >= 1).sum()),
                          f"pairs_distinguished_ge{MIN_DIFF}": int((cover >= MIN_DIFF).sum()), "min_diff": int(cover.min())})
panel = stats.set_index("snp").loc[sel].reset_index()
panel["chr_n"] = panel.chr.str.replace("chr", "").astype(int)
panel = panel.sort_values(["chr_n", "pos"]).drop(columns="chr_n")
panel["selected_in_minimal_set"] = panel.snp.isin(sel[:n_min])
panel.round(4).to_csv(OUT / "panel_snp_stats.csv", index=False)
(OUT / "panel_snps.txt").write_text("\n".join(panel.snp) + "\n")
pd.DataFrame(curve).to_csv(OUT / "discrimination_curve.csv", index=False)

plink("--extract", str(OUT / "panel_snps.txt"), "--make-bed", "--out", str(OUT / "panel"))
plink("--extract", str(OUT / "panel_snps.txt"), "--recode", "A", "--out", str(OUT / "panel"))
plink("--extract", str(OUT / "panel_snps.txt"), "--recode", "vcf", "--out", str(OUT / "panel"))

# genotype matrices
Gp = G[panel.snp]
Gp.to_csv(OUT / "panel_genotypes_012.csv")
b = bim.loc[panel.snp]
bp = pd.DataFrame(index=G.index)
for s in panel.snp:
    a1, a2 = b.loc[s, "a1"], b.loc[s, "a2"]   # count is of A1
    bp[s] = G[s].map({0: f"{a2}/{a2}", 1: f"{a1}/{a2}", 2: f"{a1}/{a1}"}).fillna("N/N")
bp.to_csv(OUT / "panel_basepairs.csv")


# ---- pairwise identity + duplicate screen -------------------------------------------
def identity(M):
    ids = M.index; A = M.to_numpy(dtype=float); k = len(ids)
    S = np.ones((k, k)); N = np.zeros((k, k), dtype=int)
    for i in range(k):
        for j in range(i + 1, k):
            m = ~np.isnan(A[i]) & ~np.isnan(A[j])
            N[i, j] = N[j, i] = m.sum()
            S[i, j] = S[j, i] = (A[i, m] == A[j, m]).mean() if m.any() else np.nan
    return pd.DataFrame(S, ids, ids), pd.DataFrame(N, ids, ids)


S_all, N_all = identity(G); S_pan, N_pan = identity(Gp)
S_all.round(4).to_csv(OUT / "pairwise_identity_all3474.csv"); S_pan.round(4).to_csv(OUT / "pairwise_identity_panel.csv")
rows = []
for a, c in combinations(G.index, 2):
    rows.append({"acc1": a, "acc2": c, "identity_all": S_all.loc[a, c], "n_compared_all": N_all.loc[a, c],
                 "mismatches_all": int(round((1 - S_all.loc[a, c]) * N_all.loc[a, c])),
                 "identity_panel": S_pan.loc[a, c], "n_compared_panel": N_pan.loc[a, c]})
cp = pd.DataFrame(rows).sort_values("identity_all", ascending=False)
cp.round(4).to_csv(OUT / "closest_pairs.csv", index=False)
dup = cp[cp.identity_all >= 0.98]

cumPI = float(np.prod(panel.PI))
lines = [
    "DNA fingerprinting on strict SNP set (geno Iter-3)",
    f"accessions: {n}; SNPs in strict set: {X.shape[1]}",
    f"candidates (call rate >= {CR_MIN}, MAF >= {MAF_MIN}, het <= {HET_MAX}, chr1-8): {len(cand)}; after LD pruning: {len(pool)}",
    f"minimal set distinguishing every pair at >= 1 SNP: {n_min1} SNPs; at >= {MIN_DIFF} SNPs: {n_min} SNPs",
    f"final panel: {len(panel)} SNPs; per chromosome: {panel.chr.value_counts().sort_index().to_dict()}",
    f"panel mean MAF {panel.MAF.mean():.3f}; mean PIC {panel.PIC.mean():.3f} (max for biallelic 0.375); "
    f"mean call rate {panel.call_rate.mean():.3f}",
    f"cumulative probability of identity (panel): {cumPI:.3e}",
    f"pairwise identity, all 3,474 SNPs: median {np.median(cp.identity_all):.3f}, range {cp.identity_all.min():.3f}-{cp.identity_all.max():.3f}",
    f"min pairwise mismatches on panel: {int(cover.min())}",
    f"closest pairs: " + "; ".join(f"{r.acc1}-{r.acc2} {r.identity_all:.3f} ({r.mismatches_all} of {r.n_compared_all})"
                                     for r in cp.head(5).itertuples()),
    f"putative duplicates (identity >= 0.98): {len(dup)}" + ("" if dup.empty else " -> " + ", ".join(f"{r.acc1}-{r.acc2}" for r in dup.itertuples())),
]
(OUT / "fingerprint_summary.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
