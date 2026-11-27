#!/usr/bin/env python3
"""
41 — Supplementary Figure S1: the excess-heterozygosity artefact in the provider VCF and its removal.

(A) per-site fraction of called genotypes that are heterozygous (raw PASS biallelic SNPs)
(B) alt-allele balance of heterozygous calls (raw PASS biallelic SNPs)
(C) per-sample inbreeding coefficient F: Iter-2 set (103,646 SNPs) vs strict set (3,474 SNPs)
(D) SNP counts through the filtering cascade

Input : GT:AD matrix from the raw VCF, written by
          bcftools view -f PASS -v snps -m2 -M2 pop.vcf.gz -Ou | bcftools query -f '[%GT:%AD\t]\n'
        passed as argv[1]; per-sample F from plink --het on both sets (argv[2] = Iter-2 .het)
Output: $MS_DIR/figures/FigS1_heterozygosity_artefact.{png,pdf} + FigS1_numbers.csv
Run   : python3 scripts/41_het_diagnostic_figure.py <raw_gt_ad.tsv> <iter2.het>
"""
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, "/home/emz/Storage/Script")
from pubstyle import apply_style, save_fig  # noqa: E402

apply_style()
BASE = Path(__file__).resolve().parent.parent
OUT = BASE / os.environ.get("MS_DIR", "11_Manuscript_Draft/Iter-1") / "figures"
OUT.mkdir(parents=True, exist_ok=True)
GT_AD, HET2 = sys.argv[1], sys.argv[2]

site_het, ab = [], []
with open(GT_AD) as fh:
    for line in fh:
        called = het = 0
        for f in line.rstrip("\t\n").split("\t"):
            gt, _, ad = f.partition(":")
            if gt in ("./.", ".|.", "."):
                continue
            called += 1
            if gt in ("0/1", "0|1", "1|0"):
                het += 1
                r, _, a = ad.partition(",")
                try:
                    r, a = int(r), int(a)
                except ValueError:
                    continue
                if r + a > 0:
                    ab.append(a / (r + a))
        if called:
            site_het.append(het / called)
site_het = np.array(site_het); ab = np.array(ab)

h2 = pd.read_csv(HET2, sep=r"\s+")[["IID", "F"]].rename(columns={"F": "F_iter2"})
h3 = pd.read_csv(BASE / "02_QC_Filtering" / "Iter-3" / "het_check.het", sep=r"\s+")[["IID", "F"]].rename(columns={"F": "F_strict"})
lin = pd.read_csv(BASE / "03_Population_Genetics" / "Iter-3" / "popgen" / "lineage_assignment.csv")
hf = h2.merge(h3, on="IID").merge(lin, left_on="IID", right_on="Accession")

fig, ax = plt.subplots(2, 2, figsize=(7.0, 5.6))
a, b, c, d = ax.ravel()

a.hist(site_het, bins=50, color="#24476B")
a.axvline(0.1, color="#B5651D", ls="--", lw=1)
a.text(0.12, 0.92, "kept: < 0.1", transform=a.transAxes, color="#B5651D", fontsize=7)
a.set_xlabel("fraction of called genotypes that are heterozygous"); a.set_ylabel("SNPs")
a.set_title(f"A  Site heterozygosity, raw PASS SNPs (n = {len(site_het):,})", loc="left", fontsize=8)
a.text(0.60, 0.97, f"{100 * np.mean(site_het >= 0.8):.0f} % of sites het\nin ≥ 80 % of samples",
       transform=a.transAxes, ha="right", va="top", fontsize=7, bbox=dict(fc="white", ec="none", alpha=0.9))

b.hist(ab, bins=50, color="#5B8C5A")
b.axvspan(0.2, 0.8, color="#cccccc", alpha=0.35, lw=0)
b.axvline(0.5, color="#555555", lw=0.6)
b.set_xlabel("alt-allele read fraction at heterozygous calls"); b.set_ylabel("genotype calls")
b.set_title(f"B  Allele balance of het calls (mean {ab.mean():.2f})", loc="left", fontsize=8)
b.text(0.97, 0.97, "kept: 0.2–0.8 (grey)", transform=b.transAxes, ha="right", va="top", fontsize=7, bbox=dict(fc="white", ec="none", alpha=0.9))

col = {"L1": "#24476B", "L2": "#5B8C5A", "admixed": "#B5651D"}
for _, r in hf.iterrows():
    c.plot([0, 1], [r.F_iter2, r.F_strict], color=col[r.Lineage], lw=0.6, alpha=0.7, marker="o", ms=2.5)
for k, v in col.items():
    c.plot([], [], color=v, marker="o", ms=3, label=k)
c.axhline(0, color="#999999", lw=0.5)
c.set_xticks([0, 1], ["lenient set\n103,646 SNPs", "strict set\n3,474 SNPs"]); c.set_xlim(-0.3, 1.3)
c.set_ylabel("inbreeding coefficient F"); c.legend(fontsize=6, loc="center left", frameon=False)
c.set_title("C  Per-sample F before and after", loc="left", fontsize=8)

steps = [("raw VCF records", 497613), ("PASS biallelic SNPs", 435346),
         ("genotype masks +\nsite het < 0.1", 57992), ("call rate ≥ 0.7", 57992 - 16733),
         ("MAF ≥ 0.05\n(final)", 3474)]
d.barh(range(len(steps))[::-1], [s[1] for s in steps], color="#24476B")
d.set_xscale("log"); d.set_yticks(range(len(steps))[::-1], [s[0] for s in steps], fontsize=6.5)
for i, (_, n) in zip(range(len(steps))[::-1], steps):
    d.text(n * 1.1, i, f"{n:,}", va="center", fontsize=6.5)
d.set_xlim(1e3, 3e6); d.set_xlabel("SNPs (log scale)")
d.set_title("D  Filtering cascade", loc="left", fontsize=8)

for x in (a, b, c, d):
    x.tick_params(axis="x", labelrotation=0)
fig.tight_layout()
save_fig(fig, "FigS1_heterozygosity_artefact", outdir=str(OUT))
pd.DataFrame({"metric": ["n_sites", "pct_sites_het_ge_0.8", "pct_sites_het_lt_0.1", "mean_alt_AB_het",
                         "pct_het_AB_outside_0.3_0.7", "median_F_iter2", "median_F_strict", "min_F_strict", "max_F_strict"],
              "value": [len(site_het), 100 * np.mean(site_het >= 0.8), 100 * np.mean(site_het < 0.1), ab.mean(),
                        100 * np.mean((ab < 0.3) | (ab > 0.7)), hf.F_iter2.median(), hf.F_strict.median(),
                        hf.F_strict.min(), hf.F_strict.max()]}).round(3).to_csv(OUT / "FigS1_numbers.csv", index=False)
print(open(OUT / "FigS1_numbers.csv").read())
