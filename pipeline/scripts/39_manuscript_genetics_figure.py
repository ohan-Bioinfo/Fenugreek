#!/usr/bin/env python3
"""
39 — Manuscript Figure 1: genetic structure of the 25 sequenced accessions on the strict SNP set (geno Iter-3).

(A) PCA (PC1 vs PC2), colour = region, marker = K=2 lineage
(B) Neighbour-joining tree (Provesti distance), bootstrap support >= 70 % shown
(C) ADMIXTURE K=2 ancestry, accessions ordered by Q, region strip
(D) K selection: ADMIXTURE CV error (mean ± sd over 10 seeds) and DAPC BIC

Inputs : 03_Population_Genetics/Iter-3/{pca,admixture,admixture_multiseed,popgen}
Output : $MS_DIR/figures/Fig1_genetic_structure.{png,pdf}  (default 11_Manuscript_Draft/Iter-1)
Run    : python3 scripts/39_manuscript_genetics_figure.py
"""
import os
import sys
from io import StringIO
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Phylo

sys.path.insert(0, "/home/emz/Storage/Script")
from pubstyle import apply_style, save_fig, legend_outside  # noqa: E402

apply_style()
BASE = Path(__file__).resolve().parent.parent
PG = BASE / "03_Population_Genetics" / "Iter-3"
OUT = BASE / os.environ.get("MS_DIR", "11_Manuscript_Draft/Iter-1") / "figures"
OUT.mkdir(parents=True, exist_ok=True)
REG = {"Saudi-Central": "#1565C0", "Saudi-South": "#EF6C00", "Saudi-East": "#2E7D32",
       "Foreign": "#C62828", "Unknown": "#757575"}
MK = {"L1": "o", "L2": "^", "admixed": "D"}
NAMES = {"Fen20": "Fen20 (Giza-1)", "Fen21": "Fen21 (Giza-30)", "Fen22": "Fen22 (Jabali)", "Fen28": "Fen28 (Yemeni)"}

lin = pd.read_csv(PG / "popgen" / "lineage_assignment.csv").set_index("Accession")
ev = pd.read_csv(PG / "pca" / "fenugreek_pca.eigenvec", sep=r"\s+").set_index("IID")
eva = np.loadtxt(PG / "pca" / "fenugreek_pca.eigenval")
pct = 100 * eva / eva.sum()   # % of the top-10 eigenvalues (PLINK reports only the leading PCs)


def panel(ax, letter, title, pad=4):
    ax.set_title(title, loc="left", fontsize=8.5, pad=pad)
    ax.text(-0.14, 1.06, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")


fig = plt.figure(figsize=(7.2, 8.0))
gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], hspace=0.62, wspace=0.34)

# A — PCA
a = fig.add_subplot(gs[0, 0])
for acc, r in lin.iterrows():
    a.scatter(ev.loc[acc, "PC1"], ev.loc[acc, "PC2"], c=REG[r.Region], marker=MK[r.Lineage],
              s=34, edgecolor="white", lw=0.5, zorder=3)
    a.annotate(acc.replace("Fen", ""), (ev.loc[acc, "PC1"], ev.loc[acc, "PC2"]), fontsize=5.5,
               xytext=(3, 2), textcoords="offset points", color="#333333")
a.set_xlabel(f"PC1 ({pct[0]:.1f} %)"); a.set_ylabel(f"PC2 ({pct[1]:.1f} %)")
panel(a, "A", "PCA, 3,474 SNPs")
for rg, cc in REG.items():
    if rg in set(lin.Region):
        a.scatter([], [], c=cc, s=20, label=rg)
for lg, m in MK.items():
    a.scatter([], [], c="#999999", marker=m, s=20, label=f"lineage {lg}")
legend_outside(a, loc="upper left", anchor=(0.0, -0.17), ncol=3, fontsize=5.8)

# B — NJ tree
b = fig.add_subplot(gs[0, 1])
tree = Phylo.read(StringIO((PG / "popgen" / "nj_bootstrap.nwk").read_text()), "newick")
tree.root_at_midpoint(); tree.ladderize()
for cl in tree.get_nonterminals():
    if cl.confidence is not None:
        cl._support = cl.confidence
    cl.confidence = None
Phylo.draw(tree, axes=b, do_show=False, show_confidence=False, label_func=lambda c: "")
depth = tree.depths(); ymap = {}
for i, t in enumerate(tree.get_terminals()):
    ymap[t.name] = i + 1
    r = lin.loc[t.name]
    b.text(depth[t] + 0.004, i + 1, NAMES.get(t.name, t.name), va="center", fontsize=5.6, color=REG[r.Region])
for cl in tree.get_nonterminals():
    s = getattr(cl, "_support", None)
    if s is not None and s >= 70:
        ys = [ymap[t.name] for t in cl.get_terminals()]
        b.text(depth[cl] - 0.001, np.mean(ys) - 0.35, f"{s:.0f}", fontsize=4.8, ha="right", color="#555555")
b.set_axis_off(); b.set_xlim(right=max(depth.values()) * 1.45)
panel(b, "B", "NJ tree (Provesti), bootstrap ≥ 70 %")

# C — ADMIXTURE K=2
c = fig.add_subplot(gs[1, 0])
o = lin.sort_values(["Q_L2", "Region"])
c.bar(range(len(o)), o.Q_L2, color="#5B8C5A", width=1.0, edgecolor="white", lw=0.3)
c.bar(range(len(o)), 1 - o.Q_L2, bottom=o.Q_L2, color="#24476B", width=1.0, edgecolor="white", lw=0.3)
c.scatter(range(len(o)), [1.04] * len(o), c=[REG[r] for r in o.Region], marker="s", s=12, clip_on=False)
c.set_xticks(range(len(o)), list(o.index), fontsize=5.2, rotation=90)
c.tick_params(axis="x", length=0, pad=2)
c.set_ylim(0, 1); c.set_xlim(-0.5, len(o) - 0.5); c.set_ylabel("ancestry proportion")
c.set_xlabel("accession (square above bar = region)", fontsize=7)
from matplotlib.patches import Patch
c.legend(handles=[Patch(color="#24476B", label="L1"), Patch(color="#5B8C5A", label="L2")], loc="lower left", fontsize=6, frameon=True, framealpha=0.9)
panel(c, "C", "ADMIXTURE K = 2 (identical in 10 seeds)", pad=14)

# D — K selection
d = fig.add_subplot(gs[1, 1])
cv = pd.read_csv(PG / "admixture_multiseed" / "cv_by_seed.tsv", sep="\t", header=None, names=["K", "seed", "cv", "ll"])
s = cv.groupby("K").cv.agg(["mean", "std"]).reset_index()
d.errorbar(s.K, s["mean"], yerr=s["std"], color="#24476B", marker="o", ms=3.5, capsize=2, lw=1)
d.set_xlabel("K"); d.set_ylabel("ADMIXTURE CV error (mean ± sd, 10 seeds)", color="#24476B", fontsize=7)
bic = pd.read_csv(PG / "popgen" / "dapc_findclusters_BIC.csv")
d2 = d.twinx()
d2.plot(bic.K, bic.BIC, color="#B5651D", marker="s", ms=3, lw=1, ls="--")
d2.set_ylabel("DAPC BIC", color="#B5651D", fontsize=7)
d2.spines["right"].set_visible(True)
d.set_xticks(range(1, int(max(bic.K.max(), s.K.max())) + 1))
panel(d, "D", "Choice of K")

save_fig(fig, "Fig1_genetic_structure", outdir=str(OUT))
print("wrote", OUT / "Fig1_genetic_structure.png")
