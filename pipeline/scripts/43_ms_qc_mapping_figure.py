#!/usr/bin/env python3
"""
43 — Manuscript figures from the sequencing provider's QC/mapping statistics + SNP distribution, and the
analysis workflow schematic.

FigQC  (A) clean data per sample and Q30   (B) mapping and properly-paired rate
       (C) reference coverage (>=1x, >=4x) and mean depth   (D) strict-set SNP density along the 8 chromosomes
FigWF  analysis workflow from raw reads to genotype–phenotype association
Also writes tables/S16_sequencing_mapping_per_sample.csv

Inputs: 00_Provider_Delivery/wgs/data/{01.fastq_qc/qc.stat.txt, 03.mappingStat/all.summary.stats.xls,
        04.snpIndel/snp/snp.stat.xls}  (extracted read-only from the provider archive FX2025090900271_wgs.tar.gz)
        02_QC_Filtering/Iter-3/fenugreek_filtered.bim
Run   : python3 scripts/43_ms_qc_mapping_figure.py
"""
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, "/home/emz/Storage/Script")
from pubstyle import apply_style, save_fig  # noqa: E402

apply_style()
BASE = Path(__file__).resolve().parent.parent
MS = BASE / os.environ.get("MS_DIR", "11_Manuscript_Draft/Iter-1")
FIG = MS / "figures"; TAB = MS / "tables"
PD = BASE / "00_Provider_Delivery" / "wgs" / "data"
C1, C2, C3 = "#24476B", "#5B8C5A", "#B5651D"

q = pd.read_csv(PD / "01.fastq_qc" / "qc.stat.txt", sep="\t").rename(columns={"#sampleID": "Sample"})
m = pd.read_csv(PD / "03.mappingStat" / "all.summary.stats.xls", sep="\t").rename(columns={"Sample ID": "Sample"})
s = pd.read_csv(PD / "04.snpIndel" / "snp" / "snp.stat.xls", sep="\t").rename(columns={"sample": "Sample"})
d = q.merge(m, on="Sample").merge(s[["Sample", "num_homo_alt", "num_het", "ts/tv"]], on="Sample")
d["n"] = d.Sample.str.replace("Fen", "").astype(int); d = d.sort_values("n").reset_index(drop=True)
out = pd.DataFrame({
    "Sample": d.Sample, "Raw read pairs (M)": (d.rawreads / 1e6).round(2), "Raw bases (Gb)": (d.rawdata / 1e9).round(2),
    "Clean bases (Gb)": (d.cleandata / 1e9).round(2), "Clean Q30 (%)": (100 * d.cleanq30).round(2),
    "GC (%)": (100 * d.cleanGC).round(2), "Duplication (%)": (100 * d.dup).round(2),
    "Mapped (%)": d["Mapped Ratio(%)"], "Properly paired (%)": d["Proper Ratio(%)"],
    "Insert size (bp)": d["Average Insert Size"], "Mean depth (x)": d["Average Depth"],
    "Depth over covered bases (x)": d["Real Depth"], "Coverage >=1x (%)": d["Coverage(%) (>=1x)"],
    "Coverage >=4x (%)": d["Coverage(%) (>=4x)"], "Hom. non-ref SNP genotypes (M)": (d.num_homo_alt / 1e6).round(2),
    "Het SNP genotypes (M)": (d.num_het / 1e6).round(2), "Ts/Tv": d["ts/tv"]})
TAB.mkdir(parents=True, exist_ok=True)
out.to_csv(TAB / "S16_sequencing_mapping_per_sample.csv", index=False)
print(out.describe().loc[["mean", "min", "max"]].round(2).T.to_string())

# ---------------- QC / mapping figure ----------------
fig = plt.figure(figsize=(7.2, 7.0))
gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.15], hspace=0.8, wspace=0.62)
x = np.arange(len(d)); lab = d.Sample.str.replace("Fen", "")

a = fig.add_subplot(gs[0, 0])
a.bar(x, d.cleandata / 1e9, color=C1, width=0.75)
a.set_ylabel("clean data (Gb)"); a.set_xticks(x, lab, fontsize=5.5, rotation=90)
a2 = a.twinx(); a2.plot(x, 100 * d.cleanq30, color=C3, marker="o", ms=2.5, lw=0.8)
a2.set_ylabel("Q30 (%)", color=C3); a2.set_ylim(85, 100); a2.spines["right"].set_visible(True)
a.set_title("A  Clean sequence data and base quality", loc="left", fontsize=8)

b = fig.add_subplot(gs[0, 1])
b.bar(x - 0.2, d["Mapped Ratio(%)"], 0.4, color=C1, label="mapped")
b.bar(x + 0.2, d["Proper Ratio(%)"], 0.4, color=C2, label="properly paired")
b.set_ylim(0, 120); b.set_yticks([0, 25, 50, 75, 100]); b.set_ylabel("% of clean reads"); b.set_xticks(x, lab, fontsize=5.5, rotation=90)
b.legend(fontsize=6, loc="upper center", ncol=2, frameon=False)
b.set_title("B  Alignment to T. corniculata", loc="left", fontsize=8)

c = fig.add_subplot(gs[1, 0])
c.bar(x - 0.2, d["Coverage(%) (>=1x)"], 0.4, color=C1, label="≥ 1×")
c.bar(x + 0.2, d["Coverage(%) (>=4x)"], 0.4, color=C2, label="≥ 4×")
c.set_ylim(0, 70); c.set_ylabel("% of reference covered"); c.set_xticks(x, lab, fontsize=5.5, rotation=90)
c2 = c.twinx(); c2.plot(x, d["Real Depth"], color=C3, marker="o", ms=2.5, lw=0.8)
c2.set_ylabel("depth over covered bases (×)", color=C3, fontsize=7); c2.set_ylim(0, 35); c2.spines["right"].set_visible(True)
c.legend(fontsize=6, loc="upper left", ncol=2, frameon=False)
c.set_title("C  Reference coverage and depth", loc="left", fontsize=8)

e = fig.add_subplot(gs[1, 1])
e.bar(x, d.num_homo_alt / 1e6, color=C1, label="homozygous non-reference")
e.bar(x, d.num_het / 1e6, bottom=d.num_homo_alt / 1e6, color=C3, label="heterozygous")
e.set_ylabel("SNP genotypes (millions)"); e.set_xticks(x, lab, fontsize=5.5, rotation=90)
e.set_ylim(0, 7.5); e.legend(fontsize=6, loc="upper center", ncol=2, frameon=False)
e.set_title("D  Provider SNP calls per sample", loc="left", fontsize=8)
for ax in (a, b, c, e):
    ax.set_xlabel("accession (Fen##)", fontsize=7)

f = fig.add_subplot(gs[2, :])
bim = pd.read_csv(BASE / "02_QC_Filtering" / "Iter-3" / "fenugreek_filtered.bim", sep=r"\s+", header=None,
                  names=["chr", "id", "cm", "pos", "a1", "a2"])
chrom = pd.read_csv(PD / "02.reference" / "ref.genome.summary.xls", sep="\t") if (PD / "02.reference" / "ref.genome.summary.xls").exists() else None
lens = {f"chr{i}": L for i, L in zip(range(1, 9), [114574750, 107790896, 103614009, 99641310, 99610820, 94651279, 92424302, 77878024])}
W = 2e6
vmax = 0
dens = {}
for k, L in lens.items():
    p = bim[bim.chr.astype(str).isin([k, k.replace("chr", "")])].pos
    h, _ = np.histogram(p, bins=np.arange(0, L + W, W)); dens[k] = h; vmax = max(vmax, h.max())
cmap = plt.get_cmap("YlGnBu")
for i, (k, L) in enumerate(lens.items()):
    y = len(lens) - i
    for j, v in enumerate(dens[k]):
        f.add_patch(plt.Rectangle((j * W / 1e6, y - 0.35), W / 1e6, 0.7, color=cmap(0.12 + 0.88 * v / vmax), lw=0))
    f.add_patch(plt.Rectangle((0, y - 0.35), L / 1e6, 0.7, fill=False, ec="#555555", lw=0.5))
    f.text(-2, y, f"chr{i + 1}  ({len(bim[bim.chr.astype(str).isin([k, str(i + 1)])]):,})", ha="right", va="center", fontsize=6.5)
f.set_xlim(-30, 120); f.set_ylim(0.3, len(lens) + 0.7); f.set_yticks([]); f.set_xticks([0, 20, 40, 60, 80, 100, 120])
f.set_xlabel("position (Mb)"); f.spines["left"].set_visible(False)
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, vmax)); sm.set_array([])
cb = fig.colorbar(sm, ax=f, fraction=0.025, pad=0.01); cb.set_label("SNPs per 2 Mb", fontsize=7)
f.set_title(f"E  Distribution of the {len(bim):,} filtered SNPs along the eight pseudochromosomes "
            f"({(~bim.chr.astype(str).str.match(r'^(chr)?[1-8]$')).sum()} on unplaced scaffolds)", loc="left", fontsize=8)
for ax in (a, b, c, e):
    ax.tick_params(axis="x", labelrotation=90)
save_fig(fig, "Fig1_sequencing_mapping_snp_density", outdir=str(FIG))

# ---------------- workflow schematic ----------------
fig, ax = plt.subplots(figsize=(7.2, 5.4)); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")


def box(x, y, w, h, title, body, col):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.5", fc=col, ec="#333333", lw=0.6, alpha=0.95))
    ax.text(x + w / 2, y + h - 2.2, title, ha="center", va="top", fontsize=7, fontweight="bold", color="white")
    ax.text(x + w / 2, y + h - 7.2, body, ha="center", va="top", fontsize=5.8, color="white", linespacing=1.25)


def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>", color="#444444", lw=0.9))


G, P, I = "#24476B", "#5B8C5A", "#8A5A2B"
ax.text(22, 98, "Genotyping (25 accessions, one plant each)", ha="center", fontsize=8, fontweight="bold", color=G)
ax.text(76, 98, "Phenotyping (22 accessions)", ha="center", fontsize=8, fontweight="bold", color=P)
box(3, 80, 38, 14, "1. Sequencing", "CTAB DNA, 350-bp library, DNBSEQ-T7 PE150\n8.1 Gb (≈ 27 M read pairs) per sample", G)
box(3, 61, 38, 14, "2. Read QC and trimming", "fastp: adapters, Q20 trimming, N > 10, length < 36 bp\n99.3 % of bases retained; Q30 = 93 %", G)
box(3, 42, 38, 14, "3. Mapping and variant calling", "BWA-MEME → T. corniculata GCA_047302345.1\nsort, MarkDuplicates, BQSR; Sentieon Haplotyper +\nGVCFtyper; hard filters; MAF ≥ 0.05 → 435,346 SNPs", G)
box(3, 21, 38, 16, "4. Selfing-aware SNP filtering", "DP < 3 / GQ < 10 / allele balance < 0.2 or > 0.8 → missing\nsite heterozygosity < 0.1 (bcftools)\ncall rate ≥ 0.7, MAF ≥ 0.05 (PLINK)\n→ 3,474 SNPs, 25 samples, median F = 0.86", G)
box(3, 2, 38, 14, "5. Structure, diversity, fingerprinting", "PCA, ADMIXTURE (K 2–8 × 10 seeds), DAPC, NJ tree;\nHo/He/FIS, Weir–Cockerham FST, AMOVA;\n43-SNP fingerprint panel, identity, duplicate screen", G)
box(57, 72, 38, 22, "A. Field trials", "RCBD, 3 replicates, seasons 2023 and 2024\n10 traits: plant height, stem diameter,\nfoliole length/width, days to 50 % flowering,\npod length, ovules/pod, 100-seed weight,\npods/plant, seed yield", P)
box(57, 48, 38, 19, "B. Quantitative genetics", "combined ANOVA, G × S; entry-mean H² (Knapp CI)\nGCV, PCV, GA; REML check (lme4)\ncorrelations (rP, rG), path analysis,\ntrait PCA, Ward clustering", P)
box(57, 22, 38, 19, "C. Genotype–phenotype association", "Mantel (IBS vs trait distance), Procrustes\ntrait ~ PC1–4 / L2 ancestry (Pearson + Spearman, BH)\nlineage and region contrasts", I)
box(57, 2, 38, 14, "D. Breeding outputs", "performance index, distant × high-index crosses,\n8-accession core set (maximin)", I)
for y1, y2 in ((80, 75), (61, 56), (42, 37), (21, 16)):
    arrow(22, y1, 22, y2 + 0.5)
arrow(76, 72, 76, 67.5); arrow(76, 48, 76, 41.5); arrow(76, 22, 76, 16.5)
arrow(41.5, 9, 56.5, 30); arrow(41.5, 28, 56.5, 31)
save_fig(fig, "FigS0_workflow", outdir=str(FIG))
print("figures written to", FIG)
