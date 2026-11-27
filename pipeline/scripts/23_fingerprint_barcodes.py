#!/usr/bin/env python3
"""23 — Per-sample DNA fingerprint cards.

For each sample produces a single PNG that combines:
  • Header banner (sample ID, Region, Country, Bank ID, panel size, MD5)
  • Visual DNA barcode (150 vertical stripes coloured by genotype)
  • Genotype legend (HomRef / Het / HomAlt / Missing)
  • Machine-scannable QR code encoding sample ID + region + compact 150-call
    genotype string (0/1/2/N) + checksum — readable by any QR scanner.

Plus a single 'wall' PNG showing every sample's barcode stacked vertically
(with sample labels coloured by Region) and a CSV of the compact strings.

Inputs:
    05_DNA_Fingerprinting/fenugreek_150_core_panel.raw   (PLINK A-allele dosage)
    05_DNA_Fingerprinting/fenugreek_150_core_basepairs.csv (for QR payload)
    METADATA_CLEANED.csv                                  (Region / Country)
"""

import os, sys, hashlib, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline_config import *

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap, BoundaryNorm
from PIL import Image
import qrcode

# FP_RAW / FP_BP / FP_OUT override the Iter-1 150-SNP panel (e.g. geno Iter-3 panel from script 45)
OUT = os.environ.get("FP_OUT", os.path.join(BASE_DIR, "04_Visualizations_Passport/Fingerprint_Barcodes"))
OUT_CARDS = os.path.join(OUT, "cards")
OUT_QR = os.path.join(OUT, "qr_only")
for d in (OUT, OUT_CARDS, OUT_QR):
    os.makedirs(d, exist_ok=True)

# ─── palettes ────────────────────────────────────────────────────────────
GENO_COLORS = {
    0: "#1565C0",   # HomRef → blue
    1: "#FFB300",   # Het    → amber
    2: "#C62828",   # HomAlt → red
}
MISSING_COLOR = "#BDBDBD"
GENO_LABELS = {0: "Hom major", 1: "Heterozygous", 2: "Hom minor", -1: "Missing"}   # PLINK .raw counts the minor (A1) allele

REGION_COLORS = {
    "Saudi-Central": "#1565C0",
    "Saudi-South":   "#EF6C00",
    "Saudi-East":    "#2E7D32",
    "Foreign":       "#C62828",
    "Unknown":       "#757575",
}

# ─── data ────────────────────────────────────────────────────────────────
raw = pd.read_csv(os.environ.get("FP_RAW", f"{FINGERPRINT_DIR}/{CROP_PREFIX}_150_core_panel.raw"),
                  sep=r"\s+")
snp_cols = [c for c in raw.columns
            if c not in ("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")]
panel_size = len(snp_cols)
print(f"Panel size : {panel_size} SNPs")
print(f"Samples    : {len(raw)}")

bp = pd.read_csv(os.environ.get("FP_BP", f"{FINGERPRINT_DIR}/{CROP_PREFIX}_150_core_basepairs.csv"))
bp = bp.rename(columns={bp.columns[0]: "Sample_ID"})
bp["Sample_ID"] = bp["Sample_ID"].str.split("_").str[0]
bp = bp.set_index("Sample_ID")

meta = pd.read_csv(os.path.join(BASE_DIR, "METADATA_CLEANED.csv"))
meta = meta.set_index("Accession")

# ─── build coloured matrix (rows = samples, cols = SNPs) ────────────────
geno = raw[snp_cols].copy()
geno = geno.where(~geno.isna(), -1).astype(int)         # NA → -1 sentinel
samples = raw["IID"].astype(str).tolist()
geno.index = samples

cmap = ListedColormap([MISSING_COLOR,
                       GENO_COLORS[0], GENO_COLORS[1], GENO_COLORS[2]])
norm = BoundaryNorm([-1.5, -0.5, 0.5, 1.5, 2.5], cmap.N)


# ─── helpers ─────────────────────────────────────────────────────────────
def compact_string(row):
    """Encode genotypes as a compact 150-char string: 0/1/2/N."""
    return "".join("N" if v == -1 else str(int(v)) for v in row.values)


def md5_short(s):
    return hashlib.md5(s.encode()).hexdigest()[:8]


def make_qr(payload, fname):
    qr = qrcode.QRCode(
        version=None,
        error_correction=qrcode.constants.ERROR_CORRECT_M,
        box_size=8, border=2)
    qr.add_data(payload)
    qr.make(fit=True)
    img = qr.make_image(fill_color="black", back_color="white").convert("RGB")
    img.save(fname)
    return img


# ─── per-sample card ─────────────────────────────────────────────────────
def render_card(sample):
    row = geno.loc[sample]
    calls = row.values.reshape(1, -1)              # (1, 150)
    region = meta.loc[sample, "Region"] if sample in meta.index else "Unknown"
    country = (meta.loc[sample, "Collection Country"]
               if sample in meta.index else "Unknown")
    bank = (meta.loc[sample, "Accession Bank ID"]
            if sample in meta.index else "?")
    site = (meta.loc[sample, "Collection Site"]
            if sample in meta.index else "?")

    cstr = compact_string(row)
    fp_id = md5_short(cstr)

    # QR payload — keep it short enough for phone scanners
    payload = (f"FEN|{sample}|{region}|{country}|"
               f"PANEL={panel_size}|FP={fp_id}|G={cstr}")

    qr_path = os.path.join(OUT_QR, f"{sample}_qr.png")
    qr_img = make_qr(payload, qr_path)

    # composite figure
    fig = plt.figure(figsize=(13, 5))
    gs = fig.add_gridspec(
        nrows=3, ncols=2,
        height_ratios=[0.4, 1.0, 0.5],
        width_ratios=[3.5, 1],
        hspace=0.25, wspace=0.05)

    # header banner
    ax_h = fig.add_subplot(gs[0, :])
    ax_h.axis("off")
    ax_h.add_patch(plt.Rectangle((0, 0), 1, 1,
                                 transform=ax_h.transAxes,
                                 color=REGION_COLORS.get(region, "#888"),
                                 alpha=0.18, zorder=0))
    ax_h.text(0.01, 0.65, sample,
              fontsize=22, fontweight="bold", transform=ax_h.transAxes,
              color=REGION_COLORS.get(region, "#222"))
    ax_h.text(0.01, 0.20,
              f"{CROP_NAME}  •  Bank ID {bank}  •  {country} / {site}",
              fontsize=11, transform=ax_h.transAxes, color="#333")
    ax_h.text(0.99, 0.65, region,
              fontsize=14, fontweight="bold", ha="right",
              transform=ax_h.transAxes,
              color=REGION_COLORS.get(region, "#222"))
    ax_h.text(0.99, 0.20,
              f"Panel = {panel_size} SNPs  •  Fingerprint ID = {fp_id}",
              fontsize=10, ha="right",
              transform=ax_h.transAxes, color="#333")

    # barcode
    ax_b = fig.add_subplot(gs[1, 0])
    ax_b.imshow(calls, aspect="auto", cmap=cmap, norm=norm,
                interpolation="nearest")
    ax_b.set_yticks([])
    ax_b.set_xticks(np.arange(0, panel_size, 25))
    ax_b.set_xticklabels(np.arange(0, panel_size, 25), fontsize=9)
    ax_b.set_xlabel(f"SNP index (1 → {panel_size})", fontsize=10)
    for spine in ax_b.spines.values():
        spine.set_edgecolor("#333"); spine.set_linewidth(0.8)

    # legend
    ax_l = fig.add_subplot(gs[2, 0]); ax_l.axis("off")
    handles = [
        mpatches.Patch(color=GENO_COLORS[0], label="Hom major (0)"),
        mpatches.Patch(color=GENO_COLORS[1], label="Heterozygous (1)"),
        mpatches.Patch(color=GENO_COLORS[2], label="Hom minor (2)"),
        mpatches.Patch(color=MISSING_COLOR,  label="Missing (N)"),
    ]
    ax_l.legend(handles=handles, loc="upper center", ncol=4,
                frameon=False, fontsize=10, bbox_to_anchor=(0.5, 1.0))
    miss_n = int((row.values == -1).sum())
    ax_l.text(0.5, 0.05,
              f"Het = {(row.values == 1).sum()}  •  "
              f"HomMajor = {(row.values == 0).sum()}  •  "
              f"HomMinor = {(row.values == 2).sum()}  •  "
              f"Missing = {miss_n}",
              ha="center", va="bottom", fontsize=9,
              transform=ax_l.transAxes, color="#555")

    # QR code
    ax_q = fig.add_subplot(gs[1:, 1])
    ax_q.imshow(qr_img); ax_q.axis("off")
    ax_q.set_title("Scan", fontsize=10, fontweight="bold", pad=4)

    out = os.path.join(OUT_CARDS, f"{sample}_fingerprint_card.png")
    plt.savefig(out, bbox_inches="tight", dpi=200, facecolor="white")
    plt.close()
    return cstr, fp_id, payload


# ─── render all cards ────────────────────────────────────────────────────
print("\nRendering fingerprint cards...")
records = []
for s in samples:
    cstr, fp_id, payload = render_card(s)
    records.append({
        "Sample": s,
        "Region": meta.loc[s, "Region"] if s in meta.index else "Unknown",
        "Country": (meta.loc[s, "Collection Country"]
                    if s in meta.index else "Unknown"),
        "FP_ID": fp_id,
        "Genotype_String": cstr,
        "QR_Payload": payload,
    })
    print(f"  -> {s}_fingerprint_card.png")

pd.DataFrame(records).to_csv(
    os.path.join(OUT, "fingerprint_strings.csv"), index=False)
print(f"\n  -> fingerprint_strings.csv  ({len(records)} rows)")


# ─── 'wall' figure: every sample stacked vertically, sorted by Region ────
print("\nRendering combined wall figure...")
region_rank = {"Saudi-Central": 0, "Saudi-South": 1, "Saudi-East": 2,
               "Foreign": 3, "Unknown": 4}
order = sorted(
    samples,
    key=lambda s: (
        region_rank.get(
            meta.loc[s, "Region"] if s in meta.index else "Unknown", 9),
        int("".join(c for c in s if c.isdigit()))))
mat = geno.loc[order].values
fig, ax = plt.subplots(figsize=(15, 0.42 * len(order) + 1.5))
ax.imshow(mat, aspect="auto", cmap=cmap, norm=norm,
          interpolation="nearest")
ax.set_yticks(np.arange(len(order)))
ax.set_yticklabels(order, fontsize=9, fontweight="bold")
for tick, s in zip(ax.get_yticklabels(), order):
    region = meta.loc[s, "Region"] if s in meta.index else "Unknown"
    tick.set_color(REGION_COLORS.get(region, "#888"))
ax.set_xticks(np.arange(0, panel_size, 25))
ax.set_xticklabels(np.arange(0, panel_size, 25), fontsize=9)
ax.set_xlabel(f"SNP index (1 → {panel_size})", fontsize=11)
ax.set_title(f"DNA fingerprint barcodes — {CROP_NAME} "
             f"(n={len(order)}, sorted by Region)", pad=10)

# region group separators
prev = None
for i, s in enumerate(order):
    region = meta.loc[s, "Region"] if s in meta.index else "Unknown"
    if prev is not None and region != prev:
        ax.axhline(i - 0.5, color="black", lw=0.7)
    prev = region

handles = [
    mpatches.Patch(color=GENO_COLORS[0], label="Hom major"),
    mpatches.Patch(color=GENO_COLORS[1], label="Heterozygous"),
    mpatches.Patch(color=GENO_COLORS[2], label="Hom minor"),
    mpatches.Patch(color=MISSING_COLOR,  label="Missing"),
]
ax.legend(handles=handles, loc="upper right",
          bbox_to_anchor=(1.18, 1), frameon=True, fontsize=9)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "Fingerprint_wall.png"),
            bbox_inches="tight", dpi=300, facecolor="white")
plt.close()
print("  -> Fingerprint_wall.png")

print(f"\nFingerprint barcodes & QR cards → {OUT}")
