#!/usr/bin/env python3
"""
46 — Export the data behind the ECharts figures/dashboard to one JSON file.

Sources: 05_DNA_Fingerprinting/Iter-3 (script 45), 03_Population_Genetics/Iter-3, 07_GenoPheno_Integration/Iter-4/
{full_geno3, geno3}, manuscript tables (S16 from script 43).
Output : $MS_DIR/echarts/data.json   (default 11_Manuscript_Draft/Iter-2)
Run    : python3 scripts/46_export_echarts_data.py
"""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform
from scipy.stats import f as fdist

BASE = Path(__file__).resolve().parent.parent
MS = BASE / os.environ.get("MS_DIR", "11_Manuscript_Draft/Iter-2")
OUT = MS / "echarts"; OUT.mkdir(parents=True, exist_ok=True)
FP = BASE / "05_DNA_Fingerprinting" / "Iter-3"
PG = BASE / "03_Population_Genetics" / "Iter-3"
T = BASE / "07_GenoPheno_Integration" / "Iter-4" / "full_geno3"
GP = BASE / "07_GenoPheno_Integration" / "Iter-4" / "geno3"
NAMES = {"Fen20": "Fen20 (Giza-1)", "Fen21": "Fen21 (Giza-30)", "Fen22": "Fen22 (Jabali)", "Fen28": "Fen28 (Yemeni)"}
NICE = {"plant_height": "Plant height", "stem_diameter": "Stem diameter", "foliole_length": "Foliole length",
        "foliole_width": "Foliole width", "days_to_50pct_flowering": "Days to 50% flowering", "pod_length": "Pod length",
        "ovules_per_pod": "Ovules/pod", "hundred_seed_weight": "100-seed weight", "pods_per_plant": "Pods/plant",
        "seed_yield_t_ha": "Seed yield"}
SHORT = {"plant_height": "PH", "stem_diameter": "SD", "foliole_length": "FL", "foliole_width": "FW",
         "days_to_50pct_flowering": "DF", "pod_length": "PL", "ovules_per_pod": "OP", "hundred_seed_weight": "HSW",
         "pods_per_plant": "NPP", "seed_yield_t_ha": "SY"}
TR = list(NICE)

lin = pd.read_csv(PG / "popgen" / "lineage_assignment.csv").set_index("Accession")
S = pd.read_csv(FP / "pairwise_identity_all3474.csv", index_col=0)
# order: lineage blocks (L1, admixed, L2), average-linkage on (1 - identity) within each block
order = []
for L in ("L1", "admixed", "L2"):
    ids = [a for a in S.index if lin.loc[a, "Lineage"] == L]
    if len(ids) > 2:
        d = squareform(1 - S.loc[ids, ids].to_numpy(), checks=False)
        ids = [ids[i] for i in leaves_list(linkage(d, "average"))]
    order += ids
lab = [NAMES.get(a, a) for a in order]

G = pd.read_csv(FP / "panel_genotypes_012.csv", index_col=0)
ps = pd.read_csv(FP / "panel_snp_stats.csv")
G = G[ps.snp]
snp_lab = [f"chr{c}:{p / 1e6:.1f}" for c, p in zip(ps.chr, ps.pos)]
geno = [[j, i, (-1 if pd.isna(G.loc[a, s]) else int(G.loc[a, s]))]
        for i, a in enumerate(order) for j, s in enumerate(ps.snp)]
ident = [[j, i, round(float(S.loc[a, b]), 3)] for i, a in enumerate(order) for j, b in enumerate(order)]
curve = pd.read_csv(FP / "discrimination_curve.csv")


def pclass(a, b):
    la, lb = lin.loc[a, "Lineage"], lin.loc[b, "Lineage"]
    if "admixed" in (la, lb):
        return "with admixed"
    return f"within {la}" if la == lb else "between L1 and L2"


cls = {}
for i, a in enumerate(order):
    for b in order[i + 1:]:
        cls.setdefault(pclass(a, b), []).append(round(float(S.loc[a, b]), 4))
summary = (FP / "fingerprint_summary.txt").read_text()

ev = pd.read_csv(PG / "pca" / "fenugreek_pca.eigenvec", sep=r"\s+").set_index("IID")
eva = np.loadtxt(PG / "pca" / "fenugreek_pca.eigenval"); pct = (100 * eva / eva.sum()).round(1).tolist()
pca = [{"acc": a, "label": NAMES.get(a, a), "pc1": round(float(ev.loc[a, "PC1"]), 4), "pc2": round(float(ev.loc[a, "PC2"]), 4),
        "region": lin.loc[a, "Region"], "lineage": lin.loc[a, "Lineage"], "q": float(lin.loc[a, "Q_L2"])} for a in lin.index]

t04 = pd.read_csv(T / "T04_variance_components_H2_GCV_PCV_GA.csv").set_index("trait")
t02 = pd.read_csv(T / "T02_combined_ANOVA.csv")
g = t02[t02.source == "Genotype"].set_index("trait")
h2 = []
for t in TR:
    F = g.loc[t, "F_vs_GxS"]; df1 = int(g.loc[t, "df"])
    lo, hi = 1 - fdist.ppf(0.975, df1, df1) / F, 1 - fdist.ppf(0.025, df1, df1) / F
    h2.append({"trait": NICE[t], "H2": round(float(t04.loc[t, "H2_entry_mean"]), 3), "lo": round(lo, 3), "hi": round(min(hi, 1), 3),
               "GCV": round(float(t04.loc[t, "GCV_pct"]), 1), "PCV": round(float(t04.loc[t, "PCV_pct"]), 1),
               "GAM": round(float(t04.loc[t, "GAM_pct"]), 1)})

c = pd.read_csv(T / "T07_phenotypic_correlations.csv")
c = c[c.basis == c.basis.iloc[0]]
corr = []
for i, a in enumerate(TR):
    for j, b in enumerate(TR):
        if i == j:
            corr.append([j, i, 1.0, 0]); continue
        r = c[((c.trait1 == a) & (c.trait2 == b)) | ((c.trait1 == b) & (c.trait2 == a))].iloc[0]
        corr.append([j, i, round(float(r.pearson_r), 2), int(r.p_pearson_BH < 0.05)])

mt = pd.read_csv(T / "T14a_mantel_tests.csv"); pr = pd.read_csv(T / "T14b_procrustes.csv")
mm = mt[(mt.genetic == "IBS") & mt.phenotype.str.startswith("MULTI_all")]
mantel = [{"basis": b, "pearson": float(mm[(mm.basis == b) & mm.phenotype.str.endswith("pearson")].mantel_r.iloc[0]),
           "spearman": float(mm[(mm.basis == b) & mm.phenotype.str.endswith("spearman")].mantel_r.iloc[0]),
           "procrustes": float(pr[pr.basis == b].procrustes_r.iloc[0])} for b in ("combined_BLUP", "means_2023", "means_2024")]

pi = pd.read_csv(GP / "performance_index.csv").sort_values("index")
perf = [{"acc": NAMES.get(a, a), "index": round(float(x), 3), "region": r, "lineage": lin.loc[a, "Lineage"],
         "yield": round(float(y), 2)} for a, x, r, y in zip(pi.Accession, pi["index"], pi.Region, pi.seed_yield_t_ha)]
sq = pd.read_csv(MS / "tables" / "S16_sequencing_mapping_per_sample.csv")
seq = sq.to_dict(orient="list")

data = {"order": order, "labels": lab, "region": [lin.loc[a, "Region"] for a in order],
        "lineage": [lin.loc[a, "Lineage"] for a in order], "snps": snp_lab, "snp_chr": ps.chr.astype(int).tolist(),
        "geno": geno, "identity": ident, "curve": curve.to_dict(orient="list"), "pair_classes": cls,
        "fp_summary": summary, "pca": pca, "pca_pct": pct[:2], "h2": h2,
        "corr": corr, "corr_traits": [SHORT[t] for t in TR], "mantel": mantel, "perf": perf, "seq": seq}
(OUT / "data.json").write_text(json.dumps(data))
print("wrote", OUT / "data.json", f"({(OUT / 'data.json').stat().st_size / 1024:.0f} kB)")
print({k: (len(v) if hasattr(v, "__len__") else v) for k, v in data.items() if k != "fp_summary"})
