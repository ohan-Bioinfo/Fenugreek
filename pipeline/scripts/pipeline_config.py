"""
Shared Pipeline Configuration — reads from config.sh
─────────────────────────────────────────────────────
Import in any Python script:
    import sys, os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from pipeline_config import *
"""

import os

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# ── Parse config.sh ──
_cfg = {}
_cfg_path = os.path.join(SCRIPT_DIR, "config.sh")
with open(_cfg_path) as _f:
    for _line in _f:
        _line = _line.strip()
        if _line and not _line.startswith("#") and "=" in _line:
            _line = _line.replace("export ", "")
            _k, _v = _line.split("=", 1)
            _v = _v.strip('"').strip("'")
            # Expand $BASE_DIR, $CROP_PREFIX, etc.
            for _ek, _ev in list(_cfg.items()):
                _v = _v.replace(f"${{{_ek}}}", _ev).replace(f"${_ek}", _ev)
            _cfg[_k.strip()] = _v

# ── Core settings ──
BASE_DIR      = _cfg["BASE_DIR"]
CROP_NAME     = _cfg["CROP_NAME"]
CROP_PREFIX   = _cfg["CROP_PREFIX"]
THREADS       = int(_cfg.get("THREADS", "4"))

# ── Input files ──
VCF_INPUT     = os.path.join(BASE_DIR, "pop.vcf.gz")
FILTERED_BED  = os.path.join(BASE_DIR, f"02_QC_Filtering/{CROP_PREFIX}_filtered")

# ── Output directories ──
SUMMARY_DIR     = os.path.join(BASE_DIR, "01_Summary_Stats")
QC_DIR          = os.path.join(BASE_DIR, "02_QC_Filtering")
PCA_DIR         = os.path.join(BASE_DIR, "03_Population_Genetics/pca")
DIVERSITY_DIR   = os.path.join(BASE_DIR, "03_Population_Genetics/diversity")
DISTANCE_DIR    = os.path.join(BASE_DIR, "03_Population_Genetics/distance")
ADMIXTURE_DIR   = os.path.join(BASE_DIR, "03_Population_Genetics/admixture")
KINSHIP_DIR     = os.path.join(BASE_DIR, "03_Population_Genetics/kinship_ibd")
PHYLO_DIR       = os.path.join(BASE_DIR, "03_Population_Genetics/phylogeny")

VIS_DIR         = os.path.join(BASE_DIR, "04_Visualizations")
VIS_PCA         = os.path.join(VIS_DIR, "PCA_NoMetadata")
VIS_PCA_NOLABEL = os.path.join(VIS_DIR, "PCA_NoLabel")
VIS_ADMIXTURE   = os.path.join(VIS_DIR, "Admixture_NoMetadata")
VIS_PHYLO       = os.path.join(VIS_DIR, "Phylogeny")
VIS_PHYLO_NM    = os.path.join(VIS_DIR, "Phylogeny_NoMetadata")
VIS_FINGERPRINT = os.path.join(VIS_DIR, "Fingerprint")
VIS_KINSHIP     = os.path.join(VIS_DIR, "Kinship_IBD")
VIS_SNP_QC      = os.path.join(VIS_DIR, "SNP_QC")

LD_PRUNE_DIR    = os.path.join(BASE_DIR, "04_DNA_Fingerprinting")
FINGERPRINT_DIR = os.path.join(BASE_DIR, "05_DNA_Fingerprinting")
TABLE_DIR       = os.path.join(BASE_DIR, "tables")
SIM_TABLE_DIR   = os.path.join(TABLE_DIR, "similarity")

# ── Company / external data (may not exist) ──
COMPANY_DATA_DIR  = _cfg.get("COMPANY_DATA_DIR", "")
COMPANY_MAP_STATS = _cfg.get("COMPANY_MAP_STATS", "")
COMPANY_SNP_STATS = _cfg.get("COMPANY_SNP_STATS", "")

# ── Matplotlib defaults ──
PLOT_DEFAULTS = {
    "font.family":       "DejaVu Sans",
    "savefig.dpi":       300,
    "figure.facecolor":  "white",
    "axes.facecolor":    "#FAFAFA",
    "axes.labelweight":  "bold",
    "axes.titleweight":  "bold",
    "axes.labelsize":    12,
    "axes.titlesize":    14,
    "xtick.labelsize":   10,
    "ytick.labelsize":   10,
}
