#!/usr/bin/env python3
"""
48 — Static accession site for the fenugreek fingerprint panel (GitHub Pages target of the QR codes).

Adapted from the Sorghum builder (Sorghum/Iter-5/Plnk/review3/scripts/build_accession_site.py) so the two
crops look and behave the same:
    index.html          searchable table of all 25 accessions
    Fen1.html ...       one page per accession: passport record, lineage, 43-marker fingerprint, closest accession
    fingerprints.csv    25 x 43 fingerprint matrix (IUPAC codes)
    markers.csv         the 43 markers (chromosome, position, alleles, MAF, PIC, call rate)
    qr/FenN_qr.png      QR code pointing at the accession page (--base-url)
Everything is self-contained (no external CSS/JS/fonts), so pages render offline and from any host.

Inputs: 05_DNA_Fingerprinting/Iter-3 (script 45), 03_Population_Genetics/Iter-3 (lineages, script 37),
        02_QC_Filtering/Iter-3 (F, missingness), METADATA_CLEANED.csv (passport). No phenotype data.
Run   : python3 scripts/48_build_accession_site.py --out <dir> --base-url https://ohan-bioinfo.github.io/Fenugreek/
"""
from __future__ import annotations

import argparse
import csv
import html
from pathlib import Path

import pandas as pd
import qrcode

BASE = Path(__file__).resolve().parent.parent
FP = BASE / "05_DNA_Fingerprinting" / "Iter-3"
PG = BASE / "03_Population_Genetics" / "Iter-3"
QC = BASE / "02_QC_Filtering" / "Iter-3"

BASE_COLOUR = {"A": "#2E8B57", "C": "#1F6FB4", "G": "#E8871A", "T": "#C0392B"}
IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("CG"): "S", frozenset("AT"): "W",
         frozenset("GT"): "K", frozenset("AC"): "M"}
HET_CODES = set("RYSWKM")
NAMES = {"Fen20": "Giza-1", "Fen21": "Giza-30", "Fen22": "Jabali", "Fen28": "Yemeni"}
SITE_FIX = {"المدينة المنورة - مزرعة فرج الصاعدي": "Al-Madinah", "jazan": "Jazan", "Jizan 1": "Jazan",
            "Al-Qaseem": "Al-Qassim", "Al-Qassim 1": "Al-Qassim", "Al-Qassim 2": "Al-Qassim", "Al-Qassim 3": "Al-Qassim"}

CSS = """
*{box-sizing:border-box}
body{margin:0;padding:0;font-family:Arial,Helvetica,sans-serif;font-size:15px;
     line-height:1.5;color:#1a1a1a;background:#f4f5f7}
.wrap{max-width:860px;margin:0 auto;padding:16px}
header{background:#1F6FB4;color:#fff;padding:18px 16px}
header .wrap{padding:0}
h1{margin:0;font-size:22px}
h2{font-size:17px;margin:26px 0 10px;padding-bottom:6px;border-bottom:2px solid #d8dbe0}
.sub{opacity:.9;font-size:14px;margin-top:4px}
.card{background:#fff;border:1px solid #dfe2e7;border-radius:8px;padding:14px 16px;margin:14px 0}
table{border-collapse:collapse;width:100%}
th,td{text-align:left;padding:7px 9px;border-bottom:1px solid #e6e8ec;vertical-align:top}
th{width:42%;color:#4a4f57;font-weight:bold}
.big{font-size:30px;font-weight:bold;letter-spacing:.5px}
.fp{font-family:"DejaVu Sans Mono",Consolas,monospace;font-size:14px;word-break:break-all;
    background:#f7f8fa;border:1px solid #e2e5ea;border-radius:6px;padding:10px}
.grid{display:flex;flex-wrap:wrap;gap:2px;margin-top:8px}
.cell{width:17px;height:22px;border-radius:2px;color:#fff;font-size:10px;font-weight:bold;
      display:flex;align-items:center;justify-content:center}
.legend{display:flex;flex-wrap:wrap;gap:12px;margin-top:10px;font-size:13px;align-items:center}
.chip{display:inline-block;width:13px;height:13px;border-radius:3px;margin-right:5px;
      vertical-align:-2px;border:1px solid #b9bec6}
a{color:#1F6FB4}
.back{display:inline-block;margin-top:20px}
footer{color:#6b7079;font-size:13px;margin:26px 0 40px}
input[type=search]{width:100%;padding:10px;font-size:16px;border:1px solid #c8ccd3;border-radius:6px}
.hint{color:#6b7079;font-size:13px;margin:6px 0 0}
.qr{width:150px;height:150px;image-rendering:pixelated}
@media(max-width:520px){.cell{width:14px;height:19px;font-size:9px}th{width:50%}}
"""


def esc(x) -> str:
    return html.escape(str(x))


def page(title: str, body: str, subtitle: str = "") -> str:
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)}</title><style>{CSS}</style></head>
<body>
<header><div class="wrap"><h1>{esc(title)}</h1>
{f'<div class="sub">{subtitle}</div>' if subtitle else ''}</div></header>
<div class="wrap">{body}</div>
</body></html>
"""


def to_iupac(gt: str) -> str:
    a, _, b = str(gt).partition("/")
    if a in ("N", "") or b in ("N", ""):
        return "N"
    return a if a == b else IUPAC.get(frozenset(a + b), "N")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--base-url", default="https://ohan-bioinfo.github.io/Fenugreek/")
    ap.add_argument("--doi", default="", help="optional DOI or archive URL to cite on every page")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True); (out / "qr").mkdir(exist_ok=True)
    base_url = a.base_url if a.base_url.endswith("/") else a.base_url + "/"

    meta = pd.read_csv(BASE / "METADATA_CLEANED.csv").set_index("Accession")
    lin = pd.read_csv(PG / "popgen" / "lineage_assignment.csv").set_index("Accession")
    bp = pd.read_csv(FP / "panel_basepairs.csv", index_col=0)
    mk = pd.read_csv(FP / "panel_snp_stats.csv").set_index("snp").loc[list(bp.columns)].rename_axis("snp").reset_index()
    bim = pd.read_csv(FP / "panel.bim", sep=r"\s+", header=None, names=["chr", "id", "cm", "pos", "a1", "a2"]).set_index("id")
    het = pd.read_csv(QC / "het_check.het", sep=r"\s+").set_index("IID")
    imiss = pd.read_csv(QC / "fenugreek_filtered.imiss", sep=r"\s+").set_index("IID")
    ident = pd.read_csv(FP / "pairwise_identity_all3474.csv", index_col=0)
    n_mk = len(mk)
    mk["marker"] = [f"FG{i + 1:02d}" for i in range(n_mk)]
    mk["alleles"] = [f"{bim.loc[s, 'a2']}/{bim.loc[s, 'a1']}" for s in mk.snp]   # major/minor
    order = sorted(bp.index, key=lambda x: int(x.replace("Fen", "")))
    fp = {acc: [to_iupac(bp.loc[acc, s]) for s in mk.snp] for acc in order}

    def site(acc):
        s = str(meta.loc[acc, "Collection Site"])
        if acc == "Fen16":
            return "Unknown (no passport data)"
        return SITE_FIX.get(s, s)

    def source(acc):
        s = str(meta.loc[acc, "Source or Donor Name"])
        return "Not recorded" if acc == "Fen16" else s

    cite = f'<p>Full dataset and methods: <a href="{esc(a.doi)}">{esc(a.doi)}</a></p>' if a.doi else ""

    for acc in order:
        codes = fp[acc]
        cells = []
        for code, (_, m) in zip(codes, mk.iterrows()):
            tip = f"{m['marker']} chr{m['chr']}:{m['pos']}  {m['alleles']}  {code}"
            if code in BASE_COLOUR:
                bg, fg, txt = BASE_COLOUR[code], "#fff", code
            elif code in HET_CODES:
                bg, fg, txt = "#ffffff", "#333", code
            else:
                bg, fg, txt = "#c9ced6", "#fff", "N"
            cells.append(f'<div class="cell" style="background:{bg};color:{fg};border:1px solid #b9bec6" '
                         f'title="{esc(tip)}">{esc(txt)}</div>')
        n_het = sum(c in HET_CODES for c in codes); n_mis = sum(c == "N" for c in codes)
        others = ident.loc[acc].drop(acc).sort_values(ascending=False)
        near, near_v = others.index[0], others.iloc[0]
        name = NAMES.get(acc, "")
        title_extra = f" ({name})" if name else ""
        L = lin.loc[acc]
        lin_txt = {"L1": "L1 (Central Saudi lineage)", "L2": "L2 (south-western / Egyptian-Yemeni lineage)",
                   "admixed": "admixed L1 &times; L2"}[L.Lineage]
        url = f"{base_url}{acc}.html"
        qr = qrcode.QRCode(error_correction=qrcode.constants.ERROR_CORRECT_M, box_size=10, border=2)
        qr.add_data(url); qr.make(fit=True)
        qr.make_image(fill_color="black", back_color="white").save(out / "qr" / f"{acc}_qr.png")

        body = f"""
<div class="card"><div class="big">{esc(acc)}{esc(title_extra)}</div>
<div class="hint">Gene-bank accession {esc(meta.loc[acc, 'Accession Bank ID'])}</div></div>

<h2>Accession record</h2>
<div class="card"><table>
<tr><th>Accession</th><td>{esc(acc)}{esc(title_extra)}</td></tr>
<tr><th>Gene-bank accession</th><td>{esc(meta.loc[acc, 'Accession Bank ID'])}</td></tr>
<tr><th>Species</th><td><i>Trigonella foenum-graecum</i> L.</td></tr>
<tr><th>Country</th><td>{esc(meta.loc[acc, 'Collection Country'])}</td></tr>
<tr><th>Collection site</th><td>{esc(site(acc))}</td></tr>
<tr><th>Region</th><td>{esc(meta.loc[acc, 'Region'])}</td></tr>
<tr><th>Source</th><td>{esc(source(acc))}</td></tr>
<tr><th>Genetic lineage (ADMIXTURE K = 2)</th><td>{lin_txt}</td></tr>
<tr><th>Ancestry proportion (L2)</th><td>{L.Q_L2:.2f}</td></tr>
</table></div>

<h2>DNA fingerprint &mdash; {n_mk} SNP markers</h2>
<div class="card">
<div class="grid">{''.join(cells)}</div>
<div class="legend">
<span><span class="chip" style="background:#2E8B57"></span>A</span>
<span><span class="chip" style="background:#1F6FB4"></span>C</span>
<span><span class="chip" style="background:#E8871A"></span>G</span>
<span><span class="chip" style="background:#C0392B"></span>T</span>
<span><span class="chip" style="background:#fff"></span>heterozygous (R Y S W K M)</span>
<span><span class="chip" style="background:#c9ced6"></span>no call</span>
</div>
<p class="hint">Markers FG01&ndash;FG{n_mk:02d} ordered by pseudochromosome and position
(<i>T. corniculata</i> GCA_047302345.1 coordinates). Hover a cell for the marker details.</p>
</div>

<h2>Fingerprint string</h2>
<div class="card"><div class="fp">{esc(''.join(codes))}</div>
<p class="hint">{n_mk} characters, one per marker, in marker order.</p></div>

<h2>Genotyping summary</h2>
<div class="card"><table>
<tr><th>Fingerprint markers called</th><td>{n_mk - n_mis} of {n_mk} ({100 * (n_mk - n_mis) / n_mk:.1f}%)</td></tr>
<tr><th>Heterozygous markers</th><td>{n_het} of {n_mk}</td></tr>
<tr><th>Whole-panel call rate</th><td>{100 * (1 - imiss.loc[acc, 'F_MISS']):.1f}% of 3,474 SNPs</td></tr>
<tr><th>Inbreeding coefficient F</th><td>{het.loc[acc, 'F']:.3f}</td></tr>
<tr><th>Most similar accession</th><td><a href="{esc(near)}.html">{esc(near)}{esc(' (' + NAMES[near] + ')' if near in NAMES else '')}</a>
    &mdash; genotype identity {near_v:.3f} over 3,474 SNPs (no accession pair is a duplicate)</td></tr>
</table></div>

<h2>QR code</h2>
<div class="card"><img class="qr" alt="QR code linking to this page" src="qr/{esc(acc)}_qr.png">
<p class="hint">Points to <a href="{esc(url)}">{esc(url)}</a></p></div>

<a class="back" href="index.html">&larr; All {len(order)} accessions</a>
<footer><p><i>Trigonella foenum-graecum</i> (fenugreek) panel &mdash; {len(order)} accessions, 3,474 high-confidence SNPs;
fingerprint panel of {n_mk} markers.</p>{cite}</footer>
"""
        sub = f"{esc(meta.loc[acc, 'Region'])} &middot; {esc(site(acc))} &middot; lineage {esc(L.Lineage)}"
        (out / f"{acc}.html").write_text(page(f"Accession {acc}{title_extra}", body, sub), encoding="utf-8")

    rows = "".join(
        f'<tr><td><a href="{x}.html"><b>{esc(x)}</b></a>{esc(" (" + NAMES[x] + ")" if x in NAMES else "")}</td>'
        f'<td>{esc(meta.loc[x, "Accession Bank ID"])}</td><td>{esc(meta.loc[x, "Region"])}</td>'
        f'<td>{esc(site(x))}</td><td>{esc(lin.loc[x, "Lineage"])}</td></tr>' for x in order)
    idx = f"""
<div class="card">
<input type="search" id="q" placeholder="Filter by accession, gene-bank code, region or lineage&hellip;"
       oninput="var v=this.value.toLowerCase();
       document.querySelectorAll('#t tbody tr').forEach(function(r){{
         r.style.display = r.innerText.toLowerCase().indexOf(v)>-1 ? '' : 'none';}});">
<p class="hint">{len(order)} accessions. Each page shows the accession record and its {n_mk}-marker DNA fingerprint.</p>
</div>
<div class="card"><table id="t">
<thead><tr><th style="width:auto">Accession</th><th style="width:auto">Gene-bank code</th>
<th style="width:auto">Region</th><th style="width:auto">Collection site</th><th style="width:auto">Lineage</th></tr></thead>
<tbody>{rows}</tbody></table></div>
<div class="card"><table>
<tr><th>Fingerprint panel</th><td>{n_mk} LD-independent SNPs on all 8 pseudochromosomes</td></tr>
<tr><th>Discrimination</th><td>every accession pair differs at &ge; 5 markers; 8 markers already separate all 300 pairs</td></tr>
<tr><th>Probability of identity</th><td>3.9 &times; 10<sup>-11</sup></td></tr>
<tr><th>Duplicates</th><td>none (highest pairwise identity 0.952, Fen8 &ndash; Fen10)</td></tr>
</table></div>
<p><a href="fingerprints.csv">fingerprints.csv</a> &middot; <a href="markers.csv">markers.csv</a> &middot;
<a href="https://github.com/ohan-Bioinfo/Fenugreek">pipeline and source</a></p>
<footer><p>Pages are self-contained and work offline. Coordinates refer to the
<i>T. corniculata</i> reference GCA_047302345.1 used for read alignment.</p>{cite}</footer>
"""
    (out / "index.html").write_text(page("Fenugreek (Trigonella foenum-graecum) diversity panel", idx,
                                         f"{len(order)} accessions - DNA fingerprinting reference"), encoding="utf-8")

    with (out / "fingerprints.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["Accession", "Name", "Genebank_Code", "Region", "Lineage_K2"]
                   + [f"{m.marker}_chr{m.chr}_{m.pos}" for m in mk.itertuples()])
        for x in order:
            w.writerow([x, NAMES.get(x, ""), meta.loc[x, "Accession Bank ID"], meta.loc[x, "Region"],
                        lin.loc[x, "Lineage"]] + fp[x])
    mk_out = mk.rename(columns={"snp": "SNP_ID", "chr": "Chromosome", "pos": "Position"})
    mk_out[["marker", "SNP_ID", "Chromosome", "Position", "alleles", "call_rate", "MAF", "PIC",
            "selected_in_minimal_set"]].round(4).to_csv(out / "markers.csv", index=False)
    total = sum(f.stat().st_size for f in out.rglob("*") if f.is_file())
    print(f"Wrote {len(order)} accession pages + index + fingerprints.csv + markers.csv + {len(order)} QR codes -> {out} ({total / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
