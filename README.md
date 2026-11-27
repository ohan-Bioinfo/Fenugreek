# Fenugreek (*Trigonella foenum-graecum*): DNA fingerprint barcodes and pipeline

Per-accession DNA fingerprint pages, barcode cards and QR codes for a 25-accession fenugreek panel, together with the code that produces them from a resequencing VCF.

**Live site:** https://ohan-bioinfo.github.io/Fenugreek/

![Fingerprint barcodes](barcodes/Fingerprint_wall.png)

## Contents

| Path | Description |
|---|---|
| `index.html` | Searchable index of all 25 accessions |
| `Fen*.html` | One page per accession: passport record, lineage, 43-marker fingerprint, closest accession, QR code |
| `fingerprints.csv` | 25 × 43 fingerprint matrix (IUPAC codes; `N` = no call) |
| `markers.csv` | The 43 markers: ID, chromosome, position, major/minor allele, call rate, MAF, PIC |
| `qr/Fen*_qr.png` | QR codes linking to each accession page |
| `barcodes/Fen*_fingerprint_card.png` | Barcode card per accession; its QR code carries the full fingerprint string, so it works offline |
| `barcodes/Fingerprint_wall.png` | All 25 barcodes stacked |
| `barcodes/fingerprint_strings.csv` | Compact 0/1/2/N strings and the QR payloads |
| `pipeline/` | Code, from VCF to fingerprint, barcodes and site ([`pipeline/PIPELINE.md`](pipeline/PIPELINE.md)) |

## Fingerprint panel

- **Markers:** 43 LD-independent SNPs covering all 8 pseudochromosomes.
- **Discrimination:** 8 markers separate all 300 accession pairs; on the full panel, every pair differs at 5 or more markers.
- **Probability of identity:** 3.9 × 10⁻¹¹.
- **Duplicates:** none.
- **Coordinates:** relative to the *T. corniculata* assembly GCA_047302345.1, which was used for read alignment.

Pages are self-contained (no external CSS, JavaScript or fonts) and render offline.
