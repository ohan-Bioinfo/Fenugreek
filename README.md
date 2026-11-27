# Fenugreek (*Trigonella foenum-graecum*) diversity panel: DNA fingerprinting reference and pipeline

This repository holds two things for a 25-accession fenugreek panel:
- **per-accession fingerprint pages**, which are what the QR codes on the accession labels open;
- **the analysis pipeline** that produced them, from whole-genome resequencing VCF to fingerprint.

The panel has 20 Saudi landraces, 4 named cultivars from Egypt and Yemen, and 1 accession without passport data.

**Live site:** https://ohan-bioinfo.github.io/Fenugreek/

Each accession page shows:
- the passport record (gene-bank code, country, collection site, region, source);
- the genetic lineage;
- the DNA fingerprint at 43 SNP markers, its closest relative in the panel, and its QR code.

![DNA fingerprint overview](figures/fingerprint_overview.png)

## Contents

| Path | Description |
|---|---|
| `index.html` | Searchable index of all 25 accessions |
| `Fen*.html` | One page per accession: passport record, lineage, 43-marker fingerprint, closest accession, QR code |
| `fingerprints.csv` | The full 25 × 43 fingerprint matrix (IUPAC codes; `N` = no call) |
| `markers.csv` | The 43 markers: ID, pseudochromosome, position, major/minor allele, call rate, MAF, PIC |
| `qr/Fen*_qr.png` | QR codes pointing at each accession page |
| `figures/` | Fingerprint overview, barcodes, workflow, sequencing/mapping, SNP filtering, population structure |
| `pipeline/` | Scripts and documentation, from raw VCF to fingerprint ([`pipeline/PIPELINE.md`](pipeline/PIPELINE.md)) |

## Panel at a glance

- **Accessions:** 25, one plant each.
- **Sequencing:** whole-genome resequencing, DNBSEQ-T7 PE150, about 8 Gb per accession.
- **Reference:** reads were aligned to the *T. corniculata* assembly GCA_047302345.1, because no public *T. foenum-graecum* reference exists. All marker coordinates refer to that assembly.
- **SNP set:** 3,474 high-confidence SNPs after a filter designed for a self-pollinating crop.
  - It masks unbalanced heterozygous calls and removes sites with excess heterozygosity, an artefact of cross-species mapping.
  - Median inbreeding coefficient F = 0.86.
- **Fingerprint panel:** 43 LD-independent SNPs on all 8 pseudochromosomes (2–9 per chromosome); mean MAF 0.32, mean PIC 0.32.
  - Eight markers already separate all 300 accession pairs.
  - With the full panel, every pair differs at 5 or more markers.
  - Probability of identity: 3.9 × 10⁻¹¹.
  - **No duplicates.** The highest pairwise identity is 0.952 (Fen8 – Fen10) over 3,474 SNPs.
- **Population structure:** two lineages (FST = 0.64).
  - **L1:** a genetically narrow Central Saudi lineage.
  - **L2:** a south-western lineage shared with the Egyptian cultivars Giza-1 and Giza-30 and the Yemeni cultivar Jabali.
  - Fen5 and Fen6 are admixed.

![Genetic structure](figures/genetic_structure.png)

## Notes

The pages are entirely self-contained (no external CSS, JavaScript or fonts), so they render offline and from any host. The QR codes encode the page URL; the fingerprint string itself is shown on each page and in `fingerprints.csv`.

Phenotypic data and the manuscript are not included in this repository.
