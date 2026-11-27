# Pipeline: from VCF to fingerprint barcodes

Set `BASE_DIR`, `CROP_NAME`, `CROP_PREFIX` and `THREADS` in `scripts/config.sh`. The scripts run in this order:

| # | Script | What it does |
|---|---|---|
| 0 | (check) | Identify the reference by matching the VCF `##contig` lengths against NCBI (`datasets summary genome taxon <genus>`) |
| 1 | `36_strict_snpset_geno_iter3.sh` | SNP filter for a selfing crop (bcftools), then calls step 2 |
| 2 | `31_iter2_genetics_twopass.sh` | Two-pass PLINK QC; PCA, IBS distance, LD pruning, ADMIXTURE K = 2–10 |
| 3 | `38_admixture_multiseed_geno3.sh` | ADMIXTURE K = 2–8 × 10 seeds, to choose K by stability |
| 4 | `37_popgen_strict_geno3.R` | Lineage assignment (K = 2), diversity, FST, AMOVA, NJ tree |
| 5 | `45_fingerprint_panel_geno3.py` | Design the fingerprint panel, then report its discrimination, probability of identity and a duplicate screen |
| 6 | `23_fingerprint_barcodes.py` | Barcode cards, offline QR codes and the combined barcode figure |
| 7 | `48_build_accession_site.py` | This website: accession pages, index, `fingerprints.csv`, `markers.csv`, URL QR codes |

## Step 1: SNP filtering for a self-pollinating crop

```text
bcftools  PASS biallelic SNPs
          DP < 3 or GQ < 10                              -> genotype missing
          het with alt-allele fraction < 0.2 or > 0.8    -> genotype missing
          site heterozygous fraction >= 0.1              -> site removed
PLINK     SNPs first: --geno 0.3 --maf 0.05 ; then samples: --mind 0.4
```

This removes false heterozygous calls caused by mapping to a related-species reference (collapsed paralogues).

## Step 5: fingerprint panel

1. **Candidates:** chromosome SNPs with call rate ≥ 0.8, MAF ≥ 0.15 and heterozygous fraction ≤ 0.05.
2. **LD pruning:** PLINK `--indep-pairwise 50 10 0.2`.
3. **Selection:** greedy forward selection maximising the number of accession pairs that differ at 3 or more markers, with PIC as the tie-breaker. The rest of the panel is filled by PIC, rotating over chromosomes.
4. **Outputs:** per-marker MAF, PIC and probability of identity (PI); the discrimination curve; pairwise identity; duplicates flagged at identity ≥ 0.98.

Do not select a panel with `head -n N` of a `prune.in` file: it takes SNPs in file order, all from the first chromosome.

## Steps 6–7: barcodes and site

```bash
FP_RAW=05_DNA_Fingerprinting/Iter-3/panel.raw FP_BP=05_DNA_Fingerprinting/Iter-3/panel_basepairs.csv \
FP_OUT=05_DNA_Fingerprinting/Iter-3/barcodes python3 scripts/23_fingerprint_barcodes.py
python3 scripts/48_build_accession_site.py --out <repo_dir> --base-url https://ohan-bioinfo.github.io/Fenugreek/
```

PLINK `.raw` counts the minor allele, so the cards label genotypes as homozygous major/minor.

## Software

bcftools 1.19 · PLINK v1.9.0-b.7.7 · ADMIXTURE 1.3.0 · R 4.4.3 (adegenet, hierfstat, poppr, ape) · Python 3 (pandas, numpy, matplotlib, qrcode, Pillow)
