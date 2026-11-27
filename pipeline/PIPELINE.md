# Fenugreek pipeline: from resequencing VCF to DNA fingerprint

![Workflow](../figures/workflow.png)

The pipeline is crop-agnostic: set `BASE_DIR`, `CROP_NAME`, `CROP_PREFIX` and `THREADS` in `scripts/config.sh`. Paths to the shared figure-style module (`pubstyle.py`) and to the local ECharts build are absolute in a few plotting scripts; edit them for your system.

## 0. Inputs

| Input | Notes |
|---|---|
| Provider VCF | Joint-genotyped (Sentieon Haplotyper and GVCFtyper) with provider hard filters: QD < 2, FS > 30, SOR > 3, MQ < 40, MQRankSum < −3, ReadPosRankSum < −3. Genotypes with DP < 2 or GQ < 10 were set to missing; sites kept with call rate ≥ 0.7 and MAF ≥ 0.05. |
| Passport | `METADATA_CLEANED.csv`: accession, bank ID, country, collection site, region, source |

**Identify the reference first.** VCF headers often name it only as `ref.fa`. Match the `##contig` lengths against NCBI:

```bash
bcftools view -h pop.vcf.gz | grep '^##contig' | sed 's/.*ID=\([^,]*\),length=\([0-9]*\).*/\1 \2/' | sort -k2,2nr > vcf_len.txt
datasets summary genome taxon "Trigonella" --as-json-lines      # candidate assemblies
datasets summary genome accession GCA_047302345.1 --report sequence --as-json-lines   # compare lengths
```

For fenugreek, all 282 sequences matched *T. corniculata* GCA_047302345.1, a different species from the samples.

## 1. Sequencing and alignment QC (provider statistics)

| Metric | Mean (range) |
|---|---|
| Clean data per accession | 8.06 Gb (6.65–11.86) |
| Q30 | 93.3 % |
| Mapped / properly paired | 78.5 % / 58.7 % |
| Reference covered at ≥ 1× / ≥ 4× | 38.9 % / 17.8 % |

The low proper-pair rate and low coverage are the signature of mapping to a congeneric reference.

![Sequencing and mapping](../figures/sequencing_mapping.png)

## 2. Heterozygosity check and SNP filtering for a selfing crop: `36_strict_snpset_geno_iter3.sh`

Every accession was one plant of a self-pollinating species, yet the provider SNPs gave F < 0 for all samples:
- 30 % of sites were heterozygous in at least 80 % of samples;
- heterozygous read ratios were skewed.

These are collapsed paralogues, not real heterozygosity. The script applies these filters:

```text
bcftools: PASS biallelic SNPs
          DP < 3 or GQ < 10                                  -> genotype missing
          het with alt-allele fraction < 0.2 or > 0.8        -> genotype missing
          site heterozygous fraction >= 0.1                  -> site removed
PLINK (two-pass, 31_iter2_genetics_twopass.sh):
          SNPs first: --geno 0.3 --maf 0.05 ; then samples: --mind 0.4
          -> 3,474 SNPs, 25 samples, median F = 0.86
```

Script 31 also runs PCA, the IBS distance matrix, LD pruning and ADMIXTURE (K = 2–10). For inbred crops, use IBS rather than PLINK IBD (PI_HAT), because IBD assumes an outbred population.

![SNP filtering](../figures/snp_filtering.png)

## 3. Population structure and diversity

| Script | What |
|---|---|
| `38_admixture_multiseed_geno3.sh` | ADMIXTURE K = 2–8 × 10 seeds. Choose K by mean CV and stability across seeds; a single run can mislead. |
| `37_popgen_strict_geno3.R` | Ho, He, FIS and % polymorphic by group; Weir–Cockerham FST with bootstrap CIs; AMOVA (individuals as units); DAPC BIC; bootstrapped NJ tree (Prevosti distance). Uses adegenet, hierfstat, poppr, ape. |
| `39_manuscript_genetics_figure.py` | PCA, NJ tree, ADMIXTURE and choice-of-K figure |

## 4. DNA fingerprinting

### `45_fingerprint_panel_geno3.py`: genome-balanced core panel

1. Candidates: SNPs on the pseudochromosomes with call rate ≥ 0.8, MAF ≥ 0.15 and heterozygous fraction ≤ 0.05.
2. LD pruning with PLINK `--indep-pairwise 50 10 0.2`.
3. Greedy forward selection maximising the number of accession pairs that differ at 3 or more markers. PIC breaks ties. The rest of the panel is then filled by PIC, rotating over chromosomes.
4. Outputs: per-marker MAF, PIC and PI; the discrimination curve; cumulative probability of identity; pairwise identity on all SNPs and on the panel; a duplicate screen (identity ≥ 0.98).

> Avoid selecting a panel with `head -n N` of a `prune.in` file: it takes SNPs in file order, all from the first chromosome.

### `23_fingerprint_barcodes.py`: barcode cards and QR codes

Run with `FP_RAW=panel.raw FP_BP=panel_basepairs.csv FP_OUT=barcodes/`. PLINK `.raw` counts the minor allele, so genotypes are labelled homozygous major/minor.

### `48_build_accession_site.py`: the site in this repository

```bash
python3 scripts/48_build_accession_site.py --out <repo_dir> --base-url https://ohan-bioinfo.github.io/Fenugreek/
```

### Figures

`46_export_echarts_data.py` and `echarts/` build the fingerprint overview figure, using Apache ECharts 6.1.0 server-side rendering (Node) to SVG, then CairoSVG to PNG/PDF.

![Fingerprint barcodes](../figures/fingerprint_barcodes.png)

## Software

| Tool | Version |
|---|---|
| bcftools | 1.19 |
| PLINK | v1.9.0-b.7.7 |
| ADMIXTURE | 1.3.0 |
| R | 4.4.3 (adegenet 2.1.11, hierfstat 0.5.11, poppr 2.9.8, ape 5.8.1, vegan 2.7.3) |
| Python 3 | pandas 2.3.2, numpy, scipy 1.16.2, matplotlib 3.10.1, Biopython 1.85, qrcode 8.2, CairoSVG 2.9.1 |
| Node.js | 18 with Apache ECharts 6.1.0 |

All tools are run with 55 threads where supported (`THREADS` in `config.sh`).
