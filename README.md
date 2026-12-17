# Missense Variant Pathogenicity Prediction in Cancer Genes

Predicting whether a missense variant in a cancer-predisposition gene is
pathogenic or benign, using population frequency, evolutionary conservation
and amino-acid substitution properties.

## Motivation

In 22 well-studied cancer-predisposition genes, **45.6% of the ClinVar entries
that pass quality review have no agreed clinical interpretation** — they are
variants of uncertain significance (VUS) or have conflicting classifications.
A patient carrying one of these receives no actionable answer. This project
builds an interpretable model from first-principles evidence and asks how far
that evidence alone can go.

## Data

**Source:** ClinVar `variant_summary.txt.gz`, downloaded 16 December 2026 from
<https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/>

**Gene panel (22):** BRCA1, BRCA2, TP53, PTEN, MLH1, MSH2, MSH6, PMS2, ATM,
CHEK2, PALB2, APC, CDH1, STK11, RAD51C, RAD51D, BRIP1, BARD1, NF1, VHL, RET,
MUTYH

### Filtering cascade

| Step | Rows remaining | Removed | Kept |
|---|---:|---:|---:|
| All rows in ClinVar | 9,364,263 | | |
| GRCh38 only | 4,648,340 | 4,715,923 | 49.6% |
| Single nucleotide variants | 4,295,841 | 352,499 | 92.4% |
| In the 22-gene panel | 142,162 | 4,153,679 | 3.3% |
| Review status ≥ 2 stars | 58,038 | 84,124 | 40.8% |
| Pathogenic or benign (no VUS) | 31,597 | 26,441 | 54.4% |
| True missense change | 2,519 | 29,078 | 8.0% |
| Deduplicated by VariationID | **2,519** | 0 | 100% |

Only variants reviewed by multiple independent submitters without conflict
(2 stars), by an expert panel (3 stars), or by practice guideline (4 stars)
were retained, so the labels reflect agreement rather than a single opinion.

**Final dataset:** 2,519 variants — 1,653 pathogenic, 866 benign — across
22 genes. Per-gene counts in [`results/counts_per_gene.tsv`](results/counts_per_gene.tsv).

## Features

37 features in two groups, kept in **separate files** so that predictors
trained on ClinVar can never be used as model inputs.

### Evidence features (used for training)

| Group | Features |
|---|---|
| Population frequency | gnomAD exome allele frequency, allele count, homozygote count, log10(AF), absent-from-gnomAD flag |
| Conservation | phyloP (100-way vertebrate, 470-way mammalian, 17-way primate), phastCons, SiPhy |
| Alignment-based prediction | SIFT, SIFT4G, PolyPhen-2 (HumDiv and HumVar) |
| Amino-acid substitution | Grantham distance, Kyte-Doolittle hydropathy change, charge change and flip, residue volume change, polarity change, aromaticity change, proline/glycine involvement, cysteine loss |
| Missingness | Indicator flags for each score that could be absent |

### Benchmark predictors (never used for training)

REVEL, AlphaMissense, CADD, ClinPred, BayesDel, VEST4, MetaRNN — all
machine-learning predictors trained on curated pathogenic variant sets that
overlap ClinVar. Using them as inputs would mean learning their opinions
rather than the underlying biology. They are reserved for comparison.

Annotation retrieved from [MyVariant.info](https://myvariant.info), which
aggregates dbNSFP, gnomAD and CADD. The `dbnsfp.clinvar` block, which
contains the clinical classification itself, is never requested, and two
assertions in the pipeline fail loudly if any ClinVar-derived or benchmark
field reaches the feature table.

## Avoiding leakage

Three distinct leakage risks were addressed:

1. **Direct label leakage.** `dbnsfp.clinvar.clnsig` is the exact field used
   to build the labels. Excluded at the request level.
2. **Indirect leakage through trained predictors.** REVEL and AlphaMissense
   were trained on ClinVar-derived data. Held out as benchmarks.
3. **Gene-identity leakage.** Several genes are almost entirely one class
   (NF1: 292 pathogenic / 17 benign; CDH1: 76 benign / 15 pathogenic). With a
   random split, a model can memorise gene-level priors instead of learning
   variant-level biology. All evaluation uses `GroupKFold` grouped by gene,
   so every gene is wholly in training or wholly in test.

## Results

Logistic regression with median imputation and standardisation, fitted inside
the cross-validation loop so that no test-fold information influences
preprocessing.

### Effect of the splitting strategy

| Split | ROC-AUC | PR-AUC |
|---|---|---|
| Random 5-fold (optimistic) | 0.978 ± 0.008 | 0.986 ± 0.007 |
| **Gene-wise 5-fold (reported)** | **0.964 ± 0.014** | **0.971 ± 0.023** |

Splitting on variants rather than genes inflates ROC-AUC by 0.014. The
modest size of this gap indicates that the features generalise to genes the
model has not seen.

### Feature ablation and rare-variant stress test

All figures below are pooled out-of-fold predictions under the gene-wise
split. "Rare" means absent from gnomAD or AF < 0.0001 (2,172 variants, 86.2%
of the dataset), where allele frequency carries little discriminating power.

| Feature set | All variants | Rare only |
|---|---|---|
| All 37 features | 0.970 | 0.954 |
| Without frequency features | 0.926 | 0.925 |
| Frequency features only | 0.850 | 0.757 |

Three observations:

- Frequency contributes about 0.044 ROC-AUC, so it matters but does not
  carry the model.
- The non-frequency features are **unchanged** on rare variants
  (0.926 → 0.925): they describe the variant itself, not how common it is.
- Frequency alone **degrades sharply** on rare variants (0.850 → 0.757),
  confirming that it acts as a shortcut which fails precisely on the
  clinically interesting cases.

Hardest gene when held out entirely: CDH1 (ROC-AUC 0.875), which is also the
most class-imbalanced towards benign.

*Note: 0.970 (pooled out-of-fold) and 0.964 (mean across folds) are two valid
summaries of the same cross-validation; the latter is reported as the headline
figure because it carries a fold-to-fold standard deviation.*

## Limitations

- **The benchmark is easier than the clinical problem.** Restricting to
  high-confidence, non-conflicting ClinVar entries enriches the benign class
  for common polymorphisms and the pathogenic class for ultra-rare variants.
  Reported performance will exceed what the model achieves on genuine VUS.
- **86% of the dataset already qualifies as rare**, so the rare-variant
  subset is not a sharply distinct population. The frequency-only degradation
  is the more convincing evidence of frequency acting as a shortcut.
- **Class imbalance** (65.6% pathogenic) reflects submission bias to ClinVar,
  not the true proportion of harmful missense variants.
- **22 genes only.** Generalisation to genes outside cancer predisposition is
  untested.
- GERP++ could not be retrieved through the API and was dropped; conservation
  remains covered by phyloP, phastCons and SiPhy.

## Reproducing

```bash
conda env create -f environment.yml
conda activate vep-ml
wget -P data/raw https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
bash run_pipeline.sh
```

ClinVar is updated monthly, so a later download will yield slightly different
counts.

## Pipeline

| Script | Purpose |
|---|---|
| `01_filter_clinvar.py` | Filter ClinVar to high-confidence missense variants |
| `02_make_vcf.py` | Export VCF |
| `03_aa_features.py` | Amino-acid substitution features |
| `04_probe_api.py`, `04b_probe_keys.py` | Inspect the annotation API response |
| `05_annotate.py` | Retrieve annotations; split evidence from benchmarks |
| `06_build_model_table.py` | Merge feature tables, add missingness flags |
| `07_baseline.py` | Logistic regression, random vs gene-wise split |
| `08_stress_test.py` | Feature ablation and rare-variant evaluation |
| `09_filtering_funnel.py` | Filtering cascade counts |

## References

Landrum MJ et al. ClinVar: improvements to accessing data. *Nucleic Acids
Research* 2020;48(D1):D835–D844.

Grantham R. Amino acid difference formula to help explain protein evolution.
*Science* 1974;185(4154):862–864.

Kyte J, Doolittle RF. A simple method for displaying the hydropathic character
of a protein. *Journal of Molecular Biology* 1982;157(1):105–132.
