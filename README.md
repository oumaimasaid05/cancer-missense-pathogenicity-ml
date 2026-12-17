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

### Comparison with published predictors

All predictors evaluated on the 2,447 variants (97.1%) where every tool
returns a score. Models trained here use gene-wise cross-validated
out-of-fold predictions.

| Predictor | Trained here | Uses allele frequency | ROC-AUC | PR-AUC |
|---|---|---|---|---|
| ClinPred | | yes | 0.980 | 0.985 |
| MetaRNN | | yes | 0.975 | 0.984 |
| **Logistic regression** | yes | yes | **0.972** | 0.980 |
| **Random forest** | yes | yes | **0.972** | 0.983 |
| **XGBoost** | yes | yes | 0.968 | 0.980 |
| BayesDel (add_af) | | yes | 0.966 | 0.980 |
| AlphaMissense | | no | 0.962 | 0.979 |
| VEST4 | | no | 0.954 | 0.970 |
| **Logistic regression (no frequency)** | yes | no | **0.930** | 0.955 |
| REVEL | | no | 0.927 | 0.957 |
| CADD | | no | 0.926 | 0.945 |

![ROC comparison](figures/roc_comparison.png)

The ranking separates almost exactly along one axis: **every predictor that
takes population allele frequency as an input scores 0.966 or above, and
every predictor that does not scores 0.962 or below.** BayesDel is published
in two variants, with and without allele frequency, which indicates the
authors regarded this distinction as material.

This reframes the apparent result. The models trained here do not outperform
REVEL or CADD because they are better models; they have access to an input
those tools do not use, on a dataset where that input is unusually
discriminating. Removing the five frequency features places this project's
logistic regression at 0.930 — indistinguishable from REVEL (0.927) and CADD
(0.926), both of which are frequency-free and were trained on far more data.

Ensemble models gave no advantage over logistic regression (0.972 for random
forest, 0.968 for XGBoost), which suggests the signal in these features is
close to linear at this dataset size.

**Circularity favours the published predictors.** Several of the benchmark
tools were trained on ClinVar-derived variant sets, so an unknown share of the
variants used here to evaluate them may have appeared in their training data.
The models trained in this project never saw their own test variants, because
gene-wise cross-validation holds out entire genes. The comparison is therefore
conservative with respect to the models trained here, and the published
predictors' scores on this dataset should be read as an upper bound.

## Interpretation

Models in this section are fitted on the full dataset. These results describe
what the model learned; all generalisation estimates come from the gene-wise
cross-validation above.

### What drives the predictions

Logistic regression coefficients (standardised features) and SHAP values for
XGBoost agree on the ordering: population frequency first, then alignment-based
predictions (SIFT, PolyPhen-2), then conservation, then amino-acid chemistry.

![Logistic regression coefficients](figures/lr_coefficients.png)

![SHAP summary](figures/shap_summary.png)

In the SHAP beeswarm, the direction of every biological feature is correct:
low allele frequency, low SIFT scores, high PolyPhen scores and high
conservation all push predictions towards pathogenic. The 23 smallest features
together contribute a mean absolute SHAP of 1.40, comparable to `gnomad_af`
alone (1.73), so the model is not reducible to a single feature.

### Coefficient signs are not individually interpretable

Two coefficients appear biologically backwards, and both are artefacts of
correlated features rather than errors:

- `af_missing` has a **negative** coefficient (−0.96) although absence from
  gnomAD indicates rarity. When gnomAD has no record, `gnomad_af` is set to 0
  and `log_af` becomes log10(1e-8) = −8, the most extreme value in the column.
  With a coefficient of −3.32 this produces a very large push towards
  pathogenic; the negative `af_missing` coefficient partially offsets it. The
  two features encode the same fact, so the model distributes the effect
  between them.
- `polyphen_hdiv` (−0.24) and `polyphen_hvar` (+1.09) are two variants of the
  same tool and are highly correlated. Their combined effect is positive and
  correct; the individual split is arbitrary.

This is why SHAP was computed in addition to coefficients: it distributes
attribution across correlated features instead of assigning an arbitrary split.

### Known redundancies

`polyphen_hdiv_missing` and `polyphen_hvar_missing` are identical columns
(coefficient −0.283737 for both), because PolyPhen-2 returns both scores or
neither. One is redundant. It has no effect on the tree models and only splits
the coefficient in logistic regression, so it was retained rather than
re-running the full pipeline.

`protein_pos` ranks tenth by SHAP importance (0.30) despite having no general
biological meaning — amino-acid position 353 is not inherently more damaging
than position 200. The beeswarm shows no consistent directional pattern for it,
unlike the biological features. Gene-wise cross-validation prevents it from
leaking gene identity into held-out genes, but it is the first feature that
should be tested for removal.

### Worked examples

Individual predictions decomposed with SHAP. Note that `f(x)` in these plots is
on the log-odds scale; the probability is 1 / (1 + e^-f(x)).

| Variant | True label | Predicted |
|---|---|---|
| TP53 C135R | pathogenic | 1.000 |
| BRCA1 F486L | benign | 0.000 |
| CDH1 E353K | pathogenic | **0.172** |

**TP53 C135R** — every feature agrees: absent from gnomAD, SIFT 0 (maximum
damage), phyloP 9.3 across vertebrates, Grantham 179.5, PolyPhen 1.0, and a
hydropathy change of −7, the largest possible swing. A cysteine at a position
conserved across vertebrates, replaced by the most hydrophilic residue.

**BRCA1 F486L** — the reverse. The position is not conserved
(phastCons 0, phyloP −0.2, i.e. changing faster than neutral drift) and both
SIFT and PolyPhen call it tolerated. One display caveat: the SHAP plot labels
`gnomad_af` as `0` for this variant, but `gnomad_ac` is 70, meaning it was
observed 70 times in gnomAD. The true frequency is roughly 5e-5, which the plot
rounds to zero. The model treats this correctly as "observed in the
population"; only the printed label is misleading. The same label appears for
TP53 C135R, where the value is a true zero.

**CDH1 E353K — the informative failure.**

![SHAP for CDH1 E353K](figures/shap_worst_mistake.png)

Allele frequency was the **only** feature pushing towards pathogenic (+1.14).
Everything else pushed the other way: phastCons 0 (−1.31), phyloP mammalian
1.844 (−0.72), PolyPhen 0.038 (−0.48), SIFT4G 0.32 (−0.43), SIFT 0.25 (−0.25).

ClinVar lists this variant (rs876661091) as likely pathogenic for hereditary
diffuse gastric adenocarcinoma. It has a history of conflicting submitter
interpretations and was reclassified during the ClinGen CDH1 Variant Curation
Expert Panel's systematic review, which applied CDH1-specific ACMG/AMP criteria.
Its classification therefore rests on clinical and segregation evidence rather
than computational prediction — which is precisely why every in-silico feature
available to this model pointed the other way.

This is not specific to the model built here. SIFT and PolyPhen-2 both call this
variant tolerated, so any conservation- and alignment-based method would fail on
it. Some pathogenic missense variants act through mechanisms that
cross-species conservation does not capture — effects on splicing, protein
trafficking, or interaction surfaces that are not conserved. CDH1 was also the
hardest gene overall (ROC-AUC 0.875 when held out) and is the most
benign-skewed gene in the panel (76 benign, 15 pathogenic).

## Limitations

- **The benchmark is easier than the clinical problem.** Restricting to
  high-confidence, non-conflicting ClinVar entries enriches the benign class
  for common polymorphisms and the pathogenic class for ultra-rare variants.
  Reported performance will exceed what the model achieves on genuine VUS.
- **86% of the dataset already qualifies as rare**, so the rare-variant
  subset is not a sharply distinct population. The frequency-only degradation
  is the more convincing evidence of frequency acting as a shortcut.
- **Benchmark predictors may have seen these variants in training.** Their
  reported performance here is likely optimistic; the models trained in this
  project are evaluated strictly out-of-fold.
- **The benchmark comparison is confounded by allele frequency.** Because the benign class is enriched for common variants, any
  predictor using frequency is advantaged on this dataset in a way it
  would not be on genuine VUS.
- **Class imbalance** (65.6% pathogenic) reflects submission bias to ClinVar,
  not the true proportion of harmful missense variants.
- **`protein_pos` may be fitting noise.** It ranks tenth by SHAP importance
  but shows no consistent directional pattern and has no general biological
  interpretation.
- **One redundant feature.** `polyphen_hdiv_missing` and `polyphen_hvar_missing`
  are identical columns.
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
| `10_compare.py` | Model comparison against published predictors |
| `11_interpret.py` | Coefficients, SHAP values and worked examples |

## References

Landrum MJ et al. ClinVar: improvements to accessing data. *Nucleic Acids
Research* 2020;48(D1):D835–D844.

Grantham R. Amino acid difference formula to help explain protein evolution.
*Science* 1974;185(4154):862–864.

Kyte J, Doolittle RF. A simple method for displaying the hydropathic character
of a protein. *Journal of Molecular Biology* 1982;157(1):105–132.
