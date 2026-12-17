#!/usr/bin/env bash
#
# Full pipeline: ClinVar download -> filtered dataset -> features -> models.
# Run from the repository root with the vep-ml environment active.
#
set -euo pipefail

RAW="data/raw/variant_summary.txt.gz"

if [[ ! -f "$RAW" ]]; then
    echo "Missing $RAW"
    echo "Download it first:"
    echo "  wget -P data/raw https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
    exit 1
fi

mkdir -p data/processed results figures

echo "== 1/9  filtering ClinVar =="
python scripts/01_filter_clinvar.py "$RAW"

echo "== 2/9  filtering cascade counts =="
python scripts/09_filtering_funnel.py

echo "== 3/9  VCF export =="
python scripts/02_make_vcf.py

echo "== 4/9  amino-acid features =="
python scripts/03_aa_features.py

echo "== 5/9  annotation (MyVariant.info, requires network) =="
python scripts/05_annotate.py

echo "== 6/9  building model table =="
python scripts/06_build_model_table.py

echo "== 7/9  baseline model =="
python scripts/07_baseline.py

echo "== 8/9  ablation and rare-variant stress test =="
python scripts/08_stress_test.py

echo "== 9/9  model comparison and interpretation =="
python scripts/10_compare.py
python scripts/11_interpret.py

echo
echo "Done. Results in results/, figures in figures/."
