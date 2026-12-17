"""
Merge the amino-acid features with the annotation features into one model table.

Usage:
    python scripts/06_build_model_table.py
"""
from pathlib import Path

import pandas as pd

AA_FILE = Path("data/processed/features_aa.tsv")
ANNOT_FILE = Path("data/processed/features_annot.tsv")
OUT_FILE = Path("data/processed/model_table.tsv")

ID_COLS = ["VariationID", "GeneSymbol", "label"]

aa = pd.read_csv(AA_FILE, sep="\t")
an = pd.read_csv(ANNOT_FILE, sep="\t")

# keep the identifiers once, from the aa table
an = an.drop(columns=[c for c in ["GeneSymbol", "label", "hgvs"] if c in an.columns])

df = aa.merge(an, on="VariationID", how="inner", validate="one_to_one")
print(f"Merged: {len(aa)} aa rows + {len(an)} annot rows -> {len(df)} variants")

# drop columns that are entirely empty (e.g. GERP, which never returned)
empty = [c for c in df.columns if df[c].isna().all()]
if empty:
    print(f"Dropped all-empty columns: {empty}")
    df = df.drop(columns=empty)

# flag missingness before any imputation: "no score" can itself be informative
for col in ["sift_score", "sift4g_score", "polyphen_hdiv", "polyphen_hvar"]:
    if col in df.columns:
        df[f"{col}_missing"] = df[col].isna().astype(int)

# columns that must never be used as model inputs
DROP_FROM_FEATURES = set(ID_COLS) | {"aa_ref", "aa_alt", "hgvs"}
feature_cols = [c for c in df.columns if c not in DROP_FROM_FEATURES]

banned = [c for c in feature_cols
          if any(b in c.lower() for b in
                 ["revel", "alphamissense", "cadd", "clinpred",
                  "bayesdel", "vest4", "metarnn", "clinvar", "clnsig"])]
assert not banned, f"benchmark predictor leaked into features: {banned}"

df.to_csv(OUT_FILE, sep="\t", index=False)

print(f"\nWrote {OUT_FILE}: {len(df)} variants, {len(feature_cols)} features")
print("\nFeatures:")
for c in feature_cols:
    miss = df[c].isna().mean()
    print(f"  {c:26s} missing {miss:5.1%}")

print("\nClass balance:", df["label"].value_counts().to_dict())
print(f"Genes: {df['GeneSymbol'].nunique()}")
