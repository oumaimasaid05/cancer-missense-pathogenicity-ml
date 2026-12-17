"""
Two stress tests of the baseline model.

  A. Ablation      - how much of the performance comes from allele frequency?
  B. Rare subset   - how well does it do on variants where frequency is useless?

Usage:
    python scripts/08_stress_test.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

IN_FILE = Path("data/processed/model_table.tsv")
OUT_FILE = Path("results/stress_test.csv")
SEED = 42

NOT_FEATURES = {"VariationID", "GeneSymbol", "label", "aa_ref", "aa_alt", "hgvs"}
FREQ = ["gnomad_af", "log_af", "gnomad_ac", "gnomad_hom", "af_missing"]

df = pd.read_csv(IN_FILE, sep="\t")
all_feats = [c for c in df.columns if c not in NOT_FEATURES]
y = df["label"].to_numpy()
groups = df["GeneSymbol"].to_numpy()


def model():
    return Pipeline([
        ("impute", SimpleImputer(strategy="median")),
        ("scale", StandardScaler()),
        ("clf", LogisticRegression(max_iter=2000, class_weight="balanced",
                                   random_state=SEED)),
    ])


def cv_predict(feats):
    """Out-of-fold predictions under the gene-wise split."""
    X = df[feats].to_numpy(dtype=float)
    oof = np.zeros(len(df))
    for tr, te in GroupKFold(5).split(X, y, groups):
        oof[te] = model().fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
    return oof


rows = []
sets = {
    "all features": all_feats,
    "without frequency": [f for f in all_feats if f not in FREQ],
    "frequency only": [f for f in all_feats if f in FREQ],
}
preds = {}
for name, feats in sets.items():
    oof = cv_predict(feats)
    preds[name] = oof
    r, p = roc_auc_score(y, oof), average_precision_score(y, oof)
    rows.append({"experiment": f"A: {name}", "n": len(df),
                 "roc_auc": round(r, 3), "pr_auc": round(p, 3)})
    print(f"A. {name:20s} ROC-AUC {r:.3f}   PR-AUC {p:.3f}   ({len(feats)} features)")

# B. restrict evaluation to rare variants, where frequency cannot help
rare = df["af_missing"] == 1
if "gnomad_af" in df.columns:
    rare = rare | (df["gnomad_af"] < 1e-4)
print(f"\nRare variants (absent from gnomAD or AF < 0.0001): {rare.sum()} "
      f"of {len(df)} ({rare.mean():.1%})")
print(f"  of which pathogenic: {y[rare].mean():.1%}")

for name, oof in preds.items():
    sub = oof[rare.to_numpy()]
    ysub = y[rare.to_numpy()]
    if len(np.unique(ysub)) < 2:
        print(f"B. {name}: only one class present, skipped")
        continue
    r, p = roc_auc_score(ysub, sub), average_precision_score(ysub, sub)
    rows.append({"experiment": f"B: {name} (rare only)", "n": int(rare.sum()),
                 "roc_auc": round(r, 3), "pr_auc": round(p, 3)})
    print(f"B. {name:20s} ROC-AUC {r:.3f}   PR-AUC {p:.3f}")

pd.DataFrame(rows).to_csv(OUT_FILE, index=False)
print(f"\nWrote {OUT_FILE}")
