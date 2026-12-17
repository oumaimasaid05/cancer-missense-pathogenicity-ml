"""
Baseline model: logistic regression, evaluated two ways.

  1. Random split  (WRONG here) - variants of the same gene fall in both sets
  2. Gene-wise split (CORRECT)  - every gene is entirely in train or in test

The gap between the two is the point of this script.

Usage:
    python scripts/07_baseline.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

IN_FILE = Path("data/processed/model_table.tsv")
OUT_FILE = Path("results/baseline_metrics.csv")
SEED = 42

NOT_FEATURES = {"VariationID", "GeneSymbol", "label", "aa_ref", "aa_alt", "hgvs"}

df = pd.read_csv(IN_FILE, sep="\t")
features = [c for c in df.columns if c not in NOT_FEATURES]

X = df[features].to_numpy(dtype=float)
y = df["label"].to_numpy()
groups = df["GeneSymbol"].to_numpy()

print(f"{len(df)} variants, {len(features)} features, {len(set(groups))} genes")
print(f"Class balance: {y.mean():.1%} pathogenic\n")


def make_model():
    """Imputation and scaling live INSIDE the pipeline, so they are fitted
    on the training fold only and never see the test fold."""
    return Pipeline([
        ("impute", SimpleImputer(strategy="median")),
        ("scale", StandardScaler()),
        ("clf", LogisticRegression(max_iter=2000, class_weight="balanced",
                                   random_state=SEED)),
    ])


def evaluate(splitter, name, use_groups):
    rocs, prs = [], []
    split = (splitter.split(X, y, groups) if use_groups
             else splitter.split(X, y))
    for tr, te in split:
        model = make_model().fit(X[tr], y[tr])
        p = model.predict_proba(X[te])[:, 1]
        rocs.append(roc_auc_score(y[te], p))
        prs.append(average_precision_score(y[te], p))
    print(f"{name}")
    print(f"  ROC-AUC {np.mean(rocs):.3f} +/- {np.std(rocs):.3f}")
    print(f"  PR-AUC  {np.mean(prs):.3f} +/- {np.std(prs):.3f}")
    print(f"  per fold ROC: {[round(v, 3) for v in rocs]}\n")
    return {"split": name, "roc_auc": np.mean(rocs), "roc_std": np.std(rocs),
            "pr_auc": np.mean(prs), "pr_std": np.std(prs)}


rows = [
    evaluate(StratifiedKFold(5, shuffle=True, random_state=SEED),
             "Random 5-fold split (optimistic, leaks gene identity)", False),
    evaluate(GroupKFold(5), "Gene-wise 5-fold split (honest)", True),
]

pd.DataFrame(rows).to_csv(OUT_FILE, index=False)

gap = rows[0]["roc_auc"] - rows[1]["roc_auc"]
print(f"Optimism from splitting on variants instead of genes: {gap:+.3f} ROC-AUC")

# which genes are hardest when held out entirely
print("\nPer-gene performance when that gene is the held-out test set:")
gkf = GroupKFold(5)
per_gene = []
for tr, te in gkf.split(X, y, groups):
    model = make_model().fit(X[tr], y[tr])
    p = model.predict_proba(X[te])[:, 1]
    y_te, g_te = y[te], groups[te]
    for g in np.unique(g_te):
        m = g_te == g
        if len(np.unique(y_te[m])) == 2 and m.sum() >= 10:
            per_gene.append({"gene": g, "n": int(m.sum()),
                             "roc_auc": roc_auc_score(y_te[m], p[m])})
pg = pd.DataFrame(per_gene).sort_values("roc_auc")
print(pg.to_string(index=False))
