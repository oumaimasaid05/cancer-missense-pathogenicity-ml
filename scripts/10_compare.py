"""
Compare models against each other and against published predictors.

Models (trained on evidence features only, gene-wise CV):
    logistic regression, random forest, XGBoost

Benchmarks (not trained here; scores looked up):
    REVEL, AlphaMissense, CADD, ClinPred, BayesDel, VEST4, MetaRNN

Usage:
    python scripts/10_compare.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score, roc_curve
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier

MODEL_TABLE = Path("data/processed/model_table.tsv")
BENCH_TABLE = Path("data/processed/benchmarks.tsv")
OUT_CSV = Path("results/model_comparison.csv")
OUT_FIG = Path("figures/roc_comparison.png")
SEED = 42

NOT_FEATURES = {"VariationID", "GeneSymbol", "label", "aa_ref", "aa_alt", "hgvs"}

df = pd.read_csv(MODEL_TABLE, sep="\t")
bench = pd.read_csv(BENCH_TABLE, sep="\t")

features = [c for c in df.columns if c not in NOT_FEATURES]
X = df[features].to_numpy(dtype=float)
y = df["label"].to_numpy()
groups = df["GeneSymbol"].to_numpy()
print(f"{len(df)} variants, {len(features)} features, {len(set(groups))} genes\n")

MODELS = {
    "Logistic regression": Pipeline([
        ("impute", SimpleImputer(strategy="median")),
        ("scale", StandardScaler()),
        ("clf", LogisticRegression(max_iter=2000, class_weight="balanced",
                                   random_state=SEED)),
    ]),
    "Random forest": Pipeline([
        ("impute", SimpleImputer(strategy="median")),
        ("clf", RandomForestClassifier(n_estimators=500, min_samples_leaf=3,
                                       class_weight="balanced_subsample",
                                       n_jobs=-1, random_state=SEED)),
    ]),
    # XGBoost handles NaN natively, so no imputer
    "XGBoost": XGBClassifier(
        n_estimators=400, max_depth=4, learning_rate=0.05,
        subsample=0.8, colsample_bytree=0.8,
        scale_pos_weight=(y == 0).sum() / (y == 1).sum(),
        eval_metric="logloss", random_state=SEED, n_jobs=-1,
    ),
}

FREQ = ["gnomad_af", "log_af", "gnomad_ac", "gnomad_hom", "af_missing"]
no_freq = [i for i, f in enumerate(features) if f not in FREQ]

oof = {}
for name, model in MODELS.items():
    p = np.zeros(len(df))
    for tr, te in GroupKFold(5).split(X, y, groups):
        m = model.fit(X[tr], y[tr])
        p[te] = m.predict_proba(X[te])[:, 1]
    oof[name] = p
    print(f"{name:22s} ROC-AUC {roc_auc_score(y, p):.3f}  "
          f"PR-AUC {average_precision_score(y, p):.3f}")

# same model, frequency features removed: directly comparable to REVEL/CADD
p = np.zeros(len(df))
Xn = X[:, no_freq]
for tr, te in GroupKFold(5).split(Xn, y, groups):
    p[te] = MODELS["Logistic regression"].fit(Xn[tr], y[tr]).predict_proba(Xn[te])[:, 1]
oof["Logistic regression (no frequency)"] = p
print(f"{'LR without frequency':22s} ROC-AUC {roc_auc_score(y, p):.3f}  "
      f"PR-AUC {average_precision_score(y, p):.3f}")

# --- benchmarks -----------------------------------------------------------
bench = bench.set_index("VariationID").reindex(df["VariationID"]).reset_index()
BENCH_COLS = ["revel", "alphamissense", "cadd_phred", "clinpred",
              "bayesdel", "vest4", "metarnn"]
BENCH_COLS = [c for c in BENCH_COLS if c in bench.columns]

print("\nBenchmark predictors (each on the variants it covers):")
for c in BENCH_COLS:
    v = bench[c].to_numpy(dtype=float)
    ok = ~np.isnan(v)
    if ok.sum() < 50 or len(np.unique(y[ok])) < 2:
        print(f"  {c:16s} insufficient coverage ({ok.sum()})")
        continue
    print(f"  {c:16s} ROC-AUC {roc_auc_score(y[ok], v[ok]):.3f}  "
          f"coverage {ok.mean():.1%}")

# fair comparison: variants where every benchmark has a score
have_all = np.ones(len(df), dtype=bool)
for c in BENCH_COLS:
    have_all &= ~bench[c].isna().to_numpy()
print(f"\nCommon subset where every predictor has a score: "
      f"{have_all.sum()} ({have_all.mean():.1%})")

rows, curves = [], {}
for name, p in oof.items():
    rows.append({"predictor": name, "trained_here": True,
                 "roc_auc": round(roc_auc_score(y[have_all], p[have_all]), 3),
                 "pr_auc": round(average_precision_score(y[have_all], p[have_all]), 3)})
    curves[name] = p[have_all]
for c in BENCH_COLS:
    v = bench[c].to_numpy(dtype=float)[have_all]
    rows.append({"predictor": c, "trained_here": False,
                 "roc_auc": round(roc_auc_score(y[have_all], v), 3),
                 "pr_auc": round(average_precision_score(y[have_all], v), 3)})
    curves[c] = v

table = pd.DataFrame(rows).sort_values("roc_auc", ascending=False)
table.to_csv(OUT_CSV, index=False)
print("\nFair comparison on the common subset:")
print(table.to_string(index=False))

# --- figure ---------------------------------------------------------------
y_sub = y[have_all]
plt.figure(figsize=(7, 6))
for name, scores in curves.items():
    fpr, tpr, _ = roc_curve(y_sub, scores)
    auc = roc_auc_score(y_sub, scores)
    mine = name in oof
    plt.plot(fpr, tpr, linewidth=2.2 if mine else 1.2,
             linestyle="-" if mine else "--",
             label=f"{name} ({auc:.3f})")
plt.plot([0, 1], [0, 1], color="0.7", linewidth=0.8)
plt.xlabel("False positive rate")
plt.ylabel("True positive rate")
plt.title(f"Gene-wise cross-validation, n={have_all.sum()}")
plt.legend(loc="lower right", fontsize=8)
plt.tight_layout()
OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
plt.savefig(OUT_FIG, dpi=150)
print(f"\nWrote {OUT_CSV} and {OUT_FIG}")
