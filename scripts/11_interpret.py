"""
What did the model learn?

  1. Logistic regression coefficients (direction and size of each effect)
  2. SHAP values for XGBoost (non-linear feature attribution)
  3. Worked examples: individual variants explained

Models here are fitted on the full dataset. These plots describe what the
model learned, not how well it generalises; the generalisation estimates
come from the gene-wise cross-validation in scripts 07, 08 and 10.

Usage:
    python scripts/11_interpret.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shap
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier

MODEL_TABLE = Path("data/processed/model_table.tsv")
SEED = 42
NOT_FEATURES = {"VariationID", "GeneSymbol", "label", "aa_ref", "aa_alt", "hgvs"}

df = pd.read_csv(MODEL_TABLE, sep="\t")
features = [c for c in df.columns if c not in NOT_FEATURES]
X = df[features].to_numpy(dtype=float)
y = df["label"].to_numpy()

# ---------------------------------------------------- 1. LR coefficients
lr = Pipeline([
    ("impute", SimpleImputer(strategy="median")),
    ("scale", StandardScaler()),
    ("clf", LogisticRegression(max_iter=2000, class_weight="balanced",
                               random_state=SEED)),
]).fit(X, y)

coefs = pd.DataFrame({
    "feature": features,
    "coefficient": lr.named_steps["clf"].coef_[0],
})
coefs["abs"] = coefs["coefficient"].abs()
coefs = coefs.sort_values("abs", ascending=False).drop(columns="abs")
coefs.to_csv("results/lr_coefficients.csv", index=False)

print("Logistic regression coefficients (features standardised).")
print("Positive pushes towards pathogenic, negative towards benign.\n")
print(coefs.head(15).to_string(index=False))

top = coefs.head(15).iloc[::-1]
plt.figure(figsize=(7, 6))
plt.barh(top["feature"], top["coefficient"],
         color=["#1D9E75" if v < 0 else "#D85A30" for v in top["coefficient"]])
plt.axvline(0, color="0.5", linewidth=0.8)
plt.xlabel("Coefficient (standardised features)")
plt.title("Logistic regression: direction of each effect")
plt.tight_layout()
plt.savefig("figures/lr_coefficients.png", dpi=150)
plt.close()

# ---------------------------------------------------- 2. SHAP for XGBoost
xgb = XGBClassifier(
    n_estimators=400, max_depth=4, learning_rate=0.05,
    subsample=0.8, colsample_bytree=0.8,
    scale_pos_weight=(y == 0).sum() / (y == 1).sum(),
    eval_metric="logloss", random_state=SEED, n_jobs=-1,
).fit(X, y)

explainer = shap.TreeExplainer(xgb)
sv = explainer(X)
sv.feature_names = features

plt.figure()
shap.plots.beeswarm(sv, max_display=15, show=False)
plt.title("SHAP: how each feature moves individual predictions")
plt.tight_layout()
plt.savefig("figures/shap_summary.png", dpi=150, bbox_inches="tight")
plt.close()

plt.figure()
shap.plots.bar(sv, max_display=15, show=False)
plt.title("SHAP: mean absolute impact")
plt.tight_layout()
plt.savefig("figures/shap_importance.png", dpi=150, bbox_inches="tight")
plt.close()

mean_abs = pd.DataFrame({
    "feature": features,
    "mean_abs_shap": np.abs(sv.values).mean(axis=0),
}).sort_values("mean_abs_shap", ascending=False)
mean_abs.to_csv("results/shap_importance.csv", index=False)

print("\nSHAP importance (XGBoost), top 15:")
print(mean_abs.head(15).to_string(index=False))

# ---------------------------------------------------- 3. worked examples
p = xgb.predict_proba(X)[:, 1]
cases = {
    "confident_pathogenic": int(np.argmax(np.where(y == 1, p, -1))),
    "confident_benign": int(np.argmin(np.where(y == 0, p, 2))),
    "worst_mistake": int(np.argmax(np.abs(p - y))),
}
print("\nWorked examples:")
for name, i in cases.items():
    row = df.iloc[i]
    print(f"  {name:22s} {row['GeneSymbol']} {row['aa_ref']}{int(row['protein_pos'])}"
          f"{row['aa_alt']}  true={int(row['label'])}  predicted={p[i]:.3f}")
    plt.figure()
    shap.plots.waterfall(sv[i], max_display=10, show=False)
    plt.tight_layout()
    plt.savefig(f"figures/shap_{name}.png", dpi=150, bbox_inches="tight")
    plt.close()

print("\nWrote figures/ and results/")
