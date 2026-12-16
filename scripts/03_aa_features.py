"""
Compute amino-acid substitution features from the filtered ClinVar table.

These features need no external annotation: they come from the reference and
alternate amino acids parsed in step 01.

Usage:
    python scripts/03_aa_features.py
"""
import math
from pathlib import Path

import pandas as pd

IN_FILE = Path("data/processed/clinvar_filtered.tsv")
OUT_FILE = Path("data/processed/features_aa.tsv")

# three-letter to one-letter code
THREE_TO_ONE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}

# Grantham (1974): composition, polarity, molecular volume
GRANTHAM_CPV = {
    "A": (0.00, 8.1, 31.0),  "R": (0.65, 10.5, 124.0), "N": (1.33, 11.6, 56.0),
    "D": (1.38, 13.0, 54.0), "C": (2.75, 5.5, 55.0),   "Q": (0.89, 10.5, 85.0),
    "E": (0.92, 12.3, 83.0), "G": (0.74, 9.0, 3.0),    "H": (0.58, 10.4, 96.0),
    "I": (0.00, 5.2, 111.0), "L": (0.00, 4.9, 111.0),  "K": (0.33, 11.3, 119.0),
    "M": (0.00, 5.7, 105.0), "F": (0.00, 5.2, 132.0),  "P": (0.39, 8.0, 32.5),
    "S": (1.42, 9.2, 32.0),  "T": (0.71, 8.6, 61.0),   "W": (0.13, 5.4, 170.0),
    "Y": (0.20, 6.2, 136.0), "V": (0.00, 5.9, 84.0),
}
ALPHA, BETA, GAMMA, RHO = 1.833, 0.1018, 0.000399, 50.723

# Kyte-Doolittle hydropathy
HYDROPATHY = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

CHARGE = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.5}
POLAR = set("STYNQCDEKRH")
AROMATIC = set("FWY")


def grantham(a, b):
    """Grantham chemical distance between two amino acids (0-215)."""
    ca, pa, va = GRANTHAM_CPV[a]
    cb, pb, vb = GRANTHAM_CPV[b]
    return RHO * math.sqrt(
        ALPHA * (ca - cb) ** 2 + BETA * (pa - pb) ** 2 + GAMMA * (va - vb) ** 2
    )


df = pd.read_csv(IN_FILE, sep="\t")

df["aa_ref"] = df["ref_aa"].map(THREE_TO_ONE)
df["aa_alt"] = df["alt_aa"].map(THREE_TO_ONE)

unknown = df["aa_ref"].isna() | df["aa_alt"].isna()
if unknown.any():
    print(f"Dropped {unknown.sum()} rows with unrecognised amino acids")
    df = df[~unknown].copy()

# --- features -------------------------------------------------------------
df["grantham"] = [grantham(a, b) for a, b in zip(df["aa_ref"], df["aa_alt"])]

df["hydropathy_ref"] = df["aa_ref"].map(HYDROPATHY)
df["hydropathy_alt"] = df["aa_alt"].map(HYDROPATHY)
df["hydropathy_delta"] = df["hydropathy_alt"] - df["hydropathy_ref"]
df["hydropathy_absdelta"] = df["hydropathy_delta"].abs()

df["charge_ref"] = df["aa_ref"].map(CHARGE).fillna(0.0)
df["charge_alt"] = df["aa_alt"].map(CHARGE).fillna(0.0)
df["charge_delta"] = df["charge_alt"] - df["charge_ref"]
df["charge_flip"] = (
    (df["charge_ref"] * df["charge_alt"] < 0)
    | ((df["charge_ref"] == 0) != (df["charge_alt"] == 0))
).astype(int)

df["volume_ref"] = df["aa_ref"].map(lambda x: GRANTHAM_CPV[x][2])
df["volume_alt"] = df["aa_alt"].map(lambda x: GRANTHAM_CPV[x][2])
df["volume_delta"] = df["volume_alt"] - df["volume_ref"]
df["volume_absdelta"] = df["volume_delta"].abs()

df["polarity_change"] = (
    df["aa_ref"].isin(POLAR) != df["aa_alt"].isin(POLAR)
).astype(int)
df["aromatic_change"] = (
    df["aa_ref"].isin(AROMATIC) != df["aa_alt"].isin(AROMATIC)
).astype(int)

# structurally special residues
df["involves_proline"] = ((df["aa_ref"] == "P") | (df["aa_alt"] == "P")).astype(int)
df["involves_glycine"] = ((df["aa_ref"] == "G") | (df["aa_alt"] == "G")).astype(int)
df["loses_cysteine"] = (df["aa_ref"] == "C").astype(int)

KEEP = [
    "VariationID", "GeneSymbol", "protein_pos", "aa_ref", "aa_alt", "label",
    "grantham", "hydropathy_ref", "hydropathy_alt", "hydropathy_delta",
    "hydropathy_absdelta", "charge_ref", "charge_alt", "charge_delta",
    "charge_flip", "volume_ref", "volume_alt", "volume_delta",
    "volume_absdelta", "polarity_change", "aromatic_change",
    "involves_proline", "involves_glycine", "loses_cysteine",
]
out = df[KEEP]
out.to_csv(OUT_FILE, sep="\t", index=False)

# --- report ---------------------------------------------------------------
print(f"Wrote {OUT_FILE} with {len(out)} variants and {len(KEEP) - 6} features\n")

num = ["grantham", "hydropathy_absdelta", "volume_absdelta"]
summary = out.groupby("label")[num].mean().round(2)
summary.index = summary.index.map({0: "benign", 1: "pathogenic"})
print("Mean by class:")
print(summary.to_string())

print("\nShare of variants with the flag set (by class):")
flags = ["charge_flip", "polarity_change", "involves_proline",
         "involves_glycine", "loses_cysteine"]
fs = out.groupby("label")[flags].mean().round(3)
fs.index = fs.index.map({0: "benign", 1: "pathogenic"})
print(fs.to_string())
