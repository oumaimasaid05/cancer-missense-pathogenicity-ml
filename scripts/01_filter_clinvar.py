"""
Step 1 of the pipeline: filter ClinVar variant_summary.txt.gz down to
high-confidence missense variants in a panel of cancer-predisposition genes,
labelled pathogenic (1) or benign (0).

Usage:
    python scripts/01_filter_clinvar.py data/raw/variant_summary.txt.gz
"""
import sys
import re
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------- settings
INPUT = sys.argv[1] if len(sys.argv) > 1 else "data/raw/variant_summary.txt.gz"
OUT_DIR = Path("data/processed")
RES_DIR = Path("results")

GENE_PANEL = [
    "BRCA1", "BRCA2", "TP53", "PTEN", "MLH1", "MSH2", "MSH6", "PMS2",
    "ATM", "CHEK2", "PALB2", "APC", "CDH1", "STK11", "RAD51C", "RAD51D",
    "BRIP1", "BARD1", "NF1", "VHL", "RET", "MUTYH",
]

# >= 2 review stars
GOOD_REVIEW = {
    "criteria provided, multiple submitters, no conflicts",  # 2 stars
    "reviewed by expert panel",                              # 3 stars
    "practice guideline",                                    # 4 stars
}

PATHOGENIC = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
BENIGN = {"Benign", "Likely benign", "Benign/Likely benign"}

COLUMNS = [
    "VariationID", "Type", "Name", "GeneSymbol", "ClinicalSignificance",
    "Assembly", "Chromosome", "PositionVCF", "ReferenceAlleleVCF",
    "AlternateAlleleVCF", "ReviewStatus",
]

# missense = p.Xxx123Yyy, where Yyy is a different amino acid and not a stop
MISSENSE_RE = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")


def parse_missense(name):
    """Return (ref_aa, position, alt_aa) for a true missense change, else None."""
    m = MISSENSE_RE.search(str(name))
    if not m:
        return None
    ref, pos, alt = m.group(1), int(m.group(2)), m.group(3)
    if ref == alt or "Ter" in (ref, alt):
        return None
    return ref, pos, alt


# ---------------------------------------------------------------- filtering
header = pd.read_csv(INPUT, sep="\t", nrows=0).columns.str.lstrip("#")
missing = [c for c in COLUMNS if c not in header]
if missing:
    sys.exit(f"These columns are missing from the ClinVar file: {missing}")

kept = []
for chunk in pd.read_csv(INPUT, sep="\t", dtype=str, chunksize=500_000,
                         low_memory=False):
    chunk.columns = chunk.columns.str.lstrip("#")
    chunk = chunk[COLUMNS]
    chunk = chunk[
        (chunk["Assembly"] == "GRCh38")
        & (chunk["Type"] == "single nucleotide variant")
        & (chunk["GeneSymbol"].isin(GENE_PANEL))
        & (chunk["ReviewStatus"].isin(GOOD_REVIEW))
        & (chunk["ClinicalSignificance"].isin(PATHOGENIC | BENIGN))
    ]
    kept.append(chunk)

df = pd.concat(kept, ignore_index=True)

# keep true missense changes only, and split the protein change into columns
parsed = df["Name"].apply(parse_missense)
df = df[parsed.notna()].copy()
df[["ref_aa", "protein_pos", "alt_aa"]] = pd.DataFrame(
    parsed.dropna().tolist(), index=df.index
)

df["label"] = df["ClinicalSignificance"].isin(PATHOGENIC).astype(int)
df = df.drop_duplicates(subset="VariationID")

# ---------------------------------------------------------------- outputs
OUT_DIR.mkdir(parents=True, exist_ok=True)
RES_DIR.mkdir(parents=True, exist_ok=True)

df.to_csv(OUT_DIR / "clinvar_filtered.tsv", sep="\t", index=False)

per_gene = (
    df.groupby(["GeneSymbol", "label"]).size().unstack(fill_value=0)
    .reindex(columns=[0, 1], fill_value=0)
    .rename(columns={0: "benign", 1: "pathogenic"})
)
per_gene["total"] = per_gene.sum(axis=1)
per_gene = per_gene.sort_values("total", ascending=False)
per_gene.to_csv(RES_DIR / "counts_per_gene.tsv", sep="\t")

print(f"Variants kept: {len(df)}")
print(df["label"].map({1: "pathogenic", 0: "benign"}).value_counts().to_string())
print("\nPer gene:")
print(per_gene.to_string())

