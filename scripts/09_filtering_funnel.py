"""
Count how many ClinVar rows survive each filtering step.

Produces the filtering cascade table for the README.

Usage:
    python scripts/09_filtering_funnel.py
"""
import re
from pathlib import Path

import pandas as pd

INPUT = "data/raw/variant_summary.txt.gz"
OUT_FILE = Path("results/filtering_funnel.csv")

GENE_PANEL = [
    "BRCA1", "BRCA2", "TP53", "PTEN", "MLH1", "MSH2", "MSH6", "PMS2",
    "ATM", "CHEK2", "PALB2", "APC", "CDH1", "STK11", "RAD51C", "RAD51D",
    "BRIP1", "BARD1", "NF1", "VHL", "RET", "MUTYH",
]
GOOD_REVIEW = {
    "criteria provided, multiple submitters, no conflicts",
    "reviewed by expert panel",
    "practice guideline",
}
PATHOGENIC = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
BENIGN = {"Benign", "Likely benign", "Benign/Likely benign"}
MISSENSE_RE = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")

STEPS = [
    "0. All rows in ClinVar",
    "1. GRCh38 only",
    "2. Single nucleotide variants",
    "3. In the 22-gene panel",
    "4. Review status >= 2 stars",
    "5. Pathogenic or benign (no VUS)",
    "6. True missense change",
    "7. Deduplicated by VariationID",
]
counts = dict.fromkeys(STEPS, 0)
seen_ids = set()


def is_missense(name):
    m = MISSENSE_RE.search(str(name))
    if not m:
        return False
    ref, alt = m.group(1), m.group(3)
    return ref != alt and "Ter" not in (ref, alt)


for chunk in pd.read_csv(INPUT, sep="\t", dtype=str, chunksize=500_000,
                         low_memory=False):
    chunk.columns = chunk.columns.str.lstrip("#")
    counts[STEPS[0]] += len(chunk)

    c = chunk[chunk["Assembly"] == "GRCh38"]
    counts[STEPS[1]] += len(c)

    c = c[c["Type"] == "single nucleotide variant"]
    counts[STEPS[2]] += len(c)

    c = c[c["GeneSymbol"].isin(GENE_PANEL)]
    counts[STEPS[3]] += len(c)

    c = c[c["ReviewStatus"].isin(GOOD_REVIEW)]
    counts[STEPS[4]] += len(c)

    c = c[c["ClinicalSignificance"].isin(PATHOGENIC | BENIGN)]
    counts[STEPS[5]] += len(c)

    c = c[c["Name"].apply(is_missense)]
    counts[STEPS[6]] += len(c)

    new = set(c["VariationID"]) - seen_ids
    seen_ids |= new
    counts[STEPS[7]] += len(new)

rows = []
previous = None
for step in STEPS:
    n = counts[step]
    removed = "" if previous is None else f"{previous - n:,}"
    pct = "" if previous is None else f"{n / previous:.1%}"
    rows.append({"step": step, "rows_remaining": n,
                 "rows_removed": removed, "kept": pct})
    previous = n

out = pd.DataFrame(rows)
OUT_FILE.parent.mkdir(parents=True, exist_ok=True)
out.to_csv(OUT_FILE, index=False)

print(out.to_string(index=False))
print(f"\nWrote {OUT_FILE}")
