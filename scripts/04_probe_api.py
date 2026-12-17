"""Send 5 variants to MyVariant.info and print what comes back."""
import json
import requests
import pandas as pd

df = pd.read_csv("data/processed/clinvar_filtered.tsv", sep="\t", dtype=str).head(5)

ids = [
    f"chr{r.Chromosome}:g.{r.PositionVCF}{r.ReferenceAlleleVCF}>{r.AlternateAlleleVCF}"
    for r in df.itertuples()
]
print("Querying:", ids, "\n")

r = requests.post(
    "https://myvariant.info/v1/variant",
    data={
        "ids": ",".join(ids),
        "assembly": "hg38",
        "fields": "dbnsfp,gnomad_exome.af,cadd.phred",
    },
    timeout=60,
)
print("HTTP status:", r.status_code, "\n")
hits = r.json()

print(json.dumps(hits[0], indent=2)[:3000])

print("\n--- summary ---")
for h in hits:
    print(h.get("query"), "| found:", "notfound" not in h,
          "| keys:", sorted(k for k in h if not k.startswith("_")))
