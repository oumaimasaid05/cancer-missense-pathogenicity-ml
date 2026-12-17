"""List the field names available under dbnsfp and gnomad_exome."""
import requests
import pandas as pd

df = pd.read_csv("data/processed/clinvar_filtered.tsv", sep="\t", dtype=str).head(20)
ids = [
    f"chr{r.Chromosome}:g.{r.PositionVCF}{r.ReferenceAlleleVCF}>{r.AlternateAlleleVCF}"
    for r in df.itertuples()
]

r = requests.post(
    "https://myvariant.info/v1/variant",
    data={"ids": ",".join(ids), "assembly": "hg38",
          "fields": "dbnsfp,gnomad_exome"},
    timeout=60,
)
hits = r.json()

# union of keys across all 20 hits, so nothing is missed
dbnsfp_keys, gnomad_keys = set(), set()
for h in hits:
    dbnsfp_keys |= set(h.get("dbnsfp", {}))
    gnomad_keys |= set(h.get("gnomad_exome", {}))

print("dbnsfp keys:")
for k in sorted(dbnsfp_keys):
    print("  ", k)

print("\ngnomad_exome keys:", sorted(gnomad_keys))

# structure of the ones we care about
import json
d = next(h["dbnsfp"] for h in hits if "dbnsfp" in h)
for k in ["sift", "polyphen2", "revel", "phylop", "gerp++", "sift4g", "vest4"]:
    if k in d:
        print(f"\n{k} =", json.dumps(d[k])[:300])

g = next((h["gnomad_exome"] for h in hits if "gnomad_exome" in h), None)
print("\ngnomad_exome example =", json.dumps(g)[:400])
