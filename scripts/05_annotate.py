"""
Annotate the filtered ClinVar variants with MyVariant.info.

Writes TWO separate files, on purpose:
  data/processed/features_annot.tsv  -> evidence features, safe to train on
  data/processed/benchmarks.tsv      -> ClinVar-trained predictors, comparison only

The ClinVar block is never requested, so the label cannot leak into the features.

Usage:
    python scripts/05_annotate.py
"""
import math
import time
from pathlib import Path

import pandas as pd
import requests

IN_FILE = Path("data/processed/clinvar_filtered.tsv")
OUT_FEATURES = Path("data/processed/features_annot.tsv")
OUT_BENCH = Path("data/processed/benchmarks.tsv")

URL = "https://myvariant.info/v1/variant"
BATCH = 500
MAX_RETRIES = 5

# fields requested: note that dbnsfp.clinvar is deliberately absent
FIELDS = ",".join([
    "dbnsfp.genename", "dbnsfp.aa",
    "dbnsfp.sift", "dbnsfp.sift4g", "dbnsfp.polyphen2",
    "dbnsfp.phylop", "dbnsfp.phastcons", "dbnsfp.gerp++", "dbnsfp.gerp", "dbnsfp.siphy_29way",
    "dbnsfp.revel", "dbnsfp.alphamissense", "dbnsfp.cadd",
    "dbnsfp.clinpred", "dbnsfp.bayesdel", "dbnsfp.vest4", "dbnsfp.metarnn",
    "gnomad_exome.af", "gnomad_exome.ac", "gnomad_exome.hom",
])


def dig(d, path):
    """Follow a dotted path through nested dicts; return None if absent."""
    cur = d
    for key in path.split("."):
        if not isinstance(cur, dict) or key not in cur:
            return None
        cur = cur[key]
    return cur


def collapse(value, how):
    """Reduce a per-transcript list to one number. how is 'min' or 'max'."""
    if value is None:
        return None
    if isinstance(value, list):
        nums = [v for v in value if isinstance(v, (int, float))]
        if not nums:
            return None
        return min(nums) if how == "min" else max(nums)
    return value if isinstance(value, (int, float)) else None


# name -> (candidate paths, how to collapse)
EVIDENCE = {
    "sift_score":        (["dbnsfp.sift.score"], "min"),
    "sift4g_score":      (["dbnsfp.sift4g.score"], "min"),
    "polyphen_hdiv":     (["dbnsfp.polyphen2.hdiv.score"], "max"),
    "polyphen_hvar":     (["dbnsfp.polyphen2.hvar.score"], "max"),
    "phylop_vertebrate": (["dbnsfp.phylop.100way_vertebrate.score"], "max"),
    "phylop_mammalian":  (["dbnsfp.phylop.470way_mammalian.score"], "max"),
    "phylop_primate":    (["dbnsfp.phylop.17way_primate.score"], "max"),
    "phastcons_vert":    (["dbnsfp.phastcons.100way_vertebrate.score",
                           "dbnsfp.phastcons.470way_mammalian.score"], "max"),
    "gerp_rs":           (["dbnsfp.gerp++.rs", "dbnsfp.gerp.rs", "dbnsfp.gerp++.nr", "dbnsfp.gerp.nr"], "max"),
    "siphy":             (["dbnsfp.siphy_29way.logodds_score",
                           "dbnsfp.siphy_29way.logodds"], "max"),
    "gnomad_af":         (["gnomad_exome.af.af"], "max"),
    "gnomad_ac":         (["gnomad_exome.ac.ac"], "max"),
    "gnomad_hom":        (["gnomad_exome.hom.hom"], "max"),
}

BENCHMARK = {
    "revel":         (["dbnsfp.revel.score"], "max"),
    "alphamissense": (["dbnsfp.alphamissense.score"], "max"),
    "cadd_phred":    (["dbnsfp.cadd.phred"], "max"),
    "clinpred":      (["dbnsfp.clinpred.score"], "max"),
    "bayesdel":      (["dbnsfp.bayesdel.add_af.score"], "max"),
    "vest4":         (["dbnsfp.vest4.score"], "max"),
    "metarnn":       (["dbnsfp.metarnn.score"], "max"),
}


def extract(hit, spec):
    out = {}
    for name, (paths, how) in spec.items():
        val = None
        for p in paths:
            val = collapse(dig(hit, p), how)
            if val is not None:
                break
        out[name] = val
    return out


def fetch(ids):
    """POST one batch, retrying on rate limits and server errors."""
    for attempt in range(MAX_RETRIES):
        try:
            r = requests.post(
                URL,
                data={"ids": ",".join(ids), "assembly": "hg38", "fields": FIELDS},
                timeout=120,
            )
            if r.status_code == 200:
                return r.json()
            if r.status_code in (429, 500, 502, 503, 504):
                wait = 2 ** attempt * 5
                print(f"  HTTP {r.status_code}, retrying in {wait}s")
                time.sleep(wait)
                continue
            r.raise_for_status()
        except requests.exceptions.RequestException as e:
            wait = 2 ** attempt * 5
            print(f"  {type(e).__name__}, retrying in {wait}s")
            time.sleep(wait)
    raise RuntimeError("batch failed after retries")


def main():
    df = pd.read_csv(IN_FILE, sep="\t", dtype={"Chromosome": str,
                                               "PositionVCF": str})
    df["hgvs"] = ("chr" + df["Chromosome"] + ":g." + df["PositionVCF"]
                  + df["ReferenceAlleleVCF"] + ">" + df["AlternateAlleleVCF"])

    ids = df["hgvs"].tolist()
    rows_ev, rows_bm = {}, {}

    for i in range(0, len(ids), BATCH):
        batch = ids[i:i + BATCH]
        print(f"Batch {i // BATCH + 1}: variants {i + 1}-{i + len(batch)}")
        for hit in fetch(batch):
            q = hit.get("query")
            if q is None or "notfound" in hit:
                continue
            assert "clinvar" not in hit.get("dbnsfp", {}), "ClinVar block leaked!"
            rows_ev[q] = extract(hit, EVIDENCE)
            rows_bm[q] = extract(hit, BENCHMARK)
        time.sleep(1)

    ev = pd.DataFrame.from_dict(rows_ev, orient="index")
    bm = pd.DataFrame.from_dict(rows_bm, orient="index")

    base = df.set_index("hgvs")[["VariationID", "GeneSymbol", "label"]]
    ev = base.join(ev, how="left").reset_index()
    bm = base.join(bm, how="left").reset_index()

    # gnomAD absence means "never observed", which is information, not a gap
    ev["af_missing"] = ev["gnomad_af"].isna().astype(int)
    ev["gnomad_af"] = ev["gnomad_af"].fillna(0.0)
    ev["gnomad_ac"] = ev["gnomad_ac"].fillna(0.0)
    ev["gnomad_hom"] = ev["gnomad_hom"].fillna(0.0)
    ev["log_af"] = (ev["gnomad_af"] + 1e-8).apply(math.log10)

    leaked = [c for c in ev.columns if "clinvar" in c.lower() or "clnsig" in c.lower()]
    assert not leaked, f"leakage: {leaked}"

    OUT_FEATURES.parent.mkdir(parents=True, exist_ok=True)
    ev.to_csv(OUT_FEATURES, sep="\t", index=False)
    bm.to_csv(OUT_BENCH, sep="\t", index=False)

    print(f"\nAnnotated {ev.notna().any(axis=1).sum()} of {len(df)} variants")
    print("\nCoverage (share of variants with a value):")
    cov = ev.drop(columns=["hgvs", "VariationID", "GeneSymbol", "label"]).notna().mean()
    print(cov.round(3).to_string())
    print("\nMean by class (evidence features):")
    num = ["log_af", "phylop_vertebrate", "gerp_rs", "sift_score", "polyphen_hdiv"]
    num = [c for c in num if c in ev.columns]
    s = ev.groupby("label")[num].mean().round(3)
    s.index = s.index.map({0: "benign", 1: "pathogenic"})
    print(s.to_string())


if __name__ == "__main__":
    main()
