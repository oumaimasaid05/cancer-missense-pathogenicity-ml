"""Convert clinvar_filtered.tsv into a minimal VCF for VEP."""
import pandas as pd

df = pd.read_csv("data/processed/clinvar_filtered.tsv", sep="\t", dtype=str)

vcf = pd.DataFrame({
    "#CHROM": df["Chromosome"],
    "POS": df["PositionVCF"],
    "ID": df["VariationID"],
    "REF": df["ReferenceAlleleVCF"],
    "ALT": df["AlternateAlleleVCF"],
    "QUAL": ".",
    "FILTER": ".",
    "INFO": ".",
})
vcf = vcf[(vcf["POS"] != "-") & (vcf["REF"] != "-") & (vcf["ALT"] != "-")]

with open("data/processed/variants.vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n")
    vcf.to_csv(f, sep="\t", index=False)

print(f"VCF written with {len(vcf)} variants")
