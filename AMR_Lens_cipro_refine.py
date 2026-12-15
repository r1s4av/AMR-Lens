from pathlib import Path
import pandas as pd
from sklearn.metrics import balanced_accuracy_score, confusion_matrix

BASE = Path(__file__).resolve().parent
OUT = BASE / "outputs"

d = pd.read_csv(
    OUT / "amr_lens_ciprofloxacin.csv",
    index_col=0,
    low_memory=False
)

d["study"] = d.study.astype("string").str.replace(r"\.0$", "", regex=True)

BAD = "32929164"

gyrA = [c for c in d.columns if c.startswith("gyrA_")]
parC = [c for c in d.columns if c.startswith("parC_")]
pmqr = [
    c for c in d.columns
    if c.startswith(("qnr", "qep", "oqx", "aac(6')-Ib-cr"))
]

any_ = lambda cols: d[cols].sum(axis=1) >= 1

rules = {
    "A. main rule (any QUINOLONE gene)": None,
    "B. gyrA or parC mutation": any_(gyrA) | any_(parC),
    "C. gyrA or parC mutation, or plasmid gene": (
        any_(gyrA) | any_(parC) | any_(pmqr)
    ),
    "D. gyrA AND parC mutation": any_(gyrA) & any_(parC),
}

# Rule A: any relevant QUINOLONE gene
ge = pd.read_csv(
    BASE / "Input" / "amr_records_geno.csv",
    low_memory=False,
    usecols=lambda c: c.replace("genotype-", "", 1)
    in {"element_type", "amr_element_symbol", "class"}
)

ge.columns = ge.columns.str.replace("genotype-", "", n=1)
ge = ge[ge.element_type == "AMR"]

rel = [
    g for g in ge[
        ge["class"].str.contains("QUINOLONE", na=False)
    ].amr_element_symbol.dropna().unique()
    if g in d and d[g].sum() > 0
]

rules["A. main rule (any QUINOLONE gene)"] = any_(rel)


def m(sub, pred):
    y = sub.label
    p = pred.loc[sub.index].astype(int)

    tn, fp, fn, tp = confusion_matrix(
        y, p, labels=[0, 1]
    ).ravel()

    return {
        "n": len(sub),
        "bal acc %": round(
            balanced_accuracy_score(y, p) * 100, 1
        ),
        "sens %": round(tp / (tp + fn) * 100, 1),
        "spec %": round(tn / (tn + fp) * 100, 1),
        "FN": fn,
        "FP": fp
    }


cut = d.collection_year.quantile(0.8)

# FIX: Retain isolates with missing study IDs.
subsets = {
    "all isolates": d,
    f"without study {BAD}": d[d.study.fillna("NA") != BAD],
    "later years only (newest 20%)": d[d.collection_year > cut]
}

rows = []

for sname, sub in subsets.items():
    for rname, pred in rules.items():
        rows.append({
            "subset": sname,
            "rule": rname,
            **m(sub, pred)
        })

res = pd.DataFrame(rows)

print(res.to_string(index=False))

res.to_csv(
    OUT / "cipro_refined_rule.csv",
    index=False
)


# Check whether the raw genotype file gives one gyrA call per isolate.
raw = pd.read_csv(
    BASE / "Input" / "amr_records_geno.csv",
    low_memory=False,
    usecols=lambda c: c.replace("genotype-", "", 1)
    in {"BioSample_ID", "amr_element_symbol"}
)

raw.columns = raw.columns.str.replace("genotype-", "", n=1)

g = raw[
    raw.amr_element_symbol.astype(str).str.startswith("gyrA_")
]

print(
    "\nraw file: isolates with >1 distinct gyrA call:",
    int(
        (g.groupby("BioSample_ID").amr_element_symbol.nunique() > 1).sum()
    ),
    "| isolates with any gyrA call:",
    g.BioSample_ID.nunique()
)
