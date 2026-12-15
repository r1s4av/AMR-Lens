from pathlib import Path
import pandas as pd

OUT = Path(__file__).resolve().parent / "outputs"

d = pd.read_csv(
    OUT / "amr_lens_ciprofloxacin.csv",
    index_col=0,
    low_memory=False
)

d["study"] = d.study.astype("string").str.replace(
    r"\.0$", "", regex=True
)

pct = lambda s: round(s.mean() * 100, 1)

gyrA = [c for c in d.columns if c.startswith("gyrA_")]
parC = [c for c in d.columns if c.startswith("parC_")]
other = [c for c in d.columns if c.startswith(("gyrB_", "parE_"))]
parE = [c for c in d.columns if c.startswith("parE_")]

target = gyrA + parC + other

# 1. Can one isolate carry >1 gyrA mutation?
print(
    "gyrA mutations per isolate:\n",
    d[gyrA].sum(axis=1).value_counts().sort_index().to_string()
)

if {"gyrA_S83L", "gyrA_D87N"} <= set(d.columns):
    print(
        "S83L + D87N together:",
        int(
            (
                (d.gyrA_S83L == 1) &
                (d.gyrA_D87N == 1)
            ).sum()
        )
    )

# 2. Study 32929164 and the remaining studies
BAD = "32929164"

s = d[d.study == BAD]

# FIX: Retain isolates with missing study IDs.
rest = d[d.study.fillna("NA") != BAD]

no_t = lambda x: x[x[target].sum(axis=1) == 0]

print(
    f"\nstudy {BAD}: {len(s)} isolates, "
    f"{pct(s.label)}% resistant"
)

print(
    "  % resistant among isolates with NO target mutation ->",
    "this study:", pct(no_t(s).label),
    f"(n={len(no_t(s))})",
    "| all other studies:", pct(no_t(rest).label),
    f"(n={len(no_t(rest))})"
)

print(
    "  countries:",
    s.country.value_counts().head(3).to_dict(),
    "| methods:",
    s.laboratory_typing_method.value_counts(
        dropna=False
    ).to_dict()
)

print(
    "  years:",
    s.collection_year.min(),
    "-",
    s.collection_year.max()
)

# 3. Where do the false alarms come from?
# Resistant percentage for single-mutation groups.

grp = {
    "parE only (no gyrA/gyrB/parC)": (
        (d[parE].sum(axis=1) > 0) &
        (
            d[
                gyrA + parC +
                [c for c in other if c not in parE]
            ].sum(axis=1) == 0
        )
    ),

    "gyrA only (no parC)": (
        (d[gyrA].sum(axis=1) > 0) &
        (d[parC].sum(axis=1) == 0)
    ),

    "gyrA + parC": (
        (d[gyrA].sum(axis=1) > 0) &
        (d[parC].sum(axis=1) > 0)
    )
}

print("\nGroup | n | % resistant")

for k, mask in grp.items():
    print(
        f"  {k}: n={int(mask.sum())}, "
        f"{pct(d[mask].label)}% resistant"
    )
