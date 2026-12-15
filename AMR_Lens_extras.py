from pathlib import Path
import platform
import numpy as np, pandas as pd, sklearn
from scipy.stats import fisher_exact
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import balanced_accuracy_score, confusion_matrix

BASE = Path(__file__).resolve().parent
IN, OUT = BASE / "Input", BASE / "outputs"
ID, SEED = "BioSample_ID", 42
DRUGS = {  # drug: (genotype column, word, family) -- same as main script (rule = relevant genes only)
    "tetracycline": ("class", "TETRACYCLINE", "TETRACYCLINE"),
    "gentamicin": ("subclass", "GENTAMICIN", "AMINOGLYCOSIDE"),
    "ciprofloxacin": ("class", "QUINOLONE", "QUINOLONE"),
}
DRUGS = {d: v for d, v in DRUGS.items() if (OUT / f"amr_lens_{d}.csv").exists()}
print("Drugs with outputs:", list(DRUGS))

# ---------- helpers ----------
def wilson(k, n, z=1.96):
    if n == 0: return (np.nan, np.nan)
    p = k / n; d = 1 + z**2 / n
    c = (p + z**2 / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / d
    return round((c - h) * 100, 1), round((c + h) * 100, 1)

def metrics(y, pred):
    tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
    sl, sh = wilson(tp, tp + fn); pl, ph = wilson(tn, tn + fp)
    return {"n": len(y), "balanced acc %": round(balanced_accuracy_score(y, pred) * 100, 1),
            "sensitivity %": round(tp / (tp + fn) * 100, 1), "sens 95% CI": f"{sl}-{sh}",
            "specificity %": round(tn / (tn + fp) * 100, 1), "spec 95% CI": f"{pl}-{ph}",
            "missed R (FN)": fn, "false R (FP)": fp}

def md(df, index=True):
    d = df.reset_index() if index else df
    d = d.astype(object).fillna("not run").astype(str)
    rows = ["| " + " | ".join(d.columns) + " |", "|" + "---|" * len(d.columns)]
    rows += ["| " + " | ".join(r) + " |" for r in d.values]
    return "\n".join(rows)

# ---------- load genotype (only needed columns) ----------
need = {"BioSample_ID", "element_type", "amr_element_symbol", "class", "subclass", "amrfinderplus_method"}
ge = pd.read_csv(IN / "amr_records_geno.csv", low_memory=False,
                 usecols=lambda c: c.replace("genotype-", "", 1) in need)
ge.columns = ge.columns.str.replace("genotype-", "", n=1)
amr = ge[ge.element_type == "AMR"]

D = {}
for drug, (col, word, fam) in DRUGS.items():
    data = pd.read_csv(OUT / f"amr_lens_{drug}.csv", index_col=0, low_memory=False)
    data["study"] = data.study.astype("string").str.replace(r"\.0$", "", regex=True)   # same study, same text
    meta = ["collection_year", "country", "laboratory_typing_method", "ast_standard", "study", "label"]
    genes = [c for c in data.columns if c not in meta]
    hit = amr[amr[col].str.contains(word, na=False)]
    rel = sorted(g for g in hit.amr_element_symbol.dropna().unique() if g in data and data[g].sum() > 0)
    famg = amr[amr["class"].str.contains(fam, na=False)].amr_element_symbol.dropna().unique()
    D[drug] = dict(data=data, genes=genes, rel=rel, others=[g for g in famg if g in data and g not in rel])
    D[drug]["pred"] = data[rel].any(axis=1).astype(int)

# ---------- A. report tables from this one run ----------
txt = ["# AMR-Lens: tables for the report (all numbers from one run)\n"]
cohort = pd.read_csv(OUT / "cohort_table.csv", index_col=0)
txt += ["## Cohort\n", md(cohort), ""]
for drug in DRUGS:
    r = pd.read_csv(OUT / f"results_{drug}.csv", index_col=0)
    r["drop random -> unseen studies"] = (r["unseen studies"] - r["random"]).round(1)
    txt += [f"## {drug}: balanced accuracy (%)\n", md(r), ""]
txt += ["*Footnote: the majority-class baseline is 50.0 in every column. The 31.7 seen in the unseen-studies test "
        "is not a real baseline: when whole studies are held out, the majority class flips between folds. "
        "Random Forest numbers vary slightly between runs/scikit-learn versions "
        f"(this run: scikit-learn {sklearn.__version__}, seed {SEED}).*\n"]

# ---------- B. error analysis ----------
txt.append("## Rule performance (relevant-gene rule, whole cohort)\n")
perf, miss_rows = {}, []
for drug, d in D.items():
    data, pred, y = d["data"], d["pred"], d["data"].label
    perf[drug] = metrics(y, pred)
    m = data[(y == 1) & (pred == 0)].copy()
    has_other = m[d["others"]].any(axis=1) if d["others"] else pd.Series(False, index=m.index)
    m["miss_category"] = np.where(has_other, "other family gene present", "no family gene at all")
    miss_rows.append(m.assign(drug=drug)[["drug", "miss_category", "country", "study", "laboratory_typing_method", "collection_year"]])
    print(f"\n{drug}: missed {len(m)} -> {m.miss_category.value_counts().to_dict()}")
    if d["others"] and len(m):
        print(m[d["others"]].sum().sort_values(ascending=False).head(6).to_string())
    none = m[m.miss_category == "no family gene at all"]
    if len(none):
        print("  'no family gene' misses by lab method:", none.laboratory_typing_method.fillna("n/r").value_counts().head(4).to_dict())
        print("  'no family gene' misses by study (top 5):", none.study.value_counts().head(5).to_dict())
pd.concat(miss_rows).to_csv(OUT / "missed_resistant_isolates.csv")
txt += [md(pd.DataFrame(perf).T), ""]

# ---------- C. uncaptured-mechanism screen (genes enriched in R among isolates the rule calls S) ----------
scr = []
for drug, d in D.items():
    sub = d["data"][d["pred"] == 0]
    for g in d["genes"]:
        if g in d["rel"]: continue
        a, b = int(sub.loc[sub.label == 1, g].sum()), int(sub.loc[sub.label == 0, g].sum())
        if a < 5: continue
        nR, nS = int((sub.label == 1).sum()), int((sub.label == 0).sum())
        p = fisher_exact([[a, nR - a], [b, nS - b]])[1]
        scr.append((drug, g, a, b, round(a / nR * 100, 1), round(b / nS * 100, 2), p))
scr = pd.DataFrame(scr, columns=["drug", "gene", "in missed R", "in true S", "% of missed R", "% of true S", "fisher p"])
scr["p (Bonferroni)"] = (scr["fisher p"] * scr.groupby("drug").gene.transform("count")).clip(upper=1)
scr = scr.sort_values(["drug", "% of missed R"], ascending=[True, False])
scr.to_csv(OUT / "uncaptured_mechanism_screen.csv", index=False)
print("\nTop genes in missed-R vs true-S (rule says S):\n", scr.groupby("drug").head(5).to_string(index=False))

# ---------- D. co-occurrence test for 'all genes' Random Forest ----------
# If a non-relevant gene only looks useful because it travels with a relevant gene, then among isolates
# WITHOUT any relevant gene, having that gene should not raise the resistant rate.
co = []
for drug, d in D.items():
    data, y = d["data"], d["data"].label
    rf = RandomForestClassifier(300, random_state=SEED, n_jobs=-1).fit(data[d["genes"]], y)
    imp = pd.Series(rf.feature_importances_, index=d["genes"])
    nonrel = imp.drop(d["rel"])
    print(f"\n{drug}: share of RF importance on non-relevant genes = {nonrel.sum() / imp.sum():.1%}")
    base = data[d["pred"] == 0].label.mean() * 100
    for g in nonrel.sort_values(ascending=False).head(8).index:
        has = data[g] == 1
        a, b = data[has & (d["pred"] == 1)], data[has & (d["pred"] == 0)]
        co.append((drug, g, round(nonrel[g], 4), int(has.sum()), round(data[has].label.mean() * 100, 1),
                   round(a.label.mean() * 100, 1) if len(a) else np.nan,
                   round(b.label.mean() * 100, 1) if len(b) else np.nan, len(b), round(base, 1)))
co = pd.DataFrame(co, columns=["drug", "gene", "RF importance", "n with gene", "% R overall",
                               "% R | gene + rel gene", "% R | gene, NO rel gene", "n (no rel gene)", "base % R (no rel gene)"])
co.to_csv(OUT / "cooccurrence_test.csv", index=False)
print(co.to_string(index=False))

# ---------- E. ciprofloxacin: target-site mutations vs plasmid genes ----------
if "ciprofloxacin" in D:
    d = D["ciprofloxacin"]; data, y = d["data"], d["data"].label
    cols = list(data.columns)
    gyrA = [c for c in cols if c.startswith("gyrA_")]; parC = [c for c in cols if c.startswith("parC_")]
    target = [c for c in cols if c.startswith(("gyrA_", "gyrB_", "parC_", "parE_"))]
    pmqr = [c for c in cols if c.startswith(("qnr", "qep", "oqx", "aac(6')-Ib-cr"))]
    nG, nP, nT = data[gyrA].sum(axis=1), data[parC].sum(axis=1), data[target].sum(axis=1)
    variants = {
        "Main rule: any QUINOLONE gene": d["pred"],
        "gyrA mutation >= 1": (nG >= 1).astype(int),
        "gyrA/gyrB/parC/parE mutation >= 1": (nT >= 1).astype(int),
        "gyrA AND parC mutation": ((nG >= 1) & (nP >= 1)).astype(int),
        "Target mutation OR plasmid gene (qnr/qep/oqx/aac(6')-Ib-cr)": ((nT >= 1) | (data[pmqr].sum(axis=1) >= 1)).astype(int),
        "Plasmid genes only": (data[pmqr].sum(axis=1) >= 1).astype(int),
    }
    v = pd.DataFrame({k: metrics(y, p) for k, p in variants.items()}).T
    print("\nCiprofloxacin rule variants:\n", v.to_string())
    step = pd.crosstab([nG.clip(upper=2).rename("gyrA muts (2=2+)"), nP.clip(upper=2).rename("parC muts (2=2+)")], y)
    step.columns = ["susceptible", "resistant"]
    step["% resistant"] = (step.resistant / step.sum(axis=1) * 100).round(1)
    print("\nResistance by number of gyrA / parC mutations:\n", step.to_string())
    plas = pd.crosstab([(nT.clip(upper=2)).rename("target muts (2=2+)"), (data[pmqr].sum(axis=1) >= 1).rename("plasmid gene")], y)
    plas.columns = ["susceptible", "resistant"]; plas["% resistant"] = (plas.resistant / plas.sum(axis=1) * 100).round(1)
    print("\nTarget mutations x plasmid gene:\n", plas.to_string())
    v.to_csv(OUT / "cipro_rule_variants.csv"); step.to_csv(OUT / "cipro_gyrA_parC_steps.csv"); plas.to_csv(OUT / "cipro_target_x_plasmid.csv")
    txt += ["## Ciprofloxacin rule variants\n", md(v), "", "## Resistance by gyrA / parC mutations\n", md(step), "",
            "## Target mutations x plasmid gene\n", md(plas), ""]

(OUT / "report_tables.md").write_text("\n".join(txt), encoding="utf-8")
(OUT / "run_info.txt").write_text(f"python {platform.python_version()}\nscikit-learn {sklearn.__version__}\n"
                                  f"pandas {pd.__version__}\nnumpy {np.__version__}\nseed {SEED}\n")
print("\nSaved: report_tables.md, missed_resistant_isolates.csv, uncaptured_mechanism_screen.csv, cooccurrence_test.csv, run_info.txt")