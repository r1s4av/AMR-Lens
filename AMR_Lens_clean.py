import matplotlib
matplotlib.use('Agg')   # save figures to files, no pop-up windows

# ## 1. Setup

# %%
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.dummy import DummyClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, GroupKFold, cross_val_predict
from sklearn.metrics import balanced_accuracy_score, confusion_matrix

BASE = Path(__file__).resolve().parent   # folder where this script lives
DATA_DIR = BASE / "Input"
OUT_DIR = BASE / "outputs"
OUT_DIR.mkdir(exist_ok=True)

ID = "BioSample_ID"
SEED = 42
N_TREES = 300

# %%
# one entry per drug
#  col/word -> how to find the "relevant" genes in the genotype table
#  extra    -> gene families I want to test adding to the rule later
#  family   -> broader drug class, used when checking missed resistance
DRUGS = {
    "tetracycline": {"file": "amr_records(tetracycline).csv",
                     "col": "class", "word": "TETRACYCLINE", "extra": [], "family": "TETRACYCLINE"},
    "gentamicin": {"file": "amr_records(gentamicin).csv",
                   "col": "subclass", "word": "GENTAMICIN", "extra": ["rmt"], "family": "AMINOGLYCOSIDE"},
    "ciprofloxacin": {"file": "amr_records(ciprofloxacin).csv",
                      "col": "class", "word": "QUINOLONE", "extra": [], "family": "QUINOLONE"},
}
# keep only the drugs whose file actually exists
DRUGS = {d: c for d, c in DRUGS.items() if (DATA_DIR / c["file"]).exists()}
print("Drugs found:", list(DRUGS))

# %% [markdown]
# ## 2. Genotype data (the features)
# Each row of the genotype file is one gene found in one isolate. I turn it into a table with one row per isolate and one column per gene (1 = present, 0 = absent).
# Isolates that have no genotype records at all are dropped later, because "no record" is not the same as "no genes".

# %%
ge = pd.read_csv(DATA_DIR / "amr_records_geno.csv", low_memory=False)
ge.columns = ge.columns.str.replace("genotype-", "", n=1)
print(ge.shape)
print(ge.element_type.value_counts())

# %%
amr = ge[ge.element_type == "AMR"]          # only resistance elements (not stress, virulence etc.)

X = pd.crosstab(amr[ID], amr.amr_element_symbol).clip(upper=1)   # presence / absence
X = X.reindex(ge[ID].dropna().unique(), fill_value=0)            # isolates with records but no AMR gene -> all zeros
print("Isolates with genotype records:", len(X), "| different AMR genes:", X.shape[1])

# %% [markdown]
# ## 3. Labels from the phenotype files
# Rules I follow:
# - use the reported resistant / susceptible result only (no ECOFF reinterpreted values)
# - drop isolates with conflicting results
# - drop intermediate
# - one row per isolate

# %%
def make_labels(path):
    ph = pd.read_csv(path, low_memory=False)
    ph.columns = ph.columns.str.replace("phenotype-", "", n=1)

    p = ph[ph.resistance_phenotype.isin(["resistant", "susceptible", "intermediate"])]
    counts = {"with a reported phenotype": p[ID].nunique()}

    # isolates that have both resistant and susceptible rows
    n_results = p.groupby(ID).resistance_phenotype.nunique()
    conflict = n_results[n_results > 1].index
    counts["removed (conflicting)"] = len(conflict)

    p = p[~p[ID].isin(conflict)].drop_duplicates(ID)
    p = p[p.resistance_phenotype != "intermediate"].set_index(ID)
    counts["labelled R or S"] = len(p)

    keep = ["collection_year", "country", "laboratory_typing_method", "ast_standard", "AMR_associated_publications"]
    labels = p[keep].rename(columns={"AMR_associated_publications": "study"}).copy()
    labels["label"] = (p.resistance_phenotype == "resistant").astype(int)
    return labels, counts

# %%
def build_data(cfg):
    labels, counts = make_labels(DATA_DIR / cfg["file"])
    data = labels.join(X, how="inner")            # only isolates that have genotype data
    counts["matched to genotype"] = len(data)

    # relevant genes = genes whose drug class/subclass mentions this drug
    hit = amr[amr[cfg["col"]].str.contains(cfg["word"], na=False)]
    rel = sorted(g for g in hit.amr_element_symbol.dropna().unique() if g in data and data[g].sum() > 0)
    allc = [g for g in X.columns if data[g].sum() > 0]
    return data, rel, allc, counts

datasets, cohort = {}, {}
for drug, cfg in DRUGS.items():
    data, rel, allc, counts = build_data(cfg)
    datasets[drug] = {"data": data, "rel": rel, "all": allc}
    cohort[drug] = counts
    print(drug, "->", len(data), "isolates |", len(rel), "relevant genes |", len(allc), "genes in total")

print(pd.DataFrame(cohort))

# %%
# class balance and most common relevant genes
for drug, d in datasets.items():
    data, rel = d["data"], d["rel"]
    n_res = data.label.sum()
    print(f"\n{drug}: resistant {n_res} ({n_res / len(data):.1%}), susceptible {len(data) - n_res}")
    print(data[rel].sum().sort_values(ascending=False).head(5).to_string())

# %% [markdown]
# ## 4. The simple rule
# Predict **resistant** if the isolate has at least one drug-relevant gene. No training needed.

# %%
def rule_pred(d, cols):
    return d[cols].any(axis=1).astype(int)

def bal(y, pred):
    return round(balanced_accuracy_score(y, pred) * 100, 1)

rows = {}
for drug, d in datasets.items():
    y, pred = d["data"].label, rule_pred(d["data"], d["rel"])
    tn, fp, fn, tp = confusion_matrix(y, pred).ravel()
    rows[drug] = {"balanced acc %": bal(y, pred),
                  "sensitivity %": round(tp / (tp + fn) * 100, 1),
                  "specificity %": round(tn / (tn + fp) * 100, 1),
                  "missed resistant (FN)": fn, "false resistant (FP)": fp}
print(pd.DataFrame(rows).T)

# %% [markdown]
# ## 5. Machine learning vs the rule
# Same four tests for every drug:
# - **random** stratified 5-fold
# - **unseen countries**: whole countries are held out
# - **unseen studies**: whole publications are held out. The data has no MLST / sequence type, so this is my closest stand-in for "related isolates stay together". Isolates with no publication listed are left out of this test.
# - **later years**: train on the earliest 80% of years, test on the newest 20%
# 
# Models are used with default settings (no tuning). The majority-class number can look odd in the studies test (e.g. 31.7) because the majority class can flip between folds when whole studies are held out. 50% is the real baseline. Each one is tried on relevant genes only and on all AMR genes.

# %%
def make_splits(d):
    splits = {"random": (d, StratifiedKFold(5, shuffle=True, random_state=SEED), None)}

    c = d.dropna(subset=["country"])
    splits["unseen countries"] = (c, GroupKFold(5), c.country)

    s = d.dropna(subset=["study"])
    if s.study.nunique() >= 5:                    # need at least 5 groups for 5 folds
        splits["unseen studies"] = (s, GroupKFold(5), s.study)
    return splits

def get_methods(rel, allc):
    lr = lambda: LogisticRegression(max_iter=5000)
    rf = lambda: RandomForestClassifier(n_estimators=N_TREES, random_state=SEED, n_jobs=-1)
    return [("Majority class", DummyClassifier(), rel),
            ("Logistic Regression, relevant genes", lr(), rel),
            ("Random Forest, relevant genes", rf(), rel),
            ("Logistic Regression, all genes", lr(), allc),
            ("Random Forest, all genes", rf(), allc)]

# %%
def run_all(d, rel, allc):
    methods = get_methods(rel, allc)
    splits = make_splits(d)
    names = ["Majority class", "Simple rule"] + [m[0] for m in methods[1:]]
    table = pd.DataFrame(index=names, columns=list(splits) + ["later years"], dtype=float)

    # cross-validated settings
    for sname, (sub, cv, groups) in splits.items():
        table.loc["Simple rule", sname] = bal(sub.label, rule_pred(sub, rel))
        for mname, model, cols in methods:
            pred = cross_val_predict(model, sub[cols], sub.label, cv=cv, groups=groups)
            table.loc[mname, sname] = bal(sub.label, pred)

    # time split (all-genes models skipped to save time)
    cut = d.collection_year.quantile(0.8)
    train, test = d[d.collection_year <= cut], d[d.collection_year > cut]
    print(f"   time split: train <= {cut}, n={len(train)} | test later, n={len(test)}")
    table.loc["Simple rule", "later years"] = bal(test.label, rule_pred(test, rel))
    for mname, model, cols in methods:
        if "all genes" in mname:
            continue
        pred = model.fit(train[cols], train.label).predict(test[cols])
        table.loc[mname, "later years"] = bal(test.label, pred)
    return table

# %%
results = {}
for drug, d in datasets.items():
    print("Running", drug, "...")
    results[drug] = run_all(d["data"], d["rel"], d["all"])
    print(f"\n{drug}: balanced accuracy (%)")
    print(results[drug].to_string(na_rep="not run"), "\n")

# %% [markdown]
# ## 6. Does adding extra gene families help the rule?
# For gentamicin my first rule missed the *rmt* genes (found after looking at the results, so this is a post-hoc fix and I will say that in the report).

# %%
for drug, cfg in DRUGS.items():
    if not cfg["extra"]:
        continue
    data, rel = datasets[drug]["data"], datasets[drug]["rel"]
    extra = [c for c in data.columns if any(c.startswith(p) for p in cfg["extra"]) and data[c].sum() > 0]
    print(drug, "- extra genes:", extra)

    before, after = rule_pred(data, rel), rule_pred(data, rel + extra)
    print("  rule before:", bal(data.label, before), "| rule after:", bal(data.label, after))
    print("  extra resistant caught:", int(((after == 1) & (before == 0) & (data.label == 1)).sum()),
          "| new false positives:", int(((after == 1) & (before == 0) & (data.label == 0)).sum()))

# %% [markdown]
# ## 7. Where does the rule go wrong?
# First, how reliable is the rule when the gene is intact vs partial/broken (annotation says PARTIAL or INTERNAL_STOP)?

# %%
def gene_status(data, rel):
    t = amr[amr[ID].isin(data.index) & amr.amr_element_symbol.isin(rel)]
    broken = t.amrfinderplus_method.str.contains("PARTIAL|INTERNAL_STOP", na=False)

    status = pd.Series("no relevant gene", index=data.index)
    status[data.index.isin(t[ID])] = "only partial/broken"
    status[data.index.isin(t[~broken][ID])] = "intact gene"
    return status

for drug, d in datasets.items():
    data = d["data"]
    status = gene_status(data, d["rel"])
    tab = pd.crosstab(status, data.label)
    tab["% resistant"] = (tab[1] / tab.sum(axis=1) * 100).round(1)
    print(f"\n{drug}\n", tab.to_string())

# %%
# error rate by lab method (disk diffusion vs broth dilution etc.)
for drug, d in datasets.items():
    data = d["data"].copy()
    data["error"] = rule_pred(data, d["rel"]) != data.label
    data["method"] = data.laboratory_typing_method.fillna("not reported")
    by_method = data.groupby("method").error.agg(errors="sum", isolates="count")
    by_method["error %"] = (by_method.errors / by_method.isolates * 100).round(1)
    print(f"\n{drug}\n", by_method.sort_values("isolates", ascending=False).to_string())

# %%
# missed resistant isolates: do they carry other genes from the same drug family?
# false resistant isolates: which relevant genes did they have?
for drug, d in datasets.items():
    data, rel = d["data"], d["rel"]
    pred = rule_pred(data, rel)
    missed = data[(data.label == 1) & (pred == 0)]
    false_pos = data[(data.label == 0) & (pred == 1)]

    family = amr[amr["class"].str.contains(DRUGS[drug]["family"], na=False)].amr_element_symbol.dropna().unique()
    others = [g for g in family if g in data and g not in rel]

    print(f"\n{drug}: {len(missed)} missed resistant, {len(false_pos)} false resistant")
    if others and len(missed):
        print("Other family genes in missed isolates:")
        print(missed[others].sum().sort_values(ascending=False).head(6).to_string())
        print("Missed isolates with none of them:", int((missed[others].sum(axis=1) == 0).sum()))
    print("Relevant genes in false-resistant isolates:")
    print(false_pos[rel].sum().sort_values(ascending=False).head(5).to_string())

# %% [markdown]
# ## 8. What did the models learn?
# Logistic Regression coefficients (positive = pushes towards resistant) and Random Forest importances, on relevant genes only.

# %%
for drug, d in datasets.items():
    data, rel = d["data"], d["rel"]
    lr = LogisticRegression(max_iter=5000).fit(data[rel], data.label)
    rf = RandomForestClassifier(n_estimators=N_TREES, random_state=SEED, n_jobs=-1).fit(data[rel], data.label)

    out = pd.DataFrame({"LR coefficient": lr.coef_[0], "RF importance": rf.feature_importances_}, index=rel)
    print(f"\n{drug}: top genes")
    print(out.sort_values("RF importance", ascending=False).head(8).round(3).to_string())

# %% [markdown]
# ## 9. Figures

# %%
keep = ["Simple rule", "Logistic Regression, relevant genes", "Random Forest, relevant genes"]
short = {"Logistic Regression, relevant genes": "Logistic Regression", "Random Forest, relevant genes": "Random Forest"}

fig, axes = plt.subplots(1, len(results), figsize=(6.5 * len(results), 4.5), squeeze=False)
for ax, (drug, tab) in zip(axes[0], results.items()):
    sub = tab.loc[keep].rename(index=short)
    sub.T.plot.bar(ax=ax, rot=20)
    ax.set_ylim(max(0, sub.min().min() - 3), 100)
    ax.set_title(f"{drug}: balanced accuracy (%)")
plt.tight_layout()
plt.savefig(OUT_DIR / "fig_results.png", dpi=300)
plt.close()

# %%
fig, axes = plt.subplots(1, len(datasets), figsize=(5.5 * len(datasets), 4), squeeze=False)
for ax, (drug, d) in zip(axes[0], datasets.items()):
    d["data"][d["rel"]].sum().sort_values().tail(6).plot.barh(ax=ax)
    ax.set_title(f"{drug}: isolates per gene")
plt.tight_layout()
plt.savefig(OUT_DIR / "fig_genes.png", dpi=300)
plt.close()

# %% [markdown]
# ## 10. Save everything

# %%
for drug, d in datasets.items():
    d["data"].to_csv(OUT_DIR / f"amr_lens_{drug}.csv")
    results[drug].to_csv(OUT_DIR / f"results_{drug}.csv")
pd.DataFrame(cohort).to_csv(OUT_DIR / "cohort_table.csv")
print("Saved in", OUT_DIR.resolve())
