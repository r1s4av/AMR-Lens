# AMR-Lens: tables for the report (all numbers from one run)

## Cohort

| index | tetracycline | gentamicin | ciprofloxacin |
|---|---|---|---|
| with a reported phenotype | 8779 | 16392 | 16674 |
| removed (conflicting) | 4 | 1 | 13 |
| labelled R or S | 8725 | 16123 | 16409 |
| matched to genotype | 8687 | 15931 | 16200 |

## tetracycline: balanced accuracy (%)

| index | random | unseen countries | unseen studies | later years | drop random -> unseen studies |
|---|---|---|---|---|---|
| Majority class | 50.0 | 50.0 | 31.7 | 50.0 | -18.3 |
| Simple rule | 97.9 | 97.9 | 93.9 | 97.4 | -4.0 |
| Logistic Regression, relevant genes | 98.0 | 97.3 | 94.1 | 97.6 | -3.9 |
| Random Forest, relevant genes | 98.0 | 97.7 | 94.1 | 97.6 | -3.9 |
| Logistic Regression, all genes | 97.8 | 97.2 | 92.0 | not run | -5.8 |
| Random Forest, all genes | 97.7 | 97.1 | 89.2 | not run | -8.5 |

## gentamicin: balanced accuracy (%)

| index | random | unseen countries | unseen studies | later years | drop random -> unseen studies |
|---|---|---|---|---|---|
| Majority class | 50.0 | 50.0 | 50.0 | 50.0 | 0.0 |
| Simple rule | 96.3 | 96.7 | 96.6 | 95.5 | 0.3 |
| Logistic Regression, relevant genes | 95.9 | 96.4 | 95.5 | 94.7 | -0.4 |
| Random Forest, relevant genes | 96.2 | 96.5 | 96.3 | 95.5 | 0.1 |
| Logistic Regression, all genes | 96.5 | 95.8 | 94.9 | not run | -1.6 |
| Random Forest, all genes | 95.8 | 95.0 | 84.3 | not run | -11.5 |

## ciprofloxacin: balanced accuracy (%)

| index | random | unseen countries | unseen studies | later years | drop random -> unseen studies |
|---|---|---|---|---|---|
| Majority class | 50.0 | 50.0 | 50.0 | 50.0 | 0.0 |
| Simple rule | 90.3 | 91.3 | 86.4 | 88.2 | -3.9 |
| Logistic Regression, relevant genes | 92.2 | 94.9 | 93.4 | 93.5 | 1.2 |
| Random Forest, relevant genes | 92.4 | 95.0 | 93.4 | 93.8 | 1.0 |
| Logistic Regression, all genes | 93.2 | 94.9 | 92.9 | not run | -0.3 |
| Random Forest, all genes | 93.4 | 94.4 | 91.2 | not run | -2.2 |

*Footnote: the majority-class baseline is 50.0 in every column. The 31.7 seen in the unseen-studies test is not a real baseline: when whole studies are held out, the majority class flips between folds. Random Forest numbers vary slightly between runs/scikit-learn versions (this run: scikit-learn 1.9.1, seed 42).*

## Rule performance (relevant-gene rule, whole cohort)

| index | n | balanced acc % | sensitivity % | sens 95% CI | specificity % | spec 95% CI | missed R (FN) | false R (FP) |
|---|---|---|---|---|---|---|---|---|
| tetracycline | 8687 | 97.9 | 97.2 | 96.6-97.7 | 98.5 | 98.2-98.8 | 97 | 77 |
| gentamicin | 15931 | 96.3 | 93.1 | 91.9-94.1 | 99.5 | 99.3-99.6 | 142 | 72 |
| ciprofloxacin | 16200 | 90.3 | 95.4 | 94.6-96.1 | 85.2 | 84.6-85.8 | 149 | 1921 |

## Ciprofloxacin rule variants

| index | n | balanced acc % | sensitivity % | sens 95% CI | specificity % | spec 95% CI | missed R (FN) | false R (FP) |
|---|---|---|---|---|---|---|---|---|
| Main rule: any QUINOLONE gene | 16200 | 90.3 | 95.4 | 94.6-96.1 | 85.2 | 84.6-85.8 | 149 | 1921 |
| gyrA mutation >= 1 | 16200 | 92.1 | 90.8 | 89.7-91.7 | 93.3 | 92.9-93.7 | 299 | 865 |
| gyrA/gyrB/parC/parE mutation >= 1 | 16200 | 88.9 | 91.2 | 90.2-92.2 | 86.5 | 85.9-87.0 | 284 | 1754 |
| gyrA AND parC mutation | 16200 | 91.8 | 84.9 | 83.6-86.1 | 98.7 | 98.5-98.9 | 489 | 167 |
| Target mutation OR plasmid gene (qnr/qep/oqx/aac(6')-Ib-cr) | 16200 | 90.3 | 95.4 | 94.6-96.1 | 85.2 | 84.6-85.8 | 149 | 1921 |
| Plasmid genes only | 16200 | 54.0 | 9.4 | 8.4-10.4 | 98.6 | 98.4-98.8 | 2938 | 177 |

## Resistance by gyrA / parC mutations

| gyrA muts (2=2+) | parC muts (2=2+) | susceptible | resistant | % resistant |
|---|---|---|---|---|
| 0 | 0 | 11949 | 293 | 2.4 |
| 0 | 1 | 144 | 6 | 4.0 |
| 1 | 0 | 698 | 190 | 21.4 |
| 1 | 1 | 167 | 2753 | 94.3 |

## Target mutations x plasmid gene

| target muts (2=2+) | plasmid gene | susceptible | resistant | % resistant |
|---|---|---|---|---|
| 0 | False | 11037 | 149 | 1.3 |
| 0 | True | 167 | 135 | 44.7 |
| 1 | False | 1433 | 131 | 8.4 |
| 1 | True | 6 | 40 | 87.0 |
| 2 | False | 311 | 2658 | 89.5 |
| 2 | True | 4 | 129 | 97.0 |
