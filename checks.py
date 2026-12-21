"""Consistency checks on the source-data files that need no random-number generator.

Reads figure2_volcano_source_data.csv, figure3_heatmap_source_data.csv and
figure6_roc_source_data.csv (copies of SourceData_Figure2/3/6 from the supplementary zip
metabolites-16-00513-s001.zip) and figure_comparison.csv (written by make_overlays.py).
"""

import csv
import math
import re
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def rows(name):
    with open(HERE / name, encoding='utf-8') as f:
        return list(csv.DictReader(f))


fig2 = rows('figure2_volcano_source_data.csv')
fig3 = rows('figure3_heatmap_source_data.csv')
x = np.array([float(r['Log2FC_LP_vs_C']) for r in fig2])
y = np.array([float(r['minusLog10_Pvalue']) for r in fig2])
reg = np.array([r['Regulation'] for r in fig2])
p = 10.0 ** (-y)
n_obs = 0


def obs(text):
    global n_obs
    n_obs += 1
    print(f'{n_obs}. {text}')


# 1. counts
c = Counter(reg)
obs(f"Figure 2 file: {len(fig2)} rows; Regulation Up {c['Up']}, Down {c['Down']}, NS {c['NS']} "
    f"(Up + Down = {c['Up'] + c['Down']}). The text reports 312 significant, 186 up, 126 down.")

# 2. thresholds
for g in ('Up', 'Down', 'NS'):
    m = reg == g
    obs(f"Figure 2 file, {g}: Log2FC {x[m].min():.4f} to {x[m].max():.4f}; "
        f"p = 10^-minusLog10_Pvalue {p[m].min():.6f} to {p[m].max():.4f}; "
        f"{int((p[m] < 0.05).sum())} of {int(m.sum())} with p < 0.05")

# 3. named metabolites against the text
TEXT_FC = {'Lactic acid': 8.42, 'Acetic acid': 6.18, 'Diacetyl': 5.73, 'Acetoin': 4.95, '2,3-Butanedione': 4.62}
for name, fc in TEXT_FC.items():
    r = next(r for r in fig2 if r['Metabolite'] == name)
    lf = float(r['Log2FC_LP_vs_C'])
    obs(f"Figure 2 file row '{name}': Log2FC {lf:.4f} (FC {2 ** lf:.2f}), minusLog10_Pvalue "
        f"{float(r['minusLog10_Pvalue']):.3f} (p {10 ** -float(r['minusLog10_Pvalue']):.4f}), {r['Regulation']}; "
        f"the text gives FC = {fc} (log2 {math.log2(fc):.2f}), p < 0.001")

# 4. templated names
suffix = r'-(2|3|4|D|L|phosphate|sulfate|glucoside|acetate)$'
base = [re.sub(suffix, '', r['Metabolite']) for r in fig2]
per_base = Counter(base)
obs(f"Figure 2 file names: {len(per_base)} base names; {sum(v == 10 for v in per_base.values())} appear with "
    f"the same 10 forms (base, -2, -3, -4, -D, -L, -phosphate, -sulfate, -glucoside, -acetate); "
    f"{[k for k, v in per_base.items() if v != 10]} has {[v for v in per_base.values() if v != 10]}. "
    f"'Diacetyl' and '2,3-Butanedione' are both base names.")

# 5. classes
cls = Counter(r['Class'] for r in fig2)
obs(f"Figure 2 file classes: {dict(cls)}. The text: organic acids n = 271, amino acids and derivatives 203, "
    f"carbohydrates 152, nucleotides 102, lipids 68, others 51.")

# 7. heatmap z-scoring and layout
H = np.array([[float(r[k]) for k in r if k != 'Metabolite'] for r in fig3])
cols = [k for k in fig3[0] if k != 'Metabolite']
obs(f"Figure 3 file: {H.shape[0]} metabolites x {H.shape[1]} samples ({Counter(c.split('_')[0] for c in cols)}); "
    f"row means within {np.abs(H.mean(1)).max():.1e} of 0 and row SDs (ddof 0) within "
    f"{np.abs(H.std(1) - 1).max():.1e} of 1. Figure 3 as printed has 5 samples per group (C-1 to MC-5).")

PRINTED = ["Lactic acid", "Acetic acid", "Propionic acid", "Citric acid", "Pyruvic acid", "Diacetyl", "Acetoin",
           "2,3-Butanedione", "Ethyl acetate", "Hexanal", "Phenylacetaldehyde", "Gamma-aminobutyric acid",
           "Glutamic acid", "Leucine", "Valine", "Alanine", "Lysine", "Tryptophan", "Xanthine", "Uracil"]
names = [r['Metabolite'] for r in fig3]
printed_as_file = ['GABA' if n == 'Gamma-aminobutyric acid' else n for n in PRINTED]
shared = [n for n in names if n in printed_as_file]
obs(f"Figure 3 metabolites: {len(shared)} of 20 are in both the file and the printed figure; only in the file: "
    f"{[n for n in names if n not in printed_as_file]}; only in the figure: "
    f"{[n for n in PRINTED if (('GABA' if n == 'Gamma-aminobutyric acid' else n) not in names)]}")

# 8. group means per heatmap row, file
groups = ['C', 'LP', 'LR', 'MC']
gm = {n: [H[i, 6 * g:6 * g + 6].mean() for g in range(4)] for i, n in enumerate(names)}
for n in ('Lactic acid', 'Citric acid', 'Succinic acid', 'GABA', 'Trehalose'):
    obs(f"Figure 3 file '{n}': group means " + ', '.join(f'{g} {v:+.2f}' for g, v in zip(groups, gm[n])))

# 9. ROC source data
ROC_K = {'E_coli_O157_H7': 1.335, 'Salmonella_enterica': 1.305, 'Listeria_monocytogenes': 1.32}
TEXT_AUC = {'E_coli_O157_H7': 0.89, 'Salmonella_enterica': 0.87, 'Listeria_monocytogenes': 0.88}
roc = rows('figure6_roc_source_data.csv')
for pat, k in ROC_K.items():
    f = np.array([float(r['FPR']) for r in roc if r['Pathogen'] == pat])
    t = np.array([float(r['TPR']) for r in roc if r['Pathogen'] == pat])
    dev = np.abs(t - (1 - (1 - f) ** k)).max()
    auc = float(np.sum((f[1:] - f[:-1]) * (t[1:] + t[:-1]) / 2))
    obs(f"Figure 6 file, {pat}: {len(f)} points, FPR = 0, 1/49, ..., 1 (max step error "
        f"{np.abs(f - np.linspace(0, 1, len(f))).max():.1e}); TPR = 1 - (1 - FPR)^{k} to within {dev:.1e}; "
        f"trapezoid AUC {auc:.3f}; the text and legend give AUC = {TEXT_AUC[pat]}")

# 10. figure comparison
for r in rows('figure_comparison.csv'):
    obs('figure comparison: ' + '; '.join(f'{k} = {v}' for k, v in r.items() if v != ''))
