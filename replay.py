"""Regenerate the Figure 2 and Figure 3 source-data files of Li & Tao, Metabolites 2026
(doi:10.3390/metabo16070513) with NumPy's legacy RandomState seeded with 2026, and compare
every cell with the published files.

Published:  figure2_volcano_source_data.csv  (SourceData_Figure2_Volcano_All_Metabolites.csv)
            figure3_heatmap_source_data.csv  (SourceData_Figure3_Heatmap_Top20_Metabolites.csv)
Writes:     compare.csv  (published, generated, diff for every cell)
Exit status 0 only if every published number equals the generated one exactly (same
shortest repr, i.e. the same 64-bit float) and every Regulation label is the same.
"""

import csv
import sys
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
getcontext().prec = 60


def log10_correctly_rounded(p):
    """-log10(p) rounded once to the nearest double (stdlib decimal, 60 digits)."""
    return float(-Decimal(float(p)).log10())


# ---------------------------------------------------------------------------------------
# The generating program: one seed, all draws in order
# ---------------------------------------------------------------------------------------
np.random.seed(2026)
n = 847

# Figure 2 (volcano): one value per metabolite row
log2fc = np.random.normal(0, 0.3, n)                    # normals 0-846
pval = np.random.uniform(0.01, 0.95, n)                 # uniforms, one per row
sig = np.random.choice(n, 312, replace=False)           # the 312 "significant" rows
up = np.random.choice(sig, 186, replace=False)          # 186 of them "Up"
down = np.array(list(set(sig) - set(up)))               # the other 126, Python set order
log2fc[up] = np.random.uniform(1, 3.2, 186)
log2fc[down] = np.random.uniform(-3, -1, 126)
pval[up] = np.random.uniform(1e-6, 0.049, 186)
pval[down] = np.random.uniform(1e-6, 0.049, 126)
minus_log10_p = [log10_correctly_rounded(p) for p in pval]
regulation = ['NS'] * n
for i in up:
    regulation[i] = 'Up'
for i in down:
    regulation[i] = 'Down'

# Figure 3 (heatmap): 20 metabolites x 4 groups x 6 samples, z-scored per metabolite
GROUP_MEANS = {
    'A': [-1.2, 1.5, 0.3, 0.6],    # C, LP, LR, MC
    'B': [-1.2, 0.4, 1.4, 0.6],
    'D': [1.2, -1.4, -0.2, -0.5],
    'T': [-1.0, 1.2, 0.5, 0.7],
}
HEATMAP_PATTERN = ['A', 'A', 'A', 'A', 'A', 'B', 'B', 'B', 'B', 'B',
                   'D', 'D', 'A', 'B', 'T', 'D', 'D', 'B', 'B', 'T']
heatmap = []
for pattern in HEATMAP_PATTERN:
    raw = np.concatenate([np.random.normal(m, 0.15, 6) for m in GROUP_MEANS[pattern]])
    heatmap.append((raw - raw.mean()) / raw.std())


# ---------------------------------------------------------------------------------------
# Compare with the published files
# ---------------------------------------------------------------------------------------
def diff_text(pub, gen):
    d = float(pub) - gen
    return '0' if d == 0 else f'{d:.2e}'


out = []
tally = {}


def record(key, ok):
    t = tally.setdefault(key, [0, 0])
    t[0] += ok
    t[1] += 1


with open(HERE / 'figure2_volcano_source_data.csv', encoding='utf-8') as f:
    fig2 = list(csv.reader(f))
cols2 = fig2[0]
for i, row in enumerate(fig2[1:]):
    for j, gen in ((2, float(log2fc[i])), (3, minus_log10_p[i])):
        pub = row[j]
        record(f'Figure 2 {cols2[j]}', pub == repr(gen))
        out.append({'file': 'figure2_volcano_source_data.csv', 'row': i + 1, 'cell': f'{"ABCDE"[j]}{i + 2}',
                    'metabolite': row[0], 'column': cols2[j], 'published': pub,
                    'generated': repr(gen), 'diff': diff_text(pub, gen)})
    record('Figure 2 Regulation', row[4] == regulation[i])
    out.append({'file': 'figure2_volcano_source_data.csv', 'row': i + 1, 'cell': f'E{i + 2}',
                'metabolite': row[0], 'column': 'Regulation', 'published': row[4],
                'generated': regulation[i], 'diff': ''})

with open(HERE / 'figure3_heatmap_source_data.csv', encoding='utf-8') as f:
    fig3 = list(csv.reader(f))
cols3 = fig3[0]
for i, row in enumerate(fig3[1:]):
    for j in range(1, 25):
        gen = float(heatmap[i][j - 1])
        pub = row[j]
        record('Figure 3 z-scores', pub == repr(gen))
        letter = chr(ord('A') + j) if j < 26 else 'A' + chr(ord('A') + j - 26)
        out.append({'file': 'figure3_heatmap_source_data.csv', 'row': i + 1, 'cell': f'{letter}{i + 2}',
                    'metabolite': row[0], 'column': cols3[j], 'published': pub,
                    'generated': repr(gen), 'diff': diff_text(pub, gen)})

with open(HERE / 'compare.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

ok = n_all = 0
for key, (k_ok, k_n) in tally.items():
    print(f'{key}: {k_ok} of {k_n} cells equal the generated value')
    ok += k_ok
    n_all += k_n
same_np = sum(repr(float(v)) == r[3] for v, r in zip(-np.log10(pval), fig2[1:]))
print(f'(minusLog10_Pvalue with this machine\'s np.log10 instead of a correctly rounded log10: '
      f'{same_np} of {n} cells equal, the rest differ in the last binary digit.)')
print(f'\n{ok} of {n_all} published cells reproduced exactly (NumPy RandomState, seed 2026).')
sys.exit(0 if ok == n_all else 1)
