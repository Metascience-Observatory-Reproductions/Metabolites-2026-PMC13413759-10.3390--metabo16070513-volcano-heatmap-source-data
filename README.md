# Reproducing data in "Untargeted Metabolomics Reveals Distinct Metabolic Signatures of Lactic Acid Bacteria in Food Fermentation and the Same Pipeline Applied to Foodborne Pathogen Detection" with a random number generator

**Summary**

- Every number in the source data for Figure 2 (the volcano plot: 847 log2 fold changes, 847 −log10 p-values and the 847 Up/Down/NS labels) and Figure 3 (the heat map: 480 z-scores) equals the output of one short NumPy program seeded with `np.random.seed(2026)`: 3,021 of 3,021 cells, exactly, to every printed digit (up to 17 significant digits).
- The recipe: fold changes are `normal(0, 0.3)`, p-values `uniform(0.01, 0.95)`; 312 rows are picked at random and given `uniform(1, 3.2)` or `uniform(-3, -1)` fold changes and `uniform(0.000001, 0.049)` p-values. The heat map continues the same stream: group means plus `normal(0, 0.15)` noise, z-scored per row.
- The paper presents the files as "processed source data supporting the findings" (Data Availability Statement). We found no statement that the values were simulated.
- The published Figures 2 and 3 are not drawn from these files. Of the file's 847 volcano points, 496 lie below the plotted y-axis range. The 351 inside it land on a plotted dot no more often than the same points mirrored left-right (123 against 136). The heat-map file has 6 samples per group where Figure 3 shows 5, and 7 of its 20 metabolites are not in the figure.

## Paper

Hao Li, Yuchen Tao. "Untargeted Metabolomics Reveals Distinct Metabolic Signatures of Lactic Acid Bacteria in Food Fermentation and the Same Pipeline Applied to Foodborne Pathogen Detection". *Metabolites* 2026, 16(7), 513. DOI: [10.3390/metabo16070513](https://doi.org/10.3390/metabo16070513). Europe PMC: [PMC13413759](https://europepmc.org/article/PMC/PMC13413759).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** The paper's supplementary file is the zip archive `metabolites-16-00513-s001.zip`, linked from the article page at <https://www.mdpi.com/article/10.3390/metabo16070513/s1> (also in the PMC Open Access record of PMC13413759). In it:
   - `SourceData_Figure2_Volcano_All_Metabolites.csv`: columns `Log2FC_LP_vs_C` (C2:C848), `minusLog10_Pvalue` (D2:D848) and `Regulation` (E2:E848), all 847 rows.
   - `SourceData_Figure3_Heatmap_Top20_Metabolites.csv`: the 20 × 24 block B2:Y21 (columns `C_1` to `MC_6`).

   `figure2_volcano_source_data.csv` and `figure3_heatmap_source_data.csv` in this repository are byte-for-byte copies of those two files, so you can check them against the originals.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Metabolites-2026-PMC13413759-10.3390--metabo16070513-volcano-heatmap-source-data.git
   cd Metabolites-2026-PMC13413759-10.3390--metabo16070513-volcano-heatmap-source-data
   ```
3. **Install.** Python 3, then:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState` (`np.random.seed`), whose stream has not changed between NumPy versions. `pymupdf`, `matplotlib` and `pillow` are only needed for `make_overlays.py`.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Figure 2 Log2FC_LP_vs_C: 847 of 847 cells equal the generated value
   Figure 2 minusLog10_Pvalue: 847 of 847 cells equal the generated value
   Figure 2 Regulation: 847 of 847 cells equal the generated value
   Figure 3 z-scores: 480 of 480 cells equal the generated value
   (minusLog10_Pvalue with this machine's np.log10 instead of a correctly rounded log10: 721 of 847 cells equal, the rest differ in the last binary digit.)

   3021 of 3021 published cells reproduced exactly (NumPy RandomState, seed 2026).
   ```
   Success is the last line `3021 of 3021 ...` and exit status 0. The script writes `compare.csv` with the published value, the generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into a plain Python session:
   ```python
   import numpy as np
   np.random.seed(2026)
   log2fc = np.random.normal(0, 0.3, 847)
   pval = np.random.uniform(0.01, 0.95, 847)
   print(log2fc[1:5])
   print(-np.log10(pval[1:5]))
   ```
   It prints:
   ```
   [-0.41786219  0.0934712  -0.00397046  0.43491232]
   [1.22039751 0.49303718 1.10572382 0.05567411]
   ```
   These equal rows 3-6 of `SourceData_Figure2_Volcano_All_Metabolites.csv` (Lactic acid-2, -3, -4, -D):

   | cell | published | cell | published |
   |---|---|---|---|
   | C3 | -0.417862190348719 | D3 | 1.2203975106744607 |
   | C4 | 0.09347120025188481 | D4 | 0.493037183896574 |
   | C5 | -0.003970463974413947 | D5 | 1.1057238206004467 |
   | C6 | 0.4349123182595642 | D6 | 0.05567410723573155 |

## Dataset

The supplementary zip holds one CSV per figure. The Figure 2 file has one row per annotated metabolite (847, the number the paper reports). The Figure 3 file has the z-scored abundances of 20 metabolites in 24 samples (6 per group: C, LP, LR, MC).

What the paper says:

- Figure 2 caption: "Volcano plot showing differential metabolites between the L. plantarum -fermented group and the control group. Red dots indicate upregulated metabolites (fold change > 2, p < 0.05); blue dots indicate downregulated metabolites (fold change < 0.5, p < 0.05)".
- Figure 3 caption: "Heatmap showing the normalized abundance (Z-score) of 20 key metabolites across all experimental samples."
- Results 3.2: "A total of 312 metabolites met the significance thresholds (FC > 2 or <0.5, p < 0.05), of which 186 were upregulated and 126 downregulated." and "The volcano plot ( Figure 2 ) visualizes the distribution of all metabolites relative to the L. plantarum vs. control contrast."
- Methods 2.4: "Fermentation was carried out at 30 °C for 48 h, with six biological replicates per group."
- Data Availability Statement: "All processed source data supporting the findings of this study are provided as Supplementary Files ."

The Methods describe processing in MassHunter, AMDIS, MetaboAnalyst, Progenesis QI and SIMCA-P+, and ROC analysis with pROC in R. We found no sentence about simulated, synthetic or randomly generated values. A search of the article for "simulat", "random", "synthetic", "seed", "hypothetical", "illustrat" and "example" finds only "biosynthetic" and two uses of "example" ("For example, glucose detected by UPLC-Q-TOF-MS" and "a concrete example of such standardization"), none about the data.

## Finding

```python
import numpy as np
from decimal import Decimal, getcontext

getcontext().prec = 60
np.random.seed(2026)
n = 847

# Figure 2 source data: one row per metabolite
log2fc = np.random.normal(0, 0.3, n)                 # Log2FC_LP_vs_C, all rows
pval = np.random.uniform(0.01, 0.95, n)              # p-value, all rows

sig = np.random.choice(n, 312, replace=False)        # rows that become significant
up = np.random.choice(sig, 186, replace=False)       # 186 of them "Up"
down = np.array(list(set(sig) - set(up)))            # the other 126 "Down"

log2fc[up] = np.random.uniform(1, 3.2, 186)          # Up fold changes
log2fc[down] = np.random.uniform(-3, -1, 126)        # Down fold changes
pval[up] = np.random.uniform(1e-6, 0.049, 186)       # Up p-values
pval[down] = np.random.uniform(1e-6, 0.049, 126)     # Down p-values

minus_log10_p = [float(-Decimal(float(p)).log10()) for p in pval]   # minusLog10_Pvalue

regulation = ['NS'] * n                              # Regulation
for i in up:
    regulation[i] = 'Up'
for i in down:
    regulation[i] = 'Down'

# Figure 3 source data: 20 metabolites, groups C, LP, LR, MC, 6 samples each
means_A = [-1.2, 1.5, 0.3, 0.6]    # Lactic, Acetic, Diacetyl, Acetoin, 2,3-Butanedione, Pyruvic
means_B = [-1.2, 0.4, 1.4, 0.6]    # GABA, Glutamic, Leucine, Valine, Alanine, Phenylalanine, Proline, Lysine
means_D = [1.2, -1.4, -0.2, -0.5]  # Citric, Succinic, Fumaric, Malic
means_T = [-1.0, 1.2, 0.5, 0.7]    # Trehalose, Inosine
row_means = [means_A, means_A, means_A, means_A, means_A,
             means_B, means_B, means_B, means_B, means_B,
             means_D, means_D, means_A, means_B, means_T,
             means_D, means_D, means_B, means_B, means_T]

heatmap = []
for means in row_means:                              # one metabolite (row) at a time
    raw = []
    for m in means:                                  # C, LP, LR, MC
        raw.extend(np.random.normal(m, 0.15, 6))
    raw = np.array(raw)
    heatmap.append((raw - raw.mean()) / raw.std())  # z-score across the 24 samples
```

- **Distributions.** NS fold changes are normal with mean 0 and SD 0.3. Up fold changes are uniform on [1, 3.2], Down ones uniform on [−3, −1]. p-values are uniform on [0.01, 0.95] for NS rows and on [0.000001, 0.049] for Up and Down rows. The file stores −log10 of the p-value. Heat-map rows are four group means plus normal noise with SD 0.15, then z-scored.
- **Stream order.** 847 normals, 847 uniforms, a random choice of 312 rows, a random choice of 186 of those, then 186 + 126 fold changes, 186 + 126 p-values, then 20 × 24 heat-map normals. Each step starts where the previous one ended. Nothing is skipped.
- **Labels.** `Regulation` is not computed from thresholds. It is the random row choice itself. Because the Up/Down values are drawn above |log2FC| = 1 and p = 0.049, the labels agree with the caption's thresholds.
- **Heat map.** Z-scoring removes the level and scale of each row, so only the group means relative to the noise SD (0.15) are fixed by the data. The constants above are the round values that give the published values exactly, to every printed digit. Doubling all of them gives the same file.
- The paper does not say that any of these values were simulated.

To run and check this, see "How to reproduce".

## Published vs generated values

Figure 2 source data (first and last five rows):

<table>
<tr><th rowspan="2">row</th><th rowspan="2">Metabolite</th><th colspan="2">Log2FC_LP_vs_C</th><th colspan="2">minusLog10_Pvalue</th><th colspan="2">Regulation</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>Lactic acid</td><td>2.1763178473441736</td><td>2.1763178473441736</td><td>1.9239488704046588</td><td>1.9239488704046588</td><td>Up</td><td>Up</td></tr>
<tr><td>2</td><td>Lactic acid-2</td><td>-0.417862190348719</td><td>-0.417862190348719</td><td>1.2203975106744607</td><td>1.2203975106744607</td><td>NS</td><td>NS</td></tr>
<tr><td>3</td><td>Lactic acid-3</td><td>0.09347120025188481</td><td>0.09347120025188481</td><td>0.493037183896574</td><td>0.493037183896574</td><td>NS</td><td>NS</td></tr>
<tr><td>4</td><td>Lactic acid-4</td><td>-0.003970463974413947</td><td>-0.003970463974413947</td><td>1.1057238206004467</td><td>1.1057238206004467</td><td>NS</td><td>NS</td></tr>
<tr><td>5</td><td>Lactic acid-D</td><td>0.4349123182595642</td><td>0.4349123182595642</td><td>0.05567410723573155</td><td>0.05567410723573155</td><td>NS</td><td>NS</td></tr>
<tr><td colspan="8">rows 6-842 in <code>compare.csv</code></td></tr>
<tr><td>843</td><td>Cholesterol-3</td><td>2.0668378858847687</td><td>2.0668378858847687</td><td>1.3257486649698085</td><td>1.3257486649698085</td><td>Up</td><td>Up</td></tr>
<tr><td>844</td><td>Cholesterol-4</td><td>0.34414898275795414</td><td>0.34414898275795414</td><td>0.19724681204536637</td><td>0.19724681204536637</td><td>NS</td><td>NS</td></tr>
<tr><td>845</td><td>Cholesterol-D</td><td>2.824119725565393</td><td>2.824119725565393</td><td>2.0354268051051143</td><td>2.0354268051051143</td><td>Up</td><td>Up</td></tr>
<tr><td>846</td><td>Cholesterol-L</td><td>1.7711467137619876</td><td>1.7711467137619876</td><td>1.8332648437226962</td><td>1.8332648437226962</td><td>Up</td><td>Up</td></tr>
<tr><td>847</td><td>Cholesterol-phosphate</td><td>0.532085254325303</td><td>0.532085254325303</td><td>0.5867654401162873</td><td>0.5867654401162873</td><td>NS</td><td>NS</td></tr>
</table>

Figure 3 source data (first and last two rows, five of the 24 columns):

<table>
<tr><th rowspan="2">Metabolite</th><th colspan="2">C_1</th><th colspan="2">C_2</th><th colspan="2">LP_1</th><th colspan="2">LR_1</th><th colspan="2">MC_6</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>Lactic acid</td><td>-1.4862657986905141</td><td>-1.4862657986905141</td><td>-1.5468422376637385</td><td>-1.5468422376637385</td><td>1.3707814055203127</td><td>1.3707814055203127</td><td>-0.09351029749336714</td><td>-0.09351029749336714</td><td>0.26061602523335625</td><td>0.26061602523335625</td></tr>
<tr><td>Acetic acid</td><td>-1.6338189510838101</td><td>-1.6338189510838101</td><td>-1.3902609536429311</td><td>-1.3902609536429311</td><td>1.2491376094541353</td><td>1.2491376094541353</td><td>0.19780793886229595</td><td>0.19780793886229595</td><td>-0.00043482445374657444</td><td>-0.00043482445374657444</td></tr>
<tr><td colspan="11">rows 3-18 and the other columns in <code>compare.csv</code></td></tr>
<tr><td>Lysine</td><td>-1.4786295840712869</td><td>-1.4786295840712869</td><td>-1.3769309463536572</td><td>-1.3769309463536572</td><td>0.08719685681319062</td><td>0.08719685681319062</td><td>0.9492044512432616</td><td>0.9492044512432616</td><td>0.2040634859127898</td><td>0.2040634859127898</td></tr>
<tr><td>Inosine</td><td>-1.596586017343235</td><td>-1.596586017343235</td><td>-1.598616315639247</td><td>-1.598616315639247</td><td>0.9695680440420913</td><td>0.9695680440420913</td><td>0.3073785647507512</td><td>0.3073785647507512</td><td>0.6331383594774475</td><td>0.6331383594774475</td></tr>
</table>

## Figures 2 and 3 compared with the source data

`make_overlays.py` calibrates each figure (raster images in the article PDF) from its own tick marks and draws the files' values on it (`figure_comparison.csv`):

| figure, group | file values | inside the plotted range | on a plotted dot (±4 px = ±0.024 log2 units) | same points mirrored left-right |
|---|---|---|---|---|
| Fig. 2, Up | 186 | 186 | 58 | 79 |
| Fig. 2, Down | 126 | 126 | 52 | 47 |
| Fig. 2, NS | 535 | 39 (496 below the axis) | 13 | 10 |
| Fig. 3 | 480 cells (20 × 24) | 13 of 20 metabolites printed | 77 of 260 shared cells within ±0.25 z | |

- **Figure 2 does not plot the file's values.** Figure 2's y axis starts at −log10 p = 1.17, and all its dots lie above the p = 0.05 line. 496 of the file's 535 NS rows lie below 1.17. The file's 312 Up/Down points touch a plotted dot about as often as the same points mirrored left-right (110 against 126). Of the figure's 176 red, 169 blue and 353 purple dot blobs, 47, 34 and 16 are touched by a file point. The labelled Lactic acid dot is one of the highest red dots in the figure (see the overlay). The file's Lactic acid row (2.18, 1.92) lies in the lower part of the Up cloud.
- **Figure 3 plots another table.** The printed heat map has 5 samples per group and includes Propionic acid, Ethyl acetate, Hexanal, Phenylacetaldehyde, Tryptophan, Xanthine and Uracil. The file has 6 samples per group and includes Succinic acid, Phenylalanine, Trehalose, Fumaric acid, Malic acid, Proline and Inosine instead. For the 13 shared metabolites, 77 of 260 cells (samples 1-5) agree with the colour read from the published colour bar within ±0.25. The group mean has the same sign in 43 of 52 metabolite-group pairs.

## Figure overlays

Left: the figure as published. Right: in Fig. 2, the file's values (open red markers, all reproduced by `replay.py`) at their own coordinates. In Fig. 3, the file replotted with the same colour scale (−2 to 2), group order and layout.

![Fig. 2: published, and with the source data values drawn on top](overlays/figure_2_overlay.png)

Fig. 2 of Li et al. 2026 (CC BY 4.0), with the source data values drawn on top.

![Fig. 3: published, and with the source data values drawn on top](overlays/figure_3_overlay.png)

Fig. 3 of Li et al. 2026 (CC BY 4.0), with the source data values replotted beside it.

## Supporting observations

`python checks.py` prints 28 numbered observations. The main ones:

1. The Figure 2 file has 186 Up, 126 Down and 535 NS rows, the same counts as the text ("of which 186 were upregulated and 126 downregulated"). The 24 NS rows with p < 0.05 are what the caption calls purple dots.
2. The five compounds the text names as most elevated have other values in the file. Lactic acid: file FC 4.52, p 0.0119; text "FC = 8.42, p < 0.001". Acetic acid: 7.46 and 0.0074; text 6.18. Diacetyl: FC 0.88, p 0.81, NS; text 5.73. Acetoin: FC 0.36, Down; text 4.95. 2,3-Butanedione: FC 0.98, NS; text 4.62.
3. The 847 names are 85 base names, 84 of them each with the same ten forms (base, -2, -3, -4, -D, -L, -phosphate, -sulfate, -glucoside, -acetate) and Cholesterol with seven. Both "Diacetyl" and "2,3-Butanedione" (two names for the same compound) are base names.
4. The file has five classes (Organic acid 200, Amino acid 230, Carbohydrate 160, Nucleotide 170, Lipid 87). The text reports six (271, 203, 152, 102, 68, 51).
5. Each heat-map row has mean 0 and SD 1 to within 2.2e-16. The file has 6 samples per group; Figure 3 shows 5.
6. The Figure 6 source data (`figure6_roc_source_data.csv`, not a random draw) follows TPR = 1 − (1 − FPR)^k exactly, with FPR in 49 equal steps and k = 1.335, 1.305 and 1.32. The trapezoid areas under these curves are 0.572, 0.566 and 0.569. The text and legend give AUC 0.89, 0.87 and 0.88.

## Not explained

- Which data the published Figures 2, 3 and 6 were drawn from: in all three, the supplied source data differ from the figure or the text (above).
- The other source-data files in the zip (Figure 1 PCA/PLS-DA scores, Figure 4A VIP scores, Figure 4B class counts, Figure 5 KEGG table, Table 1 biomarkers) are short, two-decimal or hand-sized tables. A CPU `rngdetect screen` of the Figure 1 and Figure 6 files found nothing. The Figure 4-5 and Table 1 files were not screened.
- None of the 3,021 cells is left unexplained.

## Open checks

- Look at the raw mass-spectrometry files, which the Data Availability Statement says "are available from the corresponding author upon reasonable request".
- Compare Figures 1, 4, 5 and 6 with their source-data files the way Figures 2 and 3 are compared here.
- No earlier version (preprint, thesis, conference paper) was found; a Europe PMC title search returns only this article.

## Technical notes

- **Normals.** `np.random.normal` in the legacy `RandomState` uses the polar method, which makes normals in pairs. 847 is odd, so one spare normal is cached, and the uniform draws that follow do not use it. The heat-map normals start with that cached value. Replaying the calls in order, as above, handles this.
- **Row choice.** `np.random.choice(n, k, replace=False)` permutes all `n` indices and keeps the first `k`. It consumes a variable number of 32-bit words (bounded integers by rejection). Counted from the end of the 847 normals, the two choices end at 32-bit word 3,356, where the fold-change uniforms begin.
- **Down order.** `list(set(sig) - set(up))` lists the 126 Down rows in CPython's set order: for a set table of 512 slots, by row index modulo 512 (row 536 comes between rows 20 and 26). The Down fold changes and p-values are assigned in that order. A sorted Down list reproduces the same set of values but puts them on the wrong rows.
- **log10.** The file's `minusLog10_Pvalue` equals the correctly rounded −log10 of the generated p-value in all 847 cells. With this machine's `np.log10`, 721 match exactly and 126 differ in the last binary digit (one unit in the last place). So the platform that wrote the file rounded log10 differently from this one. `replay.py` uses Python's `decimal` module for a correctly rounded result.
- **The screen.** It flagged 31 cells in three runs of 10-11 NS rows (rows 51-60, 558-567, 745-755). Those are the stretches where no Up/Down row breaks up the `normal(0, 0.3)` sequence for long enough to clear its evidence threshold. The rest of the file was reconstructed by hand from there.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | , column 'Log2FC_LP_vs_C' | `np.random.seed(2026)`, then `np.random.normal(0, 0.3, 755)` | — | 744–754 | 11 of 11 |
| F1B2 | , column 'Log2FC_LP_vs_C' | `np.random.seed(2026)`, then `np.random.normal(0, 0.3, 60)` | — | 50–59 | 10 of 10 |
| F1B3 | , column 'Log2FC_LP_vs_C' | `np.random.seed(2026)`, then `np.random.normal(0, 0.3, 567)` | — | 557–566 | 10 of 10 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `figure2_volcano_source_data.csv` | copy of `SourceData_Figure2_Volcano_All_Metabolites.csv` from the supplementary zip |
| `figure3_heatmap_source_data.csv` | copy of `SourceData_Figure3_Heatmap_Top20_Metabolites.csv` |
| `figure6_roc_source_data.csv` | copy of `SourceData_Figure6_ROC.csv` (used by `checks.py` only) |
| `replay.py` | regenerates both files from seed 2026, compares every cell, writes `compare.csv` |
| `compare.csv` | published, generated and diff for all 3,021 cells |
| `checks.py` | consistency checks that need no generator |
| `make_overlays.py` | draws the files on the published Figures 2 and 3; writes `overlays/` and `figure_comparison.csv` (needs the article PDF in `sources/`) |
| `fetch_sources.py` | downloads the published PDF that the figure scripts read into `sources/` (public PMC Open Access copy, SHA-256 checked); the scripts call it themselves |
| `figure_comparison.csv` | per-figure agreement counts |
| `overlays/` | `figure_2_overlay.png`, `figure_3_overlay.png` |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py   # first downloads what it reads into sources/ (fetch_sources.py)
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "This research was funded by the Anhui Provincial Department of Education, China, grant numbers gxyqZD2017136 and 2023hxkc040."
