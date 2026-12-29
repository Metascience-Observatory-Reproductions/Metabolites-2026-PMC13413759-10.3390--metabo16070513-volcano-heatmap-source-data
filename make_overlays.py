"""Compare the source-data files with the published Figures 2 and 3 (raster images in the
article PDF) and write overlays/figure_2_overlay.png, overlays/figure_3_overlay.png and
figure_comparison.csv.

Reads sources/10.3390--metabo16070513.pdf (article PDF from the PMC Open Access bucket,
PMC13413759.1/PMC13413759.1.pdf), the two transcribed CSVs and compare.csv (run replay.py
first). The axis calibration comes only from the figures' own tick marks (constants below).

    python make_overlays.py            # writes the overlays and figure_comparison.csv
    python make_overlays.py --ticks    # writes overlays/_tick_check_*.png to check calibration
"""

import csv
import io
import sys
from pathlib import Path

import fitz  # PyMuPDF
import matplotlib
import numpy as np
from PIL import Image

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402,F401

import fetch_sources

fetch_sources.fetch()   # downloads what this script reads into sources/, if it is not there

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.3390--metabo16070513.pdf"
OUT = HERE / "overlays"
TICKS = "--ticks" in sys.argv

# ---- Figure 2 (page 7 of the PDF, upper image, 1508 x 1207 px) -------------------------
# Tick marks measured on the embedded image (pixel column / row of the tick line):
X_TICK_PX = {-4.0: 114, 4.0: 1472}      # x-axis ticks labelled -4 and 4 (outermost)
Y_TICK_PX = {1.5: 1015, 4.5: 205}       # y-axis ticks labelled 1.5 and 4.5 (outermost)
AXES_PX = (114, 80, 1472, 1105)         # left, top, right, bottom spines
DOT_RADIUS_PX = 4                       # a file point "lands on a dot" within this distance

# ---- Figure 3 (page 7 of the PDF, lower image, 1734 x 1157 px) -------------------------
HEAT_PX = (305, 97, 1472, 1074)         # heat-map frame: left, top, right, bottom
CBAR_X = 1520                           # a column inside the colour bar
CBAR_TICK_PX = {2.0: 195, -2.0: 977}    # colour-bar ticks labelled 2.0 and -2.0
FIG3_ROWS = ["Lactic acid", "Acetic acid", "Propionic acid", "Citric acid", "Pyruvic acid",
             "Diacetyl", "Acetoin", "2,3-Butanedione", "Ethyl acetate", "Hexanal",
             "Phenylacetaldehyde", "Gamma-aminobutyric acid", "Glutamic acid", "Leucine",
             "Valine", "Alanine", "Lysine", "Tryptophan", "Xanthine", "Uracil"]  # as printed
FIG3_COLS = [f"{g}-{i}" for g in ("C", "LP", "LR", "MC") for i in range(1, 6)]
SAME_NAME = {"Gamma-aminobutyric acid": "GABA"}   # printed name -> file name
COLOUR_TOL = 0.25                                 # z-score units, colour read-off accuracy


def page_images(page_no):
    doc = fitz.open(PDF)
    page = doc[page_no]
    imgs = []
    for info in page.get_images(full=True):
        xref = info[0]
        rect = page.get_image_rects(xref)[0]
        pix = fitz.Pixmap(doc, xref)
        if pix.n - pix.alpha >= 4:
            pix = fitz.Pixmap(fitz.csRGB, pix)
        img = Image.open(io.BytesIO(pix.tobytes("png"))).convert("RGB")
        imgs.append((rect.y0, img))
    return [im for _, im in sorted(imgs, key=lambda t: t[0])]


def read_csv(name):
    with open(HERE / name, encoding="utf-8") as f:
        return list(csv.DictReader(f))


reproduced = {}
for r in read_csv("compare.csv"):
    reproduced[(r["file"], r["cell"])] = r["published"] == r["generated"]

OUT.mkdir(exist_ok=True)
fig2_img, fig3_img = page_images(6)
comparison = []

# =======================================================================================
# Figure 2: volcano plot, file values drawn at their own coordinates
# =======================================================================================
a2 = np.asarray(fig2_img).astype(int)
(xv0, xp0), (xv1, xp1) = sorted(X_TICK_PX.items())
(yv0, yp0), (yv1, yp1) = sorted(Y_TICK_PX.items())


def x_px(v):
    return xp0 + (np.asarray(v) - xv0) * (xp1 - xp0) / (xv1 - xv0)


def y_px(v):
    return yp0 + (np.asarray(v) - yv0) * (yp1 - yp0) / (yv1 - yv0)


R, G, B = a2[..., 0], a2[..., 1], a2[..., 2]
masks = {
    "Up": (R > 200) & (G < 160) & (B < 150) & (R - B > 70),             # red dots
    "Down": (B > 190) & (R < 150) & (G > 140) & (B - R > 60),           # blue dots
    "purple": (R > 140) & (R < 215) & (G < 170) & (B > 170) & (B - G > 30),
}
inside = np.zeros_like(masks["Up"])
l, t, r_, b = AXES_PX
inside[t + 2:b - 1, l + 2:r_ - 1] = True
for k in masks:
    masks[k] &= inside
any_dot = masks["Up"] | masks["Down"] | masks["purple"]

fig2 = read_csv("figure2_volcano_source_data.csv")
fx = np.array([float(r["Log2FC_LP_vs_C"]) for r in fig2])
fy = np.array([float(r["minusLog10_Pvalue"]) for r in fig2])
freg = np.array([r["Regulation"] for r in fig2])
frep = np.array([reproduced[("figure2_volcano_source_data.csv", f"C{i + 2}")]
                 and reproduced[("figure2_volcano_source_data.csv", f"D{i + 2}")]
                 for i in range(len(fig2))])
px, py = x_px(fx), y_px(fy)
y_axis_min = yv0 + (b - yp0) * (yv1 - yv0) / (yp1 - yp0)
in_axes = (px > l) & (px < r_) & (py > t) & (py < b)


def near(mask, x, y, rad=DOT_RADIUS_PX):
    xi, yi = int(round(x)), int(round(y))
    win = mask[max(yi - rad, 0):yi + rad + 1, max(xi - rad, 0):xi + rad + 1]
    return bool(win.any())


on_dot = np.array([in_axes[i] and near(any_dot, px[i], py[i]) for i in range(len(fig2))])
colour_for = {"Up": "Up", "Down": "Down", "NS": "purple"}
# placebo: the same points mirrored left-right (x -> -x) sample the figure's dot density
mirror_px = x_px(-fx)
on_dot_mirror = np.array([in_axes[i] and near(any_dot, mirror_px[i], py[i]) for i in range(len(fig2))])
on_same = np.array([in_axes[i] and near(masks[colour_for[freg[i]]], px[i], py[i])
                    for i in range(len(fig2))])

# plotted dots (connected blobs of each colour) that no file point touches
def blobs(mask):
    lab = np.zeros(mask.shape, int)
    n = 0
    ys, xs = np.nonzero(mask)
    todo = set(zip(ys.tolist(), xs.tolist()))
    while todo:
        n += 1
        stack = [todo.pop()]
        while stack:
            y, x = stack.pop()
            lab[y, x] = n
            for dy in (-1, 0, 1):
                for dx in (-1, 0, 1):
                    q = (y + dy, x + dx)
                    if q in todo:
                        todo.remove(q)
                        stack.append(q)
    return lab, n


blob_rows = []
for key, mask in masks.items():
    lab, n = blobs(mask)
    sizes = np.bincount(lab.ravel())[1:]
    real = np.nonzero(sizes >= 30)[0] + 1          # ignore anti-aliasing specks
    hit = set()
    for i in range(len(fig2)):
        if in_axes[i]:
            xi, yi = int(round(px[i])), int(round(py[i]))
            win = lab[max(yi - DOT_RADIUS_PX, 0):yi + DOT_RADIUS_PX + 1,
                      max(xi - DOT_RADIUS_PX, 0):xi + DOT_RADIUS_PX + 1]
            hit.update(win[win > 0].tolist())
    blob_rows.append((key, len(real), len([k for k in real if k in hit])))

n_file = len(fig2)
for g in ("Up", "Down", "NS"):
    m = freg == g
    comparison.append({
        "figure": "Fig. 2", "group": g, "file_values": int(m.sum()),
        "reproduced_by_replay": int((m & frep).sum()),
        "inside_axes": int((m & in_axes).sum()),
        "below_axis": int((m & (fy < y_axis_min)).sum()),
        "on_a_plotted_dot": int((m & on_dot).sum()),
        "on_a_dot_of_its_colour": int((m & on_same).sum()),
        "on_a_dot_if_x_mirrored": int((m & on_dot_mirror).sum()),
        "tolerance": f"{DOT_RADIUS_PX} px = {DOT_RADIUS_PX * (xv1 - xv0) / (xp1 - xp0):.3f} log2 units, "
                     f"{DOT_RADIUS_PX * (yv1 - yv0) / (yp0 - yp1):.3f} -log10 p units",
        "note": ""})
for key, nb, nhit in blob_rows:
    name = {"Up": "red dots", "Down": "blue dots", "purple": "purple dots"}[key]
    comparison.append({"figure": "Fig. 2", "group": f"plotted {name} (blobs)", "file_values": "",
                       "reproduced_by_replay": "", "inside_axes": nb, "below_axis": "",
                       "on_a_plotted_dot": nhit, "on_a_dot_of_its_colour": "", "on_a_dot_if_x_mirrored": "",
                       "tolerance": f"{DOT_RADIUS_PX} px",
                       "note": "blobs of touching dots count once; on_a_plotted_dot = blobs touched by a file point"})

n_on = int(on_dot.sum())
n_in = int(in_axes.sum())

h2, w2 = a2.shape[:2]
fig, axs = plt.subplots(1, 2, figsize=(2 * w2 / 150, h2 / 150 + 0.9), dpi=110)
for ax in axs:
    ax.imshow(fig2_img)
    ax.set_xlim(0, w2)
    ax.set_ylim(h2, 0)
    ax.axis("off")
axs[0].set_title("Fig. 2 as published", fontsize=12)
sel = in_axes
for g, mk in (("Up", "^"), ("Down", "v"), ("NS", "o")):
    m = sel & (freg == g)
    axs[1].scatter(px[m], py[m], s=22, marker=mk, facecolors="none",
                   edgecolors="#c00000", linewidths=0.9,
                   label=f"file value, Regulation = {g} (reproduced by replay.py)")
if TICKS:
    for v in (-4, -3, -2, -1, 0, 1, 2, 3, 4):
        axs[1].plot([x_px(v)] * 2, [b, b + 14], color="lime", lw=2)
    for v in (1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5):
        axs[1].plot([l - 14, l], [y_px(v)] * 2, color="lime", lw=2)
fig.legend(*axs[1].get_legend_handles_labels(), loc="lower right", ncol=3, fontsize=9, frameon=False)
axs[1].set_title(
    f"Fig. 2 with SourceData_Figure2 values drawn on top: {n_in} of {n_file} file points fall inside the axes,\n"
    f"{n_on} of {n_file} land on a plotted dot (±{DOT_RADIUS_PX} px; {int(on_dot_mirror.sum())} if mirrored left-right); "
    f"{int((fy < y_axis_min).sum())} lie below the axis minimum ({y_axis_min:.2f}) and cannot be drawn",
    fontsize=10)
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(OUT / ("_tick_check_figure_2.png" if TICKS else "figure_2_overlay.png"), bbox_inches="tight")
plt.close(fig)

# =======================================================================================
# Figure 3: heat map, published cells read off the colour bar; file replotted beside it
# =======================================================================================
a3 = np.asarray(fig3_img).astype(float)
(cv0, cp0), (cv1, cp1) = sorted(CBAR_TICK_PX.items())
cb_rows = np.arange(min(cp0, cp1) + 2, max(cp0, cp1) - 1)
cb_rgb = np.array([np.median(a3[y, CBAR_X - 5:CBAR_X + 6], axis=0) for y in cb_rows])
cb_val = cv0 + (cb_rows - cp0) * (cv1 - cv0) / (cp1 - cp0)

hl, ht, hr, hb = HEAT_PX
cw, ch = (hr - hl) / 20, (hb - ht) / 20
pub_heat = np.zeros((20, 20))
for i in range(20):
    for j in range(20):
        cx, cy = hl + (j + 0.5) * cw, ht + (i + 0.5) * ch
        patch = a3[int(cy) - 8:int(cy) + 9, int(cx) - 10:int(cx) + 11].reshape(-1, 3)
        rgb = np.median(patch, axis=0)
        pub_heat[i, j] = cb_val[np.argmin(((cb_rgb - rgb) ** 2).sum(1))]

fig3 = read_csv("figure3_heatmap_source_data.csv")
file_names = [r["Metabolite"] for r in fig3]
file_cols = [c for c in fig3[0] if c != "Metabolite"]
file_heat = np.array([[float(r[c]) for c in file_cols] for r in fig3])
n_rep3 = sum(reproduced[("figure3_heatmap_source_data.csv", cell)]
             for (f, cell) in reproduced if f == "figure3_heatmap_source_data.csv")

shared = [(i, file_names.index(SAME_NAME.get(nm, nm))) for i, nm in enumerate(FIG3_ROWS)
          if SAME_NAME.get(nm, nm) in file_names]
pairs_ok = pairs = 0
mean_ok = mean_n = 0
sign_same = 0
for pi, fi in shared:
    for gi in range(4):
        pub5 = pub_heat[pi, 5 * gi:5 * gi + 5]
        file6 = file_heat[fi, 6 * gi:6 * gi + 6]
        d = np.abs(pub5 - file6[:5])
        pairs += 5
        pairs_ok += int((d <= COLOUR_TOL).sum())
        mean_n += 1
        mean_ok += int(abs(pub5.mean() - file6.mean()) <= COLOUR_TOL)
        sign_same += int(np.sign(pub5.mean()) == np.sign(file6.mean()))
comparison.append({
    "figure": "Fig. 3", "group": "published cells (20 metabolites x 20 samples)",
    "file_values": f"{file_heat.size} (20 metabolites x 24 samples)",
    "reproduced_by_replay": n_rep3, "inside_axes": pub_heat.size, "below_axis": "",
    "on_a_plotted_dot": f"{len(shared)} of 20 printed metabolite names are in the file",
    "on_a_dot_of_its_colour": f"{pairs_ok} of {pairs} cell pairs (shared metabolites, samples 1-5) agree",
    "on_a_dot_if_x_mirrored": "",
    "tolerance": f"±{COLOUR_TOL} z", "note": f"group means: {mean_ok} of {mean_n} agree within ±{COLOUR_TOL}; "
                                            f"sign of group mean the same in {sign_same} of {mean_n}"})

with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(comparison[0]))
    w.writeheader()
    w.writerows(comparison)

h3, w3 = a3.shape[:2]
fig, axs = plt.subplots(1, 2, figsize=(2 * w3 / 150, h3 / 150 + 0.9), dpi=110,
                        gridspec_kw={"width_ratios": [1, 1]})
axs[0].imshow(fig3_img)
axs[0].axis("off")
axs[0].set_title("Fig. 3 as published (5 samples per group)", fontsize=12)
ax = axs[1]
cmap = matplotlib.colormaps["RdYlBu_r"]
gap = 0.25
for gi in range(4):
    x0 = gi * (6 + gap)
    ax.imshow(file_heat[:, 6 * gi:6 * gi + 6], cmap=cmap, vmin=-2, vmax=2, aspect="auto",
              extent=(x0, x0 + 6, 20, 0))
    ax.text(x0 + 3, -0.6, ["Control", "L. plantarum", "L. rhamnosus", "Mixed culture"][gi],
            ha="center", fontsize=9, color=["#4a90d9", "#e04030", "#30c060", "#f0a020"][gi],
            fontweight="bold")
ax.set_xlim(0, 4 * 6 + 3 * gap)
ax.set_ylim(20, -1.2)
ax.set_yticks(np.arange(20) + 0.5)
ax.set_yticklabels(file_names, fontsize=8)
ax.set_xticks([gi * (6 + gap) + k + 0.5 for gi in range(4) for k in range(6)])
ax.set_xticklabels(file_cols, rotation=45, fontsize=6)
for spine in ax.spines.values():
    spine.set_visible(False)
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-2, 2))
fig.colorbar(sm, ax=ax, fraction=0.04, pad=0.02).set_label("Z-score (file values)", fontsize=8)
ax.set_title(
    f"Fig. 3 replotted from SourceData_Figure3_Heatmap_Top20_Metabolites.csv\n"
    f"(all {n_rep3} cells reproduced by replay.py; 6 samples per group; "
    f"{len(shared)} of the 20 printed metabolites are in the file;\n"
    f"{pairs_ok} of {pairs} shared cells agree with the published colour within ±{COLOUR_TOL})",
    fontsize=9)
fig.tight_layout()
if not TICKS:
    fig.savefig(OUT / "figure_3_overlay.png", bbox_inches="tight")
plt.close(fig)

for row in comparison:
    print(row)
