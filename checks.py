"""Consistency checks on Fig. 3b of Pang et al. (Nat Methods 2025), from the transcribed CSV files.

    python checks.py

1-2  the axis calibration and how the AP values were read
3    the bars and error bars are the mean and SD of the plotted dots
4    the dots follow one seeded normal stream, with a mean-proportional SD
5    the specificity of that match (dots of two other panels, x positions of Fig. 3b)
6    the figure's significance labels against the dots and against Supplementary Table 10
"""
import csv
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view as windows
from scipy import stats

HERE = Path(__file__).resolve().parent
rd = lambda name: list(csv.DictReader(open(HERE / name)))
dots = rd("celltype_fig3b_dots.csv")
bars = rd("celltype_fig3b_bars.csv")
axis = rd("celltype_fig3b_axis.csv")
PLAT = ["CellImage", "Fluorescence", "Nonfluorescence", "Cytoplasmic", "Other microscopy", "Nonmicroscopy"]
METH = ["Cellpose2", "CelloType", "CelloType_C"]

y = np.array([float(r["y_pt"]) for r in dots])
ap = np.array([float(r["Mean average precision"]) for r in dots]).reshape(18, 10)  # drawing order
x = np.array([float(r["x_pt"]) for r in dots]).reshape(18, 10)
# drawing order is platform-major (3 bars per platform); the stream order is method-major
stream_block = [m * 6 + p for p in range(6) for m in range(3)]

print("1. axis calibration")
tv = np.array([float(r["tick (Mean average precision)"]) for r in axis])
ty = np.array([float(r["y_pt"]) for r in axis])
b1, a1 = np.polyfit(ty, tv, 1)
print(f"   ticks at y = {', '.join(f'{v:.4f}' for v in ty)} pt; spacings {np.diff(ty).round(4).tolist()} pt")
print(f"   scale {1 / -b1:.4f} pt per 1.0 of AP; ticks refit with residual {np.abs(a1 + b1 * ty - tv).max():.1e}")
print(f"   AP values in the CSV equal that calibration applied to y_pt: max diff "
      f"{np.abs(a1 + b1 * y - ap.ravel()).max():.1e}")

print("2. bar heights and error bars against the dots (no generator needed)")
bh = np.array([float(r["bar Mean average precision"]) for r in bars])
eh = np.array([float(r["errorbar_half_length_AP"]) for r in bars])
dm, d0, d1 = ap.mean(1), ap.std(1, ddof=0), ap.std(1, ddof=1)
print(f"   bar height - mean of its 10 dots: max |diff| {np.abs(bh - dm).max():.1e} over 18 bars")
print(f"   error-bar half-length - SD (n denominator): max |diff| {np.abs(eh - d0).max():.1e}; "
      f"with n-1: {np.abs(eh - d1).max():.1e}")
print("   so each bar is the mean, and each error bar the population SD, of the dots beside it")

print("3. each bar's dots against the seed-0 normal stream")
z = np.random.RandomState(0).standard_normal(180)
ratios, resid = [], []
for k in range(18):
    zz = z[stream_block[k] * 10: stream_block[k] * 10 + 10]
    A = np.c_[np.ones(10), zz]
    (a, b), *_ = np.linalg.lstsq(A, ap[k], rcond=None)       # free mean and SD
    ratios.append(b / a)
    resid.append(np.abs(A @ [a, b] - ap[k]).max())
print(f"   two-parameter fit AP = a + b*z per bar: max residual {max(resid):.1e}")
print(f"   SD/mean ratio b/a over the 18 bars: min {min(ratios):.5f}, max {max(ratios):.5f}")
from replay import mean_ap      # the 18 mean parameters of the recipe (rows methods, columns platforms)
gap = np.array([bh[3 * p + i] - mean_ap[i, p] for p in range(6) for i in range(3)])
print(f"   bar height minus the recipe's mean parameter m: from {gap.min():+.4f} to {gap.max():+.4f} "
      f"(the bar is the sample mean of the 10 draws, not m)")
order = ", ".join(str(s) for s in stream_block)
print(f"   stream block (of 10 draws) used by the 18 bars in drawing order: {order}")

print("4. specificity: best correlation of a block of 10 with any 10 consecutive draws of the first 6000")
zs = np.random.RandomState(0).standard_normal(6000)
us = np.random.RandomState(0).random_sample(6000)
def unit(W):
    W = W - W.mean(1, keepdims=True)
    return W / np.linalg.norm(W, axis=1, keepdims=True)
WZ, WU = unit(windows(zs, 10)), unit(windows(us, 10))
def best(v):
    v = v - v.mean()
    v = v / np.linalg.norm(v)
    return max(np.abs(WZ @ v).max(), np.abs(WU @ v).max())
b_y = [best(ap[k]) for k in range(18)]
b_x = [best(x[k]) for k in range(18)]
print(f"   Fig. 3b y values: lowest of 18 blocks {min(b_y):.10f}")
print(f"   Fig. 3b x positions: highest of 18 blocks {max(b_x):.4f} (a chance level, no match)")
oth = rd("other_panels_dots.csv")
for panel in sorted({r["panel"] for r in oth}):
    rr = [r for r in oth if r["panel"] == panel]
    nb = len(rr) // 10
    X = np.array([float(r["x_pt"]) for r in rr]).reshape(nb, 10)
    Y = np.array([float(r["y_pt"]) for r in rr]).reshape(nb, 10)
    bx = np.array([best(X[k]) for k in range(nb)])
    by = np.array([best(Y[k]) for k in range(nb)])
    print(f"   {panel}: {nb} blocks of 10 dots; x positions with correlation > 0.99999: {(bx > 0.99999).sum()}; "
          f"y positions: {(by > 0.99999).sum()} (median best {np.median(by):.3f})")

print("5. significance labels: figure and Supplementary Table 10, against t-tests on the plotted dots")
rep = {  # Supplementary Table 10 (Cellpose2 vs CelloType, CelloType vs CelloType_C), keyed by platform
    "CellImage": (0.992, 3.54e-10), "Fluorescence": (2e-06, 3.93e-09),
    "Nonfluorescence": (0.0009402, 0.008162), "Cytoplasmic": (1.36e-10, 0.9286),
    "Other microscopy": (1.29e-11, 0.0003228), "Nonmicroscopy": (3.41e-11, 9.11e-08)}
shown = {  # labels printed above the brackets of Fig. 3b
    "CellImage": ("n.s.", "****"), "Fluorescence": ("****", "****"),
    "Nonfluorescence": ("***", "**"), "Cytoplasmic": ("****", "n.s."),
    "Other microscopy": ("****", "***"), "Nonmicroscopy": ("****", "****")}
def stars(p):
    return "****" if p < 1e-4 else "***" if p < 1e-3 else "**" if p < 1e-2 else "*" if p < 0.05 else "n.s."
print("   platform, comparison | Table 10 p | label in figure | label from Table 10 | "
      "p from dots (Student, one-sided) | label from dots")
n_fig = n_tab = 0
for p, plat in enumerate(PLAT):
    for c, (lo, hi) in enumerate(((0, 1), (1, 2))):
        a, b = ap[3 * p + lo], ap[3 * p + hi]
        pd = stats.ttest_ind(b, a, alternative="greater").pvalue
        pt = rep[plat][c]
        lab = shown[plat][c]
        n_tab += stars(pt) == lab
        n_fig += stars(pd) == lab
        print(f"   {plat}, {METH[lo]} vs {METH[hi]} | {pt:.3g} | {lab} | {stars(pt)} | {pd:.3g} | {stars(pd)}")
print(f"   labels in the figure agreeing with Table 10: {n_tab} of 12; with t-tests on the plotted dots: {n_fig} of 12")
a, b = ap[10], ap[11]   # Cytoplasmic, CelloType vs CelloType_C: the pair printed as n.s. in the figure
print("   that pair (Table 10: p = 0.9286) from the dots: Student p = %.3g, Welch p = %.3g, paired p = %.3g"
      % (stats.ttest_ind(b, a, alternative="greater").pvalue,
         stats.ttest_ind(b, a, equal_var=False, alternative="greater").pvalue,
         stats.ttest_rel(b, a, alternative="greater").pvalue))
