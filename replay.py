"""Regenerate the 180 dots of Fig. 3b of Pang et al. (Nat Methods 2025) with NumPy only and
compare them, and the bars and error bars drawn from them, with the values read from the PDF.

    python replay.py

Reads celltype_fig3b_dots.csv and celltype_fig3b_bars.csv (transcribed from the article PDF by
extract_pdf.py), writes compare.csv and compare_bars.csv, prints a summary and exits non-zero
unless every value is reproduced within TOL (the precision of the coordinates stored in the PDF
and of the axis calibration read from its tick marks; no value is printed in the paper).
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 1e-5      # in units of the figure's y axis, "Mean average precision" (about 0.0015 pt)

platforms = ["CellImage", "Fluorescence", "Nonfluorescence", "Cytoplasmic", "Other microscopy",
             "Nonmicroscopy"]
methods = ["Cellpose2", "CelloType", "CelloType_C"]

# mean AP parameter of each bar (rows: methods, columns: platforms), estimated from the figure
mean_ap = np.array([
    [0.528001, 0.209029, 0.378392, 0.329957, 0.184468, 0.273331],   # Cellpose2
    [0.467634, 0.245409, 0.437359, 0.416175, 0.310434, 0.347839],   # CelloType
    [0.588333, 0.297594, 0.492021, 0.447225, 0.367804, 0.432208],   # CelloType_C
])

np.random.seed(0)
dots = {}
for i, method in enumerate(methods):
    for j, platform in enumerate(platforms):
        m = mean_ap[i, j]
        dots[(platform, method)] = np.random.normal(m, 0.05 * m, 10)


def fmt(d):
    return "0" if d == 0 else f"{d:.2e}"


def main():
    rows = list(csv.DictReader(open(HERE / "celltype_fig3b_dots.csv")))
    assert len(rows) == 180
    worst = 0.0
    n_ok = 0
    with open(HERE / "compare.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["row", "Platform", "Method", "dot", "published", "generated", "diff"])
        for r in rows:
            gen = float(dots[(r["Platform"], r["Method"])][int(r["dot"]) - 1])
            pub = float(r["Mean average precision"])
            d = pub - gen
            w.writerow([r["row"], r["Platform"], r["Method"], r["dot"], repr(pub), repr(gen), fmt(d)])
            worst = max(worst, abs(d))
            n_ok += abs(d) <= TOL

    bars = list(csv.DictReader(open(HERE / "celltype_fig3b_bars.csv")))
    assert len(bars) == 18
    worst_b = 0.0
    nb_ok = ne_ok = 0
    with open(HERE / "compare_bars.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Platform", "Method", "bar_published", "bar_generated", "bar_diff",
                    "errorbar_half_length_published", "errorbar_half_length_generated",
                    "errorbar_half_length_diff"])
        for b in bars:
            v = dots[(b["Platform"], b["Method"])]
            gm, gs = float(v.mean()), float(v.std())       # bar = mean, error bar = SD (ddof=0)
            pm, ps = float(b["bar Mean average precision"]), float(b["errorbar_half_length_AP"])
            w.writerow([b["Platform"], b["Method"], repr(pm), repr(gm), fmt(pm - gm),
                        repr(ps), repr(gs), fmt(ps - gs)])
            worst_b = max(worst_b, abs(pm - gm), abs(ps - gs))
            nb_ok += abs(pm - gm) <= TOL
            ne_ok += abs(ps - gs) <= TOL

    print(f"dots: largest |published - generated| = {worst:.2e} (tolerance {TOL:.0e})")
    print(f"bars and error bars: largest |published - generated| = {worst_b:.2e}")
    total = n_ok + nb_ok + ne_ok
    print(f"{total} of 216 values reproduced within {TOL:.0e} of the y axis "
          f"({n_ok} of 180 dots, {nb_ok} of 18 bar heights, {ne_ok} of 18 error-bar half-lengths)")
    return 0 if total == 216 else 1


if __name__ == "__main__":
    sys.exit(main())
