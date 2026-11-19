"""Read the plotted dots, bars and error bars of Fig. 3b (and the dots of two other panels)
out of the article PDF.  Needs PyMuPDF (pip install pymupdf) and the open-access PDF in
sources/ (see README, "Run").  It only transcribes what the PDF draws; the committed CSV files
are its output, so replay.py and checks.py do not need the PDF or PyMuPDF.

    python extract_pdf.py [path/to/article.pdf]

Writes celltype_fig3b_axis.csv, celltype_fig3b_dots.csv, celltype_fig3b_bars.csv and
other_panels_dots.csv.  y_pt and x_pt are PyMuPDF page coordinates (points, y downwards).
"""
import csv
import sys
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "sources" / "10.1038--s41592-024-02513-1.pdf"

PLATFORMS = ["CellImage", "Fluorescence", "Nonfluorescence", "Cytoplasmic", "Other microscopy",
             "Nonmicroscopy"]                      # x-axis labels of Fig. 3b, left to right
METHODS = ["Cellpose2", "CelloType", "CelloType_C"]  # legend order = bar order inside a group
FILL = {(0.88, 0.504, 0.165): "Cellpose2", (0.225, 0.572, 0.264): "CelloType",
        (0.755, 0.238, 0.24): "CelloType_C"}      # legend colours


def drawings(page):
    return [d for d in page.get_drawings(extended=True) if d.get("rect") is not None and "items" in d]


def dots(page, w, h):
    """Open circles (white fill under a black outline) of size w x h, in drawing order."""
    out = []
    for d in drawings(page):
        r = d["rect"]
        if (d["type"] == "s" and len(d["items"]) >= 6 and abs(r.width - w) < 0.06
                and abs(r.height - h) < 0.06 and d.get("color") == (0.0, 0.0, 0.0)):
            out.append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
    return out


def main():
    doc = fitz.open(str(PDF))
    page = doc[4]                                   # page 5 of the PDF = Fig. 3
    dr = drawings(page)

    # y axis: the four tick marks 0, 0.2, 0.4, 0.6 left of the first bar group
    ticks = sorted(d["rect"].y0 for d in dr if d["type"] == "s" and len(d["items"]) == 1
                   and d["items"][0][0] == "l" and abs(d["rect"].height) < 1e-6
                   and 295 < d["rect"].x0 < 296 and d["rect"].width < 3
                   and d.get("color") == (0.0, 0.0, 0.0))[::-1]
    assert len(ticks) == 4, ticks
    values = [0.0, 0.2, 0.4, 0.6]
    slope, icpt = np.polyfit(ticks, values, 1)
    ap = lambda y: icpt + slope * y
    with open(HERE / "celltype_fig3b_axis.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["tick (Mean average precision)", "y_pt"])
        for v, y in zip(values, ticks):
            w.writerow([v, repr(float(y))])

    # bars (filled rectangles from the baseline up) in x order, and their error bars
    bars = []
    for d in dr:
        r = d["rect"]
        if d["type"] == "f" and d["items"][0][0] == "re" and 6 < r.width < 7 and r.y1 > 170 and r.x0 > 300:
            fill = tuple(round(v, 3) for v in d["fill"])
            bars.append((r.x0, r.x1, r.y0, FILL[fill]))
    bars.sort()
    assert len(bars) == 18
    errs = []
    for d in dr:
        r = d["rect"]
        if (d["type"] == "s" and len(d["items"]) == 1 and d["items"][0][0] == "l" and r.width == 0
                and d.get("color") and abs(d["color"][0] - 0.394) < 0.01):
            errs.append((r.x0, r.y0, r.y1))
    errs.sort()
    assert len(errs) == 18
    groups = []
    for k, (x0, x1, top, meth) in enumerate(bars):
        assert METHODS[k % 3] == meth
        groups.append((PLATFORMS[k // 3], meth, x0, x1, top, errs[k]))

    pts = dots(page, 2.0, 2.4)
    assert len(pts) == 180
    rows = []
    for i, (x, y) in enumerate(pts):
        g = [g for g in groups if g[2] - 1 <= x <= g[3] + 1]
        assert len(g) == 1
        rows.append((g[0][0], g[0][1], x, y))
    seen = {}
    with open(HERE / "celltype_fig3b_dots.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["row", "Platform", "Method", "dot", "x_pt", "y_pt", "Mean average precision"])
        for i, (pl, me, x, y) in enumerate(rows, 1):
            seen[(pl, me)] = seen.get((pl, me), 0) + 1
            w.writerow([i, pl, me, seen[(pl, me)], repr(float(x)), repr(float(y)), repr(float(ap(y)))])
    assert set(seen.values()) == {10}
    with open(HERE / "celltype_fig3b_bars.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Platform", "Method", "bar_top_y_pt", "bar Mean average precision",
                    "errorbar_top_y_pt", "errorbar_bottom_y_pt", "errorbar_half_length_AP"])
        for pl, me, x0, x1, top, (ex, e0, e1) in groups:
            w.writerow([pl, me, repr(float(top)), repr(float(ap(top))), repr(float(e0)), repr(float(e1)),
                        repr(float((e1 - e0) / 2 * -slope))])

    # the dots of two other bar-plot panels, for the comparison in checks.py
    with open(HERE / "other_panels_dots.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["panel", "bar", "dot", "x_pt", "y_pt"])
        for pno, name, sz in ((3, "page 4 (Fig. 2)", (1.7, 1.9)), (6, "page 7 (Fig. 5a)", (1.8, 1.9))):
            p = dots(doc[pno], *sz)
            for i, (x, y) in enumerate(p):
                w.writerow([name, i // 10 + 1, i % 10 + 1, repr(float(x)), repr(float(y))])
    print("wrote axis, dots, bars and other-panel CSV files")


if __name__ == "__main__":
    main()
