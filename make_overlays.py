"""Overlay the generated values on Fig. 3b of the article PDF.

Left: Fig. 3b as published. Right: the same figure with
  - every dot that replay.py reproduces circled in red,
  - the generated value (m + 0.05 m z of np.random.seed(0); np.random.normal) drawn as a black
    cross at the dot's own x position and the y position of the generated value,
  - dots that are not reproduced circled in grey (there are none in this figure),
  - each bar's block of ten dots labelled with its stream positions and constants.

Writes overlays/figure_3_overlay.png and a close-up, overlays/figure_3_zoom_cellimage.png.
Needs PyMuPDF, NumPy and matplotlib, the article PDF in sources/ and compare.csv (written by
replay.py; this script does not run replay.py).
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1038--s41592-024-02513-1.pdf"
OUT = HERE / "overlays"
ZOOM = 6          # render scale (pixels per pt)
TOL = 1e-5        # replay.py's tolerance, in AP
PAGE = 5          # Fig. 3 is on page 5 of the PDF
RED = "#e8000b"
GENERATOR = "NumPy np.random.seed(0); np.random.normal()"

PLATFORMS = ["CellImage", "Fluorescence", "Nonfluorescence", "Cytoplasmic", "Other microscopy",
             "Nonmicroscopy"]
METHODS = ["Cellpose2", "CelloType", "CelloType_C"]
# mean AP parameter of each bar (rows: methods, columns: platforms), as in replay.py
MEAN_AP = np.array([
    [0.528001, 0.209029, 0.378392, 0.329957, 0.184468, 0.273331],
    [0.467634, 0.245409, 0.437359, 0.416175, 0.310434, 0.347839],
    [0.588333, 0.297594, 0.492021, 0.447225, 0.367804, 0.432208],
])


def render(page, clip, scale=ZOOM):
    pix = page.get_pixmap(matrix=fitz.Matrix(scale, scale), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def load():
    """One dict per dot of Fig. 3b: page position, published value, generated value and its y position."""
    gen = {r["row"]: r for r in csv.DictReader(open(HERE / "compare.csv"))}
    axis = list(csv.DictReader(open(HERE / "celltype_fig3b_axis.csv")))
    tick_v = [float(r["tick (Mean average precision)"]) for r in axis]
    tick_y = [float(r["y_pt"]) for r in axis]
    a, b = np.polyfit(tick_v, tick_y, 1)          # y_pt = a * AP + b
    dots = []
    for r in csv.DictReader(open(HERE / "celltype_fig3b_dots.csv")):
        g = gen[r["row"]]
        pub, gv = float(g["published"]), float(g["generated"])
        dots.append({"platform": r["Platform"], "method": r["Method"], "dot": int(r["dot"]),
                     "x": float(r["x_pt"]), "y": float(r["y_pt"]), "pub": pub, "gen": gv,
                     "y_gen": a * gv + b, "diff": pub - gv, "ok": abs(pub - gv) <= TOL})
    return dots, a * 0.0 + b


def group_label(platform, method):
    i, j = METHODS.index(method), PLATFORMS.index(platform)
    m = MEAN_AP[i, j]
    k = 10 * (i * len(PLATFORMS) + j)
    return f"draws {k}-{k + 9}:  {m:.4f} + {0.05 * m:.4f} z"


def draw_markers(ax, rows, ring_pt, ppi, lw):
    """Rings and crosses; ring_pt is the ring diameter in page points, ppi the page points per inch of figure."""
    s = (ring_pt * 72 / ppi) ** 2
    ok = [r for r in rows if r["ok"]]
    bad = [r for r in rows if not r["ok"]]
    if bad:
        ax.scatter([r["x"] for r in bad], [r["y"] for r in bad], s=s, facecolors="none",
                   edgecolors="0.45", linewidths=lw)
    halo = [pe.Stroke(linewidth=lw + 1.0, foreground="white"), pe.Normal()]
    ring = ax.scatter([r["x"] for r in ok], [r["y"] for r in ok], s=s, facecolors="none",
                      edgecolors=RED, linewidths=lw)
    ring.set_path_effects(halo)
    cross = ax.scatter([r["x"] for r in ok], [r["y_gen"] for r in ok], s=s * 0.35, marker="+",
                       color="black", linewidths=lw * 0.9)
    cross.set_path_effects([pe.Stroke(linewidth=lw * 0.9 + 0.9, foreground="white"), pe.Normal()])


def legend(fig, ring_label):
    handles = [
        Line2D([], [], ls="", marker="o", mfc="none", mec=RED, label=ring_label),
        Line2D([], [], ls="", marker="+", color="black", label="generated value (m + 0.05 m z)"),
        Line2D([], [], ls="", marker="o", mfc="none", mec="0.45", label="extracted dot, not reproduced"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8, frameon=False)


def main():
    OUT.mkdir(exist_ok=True)
    dots, y_base = load()
    doc = fitz.open(PDF)
    page = doc[PAGE - 1]
    n_ok = sum(r["ok"] for r in dots)
    worst = max(abs(r["diff"]) for r in dots if r["ok"])

    # crop: panel b with its axes, tick labels, legend and axis titles
    xs, ys = [r["x"] for r in dots], [r["y"] for r in dots]
    clip = fitz.Rect(min(xs) - 40, min(ys) - 40, max(xs) + 130, y_base + 55)
    img = render(page, clip)
    ext = [clip.x0, clip.x1, clip.y1, clip.y0]

    w_in = 9.0
    h_in = w_in * clip.height / clip.width + 0.9
    fig, axes = plt.subplots(1, 2, figsize=(2 * w_in, h_in), dpi=130)
    for ax in axes:
        ax.imshow(img, extent=ext, interpolation="lanczos")
        ax.set_xlim(clip.x0, clip.x1)
        ax.set_ylim(clip.y1, clip.y0)
        ax.axis("off")
    axes[0].set_title("Figure 3b as published", fontsize=11)
    axes[1].set_title(f"Figure 3b: {n_ok} of {len(dots)} dots reproduced by {GENERATOR}", fontsize=10)
    ppi = clip.width / w_in * 0.96            # page points per inch of the (shrunken) axes
    draw_markers(axes[1], dots, ring_pt=3.0, ppi=ppi, lw=0.6)

    # one line per bar (stream positions and constants), in the blank space right of the legend
    colors = {"Cellpose2": "#e08a2c", "CelloType": "#3a9440", "CelloType_C": "#c13a3c"}
    tx, ty, dy = max(xs) + 14, min(ys) + 22, 4.6
    axes[1].text(tx, ty - dy, "stream positions and constants of each bar's 10 dots:", fontsize=7,
                 ha="left", va="center", color="0.15")
    for j, platform in enumerate(PLATFORMS):
        axes[1].text(tx, ty + 0.5 * dy + j * 4 * dy, platform, fontsize=7, ha="left", va="center",
                     fontweight="bold", color="0.15")
        for i, method in enumerate(METHODS):
            yy = ty + 0.5 * dy + (j * 4 + i + 1) * dy
            axes[1].add_patch(plt.Rectangle((tx + 1, yy - 1.2), 2.4, 2.4, fc=colors[method], ec="none"))
            axes[1].text(tx + 6, yy, group_label(platform, method), fontsize=7, ha="left", va="center",
                         color=RED)
    legend(fig, "published dot, reproduced")
    fig.text(0.5, 0.045, f"largest |published - generated| in this figure: {worst:.1e} (axis 0 to 0.6)",
             ha="center", fontsize=7.5, color="0.3")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.1, wspace=0.03)
    fig.savefig(OUT / "figure_3_overlay.png")
    plt.close(fig)

    # close-up of the CellImage group (three bars), to show the crosses sit inside the rings
    g = [r for r in dots if r["platform"] == "CellImage"]
    gx, gy = [r["x"] for r in g], [r["y"] for r in g]
    zc = fitz.Rect(min(gx) - 6, min(gy) - 6, max(gx) + 6, max(gy) + 14)
    zimg = render(page, zc, 20)
    zw = 8.0
    fz, axz = plt.subplots(figsize=(zw, zw * zc.height / zc.width + 0.9), dpi=140)
    axz.imshow(zimg, extent=[zc.x0, zc.x1, zc.y1, zc.y0], interpolation="lanczos")
    axz.set_xlim(zc.x0, zc.x1)
    axz.set_ylim(zc.y1, zc.y0)
    axz.axis("off")
    draw_markers(axz, g, ring_pt=2.8, ppi=zc.width / zw * 0.96, lw=0.7)
    for method in METHODS:
        gg = [r for r in g if r["method"] == method]
        k = 10 * METHODS.index(method) * len(PLATFORMS)
        m = MEAN_AP[METHODS.index(method), 0]
        axz.text(np.mean([r["x"] for r in gg]), zc.y1 - 0.5,
                 f"{method}\ndraws {k}-{k + 9}\n{m:.4f} + {0.05 * m:.4f} z",
                 ha="center", va="bottom", fontsize=6.5, color=RED,
                 bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=RED, lw=0.4, alpha=0.9))
    axz.set_title(f"Figure 3b, CellImage group (close-up): {sum(r['ok'] for r in g)} of {len(g)} dots reproduced",
                  fontsize=9)
    legend(fz, "published dot, reproduced")
    fz.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.1)
    fz.savefig(OUT / "figure_3_zoom_cellimage.png")
    plt.close(fz)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
