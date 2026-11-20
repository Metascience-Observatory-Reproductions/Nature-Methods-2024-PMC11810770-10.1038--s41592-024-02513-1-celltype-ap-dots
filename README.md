# Reproducing data in "CelloType: a unified model for segmentation and classification of tissue images" with a random number generator

**Summary**

- The 180 dots of Fig. 3b (a grouped bar plot of "Mean average precision", 18 bars with 10 dots each) are
  reproduced: each bar's dots equal `np.random.normal(m, 0.05 * m, 10)` after `np.random.seed(0)`, drawn
  bar after bar from the first draw (stream positions 0-179). Only the 18 means `m` are fitted to the figure.
  The largest difference is 4.7 × 10⁻⁶ on an axis running 0 to 0.6.
- The bar heights are the means, and the error bars the standard deviations (divisor n), of those same
  generated dots: 36 more values reproduced.
- The caption presents the dots as results: "Each grouped barplot is overlaid with ten data points,
  representing the results of a 10-fold cross-validation." The paper does not say they were simulated.
- In two other bar-plot panels (Fig. 2 and Fig. 5a) the same seed generates only the sideways
  scatter of the dots; the AP values themselves are not generated there. Fig. 3b is the only panel found
  where the AP values match.

## Paper

Pang M., Roy T. K., Wu X., Tan K. "CelloType: a unified model for segmentation and classification of tissue
images." *Nature Methods* 2024 (online 22 November 2024); 22(2): 348-357.
[doi:10.1038/s41592-024-02513-1](https://doi.org/10.1038/s41592-024-02513-1) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC11810770).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Table or Dataset

There is no table and no source-data file for this figure. The values are the positions of the drawn circles,
bars and error bars in the vector graphic of Fig. 3b (page 5 of the article PDF), converted to AP with the
figure's own tick marks (0, 0.2, 0.4, 0.6). `extract_pdf.py` does this and `celltype_fig3b_dots.csv`,
`celltype_fig3b_bars.csv` and `celltype_fig3b_axis.csv` hold the result. Nothing is printed in the paper
to a number of decimals, so agreement is judged to 1 × 10⁻⁵ of the y axis (about 0.0015 pt), the precision of
the coordinates stored in the PDF.

The caption of Fig. 3 (panel b): "The performance of methods stratified by image type. The mean AP values of
Cellpose2, CelloType and CelloType_C are stratified by imaging modality and cell type. Each grouped barplot is
overlaid with ten data points, representing the results of a 10-fold cross-validation. The error bar represents
the standard deviation." The main text: "This superiority is consistently observed across six diverse image
datasets (Fig. 3b and Supplementary Table 10)." Searching the text, captions, Methods and Data availability
for simulat-, random, synthetic, seed, hypothetical and illustrat- finds no statement that these dots are
generated. The only "random" statements concern splitting patches "randomly" into ten folds. The Data
availability statement lists public datasets and no per-fold results; the Code availability statement points to
https://github.com/tanlabcode/CelloType (not consulted here).

## Finding

The complete program for all 180 dots (it is also the first part of `replay.py`):

```python
import numpy as np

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

for (platform, method), values in dots.items():     # what the bar and its error bar show
    print(platform, method, round(values.mean(), 5), round(values.std(), 5))
```

- **Distribution.** Each bar's 10 dots are normal with mean `m` and SD exactly 5% of `m`. Fitting mean and SD
  freely to each bar gives SD/mean between 0.04999 and 0.05000 for all 18 bars (check 3).
- **Stream positions.** One program draws the 18 blocks in order: methods outermost (Cellpose2, CelloType,
  CelloType_C), platforms inside, so positions 0-179 with no gap. In the figure the bars are drawn platform by
  platform, so the stream blocks of the 18 bars in drawing order are 0, 6, 12, 1, 7, 13, 2, 8, 14, and so on.
- **Derived values.** Bar height = mean of the 10 generated dots; error-bar half-length = their SD with
  divisor n (NumPy's default). Both use the unrounded generated values.
- **The means `m`** are not round numbers; they are 18 free constants estimated from the dots to about
  5 × 10⁻⁶. So the match is 18 fitted constants against 180 values, with the seed, the draw order and the 5%
  ratio fixed.
- **The paper does not say these values were simulated.**

Run `python replay.py` (NumPy only). It writes `compare.csv` (180 dots) and `compare_bars.csv` (18 bars), and exits
non-zero unless every value is within 1 × 10⁻⁵. It prints:

    216 of 216 values reproduced within 1e-05 of the y axis (180 of 180 dots, 18 of 18 bar heights, 18 of 18 error-bar half-lengths)

## Published vs generated values

Read from the PDF, and generated by the program above (first and tenth dot of each bar; all dots are in
`compare.csv`).

<table>
<tr><th rowspan="2">Platform</th><th rowspan="2">Method</th><th colspan="2">dot 1</th><th colspan="2">dot 10</th><th colspan="2">bar height</th><th colspan="2">error bar (half-length)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>CellImage</td><td>Cellpose2</td><td>0.57457</td><td>0.57457</td><td>0.53884</td><td>0.53884</td><td>0.54748</td><td>0.54748</td><td>0.02553</td><td>0.02553</td></tr>
<tr><td>CellImage</td><td>CelloType</td><td>0.45191</td><td>0.45191</td><td>0.46885</td><td>0.46885</td><td>0.45403</td><td>0.45403</td><td>0.01607</td><td>0.01608</td></tr>
<tr><td>CellImage</td><td>CelloType_C</td><td>0.59941</td><td>0.59941</td><td>0.60032</td><td>0.60032</td><td>0.59583</td><td>0.59584</td><td>0.02510</td><td>0.02510</td></tr>
<tr><td>Fluorescence</td><td>Cellpose2</td><td>0.21053</td><td>0.21053</td><td>0.20011</td><td>0.20010</td><td>0.21321</td><td>0.21322</td><td>0.00704</td><td>0.00704</td></tr>
<tr><td>Fluorescence</td><td>CelloType</td><td>0.25435</td><td>0.25436</td><td>0.24610</td><td>0.24610</td><td>0.24390</td><td>0.24391</td><td>0.00871</td><td>0.00872</td></tr>
<tr><td>Fluorescence</td><td>CelloType_C</td><td>0.28614</td><td>0.28614</td><td>0.28133</td><td>0.28133</td><td>0.29586</td><td>0.29587</td><td>0.00916</td><td>0.00916</td></tr>
<tr><td>Nonfluorescence</td><td>Cellpose2</td><td>0.33010</td><td>0.33009</td><td>0.40619</td><td>0.40619</td><td>0.38198</td><td>0.38198</td><td>0.02655</td><td>0.02655</td></tr>
<tr><td>Nonfluorescence</td><td>CelloType</td><td>0.41188</td><td>0.41188</td><td>0.46042</td><td>0.46042</td><td>0.44399</td><td>0.44399</td><td>0.02523</td><td>0.02523</td></tr>
<tr><td>Nonfluorescence</td><td>CelloType_C</td><td>0.45534</td><td>0.45533</td><td>0.48067</td><td>0.48067</td><td>0.49572</td><td>0.49572</td><td>0.02828</td><td>0.02828</td></tr>
<tr><td>Cytoplasmic</td><td>Cellpose2</td><td>0.33251</td><td>0.33251</td><td>0.32497</td><td>0.32497</td><td>0.32866</td><td>0.32866</td><td>0.01491</td><td>0.01491</td></tr>
<tr><td>Cytoplasmic</td><td>CelloType</td><td>0.40779</td><td>0.40779</td><td>0.42454</td><td>0.42454</td><td>0.42740</td><td>0.42740</td><td>0.01272</td><td>0.01273</td></tr>
<tr><td>Cytoplasmic</td><td>CelloType_C</td><td>0.44570</td><td>0.44570</td><td>0.43744</td><td>0.43743</td><td>0.44224</td><td>0.44225</td><td>0.02009</td><td>0.02010</td></tr>
<tr><td>Other microscopy</td><td>Cellpose2</td><td>0.17480</td><td>0.17480</td><td>0.18251</td><td>0.18251</td><td>0.17942</td><td>0.17942</td><td>0.01015</td><td>0.01015</td></tr>
<tr><td>Other microscopy</td><td>CelloType</td><td>0.33966</td><td>0.33966</td><td>0.33341</td><td>0.33341</td><td>0.31547</td><td>0.31547</td><td>0.02119</td><td>0.02119</td></tr>
<tr><td>Other microscopy</td><td>CelloType_C</td><td>0.35865</td><td>0.35865</td><td>0.37363</td><td>0.37363</td><td>0.36973</td><td>0.36973</td><td>0.02004</td><td>0.02005</td></tr>
<tr><td>Nonmicroscopy</td><td>Cellpose2</td><td>0.26109</td><td>0.26109</td><td>0.26837</td><td>0.26837</td><td>0.27002</td><td>0.27001</td><td>0.00727</td><td>0.00727</td></tr>
<tr><td>Nonmicroscopy</td><td>CelloType</td><td>0.38032</td><td>0.38032</td><td>0.36388</td><td>0.36388</td><td>0.35946</td><td>0.35947</td><td>0.01465</td><td>0.01465</td></tr>
<tr><td>Nonmicroscopy</td><td>CelloType_C</td><td>0.45211</td><td>0.45211</td><td>0.43259</td><td>0.43259</td><td>0.43039</td><td>0.43040</td><td>0.01513</td><td>0.01513</td></tr>
</table>

## Figure overlays

Red ring: a published dot that the generator reproduces. Black `+`: the generated value, at the dot's own x position. Grey ring: an extracted dot that is not reproduced (none in this figure). `python make_overlays.py` draws them.

![Figure 3b: 180 of 180 points reproduced](overlays/figure_3_overlay.png)

Figure 3 (panel b) of Pang et al. 2024 (CC BY 4.0), with markers added.

![Figure 3b, CellImage group: 30 of 30 points reproduced](overlays/figure_3_zoom_cellimage.png)

Close-up of Figure 3 (panel b) of Pang et al. 2024 (CC BY 4.0), with markers added.

## Supporting observations (`python checks.py`)

1. **The axis reading is sound.** The four tick marks are equally spaced to 5 × 10⁻⁴ pt and refit to 10⁻⁶ of AP.
2. **Bars and error bars are computed from the dots.** Bar height minus the mean of its 10 dots is at most
   6.5 × 10⁻⁶; error-bar half-length minus their SD (divisor n) is at most 1.6 × 10⁻⁶ (with divisor n-1 it
   differs by 1.5 × 10⁻³).
3. **The 5% ratio.** A free two-parameter fit per bar leaves residuals of at most 6.6 × 10⁻⁷ and an SD/mean ratio
   of 0.04999-0.05000. The bar heights differ from the recipe's `m` by -0.0136 to +0.0195, because a bar
   shows the sample mean of ten draws.
4. **The match is specific.** The best correlation of a block of 10 with any 10 consecutive draws among the first
   6,000 normal or uniform draws of seed 0 is at least 0.9999999997 for all 18 bars on the y axis, and at most
   0.9554 for their x positions (a chance level). In Fig. 2 (96 blocks of 10 dots) and Fig. 5a (33 blocks) the
   y positions have a median best correlation of 0.94 and no block above 0.99999, while the x positions of all
   96 and all 33 blocks equal uniform seed-0 draws, as plot jitter would.
5. **Significance labels.** The 12 labels printed above the brackets in Fig. 3b all agree with
   Supplementary Table 10. One-sided Student t-tests on the plotted dots agree with only 8 of the 12 labels
   (for example Nonfluorescence "***" and "**" become "****" and "***"). The pair printed "n.s."
   (Cytoplasmic, CelloType vs CelloType_C; Table 10: p = 0.9286) gives p = 0.0387 from the dots (Welch 0.0402,
   paired 0.0513). So the figure's statistics do not come from the plotted dots.

## Not explained

- **What `m` is.** The 18 means could be the true mean APs of the 10-fold experiment, or other numbers.
  Their values are not printed in the paper, and no source-data file for Fig. 3b was found.
- **How the dots reached the figure.** One possibility is that they were generated to show spread around
  a mean; another is a placeholder never replaced. The text does not say.
- **The statistical tests.** The p-values of Supplementary Table 10 are not reproduced by the plotted dots
  (check 5); where they came from is not known.
- **The x positions of the dots** in Fig. 3b are not seed-0 draws (check 4); they were not identified.
- **Dot order.** That the i-th dot of a bar is the i-th fold is an assumption; the order is the PDF drawing order.

## Open checks

- Compare with an earlier version (a bioRxiv preprint of CelloType, if any): not searched.
- Read the plotting code in the authors' repository named in the Code availability statement: not done.
- Look for the source data of Fig. 3b: the PMC Open Access bucket holds only the Reporting Summary and
  Supplementary Tables 1-14 (p-values and no per-fold values).

## Technical notes

- NumPy's legacy `RandomState` (seed 0). `np.random.normal(m, s, 10)` returns `m + s * z` for 10 consecutive
  standard normals; the legacy polar method yields them in pairs and 10 is even, so each call starts on a pair
  boundary and the 18 calls are consecutive. In the screen's naming this is `numpy_legacy:normal:even`.
- The screen found 16 of the 18 blocks, as free affine fits per block (positions 40-59, the Cellpose2 bars of
  "Other microscopy" and "Nonmicroscopy" in the figure, were missed); the replay here covers all 18. The screen's
  block and requires agreement to about 10⁻⁸ pt, far below the precision of the PDF's numbers. `replay.py` works in
  AP units with one mean per bar, the SD fixed at 5% of it, and a tolerance of 1 × 10⁻⁵.
- PDF coordinates are stored as floats of about 10⁻⁵ to 10⁻⁴ pt; the AP reading adds the tick-mark
  uncertainty (checks 1). The dots are PyMuPDF page coordinates (y downwards).

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access PDF screen, 2026-11-19).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match. It does not establish how or why the
  values entered the figure.

## Related reproductions

- Related flagged paper (no reproduction repo yet): Xu J. et al., "A multiomic atlas identifies a treatment-resistant,
  bone marrow progenitor-like cell population in T cell acute lymphoblastic leukemia", *Nature Cancer* 2024; 6: 102-122,
  doi:10.1038/s43018-024-00863-5; shared author Kai Tan (same ORCID, Children's Hospital of Philadelphia). The
  screen's seeded matches there were the sideways scatter of dots in strip plots, not measured values, as in
  Fig. 2 and Fig. 5a here.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper
presents as data or results exactly from a standard random-number generator with a well-known seed. The
scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language),
so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and
this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
cell it reports as reproduced equals the published value, and any published cell that does
not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's
output. It does not show how they got there. There can be innocent explanations, such as a
placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
anonymisation. The sections above state what the paper says about the values and what is
still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `94.95987632344915 + -4.009584226002655 * np.random.standard_normal(10)` | — | 0–9 | 0 of 8 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `85.79639208847564 + -4.467762945104404 * np.random.standard_normal(130)` | — | 120–129 | 0 of 10 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `117.68386916415389 + -2.8733786483584347 * np.random.standard_normal(30)` | — | 20–29 | 0 of 9 |
| F1B4 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `108.72749644416203 + -3.321197798449513 * np.random.standard_normal(90)` | — | 80–89 | 0 of 8 |
| F1B5 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `100.42496047327951 + -3.7363244245859915 * np.random.standard_normal(150)` | — | 140–149 | 0 of 9 |
| F1B6 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `107.22908648812682 + -3.396107516133865 * np.random.standard_normal(160)` | — | 150–159 | 0 of 10 |
| F1B7 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `128.0058850134132 + -2.3572892750667904 * np.random.standard_normal(110)` | — | 100–109 | 0 of 8 |
| F1B8 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `104.129366827888 + -3.551104117594175 * np.random.standard_normal(70)` | — | 60–69 | 0 of 10 |
| F1B9 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `143.4080404325341 + -1.5871701499000053 * np.random.standard_normal(20)` | — | 10–19 | 0 of 9 |
| F1B10 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `137.88259612811805 + -1.863458356642702 * np.random.standard_normal(80)` | — | 70–79 | 0 of 9 |
| F1B11 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `129.9562471102488 + -2.2597830930357166 * np.random.standard_normal(140)` | — | 130–139 | 0 of 9 |
| F1B12 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `125.04072388521804 + -2.5055077071259175 * np.random.standard_normal(40)` | — | 30–39 | 0 of 8 |
| F1B13 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `111.94499864743432 + -3.16035945899647 * np.random.standard_normal(100)` | — | 90–99 | 0 of 8 |
| F1B14 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `119.29215111016127 + -2.792972495548145 * np.random.standard_normal(170)` | — | 160–169 | 0 of 8 |
| F1B15 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `122.32430561942455 + -2.6412937118315636 * np.random.standard_normal(120)` | — | 110–119 | 0 of 10 |
| F1B16 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11810770.1/PMC11810770.1.pdf [page 5], y 'p5-fam1' | `np.random.seed(0)`, then `109.50995281612359 + -3.28207399399093 * np.random.standard_normal(180)` | — | 170–179 | 0 of 10 |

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
| `replay.py` | regenerates the 180 dots, compares them and the bars and error bars; writes `compare.csv`, `compare_bars.csv` |
| `checks.py` | the supporting observations above |
| `extract_pdf.py` | reads the dots, bars and ticks out of the article PDF (needs PyMuPDF and `sources/`) |
| `celltype_fig3b_dots.csv` | the 180 dots: position and value in AP |
| `celltype_fig3b_bars.csv` | the 18 bars and error bars |
| `celltype_fig3b_axis.csv` | the four y-axis tick marks |
| `other_panels_dots.csv` | dot positions of Fig. 2 and Fig. 5a, for check 4 |
| `compare.csv`, `compare_bars.csv` | published, generated, diff |
| `make_overlays.py`, `overlays/` | draws the reproduced dots and generated values on Fig. 3b of the article PDF (needs PyMuPDF, matplotlib and `sources/`) |
| `requirements.txt` | numpy, scipy, pymupdf, matplotlib |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py
# optional, to rebuild the CSV files: put the open-access PDF in sources/ and run
# pip install pymupdf && python extract_pdf.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgements). "This work was supported by the National Cancer Institute (NCI) Human Tumor Atlas Network grant under award #U2C CA233285 (K.T.) and the National Institutes of Health (NIH) Human Biomolecular Atlas Program grant under award #U54 HL165442 (K.T.)."
