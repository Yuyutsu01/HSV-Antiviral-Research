# Figure specifications — HSV antiviral resistance paper

This document describes the figures **as `scripts/p4_08_figures.py` draws
them**. Every value below is the plotted value, read from
`reports/phase4/figures/figure_data.json`, which that script writes as it
plots. Nothing here is illustrative, and nothing here is an intention the code
does not carry out: where the form differs from the obvious choice, the reason
is given beside it. `p4_05_verify.py` checks the tables below against the
figure data, so a figure that moves and a spec that does not is a gate failure.

**Shared conventions.** Two panels per figure at most. Okabe-Ito palette
(`#0072B2` structure, `#D55E00` frequency, `#009E73` conservation, `#CC79A7`
ESM-2, `#E69F00` full model, `#BBBBBB` pale, `#1A1A1A` ink, `#666666` rule),
which stays distinguishable under the common colour vision deficiencies and
separates in rank order in greyscale. Where a panel carries more than two
series each also gets a distinct marker (Figure 3B) or a distinct position
(Figure 2's rows); the two-series panels, Figure 1A and Figure 3A, lean on
colour plus a text cue in the axis label rather than on markers. DejaVu Sans
throughout, 8 pt body, 7 pt ticks, 6.2–6.8 pt annotations. No gridlines, no
top or right spine, no chart junk. Every panel letter is bold upper-case at
`(-0.14, 1.04)` in axes coordinates. Saved as both PDF and PNG at 300 dpi,
`bbox_inches="tight"`; the PDF's `CreationDate` is suppressed so a re-run is
byte-identical and leaves the working tree clean.

Figure widths are 7.4 in (188 mm) for Figures 1 and 3 and 6.2 in (157 mm) for
Figure 2, against a 180 mm double-column target.

---

## Figure 1 — The catalogue against the population it is applied to

Two panels side by side, width ratio 1.00 : 1.35.

### Panel A — frequency-band bar chart

**Horizontal** bars (`barh`) on a **linear** x axis, bands ordered from absent
to most common, top to bottom. The earlier spec asked for vertical bars on a
log y axis; horizontal and linear is what is drawn, for three reasons: a log
baseline distorts the one-count band rather than showing it, the band names are
long enough that vertical ticks would have to rotate, and the count is printed
at the end of every bar, so the reader does not have to decode a log axis to
get it. `Not observed` still dominates the panel by a factor of ten, which is
the finding.

- X label: "Catalogued substitutions (n = 644)". X limit `0` to `1.17 ×` the
  largest count.
- Count printed to the right of each bar, offset `0.015 ×` the largest count.
- Colour: pale for the first five bands; the two bands that carry the paper's
  claim are coloured — `Common (10-50%)` in the frequency colour and
  `Majority (>50%)` in the structure colour. The colour list is built as
  `[pale] * (len(order) - 2) + [frequency, structure]` and asserted to be as
  long as the band list, because a short list is cycled by matplotlib rather
  than refused, which once left the majority band grey.
- Title: "Catalogued mutations by frequency", left-aligned.

| Band (y-axis label) | Count |
| --- | --- |
| Not assessed | 1 |
| Not observed | 515 |
| Singleton | 45 |
| Rare (≤1%) | 21 |
| Uncommon (1-10%) | 36 |
| Common (10-50%) | 15 |
| Majority (>50%) | 11 |

Total 644. The band label uses a hyphen, not an en dash, in `Uncommon (1-10%)`
and `Common (10-50%)`, and `Rare (≤1%)` carries the inclusive bound: four
entries sit at exactly 1.00%. No callout is drawn on the majority bar; the
reference-artifact reading is made in the caption and in Table 6 instead.

### Panel B — fold change against population frequency, both log axes

Scatter plot, one point per catalogued substitution carrying a numeric
phenotype, **n = 241**.

- **X axis**: population frequency, log, limits `1.4e-3` to `1.4`. Ticks at
  the strip position, 1%, 10% and 100%, labelled "no frequency" (in the rule
  colour at 6.2 pt), "1%", "10%", "100%".
- **Y axis**: maximum measured EC50 fold change, log, limits `0.2` to
  `1.2e4`.
- **30 points** carry a frequency and are drawn in the structure colour,
  `s = 20`, white edge.
- **211 points** have no frequency and so have no position on a log x axis:
  210 sought and not found, and one (HSV-1 UL29 P597L) at a position no
  isolate covers. They are drawn in a jittered strip left of the data,
  lognormal about `10 ** -3.08` with σ 0.055 on the exponent, pale, `s = 9`,
  α 0.75. The legend names the split — "No frequency to plot (n = 211: 210 not
  observed, 1 not assessed)" — because Panel A and Tables 5 and 6 keep the two
  apart. They are not plotted at zero and not dropped.
- **Dashed horizontal line at y = 2×**, labelled "declared 2x threshold" at the
  left edge.
- **Dotted vertical line at x = 5%**, labelled "5%".
- **Shaded rectangle**, x > 5% and y > 5×, in the frequency colour at α 0.07,
  with a dotted horizontal rule along its lower edge at 5×, labelled
  "common (>5%) and resistant above 5x — n = 0". The region **contains no
  point**, and that emptiness is the panel's reason to exist.
- Above 5% frequency the highest point is **2.4×**; exactly **two** points
  clear the 2× line at that frequency and **none** reaches 5×. The shaded
  region therefore starts at 5× rather than at the threshold, since both
  entries that clear 2× there are marginal.
- Six points are labelled with virus, gene and substitution, and no others:

  | Label | Frequency | Fold change | Why it is labelled |
  | --- | --- | --- | --- |
  | HSV-1 UL23 R176Q | 1.7% | 200× | rare and strongly resistant |
  | HSV-1 UL23 R222C | 4.6% | 98× | the one near-common strong resistance allele; labelled leftwards, since it sits just outside the shaded region and a rightward label would read as inside it |
  | HSV-1 UL30 S724N | 0.3% | 72× | rare and strongly resistant |
  | HSV-1 UL23 R41H | 5.0% | 2.3× | one of the two that clear 2× at ≥ 5%; pushed above the line with a hairline leader |
  | HSV-2 UL23 G39E | 79.4% | 2.4× | the other, and the strongest common variant |
  | HSV-1 UL30 P920S | 23.3% | 1.05× | common and not resistant; pushed below the line |

- Medians are recorded in the figure data but not annotated: 1.5× for the 30
  observed, 5.0× for the 211 without a frequency.
- Legend below the axes, two columns, at `(0.5, -0.26)`.

---

## Figure 2 — Purifying selection by gene

Single panel, horizontal forest plot, 6.2 × 3.3 in.

- **X axis**: pN/pS against the population consensus, **linear**, limits `0` to
  `4.0`, labelled "pN/pS against the population consensus (95% bootstrap CI)".
  Linear rather than log: the Aim 2 contrast is a difference of estimates with
  an interval on that difference, and a log axis would make equal differences
  read as unequal distances. The one estimate above 1 is the unreliable row,
  which the panel marks rather than compresses.
- **Dashed vertical line at pN/pS = 1**, labelled "neutrality" in lower case at
  the top of the axis.
- **Y axis**: the eight virus–gene combinations, ordered reliable rows first,
  HSV-1 before HSV-2 within that, and by descending pN/pS within each block.
  The row order is therefore:

  | Row (top to bottom) | pN/pS | 95% CI | n isolates | Reliable |
  | --- | --- | --- | --- | --- |
  | HSV-1 UL23 thymidine kinase | 0.371 | 0.338 – 0.407 | 239 | yes |
  | HSV-1 UL5 helicase | 0.181 | 0.159 – 0.205 | 251 | yes |
  | HSV-1 UL30 DNA polymerase | 0.173 | 0.161 – 0.185 | 300 | yes |
  | HSV-1 UL52 primase | 0.140 | 0.128 – 0.154 | 299 | yes |
  | HSV-2 UL30 | 0.491 | 0.409 – 0.612 | 253 | yes |
  | HSV-2 UL23 (unreliable) | 2.456 | 1.744 – 3.674 | 160 | **no** |
  | HSV-2 UL52 (unreliable) | 0.542 | 0.480 – 0.621 | 225 | **no** |
  | HSV-2 UL5 (unreliable) | 0.167 | 0.140 – 0.196 | 247 | **no** |

- Each row: a point at the estimate, `ms = 5` with a white edge, and a
  `lw = 1.4` horizontal interval, both in the structure colour when the row
  passes the two-part reliability rule and in the pale colour when it does not.
- **`n` is in the tick label**, not at the right margin: beside the interval it
  collided with the widest CI (HSV-2 UL23's, which runs to 3.67) and ran off
  the axis.
- **Reliability is carried by the tick label as well as by colour** — a failing
  row reads "HSV-2 UL23  (unreliable)" — so the encoding survives greyscale and
  a colour-blind reader without open markers, dashed intervals or a shaded row
  background. Failing rows are shown, never dropped.
- **The Aim 2 contrast is a text annotation**, at `(1.45, 6.4)` in data
  coordinates, in the frequency colour: HSV-1 UL23 − UL30, difference
  **+0.1980**, 95% CI **[+0.1664, +0.2361]**, "UL23 higher in 100% of
  resamples". It is stated rather than drawn as a connector, because HSV-1 UL5
  sits between the two rows in rank order and a connector would cross a gene
  the comparison has nothing to do with.
- Title: "Purifying selection by gene", left-aligned.

For the caption: HSV-2 UL23's point estimate exceeds 1, which would indicate
diversifying selection, but it fails the reliability rule and must not be read
as such.

---

## Figure 3 — The structural signal, and its boundaries

Two panels side by side, width ratio 1.00 : 1.05.

### Panel A — average precision by gene, each against its own floor

**Vertical** grouped bars, five groups, two bars per group at width 0.36 —
structure-only in the structure colour, frequency-only in the frequency colour.

- **Y axis**: "Average precision", limits `0` to `1.08`.
- The no-skill floor is a **horizontal dashed segment** spanning each group at
  that gene's own prevalence, `lw = 1.0`, dash pattern `(0, (2.5, 1.6))`,
  drawn above the bars. Each pair is read against its own floor rather than
  against a shared zero: a bar of 0.44 under a floor of 0.50 is a failure,
  and a shared axis hides that.
- `n` is annotated above each group, 0.03 above the tallest of the two bars and
  the floor.
- **HSV-1 UL52 carries a dagger** on its tick label, with the footnote
  "† no ligand-resolved active site" below the axis. It is the only daggered
  group: all 7 HSV-1 UL5 labels carry `struct_site_resolved = 1` in
  `master_variant_table.tsv` and only UL52's 6 carry 0, so daggering UL5 would
  have asserted an explanation the data withholds for it.
- Legend below the axes, three entries, square markers for the two bar series
  plus the floor line.

| Group (left to right) | n | Prevalence (floor) | Structure AP | Frequency AP |
| --- | --- | --- | --- | --- |
| HSV-1 UL23 | 31 | 0.8387 | 0.9883 | 0.7897 |
| HSV-2 UL23 | 12 | 0.6667 | 1.0000 | 0.6806 |
| HSV-1 UL30 | 45 | 0.6222 | 0.8225 | 0.6717 |
| HSV-1 UL5 | 7 | 0.5714 | 0.5833 | 0.5714 |
| HSV-1 UL52 † | 6 | 0.5000 | 0.4444 | 0.5000 |

HSV-2 UL30 is absent from this panel by the panel's own fixed group list: all
18 of its labels are positive, so its prevalence is 1.00 and average precision
is 1.000 for any ranking whatsoever — a bar carrying no information against a
floor it cannot clear. The caption says so, rather than leaving the reader to
count five groups against six rows in Table 13.

The shape to bring out: the two UL23 groups clear their floors by a wide
margin, HSV-1 UL30 clears it modestly, and the last two **fail** — UL5 sits
0.012 above its floor and exactly at its frequency baseline, and UL52 falls
below both.

### Panel B — average-precision lift across five temporal hold-outs

Line plot, five series, one per feature group, on the **primary tier A** label
set.

- **X axis**: training cut-off year as a numeric axis, so the ticks sit at
  2005, 2008, 2010, 2012 and 2015 at their true spacing rather than evenly.
  Each tick label carries the split beneath the year — "2005\n41→78" — and the
  axis is labelled "Training cut-off year, and train → test split", so the
  primary 2012 cut-off needs no separate annotation.
- **Y axis**: "Average precision, lift over test-set floor", limits `-0.13` to
  `0.27`. **Dashed horizontal line at 0**, labelled "no skill" at the right.
- Distinct marker per series at `ms = 3.6`: structure circle, conservation
  square, ESM-2 triangle, full model diamond, frequency inverted triangle, so
  the panel survives greyscale.
- Structure is drawn at `lw = 1.8` and `zorder = 4` against `1.0` and `2` for
  the rest, so it reads as the top line, which it is at every cut-off.
- Legend below the axes, three columns. Series are not labelled at the
  right-hand end.
- Title: "Retrospective temporal hold-out across five cut-offs",
  left-aligned — not "prospective validation", which is the claim Section
  3.7.2 of the paper explicitly withdraws: only the assignment of a variant to
  one side of the split uses the cut-off, while every feature and every label
  is of today.

| Cut-off | Structure | Full model | ESM-2 | Conservation | Frequency |
| --- | --- | --- | --- | --- | --- |
| 2005 | **+0.1914** | +0.1486 | +0.1179 | +0.0640 | −0.0056 |
| 2008 | **+0.2143** | +0.1621 | +0.0521 | +0.0800 | +0.0423 |
| 2010 | **+0.2165** | +0.1231 | −0.0107 | +0.0570 | +0.0418 |
| 2012 | **+0.2298** | +0.0896 | +0.0499 | +0.0569 | +0.0531 |
| 2015 | **+0.1705** | +0.0753 | +0.1011 | +0.1688 | +0.0206 |

Each value is the feature **group's** performance, meaning the better of its
two estimators at that cut-off where the group was fitted with both. Structure
and the full model have a ridge and a forest; conservation, ESM-2 and frequency
have one estimator each, and the same best-of-two rule is applied to all five
so the series stay mutually comparable. Applying it to structure while taking
the ridge alone for the full model had put the plotted full model below
Table 15 at three of five cut-offs.

Frequency is below zero at one cut-off (2005) and ESM-2 at one (2010);
structure never falls below +0.1705, and on this primary set no other group
exceeds +0.1688 at any cut-off. That last bound belongs to the primary set: on
the secondary set of 235 the best alternative reaches +0.230, so the panel's
caption must not generalise it.
