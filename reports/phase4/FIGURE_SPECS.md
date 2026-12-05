# Figure specifications — HSV antiviral resistance paper

Every value below is the plotted value, taken from
`reports/phase4/figures/figure_data.json`. Nothing here is illustrative.

**Shared conventions.** Three panels per figure at most. Greyscale-safe: never
colour alone to distinguish a series — pair each with a distinct marker. Sans-serif
labels, no chart junk, no 3-D, no drop shadows, no gridlines heavier than hairline.
Axis labels carry units. Every panel letter is bold upper-case, top-left, outside
the axes. Target width 180 mm (double column), 300 dpi minimum, vector preferred.

---

## Figure 1 — The catalogue against the population it is applied to

Two panels, side by side.

### Panel A — frequency-band bar chart

Vertical bar chart. One bar per frequency band, **x axis ordered from absent to
most common** (not by height). Y axis: "Catalogued substitutions", **log scale**,
because one bar is 515 and another is 1. Print the count above every bar.

| Band (x-axis label) | Count |
| --- | --- |
| Not assessed | 1 |
| Not observed | 515 |
| Singleton | 45 |
| Rare (≤1%) | 21 |
| Uncommon (1–10%) | 36 |
| Common (10–50%) | 15 |
| Majority (>50%) | 11 |

Total 644. The "Not observed" bar should visually dominate — that is the finding.
Annotate the "Majority (>50%)" bar with a short callout: "reference carries the
minority residue".

### Panel B — fold change against population frequency, both log axes

Scatter plot. One point per catalogued substitution carrying a numeric phenotype,
**n = 241**.

- **X axis**: population frequency, log scale, from 0.1% to 100%.
- **Y axis**: maximum measured EC50 fold change, log scale, from about 0.1× to 300×.
- **30 points** sit on the frequency axis (observed in circulating virus).
- **211 points** have no frequency, so they have no position on a log x axis:
  210 sought and not found, and one (HSV-1 UL29 P597L) at a position no isolate covers.
  Place them in a **jittered vertical strip to the left of the axis**, visually
  separated by a gap and an axis break, labelled "No frequency to plot (n = 211: 210 not observed, 1 not assessed)". Do not
  plot them at zero and do not drop them.
- **Dashed horizontal line at y = 2×**, labelled "Pre-declared resistance threshold".
- **Dotted vertical line at x = 5%**.
- **Shaded rectangle**: x > 5% and y > 5×. This region **contains no point**.
  Label it "Common and strongly resistant: empty". This emptiness is the single
  most important thing in the figure — compose the panel so the eye lands there.
- Above 5% frequency the highest point is at **2.4×**; exactly **two** points
  clear the 2× line at that frequency, and **none** reaches 5×.
- Optionally annotate the two medians: 1.5× for the 30 observed, 5.0× for the
  211 unobserved.

---

## Figure 2 — Purifying selection by gene

Single panel. **Horizontal** forest-style plot (gene names are long).

- **X axis**: pN/pS, log scale, from about 0.1 to 4. **Solid vertical line at
  pN/pS = 1** labelled "Neutrality".
- **Y axis**: the eight virus–gene combinations, grouped by virus, HSV-1 block
  above HSV-2 block, with a thin separator between the blocks.
- Each row: a point at the estimate with a horizontal bootstrap 95% confidence
  interval. Print `n` isolates at the right margin of each row.
- **Reliability is the critical encoding.** Rows passing the two-part reliability
  rule are **filled** markers with solid intervals. Rows failing it are **open**
  markers with dashed intervals and a grey row background, and carry a marginal
  note "below reliability threshold". Do not colour-code this; do not omit the
  failing rows.

| Row | pN/pS | 95% CI | n isolates | Reliable |
| --- | --- | --- | --- | --- |
| HSV-1 UL23 | 0.371 | 0.338 – 0.407 | 239 | yes |
| HSV-1 UL30 | 0.173 | 0.161 – 0.185 | 300 | yes |
| HSV-1 UL5 | 0.181 | 0.159 – 0.205 | 251 | yes |
| HSV-1 UL52 | 0.140 | 0.128 – 0.154 | 299 | yes |
| HSV-2 UL23 | 2.456 | 1.744 – 3.674 | 160 | **no** |
| HSV-2 UL30 | 0.491 | 0.409 – 0.612 | 253 | yes |
| HSV-2 UL5 | 0.167 | 0.140 – 0.196 | 247 | **no** |
| HSV-2 UL52 | 0.542 | 0.480 – 0.621 | 225 | **no** |

**Inset or annotation, the pre-declared contrast:** HSV-1 UL23 minus HSV-1 UL30 =
**+0.198**, 95% CI **+0.166 to +0.236**, and the difference holds in **100% of
bootstrap resamples**. The two intervals do not overlap — draw the reader's eye
to that, since it is the whole of Aim 2.

Note for the caption: HSV-2 UL23's point estimate exceeds 1, which would indicate
diversifying selection, but it fails the reliability rule and must not be read
as such.

---

## Figure 3 — The structural signal, and its boundaries

Two panels, side by side.

### Panel A — average precision by gene, each against its own floor

Grouped horizontal bar chart. One group per virus–gene combination, **five groups**.
Within each group, two bars: structure-only model and frequency baseline.

- **X axis**: average precision, 0 to 1.
- For each group draw a **short vertical tick at that gene's own prevalence**
  (the no-skill floor) spanning the group's height, so each pair is read against
  its own floor and not against a shared zero. This is essential: a bar of 0.41
  above a floor of 0.50 is a failure, and a shared axis hides that.
- Print `n` beside each group label.
- Mark **HSV-1 UL52 with a dagger (†)**, the one gene with no ligand-resolved
  active site.

| Group | n | Prevalence (floor) | Structure AP | Frequency AP |
| --- | --- | --- | --- | --- |
| HSV-1 UL23 | 31 | 0.839 | 0.988 | 0.790 |
| HSV-2 UL23 | 12 | 0.667 | 1.000 | 0.681 |
| HSV-1 UL30 | 45 | 0.622 | 0.823 | 0.672 |
| HSV-1 UL5 | 7 | 0.571 | 0.583 | 0.571 |
| HSV-1 UL52 † | 6 | 0.500 | 0.444 | 0.500 |

HSV-2 UL30 is deliberately absent from this panel: all 18 of its labels are
positive, so its prevalence is 1.00 and average precision is 1.000 for any
ranking whatsoever — a bar carrying no information, against a floor it cannot
clear. Say so in the caption rather than leaving the reader to count five groups
against six rows in the table.

The shape to bring out: the two UL23 rows clear their floors by a wide margin,
UL30 clears it modestly, and the last two rows **fail** — UL5 sits within 0.012
of its floor and exactly at its frequency baseline, and UL52 falls below both.

### Panel B — average-precision lift across five temporal hold-outs

Line plot, five lines, one per feature group.

- **X axis**: training cut-off year, five equally spaced categorical ticks —
  2005, 2008, 2010, 2012, 2015.
- **Y axis**: average-precision lift over the test-set prevalence floor, roughly
  −0.10 to +0.25. **Solid horizontal line at 0** labelled "No skill".
- Distinct marker per series (circle, square, triangle, diamond, inverted
  triangle) so the panel survives greyscale.
- **Structure is the top line at every cut-off and must read as such** — heavier
  stroke, labelled at the right-hand end rather than in a legend box if space allows.
- Annotate the 2012 tick as the nominated primary cut-off (train 59 → test 60).

| Cut-off | Structure | Full model | ESM-2 | Conservation | Frequency |
| --- | --- | --- | --- | --- | --- |
| 2005 | **+0.195** | +0.149 | +0.118 | +0.085 | −0.077 |
| 2008 | **+0.215** | +0.162 | +0.052 | +0.100 | +0.019 |
| 2010 | **+0.218** | +0.123 | −0.011 | +0.062 | +0.020 |
| 2012 | **+0.229** | +0.090 | +0.050 | +0.042 | +0.030 |
| 2015 | **+0.170** | +0.075 | +0.101 | +0.162 | −0.006 |

Each value is the feature **group's** performance, meaning the better of its two
estimators at that cut-off where the group was fitted with both. Structure and
the full model have a ridge and a forest; conservation, ESM-2 and frequency have
one estimator each.

Frequency is below zero at two cut-offs (2005 and 2015); ESM-2 at one (2010);
structure never falls below +0.170, and no other group exceeds +0.162 at any
cut-off. Those are the panel's content.
