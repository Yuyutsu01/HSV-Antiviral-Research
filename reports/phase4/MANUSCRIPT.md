# Most catalogued HSV antiviral resistance mutations have never been checked against the virus that circulates

*Authors and affiliations to be completed.*

**Correspondence:** *to be completed*

**Keywords:** herpes simplex virus; antiviral resistance; allele frequency;
thymidine kinase; DNA polymerase; helicase–primase; aciclovir; pritelivir

**Running title:** Population frequencies of catalogued HSV resistance mutations

---

## Abstract

Catalogues of antiviral resistance mutations in herpes simplex virus are
assembled from case reports and phenotyping studies. They record that a
substitution was present in a resistant isolate, but not how common that
substitution is in circulating virus generally. Without that denominator a
natural polymorphism and a resistance determinant are indistinguishable.

We assembled allele frequencies for every catalogued HSV mutation in thymidine
kinase (UL23), DNA polymerase (UL30), helicase (UL5) and primase (UL52) from
599 publicly deposited genomes, and used them to recontextualise the catalogue.

Of 644 catalogued substitutions, **128 occur in circulating virus, 515 were
sought at a covered position and not found, and 1 could not be assessed**. Eleven are the *majority* allele, meaning the reference sequence carries
the minority residue; a further 15 exceed 10%. Seven are recommended for
reclassification as polymorphisms. Forty-one are common in circulation but have
never been phenotyped, and are an immediate target for future assay work.
Three initially appeared to be circulating resistance alleles; none survives
scrutiny: one is carried by a single submission, one is dominated by one
submission among three, and one rests on a 2.3-fold phenotype.
Among the 241 substitutions with a measured phenotype, none that exceeds 5%
frequency exceeds 2.4-fold resistance: there is no common strongly resistant
allele in circulating HSV.

Thymidine kinase is under substantially weaker purifying selection than DNA
polymerase (pN/pS 0.371 against 0.173; difference +0.1980, 95% CI +0.1664 to
+0.2361, 100% of bootstrap resamples), consistent with its dispensability for
replication in vitro and with the greater tolerance of its sequence for
substitution.

None of the 251 HSV-1 UL5 and 299 HSV-1 UL52 sequences carries a
catalogued helicase–primase resistance substitution, recording a
pre-therapeutic baseline of effectively zero before pritelivir and amenamevir
enter wide use.

Finally, we asked whether sequence- and structure-based features predict
measured fold change better than population frequency. They do, but the finding
that matters is narrower: distance to the bound ligand and solvent accessibility
reach an average precision of 0.916 against a no-skill floor of 0.731, while
population frequency reaches 0.748 — **at its own floor**. The structural
signal is strongest in thymidine kinase, whose substrate pocket is resolved with thymidine monophosphate and ADP bound
(AP 0.988); it disappears for helicase and primase (0.583 and 0.444), and for
primase the active site is demonstrably unresolved. It survives a retrospective
temporal test with contemporary features: across five nested hold-outs
splitting the literature from 2005 to 2015, structure is the best feature group
at every cut-off, at a lift of +0.171 to +0.230 on the primary set against a
best-of-the-rest that never exceeds +0.169 there. It also survives an explicit 50-residue training buffer
around every test fold, and labels recomputed from engineered records alone. At
the pre-declared 2-fold operating point the best-ranking model's Matthews
correlation is 0.15, and 8 of 22 models classify every variant identically. A model that ranks well and decides uselessly is the honest
summary.

---

## 1. Why the denominator is missing

A resistance catalogue is a record of ascertainment. An entry means someone
sequenced a resistant isolate, found a substitution, and reported it. Nothing in
that process establishes how often the substitution occurs anyway.

The consequence is not hypothetical. Eleven substitutions catalogued as
resistance-associated in HSV are the commonest residue at their position in
circulating virus. For those, the catalogue has recorded a property of the
reference sequence rather than of the virus.

The gap persists because the two kinds of data sit in different places.
Resistance phenotypes live in the primary literature and in curated databases;
population allele frequencies require assembling and aligning public genomes.
Nobody is being careless. The denominator is simply a different task, and this
is that task.

## 2. Methods

### 2.1 Sources, frozen

HerpesDRG (Charles et al. 2024), pinned at commit `22fc186` (retrieved 2026-11-01T19:30:05Z, MD5
`d78ad69a…`), active entries only (`status == "A"`). GenBank nucleotide records
for taxa 10298 (HSV-1) and 10310 (HSV-2) restricted to 140–200 kb, queried
2026-11-01T20:02:36Z and 20:07:23Z. All 1,143 returned accessions are listed in
`data/release/accession_list.tsv` **with their fate**, so that an absent
accession can be distinguished from an excluded one.

### 2.2 From 1,143 retrieved accessions to the 599 retained

| Fate | n |
| --- | --- |
| Analysed | **599** |
| Duplicate of an isolate already counted | 286 |
| No coding sequence extracted | 168 |
| Laboratory-adapted strain | 30 |
| Every extracted target gene failed quality control | 28 |
| Serial isolate from an already-represented patient | 18 |
| Non-human host | 14 |

The table assigns each accession the single **terminal** fate it reached in
pipeline order, which is how `accession_list.tsv` records it: a record that is
both a laboratory strain and a sequence duplicate is counted once, under
whichever filter it met first. De-duplication itself operates at three levels —
identical sequence across all four genes, strain name, and patient. The laboratory-strain and host filters are applied first, removing 27 and 13 of the 943, and de-duplication then removes 281, 5 and 18, leaving 599. All 544 excluded accessions decompose as 169 with no target-gene annotation, 31 whose every extracted gene failed quality control, and those 27, 13, 281, 5 and 18; Table 1 differs in four records that each meet two filters.

Two intermediate denominators are worth stating because they are easy to
conflate. Of the 1,143 retrieved, **974 yield at least one target-gene
coding sequence** — the 1,143 less 169 whose annotation yields none, of which
168 carry that as their terminal fate while one is recorded instead as a
laboratory strain, because that filter is checked first — and **943 of those
974 have at least one coding sequence passing quality control**. The effective
population denominator is therefore 943 genomes rather than the 1,143 a
length-filtered query returns, and 599 after de-duplication and the strain and
host filters. An earlier version of this paragraph gave 943 as the annotated
count and 848 as the number passing quality control; both are wrong. 848 is
1,143 less the 168 with no coding sequence and the 127 that an earlier release attributed to quality control, which is not the same quantity, and the two correct
counts are read directly off `data/interim/cds_qc.tsv`. Sequence identity alone cannot
establish that two submissions came from different patients, so these are
retained accessions rather than demonstrably independent isolates. The patient
level matters more than it sounds — see §3.1.

Per-gene coverage: HSV-1 239–300 sequences, HSV-2 160–253.

**Geographic and clinical-source composition.** A country of origin is recorded
for **417 of the 599** retained accessions, and the recorded origins are not a
sample of circulating HSV in any useful sense:

| Origin | HSV-1 | HSV-2 | Total | % of those recorded |
| --- | --- | --- | --- | --- |
| United States | 128 | 222 | **350** | 83.9% |
| Africa (9 countries) | 13 | 20 | 33 | 7.9% |
| Asia (4 countries) | 11 | 5 | 16 | 3.8% |
| South America (2 countries) | 1 | 12 | 13 | 3.1% |
| Europe (3 countries) | 4 | 1 | 5 | 1.2% |
| **Not recorded** | 152 | 30 | **182** | — |

Five sixths of the accessions with a recorded origin are from one country, and
the gap in recording is itself asymmetric: origin is absent for 152 of 309
HSV-1 accessions but only 30 of 290 HSV-2. No continent outside North America
contributes more than 33 accessions, and 16 of the 19 countries represented
contribute fewer than ten accessions each. Origins are counted as GenBank
annotates them, with sub-national detail dropped to the country; one record
annotated `USSR` is counted under Russia, which is the only such merge. Clinical source is worse: the GenBank
`isolation_source` qualifier is populated for only **56 of 599**, and 44 of
those 56 are ocular — corneal, conjunctival or eyelid isolates from a small
number of ophthalmic submissions — against 2 genital, 4 oral or cutaneous
lesion and 6 blood, serum, urine or CSF. The anatomical site these frequencies
describe is therefore unknown for 91% of the set, and such source information
as exists points at a body site that is not where either virus is usually
sampled.

Both breakdowns are reported because they bound the claim, not because they
rescue it. A frequency in this work is a frequency among retained public
accessions with coverage at that site, predominantly North American, of
unrecorded anatomical origin. §8 states what follows for generalisation.

### 2.3 Evidence tiers

The catalogue holds 700 active entries, of which 644 are single-residue
substitutions; the remaining 56 are 30 nonsense, 24 indel/frameshift and 2
other variants, which this work does not analyse. Every count in this paper is
over the 644 unless stated otherwise.

Of those 644, **643 fall in the four analysed genes and one does not**: a
single HSV-1 UL29 entry (P597L, Tier A) that no target-gene alignment covers,
so its coverage is zero and no frequency can be estimated for it either way. It
is retained in the released reclassification table for completeness and counted
below under "not observed", which is where a reader comparing the table against
these counts will find it; it is never a callable site.

Tier is taken from `strain_generation`, keeping the strongest available per
mutation. Across the 644 substitutions: **A, engineered** (recombinant BAC or
marker transfer) **133**, **B, lab-selected** **66**, **C, clinical isolate**
**445**. Tier A is the primary set for anything involving phenotype, because
only there is the genotype–phenotype link experimentally isolated.

**Of the 133 Tier A substitutions, 119 reach the modelling set**: 11 carry a
qualitative resistance call with no numeric fold change, and 3 more are
dropped as co-mutations or for want of a reference protein. The 119 is the
primary set throughout §§5 and 6.

**How the fold change is formed, and the limitation it carries.** A catalogue
entry may hold several phenotype records, from different studies, assays and
drugs. The value used here is the maximum over all of them:

$$\mathrm{FC}(v) = \max_{r \in \mathcal{R}(v)} \quad \max_{d \in \mathcal{D}(r)} \mathrm{fc}(r, d),$$

for records $\mathcal{R}(v)$ of variant $v$ and drugs $\mathcal{D}(r)$ tested in
record $r$. Taking the maximum is the conservative choice for Aim 1, whose
question is whether a *common* allele could be resistant *under any reading of
the catalogue* — understating a phenotype would manufacture the reassuring
answer. It has a cost, declared here because it matters in §3.1: the maximum
may come from a drug whose activation does not involve the mutated gene, in
which case it is a measurement of assay noise rather than of resistance.

### 2.4 Alignment, and a sensitivity analysis of the alignment choice

Target coding sequences are identified from GenBank annotation rather than by
similarity search, so no sequence is assigned to a gene by homology alone.
Variant calls are then made against reference-anchored pairwise alignment
(Biopython `PairwiseAligner`, Cock et al. 2009), scored with BLOSUM62 (Henikoff
and Henikoff 1992) and free terminal gaps, which keeps every residue directly
comparable to reference coordinates without a column-mapping step and stops
partial coding sequences being penalised for starting late or ending early.
Within a species the sequences are closely related: median identity to the
per-gene consensus runs from 99.5% to 99.9%, and the least similar full-length
sequence in any gene is 97.3%.

An earlier version of this section stated that no multiple-sequence-alignment
tool was available and that neither MAFFT nor BLAST could be installed. That
was false. FAMSA (Deorowicz et al. 2016) installs as a Python extension through
`pyfamsa` and needs no external binary, so the claim is replaced here by a
measurement.

**The two schemes agree.** A codon-aware multiple alignment was built over the
same data in the standard pal2nal construction — each coding sequence
translated, the reference and all translated proteins aligned in one pass with
FAMSA, and the codon alignment induced by expanding each aligned residue back
to its own codon — and compared against the pairwise calls variant by variant.
The multiple alignment recovers all 747 variants the pairwise path finds, loses
none, and adds five, each seen in a single accession. Of the 747 shared variants
21 differ in count or coverage, the largest frequency shift anywhere is 0.0137
(HSV-2 UL23 T270P, 5/143 to 3/141), and 12 of the 21 lie in one indel-prone
stretch of HSV-2 UL52 between positions 574 and 600. The induced codon mapping
returned no inconsistencies across all eight virus–gene sets. **No moved or
added variant is catalogued**, so no frequency band, no interpretive flag and
no result in this work depends on the alignment scheme. The aligner is pinned
to a UPGMA guide tree on a single thread, because `pyfamsa` defaults to all
available cores and a multi-threaded run returns a different alignment. The
comparison is released as `reports/phase4/msa_sensitivity.json`.

The selection estimates were tested against the same alternative
alignment, by re-deriving pN/pS with the codon mapping taken from the multiple
alignment (`p2_04_selection_msa_check.py`, which imports its arithmetic from
the selection script so that only the alignment differs, and whose pairwise
control reproduces all eight committed per-gene values exactly). Every gene
reported as an estimate is unchanged: three of the four HSV-1 genes return a
bit-identical estimate, HSV-1 UL30 moves by 3×10⁻⁷, HSV-2 UL30 by −0.0014,
and the Aim 2 contrast is identical at **+0.1980 [+0.1664, +0.2361], 100%
support**. The multiple-alignment estimate falls
inside the pairwise bootstrap interval for all eight virus–gene sets and no
reliability status changes. The one material movement, HSV-2 UL23 from 2.4561
to 2.0971, is in the gene that fails the reliability rule on both counts and
carries no claim either way. See `reports/phase2/selection_msa_check.json`.

### 2.5 Frequencies and ascertainment

A variant's frequency is its carrier count over the number of sequences with
usable coverage at that position, $\hat{p} = k/n$, reported with a 95% Wilson
score interval (Wilson 1927). For $z = 1.96$ the interval is

$$
\frac{\hat{p} + \dfrac{z^{2}}{2n}}{1 + \dfrac{z^{2}}{n}}
\pm
\frac{z}{1 + \dfrac{z^{2}}{n}}
\sqrt{\frac{\hat{p}(1-\hat{p})}{n} + \frac{z^{2}}{4n^{2}}},
$$

truncated to $[0, 1]$. The Wilson interval rather than the Wald interval
$\hat{p} \pm z\sqrt{\hat{p}(1-\hat{p})/n}$ because nearly every frequency here
is small and many are zero, where Wald coverage falls far below nominal and the
interval collapses to zero width at $\hat{p} = 0$ (Agresti and Coull 1998).
Implementation: `scripts/p1_04_frequencies.py`.

Every frequency additionally carries:

- `n_studies_carrying` — distinct submissions contributing a carrier;
- `loso_min_freq` — the lowest frequency under leave-one-study-out;
- `max_study_share` — the largest share of carriers from one submission;
- `study_dominated` — whether dropping one study more than halves the frequency.

These are not supplementary. A 5% allele drawn entirely from one submission and
a 5% allele seen across five are different claims, and the table refuses to
state one without the other.

### 2.6 Selection

pN/pS by the Nei–Gojobori counting method (Nei and Gojobori 1986) with a
Jukes–Cantor correction (Jukes and Cantor 1969), measured **against the
population consensus rather than the reference**. Using the reference would
count every position where the reference is the minority residue as
polymorphism, inflating the estimate by a term that has nothing to do with
selection.

For a codon $c$, the synonymous and non-synonymous site counts are

$$
S(c) = \sum_{i=1}^{3} \frac{1}{3} \sum_{b \neq c_i}
  \mathbf{1}\left[ \tau(c^{i \to b}) = \tau(c) \right],
\qquad N(c) = 3 - S(c),
$$

where $c^{i \to b}$ is $c$ with position $i$ replaced by base $b$ and $\tau$ is
the standard genetic code. Each of the three alternative bases at a position
contributes $1/3$ of a site, so the three positions sum to 3.

For a pair of aligned codons differing at $m$ positions, the synonymous and
non-synonymous **differences** are averaged over all $m!$ shortest mutational
pathways between them, each pathway weighted equally:

$$
S_d = \frac{1}{m!} \sum_{\pi \in \Pi_m} s(\pi),
\qquad
N_d = \frac{1}{m!} \sum_{\pi \in \Pi_m} \bigl(m - s(\pi)\bigr),
$$

with $s(\pi)$ the number of synonymous steps along pathway $\pi$. This is what
makes the method a *counting* method rather than a model fit, and it is the
step most often omitted when "Nei–Gojobori" is cited; it is written out here
because the choice is not neutral for codons differing at two or three
positions. Implementation: `scripts/p2_02_selection.py`.

Summing $S$, $N$, $S_d$ and $N_d$ over all compared codons gives the raw
proportions $p_S = S_d / S$ and $p_N = N_d / N$, to which the Jukes–Cantor
correction for multiple hits at the same site is applied:

$$
d = -\frac{3}{4}\ln\left(1 - \frac{4p}{3}\right),
\qquad \text{undefined for } p \geq \tfrac{3}{4},
$$

and the reported statistic is the ratio $d_N / d_S$. At the divergences seen
here ($p \ll 0.1$) the correction is small, and it is applied rather than
skipped so that genes of different divergence remain comparable. Confidence
intervals are percentile bootstrap over accessions, 1,000 replicates.

A gene's estimate is called reliable only when two conditions both hold: at
least 50 synonymous differences ($S_d \ge 50$), and fewer than 60% of its
non-synonymous differences concentrated in its five most variable sites. The
second guards against a ratio driven by a handful of positions, which the first
cannot detect. Three of the eight virus-gene combinations fail:

| Combination | $S_d$ | Top-five share | Fails on |
| --- | --- | --- | --- |
| HSV-2 UL23 | 32 | 0.79 | both |
| HSV-2 UL5 | 386 | 0.73 | concentration |
| HSV-2 UL52 | 326 | 0.62 | concentration |

A failing gene is still plotted, greyed and labelled (Figure 2), because a row
that is absent is easier to misread than a row that is flagged. What is withheld
is the HSV-2 Aim 2 contrast, which needs both of its genes and has one.

### 2.7 Features and models for Aim 4

Six baselines, each run alone: frequency, conservation (per-site non-synonymous
rate and coverage), amino-acid properties, BLOSUM62 exchangeability, structure,
and ESM-2. BLOSUM62 is one of the eight features inside the properties group
rather than a group beside it, so the staged models proceed in five cumulative
steps — frequency, conservation, properties, structure, ESM-2 — with no step of
its own for exchangeability. Both estimators impute a missing feature with the
training-fold median; ridge also standardises.

**Gene identity is excluded as a feature.** It predicts label prevalence
directly — UL30 contributes 63 of the 119 labels (45 in HSV-1, 18 in HSV-2) at
a different base rate from UL52's 6 — so including it would let a model recover
prevalence instead of biology. Gene is a grouping key only.

**The active site is defined by the ligands present in each structure, not by a
list of catalytic residues.** A hand-written list would import the published
claim about where resistance mutations sit, which is what Aim 4 is testing.
Structures were auto-selected by alignment coverage: 1vtk (UL23), 8exx (UL30),
9vlq (UL5), 9nnp (UL52). The geometry validated itself without any residue
being named: the HSV-1 thymidine pocket residues came out buried and in contact
range (E83 2.79 Å, Y101 2.67 Å, Q125 2.85 Å, R163 2.45 Å, R222 3.27 Å, all with
relative accessibility ≈ 0).

Structures are taken from the Protein Data Bank (Berman et al. 2000). Solvent
accessibility is computed by the Shrake–Rupley algorithm (Shrake and Rupley
1973) as implemented in Biopython, and reported as a **relative** accessibility

$$\mathrm{RSA}(i) = \frac{\mathrm{SASA}(i)}{\mathrm{ASA}_{\max}(a_i)},$$

where $\mathrm{ASA}_{\max}$ is the theoretical maximum accessible area for the
residue's amino-acid type, taken from Tien et al. (2013). Normalising matters
because raw SASA is not comparable across residue types: a fully exposed
glycine and a buried tryptophan can return similar absolute areas.

**UL52 has no resolved site of its own** — zero residues within 5 Å of any
ligand, median distance 42 Å, its nearest ligand belonging to a neighbouring
subunit. Those rows carry `site_resolved = 0`. This turns out to matter a great
deal (§5.3).

ESM-2 `esm2_t33_650M_UR50D` (Lin et al. 2023), scored zero-shot by the masked
marginal of Meier et al. (2021). The position of interest is replaced by the
mask token and the variant is scored by the log-ratio of the two residues'
probabilities at that position:

$$
s(i, a \rightarrow b) = \log P\left(x_i = b \mid x_{\setminus i}\right) - \log P\left(x_i = a \mid x_{\setminus i}\right),
$$

both terms taken from the same softmax over the amino-acid vocabulary, computed
in float32 regardless of the model's inference precision. A negative score
means the model prefers the reference residue. Nothing is fitted: no label is
seen, so this feature cannot leak the target.

Deep networks and fine-tuned language models were excluded in advance: at a few
hundred labelled positives they cannot be fitted or validated.

**Cross-validation, stated completely.** The unit is one amino-acid
substitution; the primary set is the 119 Tier A variants. Nothing is split at
random, because positions within a gene are not independent — they share a
structural context, a conservation column and often a source study, and a
random fold would place neighbouring residues on both sides of the split
(Roberts et al. 2017). Two grouped schemes are run:

| Scheme | Group key | Groups | Outer splitter | Test rows per fold |
| --- | --- | --- | --- | --- |
| Leave-one-gene-out | `virus:gene` | 6 | `LeaveOneGroupOut` | 6 to 45 |
| Position blocks | `virus:gene:floor(pos/50)` | 44 | `GroupKFold(5)` | about 24 |

The six gene groups hold 45 (HSV-1 UL30), 31 (HSV-1 UL23), 18 (HSV-2 UL30), 12
(HSV-2 UL23), 7 (HSV-1 UL5) and 6 (HSV-1 UL52) variants. The 44 position
blocks hold 1 to 13 variants each and are assigned whole to folds, so no
residue within 50 positions of a test residue in the same gene is ever in
training.

Hyperparameters are selected **inside each training fold only**, by an inner
`GroupKFold` with $\min(3, |G_{\text{train}}|)$ splits over that fold's own
groups, scored by Spearman $\rho$. The selected configuration is refit on the
whole training fold and predicts the test fold once; this nesting is what keeps
the reported figure from being a model-selection score rather than a
generalisation score (Varma and Simon 2006). Estimators are ridge regression
(Hoerl and Kennard 1970) over $\alpha \in \lbrace 0.1, 1, 10, 100 \rbrace$ and a random
forest (Breiman 2001) of 300 trees over `min_samples_leaf` $\in \lbrace 1, 5 \rbrace$ and
`max_features` $\in \lbrace 0.5, 1.0 \rbrace$. Every fold's predictions are written back
into a single out-of-fold vector of length 119, and that vector — not any
within-fold score — is what §5 evaluates.

The primary metric is average precision, reported beside the positive-class
prevalence; the 2-fold threshold and the metric hierarchy were fixed before
data acquisition (`PRE_DECLARATION.md`).

### 2.8 Statistical definitions

Every estimator and test used in §§5 and 6 is defined here, so that no reported
number depends on a convention the reader has to guess. Implementation:
`scripts/p4_01_metrics.py` and `scripts/p3_05_audit.py`.

**Average precision.** Variants are ranked by score, descending, with stable
tie-breaking. With $y_k \in \lbrace 0,1 \rbrace$ the label of the $k$-th ranked variant and
$P = \sum_k y_k$ the number of positives,

$$
\mathrm{AP} = \frac{1}{P} \sum_{k=1}^{n} y_k \cdot
  \frac{\sum_{j \le k} y_j}{k}.
$$

This is the step-wise sum — precision at each positive, averaged over the
positives — not the trapezoidal area under an interpolated precision–recall
curve. The two differ at small $n$, and the choice is stated because it moves
the third decimal of every figure in §5.2. A scoring independent of the labels
has $\mathbb{E}[\mathrm{AP}] = P/n$, the prevalence, which is why AP is never
reported here without it (Davis and Goadrich 2006; Saito and Rehmsmeier 2015).

**Precision at 95% recall.** Precision at the highest score threshold at which
cumulative recall reaches 0.95, the threshold being the end of a run of tied
scores and never a cut inside one.

**Matthews correlation** (Matthews 1975), at the pre-declared operating point
$s \ge \log_{10} 2$:

$$
\mathrm{MCC} = \frac{TP \cdot TN - FP \cdot FN}
  {\sqrt{(TP{+}FP)(TP{+}FN)(TN{+}FP)(TN{+}FN)}}.
$$

When the prediction is constant at that threshold the denominator is zero and
MCC is undefined. That is reported as `threshold_degenerate`, not as a missing
value: it is the finding that the model makes no usable decision.

**Rank agreement** is Spearman's $\rho$ (Spearman 1904) between predicted score
and observed $\log_{10}$ fold change — the statistic in which every figure in
§6.1, §6.2 and §6.3 is quoted.

**Calibration** is the ordinary least-squares slope and intercept of observed
$\log_{10}$ fold change on predicted score. Slope 1 with intercept 0 is
perfect; slope below 1 is under-dispersion, that is, shrinkage toward the mean.

**Bootstrap intervals** are percentile intervals resampled **over mutations**
(Efron 1979): 2,000 replicates for average precision, precision at 95% recall,
the Matthews correlation and Spearman's $\rho$, and 1,000 for the Phase 2
selection ratios. Calibration slope and intercept and the non-primary AUROC are
point estimates without intervals. The model generator is seeded once per run;
the selection bootstrap re-seeds from the same constant per gene, so a gene's
interval does not depend on which genes ran before it. Resampling mutations
rather than
predictions is deliberate — the latter treats each prediction as an independent
draw and understates the interval, when the sampling unit is the variant.

**Model-versus-baseline comparison** is a paired bootstrap of the AP advantage.
On each of 2,000 resamples $b$ the same resampled mutations score both models,
giving $\Delta_b = \mathrm{AP}_b(\text{model}) - \mathrm{AP}_b(\text{frequency})$;
resamples containing only one class are discarded. Pairing on the same resample
removes between-resample variance from the comparison. The interval is the
2.5th and 97.5th percentiles of $\lbrace \Delta_b \rbrace$, and the two-sided $p$ is the
sign-flip proportion, doubled and capped:

$$
p = \min\left(1, \quad 2 \min\left(
  \widehat{\Pr}[\Delta \le 0], \quad
  \widehat{\Pr}[\Delta \ge 0] \right)\right).
$$

**Multiplicity.** Holm–Bonferroni (Holm 1979) across the 21
model-versus-baseline comparisons within each cross-validation scheme. With $p_{(1)} \le \dots \le p_{(m)}$ ordered,
the adjusted value is

$$
\tilde{p}_{(i)} = \max_{j \le i} \min\left(1, (m - j + 1) p_{(j)}\right),
$$

the running maximum enforcing monotonicity. Holm rather than
Benjamini–Hochberg because the question is whether *any* model beats the
baseline, which calls for control of the family-wise error rate rather than of
the false discovery rate.

**Permutation nulls.** The target is permuted **within** cross-validation
groups, preserving each group's mean label and destroying only the
feature–label link, and the whole nested cross-validation is re-run. With
$R = 100$ replicates and $\rho_{\text{obs}}$ the observed value, the one-sided
$p$ uses the add-one estimator

$$
p = \frac{1 + \lvert \lbrace r : \rho^{*}_{r} \ge \rho_{\text{obs}} \rbrace \rvert}{1 + R},
$$

which cannot return zero: the smallest attainable value is
$1/101 \approx 0.0099$, and no $p$ below that is claimed anywhere in this
paper. A result is called usable only when $p < 0.05$ **and**
$\rho_{\text{obs}} > 0$, because §6.1 shows the null is not centred at zero.

**Conservation-matched negatives.** Conservation is binned at the quartiles of
the pooled distribution, so that neither class defines the grid. Within each
bin both classes are subsampled to the smaller of the two counts, equalising
the conservation distribution by construction; 100 independent draws are taken
and the reported figure is the mean with a percentile interval. Both classes
are subsampled rather than only the negatives because the negatives are the
minority here (32 against 87), so a draw sized to the positives would silently
return the whole pool and test nothing.

**Residualisation.** For each ESM feature $E_j$, an OLS fit on the conservation
and structure features $C$ gives $\hat{E}_j = C\hat{\beta}_j$, and the feature
is replaced by its residual $E_j - \hat{E}_j$. What survives is the part of
ESM-2's signal that conservation and structure cannot account for.

**Seeds.** One seed per stage, recorded in that stage's JSON summary beside the
replicate counts, so every interval and $p$-value in this paper is reproducible
exactly.

## 3. Aim 1 — what the catalogue looks like with a denominator

Of 644 catalogued substitutions, 128 occur in circulating virus (Figure 1A).

| Band | n | |
| --- | --- | --- |
| Not observed | 515 | Sought at a position covered by 160 to 300 sequences and not found |
| Not assessed | 1 | HSV-1 UL29 P597L: no retained sequence covers that position, so the entry has no denominator (§2.3) |
| Singleton | 45 | One carrier |
| Rare (≤1%) | 21 | Two or more carriers, at or below 1%; four sit at exactly 1% |
| Uncommon (1–10%) | 36 | |
| **Common (10–50%)** | **15** | |
| **Majority (>50%)** | **11** | The reference carries the minority residue |

Interpretive flags:

| Flag | n | What it means |
| --- | --- | --- |
| `reference_artifact` | 10 | Majority allele, no measured resistance |
| `reclassify_as_polymorphism` | 7 | Catalogued as resistance-associated, above 1%, fold change at or below 2× |
| `unphenotyped_but_common` | 41 | Above 1% in circulation, no numeric fold change on record |
| `consistent_rare` | 60 | Rare, as a resistance determinant should be |
| `consistent_with_resistance` | 6 | Rare and phenotypically resistant |
| `circulating_resistance_allele` | 3 | Between 1% and 50%, fold change above 2× — all three fail on inspection |
| `majority_allele_with_measured_resistance` | 1 | Above 50% and above 2×: HSV-2 UL23 G39E, at 79% and 2.4× |

**The seven `reclassify_as_polymorphism` entries are the paper's concrete
deliverable**, and the 41 `unphenotyped_but_common` entries are a direct
call to action: each is carried by more than 1% of circulating virus, so a
laboratory will meet them and has no phenotype to interpret them with. Both
sets are named below, cited to the primary studies their phenotype records come
from rather than to the catalogue that collects them.

The seven proposed for reclassification:

| Substitution | Freq | Tier | Measured phenotype | Numeric source | Other records |
| --- | --- | --- | --- | --- | --- |
| HSV-1 UL30 P920S | 0.233 | A | ACV 1.05× (PRA); CDV 0.65× (PRA); FOS 0.73× (PRA) | Bestman-Smith and Boivin 2003 | — |
| HSV-1 UL30 D672N | 0.203 | C | ACV 0.5× (PRA); GCV 0.3× (PRA); FOS 1.3× (PRA) | Kakiuchi et al. 2017 | resistant call in Sauerbrei et al. 2010; polymorphism in Burrel et al. 2010 |
| HSV-1 UL23 V348I | 0.092 | C | ACV 0.3× (yield reduction); FOS 0.8× (yield reduction) | Stránská et al. 2004 | resistant call in Sauerbrei et al. 2013; polymorphism in Sauerbrei et al. 2010 |
| HSV-1 UL23 E43A | 0.025 | B | ACV 1.3× (dye uptake) | Labrunie et al. 2019 | polymorphism in Kaspar et al. 2017 |
| HSV-1 UL23 I326V | 0.017 | B | ACV 1.3× (dye uptake) | Labrunie et al. 2019 | polymorphism in Kaspar et al. 2017 |
| HSV-2 UL23 G150D | 0.013 | A | ACV 0.7× (PRA); ACV 0.6× (dye uptake); PCV 2× (dye uptake); PCV 0.3× (PRA) | Brunnemann et al. 2018 | polymorphism in Bohn-Wippert et al. 2015 |
| HSV-2 UL30 T1200A | 0.012 | C | ACV 1× (PRA) | Glasgow et al. 2023 | — |

Two of the seven carry a resistant call in a primary paper, and the
reclassification rule does not resolve the conflict, because it reads numeric
fold changes and is blind to qualitative calls. For HSV-1 UL30 D672N one study
reports the carrying isolate as resistant to aciclovir, foscarnet, brivudine
and penciclovir, while the study contributing the numeric values measures
0.5-fold for aciclovir, 1.3-fold for foscarnet and 0.3-fold for ganciclovir,
and a third (Burrel et al. 2010) lists D672N among natural polymorphisms in
isolates it phenotyped as aciclovir- and foscarnet-sensitive by plaque
reduction. For HSV-1 UL23 V348I an aciclovir screening assay returns a
resistant call against numeric values of 0.3-fold and 0.8-fold, and the same
study that calls D672N resistant records V348I as a polymorphism (Sauerbrei et
al. 2010). In both cases the resistant call is a property of a clinical isolate
carrying other substitutions as well, which is the attribution problem that
defines tier C, whereas the numeric values are the per-substitution
measurements. That reading is consistent but it is an argument rather than a
measurement, so for these two the reclassification is a proposal for
re-examination rather than a settled call.

The 41 common substitutions with no numeric fold change on record:

| Substitution | Freq | Primary sources | Qualitative record |
| --- | --- | --- | --- |
| HSV-2 UL23 N78D | 0.484 | Pardeiro et al. 2004; Chibo et al. 2004 | polymorphism |
| HSV-1 UL30 P1124H | 0.438 | Chibo et al. 2004; Sauerbrei et al. 2010; Glasgow et al. 2023 | polymorphism |
| HSV-1 UL23 C6G | 0.314 | Chibo et al. 2004; Morfin et al. 2000 | polymorphism |
| HSV-2 UL30 E139K | 0.306 | Chibo et al. 2004 | polymorphism |
| HSV-1 UL23 L42P | 0.243 | Kudo et al. 1998; Chibo et al. 2004; Sauerbrei et al. 2010 | polymorphism |
| HSV-2 UL23 L140F | 0.214 | Pardeiro et al. 2004; Chibo et al. 2004 | polymorphism |
| HSV-2 UL30 E678G | 0.200 | Burrel et al. 2010 | polymorphism |
| HSV-1 UL23 G240E | 0.192 | Kudo et al. 1998; Chibo et al. 2004; van et al. 2013; Morfin et al. 2000 | polymorphism |
| HSV-1 UL23 G251C | 0.184 | Chibo et al. 2004; Sauerbrei et al. 2010; Morfin et al. 2000 | polymorphism |
| HSV-1 UL23 P268T | 0.167 | Kudo et al. 1998; Chibo et al. 2004; Sauerbrei et al. 2010; Morfin et al. 2000 | polymorphism |
| HSV-1 UL23 V267L | 0.134 | Kudo et al. 1998; Chibo et al. 2004; Sauerbrei et al. 2010; Morfin et al. 2000 | polymorphism |
| HSV-1 UL23 D286E | 0.121 | Kudo et al. 1998; Chibo et al. 2004; Sauerbrei et al. 2010; Morfin et al. 2000 | polymorphism |
| HSV-2 UL30 T801P | 0.103 | Chibo et al. 2004 | polymorphism |
| HSV-1 UL30 A1203T | 0.097 | Chibo et al. 2004; Sauerbrei et al. 2010; Glasgow et al. 2023 | polymorphism |
| HSV-2 UL23 A27T | 0.081 | Pardeiro et al. 2004 | polymorphism |
| HSV-2 UL23 S29A | 0.081 | Pardeiro et al. 2004 | polymorphism |
| HSV-1 UL23 N376H | 0.079 | Chibo et al. 2004; Sauerbrei et al. 2010; Morfin et al. 2000; Duan et al. 2009 | polymorphism |
| HSV-1 UL30 P1199Q | 0.073 | Burrel et al. 2010 | polymorphism |
| HSV-1 UL23 A192V | 0.071 | Chibo et al. 2004; Morfin et al. 2000 | polymorphism |
| HSV-1 UL23 R281Q | 0.063 | Kudo et al. 1998 | polymorphism |
| HSV-1 UL30 N425T | 0.060 | Burrel et al. 2010 | polymorphism |
| HSV-1 UL30 A646T | 0.050 | Stránská et al. 2004 | polymorphism |
| HSV-2 UL30 P37L | 0.047 | Burrel et al. 2010 | polymorphism |
| HSV-1 UL30 S1123L | 0.047 | Burrel et al. 2010 | polymorphism |
| HSV-2 UL30 D676G | 0.040 | Burrel et al. 2010 | polymorphism |
| HSV-1 UL30 A562T | 0.030 | Bohn et al. 2011 | polymorphism |
| HSV-1 UL30 A1204T | 0.030 | Burrel et al. 2010 | polymorphism |
| HSV-1 UL30 S1113C | 0.027 | Burrel et al. 2010 | polymorphism |
| HSV-1 UL30 A1099T | 0.027 | Burrel et al. 2010 | polymorphism |
| HSV-2 UL23 A215T | 0.025 | Chibo et al. 2004 | polymorphism |
| HSV-2 UL23 R220K | 0.025 | Chibo et al. 2004 | polymorphism |
| HSV-1 UL30 E1104D | 0.020 | Burrel et al. 2010 | polymorphism |
| HSV-2 UL23 R26H | 0.019 | Chibo et al. 2004 | polymorphism |
| HSV-1 UL30 E70D | 0.017 | Burrel et al. 2010 | polymorphism |
| HSV-2 UL30 G324E | 0.016 | Burrel et al. 2010 | polymorphism |
| HSV-1 UL30 R674H | 0.013 | Schmidt et al. 2015 | polymorphism |
| HSV-1 UL30 P875S | 0.013 | Burrel et al. 2010 | polymorphism |
| HSV-1 UL23 N376P | 0.013 | Kudo et al. 1998; Burrel et al. 2010 | polymorphism |
| HSV-2 UL30 G12R | 0.012 | Burrel et al. 2012 | polymorphism |
| HSV-2 UL30 D708N | 0.012 | Burrel et al. 2012 | polymorphism |
| HSV-2 UL30 T903M | 0.012 | Burrel et al. 2010 | polymorphism |

None of the 41 has a numeric fold change; each has instead one or more
qualitative calls, and in all 41 every call is a polymorphism call. Two
studies account for most of the records, one supplying records for 18 of the 41
and the other for 15. The second of those reports its substitutions in a table
of natural polymorphisms identified among 94 clinical isolates phenotyped by
plaque reduction with aciclovir and foscarnet cut-offs of 7 and 330 µM
respectively. The qualitative record is therefore not empty, and for most of
these 41 it points the same way the frequency does. What is missing is a
number. An earlier version named two exceptions, HSV-2 UL30 E678G and HSV-1
UL23 A192V. Both of their resistant calls come from records the catalogue has
withdrawn; against active records all 41 carry only polymorphism calls.

**Where the tier and the phenotype value come from.** The tier retained for a
mutation is the strongest across its records, while the fold change of Eq. 1 is
the maximum across all records irrespective of tier, so the two need not come
from the same record. Among these seven it happens twice: HSV-1 UL23 E43A and
I326V are retained at tier B on a laboratory-selected record reporting only a
qualitative call, while the 1.3-fold value attached to each comes from a
clinical-isolate record. Equation 1 also ranges over numeric values only, so
qualitative calls never enter it; across these 48 entries there are 131
polymorphism calls and 7 resistant calls.

**How far the primary sources were checked.** Every contributing catalogue
record for these 48 entries was resolved to the paper it is attributed to,
giving 20 distinct primary studies covering all 48 with none unattributed, and
all 20 were confirmed against Crossref and PubMed. That is bibliographic
verification and not the same as reading the measurement out of the paper: only
3 of the 20 have free full text. Where full text was available the values were
checked against it — for HSV-1 UL30 P920S the originating study reports
aciclovir, cidofovir and foscarnet ratios of 1.05, 0.65 and 0.73 against its
wild-type recombinant by plaque reduction, matching the catalogue exactly, and
states "the absence of a phenotype of resistance to all tested drugs" for that
mutant. For the other 17 the recorded value stands unread. The per-record trace
is released as `data/release/primary_reference_table.tsv`.

### 3.1 The three apparent circulating resistance alleles

| Variant | Freq | Carriers | Studies | `max_study_share` | `loso_min` | FC | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| UL23 R222C | 0.046 | 11 | 3 | 0.73 | 0.0134 | 98× | Ascertainment artefact |
| UL23 R176Q | 0.017 | 4 | 1 | 1.00 | 0.0 | 200× | Ascertainment artefact |
| UL23 R41H | 0.050 | 12 | 5 | 0.33 | 0.0381 | 2.3× | Multi-study frequency; phenotype does not hold up |

R222C is the entry that would have mattered most: 98-fold resistance at
an apparent 7.5% frequency would have been a surveillance finding. It is not.
The 98-fold itself is the aciclovir value from a laboratory-selected strain
(Schalkwijk et al. 2024); the catalogue's clinical-isolate records for the same
substitution give 7.1-fold and 9.8-fold (Gaudreau et al. 1998) and 25-fold
(Bestman-Smith et al. 2001), with a further record reporting a qualitative
resistant call (Schubert et al. 2014). The substitution is genuinely
resistance-associated. What fails is the frequency.
Patient-level collapse reduced it from 19 carriers to 11 and 7.5% to 4.6%, and 8
of the 11 remaining carriers come from one submission; dropping that submission
takes the frequency to 1.3%.

The obvious challenge to that verdict is that de-duplication discarded real
carriers, so every record in the frozen query carrying R222C was re-examined:
38 in total, of which 11 are counted. Of the other 27, ten are serial isolates
from four patients already represented — five of them from one patient, with
strain names of the form `10-6-1`, `10-7-1`, `10-11-3` — and seventeen are
sequence-identical across all four target genes to a record already kept.
**None is an independent carrier.** Counting all 38 would still leave 24 of
them, 63%, from the single dominant submission.

R41H is the interesting case, because it is **not** an artefact — 12 carriers
across five submissions, robust to study dropout. What disqualifies it is the
phenotype, and the catalogue's own records say so once they are read drug by
drug. Three independent studies contribute. Chibo et al. (2004) record it as a
polymorphism for both aciclovir and foscarnet. Brunnemann et al. (2016), in a
recombinant BAC background, give aciclovir 1.0-fold, penciclovir 1.1-fold and
brivudine 1.0-fold. Inagaki et al. (2018), also in a recombinant background,
give aciclovir 0.8-fold.

**The 2.3-fold that put R41H in this table is the foscarnet value from
Brunnemann et al. (2016).** Foscarnet is a pyrophosphate analogue that inhibits
the viral DNA polymerase directly and requires no activation by thymidine
kinase, so a UL23 substitution has no mechanism by which to shift it; a
2.3-fold reading on an assay whose other three drugs sit at 1.0-fold is better
read as the assay's own dispersion. For aciclovir — the drug UL23 does
activate — the three studies agree on 0.8 to 1.0-fold.

This is the cost of the maximum-over-drugs rule declared in §2.3, and R41H is
the case where it bites. The rule is kept because Aim 1's question is whether
any common allele could be resistant on any reading of the catalogue, and
loosening it would manufacture the reassuring answer. The verdict stands, with
a firmer basis than "marginal": R41H is a common natural polymorphism of HSV-1
UL23 with no demonstrated resistance phenotype against the drug its gene acts
on. Frequency and phenotype each need their own scrutiny, and
`study_dominated = 0` alone would have retained it.

**60 of the 128 observed variants are study-dominated.** Any use of these
frequencies that ignores that column will overstate about half of them. The 11
majority alleles, by contrast — the 10 flagged `reference_artifact` and HSV-2
UL23 G39E — all carry `study_dominated = 0`, at study shares from 0.13 to 0.47.
They are real. The upper end of that range sits with the three HSV-2 UL30
entries and G39E, where HSV-2's narrower submission base concentrates carriers
without any one submission being able to halve the frequency.

### 3.2 Frequency and measured resistance are close to disjoint

Plotting the two together bounds the surveillance question directly (Figure 1B).
Of the 241 catalogued substitutions carrying a numeric phenotype, 30 are
observed in circulating virus and 211 are not, and the two groups differ in
measured resistance: median fold change 1.5× for the observed and 5.0× for the
unobserved.

The informative part of the plot is empty. Taking 5% as the cut — half the
band boundary used in the table above, so that the claim is made over a wider
set of substitutions rather than a narrower one — the strongest phenotype
above it is **2.4×**. Two substitutions clear the declared 2-fold threshold at
that frequency, both marginally (HSV-1 UL23 R41H at 2.3× and HSV-2 UL23 G39E
at 2.4×, the latter a majority allele at 79%), and **none reaches 5×**. Both
dissolve on inspection in the same way: §3.1 shows R41H's 2.3× to be a
foscarnet reading on a thymidine-kinase substitution, and G39E's 2.4× is a
penciclovir dye-uptake value from Brunnemann et al. (2018), whose own
plaque-reduction assay on the same recombinant gives 0.5× for penciclovir and
0.7× for aciclovir, while Burrel et al. (2012) report 1.2× by functional
kinetics. Neither of the two substitutions that clear the threshold does so on
the drug its gene activates.

The nearest approach to a counterexample is UL23 R222C, at 98-fold and 4.6%,
just below the cut — and §3.1 is the reason it does not qualify on frequency
either: 8 of its 11 carriers come from one submission, and dropping that
submission takes it to 1.3%. Subject to that, there is no substitution in
these retained accessions that is both common (>5%) and strongly resistant
by measurement. The absence is the reassuring reading of Aim 1, and it is only
visible once the denominator exists.

## 4. Aims 2 and 3

### 4.1 Thymidine kinase is under weaker constraint than polymerase

All five virus–gene combinations whose estimate passes the reliability rule of
§2.6:

| Gene | pN/pS | 95% CI | Sd |
| --- | --- | --- | --- |
| HSV-1 UL23 | **0.371** | 0.338–0.407 | 620 |
| HSV-1 UL30 | **0.173** | 0.161–0.185 | 1536 |
| HSV-1 UL5 | 0.181 | 0.159–0.205 | 955 |
| HSV-1 UL52 | 0.140 | 0.128–0.154 | 2014 |
| HSV-2 UL30 | 0.491 | 0.409–0.612 | 275 |

Difference UL23 − UL30: **+0.1980 [+0.1664, +0.2361]**, with UL23 higher in
**100%** of 1,000 bootstrap resamples. The intervals do not approach each other
(Figure 2).

This is the expected direction — thymidine kinase is dispensable for replication
in culture while polymerase is not — and it supplies a population-genetic
reason why TK accumulates substitutions that then appear in resistance
catalogues. The contrast is also insensitive to the two choices of sequence set
that move individual allele frequencies most. Collapsing serial isolates to one
per patient, which moves R222C's frequency by 40%, moves this contrast by
0.004. Restricting extraction to the 451 accessions whose GenBank records carry
an explicit `gene` qualifier, discarding a quarter of the sequence and the
HSV-2 records disproportionately, moves it by 0.0025. Both lie well inside the
interval of ±0.03. Gene-wide rates are insensitive to sampling in a way
single-variant frequencies are not, which is the general reason to prefer them
for a selection contrast.

The HSV-2 contrast is withheld: UL23 has only 32 synonymous **differences**
across 303 synonymous sites, and a pN/pS point estimate of 2.46 with an interval
spanning 1.74–3.67. That is an artefact of a near-empty denominator rather than
evidence of diversifying selection. HSV-2 UL5 and UL52 clear the $S_d$ minimum
but fail the concentration criterion of §2.6, so those three HSV-2 rows in
Figure 2 are flagged and none of them carries a claim. The Aim 2 contrast is
therefore an HSV-1 result and is not claimed for HSV-2.

HSV-2 UL30 is the one HSV-2 estimate that passes both criteria, and it is
reported above rather than withheld. At 0.491 it is 2.8× the HSV-1 UL30
estimate of 0.173, with non-overlapping intervals. This was not a pre-declared
comparison and no mechanism is proposed for it here; it is recorded because the
estimate is reliable by the stated rule and omitting it would misrepresent what
the selection analysis returned. Taken with the failure of three of the four
HSV-2 genes, it suggests the HSV-2 alignments carry a different and more
concentrated variation structure than the HSV-1 ones, which is a question about
the HSV-2 submission base rather than about polymerase constraint. It should not
be read as a cross-type claim about purifying selection.

### 4.2 Catalogued helicase–primase carriage is absent in HSV-1 and 0.8% in HSV-2 UL5

| Gene | Sequences | Catalogued substitutions | Carrying one |
| --- | --- | --- | --- |
| HSV-1 UL5 | 251 | 13 | **0** |
| HSV-1 UL52 | 299 | 7 | **0** |
| HSV-2 UL5 | 247 | 5 | 2 (0.8%) |
| HSV-2 UL52 | 225 | **0** | **0**, vacuously |

Pritelivir and amenamevir are new enough that this is a genuine pre-therapeutic
baseline: these retained accessions carry essentially no
pre-existing helicase–primase resistance. Any future rise is
measurable against this.

The HSV-2 UL52 zero carries no information: the catalogue holds no HSV-2 UL52
substitution to look for, so that row records an empty query rather than a
measured absence.

One caveat against over-reading the rest: the catalogue lists only 8 HSV-1 UL5
and 6 UL52 positions, so the test has little to find. A permutation test of whether
catalogued positions are more conserved than random ones is non-significant for
HSV-1 UL5 (p = 0.54) and UL52 (p = 0.37). For HSV-2 UL5 catalogued positions
come out 2.2× *more* variable than gene-wide — the opposite of constraint — but
at p = 0.052 that is not significant either, and it rests on four positions. A
test with four informative positions moves across a conventional threshold on
the addition or removal of a few dozen sequences, so the ratio is reported and
not interpreted.

## 5. Aim 4 — models, and what beating a frequency baseline is worth

### 5.1 Average precision has to be read against its floor

Average precision was pre-declared as the primary metric on the grounds that
"positives are rare relative to the candidate pool", which would make AUROC
dominated by easy negatives. **On the phenotyped set positives are the
majority**: prevalence 0.731 on Tier A. The imbalance runs the other way, so AP
is inflated by a high positive rate rather than deflated by a rare one.

The metric was kept, because changing the primary metric after seeing which one
flatters the result is what pre-declaration exists to prevent. The consequence
is that **AP must be read against its floor**, and the lift is the number that
means anything.

### 5.2 Results, primary Tier A, position-blocks CV

No-skill floor (prevalence): **0.731**.

| Feature set | AP | Lift | P@95% recall | MCC @2× |
| --- | --- | --- | --- | --- |
| **Structure only (forest)** | **0.916** [0.855, 0.963] | **+0.185** | 0.790 | 0.15 |
| Structure only (ridge) | 0.905 [0.836, 0.957] | +0.174 | 0.798 | 0.15 |
| ESM-2 only (ridge) | 0.848 | +0.116 | 0.728 | degenerate |
| BLOSUM62 only (forest) | 0.798 | +0.067 | 0.722 | −0.10 |
| Amino-acid properties only (ridge) | 0.751 | +0.020 | 0.735 | 0.02 |
| **Frequency only (ridge)** | **0.748** | **+0.017** | 0.762 | −0.08 |
| Conservation only (ridge) | 0.729 | −0.002 | 0.743 | 0.07 |
| BLOSUM62 only (ridge) | 0.717 | −0.014 | 0.735 | degenerate |

**Frequency and conservation both sit at their own no-skill floor**, lifting it
by +0.017 and −0.002 against the 0.010 by which a label-independent ranking is
expected to exceed prevalence at this sample size. "The models beat the
frequency baseline" is true and nearly vacuous: the baseline has almost no
skill to beat. The reason is structural — only **14 of 119**
phenotyped Tier A variants are observed in circulating virus at all, so the
frequency features are near-constant on this set.

Under multiplicity correction across the 21 comparisons — every model except
the frequency baseline itself, which is the thing being compared against —
**five models beat frequency on average precision** (Holm-adjusted p < 0.05): the two
structure-only variants, the full model with ESM-2 added under each estimator, and the full model without ESM-2 under a forest. Eight clear
p < 0.05 uncorrected, so the correction is what separates a reportable result
from a grid of near-misses. The protocol anticipated this in terms: "an uncorrected
pairwise win on one split is not evidence of superiority."

### 5.3 Where the structural signal actually lives

Figure 3A gives the same breakdown against each gene's prevalence floor.

| Gene | n | Prevalence | Structure AP | Frequency AP |
| --- | --- | --- | --- | --- |
| HSV-1 UL23 | 31 | 0.84 | **0.988** | 0.790 |
| HSV-2 UL23 | 12 | 0.67 | **1.000** | 0.681 |
| HSV-1 UL30 | 45 | 0.62 | 0.823 | 0.672 |
| HSV-1 UL5 | 7 | 0.57 | **0.583** | 0.571 |
| HSV-1 UL52 | 6 | 0.50 | **0.444** | 0.500 |
| HSV-2 UL30 | 18 | 1.00 | 1.000, uninformative | 1.000, uninformative |

The six rows sum to the 119 primary variants. HSV-2 UL30 contributes 18, all
of them resistant, so its prevalence is 1.00. Average precision is not
undefined there — with no negatives, every threshold has precision 1, so it is
exactly 1.000 — but it measures nothing, because any ranking at all scores
1.000. It is shown rather than dropped because omitting it would leave the
breakdown summing to 101 against a 119 used everywhere else.

**The model works where the active site is resolved and fails where it is not —
but the two failing genes fail for different reasons, and only one of them
fails for that reason.** Thymidine kinase, with a well-resolved nucleoside
pocket, is where the ranking is strongest — 0.988 on 31 labels and 1.000 on 12,
which at those sample sizes is a strong result rather than a solved gene.
Polymerase is intermediate. Helicase and primase both show no skill, and primase
scores *below* its prevalence floor and below frequency.

The distinction matters because `site_resolved` separates them. All 6 HSV-1
UL52 labels carry `site_resolved = 0`, so for primase the ligand-distance
feature genuinely has nothing to measure, and its AP of 0.444 against a 0.50
floor is what that produces. **All 7 HSV-1 UL5 labels carry
`site_resolved = 1`.** Helicase has a resolved site, and its AP of 0.583
against a 0.57 floor therefore cannot be attributed to an unresolved active
site. With 7 labels in one group the interval on that figure spans most of the
available range, and the honest reading is that UL5 is uninformative rather
than that the feature failed there. The unresolved-site explanation is
established for UL52 alone.

By drug mechanism class the same pattern appears: nucleoside analogues AP 0.916,
pyrophosphate analogue 0.875, nucleotide analogue 0.927, but
**helicase–primase inhibitors 0.592 against a 0.57 floor**.

This is mechanistically coherent rather than a curiosity: the feature is
distance to a bound ligand, and where no ligand binds the chain's own site the
distance it returns is to one elsewhere in the structure, carrying no
information about the site in question. It bounds the claim tightly, and it means the headline AP of
0.916 should never be quoted as a property of HSV resistance prediction in
general. The bound is set by UL52, where the site is demonstrably unresolved;
for UL5 the claim is weaker, because the site is resolved and the group holds
seven labels, so that row constrains nothing either way.

### 5.4 Good ranking, unusable decisions

At the pre-declared 2-fold operating point the best model's Matthews correlation
is **0.15**, the highest across all models is 0.31, and **8 of 22 models predict
a single class for every variant** — their MCC is undefined, not missing.
Calibration is not the problem: the five models that survive correction have
slopes of 0.73, 0.77, 0.95, 0.96 and 1.20, all within reach of one.

The feature sets that fail do so in two different ways, which the slope alone
does not separate. §2.8 regresses observed fold change *on* predicted score, so
a near-constant prediction would give a *large* slope, not a small one.
Conservation is the near-constant one: slope 0.17, predictions with a standard
deviation of 0.15 against 0.76 in the observed values. Frequency's slope is
0.06 but its predictions are the *most* dispersed of any model here, with a
standard deviation of 0.82 and a range from −8.0 to +1.0 over 17 distinct
values, against observed values that never fall below −0.05. It is not
predicting nothing; it is swinging wildly on three collinear features that
carry one bit.

A model can rank variants well and still make no usable decision at the
threshold anyone would deploy. The protocol's insistence on reporting precision
at 95% recall and MCC *alongside* a ranking metric is what exposed this; had we
reported AUROC alone, as is common in this literature, it would have been
invisible.

### 5.5 External validation: cross-virus transfer

Training on HSV-2 (30 labels) and testing on HSV-1 (89) is the honest direction,
because HSV-2 structural features are inherited from HSV-1 geometry by
alignment — so the HSV-1 → HSV-2 direction tests a model against features
derived from its own training virus.

| Direction | Train n | Test n | Floor | Structure AP (ridge) | Structure AP (forest) | Full model AP (ridge) | Full model AP (forest) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| **HSV-2 → HSV-1** | 30 | 89 | 0.685 | **0.902** (+0.216) | 0.825 (+0.139) | 0.632 (−0.053) | 0.874 (+0.189) |
| HSV-1 → HSV-2 | 89 | 30 | 0.867 | 0.996 (+0.129) | 1.000 (+0.133) | 0.916 (+0.049) | 0.982 (+0.115) |

The honest direction holds up: trained on 30 labels from the other virus,
structure alone transfers at a lift of +0.216, larger than the +0.185 it
achieves in cross-validation on the full set. The full model transfers only as
a forest: with ridge it collapses to 0.632, below the floor of 0.685, which is
what overfitting 30 training rows across five feature groups looks like, while
the forest recovers to 0.874 (+0.189). Three of the eight entries are
non-degenerate at the 2-fold threshold — structure-only ridge in the honest
direction and the ridge full model in both.

Both estimators are reported for both models in each direction. An earlier
version of this table gave ridge for one direction and forest for the other, which is the
higher of the two in each row: the estimators disagree by more than the
difference between the directions, so choosing per row that way overstated the
result.

### 5.6 External validation: the temporal hold-out

The protocol's strongest declared test: train on mutations characterised in or
before a cut-off year, test on those characterised after. It is a retrospective
split with contemporary features and not prospective validation: only the
assignment of a variant to one side uses the cut-off, while every feature and
every label is of today. The five splits are also nested rather than
independent, each training set containing the one before it.

A mutation's year is the earliest among its references. All 89 distinct study
DOIs in the active catalogue resolved to a publication year through Crossref,
spanning 1987–2025 across 10 publishers, so **every one of the 235 labelled
variants carries a year** and the split cannot be confounded with journal. The
235 themselves draw on 67 of those DOIs across 9 publishers, and the 119
primary variants on 52. The secondary set of 235 is all
tiers together and contains the 119 Tier A primary set, rather than standing
beside it.

The cut-off was not pre-declared. Rather than choose one, all five are reported;
2012 is nominated primary because it splits the primary set most evenly, a
criterion independent of the outcome.

Average-precision **lift over the test-set prevalence floor**, primary Tier A
(Figure 3B):

| Cut-off | Train → test | Structure | Frequency | Conservation | ESM-2 | Full |
| --- | --- | --- | --- | --- | --- | --- |
| 2005 | 41 → 78 | **+0.191** | −0.006 | +0.064 | +0.118 | +0.149 |
| 2008 | 47 → 72 | **+0.214** | +0.042 | +0.080 | +0.052 | +0.162 |
| 2010 | 52 → 67 | **+0.217** | +0.042 | +0.057 | −0.011 | +0.123 |
| **2012** | **59 → 60** | **+0.230** | +0.053 | +0.057 | +0.050 | +0.090 |
| 2015 | 70 → 49 | **+0.171** | +0.021 | +0.169 | +0.101 | +0.075 |

Secondary set, 235 variants: structure lift **+0.253 to +0.349**, frequency
**+0.036 to +0.049**.

**Structure-only is the best feature group at every cut-off on both sets**, with
a lift that never falls below +0.171 on the primary set and +0.253 on the
secondary. The ceiling on the alternatives is a primary-set statement: there
none reaches +0.169, whereas on the secondary set the best alternative reaches
+0.230. Nothing else is stable: on the primary set conservation ranges from
+0.057 to +0.169 across the five splits, ESM-2 from −0.011 to +0.118, and the
full model from +0.075 to +0.162 — all positive on balance, none holding a
consistent rank against each other. Frequency stays within 0.06 of its floor
throughout, dipping marginally below it only at 2005.

Subject to the qualifications above — no tuning against any split, and a
margin that conservation essentially closes at 2015 — structure-only ranks
first at all five cut-offs. Those are five nested retrospective splits of
one dataset rather than five independent tests.

**One confound the split exposes, which is a finding about the literature
rather than about the models.** Resistance prevalence falls sharply from train
to test at every cut-off: 0.86 → 0.60 on the primary set at 2012, and 0.83 →
0.52 on the secondary. Early resistance work characterised almost exclusively
resistant variants; later work reports many more negatives. So the test sets are
systematically harder than the training sets, which makes a stable positive lift
more impressive than it would otherwise be — and it means a model trained on
pre-2012 literature is calibrated to a base rate that no longer holds.

## 6. The circularity audit

Reported here rather than in a supplement, because it is the project's main
methodological contribution.

### 6.1 Leave-one-gene-out has a negative null

Permuting the target **within** cross-validation groups — preserving each gene's
mean label, destroying only the feature–label link (§2.8) — gives a null
centred at a Spearman $\rho$ of **−0.16 to −0.29** across the eight models run
under that scheme, not zero. Sixteen model–scheme pairs were permuted in all,
and every null below is the fixed-$\alpha$ ridge or 100-tree forest the
permutation arm fits, scored as a Spearman rank correlation between predicted
score and observed $\log_{10}$ fold change. Under tuned cross-validation the
conservation forest ranks the target positively (+0.249 under leave-one-gene-out,
+0.105 under position blocks), so what follows is a statement about the ridge
fits.

The mechanism: the model predicts approximately the training mean for a
held-out gene, and removing a gene shifts that mean *away* from the gene's own
mean. Where genes differ in average resistance, and they do, the scheme
manufactures anti-correlation from noise.

Scored against zero, frequency-only (−0.151) and conservation-only
(−0.228) look "worse than chance". They are on the noise floor. BLOSUM-only
(−0.254) is there arithmetically too, but it is a tuned figure with no
permutation null of its own, so that reading is an inference from the other
ridge models rather than a measured result.

Position-blocks is the better-behaved scheme and carries the headline results,
but only for the feature groups that have signal: its null sits between −0.014
and +0.079 for structure, ESM-2 and the full model. For frequency (−0.167) and
conservation (−0.115) the null is substantially negative under *both* schemes,
so no scheme here licenses scoring those two against zero. **Any grouped-CV
figure quoted against a zero null inverts the conclusion for the weaker feature
sets**, and the weaker feature sets are exactly the ones a reader would want to
compare against.

### 6.2 The matched-negative gap is small, and not positive

Resistance mutations are catalogued at conserved, buried, active-site
positions — and so is every other functionally important residue. A model that
has only learned "this position is conserved" would look predictive.

The protocol asks for identical models evaluated against random and against
conservation-matched negatives, with the difference reported as a headline
number. Each conservation-matched draw is paired here with a random draw of
**identical class counts**, so the only thing differing between arms is whether
the conservation distributions were equalised.

| Scheme | Model | Random AP | Matched AP | **Gap** |
| --- | --- | --- | --- | --- |
| Position blocks | Structure | 0.755 | 0.753 | **+0.002** |
| Position blocks | Structure (forest) | 0.756 | 0.768 | **−0.013** |
| Position blocks | Full | 0.693 | 0.706 | −0.013 |
| Position blocks | Full (forest) | 0.739 | 0.754 | −0.015 |
| Leave-one-gene-out | Structure | 0.730 | 0.728 | +0.002 |
| Leave-one-gene-out | Structure (forest) | 0.754 | 0.755 | −0.001 |
| Leave-one-gene-out | Full | 0.621 | 0.624 | −0.003 |
| Leave-one-gene-out | Full (forest) | 0.693 | 0.693 | +0.000 |

**The gap is small across all eight combinations**, spanning −0.0152 to
+0.0023, and five of the eight are negative — the direction opposite to a
conservation proxy. The structural signal is not a conservation proxy; what
these eight numbers exclude is a gap of the size that would make it one, not a
gap of literally zero.

The size matching is what makes that statement possible. Conservation matching
necessarily discards rows — 64 of the 119 survive it here — so a matched arm
compared against the full set differs in sample size as well as in conservation,
and average precision is sensitive enough to n at this scale that such a
comparison returns a gap of ambiguous origin. Pairing each matched draw with a
random draw of identical size and class balance removes that confound, and only
then does a gap this small mean that conservation was not carrying the
signal.

### 6.3 ESM-2 does not survive residualisation

| Scheme | ESM-2 alone | Residualised against conservation + structure |
| --- | --- | --- |
| Position blocks | ρ +0.305 | **ρ −0.011** |
| Leave-one-gene-out | ρ +0.138 | **ρ −0.113** |

Conservation and structure linearly explain only 34% of the ESM-2 masked-marginal
score, so on a variance accounting two thirds of ESM-2 is something else. **That
two thirds carries no predictive signal.** Removing the explainable 34% does not
merely weaken ESM-2's ranking of fold change, it eliminates it: the residual
correlates with the target at −0.011 and −0.113, either side of zero, under the
two schemes.

ESM-2 is therefore a legitimate *proxy* — it reaches AP 0.848 and clears its
permutation null at the floor — but it is not an independent line of evidence,
and the claim that a protein language model has learned something about
resistance beyond conservation and structural context is not supported here.

### 6.4 The feature correlation matrix explains the rest

Published in full in `data/processed/feature_correlation_matrix.tsv`. Six of
the 119 variants have no resolved structure, so each pair is measured on the
rows carrying both features: 119 for every pair without a structural feature,
113 for the two with one. Every pair at |ρ| ≥ 0.5:

| | | ρ | n |
| --- | --- | --- | --- |
| `freq_count` | `freq_frequency` | +1.000 | 119 |
| `freq_count` | `freq_observed` | +0.998 | 119 |
| `freq_frequency` | `freq_observed` | +0.997 | 119 |
| `esm_masked_marginal` | `esm_ref_logprob` | −0.889 | 119 |
| **`cons_site_variability`** | **`freq_frequency`** | **+0.888** | 119 |
| `cons_site_variability` | `freq_count` | +0.888 | 119 |
| `cons_site_variability` | `freq_observed` | +0.886 | 119 |
| **`esm_ref_logprob`** | **`struct_dist_to_ligand`** | **−0.614** | 113 |
| `esm_masked_marginal` | `struct_dist_to_ligand` | +0.604 | 113 |

Three things follow. **One conservation feature and frequency are very nearly
the same thing** (ρ = +0.888) — which is why they fail together and in the same
direction, and why "add conservation to frequency" never helped. That is
`cons_site_variability`; `cons_site_coverage` is uncorrelated with frequency at
−0.030. **The only structural entries pair with ESM-2**, at −0.614 and +0.604,
which is §6.3's residualisation result arriving from the correlation side. And
**structure is uncorrelated with conservation and frequency** — no structural
feature reaches |ρ| = 0.28 against either conservation feature or 0.16 against
any frequency feature — which is precisely why it is the only group that works
and why §6.2 comes out negligible.

The three frequency features being mutually collinear at ≈1.0 also confirms
Aim 1's finding that the frequency signal is **one bit**: across all 241
variants with a numeric phenotype, continuous frequency gives ρ = −0.248 and
the binary observed/not-observed flag gives ρ = −0.243, both p = 0.0001.
Knowing how common an allele is adds nothing over knowing whether it has ever
been seen. Median fold change is 1.5× for observed variants and 5.0× for
unobserved.

### 6.5 Leakage

No evidence. Leakage would push a permutation null **above** zero; the maximum
null mean observed is +0.079 (position blocks) and −0.159 (leave-one-gene-out).

## 7. Discussion

The useful result of this project is not a model. It is a table.

Aim 1's reclassification table changes what is known about 644 catalogued
mutations by supplying the one thing the catalogue structurally cannot contain:
how often each substitution occurs across unselected public genome submissions.
That is not the same as a treatment-naive baseline, and §8 states why no such
baseline can be built from this metadata. Eleven entries turn out to describe
the reference sequence rather than the virus. Seven should be reclassified.
Forty-one are common enough that a laboratory will meet them and has nothing to
go on.

Aim 4 is worth reporting mainly for what it rules out. Population frequency does
not predict phenotype — it sits at its own no-skill floor under position blocks
(+0.017) and below it under leave-one-gene-out (−0.016) — and that is not a
failure of Aim 1 but a statement about disjoint populations: 128 of 644
catalogued mutations are seen in circulating virus, but only 14 of 119
phenotyped ones. The two aims barely overlap, and conflating them is the easiest
mistake available with these results.

What does predict phenotype is structural context, and only where the structure
resolves a site. That is a narrower claim than "machine learning predicts HSV
resistance", and it comes with a built-in test for where it applies: if no
ligand binds the chain's own active site, the distance the feature returns is to
one elsewhere in the structure and the model should not be used. Primase is exactly that case, and helicase and primase are
together the genes where new drugs are arriving — so the feature that carries
the result is the one least able to speak to the targets that matter next.

Four methodological results here generalise beyond HSV, and may outlast the
biological ones. A grouped cross-validation scheme can manufacture negative
correlation from noise, so that a figure scored against a zero null inverts the
conclusion for any feature set without signal (§6.1). A conservation-matched
negative control is uninterpretable unless its random arm is matched on sample
size as well as on class balance (§6.2). A protein language model can clear
every significance test applied to it and still contribute nothing once
conservation and structural context are removed (§6.3). And a model can reach
an average precision of 0.916 while making no usable decision at the threshold
it was declared against (§5.4). Each was visible only because the metric
hierarchy, the operating point and the controls were fixed before any result was
seen, and each would have been invisible under the AUROC-only reporting common
in this literature.

## 8. Limitations

**Only 14 of 119 primary phenotyped variants are observed in circulating
virus.** The frequency baseline is weak for structural reasons, not because
frequency is a poor idea, and Aim 4's comparison is correspondingly weak.

**119 labels across six virus–gene combinations, two with fewer than ten.** Any
cross-gene generalisation claim rests on six groups.

**Tier A labels pool across laboratories, assays and cell lines.**
`max_fold_change` is a maximum over drugs and studies, so it is an upper bound.
Between-study assay variation is unmodelled; a per-study random effect is the
honest treatment and is not implemented.

**UL52 has no resolved active site** and its distance feature is not comparable
to the other genes'. The breakdown in §5.3 shows the consequence directly. UL5
does have a resolved site, so its equally poor average precision is not
explained by the site flag and is most likely a seven-label group reporting
noise; the unresolved-site bound rests on UL52 alone.

**Six of the 119 primary labels carry no resolved-site flag at all** — two each
in HSV-1 UL23, HSV-1 UL30 and HSV-2 UL23 — where the structural annotation
returned neither 0 nor 1. They are a twentieth of the primary set and are not
excluded from the structure-only models reported in §5.

**Treatment exposure cannot be stratified, and was pre-declared.** The protocol
asked for frequencies stratified by a treatment-naive proxy. **None of the
1,143 retrieved records carries antiviral treatment history**: GenBank source
features populate strain for 738 records and host for 978, and treatment for
none. The stratification is therefore not performed and is not claimed. These
frequencies describe unselected public submissions, not a treatment-naive
population. What partly substitutes is the Phase 0 decision to exclude targeted
single-gene amplicons from the denominator, since those submissions are the
ones enriched for treatment failure.

**The retained set is predominantly North American and of largely unrecorded
clinical origin.** The breakdown is in §2.2. Of the 599, 417 carry a country
and **350 of those 417 are from the United States**; no other country
contributes more than 12. Origin is missing for 152 of 309 HSV-1 accessions
against 30 of 290 HSV-2, so the two viruses are not characterised to the same
depth. Clinical source is populated for 56 records, 44 of them ocular. These
frequencies therefore carry no claim to describe HSV circulating outside North
America, and none at all about how frequency varies by anatomical site.
Study identifiers are resolved for 468 of the 599 and show marked concentration
— two HSV-2 studies contribute 199 of the 290 HSV-2 accessions — which is the
composition the per-submission diagnostics of §2.5 are there to expose variant
by variant. A frequency here is a frequency among retained public accessions
with coverage at that site, and nothing stronger.

**The geographic column was absent from the first release and is a corrected
artefact.** GenBank renamed the source qualifier `/country` to `/geo_loc_name`,
and every record in the frozen query uses the new spelling. The release export
read only the old name, so `accession_list.tsv` shipped an empty `country`
column for all 1,143 records while the interim metadata held 709 populated
values. The export now falls back to `geo_loc_name`; the column is repopulated
and nothing else in the release changed — `master_variant_table.tsv` and
`reclassification_table.tsv` regenerated byte-identical, and all seven
accession fates are unchanged. No analysis in this work read the `country`
column, which is why the defect survived to the release stage, and that is
itself the point: a field nothing consumes is a field nothing tests.

**HSV-2 structural features are inherited from HSV-1** by alignment. Reasonable
at the measured 74–91% identity between the HSV-1 and HSV-2 references, but an
assumption, and it makes the HSV-1 → HSV-2 transfer
direction weaker evidence than it appears.

**Pairwise rather than codon-aware multiple alignment**, for want of an MSA
tool. Indels are handled less well than they should be.

**Gate 2's 100% pass rate is narrower than it looks.** It verifies that the
catalogue is internally consistent with the reference sequence, not that the
catalogue is faithful to its sources. Two substitutions passed this gate while
being queried by an external review of this work as possibly misreported
relative to their primary sources; §3.1 resolves both against the catalogue's
own per-drug records, and the review was not itself a published audit.

**The temporal hold-out's cut-off year was not pre-declared.** All five
cut-offs are reported for that reason, and the nominated primary is chosen on
split balance rather than performance. Reference years come from Crossref and
are cached with their retrieval date; a study's year is the earliest among its
references.

**One pre-declared extension was not attempted, and the reason bounds what
this work can be used for.** The positive-unlabelled formulation would extend
scoring to variants of unknown significance — **717 variants observed in
circulating virus with no measured fold change**, 619 of them not catalogued at
all, against the 235 that carry a phenotype. That pool, not the labelled set,
is what a clinical laboratory actually encounters.

It is not attempted because three conditions are not met. The standard PU
assumption that positives are selected at random from all positives is
contradicted by this project's own central finding about ascertainment. The
class prior, on which PU performance almost entirely depends, cannot be
estimated stably from 87 positives. And the only feature group that works does
not cover the pool: 517 of the 717 lie in UL30 and UL52, and only 317 have a
ligand-resolved active site, so a score would be least trustworthy exactly
where it would be most used.

The 41 `unphenotyped_but_common` variants in the reclassification table are the
assumption-free substitute — a phenotyping-priority list derived from
observation rather than from a model. **No variant score in this work should be
used to interpret a patient isolate.**

**This is not a public pre-registration.** The analysis plan demonstrably
predates data acquisition by file timestamp, but it was not deposited with a
third party, and the evidence is under the authors' control.

## 9. Figures

Each figure is shown below at 300 dpi; the vector PDF beside it is the version
to use in print. Both are generated by the same script from the same committed
summaries, and every plotted value is in `figures/figure_data.json`.

![Catalogued substitution frequencies across 599 retained accessions, and measured fold change against population frequency, showing the common-and-resistant region to be empty](figures/figure1_catalogue_vs_population.png)

*[Figure 1 as vector PDF](figures/figure1_catalogue_vs_population.pdf)*

**Figure 1. The catalogue against the population it is applied to.**
(**A**) Frequency distribution of all 644 catalogued substitutions — 643 in
UL23, UL30, UL5 and UL52 and one in UL29 — across 599 retained accessions, binned as in
§3. 515 were sought and not found; 1 could not be assessed; 11 are the majority
allele, meaning the reference sequence carries the minority residue at that
position. (**B**) Maximum measured fold change against population frequency,
both on log axes, for the 241 substitutions carrying a numeric phenotype. The
211 with no frequency to plot — 210 sought and not found, and HSV-1 UL29 P597L,
which no retained sequence covers — are placed in the jittered strip at the left, outside
the frequency axis, because zero has no position on a log scale. The dashed
horizontal line is the pre-declared 2-fold threshold; the dotted vertical line
is 5% frequency. The shaded region is common (>5%) and resistant above 5×, and
it contains no substitution. Labelled points are those discussed in §3.1 and
§3.2.

![Per-gene pN/pS with bootstrap intervals, HSV-1 UL23 well above HSV-1 UL30 with non-overlapping intervals](figures/figure2_selection.png)

*[Figure 2 as vector PDF](figures/figure2_selection.pdf)*

**Figure 2. Purifying selection by gene.** pN/pS by Nei–Gojobori with
Jukes–Cantor correction, measured against the population consensus rather than
the reference, with 95% bootstrap intervals over 1,000 resamples. Genes whose
estimate fails the two-part reliability rule of §2.6 are plotted greyed and
labelled rather than dropped — HSV-2 UL23, UL5 and UL52 —
because a flagged row is harder to misread than a missing one. The annotated
contrast is the pre-declared Aim 2 comparison; its HSV-2 equivalent is withheld,
because that contrast needs both genes and UL23 fails.

![Average precision by gene against each gene's no-skill floor, and average-precision lift per feature group across five temporal hold-outs](figures/figure3_structural_signal.png)

*[Figure 3 as vector PDF](figures/figure3_structural_signal.pdf)*

**Figure 3. The structural signal, and its boundaries.** (**A**) Average
precision by virus and gene for the structure-only model and the frequency
baseline, each against that gene's positive-class prevalence, which is the
no-skill floor. The dagger marks UL52, the one gene with no ligand-resolved
active site, where the distance feature has nothing to measure; UL5 scores just
as poorly but does have a resolved site, so its row is not explained by the
flag. (**B**) Average-precision
lift over the test-set floor for each feature group across the five temporal
hold-outs, training on substitutions first characterised in or before the
cut-off year and testing on those characterised after. Structure is the best
feature group at every cut-off; on this primary set no alternative exceeds
+0.169 at any split.

Figures are generated by `scripts/p4_08_figures.py` from the committed summary
files alone. The gate checks every plotted value against its source summary, so
a figure cannot drift from the numbers in the text without failing.

## 10. Availability

| Artefact | Path |
| --- | --- |
| Frozen accession list, with fates | `data/release/accession_list.tsv` |
| Master variant table | `data/release/master_variant_table.tsv` |
| **Reclassification table** (deposited resource) | `data/release/reclassification_table.tsv` |
| Data dictionary | `data/release/DATA_DICTIONARY.md` |
| Feature correlation matrix | `data/processed/feature_correlation_matrix.tsv` |
| Pre-declaration and compliance audit | `reports/phase4/PRE_DECLARATION.md` |
| Figures, and every value plotted in them | `reports/phase4/figures/` |
| Pipeline | `scripts/`, driven by `scripts/run_all.py` |

Checksums for the release tables are in `reports/phase4/release_summary.json`.

**Software.** Python 3.11.8 with NumPy (Harris et al. 2020), SciPy (Virtanen et
al. 2020), scikit-learn (Pedregosa et al. 2011), Biopython (Cock et al. 2009),
matplotlib (Hunter 2007), PyTorch and Hugging Face `transformers`. Pinned
versions are in the README.

## 11. References

**How these citations were obtained, and what they do and do not assert.**
Methodological and software references are to the works whose procedures this
pipeline implements. The HSV phenotype references are a different matter and are
labelled as such: each was taken from the `ref_doi` field of the frozen
HerpesDRG snapshot for the specific variant being discussed, not from an
independent literature search, and its bibliographic details were then resolved
against Crossref and PubMed. Citing them here asserts that the catalogue
attributes the quoted value to that work, which is the claim §3.1 and §3.2
actually make.

For the 48 entries §3 names individually — the 7 proposed for reclassification
and the 41 common with no numeric fold change — this has been taken further.
Every contributing record was resolved to its primary study, giving 20 distinct
studies covering all 48 with none unattributed, and all 20 were confirmed to
exist and to match their recorded title, journal, year and volume. Of those 20,
3 have free full text and were read; where they were, the recorded values
matched. The remaining 17 are behind subscriptions and the recorded value
stands unread, so for those a transcription error inside the catalogue would
not be caught here. For every phenotype reference outside that set of 48, the
earlier statement still holds in full: the DOI is the starting point, not a
warrant.

Agresti A, Coull BA (1998) Approximate is better than "exact" for interval
estimation of binomial proportions. *The American Statistician* 52:119–126.
doi:10.1080/00031305.1998.10480550

Berman HM, et al. (2000) The Protein Data Bank. *Nucleic Acids Research*
28:235–242. doi:10.1093/nar/28.1.235

Bestman-Smith J and Boivin G (2003) Drug resistance patterns of recombinant herpes simplex virus DNA polymerase mutants generated with a set of overlapping cosmids and plasmids. *J Virol* 77(14):7820–9. doi:10.1128/JVI.77.14.7820-7829.2003

Bestman-Smith J, et al. (2001) Highly reliable heterologous system for
evaluating resistance of clinical herpes simplex virus isolates to nucleoside
analogues. *Journal of Virology* 75:3105–3110.
doi:10.1128/JVI.75.7.3105-3110.2001 — *phenotype reference, via HerpesDRG*

Bohn K, et al. (2011) Gene polymorphism of thymidine kinase and DNA polymerase in clinical strains of herpes simplex virus. *Antivir Ther* 16(7):989–97. doi:10.3851/IMP1852

Bohn-Wippert K, et al. (2015) Resistance testing of clinical herpes simplex virus type 2 isolates collected over 4 decades. *Int J Med Microbiol* 305(7):644–51. doi:10.1016/j.ijmm.2015.08.014

Breiman L (2001) Random forests. *Machine Learning* 45:5–32.
doi:10.1023/A:1010933404324

Brunnemann AK, et al. (2016) Recombinant herpes simplex virus type 1 strains
with targeted mutations relevant for aciclovir susceptibility. *Scientific
Reports* 6:29903. doi:10.1038/srep29903 — *phenotype reference, via HerpesDRG*

Brunnemann AK, et al. (2018) Relevance of non-synonymous thymidine kinase
mutations for antiviral resistance of recombinant herpes simplex virus type 2
strains. *Antiviral Research* 152:53–57. doi:10.1016/j.antiviral.2018.02.004 —
*phenotype reference, via HerpesDRG*

Burrel S, et al. (2010) Genotypic characterization of UL23 thymidine kinase and UL30 DNA polymerase of clinical isolates of herpes simplex virus: natural polymorphism and mutations associated with resistance to antivirals. *Antimicrob Agents Chemother* 54(11):4833–42. doi:10.1128/AAC.00669-10

Burrel S, et al. (2012) Impact of novel mutations of herpes simplex virus 1 and
2 thymidine kinases on acyclovir phosphorylation activity. *Antiviral Research*
96:386–390. doi:10.1016/j.antiviral.2012.09.016 — *phenotype reference, via
HerpesDRG*

Charles OJ, et al. (2024) HerpesDRG: a comprehensive resource for human
herpesvirus antiviral drug resistance genotyping. *BMC Bioinformatics* 25(1):279.
doi:10.1186/s12859-024-05885-5

Chibo D, et al. (2004) Molecular analysis of clinical isolates of acyclovir
resistant herpes simplex virus. *Antiviral Research* 61:83–91.
doi:10.1016/j.antiviral.2003.08.018 — *phenotype reference, via HerpesDRG*

Cock PJA, et al. (2009) Biopython: freely available Python tools for
computational molecular biology and bioinformatics. *Bioinformatics*
25:1422–1423. doi:10.1093/bioinformatics/btp163

Davis J, Goadrich M (2006) The relationship between precision–recall and ROC
curves. *Proceedings of the 23rd International Conference on Machine Learning*
233–240. doi:10.1145/1143844.1143874

Deorowicz S, Debudaj-Grabysz A, Gudyś A (2016) FAMSA: fast and accurate multiple sequence alignment of huge protein families. *Scientific Reports* 6:33964. doi:10.1038/srep33964

Duan R, et al. (2009) Acyclovir susceptibility and genetic characteristics of sequential herpes simplex virus type 1 corneal isolates from patients with recurrent herpetic keratitis. *J Infect Dis* 200(9):1402–14. doi:10.1086/606028

Efron B (1979) Bootstrap methods: another look at the jackknife. *The Annals of
Statistics* 7:1–26. doi:10.1214/aos/1176344552

Gaudreau A, et al. (1998) Phenotypic and genotypic characterization of
acyclovir-resistant herpes simplex viruses from immunocompromised patients.
*Journal of Infectious Diseases* 178:297–303. doi:10.1086/515626 — *phenotype
reference, via HerpesDRG*

Glasgow HL, et al. (2023) Genotypic testing improves detection of antiviral resistance in human herpes simplex virus. *J Clin Virol* 167:105554. doi:10.1016/j.jcv.2023.105554

Harris CR, et al. (2020) Array programming with NumPy. *Nature* 585:357–362.
doi:10.1038/s41586-020-2649-2

Henikoff S, Henikoff JG (1992) Amino acid substitution matrices from protein
blocks. *Proceedings of the National Academy of Sciences* 89:10915–10919.
doi:10.1073/pnas.89.22.10915

Hoerl AE, Kennard RW (1970) Ridge regression: biased estimation for
nonorthogonal problems. *Technometrics* 12:55–67.
doi:10.1080/00401706.1970.10488634

Holm S (1979) A simple sequentially rejective multiple test procedure.
*Scandinavian Journal of Statistics* 6:65–70.

Hunter JD (2007) Matplotlib: a 2D graphics environment. *Computing in Science &
Engineering* 9:90–95. doi:10.1109/MCSE.2007.55

Inagaki T, et al. (2018) Acyclovir sensitivity and neurovirulence of herpes
simplex virus type 1 with amino acid substitutions in the viral thymidine kinase
gene, which were detected in the patients with intractable herpes simplex
encephalitis previously reported. *Japanese Journal of Infectious Diseases*
71:343–349. doi:10.7883/yoken.JJID.2018.176 — *phenotype reference, via
HerpesDRG*

Jukes TH, Cantor CR (1969) Evolution of protein molecules. In: *Mammalian
Protein Metabolism*, 21–132. doi:10.1016/B978-1-4832-3211-9.50009-7

Kakiuchi S, et al. (2017) Association of the Emergence of Acyclovir-Resistant Herpes Simplex Virus Type 1 With Prognosis in Hematopoietic Stem Cell Transplantation Patients. *J Infect Dis* 215(6):865–873. doi:10.1093/infdis/jix042

Kaspar M, et al. (2017) Stepwise characterization of non-synonymous mutations in the HSV-1 thymidine kinase gene by different functional assays. *J Virol Methods* 247:51–57. doi:10.1016/j.jviromet.2017.05.013

Kudo E, et al. (1998) Polymorphisms of thymidine kinase gene in herpes simplex virus type 1: analysis of clinical isolates from herpetic keratitis patients and laboratory strains. *J Med Virol* 56(2):151–8. doi:10.1002/(SICI)1096-9071(199810)56:2<151::AID-JMV9>3.0.CO;2-7

Labrunie T, et al. (2019) UL23, UL30, and UL5 characterization of HSV1 clinical strains isolated from hematology department patients. *Antiviral Res* 168:114–120. doi:10.1016/j.antiviral.2019.05.012

Lin Z, et al. (2023) Evolutionary-scale prediction of atomic-level protein
structure with a language model. *Science* 379:1123–1130.
doi:10.1126/science.ade2574

Matthews BW (1975) Comparison of the predicted and observed secondary structure
of T4 phage lysozyme. *Biochimica et Biophysica Acta* 405:442–451.
doi:10.1016/0005-2795(75)90109-9

Meier J, Rao R, Verkuil R, Liu J, Sercu T, Rives A (2021) Language models enable
zero-shot prediction of the effects of mutations on protein function. *Advances
in Neural Information Processing Systems* 34:29287–29303. Preprint:
doi:10.1101/2021.07.09.450648

Morfin F, et al. (2000) Genetic characterization of thymidine kinase from acyclovir-resistant and -susceptible herpes simplex virus type 1 isolated from bone marrow transplant recipients. *J Infect Dis* 182(1):290–3. doi:10.1086/315696

Nei M, Gojobori T (1986) Simple methods for estimating the numbers of synonymous
and nonsynonymous nucleotide substitutions. *Molecular Biology and Evolution*
3:418–426. doi:10.1093/oxfordjournals.molbev.a040410

Pardeiro M, et al. (2004) Characterisation of penciclovir resistant acyclovir sensitive herpes simplex virus type 2 isolated from an AIDS patient. *J Med Virol* 73(1):60–4. doi:10.1002/jmv.20061

Pedregosa F, et al. (2011) Scikit-learn: machine learning in Python. *Journal of
Machine Learning Research* 12:2825–2830.

Roberts DR, et al. (2017) Cross-validation strategies for data with temporal,
spatial, hierarchical, or phylogenetic structure. *Ecography* 40:913–929.
doi:10.1111/ecog.02881

Saito T, Rehmsmeier M (2015) The precision–recall plot is more informative than
the ROC plot when evaluating binary classifiers on imbalanced datasets. *PLOS
ONE* 10:e0118432. doi:10.1371/journal.pone.0118432

Sauerbrei A, et al. (2010) Phenotypic and genotypic characterization of acyclovir-resistant clinical isolates of herpes simplex virus. *Antiviral Res* 86(3):246–52. doi:10.1016/j.antiviral.2010.03.002

Sauerbrei A, et al. (2013) Screening of herpes simplex virus type 1 isolates for acyclovir resistance using DiviTum® assay. *J Virol Methods* 188(1-2):70–2. doi:10.1016/j.jviromet.2012.12.001

Schalkwijk HH, et al. (2024) Combination of ganciclovir and trifluridine
prevents drug-resistance emergence in HSV-1. *Antimicrobial Agents and
Chemotherapy* 68. doi:10.1128/aac.00110-24 — *phenotype reference, via
HerpesDRG*

Schmidt S, et al. (2015) Sequence Analysis of Herpes Simplex Virus 1 Thymidine Kinase and DNA Polymerase Genes from over 300 Clinical Isolates from 1973 to 2014 Finds Novel Mutations That May Be Relevant for Development of Antiviral Resistance. *Antimicrob Agents Chemother* 59(8):4938–45. doi:10.1128/AAC.00977-15

Schubert A, et al. (2014) Single nucleotide polymorphisms of thymidine kinase
and DNA polymerase genes in clinical herpes simplex virus type 1 isolates
associated with different resistance phenotypes. *Antiviral Research* 107:16–22.
doi:10.1016/j.antiviral.2014.03.015 — *phenotype reference, via HerpesDRG*

Shrake A, Rupley JA (1973) Environment and exposure to solvent of protein atoms.
Lysozyme and insulin. *Journal of Molecular Biology* 79:351–371.
doi:10.1016/0022-2836(73)90011-9

Spearman C (1904) The proof and measurement of association between two things.
*The American Journal of Psychology* 15:72–101. doi:10.2307/1412159

Stránská R, et al. (2004) Genotypic and phenotypic characterization of acyclovir-resistant herpes simplex viruses isolated from haematopoietic stem cell transplant recipients. *Antivir Ther* 9(4):565–75. doi:10.1177/135965350400900413

Tien MZ, Meyer AG, Sydykova DK, Spielman SJ, Wilke CO (2013) Maximum allowed
solvent accessibilities of residues in proteins. *PLoS ONE* 8:e80635.
doi:10.1371/journal.pone.0080635

van Velzen M, et al. (2013) Acyclovir-resistant herpes simplex virus type 1 in intra-ocular fluid samples of herpetic uveitis patients. *J Clin Virol* 57(3):215–21. doi:10.1016/j.jcv.2013.03.014

Varma S, Simon R (2006) Bias in error estimation when using cross-validation for
model selection. *BMC Bioinformatics* 7:91. doi:10.1186/1471-2105-7-91

Virtanen P, et al. (2020) SciPy 1.0: fundamental algorithms for scientific
computing in Python. *Nature Methods* 17:261–272.
doi:10.1038/s41592-019-0686-2

Wilson EB (1927) Probable inference, the law of succession, and statistical
inference. *Journal of the American Statistical Association* 22:209–212.
doi:10.1080/01621459.1927.10502953
