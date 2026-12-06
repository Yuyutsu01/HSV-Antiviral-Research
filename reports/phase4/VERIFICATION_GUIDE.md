# How to verify every claim in PAPER.md against this repository

This is written for someone checking the paper themselves, one number at a
time, who does not want to take any of it on trust. It names, for each kind of
claim, the artefact that claim is supposed to have come from and the command
that re-derives it — and, just as important, it names the claims that **no
script checks**, because those are the ones where an error would survive every
automated gate in the project.

For the inputs rather than the claims — the pinned upstream commit, the
frozen queries and their timestamps, the released digests, the seed and
the environment — see `REPRODUCIBILITY.md` at the repository root. This
file is about checking the numbers; that one is about identifying the data
they were computed from.

Nothing here needs a network connection or a GPU. Two pipeline stages do
(`p1_01_fetch`, `p3_02_structure`) and one wants a GPU (`p3_01_esm`); their
outputs are committed, so everything downstream of them re-derives offline.

---

## 0. The shape of the problem

A number in the paper can be wrong in four different ways, and they need four
different checks:

| Failure | Example | What catches it |
| --- | --- | --- |
| The paper mistypes a number the artefact holds correctly | artefact says 0.748, paper says 0.723 | Gate 1 / Gate 2 (§1) |
| The artefact is correct but the paper reads it wrongly | calling a slope of 0.06 a "near-constant prediction" when the regression runs the other way | Nothing. **Read §5.** |
| The artefact itself is wrong because the code is wrong | average precision not grouping tied scores | Re-derivation (§3) and the controls in §4 |
| The number is right and the sentence around it overclaims | "independent prospective splits" for nested retrospective ones | Nothing. **Read §5.** |

The first and third are mechanical. The second and fourth are the ones worth
your time, and §5 lists every place in the paper where one could hide.

---

## 1. Start here: the two gates, with a full receipt

Both gates are silent on success, which is useless for checking by hand. Run
them with `--report` and they write every single comparison to a TSV:

```powershell
python scripts/p4_11_reconcile_paper.py --report reports/phase4/reconcile_report.tsv
```

```powershell
python scripts/p4_05_verify.py --report reports/phase4/verify_report.tsv
```

| Gate | Checks | Reads | What it compares |
| --- | --- | --- | --- |
| `p4_11_reconcile_paper.py` | 958 | **PAPER.md** | Every cell of the numbered tables, plus checks on prose: figures quoted outside any table, the wording of the headings and captions, and the *attribution* of a result — which cause, which species, which model, which label set — against the release tables, processed tables and committed summaries |
| `p4_05_verify.py` | 879 | MANUSCRIPT.md, README.md, PRE_DECLARATION.md, DATA_DICTIONARY.md, RESEARCH_GUIDE.md, FIGURE_SPECS.md | Every figure quoted in those documents against its source summary; also the figure data, the released SHA-256 digests, the reference list of MANUSCRIPT.md, every cell of the temporal and cross-virus tables that MANUSCRIPT.md and RESEARCH_GUIDE.md restate, and every value and form claim in FIGURE_SPECS.md against figure_data.json and the plotting source |

Each report row is `check`, the value read out of the document, the value read
out of the artefact, and `pass` / `FAIL`. Open them in a spreadsheet, sort by
`result`, and you have 1,837 individually inspectable comparisons.

**Gate 1 parses the tables out of PAPER.md on every run.** It does not read a
stored snapshot. If you edit a number in the paper, the gate reads your edited
number. That is the property that makes it a check rather than a record of one.

Prove that to yourself before trusting it:

```powershell
python -c "import io; p='reports/phase4/PAPER.md'; s=io.open(p,encoding='utf-8',newline='').read(); io.open(p,'w',encoding='utf-8',newline='').write(s.replace('**0.916** [0.855, 0.963]','**0.999** [0.855, 0.963]',1))"
```

Then run gate 1 again: it must report `FAIL  T12 Structure only (forest) AP
paper=0.999 source=0.916`. Undo with `git checkout -- reports/phase4/PAPER.md`.
A gate you have not seen fail is not evidence of anything.

---

## 2. Follow one claim all the way down: `scripts/trace.py`

`scripts/trace.py` is a reading tool, not a pipeline stage. It answers the
three questions that come up when checking a number by hand.

### A variant, from the catalogue download to the figure

```powershell
python scripts/trace.py --variant "HSV1 UL30 P920S"
```

Seven sections, in the order the pipeline built them:

1. the released row in `data/release/master_variant_table.tsv`
2. the reclassification row and its ascertainment diagnostics
3. the modelled features and the label
4. every out-of-fold prediction, all 22 models
5. which record the label's number came from (`tier_provenance_table.tsv`)
6. each per-drug measurement with its DOI (`primary_reference_table.tsv`)
7. the raw rows in the frozen HerpesDRG download, with `mutation_id`

That chain is the whole claim. If row 1 of Table 7 says HSV-1 UL30 P920S is a
tier A engineered variant at 0.233 frequency with ACV 1.05×, every one of those
five facts appears in the output above, and section 7 shows the catalogue row
they came from.

### A number, anywhere in the artefacts

```powershell
python scripts/trace.py --number 0.916
```

Counts exact occurrences and occurrences where the value is the leading part of
a longer one, in every `.tsv` and `.json` under `data/` and `reports/`. **If a
number the paper quotes appears nowhere, that is the signature of a
hand-typed figure.** Try one or two fewer decimal places before concluding it
— summaries round to 3 or 4 places.

### A table, with its gate rows beside it

```powershell
python scripts/trace.py --table 12
```

Prints the table as the paper has it, then every gate check tagged `T12` with
both values. If it says no check is tagged for that table, the table is in the
list in §4 below and you check it by hand.

### The reference list

```powershell
python scripts/trace.py --refs
```

PAPER.md numbers its references; gate 2's citation audit only covers
MANUSCRIPT.md, which uses author-year keys, so it never reaches PAPER.md. This
closes that gap: 54 entries, 54 cited, no gaps, no duplicate or malformed DOI,
52 of 54 carrying a DOI (18 is a NeurIPS paper and 27 is from 1979; neither
has one). It cannot tell you whether a reference says what the sentence citing
it claims — only you can, by resolving the DOI.

---

## 3. Re-derive the artefacts instead of trusting them

The gates compare the paper against the artefacts. They say nothing about
whether the artefacts are right. For that, regenerate them and see whether the
committed files come back byte-identical.

```powershell
python scripts/run_all.py --list
```

30 stages over 32 scripts. Everything is deterministic given `SEED = 20261102`.
To re-derive from the committed intermediate data, with no network and no GPU:

```powershell
python scripts/run_all.py --from p2
```

Then ask git whether anything moved:

```powershell
git status --short
```

**A clean tree is the strong result.** It means every number in every artefact
came out of the code on your machine, not out of a file someone edited. If a
file does change, `git diff` names the number and you have found something
real.

Four stages are slow: `p3_04`, `p3_05`, `p3_06` and `p4_02`, roughly 30, 40,
30 and 10 minutes. `--from p4` skips the three in phase 3 and still
re-derives every metric in Section 3.6 from the saved out-of-fold
predictions; `p4_02` runs, so allow about fifteen minutes. Running a single
stage on its own is always allowed, for instance
`python scripts/p4_01_metrics.py`, which takes seconds and rewrites
`metrics_summary.json` -- the file behind Tables 12 and 13.

### The one thing to check by hand before any of that

The whole project rests on one downloaded file. Verify it is the file the paper
says it is:

```powershell
python -c "import hashlib; print(hashlib.md5(open('data/raw/herpesdrg-db.tsv','rb').read()).hexdigest())"
```

`data/raw/PROVENANCE.md` records `d78ad69a5879d854a2d1b22a2698ae46`, retrieved
2026-11-01, from commit `22fc1867…` of `ojcharles/herpesdrg-db`. The permalink
in that file still resolves, so you can download it yourself and compare.

---

## 4. The claim-to-source map

### Tables gate 1 checks cell by cell

| Table | Subject | Checked against |
| --- | --- | --- |
| 1 | Curation cascade | `data/release/accession_list.tsv`, the `fate` column |
| 2 | Geography and clinical source | `accession_list.tsv`, by country |
| 3 | Evidence tiers | `master_variant_table.tsv`, `model_dataset.tsv` |
| 5, 6 | Frequency bands and flags | `reclassification_table.tsv` |
| 9 | The three apparent resistance alleles | `master_variant_table.tsv` |
| 10 | pN/pS by gene | `data/processed/selection_by_gene.tsv` |
| 11 | Helicase–primase carriage | `reports/phase2/hp_baseline_summary.json` |
| 12 | Out-of-fold performance | `reports/phase4/metrics_summary.json` |
| 13 | Average precision by virus and gene | same, `breakdowns/gene` |
| 14 | Cross-virus transfer | `reports/phase4/cross_virus.json` |
| 15 | Five temporal hold-outs | `reports/phase4/temporal_holdout.json` |
| 16 | Temporal label leak | `reports/phase4/temporal_leak.json` |
| 17 | Matched-negative gap | `reports/phase4/circularity_gap.json` |
| 18 | ESM-2 residualisation | `reports/phase3/audit_summary.json` |
| 19 | Feature correlations | `data/processed/feature_correlation_matrix.tsv` |
| 20 | Buffered position blocks | `reports/phase3/buffered_cv.json` |
| 21 | Engineered-only labels | `reports/phase3/tier_provenance.json` |
| 22 | Released artefacts | the files themselves, and their digests |

### Tables no gate checks

| Table | Subject | Check it against |
| --- | --- | --- |
| **4** | The cross-validation schemes | The group counts (6 genes, 44 position blocks) and per-fold sizes are not gated. Re-derive: group `model_dataset.tsv` tier A rows by `virus:gene` and by `virus:gene:floor(position/50)`. The three numbers in the paragraph below the table — 356 same-gene pairs within 50 residues, 139 of them in different blocks, closest 3 apart — **are** gated, in gate 1's prose block. |
| **7** | The seven reclassifications, with their primary studies | `data/release/primary_reference_table.tsv`, 168 rows carrying every per-drug value, assay, strain generation and DOI. `trace.py --variant` prints the rows for one substitution. The *flag* is gated (gate 2 checks that exactly 7 carry `reclassify_as_polymorphism`); the per-record phenotype strings and the reference numbers in the last two columns are not. |
| **8** | The 41 common substitutions with no numeric fold change | Same table. The count 41 is gated; the rows are not. |

Those three tables are where I would look first if I wanted to find an error
that nothing in this repository would catch.

### Figures

All three are drawn only from `reports/phase4/figures/figure_data.json`, never
from a value typed into the plotting code. Gate 2 checks the Figure 1B panel
numbers and that Figure 1A's bands sum to 644. To confirm the drawing matches
the data:

```powershell
python scripts/p4_08_figures.py
```

```powershell
git status --short reports/phase4/figures
```

A clean result means the committed PNG and PDF are what the committed data
produces. `reports/phase4/FIGURE_SPECS.md` states what each panel must show;
read it beside the figure.

### Prose numbers with no table

Gate 1 parses 28 of these directly out of PAPER.md, including the abstract's
per-gene average precisions, the drug-class breakdown in 3.6.1, the block
boundary statistics in 2.7, the simulated expected average precision in 2.8,
the prediction dispersion figures in 3.6.2, and the buffer drop range in 3.8.6.
They are in `reconcile_report.tsv`, whose `scope` column carries two
values: `table` (901) and `cell` (57). The prose checks are not separated
out from the first of those, so find them by name rather than by scope.

This was added because two such numbers had been wrong: when the average
precision fix moved 859 values, the abstract's helicase and primase figures
(0.567, 0.411) and the helicase–primase drug-class figure (0.582) were in prose
only, so nothing compared them against anything.

---

## 5. What no script can check, and what to read for

Everything above is arithmetic. The claims below are *readings* — they can be
wrong while every number in them is right, and no gate will ever say so. If
you are going claim by claim, this is where to spend your attention.

**1. Does the sentence around the number claim more than the number supports?**
Section 3.7.2's splits are nested and retrospective and the paper now says so;
an earlier draft called them "five independent prospective splits", which was
wrong on both words. Read every "independent", "prospective", "validates",
"confirms" and "demonstrates" and ask what the artefact would have to contain
for the word to hold.

**2. Does a statistic get read in the direction it was computed?** Section 2.8
regresses observed fold change *on* predicted score. That makes a
near-constant prediction produce a *large* slope. The paper once read
frequency's slope of 0.06 as "a near-constant prediction dressed as a model" —
exactly backwards; frequency's predictions are the most dispersed of any model
here. Check each interpretation against the definition in 2.8, not against
intuition about what a small number means.

**3. Is an absence an absence, or a missing denominator?** This is the paper's
own central correction. Section 3.5's HSV-2 UL52 zero is vacuous — the
catalogue holds no HSV-2 UL52 entries, so nothing could have been found. The
paper says so at that table. Every other zero and every "no evidence of"
deserves the same question.

**4. Does a bounded claim stay bounded?** The frequency estimates describe 599
retained isolates, 84% of those with a recorded origin from the United States,
with no treatment history on any record. The abstract and Section 3.5 are
written to that bound. If any sentence reads as a claim about HSV circulating
generally, it has escaped its evidence.

**5. Is a metric meaningful on the subset it is computed over?** HSV-2 UL30 has
18 labels, all positive. Average precision there is exactly 1.000 and means
nothing, because every possible ranking scores 1.000. Six of the per-gene
subsets have 6 to 45 labels; a bootstrap interval on 6 labels is wide for
reasons no amount of computing fixes.

**6. Do the catalogue-sourced references claim to have been read?** Nine
references are phenotype records taken from HerpesDRG, not papers read for
this study. They are labelled "via HerpesDRG" and the Data and code
availability section says so. Citing them is not a claim to have read the
primary measurement.

**7. The things the paper does not have.** Author names are `[Author N]`
placeholders; there is no corresponding author, ORCID, repository URL or DOI
in the document. Reference 16 carries a title typo. These block submission and
no gate mentions them.

---

## 6. A suggested order for going through it

1. Check the MD5 of the raw catalogue (§3). One command, and it anchors
   everything else.
2. Run both gates with `--report`, then break one number on purpose and watch
   gate 1 fail (§1). Now you know the receipts mean something.
3. Read `reconcile_report.tsv` and `verify_report.tsv` straight through — 1,837
   rows, each one a number in a document beside the number in a file.
4. `python scripts/run_all.py --from p4`, then `git status --short`. A clean
   tree means the phase 4 metrics re-derive. Add `--from p2` when you have the
   two hours.
5. Take the three ungated tables (4, 7, 8) and check them by hand with
   `trace.py --variant`, one row at a time. 7 rows, 41 rows, and one table of
   scheme parameters.
6. `python scripts/trace.py --refs`, then resolve the DOIs you care about.
7. Read Sections 3 to 6 of the paper against the seven questions in §5. That
   is the part no tool does, and the part where the remaining risk is.

---

## 7. If you find something

A disagreement between the paper and an artefact is a gate 1 or gate 2 failure
and the fix is in the document. A disagreement between an artefact and a
re-derivation is a code defect and the fix is in `scripts/`, after which every
downstream artefact and both gates have to be regenerated — the average
precision defect moved 859 values and changed five of the paper's claims.

Two defects of exactly these two kinds have already been found and are
disclosed in Section 5 of the paper, with what they changed. Neither was found
by a gate: both were found by someone reading the code and asking what the
number meant.
