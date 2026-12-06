# Most catalogued HSV antiviral resistance mutations have never been checked against the virus that circulates

*Natural-population allele frequencies of catalogued HSV antiviral resistance
mutations.* Which "resistance mutations" in the herpes simplex virus literature
are actually common natural polymorphisms?

Resistance catalogues are assembled from case reports and phenotyping studies.
They record that a mutation was found in a resistant isolate, but not how often
that same residue occurs in viruses from people whose submissions carry no
record of selection. Without that denominator a common polymorphism and a
resistance determinant look alike. This project supplies the denominator, from
599 publicly deposited HSV genomes, and reports what it does to the catalogue.

**The headline number:** the catalogue lists 644 substitutions — 643
in the four target genes and one in UL29 — and 747 distinct variants are
observed in circulating virus, and only **128** are in both. Eleven catalogued "mutations" are the *majority*
allele in circulating virus, meaning the reference sequence carries the minority
residue.

## Where to start

| If you want | Read |
| --- | --- |
| The paper | [`reports/phase4/PAPER.md`](reports/phase4/PAPER.md) — the manuscript, venue-neutral, 22 tables and 3 figures |
| The full explainer | [`RESEARCH_GUIDE.md`](RESEARCH_GUIDE.md) — what was measured, how the pipeline works, every result with its benchmarks, and the alternatives that were rejected and why |
| The tables | [`data/release/DATA_DICTIONARY.md`](data/release/DATA_DICTIONARY.md) — column definitions for every released table |
| What was promised beforehand | [`reports/phase4/PRE_DECLARATION.md`](reports/phase4/PRE_DECLARATION.md) — the plan, audited item by item, with the deviations |
| To check the paper yourself | [`reports/phase4/VERIFICATION_GUIDE.md`](reports/phase4/VERIFICATION_GUIDE.md) — every claim mapped to the artefact behind it, the commands that re-derive it, and the claims no script checks |
| What the results were computed from | [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md) — the pinned sources with their commits, MD5s and timestamps, the frozen queries, the released digests, the seed and the stage order |

`reports/phase4/MANUSCRIPT.md` is the earlier technical write-up. It is kept as
a record, but **`PAPER.md` supersedes it** and the two have diverged: several
corrections and all of the primary-reference work landed in `PAPER.md` only.
Where they disagree, `PAPER.md` is the one that has been reconciled against the
released artefacts.

## Aims and what came of them

| | Aim | Result |
| --- | --- | --- |
| 1 | Reclassify catalogued mutations against population frequency | **Positive.** 15 common polymorphisms, 11 majority alleles, 7 recommended for reclassification, 41 common but never assigned a measured fold change |
| 2 | Selection asymmetry between UL23 and UL30 | **Positive.** pN/pS difference +0.1980 [+0.1664, +0.2361], 100% bootstrap support |
| 3 | Pre-therapeutic helicase–primase baseline | **Positive.** No catalogued substitution in 251 HSV-1 UL5 or 299 HSV-1 UL52 sequences, and 0.8% in HSV-2 UL5, recording a baseline before pritelivir and amenamevir enter wide use |
| 4 | Do sequence-based models beat a frequency-only baseline? | **Qualified.** They do, but the baseline is nearly empty, and the winning model makes no usable decision at the declared threshold. Structural context is the only feature group that holds up at every temporal cut-off and across both viruses |

Aim 4's answer is the one to read carefully, and Sections 3.6 to 3.8 of
`PAPER.md` say why.

The two concrete outputs of Aim 1 are named in full in the paper, each cited to
the primary studies its phenotype records come from rather than to the catalogue
that collects them: **7 substitutions proposed for reclassification** as
polymorphisms, and **41 lying between 1% and 50% of circulating virus with
no measured fold change in the catalogue**. The second list is the
phenotyping-priority queue, and it is derived from observation rather than from
a model.

## Running it

```bash
python scripts/run_all.py
```

30 analysis stages in order, from a clean checkout, under a fixed seed. Stages
that need the network or a GPU are skipped when their outputs are already
present, so everything downstream of them reproduces offline on CPU. Add
`--force` to re-run them, `--list` to see the stages, `--dry-run` to see what
would run, `--only p4` or `--from p3` to run part of it.

Full pipeline from scratch is roughly two hours, dominated by three
cross-validation stages. The Phase 4 analyses re-score saved out-of-fold
predictions and take about ten minutes.

### Environment

Python 3.11.8. Pinned versions this was run with: numpy 2.4.6, scipy 1.17.1,
scikit-learn 1.9.0, biopython 1.88, pyfamsa 0.7.0, matplotlib 3.11.1,
torch 2.5.1+cu121, transformers 5.17.0. ESM-2 (`esm2_t33_650M_UR50D`) runs in
fp16 and needs about 4 GB of VRAM at the batch size set in `p3_01_esm.py`; it
falls back to CPU, slowly.

### Alignment, and why it is pairwise

Variant calls are made against **reference-anchored pairwise alignment**, through
Biopython's `PairwiseAligner` with BLOSUM62 and free terminal gaps. That is a
deliberate design choice, not a constraint: it keeps every residue directly
comparable to reference coordinates with no column-mapping step, and free
terminal gaps stop the many partial coding sequences from being penalised for
starting late or ending early. Target genes are identified from GenBank
annotation rather than by similarity search, so no sequence is assigned to a
gene by homology alone.

Because that choice resolves each indel without reference to the rest of the
population, it is tested rather than asserted. `p1_05_msa_check.py` builds a
codon-aware multiple alignment over the same data — proteins aligned with FAMSA
through `pyfamsa`, codons induced from the protein alignment in the standard
pal2nal construction — and compares the two schemes variant by variant. The
multiple alignment recovers **all 747** pairwise variants, loses none, adds five
single-accession variants, moves 21 in count or coverage with a largest frequency
shift of **0.0137**, and changes **no catalogued entry**. The comparison is
released as `reports/phase4/msa_sensitivity.json`.

The aligner is pinned to a UPGMA guide tree on a single thread. This matters:
`pyfamsa` defaults to all available cores and a multi-threaded run returns a
*different* alignment, so an unpinned re-run would not reproduce the numbers
above.

The pN/pS estimates depend on the alignment in a different way — a variant call
reports an amino-acid change at a reference position, while pN/pS compares whole
codons, so a displaced gap can turn a synonymous difference into a
nonsynonymous one — and are therefore checked separately by
`p2_04_selection_msa_check.py`. It re-derives pN/pS with the mapping taken from
the codon-aware alignment, importing its arithmetic from `p2_02_selection.py`
so that only the alignment differs; run with the pairwise mapping as a control
it reproduces all eight committed per-gene values exactly. Every gene reported
as an estimate is unchanged: three of the four HSV-1 genes return a
bit-identical estimate, HSV-1 UL30 moves by 3×10⁻⁷, HSV-2 UL30 by −0.0014, and
the Aim 2 contrast is identical at **+0.1980 [+0.1664, +0.2361], 100%
support**. The only material movement is HSV-2 UL23, 2.4561 to
2.0971, in the gene that fails the reliability rule on both counts and carries
no claim either way.

## Layout

| Path | What it holds |
| --- | --- |
| `data/raw/` | Pinned sources. `PROVENANCE.md` has commit SHAs, MD5s, retrieval dates, licences |
| `data/raw/cds/`, `data/raw/meta/` | Downloaded coding sequences and GenBank metadata, as fetched |
| `data/raw/pdb/` | The PDB entries used, as fetched |
| `data/interim/` | CDS quality control, isolate metadata, patient-collapse decisions |
| `data/processed/` | Analysis tables and features |
| `data/release/` | **Deposition artefacts** — see below |
| `reports/phase0..4/` | One report per phase, with machine-readable summaries beside each |
| `reports/*.log` | Stage run logs for the ESM scoring, the verifier and the branch re-run |
| `scripts/` | The pipeline, one script per stage, prefixed by phase |

### Released artefacts

| File | Content |
| --- | --- |
| `data/release/reclassification_table.tsv` | Interpretive flags for all 644 catalogued substitutions, with frequency, Wilson interval and ascertainment diagnostics |
| `data/release/master_variant_table.tsv` | Per-variant frequencies, intervals and diagnostics for all 1,263 variants, catalogued or observed, with features wherever computable |
| `data/release/accession_list.tsv` | All 1,143 retrieved accessions with the disposition of each, and the frozen query terms and dates |
| `data/release/primary_reference_table.tsv` | Every phenotype record behind the 7 reclassification candidates, the 41 common unphenotyped substitutions and Table 9's three apparent circulating resistance alleles — 168 rows, with drug, value, assay, strain generation, record-level tier, and the DOI of the primary study |
| `data/release/tier_provenance_table.tsv` | One row per tier A label — 119 rows: the maximum fold change over all contributing records and over engineered records only, which record and drug each came from, and whether the 2× call differs between them |
| `data/release/DATA_DICTIONARY.md` | Column definitions for every released table, with enumerated values and their counts |

The alignment comparisons live in `reports/phase4/msa_sensitivity.json`
(variant calls) and `reports/phase2/selection_msa_check.json` (pN/pS). Three
further checks are worth knowing about separately: `requery_check.json`
(the frozen queries re-run after the freeze, with the counts beside the frozen
ones), `primary_refs.json` (the primary-reference audit summarised), and
`figures/figure_data.json` (every plotted value for all three figures).

`REPRODUCIBILITY.md` collects what identifies the inputs rather than the
results: the pinned HerpesDRG commit with its MD5 and retrieval time, the
two frozen GenBank queries with their timestamps and counts, the re-query
check thirty-three days later, the SHA-256 digests and row counts of the
released tables, the single seed, the stage order, and the one figure in
the paper that does not reproduce digit for digit. It also says which of
those identifiers belong in the paper and which do not.

Two gates run over the write-up itself rather than over the data.
`scripts/p4_05_verify.py` re-reads every figure quoted in the manuscript,
README, pre-declaration and data dictionary from its source summary — 932
checks. `scripts/p4_11_reconcile_paper.py` parses every numbered table out of
`reports/phase4/PAPER.md` and compares each cell against the artefact it came
from — 958 checks. Both exit non-zero on a single disagreement, and both are
stages of `run_all.py`, so neither can be skipped by running the pipeline.

Run either with `--report <path>` and it also writes every comparison it made
— the value in the document, the value in the artefact, and the verdict — as
a TSV, which is how to read the checks rather than only trust them.
`scripts/trace.py` follows a single claim the other way, from a number or a
substitution back through the features, the label, the per-record
measurements and their DOIs, to the raw catalogue row. Both are described in
[`reports/phase4/VERIFICATION_GUIDE.md`](reports/phase4/VERIFICATION_GUIDE.md).

## What is committed and why

**Everything the analysis touches is committed, including the raw downloads and
the intermediates.** Only `__pycache__`, `*.pyc` and `.venv/` are ignored. A
reviewer can clone this repository and reproduce any number in any report
without a network connection, a GPU, or an NCBI API key.

That costs about 150 MB, almost all of it `data/raw/` (131 MB, of which
`data/raw/cds/` is 115 files and ~120 MB of coding sequences for 1,143
accessions). It is all text and compresses well
in the pack, and no single file approaches GitHub's limits.

The alternative, if you are forking this and would rather keep it lean: the
following are all re-derivable, and the pipeline regenerates each of them
without changing any result, because the inputs are frozen rather than live.

| Path | Size | Regenerated by | Needs |
| --- | --- | --- | --- |
| `data/raw/cds/`, `data/raw/meta/` | ~122 MB | `p1_01_fetch.py` | Network. Reproducible because `data/release/accession_list.tsv` freezes the accession set with its query terms and dates |
| `data/raw/pdb/` | 8.4 MB | `p3_02_structure.py` | Network. Entries and chains are recorded in `reports/phase3/structure_summary.json` |
| `data/interim/` | 0.4 MB | `p1_03_extract.py` | Nothing |
| `reports/*.log` | <0.1 MB | Any stage, on re-run | Nothing |

To take that route, add those four paths back to `.gitignore`. Be aware of what
you lose: re-fetching depends on GenBank and the PDB still serving those
accessions, which makes reproducibility contingent on an external service
rather than on this repository. That is the reason the default here is to
commit them.

`data/processed/`, `data/release/`, `reports/phase0..4/` and `scripts/` should
always be committed — several are cited directly by the reports and one,
`esm2_scores.tsv`, takes a GPU to regenerate.

## How to read the claims in this repository

Four things are easy to get wrong here, and the reports are written to prevent
each one.

**Aim 1 and Aim 4 operate on nearly disjoint sets.** 128 of 644 catalogued
mutations are observed in circulating virus, but only **14 of 119** phenotyped
tier A variants are. Frequency answers "is this catalogued mutation actually a
common polymorphism?" It does not answer "how resistant is this variant?"
Conflating them is the single easiest mistake to make with these results.

**A frequency is only as good as its ascertainment.** Three variants initially
looked like circulating resistance alleles. Two were artefacts of one
submission each; the third is a genuine 5% polymorphism whose 2.3× fold change
turns out to be a foscarnet reading on a thymidine-kinase substitution. Every
frequency in the reclassification table carries `max_study_share`,
`loso_min_freq` and `study_dominated` for this reason, and they should be read
alongside the frequency, never after it.

**Leave-one-gene-out does not have a zero null here.** Permuting labels within
groups gives a null centred at −0.16 to −0.29, because removing a gene shifts
the training mean away from the held-out gene's own mean. Scoring that scheme
against zero inverts the conclusion for the weaker feature sets.
Position-blocks cross-validation carries the headline results, and its null is
near zero for the feature groups that have signal (−0.014 to +0.079) — but not
for frequency (−0.167) or conservation (−0.115), which have a negative null
under both schemes.

**"Unphenotyped" means no number, not no evidence.** The 41 common
unphenotyped substitutions all have primary phenotype records; what none of
them has is a measured fold change. Those records are qualitative calls, and in
all 41 every call is a polymorphism call. An earlier release named two
exceptions, HSV-2 UL30 E678G and HSV-1 UL23 A192V; both of their resistant
calls came from catalogue records marked withdrawn, which the reference trace
was not filtering out. `primary_reference_table.tsv` has the record-level
detail.

### How far the primary sources were checked

Phenotype values reach this work through HerpesDRG, and the paper's claims about
particular substitutions should be traceable past it. For the 48 entries the
paper names individually, every contributing record was resolved to the study it
is attributed to — **20 distinct primary studies, covering all 48, none
unattributed** — and all 20 were confirmed against Crossref and PubMed.

That is bibliographic verification, and it is not the same as reading the
measurement out of the paper. Only 3 of the 20 have free full text. Where full
text was available the recorded values were checked against it and matched. For
the other 17 the recorded value stands unread, so a transcription error inside
the catalogue would not be caught by anything here. The seven reclassification
proposals are offered in the form least sensitive to that limitation: each names
the substitution, the value on record, the assay and the paper, so any one of
them can be checked against its source, and settled outright in a recombinant
background.

## Pre-declaration

The analysis plan, including the primary metric and the 2× threshold, was fixed
before data acquisition — about an hour before, by file timestamp.
[`reports/phase4/PRE_DECLARATION.md`](reports/phase4/PRE_DECLARATION.md) records
it, together with every deviation, the two pre-declared validations that were
not run, and why this is *not* a public pre-registration.

## Licence and citation

Source data provenance, licences and citations are in
[`data/raw/PROVENANCE.md`](data/raw/PROVENANCE.md). HerpesDRG is pinned at
commit `22fc186`. GenBank accessions and query terms are frozen in
`data/release/accession_list.tsv` with their query dates.
