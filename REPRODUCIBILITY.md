# Reproducibility and sources

Everything needed to identify the inputs of this study, re-run it, and tell
which of its outputs are reproducible digit for digit. The figures here are not
restated by hand: `scripts/p4_05_verify.py` reads each one out of the artefact
it came from and fails if this file and that artefact disagree.

This file does **not** duplicate the gate sizes. They move whenever a check is
added, and one place for them is enough: `reports/phase4/VERIFICATION_GUIDE.md`
has the per-gate counts, and gate 2 pins them to the reports the gates write.

---

## 1. The two upstream sources, and how they are pinned

### 1.1 HerpesDRG, the phenotype catalogue

| | |
| --- | --- |
| Repository | `https://github.com/ojcharles/herpesdrg-db` |
| Commit pinned | `22fc18676a1ea49cd6d7cd1c3280db210a7580e6` |
| Permalink | `https://raw.githubusercontent.com/ojcharles/herpesdrg-db/22fc18676a1ea49cd6d7cd1c3280db210a7580e6/herpesdrg-db.tsv` |
| Retrieved (UTC) | `2026-11-01T19:30:05Z` |
| MD5 of the file retrieved | `d78ad69a5879d854a2d1b22a2698ae46` |
| Licence | MIT |
| Citation | Charles OJ, Venturini C, Goldstein RA, Breuer J. HerpesDRG. *BMC Bioinformatics* 2024. doi:10.1186/s12859-024-05885-5 |

The commit hash and the MD5 are both load-bearing. HerpesDRG is a live
repository: without the hash there is no way to say which version of the
catalogue produced these numbers, and without the MD5 there is no way to
confirm that the file behind the hash is the file that was read. Only entries
with `status == "A"` are used.

Check it before anything else:

```
python -c "import hashlib;print(hashlib.md5(open('data/raw/herpesdrg-db.tsv','rb').read()).hexdigest())"
```

### 1.2 Dähne et al. 2025, the second catalogue

Supplied as files rather than re-downloaded, so there is no retrieval
timestamp to record. Dähne T, Jaki L, Gosert R, Fuchs J, Krumbholz A, Nägele K,
Pletz MW, Khanna N, Leuzinger K, Panning M. *Clin Microbiol Infect.*
2025;31(9):1484–1490. doi:10.1016/j.cmi.2025.04.046, CC BY 4.0. Both catalogues
use strain 17 `NC_001806` for HSV-1 and HG52 `NC_001798` for HSV-2, which is
what makes the positions directly comparable with no remapping.

`data/raw/PROVENANCE.md` carries the full reading notes for this source,
including one unresolved discrepancy in its HSV-2 TK row count, and the reason
its labels are a second curation rather than an independent gold standard.

### 1.3 GenBank, the population sample

Both queries were frozen on **2026-11-01**, before any result was seen.

| | HSV-1 | HSV-2 |
| --- | --- | --- |
| Taxon | 10298 | 10310 |
| Query term | `txid10298[Organism:exp] AND 140000:200000[SLEN]` | `txid10310[Organism:exp] AND 140000:200000[SLEN]` |
| Queried (UTC) | `2026-11-01T20:02:36+00:00` | `2026-11-01T20:07:23+00:00` |
| Records returned | 597 | 546 |

1,143 records in total. The length band is the inclusion criterion that was
fixed before retrieval; `reports/phase4/requery_check.json` reports what
relaxing it would add, so that the decision can be audited rather than taken
on trust.

### 1.4 Publication years, for the temporal holdout

89 DOIs resolved against `api.crossref.org`, retrieved `2026-11-02T12:05:45Z`,
cached in `data/raw/doi_years.json`. The cache is what the temporal split
reads, so the split does not depend on Crossref still answering the same way.

---

## 2. The re-query check

The frozen queries were re-run **thirty-three days after the freeze** to
establish that the sample had not moved underneath the analysis.

| | Frozen | Now | Delta |
| --- | --- | --- | --- |
| HSV-1 | 597 | 597 | 0 |
| HSV-2 | 546 | 546 | 0 |

Checked at `2026-12-04T20:06:44.130359+00:00`. Both queries unchanged.
`reports/phase4/requery_check.json` also records the context counts that make
the length band legible: 10,865 HSV-1 and 8,955 HSV-2 records at any length,
of which 10,230 and 8,377 are under 10 kb, and 21 HSV-1 and 31 HSV-2 in the
relaxed 100–140 kb band.

---

## 3. Every timestamp in the project, in one place

| What | When (UTC) | Recorded in |
| --- | --- | --- |
| Pre-declaration fixed | before retrieval | `reports/phase4/PRE_DECLARATION.md` |
| HerpesDRG retrieved | `2026-11-01T19:30:05Z` | `data/raw/PROVENANCE.md` |
| GenBank HSV-1 queried | `2026-11-01T20:02:36+00:00` | `reports/phase4/release_summary.json` |
| GenBank HSV-2 queried | `2026-11-01T20:07:23+00:00` | `reports/phase4/release_summary.json` |
| Crossref years retrieved | `2026-11-02T12:05:45Z` | `data/raw/doi_years.json` |
| Queries re-checked | `2026-12-04T20:06:44.130359+00:00` | `reports/phase4/requery_check.json` |

The pre-declaration's precedence over data acquisition is asserted by file
timestamp only. That is the weakest link in the chain and the paper says so:
it is not a cryptographic commitment, and a reader who needs one should treat
the fourth aim's negative result as reported rather than as pre-registered.

---

## 4. The released artefacts and their digests

Written by `scripts/p4_03_release.py` into `reports/phase4/release_summary.json`.

| File | SHA-256 | Bytes | Rows |
| --- | --- | --- | --- |
| `data/release/accession_list.tsv` | `db7e78cd680af262613f5e86eb9322a4942449759100c2d7c2a1993b88dde4e6` | 184,622 | 1,143 |
| `data/release/master_variant_table.tsv` | `11b500f872825a892c19641caa6a98b160a75f28ca89be33867e1a99806a270f` | 194,271 | 1,263 |
| `data/release/reclassification_table.tsv` | `257dc4d657ee00496681edaebde9256dc15fb591697b139543234026de0d91e6` | 90,953 | 644 |

Two further release tables are written by stages that run after the release
stage, so they carry no digest: `tier_provenance_table.tsv` (119 rows) and
`primary_reference_table.tsv` (168 rows). `data/release/DATA_DICTIONARY.md`
gives their columns and row counts.

### How the 1,143 became 599

| Fate | n |
| --- | --- |
| Analysed | 599 |
| Excluded, downstream filter | 286 |
| Excluded, no CDS extracted | 168 |
| Excluded, laboratory strain | 30 |
| Excluded, CDS quality control | 28 |
| Excluded, patient duplicate | 18 |
| Excluded, non-human host | 14 |

Sequence identity alone cannot establish that two submissions came from
different patients, so the 599 are retained accessions rather than
demonstrably independent isolates, and the paper counts them as accessions.

---

## 5. Re-running it

One seed, `20261102`, is used everywhere a seed is used. The environment the
committed figures re-derive under:

| | |
| --- | --- |
| Python | 3.11.8 |
| numpy | 2.4.6 |
| pandas | 3.0.5 |
| scikit-learn | 1.9.0 |
| scipy | 1.17.1 |
| biopython | 1.88 |
| torch | 2.5.1+cu121 |
| matplotlib | 3.11.1 |

There is no lock file in the repository, so these are the versions present
rather than versions the pipeline pins. Treat a different scikit-learn as the
first thing to check if a model figure moves.

The 30 stages, in the order `scripts/run_all.py` runs them:

```
p0  phase0_audit.py
p1  p1_01_fetch.py            p1_02_gate2.py         p1_03_extract.py
    p1_04_frequencies.py      p1_05_msa_check.py
p2  p2_01_reclassification.py p2_02_selection.py     p2_03_hp_baseline.py
    p2_04_selection_msa_check.py
p3  p3_01_esm.py              p3_02_structure.py     p3_03_dataset.py
    p3_04_baselines.py        p3_05_audit.py         p3_06_gate4.py
    p3_07_buffered_cv.py      p3_08_tier_provenance.py
p4  p4_01_metrics.py          p4_02_circularity_gap.py p4_03_release.py
    p4_04_cross_virus.py      p4_06_doi_years.py     p4_07_temporal.py
    p4_12_temporal_leak.py    p4_08_figures.py       p4_09_requery_check.py
    p4_10_primary_refs.py     p4_11_reconcile_paper.py p4_05_verify.py
```

`p4_03_release.py` runs before `p4_10_primary_refs.py`, which is why
`primary_reference_table.tsv` has no digest in the release summary.

```
python scripts/run_all.py --from p4
git status --short
```

A clean tree means the phase 4 metrics re-derived. `--from p2` re-derives the
population work and takes about two hours. Phases 0 and 1 need network access
and will not reproduce the frozen sample if GenBank has moved, which is what
the re-query check in section 2 exists to detect.

---

## 6. What does not reproduce digit for digit

One thing, and it is disclosed in the paper's Section 2.4 rather than here.
The codon-aware aligner breaks ties non-deterministically on the shortest and
most gap-rich of the eight virus–gene sets: HSV-2 UL23 returns 467 or 474
columns on different calls within one process, while the other seven reproduce
their column count exactly. The figures reported are those of the committed
run. Nothing in the paper's conclusions turns on them — the alignment
sensitivity check moves no catalogued entry, and its largest frequency shift
anywhere is 0.0137, in HSV-2 UL23 T270P.

---

## 7. Commits, timestamps and locations: what goes where

Three kinds of identifier get confused with one another, so they are separated
here. This is also the answer to whether the paper should carry them.

**In the paper, and they belong there.** The HerpesDRG commit hash, its MD5 and
its retrieval timestamp; the two frozen GenBank query strings with their
timestamps and counts; the re-query date and its zero delta; and the paths of
the released artefacts inside the release. These identify *the data the study
read*. A reader cannot reproduce the study without them, and an upstream source
that is a live repository cannot be cited any other way. Methods sections carry
exactly this, and Section 2.1 of the paper does.

**Here, and not in the paper.** The SHA-256 digests, byte counts and row counts
of the released tables. The paper points at `release_summary.json` and says
what it records, which is the right depth for prose: three 64-character digests
restated in a paragraph would be unreadable and would be one more place to
drift. They are in section 4 above and in the release summary itself.

**Nowhere, deliberately: this repository's own commit hashes.** A paper cannot
cite the commit that contains it, and a bare hash is useless without the
repository URL, which is still unresolved — see the open items below. When the
repository is deposited, the archive's own DOI becomes the citable identifier
and goes in the Declarations; the commit hash is then recoverable from the
archive and does not need to be printed. Until then, the honest statement is
the one the paper makes: the artefacts are released with the manuscript and
their digests are deposited alongside them.

**Still open, and not inventable.** The repository URL, the archive DOI, the
corresponding author, the ORCIDs, and the `[Author 1]`–`[Author 3]`
contribution placeholders in the Declarations. Each needs a decision from the
authors, and none has been guessed at anywhere in the repository.

The first two have a reserved slot in the paper: the opening sentence of its
Data and code availability section reads `[REPOSITORY URL]` and
`[ARCHIVE DOI]`, and every path the Declarations and Table 22 give is relative
to that repository's root. So resolving them means editing two files, this one
and `reports/phase4/PAPER.md`. Gate 1 matches those slots by shape rather than
by value, so filling them in does not fail it, while deleting or half-filling
one does.
