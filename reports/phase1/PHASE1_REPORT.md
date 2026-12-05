# Phase 1 report — dataset construction

**Date:** 2026-11-02
**Accession lists frozen:** HSV-1 2026-11-01T20:02:36Z (597), HSV-2 2026-11-01T20:07:23Z (546)
**Reproduce with:** `p1_01_fetch.py` → `p1_02_gate2.py` → `p1_03_extract.py` → `p1_04_frequencies.py`

---

## Verdict

**Gate 2 passed at 100%. The frequency table is built, and it already shows the
effect the project was designed to measure.**

Of 644 labelled substitutions, 130 are observed in circulating virus. Eleven sit
at frequencies above 50%, fifteen more between 10% and 50%. Meanwhile the
mutations with large experimentally measured fold changes are rare, as they
should be. That contrast is the paper.

---

## Gate 2 — coordinate verification

| Gene | Match | Total | Rate |
| --- | --- | --- | --- |
| HSV-1 UL23 | 225 | 225 | 100% |
| HSV-1 UL30 | 277 | 277 | 100% |
| HSV-1 UL5 | 13 | 13 | 100% |
| HSV-1 UL52 | 7 | 7 | 100% |
| HSV-2 UL23 | 40 | 40 | 100% |
| HSV-2 UL30 | 76 | 76 | 100% |
| HSV-2 UL5 | 5 | 5 | 100% |
| **Total** | **643** | **643** | **100%** |

Threshold was 95%. Every reference residue named in a HerpesDRG label matches
the residue at that position in the NCBI reference protein. Reference lengths
resolved correctly (HSV-1 thymidine kinase 376 aa, polymerase 1235 aa), which
confirms the gene matcher selected the intended CDS rather than a paralog.

The single HSV-1 UL29 label has no reference protein in the target set and is
excluded from the denominator rather than counted as a failure.

### What this 100% does and does not guarantee

Gate 2 verifies one thing: that the reference residue a catalogue entry names
matches the reference protein at the position it names. That is worth checking —
it is what catches a gene matched to a paralog, or coordinates taken against a
different strain — but it is a test of **internal consistency, not of fidelity
to the source paper**, and the distinction matters more than the headline figure
suggests.

An independently published audit of the Sauerbrei dataset (the curation
HerpesDRG partly descends from) lists on the order of 130 corrections, and the
most common reason by far is *"does not contain reported mutation"* — the cited
paper does not report the variant attributed to it. No coordinate check can
detect that. Two concrete cases from that audit passed this gate:

| Entry | Gate 2 verdict | Independent audit |
| --- | --- | --- |
| HSV-1 UL23 `L139V` | match (reference has L at 139) | position corrected to 138 |
| HSV-1 UL30 `A164T` | match (reference has A at 164) | replaced by `F164L`, different PMID |

Both are internally consistent and both are flagged as wrong. An off-by-one
that lands on a residue of the same identity is invisible here, as is any entry
mis-transcribed from its source but self-consistent.

So the honest wording for the paper is that coordinate verification passed
completely, and that it bounds one class of error only. Source-fidelity errors
in these catalogues are real, documented, and not addressed by this gate.
HerpesDRG is not uniformly affected — it already carries the corrected `P1124H`
and `W781V` forms while retaining the uncorrected `L139V` and `A164T` — so the
two curations have diverged rather than one simply inheriting the other.

---

## Dataset construction

| Stage | HSV-1 | HSV-2 | Total |
| --- | --- | --- | --- |
| Accessions in frozen list | 597 | 546 | 1,143 |
| Records returning any CDS | — | — | 975 |
| Records with at least one target gene | — | — | 943 |
| **Isolates retained after filtering** | — | — | **599** |

### Where the records went

**168 records return no coding sequences at all.** These are unannotated
submissions, and several are patent filings (`FV537006`–`FV537013`, `CS176883`)
rather than clinical or epidemiological isolates. Correctly excluded.

**A further 32 records carry CDS annotation but not for the target genes.**
At least one target gene is annotated in 943 records; the remainder annotate
only part of the genome.

**An earlier version of this report put that second figure at 244, and it was a
defect in this pipeline rather than a property of GenBank.** The gene matcher
required either a descriptive product name ("thymidine kinase") or a `[gene=]`
qualifier, and a large minority of submissions give the product as the bare
locus name — `[protein=UL23]` with no gene qualifier at all. Those records were
discarded as carrying no target gene when they were entirely unambiguous.
Recovering them added 243 records, of which 148 survive quality control and
de-duplication; the isolate count went from 451 to 599, and HSV-2 benefited
most. The repair matches the exact locus name only, because a substring test
would let UL5 capture UL50 through UL56 — six unrelated genes that between them
appear in nearly every record. `scripts/test_match_gene.py` covers both failure
directions, too strict and too loose, and runs standalone.

The corrected version of the point still holds, in weaker form: **the effective
population denominator is 943 genomes, not the 1,143 that a length-filtered NCBI
query returns**, and 599 after quality control and de-duplication. Anyone
quoting the raw genome count as a denominator is overstating their usable sample
by close to a factor of two.

### De-duplication and exclusion

| Level | Removed |
| --- | --- |
| Identical target-gene sequence | 281 |
| Laboratory-adapted strain | 27 |
| **Same patient, serial sample** | **18** |
| Non-human host | 13 |
| Serial sample, same strain name | 5 |
| Within-study near-duplicate | 0 |

The patient level was added after Phase 3, when checking HSV-1 UL23 R222C
showed that 15 of its 19 carriers came from one submission and that their strain
names (`10-6-1`, `10-6-2`, `10-7-1`, `10-11-3`) encode one patient sampled
repeatedly. Collapsing identical sequences and identical strain names does not
catch that, so a single heavily sampled patient could create an apparently
polymorphic allele.

The grouping is inferred from a naming convention rather than stated by
submitters, so every collapse is written to `data/interim/patient_collapse.tsv`
and remains auditable. Eighteen isolates across five patients were removed
(patient 10 contributed 10, patient 914 four).

**The first version of this rule was wrong and over-collapsed badly.** It read
strain names like `2007-22031` and `2009-13458` as patient-visit identifiers
when they are year-accession identifiers, merging 29 independent HSV-2 isolates
into 3 — a worse distortion than the under-collapse it was fixing. The rule now
also requires that the prefix is not a four-digit year and that the trailing
segments are short, two independent checks on the same distinction. HSV-2 counts
returned to exactly their pre-fix values, which is how the over-collapse was
confirmed gone.

Non-human-host exclusion was added after the Phase 2 selection analysis
surfaced it (see below). Frequencies are claims about virus circulating in
humans, so an isolate recorded from another host does not belong in the
denominator. Records with a blank host field are kept, since most unannotated
submissions are human.

Laboratory strains caught include strain 17 (11 records), KOS (6), McKrae, F,
HG52 and MS. These are passaged stocks circulated between laboratories, not
independent natural isolates, and leaving them in would have inflated the
apparent frequency of whatever alleles they happen to carry.

The within-study level removed nothing, because identical sequences had already
been collapsed at level 1. Study linkage was resolved for 845 of 1,143 records
via PubMed ID or BioProject.

### Sequences per gene after QC

| | UL23 | UL30 | UL5 | UL52 |
| --- | --- | --- | --- | --- |
| HSV-1 | 239 | 300 | 251 | 299 |
| HSV-2 | 160 | 253 | 247 | 225 |

QC rejects sequences for ambiguous residues above 2%, length deviation beyond
10%, frame errors, and amino-acid divergence from the reference above 5%.

The divergence filter was added in Phase 2 after two HSV-2 records
(`KU310662`, `KU310667`) were found to carry 118 and 109 amino-acid differences
in UL23 — 31% divergence — while sitting inside the 10% length tolerance.
Within-species divergence in these genes is well under 2%, so 5% is generous
and removes only genuine outliers.

---

## Allele frequencies

747 variant rows across 7,114 reference positions, after the divergence filter
and the patient-level collapse.

**68% of variant rows are singletons** — observed in exactly one isolate. At
these sample sizes a singleton is indistinguishable from a sequencing or
assembly error, so headline claims apply a minimum count of two. The singleton
set is retained in the table and flagged, not deleted.

---

## The central result, arriving early

### Nineteen positions where the reference carries the minority allele

HSV-1 UL23 4 · HSV-1 UL30 3 · HSV-1 UL5 4 · HSV-1 UL52 2 · HSV-2 UL23 1 ·
HSV-2 UL30 3 · HSV-2 UL52 2.

At these positions the "mutation" recorded in the catalogue is what almost all
circulating virus carries, and the reference strain is the outlier. Eleven
labelled variants fall here. The most extreme is **HSV-1 UL23 A265T at 97.9%**
(234 of 239 isolates). An annotation that applies to 98% of circulating virus
carries no clinical information.

### Labelled variants by population frequency

| Band | Labelled variants |
| --- | --- |
| Above 50% — reference is the minority allele | 11 |
| 10% to 50% — common natural polymorphism | 15 |
| 1% to 10% | 40 |
| Below 1% | 62 |

The 10–50% band is the more interesting of the two upper bands. These are not
reference artefacts; they are genuinely polymorphic positions where a
substitution catalogued as resistance-associated is carried by a substantial
minority of ordinary isolates.

### Tier A mutations — the cases with experimental phenotypes

These carry engineered, phenotyped fold changes, so frequency and phenotype can
be read together.

| Variant | Frequency | Max fold change | Reading |
| --- | --- | --- | --- |
| HSV-2 UL23 G39E | 0.794 | 2.4× | Majority allele, mild measured resistance. The strongest single reclassification candidate |
| HSV-1 UL30 P920S | 0.233 | 1.05× | Common polymorphism, no resistance. Correctly a negative |
| HSV-1 UL23 R41H | 0.051 | 2.3× | Borderline on both axes |
| HSV-1 UL30 L802F | 0.007 | 7.4× | Genuine resistance, appropriately rare |
| HSV-1 UL30 T821M | 0.003 | 6.25× | Genuine resistance, appropriately rare |
| **HSV-1 UL30 S724N** | **0.003** | **72×** | High-level resistance, one isolate in 300 |

**The pattern holds in the right direction.** Mutations with large measured
fold changes are rare in circulating virus; the catalogued entries that are
common have small or absent measured effects. That is exactly what should
happen if the catalogue is a mixture of genuine resistance determinants and
misclassified natural variation — and it is the first direct evidence for the
project's premise.

---

## Two limitations that must be reported

### Treatment-exposure stratification is not possible from metadata

The protocol specified reporting frequencies stratified by a treatment-naive
proxy. **Zero of 1,143 records could be classified as treatment-associated.**
GenBank source features for HSV genomes essentially never record antiviral
exposure: strain is populated for 738 records, host for 978, geographic
location for 709, collection date for 490 — but treatment history for none.

The stratification therefore cannot be done, and claiming it would be false.
What partly substitutes is the decision taken in Phase 0 to exclude targeted
single-gene amplicons from the denominator. Those submissions are the ones
enriched for treatment failure, and they are not in this dataset. Complete
genomes are predominantly submitted from epidemiological and phylogenetic
studies rather than from resistance testing.

The honest wording for the paper: frequencies are estimates **in sequenced
complete genomes**, which are not a random sample of infections and whose
treatment history is unknown.

### Reference-anchored pairwise alignment, not a multiple alignment

Each isolate protein is aligned pairwise to the reference with BLOSUM62, affine
gaps, and free terminal gaps so partial CDS are not penalised. Within a species
the sequences are closely related — median identity to the per-gene consensus
runs from 99.5% to 99.9%, and the least similar full-length isolate in any gene
is still 97.3% — so this recovers the same columns an MSA would while mapping
every residue directly onto a reference coordinate, which is the property that
matters here, because the labels are indexed against that same reference.

This is a design choice, not a constraint. An earlier version of this section
said no MAFFT, MUSCLE or BLAST was available on the analysis machine; that was
wrong, and it has been removed rather than quietly softened. A progressive
multiple aligner installs as a Python extension (`pyfamsa`) and needs no
external binary.

**The choice is tested rather than argued.** `p1_05_msa_check.py` builds a
codon-aware multiple alignment over the same data and compares the two schemes
variant by variant: the MSA recovers all 747 pairwise variants, loses none,
adds five single-isolate variants, moves 21 in count or coverage with a largest
frequency shift of 0.0137, and changes no catalogued entry. See
`reports/phase4/msa_sensitivity.json`.

**The selection analysis was checked separately.** Phase 2 was built on the
same pairwise path, and an earlier version of this section called a codon-aware
MSA "a real dependency, not an optional refinement" for it without that ever
being acted on. It has now been acted on. The selection estimates were tested against the same alternative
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

---

## Bugs found and fixed during this phase

Recorded because each produced a pipeline that ran cleanly and silently
produced wrong output.

1. **Metadata parsing returned nothing.** Truncated GenBank records print
   `source          1` with no `a..b` range, so a regex expecting a range
   matched nothing. All source qualifiers came back empty while the script
   reported success. Caught because de-duplication removed zero laboratory
   strains, which is not credible for HSV.
2. **UL8 could be captured as UL5.** The protein-name pattern `dna helicase`
   matched "DNA helicase/primase complex-associated protein", which is UL8.
   Patterns now require the full subunit name, and the ambiguous bare
   "helicase-primase subunit" is left unmatched rather than guessed.
3. **"Variable positions" counted covered positions.** A summary statistic
   reported every covered position as variable. The underlying table was
   correct; only the summary was wrong.
4. **The gene matcher was too strict, and the cost was 243 accessions.** It
   required a descriptive product name or a `[gene=]` qualifier, so records
   giving the product as the bare locus name — `[protein=UL23]`, no gene
   qualifier — were discarded as carrying no target gene. This is the mirror
   image of bug 2: the fix for over-capture was applied as a general rule and
   over-shot. Nothing failed; the pipeline simply reported a smaller population
   than the data supported, and the report rationalised the shortfall as
   incomplete GenBank annotation. Isolates went 451 → 599 on repair. The lesson
   is that a matcher's two failure directions need testing together, which is
   what `scripts/test_match_gene.py` now does — and that a number which can be
   explained away is the most dangerous kind.

---

## Files produced

| Path | Contents |
| --- | --- |
| `data/raw/accessions/*.json` | Frozen accession lists with query terms and dates |
| `data/raw/reference/*.faa` | Reference proteins for the four target genes |
| `data/interim/isolate_metadata.tsv` | Per-accession strain, host, location, date, study |
| `data/interim/cds_qc.tsv` | Per-sequence QC verdict and flags |
| `data/interim/patient_collapse.tsv` | Every inferred same-patient collapse, auditable |
| `data/processed/genes/*.faa` | QC-passed, de-duplicated protein sequences |
| `data/processed/gate2_coordinate_check.tsv` | Per-label coordinate verdict |
| `data/processed/allele_frequencies.tsv` | 747 variants with Wilson intervals |
| `reports/phase1/*.json` | Machine-readable summaries |

---

## Phase 2 entry conditions

Gate 3 asks whether any labelled variant exceeds 1% in naive isolates. **It does
— 61 of them.** The paper does not become a confirmation study. Phase 2 proceeds
to the reclassification table, the UL23/UL30 selection contrast, and the
helicase-primase baseline.
