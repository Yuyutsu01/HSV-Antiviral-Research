# Population Frequencies of Catalogued Herpes Simplex Virus Antiviral Resistance Mutations: A Reclassification Atlas and a Bounded Test of Structure-Based Phenotype Prediction

Dr Amita Jain¹  Dr Preeti Gupta²  Priyanka Agrawal³

¹˒²˒³ Department of Computer Science & Engineering, Prestige Institute of Engineering, Management and Research, Indore, India

---

## Abstract

Catalogues of herpes simplex virus (HSV) antiviral resistance mutations are
assembled from case reports and phenotyping studies, and they record that a
substitution was recovered from a resistant isolate rather than how often it
occurs in circulating virus generally. Without that denominator, a natural
polymorphism and a resistance determinant cannot be told apart. We assembled
allele frequencies for the catalogued substitutions of thymidine kinase (UL23),
DNA polymerase (UL30), helicase (UL5) and primase (UL52) from 599 curated
public genomes, and used them to re-read the catalogue. Of the 644 catalogued
substitutions, 643 lie in those four genes; 128 are present in circulating
virus and 515 were sought and not found, the remaining one lying outside the
aligned genes and so unassessed. Eleven are the majority allele, so the
reference sequence carries the minority residue there, and a further fifteen
exceed 10%. Seven entries meet our criteria for reclassification as
polymorphisms, and 41 lie between 1% and 50% yet carry no measured fold change
in the catalogue, which makes them an immediate priority for assay work. Three
substitutions initially resembled circulating resistance alleles; two are
artefacts of per-submission contribution, and the third is a multi-study 5%
polymorphism rejected on drug mechanism. Among the 241 substitutions carrying a
numeric phenotype, none exceeding 5% frequency exceeded 2.4-fold resistance, so
no common strongly resistant allele is present in this predominantly North
American sample. In HSV-1, thymidine kinase was under substantially weaker
purifying selection than polymerase (pN/pS 0.371 versus 0.173; difference
+0.1980, 95% CI +0.1664 to +0.2361, higher in 100% of bootstrap resamples). None
of the 251 HSV-1 UL5 and 299 HSV-1 UL52 sequences carried a catalogued
helicase–primase substitution, recording a pre-therapeutic baseline of
effectively zero before pritelivir and amenamevir enter wide use. Finally,
ligand distance and solvent accessibility ranked the two-fold resistant class
far better than population frequency did (average precision 0.916 versus 0.748
against a 0.731 no-skill floor), but the signal is concentrated in thymidine
kinase (0.988) and absent for helicase (0.583) and primase (0.444); only for
primase is the active site demonstrably unresolved. The best-ranking model
reached a Matthews correlation of just 0.15 at the pre-declared two-fold
threshold, and no model exceeded 0.31 on the 119 variants that carry engineered
evidence. Good ranking did not translate into usable decisions.

**Keywords:** herpes simplex virus; antiviral resistance; allele frequency;
thymidine kinase; DNA polymerase; helicase–primase; aciclovir; pritelivir;
variant interpretation

---

## 1. Introduction

A resistance catalogue is a record of what was looked for and found, not of
what is common. Entries reach it by two routes: a substitution sequenced from a
clinical isolate, whether that isolate came from a treatment failure or from a
polymorphism survey, and a substitution engineered or selected in the
laboratory and phenotyped there. Of the 644 substitutions examined here, 445
have a clinical isolate as their strongest evidence and 199 do not; of those
445, only 70 carry any value above the two-fold threshold or any qualitative
resistance call. Neither route establishes how frequently the same substitution
occurs in the unselected virus that public genome submissions represent.

That omission has measurable consequences. Among the catalogued herpes simplex
virus (HSV) entries examined here, eleven substitutions turn out to be the
commonest residue at their position in circulating virus. For those eleven the
catalogue has recorded a property of the chosen reference sequence rather than
a property of the virus. The catalogue is largely candid about it: ten of the
eleven carry only polymorphism calls or a fold change of one, and just one,
HSV-2 UL23 G39E, carries a value above the two-fold threshold — 2.4-fold
against penciclovir. The exposure is therefore not that the catalogue asserts
resistance for them, but that presence in a catalogue is read as a resistance
call: a laboratory or a tool that matches a substitution to an entry without
reading that entry's own phenotype would be reporting the reference.

The gap has persisted because the two kinds of evidence are held in different
places and are produced by different communities. Phenotypes live in the
primary virological literature and in curated genotyping resources such as
HerpesDRG [1] and in recent comprehensive updates of the resistance-mutation
literature [2]. Population allele frequencies require assembling, curating and
aligning public genome submissions, de-duplicating them as far as sequence
identity and submission metadata allow, and estimating frequencies with
intervals that behave at small counts. Neither task is neglected through
carelessness; they are simply separate, and the second is the one undertaken
here.

The problem is becoming more urgent rather than less. Aciclovir and its
congeners have been in use for four decades, and resistance in
immunocompromised patients is well described [3]. The helicase–primase
inhibitors pritelivir [4] and amenamevir [5] are much newer, and the window in which a genuine
pre-therapeutic baseline can still be measured is closing. A baseline
established after wide clinical use is no longer a baseline.

We therefore set four aims. The first is descriptive and is the study's
principal deliverable: supply a population frequency, with an interval and with
ascertainment diagnostics, for every catalogued single-residue substitution in
the four genes that carry almost all catalogued HSV resistance, and
recontextualise the catalogue accordingly. The second is to test whether
thymidine kinase, which is dispensable for replication in culture, is under
detectably weaker purifying selection than DNA polymerase, which is not — a
population-genetic explanation for why thymidine kinase accumulates catalogued
substitutions so much more densely: 225 across the 376 residues of HSV-1
thymidine kinase, against 277 across the 1,235 of HSV-1 polymerase. The third
is to establish the helicase–primase baseline while it can still be
established. The fourth asks a question that the first three make answerable:
does population frequency predict measured resistance, and if not, what does?

The fourth aim is reported with its boundaries intact. We find that structural
context ranks the two-fold resistant class well, that the ranking is strongest
in thymidine kinase, intermediate in DNA polymerase, and absent in helicase and
primase — of which only primase lacks a resolved active site — and that a model
can rank variants well while making no usable decision at the threshold it was
declared against. Those boundaries are as much the result as the headline
number is. The analysis plan, including the primary metric, the two-fold
threshold and the commitment to report a negative fourth-aim result, was fixed
before data acquisition; it was not deposited with a third party, and we do not
describe it as a pre-registration.

---

## 2. Materials and methods

### 2.1 Data sources, frozen at retrieval

Phenotype data were taken from HerpesDRG [1], pinned at commit `22fc186`
(retrieved 2026-11-01T19:30:05Z, MD5 `d78ad69a…`), restricted to active entries
(`status == "A"`). Sequence data were GenBank nucleotide records for taxa 10298
(HSV-1) and 10310 (HSV-2) restricted to 140–200 kb, queried 2026-11-01T20:02:36Z
and 2026-11-01T20:07:23Z respectively. The length restriction selects complete
genomes and deliberately excludes targeted single-gene amplicons, which are
submitted disproportionately after treatment failure and would bias a frequency
denominator towards the outcome under study.

Both sources are frozen at retrieval. The query returned 1,143 accessions, and
all 1,143 are listed in the released accession table **with the fate of each**,
so that an accession absent from the analysis can be distinguished from one that
was never retrieved.

**The freeze is not the reason the denominator is small.** Re-running both
queries unchanged on 2026-12-04, thirty-three days after the freeze, returns
597 HSV-1 and 546 HSV-2 records — identical to the frozen counts
(`reports/phase4/requery_check.json`, produced by
`scripts/p4_09_requery_check.py`). No complete HSV genome in this length range
has been deposited in the interval, which is the expected behaviour of a base
that grows in submission bursts rather than continuously.

The apparent abundance of HSV sequence is almost entirely targeted amplicons.
GenBank holds 10,865 HSV-1 and 8,955 HSV-2 nucleotide records at any length, but
10,230 and 8,377 of those respectively — 94% — are shorter than 10 kb, and 1,010
HSV-1 and 288 HSV-2 of the short records are thymidine-kinase amplicons
specifically. That is the population this design excludes on purpose: a
substitution frequency computed over sequences submitted because a patient
failed therapy estimates the wrong quantity, and would do so in the direction
that makes the catalogue look confirmed.

Relaxing the lower length bound from 140 kb to 100 kb would add 52 further
records, of which 34 annotate at least one target gene (21 HSV-1, and 13 of the
31 HSV-2). Against 599 retained accessions that is at most a 6% increase before
quality control and de-duplication, bought by admitting incomplete genomes and
by changing an inclusion criterion after the results were seen. We report the
figure rather than take it: the bound was fixed before retrieval, and the
submission clustering documented in Section 2.2 and Section 5 is not a problem
that 34 additional genomes would solve.

### 2.2 Curation to the retained accessions

Table 1: Curation cascade from retrieved accessions to the retained set

| Fate | n |
| --- | --- |
| Analysed | **599** |
| Duplicate of an isolate already counted | 286 |
| No coding sequence extracted | 168 |
| Laboratory-adapted strain | 30 |
| Every extracted target gene failed quality control | 28 |
| Serial isolate from an already-represented patient | 18 |
| Non-human host | 14 |

Table 1 assigns each accession a single **terminal** fate, reconstructed by
replaying the filters against the intermediate tables rather than logged at the
moment of exclusion, which is how the released accession table records it; a
record meeting two filters is attributed to whichever the reconstruction checks
first.

The pipeline applies the laboratory-strain and host filters **before**
de-duplication, not after. Of the 943 accessions with a passing coding
sequence, 27 are removed as laboratory-adapted strains and 13 as non-human-host
records, and de-duplication then operates at three levels — identical sequence
across all four target genes, strain name, and patient — removing 281, 5 and
18, which leaves 599. All 544 excluded accessions therefore decompose as 169
with no target-gene annotation, 31 whose every extracted gene failed quality
control, and those 27, 13, 281, 5 and 18.

Table 1 differs from that tally in exactly four records, each of them an
accession meeting two filters. Two laboratory strains and one non-human-host
record whose extracted genes all failed quality control are counted under
strain and host rather than under quality control, which is why Table 1 shows
28 rather than 31; and one laboratory strain yields no coding sequence at all,
which is why it shows 168 rather than 169. Neither decomposition is a
correction of the other, and reporting only one of them is what makes the
arithmetic appear not to close.

Two intermediate denominators are worth stating because they are easy to
conflate. Of the 1,143 retrieved, **974 yield at least one target-gene coding
sequence** — the 1,143 less 169 whose annotation yields none, of which 168
carry that as their terminal fate in Table 1 while one is recorded instead as a
laboratory strain, because that filter is checked first — and **943 of those
974 have at least one coding sequence passing quality control**. The effective
population denominator is therefore 943 genomes rather than the 1,143 a
length-filtered query returns, and 599 after de-duplication and the strain and
host filters: anyone quoting the raw retrieval count as a denominator
overstates the usable sample by close to a factor of two. Sequence identity
alone cannot establish that two submissions came from different patients, so
these are retained accessions rather than demonstrably independent isolates.
Per-gene sequence counts are 239–300 for HSV-1 and 160–253 for HSV-2;
per-position coverage runs lower, 239–300 and 143–253, because not every
sequence covers every position.

A country of origin is recorded for 417 of the 599 retained accessions, and the
recorded origins are not a sample of circulating HSV in any useful sense
(Table 2).

Table 2: Geographic and clinical-source composition of the 599 retained accessions

| Origin | HSV-1 | HSV-2 | Total | % of those recorded |
| --- | --- | --- | --- | --- |
| United States | 128 | 222 | **350** | 83.9% |
| Africa (9 countries) | 13 | 20 | 33 | 7.9% |
| Asia (4 countries) | 11 | 5 | 16 | 3.8% |
| South America (2 countries) | 1 | 12 | 13 | 3.1% |
| Europe (3 countries) | 4 | 1 | 5 | 1.2% |
| **Not recorded** | 152 | 30 | **182** | — |

Five of every six accessions with a recorded origin are from one country, and the
gap in recording is itself asymmetric: origin is absent for 152 of 309 HSV-1
accessions but only 30 of 290 HSV-2. No continent outside North America
contributes more than 33 accessions, and 16 of the 19 countries represented
contribute fewer than ten accessions each. Origins are counted as GenBank
annotates them, with sub-national detail dropped to the country; one record
annotated `USSR` is counted under Russia, which is the only such merge.

Clinical source is characterised far less well. The GenBank `isolation_source`
qualifier is populated for only **56 of 599** records, and 44 of those 56 are
ocular — corneal, conjunctival or eyelid isolates from a small number of
ophthalmic submissions — against 2 genital, 4 oral, throat or cutaneous and 6
blood, serum, urine or cerebrospinal fluid. The anatomical site these
frequencies describe is therefore unknown for 91% of the set, and such source
information as exists points at a body site that is not where either virus is
usually sampled.

Both breakdowns are reported because they bound the claim, not because they
rescue it. A frequency in this work is a frequency among retained public
accessions with coverage at that site, predominantly North American and of
unrecorded anatomical origin.

### 2.3 Evidence tiers and the phenotype value

The catalogue holds 951 active HSV records, which collapse to **700 distinct
mutations**; of these, 644 are single-residue substitutions and the remaining
56 are 30 nonsense, 24 indel or frameshift and 2 other variants, which this
work does not analyse. Every count in this paper is over the 644 unless stated
otherwise. A reader recounting distinct mutations directly from the source file
obtains 701, because the six active records for one HSV-1 UL30 entry (A719V)
carry its amino-acid field in two forms: five as `A719V` and one, `mutation_id`
1898, with a leading tab. The pipeline strips surrounding whitespace before
comparison and therefore counts the entry once.

Of those 644, **643 fall in the four analysed genes and one does not**: a
single HSV-1 UL29 entry (P597L, evidence tier A) that no target-gene alignment
covers, so its coverage is zero and no frequency can be estimated for it in
either direction. It is retained in the released reclassification table for
completeness and is the single entry counted below under `not_assessed`, which
the frequency bands and interpretive flags both keep apart from the 515 sought
and not found. It is never a callable site.

Evidence tier is taken from the catalogue's `strain_generation` field, keeping
the strongest available tier per mutation (Table 3). Tier A is the primary set
for anything involving phenotype, because only there is the genotype–phenotype
link experimentally isolated from the rest of the isolate's background.

Table 3: Evidence tiers across the 644 catalogued single-residue substitutions, with the subset reaching the modelling set

| Tier | Definition | n | Reaching the modelling set |
| --- | --- | --- | --- |
| A | Engineered — recombinant BAC or marker transfer | 133 | **119** |
| B | Laboratory-selected | 66 | — |
| C | Clinical isolate | 445 | — |
| **Total** | | **644** | **119** |

Of the 133 tier A substitutions, 119 reach the modelling set: 11 carry a
qualitative call and no numeric fold change — ten a resistance call and one,
HSV-1 UL23 D77N, a polymorphism call — and 3 more are dropped as co-mutations
or for want of a reference protein. That 119 is the primary set throughout
Sections 3.6 to 3.8.

**How the fold change is formed, and the limitation it carries.** A catalogue
entry may hold several phenotype records, from different studies, assays and
drugs. The value used here is the maximum over all of them,

$$\mathrm{FC}(v) \;=\; \max_{r \in \mathcal{R}(v)} \;\; \max_{d \in \mathcal{D}(r)} \mathrm{fc}(r, d), \tag{1}$$

for records $\mathcal{R}(v)$ of variant $v$ and drugs $\mathcal{D}(r)$ tested in
record $r$. Taking the maximum is the conservative choice for the first aim,
whose question is whether a *common* allele could be resistant *under any
reading of the catalogue*; understating a phenotype would manufacture the
reassuring answer. It carries a cost, declared here because it becomes decisive
in Section 3.2: the maximum may come from a drug whose activation does not
involve the mutated gene, in which case it measures assay dispersion rather than
resistance.

**Where the tier and the phenotype value come from.** Two further details of
the aggregation matter for reading the tables of Section 3.1. The tier retained
for a mutation is the strongest across its records, while the fold change of
Equation 1 is the maximum across all records irrespective of tier, so the two
need not come from the same record. Among the seven reclassification candidates
this happens twice: HSV-1 UL23 E43A and I326V are retained at tier B on the
strength of a laboratory-selected record that reports only a qualitative call,
while the 1.3-fold value attached to each comes from a clinical-isolate record.

**It also happens for 17 of the 119 primary labels, and that bears on how
Section 3.6 should be read.** Every one of the 119 has at least one engineered
record — the tier is not in question — but for 17 of them the modelled number
was measured in a weaker background: 12 in a laboratory-selected strain and 5 in
a clinical isolate. The 119 are therefore **tier A entries**, not 119 engineered
measurements, and the phrase used for them in the sections that follow should be
read in that sense. Section 3.8.7 reruns the reported models on labels
recomputed from engineered records alone.
Second, Equation 1 ranges over numeric values only. A record may instead carry
a qualitative call — "Polymorphism" or "Resistant" — and such calls never enter
the fold change. Across the 48 entries examined individually in Section 3.1
there are 126 polymorphism calls and 5 resistant calls, and for 41 of those
entries a qualitative call is the only phenotype on record. All five resistant
calls fall on entries proposed for reclassification; none falls on the 41.

**Primary sources for the entries carried forward.** Phenotype values reach
this work through the catalogue, and a claim about a particular substitution
should be traceable past it. For the 48 entries that Section 3.1 names
individually — the 7 proposed for reclassification and the 41 common but
unphenotyped — every contributing catalogue record was resolved to the paper it
is attributed to, giving **20 distinct primary studies** covering all 48 with
no entry left unattributed. All 20 were confirmed to exist and to match their
recorded title, journal, year and volume through Crossref and PubMed, and are
cited directly in the tables below. Three of the 20 carry free full text; the
remaining 17 are behind subscriptions and were not read, so for those the
phenotype value is the value the catalogue records against that paper. A fourth
free-text study was read while the reference set still included a withdrawn
catalogue record, and left that set with it.

Table 9's three alleles are in the same released table, with their 22 records
and 9 studies, but they are counted apart and are not among the 20: eight of
their studies are additional, and those eight have not been through the
Crossref and PubMed resolution reported above. Section 3.2 cites six of the
eight directly and argues from which drug each record measured; the two behind
R176Q are not cited, because that entry is rejected on ascertainment before its
phenotype is reached.

Where full text was available the recorded values were checked against it: for
HSV-1 UL30 P920S the originating study reports aciclovir, cidofovir and
foscarnet ratios of 1.05, 0.65 and 0.73 against its wild-type recombinant by
plaque reduction, matching the catalogue exactly, and states "the absence of a
phenotype of resistance to all tested drugs" for that mutant. The per-record
trace is released as `data/release/primary_reference_table.tsv`. Section 5
states the residual limitation this leaves.

### 2.4 Alignment, and a sensitivity analysis of the alignment choice

Target coding sequences are identified from GenBank annotation — a gene
qualifier or a descriptive product name — rather than by similarity search
against the reference [6], so that a record contributes a gene only where the
submitter annotated one and no sequence is assigned to a gene by homology alone.
Variant calls are then made against reference-anchored **pairwise** alignment
(Biopython `PairwiseAligner` [7]), scored with BLOSUM62 [8] with free terminal
gaps, which keeps every residue directly comparable to reference coordinates
without a column-mapping step. Many submissions are partial coding sequences,
and free terminal gaps stop them being penalised for starting late or ending
early.

Pairwise alignment decides each insertion or deletion in isolation, using none
of the information in the other two to three hundred sequences that span the
same region, so the choice needs testing rather than asserting. We therefore
rebuilt the entire per-position count from a **codon-aware multiple alignment**
and compared the two.

The multiple alignment follows the standard pal2nal construction: each accession's
coding sequence is translated, the reference protein and all translated proteins
are aligned in a single pass with FAMSA [9] — a progressive multiple aligner of
the same generation as MAFFT [10], used here because it installs as a Python
extension and so leaves no external binary in the reproduction path — and the
codon alignment is induced by expanding each aligned residue back to its own
codon, so that every gap falls on a codon boundary by construction. Residues
are then read from the alignment columns in which the reference carries a
residue, which are the reference coordinates, with the same skips as the
pairwise path. The aligner is run with a UPGMA guide tree on a single thread, which removes thread scheduling as a source of variation but not tie-breaking inside the aligner: seven of the eight virus–gene sets reproduce their column count exactly on repeated calls, while HSV-2 UL23 — the shortest and most gap-rich set — does not, returning 467 or 474 columns on different calls in one process. The figures below are those of the committed run; the HSV-2 UL23 ones are not guaranteed to reproduce digit for digit, and Section 5 states what does and does not turn on them. The induced codon mapping was checked residue by residue across all eight sets and returned **no inconsistencies**.

**The two schemes agree.** The multiple alignment recovers all 747 variants the
pairwise path finds — none is lost — and adds five, each seen in a single
accession: three in HSV-2 UL30 (A1120G, K1121D, H1233A) and two in HSV-2 UL52
(P580R, E581A). Of the 747 shared variants, 21 differ in count or coverage,
and the largest frequency shift anywhere is **0.0137** (HSV-2 UL23 T270P,
5/143 to 3/141); every other shift is at most 0.0054, and most are a single
sequence moving in or out of the coverage denominator at an unchanged
frequency. Twelve of the 21 lie in HSV-2 UL52 between positions 574 and 600, a
single indel-prone stretch where the two schemes place gaps differently, which is
where a multiple alignment should be expected to differ and is the only place it
materially does.

**None of the moved or added variants is catalogued.** No entry in the
reclassification table changes, so no frequency band, no interpretive flag, and
none of the three alleles examined in Section 3.2 is affected, and no result in
this paper depends on the alignment scheme. The pairwise calls are retained as
primary because they are what the pre-declared pipeline specifies; the
comparison is released as `reports/phase4/msa_sensitivity.json`, produced by
`scripts/p1_05_msa_check.py`.

**The selection estimates were tested separately, because they depend on the
alignment in a different way.** A variant call reports an amino-acid change at
a reference position; pN/pS compares whole codons, and it is the protein
alignment that decides which accession's codon sits at which reference position, so
a displaced gap can turn a synonymous difference into a nonsynonymous one. The
agreement above therefore does not carry over on its own. `p2_04_selection_msa_check.py`
re-derives pN/pS with the mapping taken from the codon-aware alignment instead,
importing every piece of the arithmetic from the selection script so that only
the alignment differs; as a control, the same code run with the pairwise
mapping reproduces all eight committed per-gene values exactly.

**All five genes reported as estimates are unchanged.** Three of the four
HSV-1 genes — UL23, UL5 and UL52 — return a bit-identical estimate; HSV-1 UL30
moves by **3×10⁻⁷**, and HSV-2 UL30 by **−0.0014** (0.4907 to 0.4893). The
Aim 2 contrast is identical to four decimal places under both schemes:
**+0.1980, 95% CI +0.1664 to +0.2361, 100% of resamples**. Across all eight
virus–gene sets the multiple-alignment estimate falls inside the pairwise
bootstrap interval, and no gene changes its reliability status.

The one material movement is in a gene that carries no claim. HSV-2 UL23 falls
from 2.4561 to **2.0971**, a shift of −0.3590, which is both the largest effect
anywhere and confined to the gene that fails the reliability rule twice over
(32 pooled synonymous differences against a floor of 50, and a top-five-site
share of 0.79 against a ceiling of 0.60). Under the multiple alignment it
remains unreliable on both counts, so it is reported as flagged in either case.
That the only sensitivity to the alignment appears exactly where the data are
thinnest is what the reliability rule is for. The comparison is released as
`reports/phase2/selection_msa_check.json`.

### 2.5 Frequency estimation and diagnostics for ascertainment

A variant's frequency is its carrier count over the number of sequences with
usable coverage at that position, $\hat{p} = k/n$, reported with a 95% Wilson
score interval [11]. For $z = 1.96$ the interval is

$$
\frac{\hat{p} + \dfrac{z^{2}}{2n}}{1 + \dfrac{z^{2}}{n}}
\;\pm\;
\frac{z}{1 + \dfrac{z^{2}}{n}}
\sqrt{\frac{\hat{p}(1-\hat{p})}{n} + \frac{z^{2}}{4n^{2}}},
\tag{2}
$$

truncated to $[0, 1]$. The Wilson interval is used rather than the Wald interval
$\hat{p} \pm z\sqrt{\hat{p}(1-\hat{p})/n}$ because nearly every frequency here is
small and many are zero, where the Wald interval collapses to zero width at
$\hat{p} = 0$, as the expression above shows directly, and so cannot cover the
parameter at all.

Because a frequency assembled from public submissions can be produced by a
single sequencing effort rather than by the virus population, every catalogued
frequency additionally carries four ascertainment diagnostics. They are
computed for the 128 observed catalogued substitutions and left blank for the
619 observed variants that the master table carries without a catalogue entry:

- `n_studies_carrying` — the number of distinct submissions contributing a carrier;
- `loso_min_freq` — the lowest frequency obtained under leave-one-study-out;
- `max_study_share` — the largest share of carriers coming from one submission;
- `study_dominated` — whether dropping a single study more than halves the
  frequency ($\mathrm{loso\_min} < 0.5\,\hat{p}$, a strict inequality).

These are not supplementary material. A 5% allele drawn entirely from one
submission and a 5% allele seen across five submissions are different claims,
and the released table refuses to state one without the other.

### 2.6 Selection analysis

The ratio of non-synonymous to synonymous variation was estimated by the
Nei–Gojobori counting method [12] with correction for multiple hits by the
Jukes–Cantor formula [13], measured **against the population consensus rather
than against the reference genome**. Using the reference would count every
position at which the reference carries the minority residue as variation, even
though no selection acts there, inflating the estimate by a term that has
nothing to do with constraint.

For a codon $c$, the synonymous and non-synonymous site counts are

$$
S(c) = \sum_{i=1}^{3} \frac{1}{3} \sum_{b \neq c_i}
  \mathbf{1}\left[ \tau(c^{\,i \to b}) = \tau(c) \right],
\qquad N(c) = 3 - S(c),
\tag{3}
$$

where $c^{\,i \to b}$ is $c$ with position $i$ replaced by base $b$ and $\tau$
is the standard genetic code. Each of the three alternative bases at a position
contributes one third of a site, so the three positions sum to 3.

For a pair of aligned codons differing at $m$ positions, the synonymous and
non-synonymous **differences** are averaged over all $m!$ shortest mutational
pathways between them, each pathway weighted equally:

$$
S_d = \frac{1}{m!} \sum_{\pi \in \Pi_m} s(\pi),
\qquad
N_d = \frac{1}{m!} \sum_{\pi \in \Pi_m} \bigl(m - s(\pi)\bigr),
\tag{4}
$$

with $s(\pi)$ the number of synonymous steps along pathway $\pi$. This pathway
averaging is what makes the method a *counting* method rather than a model fit,
and it is the step most often omitted when the method is cited; we write it out
because the choice is not neutral for codons differing at two or three
positions.

Summing $S$, $N$, $S_d$ and $N_d$ over all compared codons gives the raw
proportions $p_S = S_d/S$ and $p_N = N_d/N$, to which the Jukes–Cantor
correction for multiple hits at the same site is applied,

$$
d = -\frac{3}{4}\ln\!\left(1 - \frac{4p}{3}\right),
\qquad \text{undefined for } p \geq \tfrac{3}{4},
\tag{5}
$$

and the reported statistic is the ratio $p_N/p_S$ — polymorphism within a
population, which must not be read as a between-species $d_N/d_S$. At the
divergences seen here ($p \ll 0.1$) the correction is small; it is applied
rather than skipped so that genes of differing divergence remain comparable.
Confidence intervals are percentile bootstrap over accessions, 1,000 replicates.

**A gene's estimate is called reliable only when two conditions both hold:** at
least 50 synonymous differences ($S_d \ge 50$), and fewer than 60% of its
non-synonymous differences concentrated in its five most variable sites,
counted as the number of sequences differing non-synonymously at each site
rather than as a sum of pathway-averaged $N_d$. The second condition guards
against a ratio driven by a handful of positions, which the first cannot
detect. Three of the eight virus–gene combinations fail. HSV-2 UL23 fails both,
with $S_d = 32$ and a top-five share of 0.79. HSV-2 UL5 ($S_d = 386$, share
0.73) and HSV-2 UL52 ($S_d = 326$, share 0.62) fail on concentration alone. A
failing combination is still reported and plotted, greyed and labelled, because
a row that is absent is easier to misread than a row that is flagged.

### 2.7 Features, structural annotation and model design

Six baselines were defined, each run alone: population frequency, conservation
(per-site non-synonymous rate and coverage), amino-acid physicochemical
properties, BLOSUM62 exchangeability [8] on its own, structure, and ESM-2
language-model score. BLOSUM62 is one of the eight features inside the
physicochemical group rather than a group beside it, so the staged models
proceed in **five** cumulative steps — frequency, then conservation, then
physicochemical properties (BLOSUM62 among them), then structure, then ESM-2 —
with no step of its own for exchangeability. Both estimators impute a missing
feature with the median of the training fold, which the 6 variants of the
primary 119 without structural coordinates require, and the 16 of 235 in the
secondary set; the ridge pipeline also standardises, and the forest does not.

**Gene identity is excluded as a feature.** It predicts label prevalence
directly — UL30 contributes 63 of the 119 labels (45 in HSV-1 and 18 in HSV-2)
at a different base rate from UL52's 6 — so including it would let a model
recover prevalence instead of biology. Gene is used as a grouping key only.

**The active site is defined by the ligands present in each structure, not by a
list of catalytic residues.** A hand-written list would import the published
claim about where resistance mutations sit, which is the very thing the fourth
aim tests. Structures were selected automatically by alignment coverage and
ligand presence from a short per-gene candidate list of Protein Data Bank [14]
entries, tried in order, keeping the best-covering chain and stopping once one
exceeds 85% coverage with at least one ligand atom: 1vtk (UL23), 8exx (UL30),
9vlq (UL5) and 9nnp (UL52). A site counts as resolved at five or more residues
within 5 Å of a ligand. The geometry validated itself
without any residue being named: the HSV-1 thymidine-pocket residues came out
in contact range and buried (E83 2.79 Å, Y101 2.67 Å, Q125 2.85 Å, R163 2.45 Å,
R222 3.27 Å; relative accessibility 0.005, 0.000, 0.000, 0.000 and 0.110
respectively).

Solvent accessibility is computed by the Shrake–Rupley algorithm [15] as
implemented in Biopython [7], and reported as a **relative** accessibility

$$\mathrm{RSA}(i) = \frac{\mathrm{SASA}(i)}{\mathrm{ASA}_{\max}(a_i)}, \tag{6}$$

where $\mathrm{ASA}_{\max}$ is the theoretical maximum accessible area for the
residue's amino-acid type [16]. Normalising matters because raw accessible area
is not comparable across residue types: a fully exposed glycine and a buried
tryptophan can return similar absolute areas.

**UL52 has no resolved site of its own** — zero residues within 5 Å of any
ligand, a median ligand distance of 42 Å, and its nearest ligand belonging to a
neighbouring subunit. Those rows carry `site_resolved = 0`. UL5, by contrast,
has a resolved site (40 ligand contacts). The distinction turns out to matter a
great deal in Section 3.6.1.

ESM-2 `esm2_t33_650M_UR50D` [17] was scored zero-shot by the masked-marginal
method [18]. The position of interest is replaced by the mask token and the
variant is scored by the log-ratio of the two residues' probabilities at that
position,

$$
s(i, a \rightarrow b) = \log P\!\left(x_i = b \mid x_{\setminus i}\right)
  - \log P\!\left(x_i = a \mid x_{\setminus i}\right),
\tag{7}
$$

both terms taken from the same softmax over the amino-acid vocabulary and
computed in float32 regardless of the model's inference precision. A negative
score means the model prefers the reference residue. Nothing is fitted and no
label is seen, so this feature cannot leak the target. Deep networks and
fine-tuned language models were excluded in advance: at a few hundred labelled
positives they can be neither fitted nor validated.

**Cross-validation, stated completely.** The unit of analysis is one amino-acid
substitution, and the primary set is the 119 tier A variants. Nothing is split
at random, because positions within a gene are not independent — they share a
structural context, a conservation column and often a source study, and a random
fold would place neighbouring residues on both sides of the split [19]. Two
grouped schemes are run (Table 4).

Table 4: The grouped cross-validation schemes

| Scheme | Group key | Groups | Outer splitter | Test rows per fold |
| --- | --- | --- | --- | --- |
| Leave-one-gene-out | `virus:gene` | 6 | `LeaveOneGroupOut` | 6 to 45 |
| Position blocks | `virus:gene:floor(pos/50)` | 44 | `GroupKFold(5)` | about 24 |

The six gene groups hold 45 (HSV-1 UL30), 31 (HSV-1 UL23), 18 (HSV-2 UL30), 12
(HSV-2 UL23), 7 (HSV-1 UL5) and 6 (HSV-1 UL52) variants. The 44 position blocks
hold 1 to 13 variants each and are assigned whole to folds, so residues that
share a block are never split across it.

**That is weaker than a separation guarantee, and the difference matters.**
Blocking on `floor(pos/50)` keeps a block together; it does not keep a test
residue 50 positions away from every training residue, because two residues on
opposite sides of a block boundary belong to different blocks and can therefore
be drawn into different folds. In this dataset 139 of the 356 same-gene variant
pairs within 50 residues of one another lie in different blocks, and the closest
such pair is 3 residues apart — HSV-1 UL30 697 and 700. Section 3.8.6 measures
what an explicit buffer costs.

Hyperparameters are selected **inside each training fold only**, by an inner
`GroupKFold` with $\min(3, |G_{\text{train}}|)$ splits over that fold's own
groups, scored by Spearman's $\rho$. The selected configuration is refitted on
the whole training fold and predicts the test fold once; this nesting is what
keeps the reported figure from being a model-selection score rather than a
generalisation score [20]. Estimators are ridge regression [21] over
$\alpha \in \lbrace 0.1, 1, 10, 100 \rbrace$ and a random forest [22] of 300 trees
over `min_samples_leaf` $\in \lbrace 1, 5 \rbrace$ and `max_features`
$\in \lbrace 0.5, 1.0 \rbrace$. Every fold's predictions are written back into a
single out-of-fold vector of length 119, and that vector — not any within-fold
score — is what Section 3.6 evaluates.

The primary metric is average precision, reported beside the positive-class
prevalence, on the standard argument that a precision–recall summary is more
informative than the area under the receiver operating characteristic when the
classes are imbalanced [23]. The metric hierarchy and the two-fold threshold
were fixed before data acquisition. Section 3.6 records that the direction of the
imbalance turned out to be the opposite of the one anticipated, and what follows
from that.

### 2.8 Statistical definitions

Every estimator and test used in Sections 3.6 to 3.8 is defined here, so that no
reported number depends on a convention the reader has to guess.

**Average precision.** Variants are ranked by score, descending, with stable
tie-breaking. With $y_k \in \lbrace 0,1 \rbrace$ the label of the $k$-th ranked
variant and $P = \sum_k y_k$ the number of positives,

$$
\mathrm{AP} = \sum_{i=1}^{m}
  \frac{T_i - T_{i-1}}{P} \cdot \frac{T_i}{k_i},
\qquad T_0 = 0.
\tag{8}
$$

Here $s_1 > s_2 > \dots > s_m$ are the **distinct** predicted scores, $k_i$ is
the number of variants scoring at least $s_i$, and $T_i$ the number of positives
among them, so each term is a recall increment times the precision at that
threshold. This is the step-wise sum — precision at each attainable threshold,
weighted by the recall it gains — not the trapezoidal area under an interpolated
precision–recall curve. The two differ at small $n$, and the choice is stated
because it moves the third decimal of every figure in Section 3.6.

**Tied scores form one threshold, not several.** A ranking cannot separate
variants it scores identically, so precision and recall are evaluated only at
the $m$ distinct score values rather than at all $n$ rows. This matters here
because the frequency and conservation feature sets are coarse: the
frequency-only ridge takes 17 distinct values over the 119 primary variants, and
a formulation that adds a term per row rather than per threshold makes the
result depend on the order the rows happen to occupy in the dataset file.
Section 5 records that this is a correction to an earlier released figure.

Prevalence $P/n$ is the conventional no-skill reference, and average precision is
never reported here without it [23]. It is a reference rather than an
expectation: the expected average precision of a label-independent ranking sits
slightly **above** prevalence at these sample sizes. Simulating 100,000 random
rankings at $n = 119$ and $P = 87$ gives $\mathbb{E}[\mathrm{AP}] = 0.7410$
against a prevalence of 0.7311. The lift column is therefore conservative by
about 0.010, and a lift smaller than that should not be read as skill.

**Precision at 95% recall** is precision at the highest score threshold at
which cumulative recall reaches 0.95. As with average precision the threshold
is the end of a run of tied scores, never a cut inside one, since a cut inside
a tie is not a decision rule the model licenses.

**Matthews correlation** [24] is evaluated at the pre-declared operating point
$s \ge \log_{10} 2$, as
$\mathrm{MCC} = (TP \cdot TN - FP \cdot FN) / \sqrt{(TP{+}FP)(TP{+}FN)(TN{+}FP)(TN{+}FN)}$.
When the prediction is constant at that threshold the denominator is zero and the
coefficient is undefined. That is reported as threshold-degenerate rather than as
a missing value, because it is itself the finding: the model makes no usable
decision.

**Rank agreement** is Spearman's $\rho$ [25] between predicted score and observed
$\log_{10}$ fold change. **Calibration** is the ordinary least-squares slope and
intercept of observed $\log_{10}$ fold change on predicted score; slope 1 with
intercept 0 is perfect, and a slope below 1 indicates shrinkage toward the mean.

**Bootstrap intervals** are percentile intervals resampled **over mutations**
[26]: 2,000 replicates for average precision, precision at 95% recall, the
Matthews correlation and the Spearman coefficient, and 1,000 for the selection
ratios. Calibration slope and intercept and the non-primary AUROC are reported
as point estimates without intervals. The model generator is seeded once per
run; the selection bootstrap re-seeds from the same constant for each gene, so
a gene's interval does not depend on which genes ran before it. Resampling
mutations rather than predictions is deliberate, since the latter treats each
prediction as an independent draw and understates the interval when the
sampling unit is the variant.

**Model-versus-baseline comparison** is a paired bootstrap of the average-precision
advantage. On each of 2,000 resamples the same resampled mutations score both
models, giving $\Delta_b = \mathrm{AP}_b(\text{model}) - \mathrm{AP}_b(\text{frequency})$;
resamples containing only one class are discarded. Pairing on the same resample
removes between-resample variance from the comparison. The interval is the 2.5th
and 97.5th percentiles of $\lbrace \Delta_b \rbrace$, and the two-sided $p$ is the
sign-flip proportion, doubled and capped at 1.

**Multiplicity.** Holm–Bonferroni correction [27] is applied across the 21
model-versus-baseline comparisons within each cross-validation scheme,
separately for the position blocks and for leave-one-gene-out, the adjusted
value being $\tilde{p}_{(i)} = \max_{j \le i} \min\left(1, (m - j + 1)\,
p_{(j)}\right)$ over ordered $p_{(1)} \le \dots \le p_{(m)}$, the running
maximum enforcing monotonicity. Holm rather than Benjamini–Hochberg because the
question is whether *any* model beats the baseline, which is a family-wise
question.

---

## 3. Results

### 3.1 The catalogue, read with a denominator

Of the 644 catalogued substitutions, 128 occur in circulating virus, 515 were
looked for at a position covered by 160 to 300 sequences and not found, and one
could not be assessed at all (Figure 1A, Table 5).

Table 5: The population frequency bands for the 644 catalogued substitutions — 643 in UL23, UL30, UL5 and UL52 and one in UL29 — across the 599 retained accessions

| Band | n | Note |
| --- | --- | --- |
| Not observed | 515 | Sought at a position covered by 160 to 300 sequences and not found |
| Not assessed | 1 | HSV-1 UL29 P597L: no retained sequence carries a called residue at that position, so the entry has no denominator (Section 2.3) |
| Singleton | 45 | One carrier |
| Rare (≤1%) | 21 | Two or more carriers, at or below 1%; four sit at exactly 1% |
| Uncommon (1–10%) | 36 | |
| **Common (10–50%)** | **15** | |
| **Majority (>50%)** | **11** | The reference carries the minority residue |

The majority band is the result that most directly concerns a diagnostic
laboratory. For those eleven substitutions, an isolate matching the catalogue
entry is carrying the commonest residue in circulating virus, and a report of
"resistance-associated" describes the choice of reference sequence rather than
the isolate.

Each substitution additionally carries an interpretive flag (Table 6), assigned
from frequency, phenotype and the ascertainment diagnostics of Section 2.5
together.

Table 6: The interpretive flags for the catalogued substitutions in this study

| Flag | n | What it means |
| --- | --- | --- |
| `not_observed` | 515 | Sought in the sequences covering that position and absent |
| `not_assessed` | 1 | No retained sequence covers that position, so absence cannot be asserted |
| `consistent_rare` | 60 | Rare, as a resistance determinant should be |
| `unphenotyped_but_common` | 41 | Between 1% and 50% in circulation, no numeric fold change on record |
| `reference_artifact` | 10 | Majority allele, no measured resistance |
| `reclassify_as_polymorphism` | 7 | Catalogued as resistance-associated, between 1% and 50%, fold change at or below 2× |
| `consistent_with_resistance` | 6 | Rare and phenotypically resistant |
| `circulating_resistance_allele` | 3 | Between 1% and 50%, fold change above 2× — all three fail on inspection |
| `majority_allele_with_measured_resistance` | 1 | Above 50% and above 2×: HSV-2 UL23 G39E, at 79% and 2.4× |

**The seven `reclassify_as_polymorphism` entries are the study's concrete
deliverable**, and the 41 `unphenotyped_but_common` entries are a direct
call to action: each is carried by more than 1% of circulating virus, so a
laboratory will meet them and has no phenotype with which to interpret them. Both
sets are named in full below, each entry cited to the primary studies its
phenotype records come from rather than to the catalogue that collects them.

Table 7 names the seven. All are carried by more than 1% of circulating
virus and none has a measured fold change above the pre-declared two-fold
threshold; the two highest, HSV-1 UL30 P920S at 23.3% and D672N at 20.3%, are
a fifth of the sequenced population each. P920S is the least ambiguous case: it is
tier A, with at least one record measured in a recombinant background against
an isogenic wild type, and
the originating study reports it as susceptible to every drug tested.

Table 7: The seven substitutions proposed for reclassification as polymorphisms, with the primary studies their phenotype records come from

| Substitution | Freq | Tier | Measured phenotype | Numeric source | Other records |
| --- | --- | --- | --- | --- | --- |
| HSV-1 UL30 P920S | 0.233 | A | ACV 1.05× (PRA); CDV 0.65× (PRA); FOS 0.73× (PRA) | [28] | — |
| HSV-1 UL30 D672N | 0.203 | C | ACV 0.5× (PRA); GCV 0.3× (PRA); FOS 1.3× (PRA) | [29] | resistant call in [30]; polymorphism in [42] |
| HSV-1 UL23 V348I | 0.092 | C | ACV 0.3× (yield reduction); FOS 0.8× (yield reduction) | [31] | resistant call in [32]; polymorphism in [30] |
| HSV-1 UL23 E43A | 0.025 | B | ACV 1.3× (dye uptake) | [33] | polymorphism in [34] |
| HSV-1 UL23 I326V | 0.017 | B | ACV 1.3× (dye uptake) | [33] | polymorphism in [34] |
| HSV-2 UL23 G150D | 0.013 | A | ACV 0.7× (PRA); ACV 0.6× (dye uptake); PCV 2× (dye uptake); PCV 0.3× (PRA) | [35] | polymorphism in [36] |
| HSV-2 UL30 T1200A | 0.012 | C | ACV 1× (PRA) | [37] | — |

**Two of the seven carry a resistant call in a primary paper, and the rule does
not resolve the conflict.** The reclassification rule reads numeric fold
changes, so it is blind to qualitative calls. For HSV-1 UL30 D672N one study
reports the carrying isolate as resistant to aciclovir, foscarnet, brivudine
and penciclovir, while the study contributing the numeric values measures
0.5-fold for aciclovir, 1.3-fold for foscarnet and 0.3-fold for ganciclovir; a
third [42] lists D672N among natural polymorphisms found in isolates it
phenotyped as aciclovir- and foscarnet-sensitive by plaque reduction. For HSV-1
UL23 V348I an aciclovir screening assay returns a resistant call against
numeric values of 0.3-fold for aciclovir and 0.8-fold for foscarnet, and the
same study that calls D672N resistant records V348I as a polymorphism [30]. In
both cases the resistant call is a property of a clinical isolate carrying
other substitutions as well, which is the attribution problem that defines tier
C, whereas the numeric values are the per-substitution measurements. That
reading is consistent, but it is an argument rather than a measurement: for
these two the reclassification is a proposal for re-examination rather than a
settled call, and both would be resolved by measuring the substitution alone in
a recombinant background.

Table 8 names the 41 common but unphenotyped substitutions. None has a numeric
fold change on record; each has instead one or more qualitative calls, and in
all 41 every call is a polymorphism call. Two studies account for most of the
records: one supplies records for 18 of the 41 and the other for 15. The second
of those, which is among the three whose full text could be read, reports its
substitutions in a table of natural polymorphisms identified among 94 clinical
isolates phenotyped by plaque reduction with aciclovir and foscarnet cut-offs
of 7 and 330 µM respectively. The qualitative record is therefore not empty,
and for most of these 41 it points the same way the frequency does. What is
missing is a number: no study has measured how much, if at all, each shifts
susceptibility, and that is what a laboratory meeting one of them at 20% or 48%
of circulating virus needs.

Table 8: The 41 substitutions between 1% and 50% frequency with no numeric fold change on record, with the primary studies their qualitative records come from

| Substitution | Freq | Primary sources | Qualitative record |
| --- | --- | --- | --- |
| HSV-2 UL23 N78D | 0.484 | [38][39] | polymorphism |
| HSV-1 UL30 P1124H | 0.438 | [30][37][39] | polymorphism |
| HSV-1 UL23 C6G | 0.314 | [39][40] | polymorphism |
| HSV-2 UL30 E139K | 0.306 | [39] | polymorphism |
| HSV-1 UL23 L42P | 0.243 | [30][39][41] | polymorphism |
| HSV-2 UL23 L140F | 0.214 | [38][39] | polymorphism |
| HSV-2 UL30 E678G | 0.200 | [42] | polymorphism |
| HSV-1 UL23 G240E | 0.192 | [39][40][41][43] | polymorphism |
| HSV-1 UL23 G251C | 0.184 | [30][39][40] | polymorphism |
| HSV-1 UL23 P268T | 0.167 | [30][39][40][41] | polymorphism |
| HSV-1 UL23 V267L | 0.134 | [30][39][40][41] | polymorphism |
| HSV-1 UL23 D286E | 0.121 | [30][39][40][41] | polymorphism |
| HSV-2 UL30 T801P | 0.103 | [39] | polymorphism |
| HSV-1 UL30 A1203T | 0.097 | [30][37][39] | polymorphism |
| HSV-2 UL23 A27T | 0.081 | [38] | polymorphism |
| HSV-2 UL23 S29A | 0.081 | [38] | polymorphism |
| HSV-1 UL23 N376H | 0.079 | [30][39][40][44] | polymorphism |
| HSV-1 UL30 P1199Q | 0.073 | [42] | polymorphism |
| HSV-1 UL23 A192V | 0.071 | [39][40] | polymorphism |
| HSV-1 UL23 R281Q | 0.063 | [41] | polymorphism |
| HSV-1 UL30 N425T | 0.060 | [42] | polymorphism |
| HSV-1 UL30 A646T | 0.050 | [31] | polymorphism |
| HSV-2 UL30 P37L | 0.047 | [42] | polymorphism |
| HSV-1 UL30 S1123L | 0.047 | [42] | polymorphism |
| HSV-2 UL30 D676G | 0.040 | [42] | polymorphism |
| HSV-1 UL30 A562T | 0.030 | [45] | polymorphism |
| HSV-1 UL30 A1204T | 0.030 | [42] | polymorphism |
| HSV-1 UL30 S1113C | 0.027 | [42] | polymorphism |
| HSV-1 UL30 A1099T | 0.027 | [42] | polymorphism |
| HSV-2 UL23 A215T | 0.025 | [39] | polymorphism |
| HSV-2 UL23 R220K | 0.025 | [39] | polymorphism |
| HSV-1 UL30 E1104D | 0.020 | [42] | polymorphism |
| HSV-2 UL23 R26H | 0.019 | [39] | polymorphism |
| HSV-1 UL30 E70D | 0.017 | [42] | polymorphism |
| HSV-2 UL30 G324E | 0.016 | [42] | polymorphism |
| HSV-1 UL30 R674H | 0.013 | [46] | polymorphism |
| HSV-1 UL30 P875S | 0.013 | [42] | polymorphism |
| HSV-1 UL23 N376P | 0.013 | [41][42] | polymorphism |
| HSV-2 UL30 G12R | 0.012 | [47] | polymorphism |
| HSV-2 UL30 D708N | 0.012 | [47] | polymorphism |
| HSV-2 UL30 T903M | 0.012 | [42] | polymorphism |

**There are no exceptions, and an earlier version of this paper said there were
two.** HSV-2 UL30 E678G and HSV-1 UL23 A192V each appeared to carry a resistant
call alongside polymorphism calls. Both of those calls come from records the
catalogue has withdrawn — `mutation_id` 1219 and 1960, both `status` `O` — and
the active records for the two substitutions give polymorphism on every drug
tested. The reference table that produced the earlier reading was built without
the `status == "A"` filter the rest of the pipeline applies; with it, all 41 of
these substitutions carry only polymorphism calls, and not one has a fold
change on record. That is a cleaner result than the one it replaces, and it was
not visible until the filter was applied.

![Catalogued substitution frequencies across 599 retained accessions, and measured fold change against population frequency, showing the common-and-resistant region to be empty](figures/figure1_catalogue_vs_population.png)

**Figure 1. The catalogue against the population it is applied to.**
(**A**) Frequency distribution of all 644 catalogued substitutions — 643 in
UL23, UL30, UL5 and UL52 and one in UL29 — across 599 retained accessions, binned as in
Table 5. 515 were sought and not found and one could not be assessed; 11 are
the majority allele, meaning the reference sequence carries the minority
residue at that position. (**B**) Maximum measured fold change against
population frequency, both on log axes, for the 241 substitutions carrying a
numeric phenotype. The 211 with no frequency to plot — 210 sought and not
found, and HSV-1 UL29 P597L, which no retained sequence covers — are placed in the
jittered strip at the left, outside the frequency axis, because zero has no
position on a log scale. The dashed horizontal line is the pre-declared
two-fold threshold; the dotted vertical line is 5% frequency. The shaded region
is common (>5%) and resistant above 5×, and it contains no substitution.

### 3.2 The three apparent circulating resistance alleles, examined individually

Three substitutions carry the `circulating_resistance_allele` flag: between 1%
and 50% in circulation and above the two-fold threshold. Examined individually,
none survives (Table 9).

Table 9: Assessment of HSV-1 variant frequency, source dependence, and phenotype support

| Variant | Freq | Carriers | Studies | `max_study_share` | `loso_min` | FC | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| UL23 R222C | 0.046 | 11 | 3 | 0.73 | 0.0134 | 98× | Ascertainment artefact |
| UL23 R176Q | 0.017 | 4 | 1 | 1.00 | 0.0 | 200× | Ascertainment artefact |
| UL23 R41H | 0.050 | 12 | 5 | 0.33 | 0.0381 | 2.3× | Multi-study frequency; phenotype does not hold up |

R222C is the entry that would have mattered most: 98-fold resistance at an
apparent 7.5% frequency would have been a surveillance finding. It is not. The
98-fold is the aciclovir value from a laboratory-selected strain [48]; the
catalogue's clinical-isolate records for the same substitution give 7.1-fold
and 9.8-fold [49] and 25-fold [50], with a further record reporting a
qualitative resistant call [51]. Here and in the two substitutions that follow,
the phenotype values are the ones the catalogue records against each study and
were not read from the papers themselves; the studies are cited directly so
that any one of them can be checked, and Section 2.3 states how far that check
was taken for the entries named in Section 3.1. The substitution is genuinely
resistance-associated. What fails is the frequency. Patient-level collapse
reduced it from 19 carriers to 11 and from 7.5% to 4.6%, and 8 of the 11
remaining carriers come from a single submission; dropping that submission
takes the frequency to 1.3%.

The obvious challenge to that verdict is that de-duplication discarded real
carriers. It did, and every discard is documented accession by accession.
Re-running the de-duplication with the patient level switched off gives 19
carriers among 253 HSV-1 UL23 sequences, or 7.5%, against 11 among 239, or 4.6%,
with it. The net change of eight is not the number of carriers the patient
level discarded. Nine of the 19 are discarded by it, seven from one submission
— `10-7-1`, `10-6-1`, `10-1-2`, `10-6-2`, `10-11-3`, `5-1-1` and `5-4-2` — and
two, `914-H2` and `914-Y2`, from another. One carrier, `INV-25B`, exists only
because the collapse runs: sequence-identity is registered after the patient
level, so an accession the patient level drops never enters the registry, and a
later accession identical to it survives instead of being removed as a duplicate.
Nine lost against one gained is the eight.

The sampling pattern behind those nine is invisible to the two earlier
de-duplication levels: each sample is a distinct sequence under a distinct
strain name, so neither sequence-identity nor strain-name collapse removes it,
and a single heavily sampled patient can therefore manufacture an apparently
polymorphic allele. The patient behind five of those nine, whose samples carry
strain names of the form `10-1-2`, `10-6-1`, `10-6-2`, `10-7-1` and `10-11-3`,
contributes 11 accessions in all.

**Every patient is counted once, but the retained sample is the lowest
accession of the group rather than the one carrying the substitution, and for
three of the four collapsed patients it does not carry it.** Four patient
groups have an R222C sample among their discards; only patient 5, whose two
discards are repeat samples of a patient already counted as a carrier, keeps a
representative that carries it. The other three — patients 10 and 914, whose
discards are among the nine above, and patient 20, whose three carriers are
absent from the nine because the counterfactual removes all of them as
sequence duplicates instead — lose their carriage entirely. Counting a unit as a carrier when any of its samples
carries R222C therefore adds exactly those three to the 11, giving 14 of 239,
or 5.9%, which is still below the uncollapsed 7.5% and still concentrated in
one submission, so the verdict does not turn on the choice. The patient
grouping is inferred from a naming convention rather than stated by submitters,
so every collapse is listed in `data/interim/patient_collapse.tsv` and a reader
who rejects the grouping can reverse it and recompute.

R176Q needs less discussion: all four carriers come from one submission, its
leave-one-study-out frequency is zero, and a frequency that vanishes when one
submission is removed is not a population frequency.

R41H is the interesting case, because it is **not** an ascertainment artefact —
12 carriers across five submissions, robust to study dropout. What disqualifies
it is the phenotype, and the catalogue's own records say so once they are read
drug by drug. Three independent studies contribute. Chibo et al. record it as a
polymorphism for both aciclovir and foscarnet [39]. Brunnemann et al., in a
recombinant BAC background, give aciclovir 1.0-fold, penciclovir 1.1-fold and
brivudine 1.0-fold [52]. Inagaki et al., also in a recombinant background, give
aciclovir 0.8-fold [53].

**The 2.3-fold that put R41H in this table is the foscarnet value of Brunnemann
et al. [52].** Foscarnet is a pyrophosphate analogue that inhibits the viral
DNA polymerase directly and requires no activation by thymidine kinase, so a
UL23 substitution has no mechanism by which to shift it; a 2.3-fold reading on
an assay whose other three drugs sit between 1.0- and 1.1-fold is better read
as the assay's own dispersion. For aciclovir — the drug UL23 does activate —
the three studies agree on 0.8 to 1.0-fold.

This is the cost of the maximum-over-drugs rule declared in Section 2.3, and
R41H is the case where it bites. The rule is kept because the first aim's
question is whether any common allele could be resistant on any reading of the
catalogue, and loosening it would manufacture the reassuring answer. The verdict
stands, with a firmer basis than "marginal": R41H is a common natural
polymorphism of HSV-1 UL23 with no demonstrated resistance phenotype against the
drug its gene acts on. Frequency and phenotype each need their own scrutiny, and
`study_dominated = 0` alone would have retained it.

**60 of the 128 observed variants are study-dominated.** Any use of these
frequencies that ignores that column will overstate about half of them. The 11
majority alleles, by contrast — the 10 flagged `reference_artifact` and HSV-2
UL23 G39E — all carry `study_dominated = 0`, at study shares from 0.13 to 0.47.
They are real. The upper end of that range sits with the three HSV-2 UL30
entries and G39E, where HSV-2's narrower submission base concentrates carriers
without any one submission being able to halve the frequency.

### 3.3 Frequency and measured resistance are close to disjoint

Plotting the two together bounds the surveillance question directly (Figure 1B).
Of the 241 catalogued substitutions carrying a numeric phenotype, 30 are
observed in circulating virus and 211 are not, and the two groups differ in
measured resistance: median fold change 1.5× for the observed and 5.0× for the
unobserved. The catalogue and the population it is applied to overlap very
little, and where they do overlap the phenotypes are weak.

The informative part of the plot is empty. Taking 5% as the cut — half the band
boundary used in Table 5, so that the claim is made over a wider set of
substitutions rather than a narrower one — the strongest phenotype above it is
**2.4-fold**. Two substitutions clear the declared two-fold threshold at that
frequency, both marginally (HSV-1 UL23 R41H at 2.3× and HSV-2 UL23 G39E at
2.4×, the latter a majority allele at 79%), and **none reaches 5×**. Both
dissolve on inspection in the same way: Section 3.2 shows R41H's 2.3× to be a
foscarnet reading on a thymidine-kinase substitution, and G39E's 2.4× is a
penciclovir dye-uptake value [35] whose own plaque-reduction assay on the same
recombinant gives 0.5-fold for penciclovir and 0.7-fold for aciclovir, while
Burrel et al. report 1.2-fold by functional kinetics [47]. Neither of the two
substitutions that clear the threshold does so on the drug its gene activates.

The nearest approach to a counterexample is UL23 R222C, at 98-fold and 4.6%,
just below the cut — and Section 3.2 is the reason it does not qualify on
frequency either: 8 of its 11 carriers come from one submission, and dropping
that submission takes it to 1.3%. Subject to that, no substitution in these 599
retained accessions is both common (>5%) and strongly resistant by measurement. The
absence is the reassuring reading of the first aim, and it is only visible once
the denominator exists.

**What that absence does and does not cover.** It is an absence among
catalogued substitutions in these 599 accessions: 417 carry a recorded country
and 350 of those are from the United States, none carries a treatment history,
and nothing outside the HerpesDRG catalogue was looked for (Section 5, Table 2).
A common strongly resistant allele circulating in a population these submissions
do not represent, or at a site the catalogue does not list, would not appear
here. The claim is about what this sample contains, not about HSV worldwide.

### 3.4 Thymidine kinase is under weaker purifying selection than polymerase in HSV-1

Five of the eight virus–gene combinations pass the two-part reliability rule of
Section 2.6 and are reported as estimates (Table 10); the other three are
reported as flagged and carry no claim.

Table 10: Purifying selection by gene, estimated as pN/pS by the Nei–Gojobori counting method with Jukes–Cantor correction, measured against the population consensus

| Gene | pN/pS | 95% CI | $S_d$ |
| --- | --- | --- | --- |
| HSV-1 UL23 | **0.371** | 0.338–0.407 | 620 |
| HSV-1 UL30 | **0.173** | 0.161–0.185 | 1536 |
| HSV-1 UL5 | 0.181 | 0.159–0.205 | 955 |
| HSV-1 UL52 | 0.140 | 0.128–0.154 | 2014 |
| HSV-2 UL30 | 0.491 | 0.409–0.612 | 275 |

The pre-declared contrast is UL23 against UL30 in HSV-1: a difference of
**+0.1980, 95% CI +0.1664 to +0.2361**, with UL23 higher in **100%** of 1,000
bootstrap resamples. The intervals do not approach each other (Figure 2).

This is the expected direction — thymidine kinase is dispensable for replication
in culture while polymerase is not — and it supplies a population-genetic reason
why thymidine kinase accumulates the substitutions that then populate resistance
catalogues. The contrast is also insensitive to the two curation decisions that
moved individual allele frequencies most. Patient-level collapse, which cut
R222C's frequency by about 40%, moved the contrast from +0.208 (465 accessions) to
+0.2005 (451). Repairing incomplete GenBank annotation, which recovered 148
further accessions, moved it from +0.2005 to +0.1980 (599). Total movement across
both corrections is under 0.011, against a bootstrap interval half-width of
roughly 0.035. Gene-wide rates are insensitive to sampling in a way that
single-variant frequencies are not, which is the general reason to prefer them
for a selection contrast.

**The HSV-2 contrast is withheld.** HSV-2 UL23 has only 32 synonymous
*differences* across 303 synonymous sites, and returns a pN/pS point estimate of
2.46 with an interval spanning 1.74 to 3.67. That is an artefact of a near-empty
denominator rather than evidence of diversifying selection. HSV-2 UL5 and UL52
clear the $S_d$ minimum but fail the concentration criterion of Section 2.6.
Those three HSV-2 rows are flagged in Figure 2 and none of them carries a claim.
The second aim's contrast is therefore an HSV-1 result and is not claimed for
HSV-2.

HSV-2 UL30 is the one HSV-2 estimate that passes both criteria, and it is
reported in Table 10 rather than withheld. At 0.491 it is 2.8 times the HSV-1
UL30 estimate of 0.173, with non-overlapping intervals. This was not a
pre-declared comparison and no mechanism is proposed for it here; it is recorded
because the estimate is reliable by the stated rule, and omitting it would
misrepresent what the selection analysis returned. Taken together with the
failure of three of the four HSV-2 genes, it suggests that the HSV-2 alignments
carry a different and more concentrated variation structure than the HSV-1 ones,
which is a question about the HSV-2 submission base rather than about polymerase
constraint. It should not be read as a cross-type claim about purifying
selection.

![Per-gene pN/pS with bootstrap intervals, HSV-1 UL23 well above HSV-1 UL30 with non-overlapping intervals](figures/figure2_selection.png)

**Figure 2. Purifying selection by gene.** pN/pS by Nei–Gojobori with
Jukes–Cantor correction, measured against the population consensus rather than
the reference, with 95% bootstrap intervals over 1,000 resamples. Genes whose
estimate fails the two-part reliability rule of Section 2.6 are plotted greyed
and labelled rather than dropped — HSV-2 UL23, UL5 and UL52 — because a flagged
row is harder to misread than a missing one. The annotated contrast is the
pre-declared comparison for the second aim; its HSV-2 equivalent is withheld,
because that contrast needs both genes and UL23 fails.

### 3.5 Catalogued helicase–primase carriage is absent in HSV-1 and 0.8% in HSV-2 UL5

Table 11: Carriage of catalogued helicase–primase resistance substitutions in circulating virus

| Gene | Sequences | Catalogued substitutions | Sequences carrying one |
| --- | --- | --- | --- |
| HSV-1 UL5 | 251 | 13 | **0** |
| HSV-1 UL52 | 299 | 7 | **0** |
| HSV-2 UL5 | 247 | 5 | 2 (0.8%) |
| HSV-2 UL52 | 225 | **0** | **0**, vacuously |

No HSV-1 sequence carries any catalogued helicase–primase resistance
substitution. In HSV-2 UL5, two sequences of 247 carry one substitution, H334R,
at 0.8%. Pritelivir and amenamevir are new enough that this is a genuine
pre-therapeutic baseline: these 599
retained accessions carry essentially no pre-existing helicase–primase resistance. The
baseline is as geographically narrow as the sample behind it, and it is a
baseline for the substitutions the catalogue lists; any future rise is measurable
against it on those same terms.

**The HSV-2 UL52 zero carries no information.** The catalogue holds no HSV-2
UL52 substitution to look for, so that row records an empty query rather than a
measured absence. It is shown because omitting the row would leave a reader to
assume the gene was tested and found clean.

One caveat against over-reading the rest. The catalogue lists only 8 HSV-1 UL5
and 6 HSV-1 UL52 *positions*, so the test has little to find. A permutation test
over position sets with 10,000 permutations, asking whether catalogued positions
are more conserved than the gene as a whole, is non-significant for HSV-1 UL5
(ratio 0.00, $p = 0.54$) and HSV-1 UL52 (ratio 0.14, $p = 0.37$). For HSV-2 UL5
the catalogued positions come out 2.2 times *more* variable than gene-wide — the
opposite of constraint — but at $p = 0.052$ that is not significant either, and
it rests on four positions driven by the two carriers above.

That last test is worth one further sentence, because its instability is the
point. On the smaller sequence set available before annotation repair it read
$p = 0.039$ at a ratio of 3.39; adding 74 sequences moved it across 0.05 without
changing its direction. A four-position test that crosses a conventional
threshold on the addition of a few dozen sequences should be reported and not
interpreted, and we report it accordingly.

### 3.6 Predicting measured resistance, and what beating a frequency baseline is worth

Average precision was pre-declared as the primary metric on the grounds that
positives would be rare relative to the candidate pool, which would make the
area under the receiver operating characteristic dominated by easy negatives.
**On the phenotyped set positives are in fact the majority**: prevalence is
0.731 on the primary tier A set. The imbalance runs the other way, so average
precision here is inflated by a high positive rate rather than deflated by a
rare one.

The metric was kept, because changing a primary metric after seeing which one
flatters the result is precisely what pre-declaration exists to prevent. The
consequence is that **average precision must be read against its floor**, and
the lift over that floor is the number that carries meaning (Table 12).

Table 12: The out-of-fold performance of the eight single-group baselines on the primary tier A set (119 variants) under position-block cross-validation, ordered by average precision. The staged models are not listed here; the three of them that survive multiplicity correction are named in the paragraphs below.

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

**Frequency and conservation both sit at their own no-skill floor.** Frequency
lifts it by +0.017 and conservation by −0.002, against the 0.010 by which a
label-independent ranking is expected to exceed prevalence at this sample size
(Section 2.8) — so neither lift is distinguishable from no skill at all. The
statement "the models beat the frequency baseline" is therefore true and very
nearly vacuous: the baseline has almost no skill to beat. The reason is
structural rather than statistical — only **14 of the 119** phenotyped tier A
variants are observed in circulating virus at all, so the frequency features are
near-constant across this set. The denominator that makes the first three aims
answerable is the very thing the fourth aim lacks.

Under multiplicity correction across the 21 comparisons — every model except the
frequency baseline itself, which is the thing being compared against — **five
models beat frequency on average precision** at Holm-adjusted $p < 0.05$:
structure-only with a random forest (difference +0.166, 95% CI +0.081 to +0.253,
$p_{\text{Holm}} < 0.001$), structure-only with ridge (+0.153, +0.070 to +0.240,
$p_{\text{Holm}} < 0.001$), the full model with ESM-2 added under a forest
(+0.145, +0.060 to +0.233, $p_{\text{Holm}} < 0.001$) and under ridge (+0.139,
+0.054 to +0.226, $p_{\text{Holm}} = 0.018$), and the full model without ESM-2
under a forest (+0.136, +0.053 to +0.225, $p_{\text{Holm}} = 0.034$). Eight are
clear at $p < 0.05$ uncorrected, so the correction is what separates a reportable
result from a grid of near-misses.

**Two differences are quoted for the same comparison, and they are not the same
quantity.** Table 12 gives the observed out-of-fold average precisions, whose
difference for the structural forest against frequency is 0.916 − 0.748 =
**0.168**. The figure carrying the inference above is **+0.166**, the mean of
2,000 paired bootstrap differences, and it is that mean the confidence interval
belongs to. They agree here to within 0.002, and either may be quoted so long as
it is named: the point estimate describes this out-of-fold vector, while the
bootstrap mean estimates the difference with its sampling error attached and sits
slightly below the point estimate because resampling 119 rows with replacement
pulls an extreme average precision inward. An earlier draft quoted 0.193 beside
+0.162 without distinguishing them; most of that larger discrepancy was an
artefact of the tie handling corrected in Section 5, not of the bootstrap. The
protocol anticipated this in terms: an uncorrected pairwise win on one split is
not evidence of superiority.

#### 3.6.1 Where the structural signal really is

Breaking the same out-of-fold vector down by gene, against each gene's own
prevalence floor, locates the signal precisely (Table 13, Figure 3A).

Table 13: Average precision by both virus and gene with regard to the structure-only model and the frequency-based baseline

| Gene | n | Prevalence | Structure AP | Frequency AP |
| --- | --- | --- | --- | --- |
| HSV-1 UL23 | 31 | 0.84 | **0.988** | 0.790 |
| HSV-2 UL23 | 12 | 0.67 | **1.000** | 0.681 |
| HSV-1 UL30 | 45 | 0.62 | 0.823 | 0.672 |
| HSV-1 UL5 | 7 | 0.57 | **0.583** | 0.571 |
| HSV-1 UL52 | 6 | 0.50 | **0.444** | 0.500 |
| HSV-2 UL30 | 18 | 1.00 | 1.000, uninformative | 1.000, uninformative |

The six rows sum to the 119 primary variants. HSV-2 UL30 contributes 18, all of
them resistant, so its prevalence is 1.00. Average precision is not undefined
there — by equation 8 every threshold has precision 1, so AP is exactly 1.000 —
but it is uninformative: with no negatives to rank below the positives, any
ranking whatsoever scores 1.000, and the value measures nothing about the model.
It is shown rather than dropped, because omitting it would leave the breakdown
summing to 101 against a 119 used everywhere else.

Thymidine kinase, whose substrate pocket is resolved with thymidine
monophosphate and ADP bound in `1vtk`, is where the ranking is strongest: 0.988
against a floor of 0.84 on 31 HSV-1 labels and 1.000 against 0.67 on 12 HSV-2
labels. On samples this small that is a strong ranking result, not a solved
problem — 31 and 12 labels cannot establish that the gene is generally
predictable. Polymerase is intermediate. Helicase and primase both show no
skill, and primase scores *below* both its prevalence floor and the frequency
baseline.

**The two failing genes fail for different reasons, and only one of them fails
for the reason the structural account would predict.** All 6 HSV-1 UL52 labels
carry `site_resolved = 0`: `9nnp` holds 143 ligand atoms, but no residue of the
primase chain comes within 5 Å of any of them, so the distances recorded for
those six (18.6 to 38.5 Å) are to another subunit's site rather than to one of
primase's own. The feature is populated and uninformative rather than absent,
and an average precision of 0.444 against a 0.50 floor is what that produces. **All 7 HSV-1 UL5 labels carry `site_resolved = 1`.**
Helicase has a resolved site, and its 0.583 against a 0.571 floor — a lift of
+0.012, inside the margin by which chance alone exceeds prevalence — therefore
cannot be attributed to an unresolved active site. With seven labels in one
group the interval spans most of the available range, and the honest reading is
that UL5 is uninformative rather than that the feature failed there. The
unresolved-site explanation is established for UL52 alone.

The same pattern appears by drug mechanism class, read against each class's own
floor: nucleoside analogues 0.916 against 0.731, nucleotide analogue 0.927
against 0.828, pyrophosphate analogue 0.875 against 0.677, but
**helicase–primase inhibitors 0.592 against a 0.571 floor**. On that subset the
frequency baseline reaches 0.593, marginally above the structure model, which
is the only group in the study where it does.

**These classes group the variants by the drugs they were tested against, not
the labels.** A variant enters a class if any drug of that class appears in its
tested set, while its label stays the maximum fold change over every drug, as
Section 2.3 declares. The helicase–primase group of 14 is 7 HSV-1 UL5 and 6
HSV-1 UL52 variants plus HSV-1 UL23 R163H, which enters as a positive on a
324-fold ganciclovir value while the two helicase–primase readings recorded for
it, 1.7-fold for amenamevir and 1.6-fold for pritelivir, are both susceptible.
The row therefore bounds what the structural feature does on variants tested
against these drugs; it is not a per-drug-class phenotype.

This is mechanistically coherent rather than a curiosity. The feature is
distance to a bound ligand, and where no ligand binds the chain's own site the
distance it returns is to one elsewhere in the structure, carrying no
information about the site in question. It bounds the claim tightly, and it means the headline average
precision of 0.916 should never be quoted as a property of HSV resistance
prediction in general. The bound is set by UL52, where the site is demonstrably
unresolved; for UL5 the claim is weaker, because the site is resolved and the
group holds seven labels, so that row constrains nothing either way.

![Average precision by gene against each gene's no-skill floor, and average-precision lift per feature group across five temporal hold-outs](figures/figure3_structural_signal.png)

**Figure 3. The structural signal, and its boundaries.** (**A**) Average
precision by virus and gene for the structure-only model and the frequency
baseline, each against that gene's positive-class prevalence, which is the
no-skill floor. The dagger marks UL52, the one gene with no ligand-resolved
active site, where the distance feature has nothing to measure; UL5 scores just
as poorly but does have a resolved site, so its row is not explained by the
flag. HSV-2 UL30 is omitted: all 18 of its variants are positive, so average
precision is 1.0 and carries no information, which leaves 101 of the 119 in the
panel. (**B**) Average-precision lift over the test-set floor for each feature
group across the five temporal hold-outs, training on substitutions first
characterised in or before the cut-off year and testing on those characterised
after. Structure is the best feature group at every cut-off.

#### 3.6.2 Good ranking, unusable decisions

At the pre-declared two-fold operating point the best-ranking model's Matthews
correlation is **0.15**, the highest across all models is 0.31, and **8 of the
22 models predict a single class for every variant** — their coefficient is
undefined, not missing. Calibration is not the problem: the five models that
survive multiplicity correction have slopes of 0.73, 0.77, 0.95, 0.96 and 1.20,
all within reach of one.

The feature sets that fail do so in two different ways, and the calibration
slope alone does not distinguish them. Section 2.8 regresses observed fold
change *on* predicted score, so the slope is
$\operatorname{cov}(\text{obs}, \text{pred}) / \operatorname{var}(\text{pred})$
and a near-constant prediction, having almost no variance, would give a *large*
slope rather than a small one. The small slopes therefore mean something else:
that the prediction moves without the observation following it.

**Conservation is the near-constant one; frequency is the opposite.** Both
readings are of the ridge fits of those two feature sets; the forest fits of
the same two behave differently, at slopes of 0.02 and 0.49. Conservation's
ridge slope is 0.17 and its predicted scores have a standard deviation of 0.15
against 0.76 in the observed values, so it genuinely barely moves — a
near-constant prediction dressed as a model. Frequency's ridge slope is 0.06,
but its predictions are the **most** dispersed of any model here, with a
standard deviation of 0.82 and a range from −8.0 to +1.0 over just 17 distinct
values, against observed values that never fall below −0.05. It is not
predicting nothing; it is swinging violently on a three-feature set that
carries one bit (Section 3.8.4), and the ridge extrapolates far outside the
observed range on the handful of variants that are actually seen in
circulation. Either failure makes the model unusable at a threshold, but only
one of them is the failure the phrase "predicting almost nothing" describes.

The sharpest illustration is that models can be in both groups at once. Two of
the five that beat the frequency baseline on average precision after Holm
correction — the full model without ESM-2 and the full model with ESM-2
added, both under a random forest — are simultaneously among the eight that
predict a single class at the threshold. They rank significantly better than the
baseline and decide nothing.

A model can therefore rank variants well and still make no usable decision at
the threshold anyone would deploy. The protocol's insistence on reporting
precision at 95% recall and the Matthews correlation *alongside* a ranking
metric is what exposed this. Had we reported the area under the receiver
operating characteristic alone, as is common in this literature, it would have
been invisible.

### 3.7 External validation

#### 3.7.1 Cross-virus transfer

Training on one virus and testing on the other tests whether the structural
signal is a property of the geometry or of the particular labels it was fitted
to. **The HSV-2 → HSV-1 direction is the honest one**, because HSV-2 structural
features are inherited from HSV-1 geometry by alignment (Section 2.7), so the
HSV-1 → HSV-2 direction tests a model against features derived from its own
training virus (Table 14).

Table 14: Cross-virus transfer, both estimators of the structure-only and the full model

| Direction | Train n | Test n | Floor | Structure AP (ridge) | Structure AP (forest) | Full model AP (ridge) | Full model AP (forest) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| **HSV-2 → HSV-1** | 30 | 89 | 0.685 | **0.902** (+0.216) | 0.825 (+0.139) | 0.632 (−0.053) | 0.874 (+0.189) |
| HSV-1 → HSV-2 | 89 | 30 | 0.867 | 0.996 (+0.129) | 1.000 (+0.133) | 0.916 (+0.049) | 0.982 (+0.115) |

The honest direction holds up. Trained on just 30 labels from the other virus,
structure alone transfers at a lift of +0.216, larger than the +0.185 it
achieves in cross-validation on the full set. The full model transfers only as a
forest. With ridge it collapses to 0.632 in the honest direction, below the
floor of 0.685, which is what overfitting 30 training rows across five feature
groups looks like; the forest recovers to 0.874 (+0.189), within 0.03 of the
best structure-only figure, so the collapse belongs to the penalised linear fit
rather than to the feature union. Both estimators are therefore reported for
both models in each direction, because they disagree by more than the
difference between the directions and quoting whichever is higher in each row
would overstate the result. Three of the eight entries are non-degenerate at
the 2-fold threshold — structure-only ridge in the honest direction and the
ridge full model in both — so these average precisions describe ranking ability
and not a usable classifier.

#### 3.7.2 Retrospective temporal hold-out

The protocol's strongest declared test: train on mutations characterised in or
before a cut-off year and test on those characterised after.

**It is a retrospective split with contemporary features, and it is not
prospective validation.** The distinction is worth stating plainly because an
earlier draft of this work claimed the stronger thing. Only the assignment of a
variant to one side or the other uses the cut-off. Everything else is of today:
the structural features come from today's PDB entries, the conservation and
frequency features from today's 599 genomes, the language-model features from
today's ESM-2 weights, and each variant's label from the maximum fold change
over all of its records, later ones included. No reweighting of this dataset can
reconstruct what a 2005 feature set would have contained. The split tests
whether structure generalises from earlier-characterised variants to
later-characterised ones; it does not establish what a model built in 2005 could
have predicted.

**The five splits are also nested, not independent.** The training side is
every variant with a year at or below the cut-off, so each training set
contains the one before it and each test set is contained in the one before it:
the 2015 training set holds all 59 of the 2012 training variants. Agreement
across the five is therefore agreement among overlapping samples and must not be
read as five replications.

A mutation's year is the earliest among its references. All 89 distinct study
DOIs in the active catalogue resolved to a publication year through Crossref,
spanning 1987 to 2025 across 10 publishers, so **every one of the 235 labelled
variants carries a year**: no variant is dropped for want of a date, and
because the resolution is complete rather than partial the split cannot be
confounded with journal. The 235 themselves draw on 67 of those DOIs across 9
publishers, and the 119 primary variants on 52. The secondary set of 235 is
all tiers together and contains the 119 tier A primary set rather than standing
beside it.

The cut-off year was not pre-declared. Rather than choose one after the fact,
all five are reported; 2012 is nominated primary because it splits the primary
set most evenly, a criterion independent of the outcome. Table 15 gives
average-precision lift over the test-set prevalence floor, taking the better of
the two estimators within each feature group.

Table 15: Average-precision lift over the test-set prevalence floor across five temporal holdouts, taking the better of the two estimators within each feature group

| Cut-off | Train → test | Structure | Frequency | Conservation | ESM-2 | Full |
| --- | --- | --- | --- | --- | --- | --- |
| 2005 | 41 → 78 | **+0.191** | −0.006 | +0.064 | +0.118 | +0.149 |
| 2008 | 47 → 72 | **+0.214** | +0.042 | +0.080 | +0.052 | +0.162 |
| 2010 | 52 → 67 | **+0.217** | +0.042 | +0.057 | −0.011 | +0.123 |
| **2012** | **59 → 60** | **+0.230** | +0.053 | +0.057 | +0.050 | +0.090 |
| 2015 | 70 → 49 | **+0.171** | +0.021 | +0.169 | +0.101 | +0.075 |

On the secondary set of 235 variants the structure lift runs from **+0.253 to
+0.349** and frequency from +0.036 to +0.049.

**Structure-only is the best feature group at every cut-off on both sets**,
with a lift that never falls below +0.171 on the primary set and +0.253 on the
secondary. The ceiling on the alternatives is a primary-set statement: there no
alternative exceeds +0.169, whereas on the secondary set the best alternative
reaches +0.230 at 2005 and +0.204 at 2015, narrowing structure's margin to
+0.023 at 2005. The margin is not uniform on the primary set either: at 2015
conservation reaches +0.169 against structure's +0.171, so on that split the
two are indistinguishable and the ranking rests on the third decimal. Nothing
else is stable: conservation ranges from +0.057 to +0.169 across the five
splits, ESM-2 from −0.011 to +0.118, and the full model from +0.075 to +0.162 —
all positive on balance, none holding a consistent rank against the others. Frequency stays within 0.06 of its floor
throughout, dipping marginally below it only at 2005.

Subject to the two qualifications above — no tuning against any split,
and a margin that conservation essentially closes at 2015 (+0.169 against
+0.171) — structure-only ranks first at all five cut-offs. Those are five
nested retrospective splits of one dataset rather than five independent
tests.

**How much of that rests on labels the field did not yet have.** A training
variant is placed on the training side by its earliest reference, but its label
is the maximum over all its records, some published after the cut-off. At the
primary 2012 cut-off, **26 of the 59 training variants have at least one
post-cut-off record**, though only **one** of the 59 would carry a different
2-fold call on pre-cut-off evidence alone, and **10** have no numeric
pre-cut-off record at all. The same counts at the other cut-offs are 17, 16, 21
and 36 training variants with a post-cut-off record, 0, 0, 0 and 1 flipped
calls, and 2, 2, 6 and 19 with no pre-cut-off number.

Recomputing every training label from pre-cut-off records only — the test side
untouched — necessarily also drops the variants with no such record, so the two
causes were separated by a third arm that drops the same rows but keeps the
committed labels (Table 16).

Table 16: The structure-only random forest lift under three arms — the committed labels on all training rows, those same labels on the rows that survive the pre-cut-off filter, and pre-cut-off labels on those same rows. Table 15 takes the better of the two estimators at each cut-off, so its structure column is not directly comparable with the first column here.

| Cut-off | Train n | Committed | Same rows, committed labels | Pre-cut-off labels |
| --- | --- | --- | --- | --- |
| 2005 | 41 → 39 | +0.175 | +0.181 | +0.179 |
| 2008 | 47 → 45 | +0.197 | +0.190 | +0.193 |
| 2010 | 52 → 46 | +0.185 | +0.182 | +0.179 |
| **2012** | **59 → 49** | **+0.230** | **+0.190** | **+0.169** |
| 2015 | 70 → 51 | +0.171 | +0.102 | +0.109 |

**Almost none of the structural lift comes from post-cut-off labels; most of the
sensitivity is to training-set size.** At 2012 the lift falls from +0.230 to
+0.190 on dropping 10 training rows and only from +0.190 to +0.169 on relabelling
the rest; at 2015 it falls from +0.171 to +0.102 on dropping 19 rows, and
relabelling then moves it marginally back up. Frequency's lift is identical in
all three arms at 2010, 2012 and 2015, and identical between the committed and
the pre-cut-off arms at 2008; it moves only at 2005, where dropping the two
training rows without a pre-cut-off number takes it from −0.006 to −0.014 and
relabelling the rest then lifts it to +0.038. Structure remains the leading
feature group in every arm at four of the five cut-offs, but not at 2015, where
conservation leads both corrected arms at +0.158 against structure's +0.136 and
+0.135. The honest summary is that the temporal result is robust to the label
leak and fragile to sample size, which at 41 to 70 training variants is what
should be expected.

**One confound the split exposes is a finding about the literature rather than
about the models.** Resistance prevalence falls sharply from train to test at
every cut-off: 0.86 → 0.60 on the primary set at 2012, and 0.83 → 0.52 on the
secondary. Early resistance work characterised almost exclusively resistant
variants, while later work reports many more negatives. The test sets are
therefore systematically harder than the training sets, which makes a stable
positive lift more impressive than it would otherwise be — and it means a model
trained on pre-2012 literature is calibrated to a base rate that no longer
holds.

### 3.8 Circularity audit

Reported here rather than in a supplement, because it is the study's principal
methodological contribution. Five distinct ways in which an apparent
resistance-prediction result can be an artefact were tested directly: a
conservation proxy (3.8.2), a language model standing in for conservation and
structure (3.8.3), label leakage (3.8.5), residues shared across a block
boundary (3.8.6), and labels of mixed provenance (3.8.7). Two further
subsections are readings of those tests rather than tests of their own: the
negative null that leave-one-gene-out produces (3.8.1), which changes how the
weaker feature sets must be read, and the feature collinearity that accounts
for the remainder (3.8.4).

#### 3.8.1 Leave-one-out results in a negative null

Permuting the target *within* cross-validation groups — preserving each gene's
mean label and destroying only the feature–label link (Section 2.8) — does not
give a null centred at zero under leave-one-gene-out. Across the eight models
run under that scheme — sixteen model–scheme pairs were permuted in all — the
null mean ranges from **−0.159 to −0.294** in Spearman $\rho$ between predicted
score and observed $\log_{10}$ fold change.

The mechanism is mechanical rather than statistical. The model predicts
approximately the training mean for a held-out gene, and removing a gene shifts
that mean *away* from the gene's own mean. Where genes differ in average
resistance — and they do, from a mean $\log_{10}$ fold change of 0.58 for HSV-2
UL23 to 1.34 for HSV-1 UL5 — the scheme manufactures anti-correlation out of
noise.

Every figure in this subsection other than the BLOSUM62-only $\rho$ below is
the fixed-$\alpha$ ridge that the permutation arm fits (Section 2.8), not the
tuned model of Table 12. Neither
weaker group has a measured null for its forest variant, and under tuned
cross-validation the conservation forest ranks the target positively ($\rho$ =
+0.249 under leave-one-gene-out, +0.105 under position blocks), so what follows
is a statement about the ridge fits.

The consequence is direct. Scored against zero, frequency-only ($\rho$ = −0.151)
and conservation-only ($\rho$ = −0.228) look worse than chance. Against their own
measured nulls of −0.276 and −0.294 they are **above** the noise floor, and both
clear it at $p < 0.05$ by permutation. BLOSUM62-only ($\rho$ = −0.254) is in the
same position arithmetically, though its own null was not computed, so that
reading is an inference from the other ridge models' nulls rather than a measured
result.

Position blocks is the better-behaved scheme and carries the headline results,
but only for the feature groups that have signal: its null sits between **−0.014
and +0.079** for structure, ESM-2 and the full model. For frequency (−0.167) and
conservation (−0.115) the null is substantially negative under *both* schemes, so
neither scheme licenses scoring those two against zero.

**Any grouped cross-validation figure quoted against a zero null inverts the
conclusion for the weaker feature sets as the ridge fits them** — and the
weaker feature sets are
exactly the ones a reader would want to compare against. This is not a caveat
specific to HSV. It applies to any leave-one-group-out design where the groups
differ in mean outcome, which is most of them.

#### 3.8.2 The conservation-matched negative gap is small, and not positive

Resistance mutations are catalogued at conserved, buried, active-site
positions — and so is every other functionally important residue. A model that
had learned only "this position is conserved" would look predictive without
knowing anything about resistance.

The protocol therefore asks for identical models evaluated against random and
against conservation-matched negatives, with the difference reported as a
headline number. Each conservation-matched draw is paired here with a random draw
of **identical class counts**, so the only thing differing between the two arms
is whether the conservation distributions were equalised (Table 17).

Table 17: The average precision against random and conservation-matched negatives, with the difference reported as the gap

| Scheme | Model | Random AP | Matched AP | Gap |
| --- | --- | --- | --- | --- |
| Position blocks | Structure (ridge) | 0.755 | 0.753 | **+0.002** |
| Position blocks | Structure (forest) | 0.756 | 0.768 | −0.013 |
| Position blocks | Full (ridge) | 0.693 | 0.706 | −0.013 |
| Position blocks | Full (forest) | 0.739 | 0.754 | **−0.015** |
| Leave-one-gene-out | Structure (ridge) | 0.730 | 0.728 | +0.002 |
| Leave-one-gene-out | Structure (forest) | 0.754 | 0.755 | −0.001 |
| Leave-one-gene-out | Full (ridge) | 0.621 | 0.624 | −0.003 |
| Leave-one-gene-out | Full (forest) | 0.693 | 0.693 | +0.000 |

**The gap is small across all eight model-and-scheme combinations**, spanning
−0.0152 to +0.0023. Each arm's interval is the 2.5th to 97.5th percentile of
the average precision across the 100 subsampling draws — the spread of the
quantity across draws, not a bootstrap interval on an estimator — and those
intervals run from 0.144 to 0.242 wide, a median half-width of 0.101. Every gap
is therefore well inside the spread of the quantity being differenced, and five
of the eight are negative, which is the direction opposite to a conservation
proxy. The structural signal is not a conservation proxy; what these eight
numbers exclude is a gap of the size that would make it one, not a gap of
literally zero.

The size matching is what makes that statement possible. Conservation matching
necessarily discards rows — **64 of the 119** survive it here — so a matched arm
compared against the full set would differ in sample size as well as in
conservation, and average precision is sensitive enough to $n$ at this scale that
such a comparison returns a gap of ambiguous origin. Pairing each matched draw
with a random draw of identical size and class balance removes that confound, and
only then does a gap this small mean that conservation was not carrying the
signal.
Both arms sit at a prevalence of 0.50 by construction, which is also why the
absolute average precisions in Table 17 are lower than the 0.916 of Table 12:
they are measured on a balanced subset of 64, not on the full set of 119.

#### 3.8.3 Language model scores do not survive residualisation

For each language-model feature, an ordinary least-squares fit on the
conservation and structural features gives a fitted value, and the feature is
replaced by its residual. What survives is the part of the language model's
signal that conservation and structure cannot account for (Table 18).

Table 18: Rank correlation with observed log fold change for ESM-2

| Scheme | ESM-2 alone | Residualised against conservation and structure |
| --- | --- | --- |
| Position blocks | $\rho$ +0.305 | **$\rho$ −0.011** |
| Leave-one-gene-out | $\rho$ +0.138 | **$\rho$ −0.113** |

Conservation and structure linearly explain only **33.6%** of the ESM-2
masked-marginal score, so on a variance accounting two thirds of what ESM-2
computes is something else. **That two thirds carries no predictive signal.**
Removing the explainable third does not merely weaken ESM-2's ranking of fold
change — it eliminates it. The residual correlates with the target at −0.011 and
−0.113, either side of zero, under the two schemes.

The same test inside the full model agrees. Replacing the ESM-2 features with
their residuals moves the full model's rank correlation from +0.389 to +0.308
under position blocks and from +0.211 to +0.200 under leave-one-gene-out — small
changes, because what was removed was already redundant with features the model
still has.

The residualisation is fitted once on all 119 rows, with medians imputed for
the six variants that have no resolved structure, before the outer splits are
drawn, and only the ridge is evaluated this way.

ESM-2 is therefore a legitimate *proxy*: as a ridge under position blocks it
reaches average precision 0.848, clears its permutation null, and is cheap to
compute where no structure exists.
But it is not an independent line of evidence, and the claim that a protein
language model has learned something about antiviral resistance beyond
conservation and structural context is **not supported here**.

#### 3.8.4 Feature collinearity accounts for the remainder

Table 19 shows all feature pairs with an absolute rank correlation at or above
0.5, from the full matrix of 17 features published in
`data/processed/feature_correlation_matrix.tsv`. Six of the 119 variants have
no resolved structure, so each pair is measured on the rows where both features
are present: 119 for every pair that does not involve structure, 113 for the
two that do.

Table 19: Feature pairs with an absolute rank correlation at or above 0.5

| Feature | Feature | $\rho$ | n |
| --- | --- | --- | --- |
| `freq_count` | `freq_frequency` | +1.000 | 119 |
| `freq_count` | `freq_observed` | +0.998 | 119 |
| `freq_frequency` | `freq_observed` | **+0.997** | 119 |
| `esm_masked_marginal` | `esm_ref_logprob` | −0.889 | 119 |
| **`cons_site_variability`** | **`freq_frequency`** | **+0.888** | 119 |
| `cons_site_variability` | `freq_count` | +0.888 | 119 |
| `cons_site_variability` | `freq_observed` | +0.886 | 119 |
| **`esm_ref_logprob`** | **`struct_dist_to_ligand`** | **−0.614** | 113 |
| `esm_masked_marginal` | `struct_dist_to_ligand` | +0.604 | 113 |

Three things follow. **One conservation feature and frequency are very nearly
the same thing** at $\rho$ = +0.888, which is why they fail together, fail in
the same direction, and why adding conservation to frequency never helped at
any staged step. That is `cons_site_variability`; the other conservation
feature, `cons_site_coverage`, is uncorrelated with frequency at −0.030, so the
collapse belongs to the variability measure and not to conservation as such.

**The only structural entries in the list pair with ESM-2.** Distance to the
ligand tracks the ESM-2 reference log-probability at −0.614 and the masked
marginal at +0.604 — the same redundancy Section 3.8.3 reaches by
residualisation, arriving here from the correlation side instead.

And **structure is uncorrelated with conservation and with frequency**: no
structural feature reaches $|\rho|$ = 0.28 against either conservation feature
or 0.16 against any frequency feature. That is why it is the only group that
works, and why the matched-negative gap in Section 3.8.2 comes out
negligible.

The three frequency features being mutually collinear at $\rho \approx 1.0$ also
agrees, from the model side, with the Aim 1 finding that the frequency signal is
**one bit**. Across all 241 catalogued substitutions carrying a numeric
phenotype, continuous frequency ranks fold change at $\rho$ = −0.248 and the
binary observed/not-observed flag at $\rho$ = −0.243, both $p \approx 0.0001$.
Knowing *how common* an allele is adds essentially nothing over knowing *whether
it has ever been seen*. Median fold change is 1.5× for the 30 observed
substitutions and 5.0× for the 211 unobserved ones.

#### 3.8.5 Leakage

We found no evidence of leakage. Label leakage would push a permutation null
**above** zero, and the maximum observed null mean is **+0.079** under position
blocks and **−0.159** under leave-one-gene-out. The position-blocks maximum is
small and positive, and the three largest nulls there are the forest variants
(+0.079, +0.075 and +0.048), with the structure-only and ESM-2 ridges slightly
positive as well (+0.020 and +0.027); that pattern is consistent with residual
position-block structure rather than with label leakage, and the
leave-one-gene-out maximum is negative, which is evidence against label leakage
in that scheme.

**This is evidence against one mechanism, not a proof against all of them.** A
permutation null tests whether the association between features and labels
survives destroying that association; it says nothing about leakage routed
through the features themselves, such as a structural annotation derived from a
structure solved because the residue was already known to confer resistance, or
about the label provenance and temporal leaks treated in Sections 3.7.2 and 5.
Those are addressed separately and are not covered by this test.

#### 3.8.6 The structural advantage survives a buffered position-block split

Because position blocking does not separate residues across a block boundary
(Section 2.7), the same six models were rerun with an explicit buffer
(Table 20): after each outer split, every training variant within 50 residues
of any test variant in the same virus and gene was dropped. The guarantee the original text claimed then
holds by construction. Every other element — the outer splitter, the inner
hyperparameter loop, the estimators and the metric — is imported unchanged from
the unbuffered stage, and the unbuffered arm was rerun first as a control and
reproduced all six committed average precisions exactly, so any difference is
attributable to the buffer alone.

Table 20: The effect of a 50-residue training buffer on the position-block split, for the six models rerun, primary tier A set

| Feature set | Unbuffered AP | Buffered AP | Change |
| --- | --- | --- | --- |
| **Structure only (ridge)** | 0.905 | **0.950** | +0.046 |
| Structure only (forest) | 0.916 | 0.889 | −0.027 |
| Full model with ESM-2 (ridge) | 0.887 | 0.889 | +0.002 |
| ESM-2 only (ridge) | 0.848 | 0.853 | +0.005 |
| Frequency only (ridge) | 0.748 | 0.831 | +0.083 |
| Conservation only (ridge) | 0.729 | 0.787 | +0.058 |

The buffer removes 10 to 36 training variants per fold, a median of 19 out of
roughly 95, and all 119 variants are still scored in every arm, so the two
columns are measured on the same test rows.

**The structural advantage survives, and it is not inflated by block-boundary
proximity.** A buffer only ever removes training rows, so a drop was the
expected direction; instead five of the six models move up and only the
structural forest moves down. At this sample size that is the signature of
removing near-duplicate neighbours that were being overfitted rather than of
removing information. Structure remains the best feature group under the buffer,
at 0.950 against frequency's 0.831.

**The margin narrows, and the narrowing is the honest cost of the correction.**
The best structural model beats frequency by +0.168 unbuffered and by +0.119
buffered — but the best structural model is not the same estimator in the two
arms, the forest unbuffered and the ridge buffered. Held to one estimator the
ridge margin moves +0.1565 to +0.1194 and the forest margin +0.1678 to
+0.0582, so the buffer costs between a quarter and two thirds of the margin
depending on which estimator is read. The weaker baselines gain most from the buffer, which
is consistent with their having been the ones most hurt by near-duplicate
training rows, and it means the unbuffered comparison in Table 12 flatters
structure by somewhere between a quarter and two thirds of its margin. A single
buffered run on 119 variants cannot resolve +0.119 from +0.168 with any
confidence; what it does establish is that the structural
advantage is not an artefact of the blocking scheme, which is the question
raised.

#### 3.8.7 The result does not depend on labels of mixed provenance

Seventeen of the 119 primary labels take their numeric value from a
laboratory-selected or clinical-isolate record rather than an engineered one
(Section 2.4). Because the label is what the models are fitted to, that is a
potential confound in its own right: if the structural signal were an artefact
of the weaker measurements, restricting the labels to engineered evidence should
remove it (Table 21).

Every one of the 119 has an engineered record carrying a numeric value, so the
label vector can be recomputed from engineered records alone without dropping
any row, and the two arms are measured on the same 119 variants. Doing so
changes **one** 2-fold class call: HSV-1 UL30 L1007M falls from 3.2-fold across
all records to 1.84-fold on engineered evidence alone, crossing the threshold
from resistant to susceptible. Prevalence moves from 0.731 to 0.723.

Table 21: Average precision under committed and engineered-only labels, for the same six models, position-block split, 119 primary variants

| Feature set | Committed labels | Engineered-only labels | Change |
| --- | --- | --- | --- |
| **Structure only (forest)** | **0.916** | **0.911** | −0.005 |
| Structure only (ridge) | 0.905 | 0.895 | −0.010 |
| Full model with ESM-2 (ridge) | 0.887 | 0.873 | −0.014 |
| ESM-2 only (ridge) | 0.848 | 0.844 | −0.004 |
| Frequency only (ridge) | 0.748 | 0.745 | −0.003 |
| Conservation only (ridge) | 0.729 | 0.715 | −0.014 |

**Every one of the six moves by less than 0.015 and the ranking is unchanged.**
Under leave-one-gene-out the structural forest moves the other way, from 0.868
to 0.925, while the other five again move by less than 0.032. The headline
comparison is therefore not an artefact of label provenance. This is a weak
test by construction — only one label changed class, so the two vectors are
nearly identical and the arms are not independent — and it is reported as a
check that the result survives rather than as evidence in its favour.

## 4. Discussion

The useful product of this work is not a model. It is a table.

The reclassification table changes what is known about 644 catalogued mutations
by supplying the one thing a resistance catalogue structurally cannot contain:
how often each substitution occurs across unselected public genome submissions.
That is not the same as a treatment-naive baseline, and Section 5 states why no
such baseline can be built from this metadata. Eleven entries turn out to
describe the reference sequence rather than the virus. Seven meet the criteria
for reclassification as polymorphisms. Forty-one are common enough that a
diagnostic laboratory will encounter them and currently has nothing with which
to interpret them. Those 41 are concrete and inexpensive phenotyping
targets, each chosen by direct observation rather than by a model.

The predictive analysis is worth reporting chiefly for what it rules out.
Population frequency does not predict phenotype: it sits at its own no-skill
floor under position blocks, which carries the headline results — 0.748 against
a floor of 0.731, a lift of +0.017 against the 0.010 by which a
label-independent ranking is expected to exceed prevalence at this sample
size — and below that floor under leave-one-gene-out, at 0.715. That is not a
failure of the first aim but a statement about disjoint populations: 128 of 644 catalogued mutations are seen in circulating
virus, yet only 14 of 119 phenotyped ones are. The two aims barely overlap, and
conflating them is the easiest mistake available with these results. A reader
tempted to use these frequencies as a resistance score should note that we tried
exactly that, and it does not work.

What does predict phenotype is structural context — and the boundary of that
claim is narrower than the headline figure suggests, in two distinct ways. The
first is mechanistic and the data show it directly: where no bound ligand defines
the active site of the chain in question, the ligand-distance feature returns a
distance to a ligand elsewhere in the structure rather than an active-site
distance, and primase is exactly that case (Section 3.6.1). The second is simply a limit of the data:
helicase scores just as poorly, its site *is* resolved, and with seven labels in
that group we cannot say why. Both genes are among the targets of the arriving
drug class, so the feature that carries the result is the one least able to speak
to the targets that matter next — for primase because the feature is
inapplicable, for helicase because the question is unresolved. Either way, the
apparent strength of the headline figure is substantially a property of
thymidine-kinase structural biology rather than of the method.

Four methodological results here generalise outside HSV, and are likely to be
longer-lived than the biological ones.

**First, grouped cross-validation can manufacture negative correlation out of
noise.** Where the groups differ in mean outcome, the held-out prediction is
pulled away from the held-out group's own mean, and a feature set with no signal
lands below zero rather than at it. A figure quoted against a zero null then
inverts the conclusion. The remedy is cheap: compute the permutation null under
the *same* grouping, permuting the target within groups. Grouping is adopted
precisely because the groups differ systematically, so wherever grouping is
justified, the permutation null is necessary.

**Second, a conservation-matched negative control is uninterpretable unless its
random arm is matched on sample size as well as on class balance.** Matching
discards rows — 64 of 119 survived it here — so a matched arm compared against
the full set differs in two respects at once, and average precision is sensitive
enough to $n$ at this scale that the resulting gap has ambiguous origin. Pairing
each matched draw with a random draw of identical size and class counts is what
makes a gap this small mean what it appears to mean.

**Third, a protein language model can clear every significance test applied to
it and contribute nothing once conservation and structural context are removed.**
Reporting a language-model baseline without a residualisation step invites the
reader to count it as independent evidence when it may be a conservation proxy
with extra steps.

**Fourth, a model can reach an average precision of 0.916 and make no usable
decision at the threshold it was declared against.** Ranking quality and
decision quality are different properties, and a single ranking metric cannot
distinguish them.

Each of these was visible only because the metric hierarchy, the operating point
and the controls were fixed before any result was seen, and each would have
remained invisible under the single-metric reporting common in this literature.
We would urge three things as a minimum for work of this kind: a permutation null
computed under the actual cross-validation grouping, a prevalence floor printed
beside every average precision, and a decision metric reported at a stated
operating point.

Finally, the helicase–primase result has a shelf life. A pre-therapeutic
baseline can be established only before therapy is widespread, and for pritelivir
[4] and amenamevir [5] that window is still open but narrowing. The figures in
Table 11 are offered as a reference point for future surveillance rather than as a
finding of present clinical consequence.

## 5. Limitations

**Label scarcity at the intersection.** Only 14 of the 119 primary phenotyped
variants are observed in circulating virus. The frequency baseline is weak for
structural reasons rather than because frequency is a poor idea, and the fourth
aim's comparison is correspondingly weak.

**Few groups.** The primary set comprises 119 labels across six virus-and-gene
combinations, two of which hold fewer than ten variants. Any claim about
cross-gene generalisation rests on six groups.

**Assay pooling.** Tier A labels pool across laboratories, assays and cell
lines, and the phenotype value is a maximum over drugs and studies, so it is an
upper bound rather than a per-drug value. Between-study assay variation is
unmodelled; a per-study random effect is the honest treatment and is not
implemented here.

**An unresolved site, and one that is resolved and still fails.** UL52 has no
resolved active site, and its ligand-distance feature is therefore not
comparable to the other genes'; Table 13 shows the consequence directly. UL5
*does* have a resolved site — all seven of its primary labels carry
`struct_site_resolved = 1` — so its equally poor average precision is not
explained by the site flag, and is most likely a seven-label group reporting
noise. The unresolved-site bound rests on UL52 alone.

**Six of the 119 primary labels carry no resolved-site flag at all** — two each
in HSV-1 UL23, HSV-1 UL30 and HSV-2 UL23 — where the structural annotation
returned neither 0 nor 1. These six carry no ligand distance and no relative
accessibility either, so they are median-imputed wherever a structural feature
is used, and they are the reason the structural correlations of Table 19 are
measured on 113 rows rather than 119. They are a twentieth of the primary set
and were not excluded from the structure-only models reported in Section 3.6.

**Treatment exposure cannot be stratified, and the stratification was
pre-declared.** The protocol asked for frequencies stratified by a
treatment-naive proxy. **None of the 1,143 retrieved records carries antiviral
treatment history**: GenBank source features populate `strain` for 738 records
and `host` for 978, and treatment for none. The stratification is therefore not
performed and is not claimed. These frequencies describe unselected public
submissions, not a treatment-naive population. What partly substitutes is the
decision, taken before retrieval, to exclude targeted single-gene amplicons from
the denominator, since those submissions are the ones enriched for treatment
failure.

**The retained set is predominantly North American and of largely unrecorded
clinical origin.** The breakdown is in Table 2. Of the 599 retained accessions, 417
carry a country and **350 of those 417 are from the United States**; no other
country contributes more than 12. Origin is missing for 152 of 309 HSV-1
accessions against 30 of 290 HSV-2, so the two viruses are not characterised to the
same depth. Clinical source is populated for 56 records, 44 of them ocular.
These frequencies therefore carry no claim to describe HSV circulating outside
North America, and none at all about how frequency varies by anatomical site.
Study identifiers are resolved for 468 of the 599 and show marked concentration —
two HSV-2 studies contribute 199 of the 290 HSV-2 accessions — which is the
composition the per-submission diagnostics of Section 2.5 exist to expose variant
by variant. A frequency here is a frequency among retained public accessions with
coverage at that site, and nothing stronger.

**The geographic column was absent from the first release and is a corrected
artefact.** GenBank renamed the source qualifier `/country` to `/geo_loc_name`,
and every record in the frozen query uses the new spelling. The release export
read only the old name, so `accession_list.tsv` shipped an empty `country` column
for all 1,143 records while the interim metadata held 709 populated values. The
export now falls back to `geo_loc_name`, the column is repopulated, and nothing
else in the release changed: `master_variant_table.tsv` and
`reclassification_table.tsv` regenerated byte-identical and all seven accession
fates are unchanged. No analysis in this work read the `country` column, which is
why the defect survived to the release stage — and that is itself the point, since
a field nothing consumes is a field nothing tests.

**Absence was recorded without a denominator in the first release, and is a
corrected artefact.** The reclassification stage took each substitution's
denominator from its allele-frequency row, and an unobserved substitution has no
such row. All 516 unobserved entries therefore shipped with `coverage = 0`,
`frequency = 0` and a Wilson interval of exactly $[0, 0]$ — which asserts that
the substitution is absent with no uncertainty whatever, and made a position no
alignment reaches indistinguishable from one where 239 sequences all carry the
reference residue. The denominator is now taken from a per-position coverage
table emitted by the frequency stage, verified against the 747 observed rows
whose coverage was already recorded. 515 of the 516 carry a real denominator of
160 to 300 sequences and a Wilson upper bound between 0.0126 and 0.0234; HSV-1
UL23 H7P, for instance, moves from $[0, 0]$ to $[0, 0.0158]$ on 0 of 239. The
remaining entry, HSV-1 UL29 P597L, lies outside the four genes aligned here, has
no denominator at all, and is now flagged `not_assessed` rather than
`not_observed`: there is no evidence it is absent, only no evidence either way.
`reclassification_table.tsv` and `master_variant_table.tsv` and their recorded
digests change accordingly. **No reclassification decision changes**, because
every such decision requires a positive observation and these rows have none;
what changes is that a reader can now see how hard each absent substitution was
looked for.

**Average precision was computed without grouping tied scores in the first
release, and is a corrected artefact.** The implementation added a precision
term per row rather than per distinct score (Section 2.8), which makes the value
depend on the order the rows occupy in the dataset file. For the coarse feature
sets this was material: the frequency-only ridge takes 17 distinct values over
the 119 primary variants, and permuting the rows moved its average precision
between 0.711 and 0.791 — the released 0.723 sat near the pessimistic end,
against 0.748 under the corrected definition. The repository was internally
inconsistent as a result: the phase 3 baseline summary, which uses
`sklearn`, had carried 0.748 all along while the phase 4 metrics carried 0.723,
and the manuscript quoted the latter. The two now agree. The structural results
are substantially unmoved — structure-only with a forest stays at 0.916, and the
paired-bootstrap difference against frequency moves from +0.162 to +0.166 —
because those models' predictions are near-continuous and carry almost no ties.
What moves is the frequency and conservation baselines, upward, and with them the
lift column of Table 12: frequency no longer sits below its own floor but on it.
The direction of every reported comparison is unchanged, and the count of models
beating frequency after Holm correction rises from three to five.

**Inherited geometry.** HSV-2 structural features are inherited from HSV-1 by
alignment. This is reasonable at the identity the two references actually show
over these genes — 74% for UL23, 83% for UL52, 89% for UL5 and 91% for UL30 —
but it is an assumption, and it is weakest in UL23, where the inheritance has
furthest to travel. It
makes the HSV-1 → HSV-2 transfer direction weaker evidence than it appears, which
is why Section 3.7.1 nominates the opposite direction as the honest one.

**Alignment.** Variant calls come from reference-anchored pairwise alignment,
which resolves each indel without reference to the rest of the population.
Section 2.4 reports the direct test of that choice: a codon-aware multiple
alignment recovers every variant, adds five single-accession variants, and moves
no catalogued entry. The largest frequency shift anywhere is 0.0137, in HSV-2
UL23 T270P, where the two schemes disagree on two of its five carriers; every
other shift is at most 0.0054, and twelve of the 21 that move at all lie in one
indel-prone stretch of HSV-2 UL52 between positions 574 and 600. The limitation is therefore
bounded by measurement rather than argued, but it is not eliminated — a
population with more indel diversity than HSV would not be expected to behave
this well. The selection estimates were tested against the same alternative
alignment and are likewise unchanged for every gene the paper reports, with the
only material movement in HSV-2 UL23, which carries no claim under either
scheme. That set is also the one whose multiple alignment does not reproduce
between calls, as Section 2.4 records: its column count, its MSA pN/pS and the
0.0137 shift are the figures of the committed run rather than values a re-run
must return. Nothing the paper claims rests on them.

**Catalogue fidelity, and how far the primary sources were checked.** The
internal consistency check verifies that the catalogue agrees with the
reference sequence, not that the catalogue is faithful to its primary sources.
Two substitutions passed that check while being queried by an external reader
of this work as possibly misreported relative to their sources; Section 3.2
resolves both against the catalogue's own per-drug records, but that reader's
query was not itself a published audit. For the 48 entries this paper names
individually, Section 2.3 reports how much further the check was taken: every
contributing record was resolved to its primary study, and all 20 studies were
confirmed against Crossref and PubMed, so no entry rests on a reference that
cannot be shown to exist. That is bibliographic verification, and it is not the
same as reading the measurement out of the paper. Only 3 of the 20 have free
full text. One of those three, the study behind HSV-1 UL30 P920S, was checked
against its own table and matched the catalogue exactly; a second, which
supplies records for 15 of the 41, was confirmed to list those substitutions as
natural polymorphisms in isolates it had itself phenotyped by plaque reduction.
For the 17 subscription-only studies the recorded value stands unread, and a
transcription error inside the catalogue would not be caught by anything done
here. The seven reclassification proposals are therefore offered as proposals
for re-measurement, which is the form in which they are least sensitive to this
limitation: each names the substitution, the value on record, the assay and the
paper, so a reader with library access can check any one of them against its
source in a few minutes, and a laboratory can settle it outright in a
recombinant background.

**Temporal cut-off.** The cut-off year for the temporal hold-out was not
pre-declared. All five cut-offs are reported for that reason, and the nominated
primary cut-off is chosen on split balance rather than on performance. Reference
years are resolved from publication metadata and cached with their retrieval
date; a mutation's year is the earliest among its references.

**One pre-declared extension was not attempted, and the reason bounds what this
work can be used for.** A positive-unlabelled formulation would have extended
scoring to variants of unknown significance: **717 variants are observed in
circulating virus with no measured fold change**, 619 of them not catalogued at
all, against the 235 that carry a phenotype. That pool, rather than the labelled
set, is what a clinical laboratory actually encounters. We did not attempt it
because three conditions are unmet. The standard assumption that positives are
selected at random from all positives is contradicted by this study's own central
finding about ascertainment. The class prior, on which such methods almost
entirely depend, cannot be estimated stably from 87 positives. And the only
feature group that works does not cover the pool: 517 of the 717 lie in UL30 and
UL52, and only 317 have a ligand-resolved active site, so a score would be least
trustworthy exactly where it would be most used. The 41 common but unphenotyped
variants in the reclassification table are the assumption-free substitute, being
a phenotyping-priority list derived from observation rather than from a model.

**Clinical use.** No variant score produced in this work should be used to
interpret a patient isolate.

**Pre-registration.** This is not a public pre-registration. The analysis plan
demonstrably predates data acquisition by file timestamp, but it was not
deposited with a third party, and the evidence remains under the authors'
control.

## 6. Conclusions

Most catalogued HSV antiviral resistance mutations have never been checked
against the virus that circulates, and supplying that denominator changes how a
substantial minority of them should be read. Eleven catalogued substitutions are
the majority allele in circulating virus, meaning the reference sequence carries
the minority residue at that position. Seven meet our criteria for
reclassification as polymorphisms. Forty-one are common enough to be encountered
in routine genotyping yet have never been assigned a measured fold change; what
the literature records for them is a qualitative call, and in every one of the
118 records behind them that call is a polymorphism. Of the catalogued substitutions that
are common across these 599 retained accessions, none is strongly resistant by
measurement: above 5% frequency the strongest phenotype in the catalogue is
2.4-fold, nothing reaches five-fold, and the three alleles that appear to combine
circulation with resistance each dissolve on inspection — two on ascertainment,
one on phenotype. That sample is predominantly North American, carries no
treatment history, and was interrogated only at catalogued positions, so these
are statements about it rather than estimates of global prevalence.

Thymidine kinase is under substantially weaker purifying selection than DNA
polymerase, which offers a population-genetic account of why it carries
catalogued substitutions so much more densely. Catalogued helicase–primase
resistance is effectively absent from these accessions, recording a
pre-therapeutic baseline — for this sample and for the catalogued substitutions
— while one can still be established.

Structural context predicts measured resistance considerably better than
population frequency, and it is the only feature group that does so
consistently — best at every temporal cut-off and transferring between the two
viruses. But the result does not track structural resolution alone: thymidine
kinase ranks best, polymerase is intermediate, and helicase shows no skill
despite having a resolved site, while primase, the one gene without one, ranks
below its own floor. The model that ranks variants well makes no usable
decision at the pre-declared two-fold threshold. The appropriate use of this
work is therefore the released reclassification table and the
phenotyping-priority list derived from it, not a variant score.

## Declarations

### Data and code availability

The complete pipeline and all released artefacts are in the project repository
at [REPOSITORY URL], archived at [ARCHIVE DOI]; every path named in this section
and in Table 22 is relative to the repository root. Checksums are deposited
alongside them: `reports/phase4/release_summary.json` records the SHA-256
digest, byte count and row count of each of the three tables the release stage
deposits — the accession list, the master variant table and the reclassification
table — together with the frozen query strings and their retrieval date, so that
a reader can confirm the tables they hold are the tables these results were
computed from. `REPRODUCIBILITY.md` collects those identifiers in one place
— the pinned catalogue commit and its MD5, the two frozen queries and their
timestamps, the re-query check, the released digests, the single seed and the
stage order — together with the one reported figure that does not reproduce
digit for digit. The two provenance tables of Table 22 are written by later stages
and carry no digest; their row counts are given in Table 22 and in the data
dictionary.

Table 22 has the released artefacts. The reclassification table is intended as a
standalone deposited resource and is the study's primary deliverable.

Table 22: Released artefacts

| Artefact | Path | Content |
| --- | --- | --- |
| **Reclassification table** | `data/release/reclassification_table.tsv` | Interpretive flags for all 644 catalogued substitutions, with frequency, Wilson interval and ascertainment diagnostics |
| Frozen accession list | `data/release/accession_list.tsv` | All 1,143 retrieved accessions with the disposition of each |
| Master variant table | `data/release/master_variant_table.tsv` | Per-variant frequencies, intervals and ascertainment diagnostics for all 1,263 variants, catalogued or observed, with features wherever computable |
| Data dictionary | `data/release/DATA_DICTIONARY.md` | Column definitions for every released table, with the enumerated values and their counts |
| Patient-collapse record | `data/interim/patient_collapse.tsv` | The 18 serial isolates removed as repeat samples, each with the record retained in its place, so the grouping can be rejected and the frequencies recomputed |
| Feature correlation matrix | `data/processed/feature_correlation_matrix.tsv` | All pairwise rank correlations across the 17 model features |
| Pre-declaration and compliance audit | `reports/phase4/PRE_DECLARATION.md` | The analysis plan as fixed before data acquisition, audited item by item, with deviations and the pre-declared items not done |
| Alignment sensitivity | `reports/phase4/msa_sensitivity.json` | The codon-aware multiple alignment compared against the pairwise calls, variant by variant |
| Selection alignment sensitivity | `reports/phase2/selection_msa_check.json` | pN/pS re-derived under the codon-aware alignment, per gene and for the Aim 2 contrast, with the pairwise control that reproduces the committed values |
| Re-query check | `reports/phase4/requery_check.json` | The frozen queries re-run after the freeze, with the counts beside the frozen ones and what relaxing the length bound would admit |
| Label provenance | `data/release/tier_provenance_table.tsv` | One row per tier A label: the maximum fold change over all contributing records and over engineered records only, which record and drug each came from, and whether the 2× call differs between them |
| Primary-reference trace | `data/release/primary_reference_table.tsv` | Every phenotype record behind the 7 reclassification candidates, the 41 common unphenotyped substitutions and Table 9's three apparent circulating resistance alleles — 168 rows, with drug, value, assay, strain generation, record-level tier and the DOI of the primary study |
| Figure source values | `reports/phase4/figures/figure_data.json` | Every plotted value for all three figures, so each panel can be checked against its source |
| Pipeline | `scripts/` | 33 files: 30 analysis stages driven in order by `scripts/run_all.py` from a clean checkout under a fixed seed, plus that driver, one unit test and `trace.py`, a reading tool for checking a claim against the records behind it |

Analyses were carried out in Python 3.11 with NumPy 2.4, SciPy 1.17,
scikit-learn 1.9 and Matplotlib 3.11, with Biopython 1.88 [7] for sequence
handling and pyfamsa 0.7 for the multiple alignment of Section 2.4.

### Author contributions

[Author 1]: conceptualisation, methodology, software, formal analysis, writing —
original draft. [Author 2]: data curation, validation, writing — review and
editing. [Author 3]: supervision, funding acquisition, writing — review and
editing. All authors read and approved the final manuscript.

### Funding

This research has been funded by MPCST (Madhya Pradesh Council of Science and
Technology), Bhopal, Madhya Pradesh, India, under the project title
"Computational Approaches to Herpes Simplex Virus (HSV) Protein Sequence Analysis
and Lesion Imaging: Insights and Innovations Engineering – Bioinformatics" and
Project No. 3036/CST/R&D/Phy.&Engg. And Pharmacy/2024-25.

### Competing interests

The authors declare no competing interests.

### Ethics approval

Not applicable. This study analysed only publicly deposited sequence records and
published phenotype data, and involved no human participants, human material or
identifiable personal data.

### Acknowledgements

We express our sincere gratitude to our respected Sr. Director Dr. Manoj Kumar
Deshpande, the respected head of department of Computer Science, Dr. Piyush
Choudhary and the faculty of the Computer Science Department for their constant
guidance, encouragement, and valuable support through the completion of this
work. Also, we are thankful to the MPCST, Bhopal for funding and supporting our
work.

## References

1. Charles OJ, Venturini C, Goldstein RA, Breuer J. HerpesDRG: a comprehensive resource for human herpesvirus antiviral drug resistance genotyping. BMC Bioinformatics. 2024;25(1):279. doi:10.1186/s12859-024-05885-5. PMID: 39192205.

2. Dähne T, Jaki L, Gosert R, et al. Herpes simplex virus and drug resistance — comprehensive update on resistance mutations and implications for clinical management: a narrative review. Clinical Microbiology and Infection. 2025;31(9):1484–1490. doi:10.1016/j.cmi.2025.04.046.

3. Piret J, Boivin G. Resistance of herpes simplex viruses to nucleoside analogues: mechanisms, prevalence, and management. Antimicrobial Agents and Chemotherapy. 2011;55(2):459–472. doi:10.1128/AAC.00615-10. PMID: 21078929.

4. Wald A, Corey L, Timmler B, et al. Helicase–primase inhibitor pritelivir for HSV-2 infection. New England Journal of Medicine. 2014;370(3):201–210. doi:10.1056/NEJMoa1301150. PMID: 24428466.

5. Shiraki K, Yasumoto S, Toyama N, Fukuda H. Amenamevir, a helicase–primase inhibitor, for the optimal treatment of herpes zoster. Viruses. 2021;13(8):1547. doi:10.3390/v13081547.

6. Altschul SF, Gish W, Miller W, Myers EW, Lipman DJ. Basic local alignment search tool. Journal of Molecular Biology. 1990;215(3):403–410. doi:10.1016/S0022-2836(05)80360-2.

7. Cock PJA, Antao T, Chang JT, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics. 2009;25(11):1422–1423. doi:10.1093/bioinformatics/btp163.

8. Henikoff S, Henikoff JG. Amino acid substitution matrices from protein blocks. Proceedings of the National Academy of Sciences. 1992;89(22):10915–10919. doi:10.1073/pnas.89.22.10915.

9. Deorowicz S, Debudaj-Grabysz A, Gudyś A. FAMSA: fast and accurate multiple sequence alignment of huge protein families. Scientific Reports. 2016;6:33964. doi:10.1038/srep33964.

10. Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Molecular Biology and Evolution. 2013;30(4):772–780. doi:10.1093/molbev/mst010.

11. Wilson EB. Probable inference, the law of succession, and statistical inference. Journal of the American Statistical Association. 1927;22(158):209–212. doi:10.1080/01621459.1927.10502953.

12. Nei M, Gojobori T. Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions. Molecular Biology and Evolution. 1986;3(5):418–426. doi:10.1093/oxfordjournals.molbev.a040410.

13. Jukes TH, Cantor CR. Evolution of protein molecules. In: Munro HN, ed. Mammalian Protein Metabolism. Academic Press; 1969:21–132. doi:10.1016/B978-1-4832-3211-9.50009-7.

14. Berman HM, Westbrook J, Feng Z, et al. The Protein Data Bank. Nucleic Acids Research. 2000;28(1):235–242. doi:10.1093/nar/28.1.235.

15. Shrake A, Rupley JA. Environment and exposure to solvent of protein atoms. Lysozyme and insulin. Journal of Molecular Biology. 1973;79(2):351–371. doi:10.1016/0022-2836(73)90011-9.

16. Tien MZ, Meyer AG, Sydykova DK, Spielman SJ, Wilke CO. Maximum allowed solvent accessibilities of residues in proteins. PLoS ONE. 2013;8(11):e80635. doi:10.1371/journal.pone.0080635. PMID: 24278298.

17. Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science. 2023;379(6637):1123–1130. doi:10.1126/science.ade2574. PMID: 36927031.

18. Meier J, Rao R, Verkuil R, Liu J, Sercu T, Rives A. Language models enable zero-shot prediction of the effects of mutations on protein function. Advances in Neural Information Processing Systems. 2021;34:29287–29303.

19. Roberts DR, Bahn V, Ciuti S, et al. Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. Ecography. 2017;40(8):913–929. doi:10.1111/ecog.02881.

20. Varma S, Simon R. Bias in error estimation when using cross-validation for model selection. BMC Bioinformatics. 2006;7:91. doi:10.1186/1471-2105-7-91.

21. Hoerl AE, Kennard RW. Ridge regression: biased estimation for nonorthogonal problems. Technometrics. 1970;12(1):55–67. doi:10.1080/00401706.1970.10488634.

22. Breiman L. Random forests. Machine Learning. 2001;45(1):5–32. doi:10.1023/A:1010933404324.

23. Davis J, Goadrich M. The relationship between precision–recall and ROC curves. In: Proceedings of the 23rd International Conference on Machine Learning. 2006:233–240. doi:10.1145/1143844.1143874.

24. Matthews BW. Comparison of the predicted and observed secondary structure of T4 phage lysozyme. Biochimica et Biophysica Acta. 1975;405(2):442–451. doi:10.1016/0005-2795(75)90109-9.

25. Spearman C. The proof and measurement of association between two things. The American Journal of Psychology. 1904;15(1):72–101. doi:10.2307/1412159.

26. Efron B. Bootstrap methods: another look at the jackknife. The Annals of Statistics. 1979;7(1):1–26. doi:10.1214/aos/1176344552.

27. Holm S. A simple sequentially rejective multiple test procedure. Scandinavian Journal of Statistics. 1979;6(2):65–70.

28. Bestman-Smith J, Boivin G. Drug resistance patterns of recombinant herpes simplex virus DNA polymerase mutants generated with a set of overlapping cosmids and plasmids. Journal of Virology. 2003;77(14):7820–7829. doi:10.1128/JVI.77.14.7820-7829.2003. PMID: 12829822.

29. Kakiuchi S, Tsuji M, Nishimura H, Yoshikawa T, Wang L, Takayama-Ito M, et al. Association of the Emergence of Acyclovir-Resistant Herpes Simplex Virus Type 1 With Prognosis in Hematopoietic Stem Cell Transplantation Patients. The Journal of Infectious Diseases. 2017;215(6):865–873. doi:10.1093/infdis/jix042. PMID: 28453848.

30. Sauerbrei A, Deinhardt S, Zell R, Wutzler P. Phenotypic and genotypic characterization of acyclovir-resistant clinical isolates of herpes simplex virus. Antiviral Research. 2010;86(3):246–252. doi:10.1016/j.antiviral.2010.03.002. PMID: 20211650.

31. Stránská R, van Loon AM, Polman M, Beersma MF, Bredius RG, Lankester AC, et al. Genotypic and phenotypic characterization of acyclovir-resistant herpes simplex viruses isolated from haematopoietic stem cell transplant recipients. Antiviral Therapy. 2004;9(4):565–575. doi:10.1177/135965350400900413. PMID: 15456088.

32. Sauerbrei A, Vödisch S, Bohn K, Schacke M, Gronowitz S. Screening of herpes simplex virus type 1 isolates for acyclovir resistance using DiviTum® assay. Journal of Virological Methods. 2013;188(1-2):70–72. doi:10.1016/j.jviromet.2012.12.001. PMID: 23246510.

33. Labrunie T, Ducastelle S, Domenech C, Ader F, Morfin F, Frobert E. UL23, UL30, and UL5 characterization of HSV1 clinical strains isolated from hematology department patients. Antiviral Research. 2019;168:114–120. doi:10.1016/j.antiviral.2019.05.012. PMID: 31152759.

34. Kaspar M, Bohn-Wippert K, Bellstedt P, Häfner S, Görlach M, Sauerbrei A. Stepwise characterization of non-synonymous mutations in the HSV-1 thymidine kinase gene by different functional assays. Journal of Virological Methods. 2017;247:51–57. doi:10.1016/j.jviromet.2017.05.013. PMID: 28576448.

35. Brunnemann AK, Hoffmann A, Deinhardt-Emmer S, Nagel CH, Rose R, Fickenscher H, et al. Relevance of non-synonymous thymidine kinase mutations for antiviral resistance of recombinant herpes simplex virus type 2 strains. Antiviral Research. 2018;152:53–57. doi:10.1016/j.antiviral.2018.02.004. PMID: 29427675.

36. Bohn-Wippert K, Schmidt S, Runtze A, Zell R, Sauerbrei A. Resistance testing of clinical herpes simplex virus type 2 isolates collected over 4 decades. International Journal of Medical Microbiology. 2015;305(7):644–651. doi:10.1016/j.ijmm.2015.08.014. PMID: 26338148.

37. Glasgow HL, Zhu H, Xie H, Kenkel EJ, Lee C, Huang ML, et al. Genotypic testing improves detection of antiviral resistance in human herpes simplex virus. Journal of Clinical Virology. 2023;167:105554. doi:10.1016/j.jcv.2023.105554. PMID: 37586184.

38. Pardeiro M, Cuenca-Estrella M, Fernández-Clúa MA, Santos-O'Connor F, Tabarés E, Gadea I. Characterisation of penciclovir resistant acyclovir sensitive herpes simplex virus type 2 isolated from an AIDS patient. Journal of Medical Virology. 2004;73(1):60–64. doi:10.1002/jmv.20061. PMID: 15042649.

39. Chibo D, Druce J, Sasadeusz J, Birch C. Molecular analysis of clinical isolates of acyclovir resistant herpes simplex virus. Antiviral Research. 2004;61(2):83–91. doi:10.1016/j.antiviral.2003.08.018. PMID: 14670581.

40. Morfin F, Souillet G, Bilger K, Ooka T, Aymard M, Thouvenot D. Genetic characterization of thymidine kinase from acyclovir-resistant and -susceptible herpes simplex virus type 1 isolated from bone marrow transplant recipients. The Journal of Infectious Diseases. 2000;182(1):290–293. doi:10.1086/315696. PMID: 10882609.

41. Kudo E, Shiota H, Naito T, Satake K, Itakura M. Polymorphisms of thymidine kinase gene in herpes simplex virus type 1: analysis of clinical isolates from herpetic keratitis patients and laboratory strains. Journal of Medical Virology. 1998;56(2):151–158. doi:10.1002/(SICI)1096-9071(199810)56:2<151::AID-JMV9>3.0.CO;2-7. PMID: 9746072.

42. Burrel S, Deback C, Agut H, Boutolleau D. Genotypic characterization of UL23 thymidine kinase and UL30 DNA polymerase of clinical isolates of herpes simplex virus: natural polymorphism and mutations associated with resistance to antivirals. Antimicrobial Agents and Chemotherapy. 2010;54(11):4833–4842. doi:10.1128/AAC.00669-10. PMID: 20733037.

43. van Velzen M, Missotten T, van Loenen FB, Meesters RJ, Luider TM, Baarsma GS, et al. Acyclovir-resistant herpes simplex virus type 1 in intra-ocular fluid samples of herpetic uveitis patients. Journal of Clinical Virology. 2013;57(3):215–221. doi:10.1016/j.jcv.2013.03.014. PMID: 23582986.

44. Duan R, de Vries RD, van Dun JM, van Loenen FB, Osterhaus AD, Remeijer L, et al. Acyclovir susceptibility and genetic characteristics of sequential herpes simplex virus type 1 corneal isolates from patients with recurrent herpetic keratitis. The Journal of Infectious Diseases. 2009;200(9):1402–1414. doi:10.1086/606028. PMID: 19795980.

45. Bohn K, Zell R, Schacke M, Wutzler P, Sauerbrei A. Gene polymorphism of thymidine kinase and DNA polymerase in clinical strains of herpes simplex virus. Antiviral Therapy. 2011;16(7):989–997. doi:10.3851/IMP1852. PMID: 22024514.

46. Schmidt S, Bohn-Wippert K, Schlattmann P, Zell R, Sauerbrei A. Sequence Analysis of Herpes Simplex Virus 1 Thymidine Kinase and DNA Polymerase Genes from over 300 Clinical Isolates from 1973 to 2014 Finds Novel Mutations That May Be Relevant for Development of Antiviral Resistance. Antimicrobial Agents and Chemotherapy. 2015;59(8):4938–4945. doi:10.1128/AAC.00977-15. PMID: 26055375.

47. Burrel S, Bonnafous P, Hubacek P, Agut H, Boutolleau D. Impact of novel mutations of herpes simplex virus 1 and 2 thymidine kinases on acyclovir phosphorylation activity. Antiviral Research. 2012;96(3):386–390. doi:10.1016/j.antiviral.2012.09.016. PMID: 23041200.

48. Schalkwijk HH, Shewakramani NR, Das K, Andrei G, Snoeck R. Combination of ganciclovir and trifluridine prevents drug-resistance emergence in HSV-1. Antimicrobial Agents and Chemotherapy. 2024;68(5):e00110-24. doi:10.1128/aac.00110-24. PMID: 38619252.

49. Gaudreau A, Hill E, Balfour HH, Erice A, Boivin G. Phenotypic and genotypic characterization of acyclovir-resistant herpes simplex viruses from immunocompromised patients. The Journal of Infectious Diseases. 1998;178(2):297–303. doi:10.1086/515626. PMID: 9697707.

50. Bestman-Smith J, Schmit I, Papadopoulou B, Boivin G. Highly reliable heterologous system for evaluating resistance of clinical herpes simplex virus isolates to nucleoside analogues. Journal of Virology. 2001;75(7):3105–3110. doi:10.1128/JVI.75.7.3105-3110.2001. PMID: 11238837.

51. Schubert A, Gentner E, Bohn K, Schwarz M, Mertens T, Sauerbrei A. Single nucleotide polymorphisms of thymidine kinase and DNA polymerase genes in clinical herpes simplex virus type 1 isolates associated with different resistance phenotypes. Antiviral Research. 2014;107:16–22. doi:10.1016/j.antiviral.2014.03.015. PMID: 24747042.

52. Brunnemann AK, Liermann K, Deinhardt-Emmer S, Maschkowitz G, Pohlmann A, Sodeik B, et al. Recombinant herpes simplex virus type 1 strains with targeted mutations relevant for aciclovir susceptibility. Scientific Reports. 2016;6:29903. doi:10.1038/srep29903. PMID: 27426251.

53. Inagaki T, Satoh M, Fujii H, Yamada S, Shibamura M, Yoshikawa T, et al. Acyclovir sensitivity and neurovirulence of herpes simplex virus type 1 with amino acid substitutions in the viral thymidine kinase gene, which were detected in the patients with intractable herpes simplex encephalitis previously reported. Japanese Journal of Infectious Diseases. 2018;71(5):343–349. doi:10.7883/yoken.JJID.2018.176. PMID: 29848849.
