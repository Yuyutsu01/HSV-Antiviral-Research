# Data dictionary — release tables

Five files, all tab-separated, UTF-8, with a header row. The SHA-256 checksum,
byte count and row count of the first three are in
`reports/phase4/release_summary.json`; the last two are written by later stages
of the pipeline and carry no checksum.

| File | Rows | What it is |
| --- | --- | --- |
| `accession_list.tsv` | 1,143 | Every GenBank accession the frozen query returned, with its fate |
| `master_variant_table.tsv` | 1,263 | One row per unique variant, catalogued or observed |
| `reclassification_table.tsv` | 644 | The deposited resource: every catalogued HSV mutation with its population frequency |
| `tier_provenance_table.tsv` | 119 | One row per tier A label: the maximum fold change over all contributing records and over engineered records only, which record and drug each came from, and whether the 2× call differs between them |
| `primary_reference_table.tsv` | 168 | Every phenotype record behind the 7 reclassification candidates, the 41 common unphenotyped substitutions and the three apparent circulating resistance alleles, with drug, value, assay, strain generation, record-level tier and the DOI of the primary study |

Reference coordinates are **NC_001806** (HSV-1) and **NC_001798** (HSV-2)
throughout. Positions are 1-based amino-acid positions in the reference protein.

---

## `accession_list.tsv`

The frozen accession list. It records what was **excluded** as well as what was
kept, because a list of only the 599 analysed isolates is not reproducible: a
reader could not tell whether an absent accession was missed by the query or
dropped by a filter.

| Column | Type | Meaning |
| --- | --- | --- |
| `accession` | text | GenBank nucleotide accession |
| `virus` | HSV1 / HSV2 | Assigned by the taxonomic query, not by sequence |
| `fate` | enum | See below |
| `fate_detail` | text | Reason specifics: QC flags, the retained duplicate, the host, the strain name |
| `n_genes_analysed` | int | Of the four target genes, how many contributed variant calls |
| `genes_analysed` | text | Semicolon-separated gene names |
| `study_key` | text | Submission grouping used for leave-one-study-out; empty where unrecoverable |
| `pubmed` | text | PubMed ID where the record carries one |
| `collection_year`, `country`, `host` | text | As annotated in GenBank, not normalised. `country` is taken from the source qualifier `/geo_loc_name` (formerly `/country`) and keeps GenBank's sub-national detail, e.g. `USA: Miami, FL`; empty where the record annotates no origin (182 of the 599 analysed) |
| `is_lab_strain` | 0/1 | Laboratory-strain heuristic |
| `strain` | text | Strain or isolate name as annotated |
| `query_term`, `query_date` | text | The frozen query and when it ran |

### `fate` values

| Value | n | Meaning |
| --- | --- | --- |
| `analysed` | 599 | Contributed variant calls to at least one gene |
| `excluded_downstream_filter` | 286 | Had a passing CDS and was removed as a duplicate: 281 identical sequences across all four target genes, 5 an identical strain name |
| `excluded_no_cds_extracted` | 168 | No target-gene CDS could be extracted; usually an unannotated or partial record |
| `excluded_cds_qc` | 28 | Every extracted CDS failed QC; `fate_detail` names the flags. An accession that passed on one gene and failed on another entered the 943 pool and is recorded under the filter that actually removed it |
| `excluded_laboratory_strain` | 30 | Laboratory-adapted strain |
| `excluded_patient_duplicate` | 18 | Serial isolate from a patient already represented; `fate_detail` names the retained record |
| `excluded_non_human_host` | 14 | Non-human host annotation |

**`fate` is reconstructed, not logged at the moment of exclusion.** It is
derived by replaying the filters against the intermediate tables, so the
category is reliable but a record failing two filters is attributed to whichever
is checked first. The order is: analysed → patient duplicate → laboratory strain
→ non-human host → CDS QC → no CDS → downstream. The pipeline itself checks the laboratory-strain and host filters before de-duplication, so the two orders differ; they disagree on four records, each meeting two filters.

---

## `master_variant_table.tsv`

One row per unique `(virus, gene, position, ref_aa, alt_aa)`. This is the union
of the catalogue and the observed population, **not their intersection** — that
disjunction is the project's central finding, so either `in_catalogue` or
`observed` may be 0.

| 1,263 rows | |
| --- | --- |
| in the catalogue | 644 |
| observed in circulating virus | 747 |
| **both** | **128** |
| catalogue only | 516 |
| observed only | 619 |
| with a measured phenotype (in the model dataset) | 235 |
| with structural features | 966 |
| with ESM-2 scores | 1,262 |

### Columns

**Identity:** `virus`, `gene`, `position`, `ref_aa`, `alt_aa`, `aa_change`.

**Catalogue side** — empty when `in_catalogue = 0`:

| Column | Meaning |
| --- | --- |
| `in_catalogue` | 0/1, present in HerpesDRG with `status == "A"` |
| `evidence_tier` | `A_engineered` (133), `B_lab_selected` (66), `C_clinical_isolate` (445). Strongest tier available for that mutation |
| `n_refs` | Independent references |
| `drugs_tested` | Semicolon-separated |
| `max_fold_change` | Maximum EC50 fold change across drugs and studies. Pooled, so it is an upper bound, not a per-drug value |
| `resistant_at_2x` | 0/1 at the declared threshold; empty where no numeric fold change exists |

**Population side** — empty when `observed = 0`:

| Column | Meaning |
| --- | --- |
| `observed` | 0/1, seen in at least one analysed isolate |
| `count` | Isolates carrying the allele, after patient-level collapse |
| `coverage` | Sequences with a called residue at that position, whether or not the allele was seen. 0 only where no retained sequence covers the position at all, which is one row (HSV-1 UL29 P597L, outside the four aligned genes) |
| `frequency` | `count / coverage`, and 0 where `count` is 0 and `coverage` is not |
| `ci_low`, `ci_high` | Wilson score interval, 95%. For an unobserved allele this is `[0, upper]` with the upper bound set by `coverage`: between 0.0126 and 0.0234 across the 515 unobserved callable rows. It is `[0, 0]` only for the single `not_assessed` row, where there is no denominator |

A `coverage` of 0 was recorded for every unobserved substitution in the first
release, which made `frequency` an undefined 0/0 and the interval `[0, 0]` for
516 rows, asserting absence with no uncertainty and hiding the difference
between a position no alignment reaches and one where 239 isolates all carry the
reference residue. The denominator now comes from a per-position coverage table.
No reclassification verdict changed, since every verdict needs a positive
observation; the recorded SHA-256 digests of this table and of
`master_variant_table.tsv` did change.

**Ascertainment** — the columns that decide whether a frequency is real:

| Column | Meaning |
| --- | --- |
| `n_studies_carrying` | Distinct submissions carrying the allele |
| `loso_min_freq` | Lowest frequency under leave-one-study-out |
| `max_study_share` | Largest share of carriers from a single study. 1.00 means every carrier came from one submission |
| `study_dominated` | 1 if dropping one study cuts the frequency by more than half |
| `frequency_band`, `flag` | See the reclassification table below |

**Features** — present wherever computable, independently of phenotype:

| Column | Meaning |
| --- | --- |
| `cons_site_variability` | Non-synonymous fraction at the site, measured against the **population consensus**, not the reference |
| `cons_site_coverage` | Isolates contributing |
| `struct_rsa` | Relative solvent accessibility, Shrake–Rupley over Tien et al. maxima |
| `struct_dist_to_ligand` | Ångström to the nearest bound ligand heavy atom |
| `struct_site_resolved` | 0 if the structure has no ligand-defined site for that gene. **Always 0 for UL52** — its nearest ligand belongs to a neighbouring subunit, median distance 42 Å, so `struct_dist_to_ligand` is not an active-site measure there |
| `struct_pdb_id` | Source entry: 1vtk (UL23), 8exx (UL30), 9vlq (UL5), 9nnp (UL52) |
| `struct_inherited` | 1 for HSV-2 rows, whose geometry is inherited from HSV-1 structures by pairwise alignment because no HSV-2 structures exist for these genes |
| `esm2_masked_marginal` | ESM-2 650M masked-marginal score, `log P(alt) − log P(ref)` at the masked position |
| `esm2_ref_logprob` | Reference-residue log probability |
| `in_model_dataset` | 1 if the variant carried a numeric fold change and entered Aim 4 |

---

## `reclassification_table.tsv`

The deposited resource. Every catalogued HSV mutation in the four target genes,
with its measured population frequency and the ascertainment checks needed to
decide whether that frequency means anything. Same columns as the catalogue and
population sides above, plus:

### `frequency_band`

| Value | n | Definition |
| --- | --- | --- |
| `not_observed` | 515 | Sought at a covered position and absent from all analysed isolates |
| `not_assessed` | 1 | No analysed isolate covers that position, so absence cannot be asserted |
| `singleton` | 45 | Exactly one carrier |
| `rare` | 21 | Two or more carriers, at or below 1% — the comparison is `freq > 0.01`, so four entries at exactly 1% sit here |
| `uncommon_polymorphism` | 36 | Above 1%, at or below 10% |
| `common_polymorphism` | 15 | Above 10%, at or below 50% |
| `majority_allele` | 11 | Above 50% — the reference carries the minority residue |

### `flag`

The interpretive verdict. **These are hypotheses for review, not clinical
determinations.**

| Value | n | Meaning |
| --- | --- | --- |
| `not_observed` | 515 | Looked for in the 160 to 300 isolates covering that position and not found |
| `not_assessed` | 1 | No coverage at that position: no evidence of absence, as distinct from evidence of absence |
| `consistent_rare` | 60 | Rare in circulation, as a resistance determinant should be |
| `unphenotyped_but_common` | 41 | Between 1% and 50% in circulation, no measured fold change. The group most in need of phenotyping. Eight further substitutions exceed 1% with no fold change on record, but are above 50% and so flagged `reference_artifact` |
| `reference_artifact` | 10 | Majority allele with no measured resistance: the reference sequence, not the virus, is the outlier |
| `reclassify_as_polymorphism` | 7 | Catalogued as resistance-associated, between 1% and 50% in circulation, fold change at or below threshold. The upper bound matters: HSV-1 UL23 N23S and K36E sit at 91% with a fold change of 1 and are `reference_artifact`, not candidates |
| `consistent_with_resistance` | 6 | Rare and phenotypically resistant |
| `circulating_resistance_allele` | 3 | Common **and** phenotypically resistant. **Two fail ascertainment, one fails on phenotype** — see below |
| `majority_allele_with_measured_resistance` | 1 | Majority allele with a measured fold change above threshold |

### Read `circulating_resistance_allele` with the ascertainment columns

These three are the most consequential rows in the table, and none of them
supports a claim of circulating resistance — but **they fail for two different
reasons, and only two of the three fail on ascertainment**:

| Variant | Freq | Carriers | Studies | `max_study_share` | `loso_min_freq` | Fold change | Why it does not stand |
| --- | --- | --- | --- | --- | --- | --- | --- |
| HSV-1 UL23 R222C | 0.046 | 11 | 3 | 0.73 | 0.0134 | 98× | 8 of 11 carriers from one submission; frequency falls 3.4× on dropout |
| HSV-1 UL23 R176Q | 0.017 | 4 | 1 | 1.00 | 0.0 | 200× | Every carrier from a single submission; drops to zero on dropout |
| HSV-1 UL23 R41H | 0.051 | 12 | 5 | 0.33 | 0.0381 | 2.3× | **Ascertainment is sound.** It fails on phenotype: the 2.3× is the foscarnet value of one recombinant-BAC study, and foscarnet needs no thymidine-kinase activation. For aciclovir, the drug UL23 does activate, the three studies give 0.8–1.1× |

R222C and R176Q are ascertainment artefacts, and `study_dominated = 1` catches
both. R41H is not an artefact — it is a genuine 5% polymorphism seen across five
submissions — and `study_dominated = 0` correctly passes it. What disqualifies
it is the drug the fold change belongs to. Its three catalogue records give
aciclovir 1.0×, 0.8× and a polymorphism call, penciclovir 1.1× and brivudine
1.0×; the 2.3× that put it over the threshold is the foscarnet reading of one
of them. Foscarnet inhibits the UL30 polymerase directly and needs no
thymidine-kinase activation, so a UL23 substitution has no mechanism by which
to shift it. That is a question about the catalogue's phenotype, and about the
maximum-over-drugs rule that reads it, not about sequence ascertainment.

So a flag of `circulating_resistance_allele` is an invitation to check both
sides: `max_study_share` and `loso_min_freq` for whether the frequency is real,
and `max_fold_change` against the 2× threshold for whether the phenotype is.
Filtering on `study_dominated = 0` alone would have retained R41H.
