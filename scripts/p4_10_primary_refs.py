"""Per-entry primary-reference provenance for the reclassification candidates.

Flag 5 of the senior review asked that the seven `reclassify_as_polymorphism`
and 41 `unphenotyped_but_common` entries be traceable to primary papers rather
than to the catalogue as a whole. This script builds that trace, and extends it
to the three `circulating_resistance_allele` entries of Table 9, whose records
Section 3.2 argues from drug by drug. The three are counted separately: see
SECTION_31_FLAGS below for why.

For every such entry it collects, from the catalogue source rows, each
phenotype record that contributed to the entry: the drug, the recorded value,
whether that value is numeric or a qualitative call, the assay, the strain
generation (and hence the evidence tier of that individual record), and the
DOI of the paper the record is attributed to.

Two things the aggregation in `phase0_audit.py` deliberately discards are
recovered here, because both turned out to matter for the write-up:

  * qualitative calls ("Polymorphism", "Resistant"), which never enter
    `max_fold_change` and so are invisible in the release table; and
  * the evidence tier of the *individual record* carrying the maximum fold
    change, which can be weaker than the entry's retained tier, since the
    retained tier is the strongest across records while the fold change is
    the maximum across records.

Outputs
    data/release/primary_reference_table.tsv  one row per entry x record
    reports/phase4/primary_refs.json          summary counts for the paper
"""

import collections
import csv
import json
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CATALOGUE = os.path.join(ROOT, "data", "raw", "herpesdrg-db.tsv")
RECLASS = os.path.join(ROOT, "data", "release", "reclassification_table.tsv")
OUT_TSV = os.path.join(ROOT, "data", "release", "primary_reference_table.tsv")
OUT_JSON = os.path.join(ROOT, "reports", "phase4", "primary_refs.json")

DRUGS = ["Ganciclovir", "Aciclovir", "Cidofovir", "Foscarnet", "Brincidofovir",
         "Letermovir", "Brivudine", "Penciclovir", "Tomeglovir", "Maribavir",
         "Cyclopropavir", "Amenamevir", "Pritelivir"]

# Same mapping as phase0_audit.py, repeated rather than imported so this
# script can be read on its own.
TIER_MAP = {
    "recombinant bac": "A_engineered",
    "marker transfer": "A_engineered",
    "lab induced strain": "B_lab_selected",
    "lab derived mutant": "B_lab_selected",
    "drug induced lab mutant": "B_lab_selected",
    "isolated strain": "C_clinical_isolate",
}
TIER_ORDER = ["A_engineered", "B_lab_selected", "C_clinical_isolate", "Z_unknown"]

# The 48 entries Section 3.1 names individually. Every count Section 2.3
# quotes is a statement about these, so they stay the counting set.
SECTION_31_FLAGS = ("reclassify_as_polymorphism", "unphenotyped_but_common")
# Table 9's three alleles. Section 3.2 argues from which drug each of their
# records measured, so they need the same per-record release as the other two
# flags, reported separately.
SECTION_32_FLAGS = ("circulating_resistance_allele",)
FLAGS = SECTION_31_FLAGS + SECTION_32_FLAGS


def tier_of(strain_generation):
    return TIER_MAP.get(strain_generation.strip().lower(), "Z_unknown")


def is_numeric(value):
    try:
        float(value)
        return True
    except ValueError:
        return False


def normalise_doi(raw):
    """Strip any resolver prefix so DOIs compare equal across records."""
    return re.sub(r"^(https?://)?(dx\.)?doi\.org/", "", raw.strip(), flags=re.I)


def read_tsv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    entries = read_tsv(RECLASS)
    # Only `status == A` rows, the same filter phase0_audit.py and
    # p3_08_tier_provenance.py apply. Without it the catalogue's
    # withdrawn and superseded records come back as primary references:
    # thirteen rows, five studies and two qualitative resistance calls
    # that the analysed catalogue does not contain, and that the
    # reclassification table these entries come from never saw.
    catalogue = [r for r in read_tsv(CATALOGUE)
                 if r["status"].strip() == "A"]

    by_variant = collections.defaultdict(list)
    for row in catalogue:
        key = (row["virus"].strip(), row["gene"].strip(), row["aa_change"].strip())
        by_variant[key].append(row)

    selected = [e for e in entries if e["flag"] in FLAGS]
    out_rows = []
    per_entry = {}

    for entry in selected:
        key = (entry["virus"], entry["gene"], entry["aa_change"])
        records = by_variant.get(key, [])
        if not records:
            raise AssertionError("no catalogue record for %s" % (key,))

        numeric, qualitative, dois = [], [], set()
        for rec in records:
            rec_tier = tier_of(rec["strain_generation"])
            doi = normalise_doi(rec["ref_doi"])
            if doi:
                dois.add(doi)
            for drug in DRUGS:
                value = rec.get(drug, "").strip()
                if not value:
                    continue
                kind = "numeric" if is_numeric(value) else "qualitative"
                (numeric if kind == "numeric" else qualitative).append(
                    (drug, value, rec_tier, doi))
                out_rows.append({
                    "virus": entry["virus"],
                    "gene": entry["gene"],
                    "aa_change": entry["aa_change"],
                    "flag": entry["flag"],
                    "entry_frequency": entry["frequency"],
                    "entry_evidence_tier": entry["evidence_tier"],
                    "entry_max_fold_change": entry["max_fold_change"],
                    "mutation_id": rec["mutation_id"],
                    "drug": drug,
                    "value": value,
                    "value_kind": kind,
                    "assay": rec["test_method"].strip(),
                    "strain_generation": rec["strain_generation"].strip(),
                    "record_evidence_tier": rec_tier,
                    "ref_doi": doi,
                    "ref_title": rec["ref_title"].strip(),
                })

        # The record-level tier that actually carries the entry's maximum
        # fold change, which the release table does not expose.
        fc_tier = ""
        if numeric:
            top = max(float(v) for _, v, _, _ in numeric)
            tiers = {t for _, v, t, _ in numeric if float(v) == top}
            fc_tier = next(t for t in TIER_ORDER if t in tiers)

        per_entry["%s:%s:%s" % key] = {
            "flag": entry["flag"],
            "frequency": float(entry["frequency"]),
            "entry_evidence_tier": entry["evidence_tier"],
            "max_fold_change": entry["max_fold_change"],
            "fold_change_record_tier": fc_tier,
            "tier_differs_from_fold_change_record":
                bool(fc_tier) and fc_tier != entry["evidence_tier"],
            "n_numeric_values": len(numeric),
            "n_qualitative_values": len(qualitative),
            "qualitative_calls": sorted({v for _, v, _, _ in qualitative}),
            "has_resistant_call": any(
                "resist" in v.lower() for _, v, _, _ in qualitative),
            "primary_dois": sorted(dois),
        }

    fieldnames = list(out_rows[0].keys())
    with open(OUT_TSV, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    s31_rows = [r for r in out_rows if r["flag"] in SECTION_31_FLAGS]
    s32_rows = [r for r in out_rows if r["flag"] in SECTION_32_FLAGS]
    s31 = [e for e in selected if e["flag"] in SECTION_31_FLAGS]
    s32 = [e for e in selected if e["flag"] in SECTION_32_FLAGS]
    all_dois = sorted({r["ref_doi"] for r in s31_rows if r["ref_doi"]})
    s32_dois = sorted({r["ref_doi"] for r in s32_rows if r["ref_doi"]})
    summary = {
        "n_entries": len(s31),
        "n_by_flag": dict(collections.Counter(e["flag"] for e in s31)),
        "n_records": len(s31_rows),
        "n_unique_primary_dois": len(all_dois),
        "unique_primary_dois": all_dois,
        "section_3_2_alleles": {
            "note": "Table 9's circulating_resistance_allele entries. Counted "
                    "apart from the Section 3.1 set because every figure "
                    "Section 2.3 quotes -- the qualitative call counts, the 20 "
                    "distinct studies, the 3 with free full text -- was "
                    "derived and verified over those 48 entries alone.",
            "n_entries": len(s32),
            "n_records": len(s32_rows),
            "n_unique_primary_dois": len(s32_dois),
            "unique_primary_dois": s32_dois,
            "dois_not_in_the_section_3_1_set": sorted(
                set(s32_dois) - set(all_dois)),
            "qualitative_call_counts": dict(collections.Counter(
                r["value"] for r in s32_rows
                if r["value_kind"] == "qualitative")),
        },
        "entries_with_no_primary_doi": sorted(
            k for k, v in per_entry.items() if not v["primary_dois"]),
        "reclassify_entries_with_resistant_call": sorted(
            k for k, v in per_entry.items()
            if v["flag"] == "reclassify_as_polymorphism" and v["has_resistant_call"]),
        "unphenotyped_entries_with_resistant_call": sorted(
            k for k, v in per_entry.items()
            if v["flag"] == "unphenotyped_but_common" and v["has_resistant_call"]),
        "unphenotyped_entries_with_any_numeric_value": sorted(
            k for k, v in per_entry.items()
            if v["flag"] == "unphenotyped_but_common" and v["n_numeric_values"]),
        "qualitative_call_counts": dict(collections.Counter(
            r["value"] for r in s31_rows if r["value_kind"] == "qualitative")),
        "entries_where_tier_and_fold_change_differ": sorted(
            k for k, v in per_entry.items()
            if v["tier_differs_from_fold_change_record"]),
        "entries": per_entry,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)

    print("entries: %d (%s)" % (len(s31), summary["n_by_flag"]))
    print("entry x record rows: %d" % len(s31_rows))
    print("unique primary DOIs: %d" % len(all_dois))
    print("Section 3.2 alleles: %d entries, %d records, %d DOIs (%d new)"
          % (len(s32), len(s32_rows), len(s32_dois),
             len(summary["section_3_2_alleles"]
                 ["dois_not_in_the_section_3_1_set"])))
    print("entries with no primary DOI: %d" % len(summary["entries_with_no_primary_doi"]))
    print("qualitative calls: %s" % summary["qualitative_call_counts"])
    print("reclassify entries with a resistant call: %s"
          % summary["reclassify_entries_with_resistant_call"])
    print("unphenotyped entries with a resistant call: %s"
          % summary["unphenotyped_entries_with_resistant_call"])
    print("unphenotyped entries with any numeric value: %s"
          % summary["unphenotyped_entries_with_any_numeric_value"])
    print("tier != fold-change record tier: %s"
          % summary["entries_where_tier_and_fold_change_differ"])
    print("wrote %s" % OUT_TSV)
    print("wrote %s" % OUT_JSON)


if __name__ == "__main__":
    main()
