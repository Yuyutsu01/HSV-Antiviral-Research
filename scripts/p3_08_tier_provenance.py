"""Which record actually carries each tier A label's fold change, and what
happens to the primary result if only engineered measurements are allowed.

A reviewer pointed out that describing the 119 primary labels as engineered
single-mutation measurements overstates their provenance. The catalogue's
evidence tier for an entry is the *strongest* tier across its contributing
records, while `max_fold_change` is the *maximum numeric value* across all of
them. Those two maxima need not come from the same record. An entry can
therefore be retained at tier A on the strength of a recombinant-BAC or
marker-transfer record while the number that is actually modelled was measured
in a lab-selected or clinical isolate.

This stage separates the two. For every tier A label it recomputes the maximum
fold change twice: over all contributing records, which must reproduce the
committed label, and over engineered records only. It then reruns the reported
models on the engineered-only label vector, so the sensitivity of the headline
result to label provenance is measured rather than asserted.

Rows whose engineered records carry no numeric value in any drug column cannot
be scored engineered-only and are dropped from the sensitivity arm. That count
is reported, because dropping rows changes the prevalence and so the floor the
average precision is read against.

Outputs
    data/release/tier_provenance_table.tsv   one row per tier A label
    reports/phase3/tier_provenance.json
"""

import collections
import csv
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p3_04_baselines as bl                                    # noqa: E402
import p4_01_metrics as pm                                     # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
CATALOGUE = ROOT / "data" / "raw" / "herpesdrg-db.tsv"
OUT_TSV = ROOT / "data" / "release" / "tier_provenance_table.tsv"
OUT_JSON = ROOT / "reports" / "phase3" / "tier_provenance.json"

FC_THRESHOLD = 2.0

DRUGS = ["Ganciclovir", "Aciclovir", "Cidofovir", "Foscarnet", "Brincidofovir",
         "Letermovir", "Brivudine", "Penciclovir", "Tomeglovir", "Maribavir",
         "Cyclopropavir", "Amenamevir", "Pritelivir"]

# Same mapping as p4_10_primary_refs.py, repeated rather than imported so this
# script can be read on its own.
TIER_MAP = {
    "recombinant bac": "A_engineered",
    "marker transfer": "A_engineered",
    "lab induced strain": "B_lab_selected",
    "lab derived mutant": "B_lab_selected",
    "drug induced lab mutant": "B_lab_selected",
    "isolated strain": "C_clinical_isolate",
}

REPORTED = [
    ("baseline:structure_only", "forest"),
    ("baseline:structure_only", "ridge"),
    ("baseline:frequency_only", "ridge"),
    ("baseline:conservation_only", "ridge"),
    ("baseline:esm_only", "ridge"),
    ("staged:stage5_plus_esm", "ridge"),
]


def tier_of(strain_generation):
    return TIER_MAP.get(strain_generation.strip().lower(), "Z_unknown")


def read_tsv(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def active_records():
    """Only `status == A` rows, the same filter `phase0_audit.py` applies.

    Without it the maxima recomputed here include withdrawn records and do not
    reproduce the committed labels: HSV-1 UL23 T65N, for instance, has an
    inactive lab-selected record reading 8-fold against the active
    marker-transfer record's 4.7, which is the committed value.
    """
    return [r for r in read_tsv(CATALOGUE) if r["status"].strip() == "A"]


def numeric(value):
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    return v if v > 0 else None


def feature_set(name):
    kind, key = name.split(":", 1)
    return bl.FEATURE_SETS[key] if kind == "baseline" else bl.STAGES[key]


def provenance(rows):
    """Per label: the maximum over all records and over engineered records."""
    by_variant = collections.defaultdict(list)
    for rec in active_records():
        key = (rec["virus"].strip(), rec["gene"].strip(), rec["aa_change"].strip())
        by_variant[key].append(rec)

    out = []
    for r in rows:
        key = (r["virus"], r["gene"], r["aa_change"])
        records = by_variant.get(key, [])
        if not records:
            raise AssertionError("no catalogue record for %s" % (key,))
        best_all = best_eng = None
        for rec in records:
            rtier = tier_of(rec["strain_generation"])
            for drug in DRUGS:
                v = numeric(rec.get(drug, "").strip())
                if v is None:
                    continue
                if best_all is None or v > best_all[0]:
                    best_all = (v, rtier, drug, rec["mutation_id"])
                if rtier == "A_engineered" and (best_eng is None
                                                or v > best_eng[0]):
                    best_eng = (v, rtier, drug, rec["mutation_id"])
        if best_all is None:
            raise AssertionError("no numeric record for %s" % (key,))
        out.append({
            "virus": r["virus"], "gene": r["gene"], "aa_change": r["aa_change"],
            "position": int(r["position"]),
            "committed_fold_change": float(r["fold_change"]),
            "committed_resistant": int(r["resistant"]),
            "max_all_records": best_all[0],
            "max_all_record_tier": best_all[1],
            "max_all_record_drug": best_all[2],
            "max_all_mutation_id": best_all[3],
            "max_engineered": "" if best_eng is None else best_eng[0],
            "max_engineered_drug": "" if best_eng is None else best_eng[2],
            "max_engineered_mutation_id": ("" if best_eng is None
                                           else best_eng[3]),
            "engineered_resistant": ("" if best_eng is None
                                     else int(best_eng[0] > FC_THRESHOLD)),
            "value_from_engineered_record": int(best_all[1] == "A_engineered"),
            "class_flips_engineered_only": (
                "" if best_eng is None
                else int((best_eng[0] > FC_THRESHOLD)
                         != (best_all[0] > FC_THRESHOLD))),
            "record_tiers_present": "|".join(sorted(
                {tier_of(rec["strain_generation"]) for rec in records})),
        })
    return out


def run_models(rows, y, binary, scheme):
    """The reported models on a given label vector, scored as the paper is."""
    groups = bl.groups_for(rows, scheme)
    models = bl.make_models()
    out = {}
    for name, mname in REPORTED:
        est, grid = models[mname]
        X = bl.matrix(rows, feature_set(name))
        pred, _ = bl.nested_predict(X, y, groups, est, grid, scheme)
        ok = ~np.isnan(pred)
        if len(set(binary[ok])) < 2 or np.std(pred[ok]) < 1e-12:
            out["%s|%s" % (name, mname)] = {"average_precision": None}
            continue
        ap = pm.average_precision(binary[ok].astype(float), pred[ok])
        out["%s|%s" % (name, mname)] = {
            "average_precision": round(float(ap), 4),
            "ap_lift_over_prevalence": round(
                float(ap) - float(binary[ok].mean()), 4),
            "n_scored": int(ok.sum()),
        }
    return out


def main():
    rows = bl.load_dataset(("A",))
    prov = provenance(rows)

    with open(OUT_TSV, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(prov[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(prov)

    # Control: recomputing the maximum over all records must give back the
    # committed label, or the provenance split below means nothing.
    # `phase0_audit.py` writes the maximum through "%.3g", so 34.99 is stored
    # as 35. The control compares after the same rounding; anything else is a
    # real disagreement about which record supplies the value.
    bad = [p for p in prov
           if abs(float("%.3g" % p["max_all_records"])
                  - p["committed_fold_change"]) > 1e-9]
    if bad:
        raise SystemExit(
            "recomputed maxima disagree with the committed fold change for %d "
            "of %d labels, e.g. %s; the provenance split cannot be trusted"
            % (len(bad), len(prov), bad[0]["aa_change"]))

    non_eng = [p for p in prov if not p["value_from_engineered_record"]]
    no_eng = [p for p in prov if p["max_engineered"] == ""]
    flips = [p for p in prov if p["class_flips_engineered_only"] == 1]
    tier_counts = collections.Counter(p["max_all_record_tier"] for p in prov)
    involving = collections.Counter()
    for p in non_eng:
        involving[p["max_all_record_tier"]] += 1

    print("tier A labels                                   %d" % len(prov))
    print("  value taken from an engineered record         %d"
          % (len(prov) - len(non_eng)))
    print("  value taken from a weaker record              %d" % len(non_eng))
    for t, n in sorted(involving.items()):
        print("      %-28s %d" % (t, n))
    print("  no engineered record with a numeric value     %d" % len(no_eng))
    print("  2x call flips on engineered evidence only     %d" % len(flips))
    for p in flips:
        print("      %s %s %s  %.4g -> %.4g"
              % (p["virus"], p["gene"], p["aa_change"],
                 p["max_all_records"], p["max_engineered"]))
    print("  every label has an engineered record          %s"
          % all("A_engineered" in p["record_tiers_present"] for p in prov))

    # Sensitivity arm: engineered-only labels, rows without one dropped.
    keep = [i for i, p in enumerate(prov) if p["max_engineered"] != ""]
    rows_k = [rows[i] for i in keep]
    y_k = np.array([math.log10(prov[i]["max_engineered"]) for i in keep])
    b_k = np.array([int(prov[i]["max_engineered"] > FC_THRESHOLD)
                    for i in keep])
    y_c = np.array([float(rows[i]["log10_fc"]) for i in keep])
    b_c = np.array([int(rows[i]["resistant"]) for i in keep])

    report = {
        "question": "does the primary result depend on labels whose numeric "
                    "value comes from a non-engineered record?",
        "n_tier_A": len(prov),
        "n_value_from_engineered_record": len(prov) - len(non_eng),
        "n_value_from_weaker_record": len(non_eng),
        "weaker_record_tiers": dict(sorted(involving.items())),
        "max_record_tier_counts": dict(sorted(tier_counts.items())),
        "n_without_numeric_engineered_record": len(no_eng),
        "n_class_flips_engineered_only": len(flips),
        "class_flips": [
            {"virus": p["virus"], "gene": p["gene"],
             "aa_change": p["aa_change"],
             "all_records": p["max_all_records"],
             "engineered_only": p["max_engineered"]} for p in flips],
        "every_label_has_an_engineered_record": bool(
            all("A_engineered" in p["record_tiers_present"] for p in prov)),
        "sensitivity": {"n": len(keep),
                        "n_positive_committed": int(b_c.sum()),
                        "n_positive_engineered_only": int(b_k.sum()),
                        "prevalence_committed": round(float(b_c.mean()), 4),
                        "prevalence_engineered_only": round(
                            float(b_k.mean()), 4),
                        "schemes": {}},
        "seed": bl.SEED,
    }

    for scheme in ("position_blocks", "leave_one_gene_out"):
        print("\n=== %s  (n=%d)" % (scheme, len(keep)))
        committed = run_models(rows_k, y_c, b_c, scheme)
        engineered = run_models(rows_k, y_k, b_k, scheme)
        report["sensitivity"]["schemes"][scheme] = {
            "committed_labels": committed,
            "engineered_only_labels": engineered,
        }
        print("%-36s %-12s %-12s %s"
              % ("model", "committed", "engineered", "change"))
        for k in committed:
            a = committed[k]["average_precision"]
            b = engineered[k]["average_precision"]
            d = ("n/a" if a is None or b is None else "%+0.4f" % (b - a))
            print("%-36s %-12s %-12s %s"
                  % (k, a, b, d))

    OUT_JSON.write_text(json.dumps(report, indent=2, sort_keys=True),
                        encoding="utf-8")
    print("\nwrote %s" % OUT_JSON)
    print("wrote %s" % OUT_TSV)
    return 0


if __name__ == "__main__":
    sys.exit(main())
