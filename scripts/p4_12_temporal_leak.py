"""How much does the temporal hold-out already know about its own future?

A reviewer pointed out that Section 3.7.2 described its five cut-offs as
independent prospective splits, and that neither word holds. The splits are
nested, sharing training variants as the cut-off moves; and nothing about the
run is prospective, because every quantity other than the split year is
contemporary. This stage measures the part of that which is measurable.

Two leaks are distinguished.

**Label leakage.** A variant is assigned to the training side by the earliest
year among its references, but its label is the maximum fold change over *all*
its records, including records published after the cut-off. A training variant
can therefore carry a number the field did not have at the cut-off. For each
cut-off this stage counts the training variants with at least one post-cut-off
record, and the subset whose 2-fold call would differ on pre-cut-off evidence
alone.

**Feature leakage, unmeasurable here and stated rather than bounded.** The
structural, conservation and language-model features are computed from today's
PDB entries, today's 599 genomes and today's ESM-2 weights. A 2005 cut-off does
not reconstruct a 2005 feature set, and no reweighting of this dataset can; the
honest statement is that the run is a *retrospective* split with contemporary
features, not a reconstruction of what was knowable in 2005.

The corrective arm recomputes every training label from pre-cut-off records
only, leaving the test labels untouched, and reruns the same fixed-hyperparameter
models. A training variant with no numeric pre-cut-off record is dropped from
that arm, because there is no honest label for it; the count is reported.

Outputs
    reports/phase4/temporal_leak.json
"""

import collections
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p4_07_temporal as tp                                     # noqa: E402
from p3_04_baselines import (                                   # noqa: E402
    SEED, load_dataset, make_models, matrix,
)
from p4_01_metrics import average_precision                     # noqa: E402
from p4_06_doi_years import normalise                           # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "reports" / "phase4" / "temporal_leak.json"

FC_THRESHOLD = 2.0
DRUGS = ["Ganciclovir", "Aciclovir", "Cidofovir", "Foscarnet", "Brincidofovir",
         "Letermovir", "Brivudine", "Penciclovir", "Tomeglovir", "Maribavir",
         "Cyclopropavir", "Amenamevir", "Pritelivir"]


def numeric(value):
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    return v if v > 0 else None


def records_by_mutation():
    """Every active HSV record with its publication year, where one is known."""
    with open(ROOT / "data" / "raw" / "doi_years.json", encoding="utf-8") as fh:
        years = {d: v["year"] for d, v in json.load(fh)["years"].items()
                 if v.get("year")}
    with open(ROOT / "data" / "raw" / "herpesdrg-db.tsv",
              encoding="utf-8-sig", newline="") as fh:
        db = [r for r in csv.DictReader(fh, delimiter="\t")
              if r["status"].strip() == "A"
              and r["virus"].strip() in ("HSV1", "HSV2")]
    out = collections.defaultdict(list)
    for r in db:
        key = (r["virus"].strip(), r["gene"].strip(), r["aa_change"].strip())
        year = years.get(normalise(r["ref_doi"]))
        vals = [v for v in (numeric(r.get(d, "").strip()) for d in DRUGS)
                if v is not None]
        out[key].append({"year": year, "values": vals})
    return out


def main():
    rng = np.random.default_rng(SEED)
    rows = load_dataset(("A",))
    y = np.array([float(r["log10_fc"]) for r in rows])
    binary = np.array([int(r["resistant"]) for r in rows])
    year_of, retrieved = tp.first_year_by_mutation()
    recs = records_by_mutation()

    # Control: the maximum over all records with a known year, plus those
    # without, must give back the committed label.
    for i, r in enumerate(rows):
        key = (r["virus"], r["gene"], r["aa_change"])
        vals = [v for rec in recs[key] for v in rec["values"]]
        if not vals:
            raise SystemExit("no numeric record for %s" % (key,))
        if abs(float("%.3g" % max(vals)) - float(r["fold_change"])) > 1e-9:
            raise SystemExit(
                "recomputed maximum disagrees with the committed label for %s "
                "(%.4g vs %s); the leak counts cannot be trusted"
                % (key, max(vals), r["fold_change"]))

    report = {"question": "how much post-cut-off information do the temporal "
                          "training labels carry?",
              "split_is": "retrospective, with contemporary features",
              "splits_are_nested": True,
              "mutation_year_rule": "earliest year among the mutation's "
                                    "references",
              "doi_years_retrieved": retrieved,
              "n": len(rows), "seed": SEED, "cutoffs": {}}

    print("primary tier A, n=%d\n" % len(rows))
    print("%-7s %-7s %-9s %-11s %-9s %s"
          % ("cutoff", "train", "w/ post", "would flip", "no pre", "note"))

    for cutoff in tp.CUTOFFS:
        yrs = np.array([year_of.get((r["virus"], r["gene"], r["aa_change"]), -1)
                        for r in rows])
        tr = np.where((yrs > 0) & (yrs <= cutoff))[0]
        te = np.where(yrs > cutoff)[0]

        with_post, would_flip, no_pre = [], [], []
        pre_label = {}
        for i in tr:
            key = (rows[i]["virus"], rows[i]["gene"], rows[i]["aa_change"])
            post = [rec for rec in recs[key]
                    if rec["year"] and rec["year"] > cutoff and rec["values"]]
            pre = [v for rec in recs[key]
                   if (rec["year"] or 0) <= cutoff for v in rec["values"]]
            if post:
                with_post.append(i)
            if not pre:
                no_pre.append(i)
                continue
            pre_label[i] = max(pre)
            if (max(pre) > FC_THRESHOLD) != bool(binary[i]):
                would_flip.append(i)

        entry = {"n_train": int(len(tr)), "n_test": int(len(te)),
                 "n_train_with_post_cutoff_record": len(with_post),
                 "n_train_label_would_flip": len(would_flip),
                 "n_train_without_pre_cutoff_record": len(no_pre)}
        print("%-7d %-7d %-9d %-11d %-9d"
              % (cutoff, len(tr), len(with_post), len(would_flip), len(no_pre)))

        # Corrective arm: pre-cut-off training labels, test side untouched.
        keep = sorted(pre_label)
        if len(keep) >= 20 and len(te) >= 15:
            y_tr = np.array([math.log10(pre_label[i]) for i in keep])
            b_tr = np.array([int(pre_label[i] > FC_THRESHOLD) for i in keep])
            entry["corrected_arm"] = {
                "n_train": len(keep),
                "train_prevalence_committed": round(
                    float(binary[keep].mean()), 4),
                "train_prevalence_pre_cutoff": round(float(b_tr.mean()), 4),
                "test_prevalence": round(float(binary[te].mean()), 4),
                "models": {},
            }
            if len(set(b_tr)) < 2:
                entry["corrected_arm"]["note"] = "training side single-class"
            else:
                # Relabelling also drops the training rows with no pre-cut-off
                # record, so a change against the committed arm mixes two
                # causes. The same rows under the committed labels separate
                # them: that arm differs from the committed run only in which
                # rows it trains on, and from the corrected arm only in the
                # labels.
                entry["corrected_arm"]["same_rows_committed_labels"] = {}
                for name, feats, est_name, params in tp.MODELS:
                    X = matrix(rows, feats)
                    for tag, target in (("models", y_tr),
                                        ("same_rows_committed_labels",
                                         y[keep])):
                        est, _ = make_models()[est_name]
                        est = est.set_params(**params)
                        est.fit(X[keep], target)
                        pred = est.predict(X[te])
                        if np.std(pred) < 1e-12:
                            entry["corrected_arm"][tag][name] = {
                                "note": "constant prediction"}
                            continue
                        ap = average_precision(binary[te].astype(float), pred)
                        entry["corrected_arm"][tag][name] = {
                            "average_precision": round(float(ap), 4),
                            "ap_lift_over_prevalence": round(
                                float(ap - binary[te].mean()), 4)}
        report["cutoffs"][str(cutoff)] = entry

    # The committed arm, for the side-by-side the write-up needs.
    committed = json.loads(
        (ROOT / "reports" / "phase4" / "temporal_holdout.json")
        .read_text(encoding="utf-8"))
    cm = committed["label_sets"]["primary_tier_A"]["cutoffs"]
    print("\nstructure_only_forest lift, committed vs pre-cut-off labels")
    for cutoff in tp.CUTOFFS:
        e = report["cutoffs"][str(cutoff)]
        arm = e.get("corrected_arm", {}).get("models", {})
        same = e.get("corrected_arm", {}).get("same_rows_committed_labels", {})
        for name in ("structure_only_forest", "frequency_only"):
            a = cm[str(cutoff)]["models"][name].get("ap_lift_over_prevalence")
            c = same.get(name, {}).get("ap_lift_over_prevalence")
            b = arm.get(name, {}).get("ap_lift_over_prevalence")
            f = lambda v: "n/a" if v is None else "%+0.4f" % v
            print("  %-5d %-24s committed %s   same rows %s   pre-cut-off %s"
                  % (cutoff, name, f(a), f(c), f(b)))

    OUT.write_text(json.dumps(report, indent=2, sort_keys=True),
                   encoding="utf-8")
    print("\nwrote %s" % OUT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
