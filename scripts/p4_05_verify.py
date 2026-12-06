"""Phase 4, step 5 — check the write-up against the outputs.

Every number quoted in MANUSCRIPT.md, README.md, PRE_DECLARATION.md,
DATA_DICTIONARY.md, RESEARCH_GUIDE.md and FIGURE_SPECS.md that came from a
machine-readable summary is re-read from that summary here and compared.
FIGURE_SPECS.md also claims things about the figures' form, so those are read
out of the plotting source rather than taken on trust. A report can drift from its data silently;
nothing else in the pipeline would catch a mistyped figure in prose.

This is a gate, not a report: it exits non-zero on the first mismatch.
"""

import csv
import datetime
import json
import subprocess
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PROC = ROOT / "data" / "processed"
REL = ROOT / "data" / "release"
REP = ROOT / "reports"

failures = []
checks = 0
record = []


def load(p):
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def rows(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def check(label, got, want, tol=0.0):
    global checks
    checks += 1
    try:
        ok = (abs(got - want) <= tol) if isinstance(want, (int, float)) \
            else got == want
    except TypeError:
        # A check whose document-side value is missing passes a sentinel
        # string here. It has to fail by name rather than kill the run
        # before the rest of the failures are printed.
        ok = False
    record.append((label, want, got, "pass" if ok else "FAIL"))
    if not ok:
        failures.append(f"{label}: report says {want!r}, data says {got!r}")


def main():
    global checks
    metrics = load(REP / "phase4" / "metrics_summary.json")
    gap = load(REP / "phase4" / "circularity_gap.json")
    cross = load(REP / "phase4" / "cross_virus.json")
    release = load(REP / "phase4" / "release_summary.json")
    audit = load(REP / "phase3" / "audit_summary.json")
    selection = load(REP / "phase2" / "selection_summary.json")
    hp = load(REP / "phase2" / "hp_baseline_summary.json")

    # ---------------------------------------------------------- Aim 1 counts
    rc = rows(REL / "reclassification_table.tsv")
    check("catalogued substitutions", len(rc), 644)

    # The tier counts printed in 2.3 were Phase 0's, taken over all 700
    # catalogue entries, in a section about the 644 substitutions. Tier A is
    # 133 under both, which is exactly why nobody noticed the other two. Both
    # partitions are checked, and so is the fact that they differ.
    tiered = rows(PROC / "hsv_mutations_tiered.tsv")
    check("catalogue entries, all variant types", len(tiered), 700)
    subs = [r for r in tiered if r["variant_type"] == "substitution"]
    check("catalogue entries that are substitutions", len(subs), 644)
    for label, pool, want in (
            ("substitutions", subs,
             {"A_engineered": 133, "B_lab_selected": 66,
              "C_clinical_isolate": 445}),
            ("all variant types", tiered,
             {"A_engineered": 133, "B_lab_selected": 89,
              "C_clinical_isolate": 478})):
        got = {}
        for r in pool:
            got[r["evidence_tier"]] = got.get(r["evidence_tier"], 0) + 1
        for tier, n_want in want.items():
            check(f"tier {tier[0]} over {label}", got.get(tier), n_want)
        check(f"tiers partition the {label}", sum(got.values()), len(pool))

    check("observed in circulation", sum(1 for r in rc if r["observed"] == "1"), 128)
    check("not observed", sum(1 for r in rc if r["observed"] == "0"), 516)
    # The 516 unobserved rows split into 515 that were looked for in 160 to 300
    # isolates and not found, and one (HSV-1 UL29 P597L) that no alignment
    # covers and so was never assessed in either direction.
    check("callable but not observed",
          sum(1 for r in rc if r["flag"] == "not_observed"), 515)
    check("not assessed", sum(1 for r in rc if r["flag"] == "not_assessed"), 1)
    check("every unobserved callable row carries a real denominator",
          sum(1 for r in rc if r["flag"] == "not_observed"
              and int(float(r["coverage"])) == 0), 0)
    check("and a non-zero Wilson upper bound",
          sum(1 for r in rc if r["flag"] == "not_observed"
              and float(r["ci_high"]) <= 0), 0)

    bands = {}
    flags = {}
    for r in rc:
        bands[r["frequency_band"]] = bands.get(r["frequency_band"], 0) + 1
        flags[r["flag"]] = flags.get(r["flag"], 0) + 1
    check("majority alleles", bands.get("majority_allele"), 11)
    check("common polymorphisms", bands.get("common_polymorphism"), 15)
    check("uncommon polymorphisms", bands.get("uncommon_polymorphism"), 36)
    check("singletons", bands.get("singleton"), 45)
    check("rare", bands.get("rare"), 21)

    # The band COUNTS were right while the manuscript printed the wrong
    # RANGES against them, which no count check could catch. The boundaries
    # the counts were produced at are checked here, and the counts are
    # recomputed from the frequencies against those boundaries so that the
    # labels in the band table cannot drift away from the data again.
    th = load(REP / "phase2" / "reclassification_summary.json")["thresholds"]
    check("band boundary, notable", th["freq_notable"], 0.01, 1e-9)
    check("band boundary, common", th["freq_common"], 0.10, 1e-9)
    freqs = [float(r["frequency"]) for r in rc if r["observed"] == "1"]
    check("recount, uncommon band (1-10%)",
          sum(1 for f in freqs if 0.01 < f <= 0.10), 36)
    check("recount, common band (10-50%)",
          sum(1 for f in freqs if 0.10 < f <= 0.50), 15)
    ms = (ROOT / "reports" / "phase4" / "MANUSCRIPT.md").read_text(
        encoding="utf-8")

    # RESEARCH_GUIDE.md restates the results for a reader who is not going to
    # read the paper, which means it is a second copy of every headline number
    # and a second chance to mistype one. Each string below is built from the
    # source data, so a figure that moves stops being found.
    guide = (ROOT / "RESEARCH_GUIDE.md").read_text(encoding="utf-8")
    g_bands, g_flags = {}, {}
    for r in rc:
        g_bands[r["frequency_band"]] = g_bands.get(r["frequency_band"], 0) + 1
        g_flags[r["flag"]] = g_flags.get(r["flag"], 0) + 1
    g_ex = load(REP / "phase1" / "extract_summary.json")["removed_by"]
    g_ds = load(REP / "phase3" / "dataset_summary.json")["primary_tier_A"]
    stated = [
        ("catalogued substitutions",
         "| Catalogued substitutions examined | %d |" % len(rc)),
        ("not observed band", "| Not observed | %d |" % g_bands["not_observed"]),
        ("not assessed band", "| Not assessed | %d |" % g_bands["not_assessed"]),
        ("majority band",
         "| **Majority (>50%%)** | **%d** |" % g_bands["majority_allele"]),
        ("reclassifications",
         "| **`reclassify_as_polymorphism`** | **%d** |"
         % g_flags["reclassify_as_polymorphism"]),
        ("unphenotyped but common",
         "| **`unphenotyped_but_common`** | **%d** |"
         % g_flags["unphenotyped_but_common"]),
        ("de-duplication removals", "removing %d, %d and %d records"
         % (g_ex["identical"], g_ex["serial_same_strain"],
            g_ex["same_patient_serial"])),
        ("primary set size",
         "only 14 of the %d phenotyped Tier A variants" % g_ds["n"]),
    ]
    for label, s in stated:
        check(f"guide states the {label}", s in guide, True)
    # The guide discusses the corrected labels in its section on how errors
    # were caught, so the test is for the label used as a live one -- in a
    # table row -- not for the words appearing anywhere.
    for stale in ("Uncommon (1–5%)",
                  "| Excluded by a downstream coverage or divergence filter |"):
        check(f"guide free of the corrected {stale!r}", stale in guide, False)

    for bad in ("Uncommon (1–5%)", "Common (5–50%)",
                "a further 15 exceed 5%"):
        if bad in ms:
            failures.append(f"manuscript prints a 5% band boundary, but the "
                            f"bands are cut at 1% and 10%: {bad!r}")
    check("reference_artifact", flags.get("reference_artifact"), 10)
    check("reclassify_as_polymorphism", flags.get("reclassify_as_polymorphism"), 7)
    check("unphenotyped_but_common", flags.get("unphenotyped_but_common"), 41)
    check("consistent_rare", flags.get("consistent_rare"), 60)
    check("consistent_with_resistance", flags.get("consistent_with_resistance"), 6)
    check("circulating_resistance_allele",
          flags.get("circulating_resistance_allele"), 3)
    check("study_dominated among observed",
          sum(1 for r in rc if r["study_dominated"] == "1"), 60)

    # The dictionary used to assert that all three fail ascertainment, which
    # its own next paragraph denied and the table below refutes.
    dd = (REL / "DATA_DICTIONARY.md").read_text(encoding="utf-8")
    cra = [r for r in rc if r["flag"] == "circulating_resistance_allele"]
    check("one of the three alleles passes per-submission scrutiny",
          sum(1 for r in cra if r["study_dominated"] == "0"), 1)
    check("the dictionary does not say all three fail ascertainment",
          "All three fail ascertainment checks" in dd, False)
    check("the dictionary gives R41H's reason as the drug, not marginality",
          "an independent published audit labels it Sensitive" in dd, False)

    # the three alleles, as tabulated in the manuscript and data dictionary
    want = {"R222C": (0.046, 11, 3, 0.7273, 0.013393, "98"),
            "R176Q": (0.017, 4, 1, 1.0, 0.0, "200"),
            "R41H": (0.051, 12, 5, 0.3333, 0.038095, "2.3")}
    for r in rc:
        if r["gene"] == "UL23" and r["virus"] == "HSV1" \
                and r["aa_change"] in want:
            f, n, ns, share, loso, fc = want[r["aa_change"]]
            a = r["aa_change"]
            check(f"{a} frequency", float(r["frequency"]), f, 0.001)
            check(f"{a} carriers", int(r["count"]), n)
            check(f"{a} studies", int(r["n_studies_carrying"]), ns)
            check(f"{a} max_study_share", float(r["max_study_share"]), share, 0.001)
            check(f"{a} loso_min", float(r["loso_min_freq"]), loso, 0.0001)
            check(f"{a} fold change", r["max_fold_change"], fc)

    # ------------------------------------------------------------ Aims 2 & 3
    a2 = selection["aim2_contrast"]["HSV1"]
    check("Aim 2 difference", a2["difference"], 0.1980, 0.0001)
    check("Aim 2 CI low", a2["ci_low"], 0.1664, 0.0001)
    check("Aim 2 CI high", a2["ci_high"], 0.2361, 0.0001)
    check("Aim 2 bootstrap support", a2["fraction_of_resamples_UL23_higher"], 1.0)
    pg = selection["per_gene"]
    check("UL23 pN/pS", pg["HSV1:UL23"]["pN_pS"], 0.371, 0.001)
    check("UL30 pN/pS", pg["HSV1:UL30"]["pN_pS"], 0.173, 0.001)
    check("UL23 Sd", pg["HSV1:UL23"]["Sd"], 620.0)
    check("UL30 Sd", pg["HSV1:UL30"]["Sd"], 1535.5)
    check("HSV2 UL23 unreliable", pg["HSV2:UL23"]["reliable"], False)

    bc = hp["baseline_carriage"]
    check("HSV1 UL5 carriers", bc["HSV1:UL5"]["n_carrying_catalogued_substitution"], 0)
    check("HSV1 UL5 isolates", bc["HSV1:UL5"]["n_isolates"], 251)
    check("HSV1 UL52 carriers", bc["HSV1:UL52"]["n_carrying_catalogued_substitution"], 0)
    check("HSV1 UL52 isolates", bc["HSV1:UL52"]["n_isolates"], 299)
    check("HSV2 UL5 carriers", bc["HSV2:UL5"]["n_carrying_catalogued_substitution"], 2)
    check("HSV2 UL5 isolates", bc["HSV2:UL5"]["n_isolates"], 247)
    check("HSV2 UL52 isolates", bc["HSV2:UL52"]["n_isolates"], 225)
    ct = hp["constraint_test"]
    check("HSV1 UL5 constraint p", ct["HSV1:UL5"]["p_more_conserved_than_random"],
          0.54, 0.01)
    check("HSV1 UL52 constraint p", ct["HSV1:UL52"]["p_more_conserved_than_random"],
          0.375, 0.001)
    # Reported as non-significant: the manuscript's claim is the side of 0.05,
    # not the value, so the check is the inequality as well as the figure.
    check("HSV2 UL5 constraint p", ct["HSV2:UL5"]["p_more_conserved_than_random"],
          0.052, 0.001)
    if ct["HSV2:UL5"]["p_more_conserved_than_random"] < 0.05:
        failures.append(
            "manuscript reports HSV-2 UL5 constraint as non-significant, but "
            f"p = {ct['HSV2:UL5']['p_more_conserved_than_random']}")
    check("HSV2 UL5 variability ratio", ct["HSV2:UL5"]["ratio"], 2.21, 0.001)

    # -------------------------------------------------------------- Aim 4
    pb = metrics["label_sets"]["primary_tier_A"]["schemes"]["position_blocks"]
    check("Tier A n", metrics["label_sets"]["primary_tier_A"]["n"], 119)
    check("Tier A prevalence", metrics["label_sets"]["primary_tier_A"]["prevalence"],
          0.731, 0.001)
    # The abstract, §5.2, §7 and §8 all turn on this one count, and nothing
    # checked it until a re-run moved it from 13 to 14 silently.
    dataset = load(REP / "phase3" / "dataset_summary.json")
    check("Tier A variants observed in circulation",
          dataset["primary_tier_A"]["freq_observed"], 14)
    m = pb["models"]
    check("structure forest AP", m["baseline:structure_only|forest"]["average_precision"],
          0.916, 0.001)
    check("structure forest lift",
          m["baseline:structure_only|forest"]["ap_lift_over_prevalence"], 0.185, 0.001)
    check("structure ridge AP", m["baseline:structure_only|ridge"]["average_precision"],
          0.905, 0.001)
    check("frequency AP", m["baseline:frequency_only|ridge"]["average_precision"],
          0.748, 0.001)
    # Both baselines now sit *at* their floor rather than below it. Grouping
    # tied scores raised them by about 0.025 and 0.012; the names of these two
    # checks changed with the direction they assert.
    check("frequency lift at floor",
          m["baseline:frequency_only|ridge"]["ap_lift_over_prevalence"], 0.017, 0.001)
    check("conservation AP", m["baseline:conservation_only|ridge"]["average_precision"],
          0.729, 0.001)
    check("conservation lift at floor",
          m["baseline:conservation_only|ridge"]["ap_lift_over_prevalence"],
          -0.002, 0.001)
    check("frequency P@95",
          m["baseline:frequency_only|ridge"]["precision_at_95_recall"], 0.762, 0.001)
    check("esm AP", m["baseline:esm_only|ridge"]["average_precision"], 0.848, 0.001)
    check("structure forest P@95",
          m["baseline:structure_only|forest"]["precision_at_95_recall"], 0.790, 0.001)
    check("structure forest MCC",
          m["baseline:structure_only|forest"]["mcc_at_2x"], 0.152, 0.001)
    check("models surviving Holm", pb["n_beating_frequency_after_holm"], 5)
    check("degenerate at 2x",
          sum(1 for v in m.values() if v["threshold_degenerate"]), 8)
    # §5.2 names the five survivors, and §5.4 quotes their calibration slopes.
    for name, slope in (("baseline:structure_only|forest", 0.77),
                        ("baseline:structure_only|ridge", 1.20),
                        ("staged:stage4_plus_structure|forest", 0.73),
                        ("staged:stage5_plus_esm|forest", 0.95),
                        ("staged:stage5_plus_esm|ridge", 0.96)):
        check(f"{name} calibration slope", m[name]["calibration"]["slope"],
              slope, 0.005)
    check("uncorrected wins over frequency",
          sum(1 for k, v in m.items()
              if k != pb["frequency_baseline"]
              and (v.get("vs_frequency_ap") or {}).get("p_two_sided") is not None
              and v["vs_frequency_ap"]["p_two_sided"] < 0.05), 8)

    gene = pb["breakdowns"]["gene"]
    for key, n, ap in (("HSV1:UL23", 31, 0.988), ("HSV2:UL23", 12, 1.000),
                       ("HSV1:UL30", 45, 0.823), ("HSV1:UL5", 7, 0.583),
                       ("HSV1:UL52", 6, 0.444)):
        check(f"{key} n", gene[key]["n"], n)
        check(f"{key} structure AP", gene[key]["best_model_ap"], ap, 0.001)
    dc = pb["breakdowns"]["drug_class"]
    check("HPI class AP", dc["helicase_primase_inhibitor"]["best_model_ap"],
          0.592, 0.001)
    check("HPI class n", dc["helicase_primase_inhibitor"]["n"], 14)

    # ------------------------------------------------------ circularity audit
    for scheme in ("leave_one_gene_out", "position_blocks"):
        for model, g in gap["schemes"][scheme].items():
            if "note" in g:
                continue
            v = g["average_precision"]["gap_random_minus_matched"]
            # The bound is one decimal place looser than the extreme value it
            # has to contain. Stating it as -0.015 once before let a gap of
            # -0.0152 sit outside a range that its own rounding appeared to
            # satisfy; the prose quotes -0.016 for that reason.
            checks_ok = -0.016 <= v <= 0.003
            if not checks_ok:
                failures.append(
                    f"matched-negative gap {scheme}/{model} = {v}, outside the "
                    f"reported range -0.016..+0.003")
    pairs = {(p["a"], p["b"]): p["spearman"]
             for p in gap["correlation_matrix"]["pairs_above_0.5"]}
    check("conservation vs frequency correlation",
          pairs.get(("cons_site_variability", "freq_frequency")), 0.888, 0.001)
    check("n correlated pairs above 0.5", len(pairs), 9)

    # MANUSCRIPT.md restates the matched-negative table and the correlation
    # table. Both were a superseded run while this gate checked neither, and
    # the correlation one inherited the propagated NaN: its structural rows
    # were simply absent, which read as "no structural feature correlates".
    def man_rows(header):
        """Rows of the one table whose header row is exactly `header`.

        Matching on the first cell alone picked up three tables that all
        begin with "Scheme", which is how a cross-validation scheme row and
        an ESM residualisation row arrived at the matched-gap check.
        """
        out, inside = [], False
        for line in ms.split("\n"):
            line = line.strip()
            if not line.startswith("|"):
                inside = False
                continue
            cs = [c.strip() for c in line.strip("|").split("|")]
            if cs == header:
                inside = True
                continue
            if inside and not set(cs[0]) <= set("- "):
                out.append(cs)
        return out

    def mnum(s):
        s = (s.replace("**", "").replace("−", "-").replace("+", "")
             .replace("`", "").strip())
        m = re.search(r"-?\d+(?:\.\d+)?", s)
        return float(m.group(0)) if m else None

    mn = {"Position blocks": "position_blocks",
          "Leave-one-gene-out": "leave_one_gene_out"}
    mm = {"Structure": "structure_only", "Structure (forest)":
          "structure_only_forest", "Full": "full_model",
          "Full (forest)": "full_model_forest"}
    seen = 0
    for cs in man_rows(["Scheme", "Model", "Random AP", "Matched AP",
                        "**Gap**"]):
        sch, mod_ = mn.get(cs[0]), mm.get(cs[1].replace("**", ""))
        if sch is None or mod_ is None:
            failures.append(f"MANUSCRIPT matched-gap row unmapped: {cs[:2]}")
            continue
        seen += 1
        ap = gap["schemes"][sch][mod_]["average_precision"]
        check(f"MANUSCRIPT {sch}/{mod_} random", mnum(cs[2]),
              ap["random"]["mean"], 0.0006)
        check(f"MANUSCRIPT {sch}/{mod_} matched", mnum(cs[3]),
              ap["matched"]["mean"], 0.0006)
        check(f"MANUSCRIPT {sch}/{mod_} gap", mnum(cs[4]),
              ap["gap_random_minus_matched"], 0.0006)
    check("MANUSCRIPT lists all eight matched-gap rows", seen, 8)

    gaps = [v["average_precision"]["gap_random_minus_matched"]
            for s in gap["schemes"].values() for v in s.values()]
    check("gaps that are negative", sum(1 for g in gaps if g < 0), 5)
    check("the most negative gap", round(min(gaps), 4), -0.0152, 0.00006)
    check("the most positive gap", round(max(gaps), 4), 0.0023, 0.00006)
    for name, doc in (("MANUSCRIPT", ms), ("guide", guide)):
        flat = re.sub(r"\s+", " ", doc)
        check(f"{name} no longer calls the gap zero",
              "gap is zero across all eight" in flat, False)
        check(f"{name} quotes the unrounded extremes",
              "−0.0152 to +0.0023" in flat, True)
        check(f"{name} counts five negative gaps",
              "five of the eight" in flat or "five of the eight negative"
              in flat, True)

    # The correlation table: every pair, its value, and the rows behind it.
    prs = {(p["a"], p["b"]): p
           for p in gap["correlation_matrix"]["pairs_above_0.5"]}
    check("pairs at or above 0.5", len(prs), 9)
    listed = set()
    for cs in man_rows(["", "", "ρ", "n"]):
        a, b = cs[0].replace("**", "").strip("`"), \
            cs[1].replace("**", "").strip("`")
        p = prs.get((a, b), prs.get((b, a)))
        if p is None:
            failures.append(f"MANUSCRIPT lists an uncorrelated pair: {a}/{b}")
            continue
        listed.add((p["a"], p["b"]))
        check(f"MANUSCRIPT {a}/{b} rho", mnum(cs[2]), p["spearman"], 0.0011)
        check(f"MANUSCRIPT {a}/{b} rows", mnum(cs[3]), p.get("n_complete"))
    check("MANUSCRIPT lists every correlated pair",
          sorted(listed), sorted(prs))
    check("the structural pairs are in the list",
          sorted(k for k in prs if "struct" in k[0] or "struct" in k[1]),
          [("esm_masked_marginal", "struct_dist_to_ligand"),
           ("esm_ref_logprob", "struct_dist_to_ligand")])

    # The matrix behind it: a propagated NaN blanked two whole rows and
    # columns, diagonals included, and nothing noticed for as long as the
    # only check was that no structural pair appeared.
    with open(PROC / "feature_correlation_matrix.tsv", encoding="utf-8") as fh:
        cm = list(csv.reader(fh, delimiter="\t"))
    hdr = cm[0][1:]
    check("the matrix is square", [r[0] for r in cm[1:]], hdr)
    check("every feature has a self-correlation",
          [r[0] for r in cm[1:] if r[1 + hdr.index(r[0])] == ""], [])
    check("no cell in the matrix is blank",
          sum(1 for r in cm[1:] for c in r[1:] if c == ""), 0)
    # A blank cell is what the two checks above report, so it is skipped
    # here rather than killing the run before those failures are printed.
    val = {(r[0], hdr[i]): float(c)
           for r in cm[1:] for i, c in enumerate(r[1:]) if c != ""}
    st = [f for f in hdr if f.startswith("struct")]
    def strongest(prefix):
        got = [abs(val[(a, b)]) for a in st for b in hdr
               if b.startswith(prefix) and (a, b) in val]
        return round(max(got), 4) if got else "not computed"

    check("strongest structure-conservation correlation",
          strongest("cons"), 0.2723, 0.00006)
    check("strongest structure-frequency correlation",
          strongest("freq"), 0.1587, 0.00006)
    for name, doc in (("MANUSCRIPT", ms), ("guide", guide)):
        check(f"{name} no longer says no structural feature appears",
              "no structural feature appears in this list"
              in re.sub(r"\s+", " ", doc), False)

    pbk = audit["position_blocks"]["esm_residualised"]
    check("esm alone, blocks", pbk["esm_alone"]["spearman"], 0.3053, 0.001)
    check("esm alone residualised, blocks",
          pbk["esm_alone_residualised"]["spearman"], -0.0109, 0.001)
    check("esm variance explained by confounds",
          pbk["esm_variance_explained_by_confounds_r2"]["esm_masked_marginal"],
          0.336, 0.001)
    logo = audit["leave_one_gene_out"]["esm_residualised"]
    check("esm alone, logo", logo["esm_alone"]["spearman"], 0.1378, 0.001)
    check("esm alone residualised, logo",
          logo["esm_alone_residualised"]["spearman"], -0.1134, 0.001)

    # §6.1: the two schemes' permutation nulls, which the report quotes as
    # ranges and uses to warn against scoring against zero.
    lg_nulls = [v["null_mean"]
                for v in audit["leave_one_gene_out"]["permutation_tests"].values()]
    check("logo null min", round(min(lg_nulls), 2), -0.29, 0.001)
    check("logo null max", round(max(lg_nulls), 2), -0.16, 0.001)
    pb_nulls = audit["position_blocks"]["permutation_tests"]
    signal = ("structure_only", "structure_only_forest", "esm_only",
              "esm_only_forest", "full_model", "full_model_forest")
    sig_nulls = [pb_nulls[k]["null_mean"] for k in signal]
    check("blocks null min, signal groups", round(min(sig_nulls), 3), -0.014, 0.001)
    check("blocks null max, signal groups", round(max(sig_nulls), 3), 0.079, 0.001)
    check("blocks null, frequency", pb_nulls["frequency_only"]["null_mean"],
          -0.167, 0.001)
    check("blocks null, conservation", pb_nulls["conservation_only"]["null_mean"],
          -0.115, 0.001)

    # ---------------------------------------------------- cross-virus transfer
    cv = cross["label_sets"]["primary_tier_A"]["directions"]
    h2h1 = cv["HSV2_to_HSV1"]
    check("HSV2->HSV1 test n", h2h1["n_test"], 89)
    check("HSV2->HSV1 train n", h2h1["n_train"], 30)
    check("HSV2->HSV1 structure AP",
          h2h1["models"]["structure_only"]["average_precision"], 0.902, 0.001)
    check("HSV2->HSV1 floor",
          h2h1["models"]["structure_only"]["prevalence"], 0.685, 0.001)
    check("HSV2->HSV1 full model AP",
          h2h1["models"]["full_model"]["average_precision"], 0.632, 0.001)

    # -------------------------------------------------------- temporal hold-out
    temporal = load(REP / "phase4" / "temporal_holdout.json")
    check("primary cutoff", temporal["primary_cutoff"], 2012)
    doi = load(ROOT / "data" / "raw" / "doi_years.json")["years"]
    resolved = sum(1 for v in doi.values() if v.get("year"))
    check("DOIs resolved to a year", resolved, 89)
    check("DOIs queried", len(doi), 89)
    years = [v["year"] for v in doi.values() if v.get("year")]
    check("earliest study year", min(years), 1987)
    check("latest study year", max(years), 2025)
    check("publishers represented",
          len({v.get("publisher") for v in doi.values() if v.get("year")}), 10)

    tp = temporal["label_sets"]["primary_tier_A"]
    check("primary variants with a year", tp["n_with_year"], 119)
    check("secondary variants with a year",
          temporal["label_sets"]["secondary_all_tiers"]["n_with_year"], 235)

    # the lift table quoted in the manuscript, primary Tier A
    want_lift = {
        "2005": {"structure_only": 0.191, "frequency_only": -0.006,
                 "conservation_only": 0.064, "esm_only": 0.118,
                 "full_model": 0.110, "_split": (41, 78)},
        "2008": {"structure_only": 0.214, "frequency_only": 0.042,
                 "conservation_only": 0.080, "esm_only": 0.052,
                 "full_model": 0.126, "_split": (47, 72)},
        "2010": {"structure_only": 0.217, "frequency_only": 0.042,
                 "conservation_only": 0.057, "esm_only": -0.011,
                 "full_model": 0.123, "_split": (52, 67)},
        "2012": {"structure_only_forest": 0.230, "frequency_only": 0.053,
                 "conservation_only": 0.057, "esm_only": 0.050,
                 "full_model": 0.090, "_split": (59, 60)},
        "2015": {"structure_only_forest": 0.171, "frequency_only": 0.021,
                 "conservation_only": 0.169, "esm_only": 0.101,
                 "full_model": 0.066, "_split": (70, 49)},
    }
    for cutoff, wants in want_lift.items():
        c = tp["cutoffs"][cutoff]
        tr, te = wants.pop("_split")
        check(f"{cutoff} train n", c["n_train"], tr)
        check(f"{cutoff} test n", c["n_test"], te)
        for model, lift in wants.items():
            check(f"{cutoff} {model} lift",
                  c["models"][model]["ap_lift_over_prevalence"], lift, 0.001)

    # the claims that carry the section
    for cutoff, c in tp["cutoffs"].items():
        best = c["best_by_average_precision"]
        if not best.startswith("structure_only"):
            failures.append(
                f"manuscript claims structure wins every primary cut-off, but "
                f"{cutoff} was won by {best}")
        s = c["models"]["structure_only"]["ap_lift_over_prevalence"]
        sf = c["models"]["structure_only_forest"]["ap_lift_over_prevalence"]
        if max(s, sf) < 0.13:
            failures.append(
                f"manuscript claims structure lift never below +0.13; "
                f"{cutoff} gives {max(s, sf)}")
        # §5.6 no longer claims the alternatives change sign — they do not. It
        # claims instead that none of them reaches +0.169 at any split, which
        # is the comparison the table is actually making. The bound was +0.163
        # before tied scores were grouped; conservation at 2015 now reaches
        # +0.1688, against structure's +0.1705 on the same split, so the two
        # are separated by less than 0.002 there and the prose says so.
        others = max(m["ap_lift_over_prevalence"]
                     for name, m in c["models"].items()
                     if not name.startswith("structure_only"))
        if others > 0.169:
            failures.append(
                f"manuscript claims no non-structure lift exceeds +0.169; "
                f"{cutoff} gives {others}")
        if c["train_prevalence"] <= c["test_prevalence"]:
            failures.append(
                f"manuscript claims prevalence falls from train to test; "
                f"{cutoff} has {c['train_prevalence']} -> {c['test_prevalence']}")
    ts = temporal["label_sets"]["secondary_all_tiers"]["cutoffs"]
    # The quoted range spans both structure variants across all cut-offs, so
    # the bounds are over the flattened set, not over a per-cut-off maximum.
    sec = [c["models"][m]["ap_lift_over_prevalence"] for c in ts.values()
           for m in ("structure_only", "structure_only_forest")]
    check("secondary structure lift min", round(min(sec), 3), 0.243, 0.001)
    check("secondary structure lift max", round(max(sec), 3), 0.349, 0.001)
    n_sec_struct = sum(1 for c in ts.values()
                       if c["best_by_average_precision"].startswith("structure"))
    check("secondary cut-offs won by structure", n_sec_struct, 5)
    sec_freq = [c["models"]["frequency_only"]["ap_lift_over_prevalence"]
                for c in ts.values()]
    check("secondary frequency lift min", round(min(sec_freq), 3), 0.036, 0.001)
    check("secondary frequency lift max", round(max(sec_freq), 3), 0.049, 0.001)

    # ----------------------------------------------------------- release stats
    st = release["master_table"]
    check("master table rows", st["n_rows"], 1263)
    check("master in catalogue", st["n_in_catalogue"], 644)
    check("master observed", st["n_observed"], 747)
    check("master both", st["n_both"], 128)
    check("master catalogue only", st["n_catalogue_only"], 516)
    check("master observed only", st["n_observed_only"], 619)
    check("master in model dataset", st["n_in_model_dataset"], 235)
    fates = release["accession_fates"]
    check("accessions analysed", fates["analysed"], 599)
    check("accessions total", sum(fates.values()), 1143)
    check("no cds extracted", fates["excluded_no_cds_extracted"], 168)
    check("duplicate of an already counted isolate",
          fates["excluded_downstream_filter"], 286)

    # That bucket is reachable only by passing CDS QC and then matching a
    # kept isolate on sequence or strain, so every record in it must have no
    # analysed gene and must not be a lab strain or a non-human host. The
    # manuscript called it a coverage or divergence filter for a while, which
    # described the data as bad when they were redundant.
    dup = [r for r in rows(REL / "accession_list.tsv")
           if r["fate"] == "excluded_downstream_filter"]
    if any(r["n_genes_analysed"] != "0" for r in dup):
        failures.append("a duplicate-fate record reports analysed genes")
    if any(r["is_lab_strain"] == "1" for r in dup):
        failures.append("a lab strain fell into the duplicate fate")
    ex = load(REP / "phase1" / "extract_summary.json")["removed_by"]
    check("removed as identical sequence", ex["identical"], 281)
    check("removed as a serial isolate of one strain",
          ex["serial_same_strain"], 5)
    check("removed as a patient serial isolate", ex["same_patient_serial"], 18)
    check("isolates from which a target gene could be read",
          load(REP / "phase1" / "extract_summary.json")["isolates_with_targets"],
          943)
    # The duplicate bucket is now exactly the two sequence-level levels, which
    # is the whole reconciliation: an accession that passed QC on one gene and
    # failed on another used to land under CDS QC and break it.
    check("the duplicate bucket is the identical and strain removals",
          fates["excluded_downstream_filter"],
          ex["identical"] + ex["serial_same_strain"])
    qc_pass = {}
    for r in rows(ROOT / "data" / "interim" / "cds_qc.tsv"):
        if r["passed"] == "1":
            qc_pass[r["accession"]] = True
    cdsqc = [r for r in rows(REL / "accession_list.tsv")
             if r["fate"] == "excluded_cds_qc"]
    if any(qc_pass.get(r["accession"]) for r in cdsqc):
        failures.append("an accession with a passing gene fell into the CDS QC"
                        " fate")
    check("cds qc", fates["excluded_cds_qc"], 28)
    check("accessions whose every extracted gene failed",
          sum(1 for a in {r["accession"] for r in rows(ROOT / "data" / "interim" / "cds_qc.tsv")}
              if not qc_pass.get(a)), 31)
    check("lab strain", fates["excluded_laboratory_strain"], 30)
    check("patient duplicate", fates["excluded_patient_duplicate"], 18)
    check("non-human host", fates["excluded_non_human_host"], 14)

    # ---- the variants-of-unknown-significance pool, quoted in the
    # pre-declaration and the manuscript's limitations as the reason the
    # positive-unlabelled extension is not attempted.
    mv = rows(REL / "master_variant_table.tsv")
    vus = [r for r in mv
           if r["in_model_dataset"] != "1" and r["observed"] == "1"]
    check("VUS pool", len(vus), 717)
    check("VUS never catalogued", sum(1 for r in vus if r["in_catalogue"] == "0"), 619)
    check("VUS site-resolved",
          sum(1 for r in vus if r["struct_site_resolved"] == "1"), 317)
    check("VUS in UL30 and UL52",
          sum(1 for r in vus if r["gene"] in ("UL30", "UL52")), 517)
    check("master rows with structural features",
          sum(1 for r in mv if r["struct_rsa"] not in ("", "NA")), 966)
    check("master rows with ESM-2 scores",
          sum(1 for r in mv if r["esm2_masked_marginal"] not in ("", "NA")), 1262)
    check("VUS in UL23", sum(1 for r in vus if r["gene"] == "UL23"), 81)
    check("labelled set", sum(1 for r in mv if r["in_model_dataset"] == "1"), 235)

    # §6.4's "the frequency signal is one bit" is computed in the prose and
    # nowhere else, so it is recomputed here rather than read from a summary.
    from scipy.stats import spearmanr
    import math
    phen = [r for r in mv if r["max_fold_change"] not in ("", "NA")]
    check("variants with a numeric phenotype", len(phen), 241)
    logfc = [math.log10(float(r["max_fold_change"])) for r in phen]
    freq = [float(r["frequency"]) if r["frequency"] not in ("", "NA") else 0.0
            for r in phen]
    obs = [1.0 if r["observed"] == "1" else 0.0 for r in phen]
    check("frequency vs fold change", round(spearmanr(freq, logfc).statistic, 3),
          -0.248, 0.001)
    check("observed flag vs fold change",
          round(spearmanr(obs, logfc).statistic, 3), -0.243, 0.001)

    # release files must exist and match their recorded checksums
    import hashlib
    for rel, meta in release["files"].items():
        p = ROOT / rel
        if not p.exists():
            failures.append(f"release file missing: {rel}")
            continue
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        check(f"sha256 {rel}", h, meta["sha256"])

    # The checksums above are computed from the working tree. A reviewer sees
    # the committed blob, and git's line-ending conversion is per-platform, so
    # the two can differ and a fresh clone would fail this very check. The
    # repository sets `* -text` to prevent that; this confirms it holds.
    import subprocess
    try:
        for rel, meta in release["files"].items():
            blob = subprocess.run(["git", "show", f"HEAD:{rel}"], cwd=ROOT,
                                  capture_output=True, timeout=60)
            if blob.returncode != 0:
                continue
            got = hashlib.sha256(blob.stdout).hexdigest()
            if got != meta["sha256"]:
                failures.append(
                    f"committed blob for {rel} hashes to {got[:12]}... but "
                    f"{meta['sha256'][:12]}... is recorded; a fresh clone would "
                    f"fail verification (check .gitattributes)")
            else:
                checks += 1
                record.append((f"committed blob digest, {rel}",
                               meta["sha256"][:12], got[:12], "pass"))
    except (OSError, subprocess.SubprocessError):
        print("  (git unavailable; skipped committed-blob checksum check)")

    # ------------------------------------------------------------- figures
    # Figure 1B's claim is an absence, and an absence is only as good as the
    # boundary drawn around it, so the boundary is checked rather than trusted.
    figdata = REP / "phase4" / "figures" / "figure_data.json"
    if not figdata.exists():
        failures.append("figure data not published; run p4_08_figures.py")
    else:
        fd = load(figdata)
        f1 = fd["figure1B"]
        check("figure 1B phenotyped", f1["n_phenotyped"], 241)
        check("figure 1B observed", f1["n_observed"], 30)
        # The strip holds everything with a phenotype and no frequency, which
        # is not one category: 210 were sought and not found, and one sits at
        # a position no isolate covers. Pooling them in the legend contradicted
        # Tables 5 and 6, which keep them apart.
        check("figure 1B without a frequency", f1["n_without_frequency"], 211)
        check("figure 1B not observed", f1["n_not_observed"], 210)
        check("figure 1B not assessed", f1["n_not_assessed"], 1)
        check("and the strip is the two together",
              f1["n_not_observed"] + f1["n_not_assessed"],
              f1["n_without_frequency"])
        check("the panel A bands agree on the not-assessed entry",
              fd["figure1A_bands"]["Not assessed"], f1["n_not_assessed"])
        # The colour list is as long as the band list; a short one is cycled.
        fig_src = (ROOT / "scripts" / "p4_08_figures.py").read_text(
            encoding="utf-8")
        check("the panel A colour list is checked against the band list",
              "assert len(colours) == len(order)" in fig_src, True)
        check("and it is one pale entry short of the bands",
              '[C["pale"]] * (len(order) - 2)' in fig_src, True)
        check("figure 1B common above 5x", f1["n_common_above_5x"], 0)
        check("figure 1B common at 2x", f1["n_common_at_2x"], 2)
        check("figure 1B strongest common variant",
              f1["max_fold_change_at_or_above_5pc"], 2.4, 0.001)
        check("figure 1B median FC, observed",
              f1["median_fold_change_observed"], 1.5, 0.001)
        check("figure 1B median FC, not observed",
              f1["median_fold_change_not_observed"], 5.0, 0.001)
        check("figure 1A bands sum", sum(fd["figure1A_bands"].values()), 644)
        # FIGURE_SPECS.md describes the figures as the code draws them, so
        # every value in it is read back out of figure_data.json and the
        # structural claims out of the plotting source. The document had
        # drifted into a wish list: it asked for a vertical log-y panel A, a
        # log x axis and a solid neutrality line in figure 2, and carried a
        # superseded run's temporal lifts, while nothing failed.
        spec = (REP / "phase4" / "FIGURE_SPECS.md").read_text(
            encoding="utf-8")

        def spec_rows(header_cell):
            """Pipe-table rows of the one table whose first column is this."""
            out, inside = {}, False
            for line in spec.split("\n"):
                line = line.strip()
                if not line.startswith("|"):
                    inside = False
                    continue
                cells_ = [c.strip() for c in line.strip().strip("|").split("|")]
                if cells_[0] == header_cell:
                    inside = True
                    continue
                if inside and not set(cells_[0]) <= set("- "):
                    out[cells_[0]] = cells_
            return out

        def spec_num(s):
            s = (s.replace("**", "").replace("−", "-")
                 .replace("+", "").replace("%", "").replace("†", "")
                 .strip())
            m = re.search(r"-?\d+(?:\.\d+)?", s)
            return float(m.group(0)) if m else None

        bands = spec_rows("Band (y-axis label)")
        check("spec lists every frequency band",
              sorted(bands), sorted(fd["figure1A_bands"]))
        for lab, row in bands.items():
            check(f"spec band {lab}", spec_num(row[1]),
                  fd["figure1A_bands"][lab])

        f2 = {k: v for k, v in fd["figure2"].items() if k != "aim2_contrast"}
        srows = spec_rows("Row (top to bottom)")
        check("spec lists all eight gene rows", len(srows), len(f2))

        def rowkey(name):
            v, g = name.split(" ")[0], name.split(" ")[1]
            return v.replace("HSV-", "HSV") + ":" + g

        for name, row in srows.items():
            k = rowkey(name)
            g = f2[k]
            check(f"spec {k} pN/pS", spec_num(row[1]), g["pN_pS"], 0.0006)
            lo, hi = [float(x) for x in row[2].split("–")]
            check(f"spec {k} CI low", lo, g["ci"][0], 0.0006)
            check(f"spec {k} CI high", hi, g["ci"][1], 0.0006)
            check(f"spec {k} n isolates", spec_num(row[3]), g["n_isolates"])
            check(f"spec {k} reliability", "no" in row[4].lower(),
                  not g["reliable"])
        # The order is load-bearing: the panel sorts reliable first, HSV-1
        # before HSV-2, then by descending pN/pS, and the spec prints the
        # result rather than the intention.
        want_order = sorted(
            f2, key=lambda k: (0 if f2[k]["reliable"] else 1,
                               0 if k.startswith("HSV1") else 1,
                               -f2[k]["pN_pS"]))
        check("spec prints the panel's own row order",
              [rowkey(n) for n in srows], want_order)
        a2 = fd["figure2"]["aim2_contrast"]
        check("spec quotes the Aim 2 difference",
              f"**+{a2['difference']:.4f}**" in spec, True)
        check("spec quotes the Aim 2 interval",
              f"[+{a2['ci'][0]:.4f}, +{a2['ci'][1]:.4f}]" in spec, True)

        g3 = spec_rows("Group (left to right)")
        check("spec lists five gene groups", len(g3), len(fd["figure3A"]))
        for name, row in g3.items():
            k = rowkey(name)
            g = fd["figure3A"][k]
            check(f"spec {k} n", spec_num(row[1]), g["n"])
            check(f"spec {k} floor", spec_num(row[2]), g["prevalence"], 0.0006)
            check(f"spec {k} structure AP", spec_num(row[3]),
                  g["structure_ap"], 0.0006)
            check(f"spec {k} frequency AP", spec_num(row[4]),
                  g["frequency_ap"], 0.0006)

        b3 = spec_rows("Cut-off")
        cols = [(1, "structure"), (2, "full_model"), (3, "esm_only"),
                (4, "conservation_only"), (5, "frequency_only")]
        check("spec lists five cut-offs", len(b3), 5)
        for yr, row in b3.items():
            for i, key in cols:
                check(f"spec 3B {yr} {key}", spec_num(row[i]),
                      fd["figure3B"][key][yr], 0.00006)

        # Form, where the spec once asked for something else entirely.
        check("panel 1A is horizontal on a linear axis",
              "axA.barh(" in fig_src and "axA.set_xscale" not in fig_src, True)
        check("and the spec says so", "**Horizontal** bars (`barh`)" in spec,
              True)
        check("figure 2's x axis is linear, 0 to 4",
              "ax.set_xlim(0, 4.0)" in fig_src
              and "ax.set_xscale" not in fig_src, True)
        check("and the spec says so", "**linear**, limits `0` to\n  `4.0`"
              in spec, True)
        check("figure 2's neutrality line is dashed",
              'ax.axvline(1.0, color=C["ink"], lw=0.6, ls="--")' in fig_src,
              True)
        check("and the spec says so",
              "**Dashed vertical line at pN/pS = 1**" in spec, True)
        # The panel B title claimed the one thing section 3.7.2 withdraws.
        check("panel 3B is not titled prospective validation",
              "Prospective validation" in fig_src, False)
        title = "Retrospective temporal hold-out across five cut-offs"
        check("panel 3B carries the retrospective title", title in fig_src,
              True)
        check("and the spec quotes that title", title in spec, True)

        # The spec points the reader at two of the paper's numbered tables.
        # Table numbers move when a table is added, and one of these was the
        # manuscript's numbering rather than the paper's, so each is resolved
        # from PAPER.md's own captions instead of being spelled out here.
        flat_spec = re.sub(r"\s+", " ", spec)
        caps = dict(re.findall(r"^Table (\d+): (.*)$",
                               (REP / "phase4" / "PAPER.md").read_text(
                                   encoding="utf-8"), re.M))
        per_gene = [n for n, c in caps.items()
                    if c.startswith("Average precision by both virus and gene")]
        temporal = [n for n, c in caps.items()
                    if c.startswith("Average-precision lift over the test-set"
                                    " prevalence floor")]
        check("the paper has one per-gene table", len(per_gene), 1)
        check("the paper has one temporal table", len(temporal), 1)
        check("spec cites the per-gene table by its paper number",
              f"six rows in Table {per_gene[0]}." in flat_spec, True)
        check("spec cites the temporal table by its paper number",
              f"below Table {temporal[0]} at three of five cut-offs"
              in flat_spec, True)

        for stem in ("figure1_catalogue_vs_population", "figure2_selection",
                     "figure3_structural_signal"):
            for ext in ("pdf", "png"):
                f = REP / "phase4" / "figures" / f"{stem}.{ext}"
                if not f.exists():
                    failures.append(f"missing figure file: {stem}.{ext}")
                else:
                    checks += 1
                    record.append((f"figure file present, {stem}.{ext}",
                                   "present", "present", "pass"))

    corr = PROC / "feature_correlation_matrix.tsv"
    if not corr.exists():
        failures.append("feature correlation matrix not published")
    for doc in ("reports/phase4/MANUSCRIPT.md",
                "reports/phase4/PRE_DECLARATION.md",
                "data/release/DATA_DICTIONARY.md", "README.md"):
        if not (ROOT / doc).exists():
            failures.append(f"missing document: {doc}")

    # --- Citations. Every author-year in the body must have an entry in the
    # reference list and every entry must be cited. A reference list is the one
    # part of a paper where an error is invisible to every other check here.
    body, _, refs = ms.partition("## 11. References")
    if not refs:
        failures.append("MANUSCRIPT has no references section")
    else:
        flat_body = re.sub(r"\s+", " ", body)
        flat_refs = re.sub(r"\s+", " ", refs)
        # Entries are separated by blank lines; each opens with the first
        # author's surname and initials and carries the year in parentheses.
        entries = set()
        for block in re.split(r"\n[ \t]*\n", refs):
            flat = re.sub(r"\s+", " ", block).strip()
            m = re.match(r"([A-Z][A-Za-z'\-]+) [A-Z]{1,3}\b.*?\((\d{4})\)", flat)
            if m:
                entries.add((m.group(1), m.group(2)))
        cited = set()
        for m in re.finditer(
                r"([A-Z][A-Za-z'\-]+)(?: et al\.| and [A-Z][A-Za-z'\-]+)?"
                # The lookahead also accepts a citation that ends a markdown
                # table cell (" | "), which the earlier form silently missed.
                r" \(?(\d{4})\)?(?=[);,.:] |\) | \||$)", flat_body):
            if 1900 <= int(m.group(2)) <= 2026:
                cited.add((m.group(1), m.group(2)))
        # "Katoh and Standley 2013" also matches on the second surname, which
        # is not a reference key. "Henikoff and Henikoff" is not such a case.
        second = {(m.group(2), m.group(3)) for m in re.finditer(
            r"([A-Z][A-Za-z'\-]+) and ([A-Z][A-Za-z'\-]+) (\d{4})", flat_body)
            if m.group(1) != m.group(2)}
        cited -= second
        check("every in-text citation has a reference entry",
              sorted(c for c in cited if c not in entries), [])
        check("every reference entry is cited",
              sorted(e for e in entries if e not in cited), [])
        dois = re.findall(r"doi:(\S+?)(?:\s|$)", flat_refs)
        check("reference entries carry a DOI", len(dois) >= 33, True)
        check("every DOI is well formed",
              [d for d in dois if not re.match(r"^10\.\d{4,9}/\S+$", d)], [])
        check("DOIs are distinct", len(set(dois)), len(dois))
        # Phenotype references are catalogue-sourced and must say so, because
        # citing them does not assert that the primary record was read.
        check("phenotype references are labelled as catalogue-sourced",
              flat_refs.count("via HerpesDRG"), 9)
        check("the citation provenance note is present",
              "not from an independent literature search" in flat_refs, True)

    # --- The mathematics promised in the methods is actually written out.
    for label, needle in (
            ("Wilson interval", r"\sqrt{\frac{\hat{p}(1-\hat{p})}{n}"),
            ("Nei-Gojobori site counting", r"S(c) = \sum_{i=1}^{3}"),
            ("pathway averaging", r"\Pi_m"),
            ("Jukes-Cantor", r"-\frac{3}{4}\ln"),
            ("relative solvent accessibility", r"\mathrm{ASA}_{\max}(a_i)"),
            ("masked marginal", r"x_{\setminus i}"),
            ("average precision", r"\mathrm{AP} = \frac{1}{P}"),
            ("Matthews correlation", r"{\sqrt{(TP{+}FP)(TP{+}FN)"),
            ("two-sided bootstrap p", r"\widehat{\Pr}[\Delta \le 0]"),
            ("Holm adjustment", r"\tilde{p}_{(i)} = \max_{j \le i}"),
            ("permutation p", r"\rho^{*}_{r} \ge \rho_{\text{obs}}"),
            ("fold-change maximum", r"\mathrm{FC}(v) = \max"),
    ):
        check(f"methods write out the {label}", needle in ms, True)

    # GitHub applies Markdown backslash-escaping before it renders math, so a
    # backslash followed by punctuation loses its backslash and the character
    # shows up inside the formula. Only backslash + letters survives. This was
    # found by rendering the pushed file, not by reading it.
    fragile = {esc: ms.count(esc) for esc in
               ("\\!", "\\,", "\\;", "\\#", "\\{", "\\}", "\\|", "\\:")
               if esc in ms}
    check("no Markdown-fragile escapes in the mathematics", fragile, {})
    # A display block whose continuation line starts with "-" becomes a list.
    bad_dash = [b.strip()[:40] for b in re.findall(r"\$\$(.+?)\$\$", ms, re.S)
                if re.search(r"\n\s*-", b)]
    check("no display block continues with a dash", bad_dash, [])

    # Captions without images: the figures were committed and described for
    # weeks while section 9 displayed none of them. Paths are relative to the
    # manuscript's own directory, so they must resolve from there.
    ms_dir = REP / "phase4"
    for stem, label in (("figure1_catalogue_vs_population", "1"),
                        ("figure2_selection", "2"),
                        ("figure3_structural_signal", "3")):
        check(f"figure {label} is embedded",
              f"](figures/{stem}.png)" in ms, True)
        check(f"figure {label} links its vector PDF",
              f"](figures/{stem}.pdf)" in ms, True)
    refs = re.findall(r"\]\((figures/[^)]+)\)", ms)
    check("every figure path in the manuscript resolves",
          [p for p in refs if not (ms_dir / p).exists()], [])
    check("every embedded figure has alt text",
          [a for a in re.findall(r"!\[([^\]]*)\]\(figures/", ms) if len(a) < 20], [])

    # The reliability rule, which Figure 2 contradicted in the text for weeks:
    # the manuscript described one criterion of two, named one failing gene of
    # three, and said failing genes were withheld when the figure plots them.
    sel = rows(PROC / "selection_by_gene.tsv")
    unreliable = sorted(f"{r['virus']}:{r['gene']}" for r in sel
                        if r["reliable"] == "0")
    check("virus-gene combinations with an unreliable estimate",
          unreliable, ["HSV2:UL23", "HSV2:UL5", "HSV2:UL52"])
    by_gene = {f"{r['virus']}:{r['gene']}": r for r in sel}
    check("HSV-2 UL23 synonymous differences",
          float(by_gene["HSV2:UL23"]["Sd"]), 32.0, 0.01)
    check("HSV-2 UL23 synonymous sites, which are not the same thing",
          float(by_gene["HSV2:UL23"]["syn_sites"]), 303.0, 0.01)
    # Two of the three fail on concentration alone, not on Sd.
    for gene, share in (("HSV2:UL5", 0.733), ("HSV2:UL52", 0.616)):
        check(f"{gene} clears the Sd minimum",
              float(by_gene[gene]["Sd"]) >= 50, True)
        check(f"{gene} top-five non-synonymous share",
              float(by_gene[gene]["top5_site_share_of_nonsyn"]), share, 0.001)
    check("the manuscript states both reliability criteria",
          "five most variable sites" in ms and "$S_d \\ge 50$" in ms, True)
    check("the manuscript says failing genes are plotted, not withheld",
          "plotted greyed and labelled rather than dropped"
          in re.sub(r"\s+", " ", ms), True)
    check("the manuscript no longer calls Sd a count of sites",
          "32 synonymous sites" in ms, False)

    check("the statistics section exists", "### 2.8 Statistical definitions" in ms, True)
    check("the null's metric is named in 6.1",
          "Spearman $\\rho$ of **−0.16 to −0.29**" in ms, True)
    # Both replicate counts are stated, and they differ between phases. The
    # 2,000 replicates cover four metrics rather than every figure, so the
    # sentence names them and says which are point estimates.
    check("Phase 4 bootstrap size is stated",
          "2,000 replicates for average precision, precision at 95% recall"
          in ms, True)
    check("and the metrics without an interval are named",
          "point estimates without intervals" in ms, True)
    check("permutation replicate count is stated", "$R = 100$ replicates" in ms, True)

    # Both companion documents restate the temporal and cross-virus tables.
    # Each carried figures from a superseded run while this gate passed, so
    # every cell is now read back out of the committed summaries, and the
    # claims that are label-set-specific are required to say so.
    tmp = load(REP / "phase4" / "temporal_holdout.json")["label_sets"]
    flat_ms = re.sub(r"\s+", " ", ms)
    flat_guide = re.sub(r"\s+", " ", guide)
    cand = [("structure", ("structure_only", "structure_only_forest")),
            ("frequency", ("frequency_only",)),
            ("conservation", ("conservation_only",)),
            ("esm", ("esm_only",)),
            ("full", ("full_model", "full_model_forest"))]

    def cellnum(s):
        s = s.replace("**", "").replace("−", "-").replace("+", "").strip()
        m = re.search(r"-?\d+(?:\.\d+)?", s)
        return float(m.group(0)) if m else None

    def temporal_rows(doc):
        out = {}
        for line in doc.split("\n"):
            m = re.match(r"^\| \*{0,2}(20\d\d)\*{0,2} \|", line)
            if m:
                out[m.group(1)] = [c.strip() for c in
                                   line.strip().strip("|").split("|")]
        return out

    for name, doc in (("MANUSCRIPT", ms), ("guide", guide)):
        tr = temporal_rows(doc)
        check(f"{name} temporal table has five cut-offs", len(tr), 5)
        for yr, row in sorted(tr.items()):
            node = tmp["primary_tier_A"]["cutoffs"][yr]
            M = node["models"]
            check(f"{name} {yr} train n",
                  cellnum(row[1].split("→")[0]), node["n_train"])
            check(f"{name} {yr} test n",
                  cellnum(row[1].split("→")[1]), node["n_test"])
            for i, (grp, keys) in enumerate(cand, start=2):
                want = max(M[k]["ap_lift_over_prevalence"] for k in keys
                           if k in M)
                check(f"{name} {yr} {grp} lift", cellnum(row[i]),
                      round(want, 3), 0.0011)

    sec = tmp["secondary_all_tiers"]["cutoffs"]

    def secrange(keys):
        v = [max(n["models"][k]["ap_lift_over_prevalence"] for k in keys
                 if k in n["models"]) for n in sec.values()]
        return round(min(v), 3), round(max(v), 3)

    s_lo, s_hi = secrange(("structure_only", "structure_only_forest"))
    f_lo, f_hi = secrange(("frequency_only",))
    check("MANUSCRIPT quotes the secondary structure range",
          f"structure lift **+{s_lo:.3f} to +{s_hi:.3f}**" in flat_ms, True)
    check("MANUSCRIPT quotes the secondary frequency range",
          f"frequency **+{f_lo:.3f} to +{f_hi:.3f}**" in flat_ms, True)

    # The 0.169 ceiling on the alternatives holds on the primary set only.
    def bestalt(cutoffs):
        return max(max(v["ap_lift_over_prevalence"] for k, v in
                       n["models"].items()
                       if not k.startswith("structure_only"))
                   for n in cutoffs.values())

    check("primary alternatives stay under 0.169",
          bestalt(tmp["primary_tier_A"]["cutoffs"]) < 0.169, True)
    check("secondary alternatives do not",
          round(bestalt(sec), 3), 0.230, 0.0006)
    for name, doc in (("MANUSCRIPT", flat_ms), ("guide", flat_guide)):
        check(f"{name} quotes the secondary set's best alternative",
              f"best alternative reaches +{bestalt(sec):.3f}" in doc, True)
        check(f"{name} no longer claims that ceiling for every split",
              "no alternative reaching +0.169 at any split" in doc, False)
        check(f"{name} calls the splits nested, not independent",
              "nested retrospective splits" in doc, True)
        check(f"{name} no longer calls them independent prospective splits",
              "independent prospective splits" in doc, False)
        check(f"{name} says in or before the cut-off",
              "characterised in or before a" in doc, True)

    # Cross-virus: both estimators of both models, in both documents.
    cvd = cross["label_sets"]["primary_tier_A"]["directions"]
    cvcols = [("structure ridge", "structure_only"),
              ("structure forest", "structure_only_forest"),
              ("full ridge", "full_model"),
              ("full forest", "full_model_forest")]
    for name, doc in (("MANUSCRIPT", ms), ("guide", guide)):
        found = 0
        for line in doc.split("\n"):
            m = re.match(r"^\| \*{0,2}(HSV-[12] → HSV-[12])\*{0,2} \|",
                         line)
            if not m:
                continue
            found += 1
            key = (m.group(1).replace("HSV-1", "HSV1")
                   .replace("HSV-2", "HSV2").replace(" → ", "_to_"))
            node = cvd[key]
            row = [c.strip() for c in line.strip().strip("|").split("|")]
            off = len(row) - 4
            for i, (lab, mk) in enumerate(cvcols):
                check(f"{name} {key} {lab} AP", cellnum(row[off + i]),
                      node["models"][mk]["average_precision"], 0.0006)
        check(f"{name} cross-virus table has both directions", found, 2)
    for name, doc in (("MANUSCRIPT", flat_ms), ("guide", flat_guide)):
        check(f"{name} scopes the full model's collapse to ridge",
              "full model transfers only as a forest" in doc, True)

    # The DOI count belongs to the catalogue; the modelled variants use fewer.
    dy = {d: v for d, v in
          load(ROOT / "data" / "raw" / "doi_years.json")["years"].items()
          if v.get("year")}
    check("resolved DOIs in the catalogue", len(dy), 89)
    check("publishers behind them",
          len({v["publisher"] for v in dy.values()}), 10)
    for name, doc in (("MANUSCRIPT", flat_ms), ("guide", flat_guide)):
        check(f"{name} attributes the 89 to the catalogue",
              "89 distinct study DOIs in the active catalogue" in doc, True)
        check(f"{name} gives the modelled variants their own counts",
              "67 of those DOIs across 9 publishers" in doc, True)

    # The 3.8 corrections were rippled into the guide's section 10 by matching
    # exact phrases, which left an identically meaning sentence one heading
    # away: "that list" rather than "this list", and "comes out at zero" in
    # the bullet that 6.2/10.2 had already abandoned. Every check below reads
    # a value, and the three absence checks are case-insensitive.
    gflat = re.sub(r"\s+", " ", guide)
    msflat = re.sub(r"\s+", " ", ms)
    for name, flat in (("guide", gflat), ("MANUSCRIPT", msflat)):
        for stale in ("structural feature appears in this list",
                      "structural feature appears in that list",
                      "comes out at zero", "gap of zero",
                      "gap is zero across"):
            check(f"{name} free of {stale!r}", stale in flat.lower(), False)

    cmx = gap["correlation_matrix"]
    cprs = {(p["a"], p["b"]): p for p in cmx["pairs_above_0.5"]}
    gstruct = sorted(k for k in cprs
                     if "struct" in k[0] or "struct" in k[1])
    check("the two structural pairs", gstruct,
          [("esm_masked_marginal", "struct_dist_to_ligand"),
           ("esm_ref_logprob", "struct_dist_to_ligand")])
    check("rows behind the structural pairs",
          sorted({cprs[k]["n_complete"] for k in gstruct}), [113])
    check("rows behind every other pair",
          sorted({p["n_complete"] for k, p in cprs.items()
                  if k not in gstruct}), [119])
    check("guide 10.4 gives both row counts",
          "119 for every pair without a structural feature, 113 for the two "
          "with one" in gflat, True)
    check("guide 10.4 quotes the two structural correlations",
          "at −0.614 and +0.604 against `struct_dist_to_ligand`" in gflat,
          True)
    check("guide 10.4 bounds structure against the other two groups",
          "reaches |ρ| = 0.28 against either conservation feature, or 0.16 "
          "against any frequency feature" in gflat, True)
    check("guide 10.4 separates the two conservation features",
          "`cons_site_coverage`, is uncorrelated with frequency at −0.030"
          in gflat, True)
    check("guide 10.4 counts three facts", "three facts matter" in gflat, True)

    # Section 10.1 quoted the permutation arm's two rho values and the tuned
    # BLOSUM one under a single heading, with no scope and no mention that the
    # arm never fitted BLOSUM at all.
    pt = audit["leave_one_gene_out"]["permutation_tests"]
    lmods = metrics["label_sets"]["primary_tier_A"]["schemes"][
        "leave_one_gene_out"]["models"]
    check("BLOSUM is tuned-only: it has no permutation null",
          "blosum_only" in pt, False)
    check("but it does have a tuned ridge fit",
          "baseline:blosum_only|ridge" in lmods, True)
    check("the tuned BLOSUM ridge the guide quotes",
          lmods["baseline:blosum_only|ridge"]["spearman"], -0.254, 0.0006)
    check("the permuted frequency ridge",
          pt["frequency_only"]["observed_spearman"], -0.151, 0.0006)
    check("the permuted conservation ridge",
          pt["conservation_only"]["observed_spearman"], -0.228, 0.0006)
    for name, flat in (("guide", gflat), ("MANUSCRIPT", msflat)):
        check(f"{name} quotes the permuted frequency ridge, not the tuned one",
              "frequency-only (−0.151)" in flat, True)
        check(f"{name} no longer quotes −0.150 for it",
              "frequency-only (−0.150)" in flat, False)
        check(f"{name} excepts BLOSUM from the permutation arm",
              "BLOSUM-only (−0.254) is there arithmetically too" in flat,
              True)
        check(f"{name} names the tuned conservation forest",
              "+0.249 under leave-one-gene-out, +0.105 under position blocks"
              in flat, True)
    for s, want in (("leave_one_gene_out", 0.249), ("position_blocks", 0.105)):
        check(f"tuned conservation forest, {s}",
              round(metrics["label_sets"]["primary_tier_A"]["schemes"][s][
                  "models"]["baseline:conservation_only|forest"]["spearman"],
                  3), want, 0.0006)
    check("guide 10.1 scopes its figures to the ridge",
          "Every figure here other than the BLOSUM62 one is the fixed-α "
          "ridge the permutation arm fits" in gflat, True)
    check("MANUSCRIPT 6.1 no longer claims the arm for every figure",
          "every figure in this section is the fixed-$\\alpha$ ridge"
          in msflat, False)
    check("MANUSCRIPT 6.1 scopes the claim to the nulls",
          "every null below is the fixed-$\\alpha$ ridge or 100-tree forest"
          in msflat, True)

    # Section 9's table named the estimator on four rows and not on the other
    # four, which read as the feature group when every value in it is a ridge
    # and the conservation forest clears the floor the row sits on.
    check("the conservation forest the unlabelled row was read as",
          round(pb["models"]["baseline:conservation_only|forest"][
              "average_precision"], 3), 0.765, 0.0006)
    for label, key in (("ESM-2 only (ridge)", "baseline:esm_only|ridge"),
                       ("Amino-acid properties only (ridge)",
                        "baseline:properties_only|ridge"),
                       ("**Frequency only (ridge)**",
                        "baseline:frequency_only|ridge"),
                       ("Conservation only (ridge)",
                        "baseline:conservation_only|ridge")):
        row = [l for l in guide.split("\n")
               if l.strip().startswith("| " + label + " |")]
        if len(row) != 1:
            failures.append(f"guide section 9 has {len(row)} rows labelled "
                            f"{label!r}, expected 1")
            continue
        cell = row[0].strip("| ").split("|")[1].replace("*", "").strip()
        check(f"guide section 9, {label}", float(cell),
              round(pb["models"][key]["average_precision"], 3), 0.0006)

    # 10.3's 0.848 is one estimator under one scheme; the forest reaches 0.836
    # under the same scheme and 0.848 under the other.
    check("the ESM-2 ridge AP under position blocks",
          round(pb["models"]["baseline:esm_only|ridge"][
              "average_precision"], 3), 0.848, 0.0006)
    check("the ESM-2 forest AP under position blocks",
          round(pb["models"]["baseline:esm_only|forest"][
              "average_precision"], 3), 0.836, 0.0006)
    check("guide 10.3 names the estimator and scheme behind 0.848",
          "as a ridge under position blocks it reaches AP 0.848" in gflat,
          True)

    # MANUSCRIPT section 5.2 restates the whole benchmark table and this gate
    # read none of it, so two cells kept their pre-tie-fix values and the
    # heading below the table asserted the opposite of its own lift column.
    floor = metrics["label_sets"]["primary_tier_A"]["prevalence"]
    b52 = {"Structure only (forest)": "baseline:structure_only|forest",
           "Structure only (ridge)": "baseline:structure_only|ridge",
           "ESM-2 only (ridge)": "baseline:esm_only|ridge",
           "BLOSUM62 only (forest)": "baseline:blosum_only|forest",
           "Amino-acid properties only (ridge)":
               "baseline:properties_only|ridge",
           "Frequency only (ridge)": "baseline:frequency_only|ridge",
           "Conservation only (ridge)": "baseline:conservation_only|ridge",
           "BLOSUM62 only (ridge)": "baseline:blosum_only|ridge"}
    seen52 = 0
    for line in ms.split("\n"):
        cs = [c.replace("**", "").strip() for c in line.strip().strip("|").split("|")]
        if len(cs) != 5 or cs[0] not in b52:
            continue
        seen52 += 1
        ap = pb["models"][b52[cs[0]]]["average_precision"]
        check(f"MANUSCRIPT 5.2 {cs[0]} AP", float(cs[1].split()[0]), ap,
              0.0006)
        check(f"MANUSCRIPT 5.2 {cs[0]} lift",
              float(cs[2].replace("−", "-").replace("+", "")),
              ap - floor, 0.0006)
    check("MANUSCRIPT 5.2 lists all eight feature sets", seen52, 8)
    check("the two cells that were stale",
          [round(pb["models"]["baseline:blosum_only|forest"][
              "average_precision"], 3),
           round(pb["models"]["baseline:blosum_only|ridge"][
               "average_precision"], 3)], [0.798, 0.717])

    # The heading under that table, and the same claim in section 8.
    fpb = pb["models"]["baseline:frequency_only|ridge"]["average_precision"]
    flogo = metrics["label_sets"]["primary_tier_A"]["schemes"][
        "leave_one_gene_out"]["models"]["baseline:frequency_only|ridge"][
            "average_precision"]
    check("frequency is above the floor under position blocks",
          fpb > floor, True)
    check("and below it under leave-one-gene-out", flogo < floor, True)
    check("the position-blocks lift", fpb - floor, 0.017, 0.0006)
    check("the leave-one-gene-out lift", flogo - floor, -0.016, 0.0006)
    check("MANUSCRIPT 5.2 no longer says frequency is below its floor",
          "Frequency scores below its own no-skill floor" in msflat, False)
    check("MANUSCRIPT 5.2 matches its own lift column",
          "**Frequency and conservation both sit at their own no-skill "
          "floor**, lifting it by +0.017 and −0.002" in msflat, True)
    check("MANUSCRIPT 8 no longer says it either",
          "it scores below its own no-skill floor" in msflat, False)
    check("MANUSCRIPT 8 gives both schemes",
          "it sits at its own no-skill floor under position blocks (+0.017) "
          "and below it under leave-one-gene-out (−0.016)" in msflat, True)

    # The same phrase stood in MANUSCRIPT twice and in the guide once, which
    # the paper-only gate could not see.
    for name, flat in (("MANUSCRIPT", msflat), ("guide", gflat)):
        check(f"{name} free of the old primase phrase",
              "the feature measures nothing" in flat, False)
        check(f"{name} says what the distance is to instead",
              "no ligand binds the chain's own" in flat, True)
    check("MANUSCRIPT fixed both of its copies",
          msflat.count("no ligand binds the chain's own"), 2)

    # The data dictionary said "Three files" and pointed at row counts that
    # the summary did not record, while data/release/ held five tables.
    relfiles = sorted(p.name for p in REL.glob("*.tsv"))
    check("tab-separated tables in data/release", len(relfiles), 5)
    rsf = load(REP / "phase4" / "release_summary.json")["files"]
    check("tables the release stage digests", len(rsf), 3)
    ddflat = re.sub(r"\s+", " ", dd)
    check("the dictionary no longer counts three files",
          "Three files, all tab-separated" in ddflat, False)
    check("the dictionary counts five", "Five files, all tab-separated"
          in ddflat, True)
    check("and says which three carry a checksum",
          "The SHA-256 checksum, byte count and row count of the first three "
          "are in `reports/phase4/release_summary.json`; the last two are "
          "written by later stages of the pipeline and carry no checksum."
          in ddflat, True)
    ddrows = {}
    for line in dd.split("\n"):
        cs = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cs) == 3 and cs[0].startswith("`") and cs[0].endswith(".tsv`"):
            ddrows[cs[0].strip("`")] = cs[1]
    check("the dictionary tabulates every released table",
          sorted(ddrows), relfiles)
    for name, stated in ddrows.items():
        actual = sum(1 for _ in open(REL / name, encoding="utf-8")) - 1
        check(f"dictionary row count, {name}",
              int(stated.replace(",", "")), actual)
    for name, node in rsf.items():
        actual = sum(1 for _ in open(ROOT / name, encoding="utf-8")) - 1
        check(f"release summary row count, {name}",
              node.get("rows", "no rows key"), actual)
        check(f"release summary byte count, {name}", node["bytes"],
              (ROOT / name).stat().st_size)

    # MANUSCRIPT cited Meier et al. as a bare volume with the preprint DOI
    # while PAPER cited the proceedings pages, so the two disagreed on what
    # was being cited. The pages are read out of PAPER rather than restated.
    paper18 = [l for l in (REP / "phase4" / "PAPER.md").read_text(
        encoding="utf-8").split("\n") if l.startswith("18. Meier J")]
    check("PAPER has one Meier entry", len(paper18), 1)
    m18 = re.search(r"Processing Systems\. 2021;(\d+):(\d+)\u2013(\d+)",
                    paper18[0] if paper18 else "")
    check("and it carries a volume and page range", bool(m18), True)
    if m18:
        vol, lo, hi = m18.group(1), m18.group(2), m18.group(3)
        check("MANUSCRIPT cites the same volume and pages",
              "Processing Systems* %s:%s\u2013%s." % (vol, lo, hi) in msflat,
              True)
        check("MANUSCRIPT no longer cites a bare volume",
              "Processing Systems* %s. Preprint:" % vol in msflat, False)

    # PAPER.md's overclaim sweep had to reach the other two documents or the
    # three would disagree about the unit of the retained set and about how
    # strongly the results are stated.  Gate 1 owns PAPER.md; these are the
    # same claims in the two documents this gate owns, and none of them had
    # any coverage here before, so the sweep passed this gate untouched.
    # Section 2.2 of both says the retained set is accessions rather than
    # demonstrably independent isolates, so neither may count it in isolates.
    for name, flat in (("guide", gflat), ("MANUSCRIPT", msflat)):
        for counted in ("analysed isolates", "retained isolates",
                        "599 isolates", "isolates with a recorded origin",
                        "bootstrap over isolates", "number of isolates",
                        "300 isolates", "451 isolates", "33 isolates",
                        "ten isolates", "HSV-1 isolates",
                        "the isolates are closely related",
                        "the isolates are nearly identical"):
            check("%s does not count the retained set as %r"
                  % (name, counted), counted in flat, False)
        # Superlatives that ranked a result against the rest of the project on
        # no stated criterion, and the epistemic verbs that asserted proof.
        for over in ("the cleanest result in the project",
                     "the most persuasive single result in the project",
                     "clearest target for future assay work",
                     "clearest call to action",
                     "reasonably common",
                     "markedly weaker purifying selection",
                     "resistance substitution, establishing a"):
            check("%s carries no overclaim %r" % (name, over),
                  over in flat, False)
    # The clinical-isolate senses are legitimate and must survive the sweep.
    for name, flat in (("guide", gflat), ("MANUSCRIPT", msflat)):
        check("%s keeps the serial-isolate sense" % name,
              "serial isolates" in flat, True)
    check("MANUSCRIPT keeps the clinical-isolate evidence tier",
          "clinical isolate" in msflat, True)
    # Both now state the structural result as a rank over five nested splits.
    for name, flat in (("guide", gflat), ("MANUSCRIPT", msflat)):
        check("%s scopes the structural result to five nested splits" % name,
              "structure-only ranks first at all five" in flat, True)
    # The guide quoted 7.6% for R222C before patient collapse; the paper and
    # the release table give 19 of 253, which is 7.5%, falling to 11 of 239.
    import csv as _csv
    with (ROOT / "data" / "release" / "master_variant_table.tsv").open(
            encoding="utf-8") as fh:
        _r222 = [r for r in _csv.DictReader(fh, delimiter="\t")
                 if r["gene"] == "UL23" and r["virus"] == "HSV1"
                 and r["aa_change"] == "R222C"]
    check("one R222C row in the release table", len(_r222), 1)
    if _r222:
        _k, _n = int(_r222[0]["count"]), int(_r222[0]["coverage"])
        check("R222C after collapse is 11 of 239", (_k, _n), (11, 239))
        check("and the guide quotes its post-collapse rate",
              "%.1f%%" % (100.0 * _k / _n) in gflat, True)
    check("the guide quotes 19 of 253 before collapse as 7.5%",
          "from 19 carriers to 11, and 7.5%" in gflat, True)
    check("and no longer quotes 7.6%", "7.6%" in gflat, False)

    # README.md and DATA_DICTIONARY.md are this gate's, but the terminology
    # loop above ran only over the guide and the manuscript, so those two had
    # no coverage at all and kept "single-isolate variants" and a `coverage`
    # column defined as "Isolates with a called residue".  The patterns below
    # are patterns rather than an enumerated list, and they run over all four.
    readmeflat = re.sub(r"\s+", " ",
                        (ROOT / "README.md").read_text(encoding="utf-8"))
    dictraw = (ROOT / "data" / "release" / "DATA_DICTIONARY.md").read_text(
        encoding="utf-8")
    dictflat = re.sub(r"\s+", " ", dictraw)
    ALL_DOCS = (("guide", gflat, guide), ("MANUSCRIPT", msflat, ms),
                ("README", readmeflat,
                 (ROOT / "README.md").read_text(encoding="utf-8")),
                ("data dictionary", dictflat, dictraw))
    for name, flat, raw in ALL_DOCS:
        hdr = [l for l in raw.replace("\r\n", "\n").split("\n")
               if re.search(r"\|\s*Isolates\s*\|", l)]
        check("%s has no table header counting Isolates" % name, hdr, [])
        for per in ("isolate protein", "isolate codon", "isolate coding",
                    "single isolate", "single-isolate",
                    "no isolate covers", "isolate in any gene",
                    "Isolates with a called residue"):
            check("%s carries no per-record isolate sense %r" % (name, per),
                  per in flat, False)
    # R222C's prose, which no check covered: the guide was corrected in the
    # sweep and the manuscript was not, because the 7.6% guard read gflat.
    for name, flat in (("guide", gflat), ("MANUSCRIPT", msflat)):
        check("%s no longer quotes 7.6%% for R222C" % name,
              "7.6%" in flat, False)
        check("%s quotes 19 of 253 before collapse as 7.5%%" % name,
              "7.5%" in flat, True)
    if _r222:
        _lo = float(_r222[0]["loso_min_freq"])
        check("R222C leave-one-study-out minimum from source",
              round(_lo, 6), 0.013393)
        # 1.4% was in MANUSCRIPT while the table two lines above it printed
        # 0.0134, and PAPER.md already said 1.3%.
        # Three documents quote this figure in three different
        # sentences -- "takes the frequency to", "takes it to" and
        # "leaves" -- so the guard is on the figure, not a phrasing.
        _bad = "%.1f%%" % (100.0 * _lo + 0.1)
        _pflat = re.sub(r"\s+", " ", (REP / "phase4" / "PAPER.md"
                                      ).read_text(encoding="utf-8"))
        for _n, _f in (("guide", gflat), ("MANUSCRIPT", msflat),
                       ("PAPER", _pflat)):
            check("%s quotes R222C post-submission as %.1f%%"
                  % (_n, 100.0 * _lo),
                  "%.1f%%" % (100.0 * _lo) in _f, True)
            check("%s quotes it nowhere as %s" % (_n, _bad),
                  _bad in _f, False)
    # MANUSCRIPT section 4.2 kept the heading PAPER section 3.5 abandoned,
    # because HSV-2 UL5 carries H334R at 2 of 247 rather than nothing.
    paper35 = (REP / "phase4" / "PAPER.md").read_text(encoding="utf-8")
    for name, text in (("MANUSCRIPT", ms), ("PAPER", paper35)):
        check("%s drops the effectively-zero heading" % name,
              "baseline is effectively zero" in text, False)
    check("MANUSCRIPT 4.2 names the absence and the rate",
          "### 4.2 Catalogued helicase\u2013primase carriage is absent in"
          " HSV-1 and 0.8% in HSV-2 UL5" in ms, True)

    # README.md's own figures.  The terminology loop above reads it, but
    # nothing read its numbers, so these four were wrong in a document the
    # gate's docstring claims to cover.
    rm = (ROOT / "README.md").read_text(encoding="utf-8")
    rmflat = re.sub(r"\s+", " ", rm)
    with (ROOT / "data" / "release"
          / "reclassification_table.tsv").open(encoding="utf-8") as fh:
        _rec = list(csv.DictReader(fh, delimiter="\t"))
    check("the catalogue has 644 entries", len(_rec), 644)
    # 643 of the 644 lie in the four aligned genes; HSV-1 UL29 P597L does not,
    # so "644 substitutions in the four target genes" was false.
    _four = {"UL23", "UL30", "UL5", "UL52"}
    _in4 = sum(1 for r in _rec if r["gene"] in _four)
    _out = sorted({r["gene"] for r in _rec if r["gene"] not in _four})
    check("of which this many are in the four aligned genes", _in4, 643)
    check("and the remainder is UL29 alone", _out, ["UL29"])
    check("README splits the 644 rather than placing them all in four genes",
          "644 substitutions \u2014 %d in the four target genes and one in"
          " UL29" % _in4 in rmflat, True)
    check("README no longer puts all 644 in the four genes",
          "644 substitutions in the four target genes" in rmflat, False)
    # The 41 unphenotyped-but-common entries are bounded above as well as
    # below: the flag requires the band, and no entry reaches 50%.
    _u = [r for r in _rec if r["flag"] == "unphenotyped_but_common"]
    check("the unphenotyped-but-common entries", len(_u), 41)
    _f = [float(r["frequency"]) for r in _u]
    check("all of them sit above 1%", min(_f) > 0.01, True)
    check("and all below 50%", max(_f) < 0.50, True)
    check("README bounds them both ways",
          "between 1% and 50%" in rmflat, True)
    check("README does not define them by a lower bound alone",
          "carried by more than 1% of circulating virus" in rmflat, False)
    # Their fold change is absent from the catalogue, which is all this work
    # read; README had widened that to the whole literature, which it also
    # says it could not check -- only 3 of the 20 studies have free full text.
    check("no entry among them carries a numeric fold change",
          [r["aa_change"] for r in _u if (r["max_fold_change"] or "").strip()],
          [])
    check("README scopes the absent fold change to the catalogue",
          "no measured fold change in the catalogue" in rmflat, True)
    check("and not to the whole literature",
          "anywhere in the literature" in rmflat, False)

    # Every file in data/release must appear in README's artefacts table, or
    # the table silently falls behind the directory, which is how
    # tier_provenance_table.tsv went unlisted.
    _relsec = rm[rm.index("### Released artefacts"):]
    _relsec = _relsec[:_relsec.index("The alignment comparisons live in")]
    for _p in sorted((ROOT / "data" / "release").iterdir()):
        check("README's artefacts table lists %s" % _p.name,
              "data/release/%s" % _p.name in _relsec, True)
    # The primary-reference table covers Table 9's three alleles too, so its
    # description must not stop at the 7 and the 41.
    with (ROOT / "data" / "release"
          / "primary_reference_table.tsv").open(encoding="utf-8") as fh:
        _nref = sum(1 for _ in fh) - 1
    check("the primary-reference table's row count", _nref, 168)
    check("README gives that row count", "%d rows" % _nref in _relsec, True)
    check("and says the three circulating alleles are in it",
          "three apparent circulating resistance alleles" in
          re.sub(r"\s+", " ", _relsec), True)

    # The committed size, to the nearest 10 MB so that ordinary growth in the
    # report TSVs does not move it.  README had 130 MB against 148 on disk,
    # because it counted data/raw and not data/processed.
    _tracked = 0
    for _line in subprocess.run(["git", "ls-files"], cwd=str(ROOT),
                                capture_output=True, text=True
                                ).stdout.splitlines():
        _fp = ROOT / _line
        if _fp.is_file():
            _tracked += _fp.stat().st_size
    _mb = int(round(_tracked / 1048576.0 / 10.0) * 10)
    check("README quotes the committed size to the nearest 10 MB",
          "about %d MB" % _mb in rmflat, True)

    # REPRODUCIBILITY.md is the orientation table's business, not a mention
    # buried four sections later.
    _start = rm[rm.index("## Where to start"):]
    _start = _start[:_start.index("`reports/phase4/MANUSCRIPT.md`")]
    for _doc in ("reports/phase4/PAPER.md", "RESEARCH_GUIDE.md",
                 "REPRODUCIBILITY.md", "data/release/DATA_DICTIONARY.md",
                 "reports/phase4/PRE_DECLARATION.md",
                 "reports/phase4/VERIFICATION_GUIDE.md"):
        check("the orientation table points at %s" % _doc,
              _doc in _start, True)

    # Two classes of defect that live in the prose of every document, so they
    # are checked over all nine rather than in the one place each was found.
    _DOCS = [
        ("README", ROOT / "README.md"),
        ("the guide", ROOT / "RESEARCH_GUIDE.md"),
        ("REPRODUCIBILITY", ROOT / "REPRODUCIBILITY.md"),
        ("PAPER", REP / "phase4" / "PAPER.md"),
        ("MANUSCRIPT", REP / "phase4" / "MANUSCRIPT.md"),
        ("the verification guide", REP / "phase4" / "VERIFICATION_GUIDE.md"),
        ("the pre-declaration", REP / "phase4" / "PRE_DECLARATION.md"),
        ("the figure specs", REP / "phase4" / "FIGURE_SPECS.md"),
        ("the data dictionary", ROOT / "data" / "release" / "DATA_DICTIONARY.md"),
    ]
    # Section 3.7.2 withdraws "prospective": the split is retrospective with
    # contemporary features.  Every legitimate use of the word is therefore
    # either negated or quoted as the wording that was withdrawn, so an
    # unnegated, unquoted use is an assertion of the thing the paper denies.
    # Guarding the word rather than a phrase closes the class; the two earlier
    # guards named p4_08_figures.py and "independent prospective splits", and
    # README's "holds up prospectively" sat between them.
    for _nm, _fp in _DOCS:
        _flat = re.sub(r"\s+", " ", _fp.read_text(encoding="utf-8"))
        _bare = [_flat[max(0, m.start() - 60):m.end()]
                 for m in re.finditer(r"prospectiv\w*", _flat)
                 if "not " not in _flat[max(0, m.start() - 60):m.start()]
                 and '"' not in _flat[max(0, m.start() - 60):m.start()]]
        check("%s asserts nothing prospective" % _nm, _bare, [])
    # A code span that wraps across a newline renders with the newline as a
    # space, so the path or the gate output inside it is silently wrong.  Both
    # instances came from reflowing a paragraph around a span that was already
    # there, which is why the check is parity per line and not a path pattern.
    for _nm, _fp in _DOCS:
        _odd, _fence = [], False
        for _i, _l in enumerate(_fp.read_text(encoding="utf-8"
                                              ).replace("\r\n", "\n"
                                                        ).split("\n"), 1):
            if _l.startswith("```"):
                _fence = not _fence
            elif not _fence and _l.count("`") % 2:
                _odd.append(_i)
        check("%s closes every code span on its own line" % _nm, _odd, [])

    # The Aim 3 row of README's summary table.  "Baseline established for UL5
    # and UL52" gave no species, and the zero is HSV-1's alone.
    _aim = [_l for _l in rm.split("\n")
            if _l.startswith("| 3 |") or _l.startswith("| 4 |")]
    check("README's summary table has an Aim 3 and an Aim 4 row", len(_aim), 2)
    _a3, _a4 = _aim
    _h1u5 = hp["baseline_carriage"]["HSV1:UL5"]
    _h1u52 = hp["baseline_carriage"]["HSV1:UL52"]
    _h2u5 = hp["baseline_carriage"]["HSV2:UL5"]
    check("the Aim 3 row scopes the zero to HSV-1's two genes",
          "%d HSV-1 UL5" % _h1u5["n_isolates"] in _a3
          and "%d HSV-1 UL52" % _h1u52["n_isolates"] in _a3, True)
    check("and gives HSV-2 UL5's carriage rather than omitting it",
          "%.1f%% in HSV-2 UL5" % (100.0 * _h2u5["proportion"]) in _a3, True)
    check("so it no longer puts both genes in one unscoped claim",
          "established for UL5 and UL52" in _a3, False)
    # The Aim 4 row's scope is the paper's own: best at every cut-off, not
    # prospectively.  Pinning it to the paper's wording means a change there
    # fails here rather than leaving the two documents to drift.
    _pap = re.sub(r"\s+", " ", (REP / "phase4" / "PAPER.md"
                                ).read_text(encoding="utf-8"))
    check("the paper scopes structure's consistency to the cut-offs",
          "best at every temporal cut-off" in _pap, True)
    check("and the Aim 4 row says the same",
          "every temporal cut-off" in _a4, True)

    # VERIFICATION_GUIDE.md quotes both gate sizes, their sum, and what the
    # scope column of reconcile_report.tsv contains.  Nothing owned that file,
    # so it claimed tags (`prose`, `abstract`, `3.6.1`) that the report has
    # never carried and a prose split that was derived nowhere.  The sizes are
    # read from the reports the gates actually write.
    vg = (REP / "phase4" / "VERIFICATION_GUIDE.md").read_text(
        encoding="utf-8")
    vgflat = re.sub(r"\s+", " ", vg)
    rr = REP / "phase4" / "reconcile_report.tsv"
    vr = REP / "phase4" / "verify_report.tsv"
    check("both gate reports exist", rr.exists() and vr.exists(), True)
    if rr.exists() and vr.exists():
        rows1 = rr.read_text(encoding="utf-8").rstrip("\n").split("\n")[1:]
        n1 = len(rows1)
        check("the guide quotes gate 1's size",
              "`p4_11_reconcile_paper.py` | %d |" % n1 in vgflat, True)
        # This gate's own size cannot come from its own report, which is a run
        # behind.  RESEARCH_GUIDE.md's figure is pinned to the live counter at
        # the end of this function, so the two documents are made to agree.
        mg = re.search(r"runs \*\*(\d+) checks\*\*", guide)
        check("the research guide states a size for this gate", bool(mg), True)
        if mg:
            n2 = int(mg.group(1))
            check("the verification guide quotes the same size for this gate",
                  "`p4_05_verify.py` | %d |" % n2 in vgflat, True)
            check("and their sum, twice",
                  vgflat.count("{:,}".format(n1 + n2)), 2)
        # The scope column is what a reader sorts the report by, so the guide
        # must name the tags it really holds and their real counts.
        scopes = {}
        for line in rows1:
            s = line.split("\t")[0]
            scopes[s] = scopes.get(s, 0) + 1
        check("reconcile_report.tsv carries exactly two scope tags",
              len(scopes), 2)
        for tag, n in sorted(scopes.items()):
            check("the guide names the %r scope and its count" % tag,
                  "`%s` (%d)" % (tag, n) in vgflat, True)
        for absent in ("`prose` (", "`abstract` (", "`3.6.1` ("):
            check("the guide claims no scope tag %r" % absent,
                  absent in vgflat, False)
        check("the guide no longer quotes a prose split derived nowhere",
              "568 checks on prose" in vgflat, False)

    # REPRODUCIBILITY.md consolidates the sources, timestamps and digests that
    # were scattered across PROVENANCE.md, release_summary.json,
    # requery_check.json, doi_years.json and run_all.py.  It restates figures,
    # so each one is checked against its own source here.
    rp = (ROOT / "REPRODUCIBILITY.md").read_text(encoding="utf-8")
    rpflat = re.sub(r"\s+", " ", rp)
    prov = (ROOT / "data" / "raw" / "PROVENANCE.md").read_text(encoding="utf-8")
    rel = json.loads((REP / "phase4" / "release_summary.json").read_text(
        encoding="utf-8"))
    req = json.loads((REP / "phase4" / "requery_check.json").read_text(
        encoding="utf-8"))
    dy = json.loads((ROOT / "data" / "raw" / "doi_years.json").read_text(
        encoding="utf-8"))

    # 1.1 HerpesDRG, pinned by commit and MD5 because it is a live repository.
    for field in ("22fc18676a1ea49cd6d7cd1c3280db210a7580e6",
                  "d78ad69a5879d854a2d1b22a2698ae46",
                  "2026-11-01T19:30:05Z"):
        check("PROVENANCE.md carries %s" % field[:16], field in prov, True)
        check("and REPRODUCIBILITY.md quotes it", field in rpflat, True)
    check("the catalogue is restricted to active entries",
          'status == "A"' in rp, True)

    # 1.3 the frozen GenBank queries, from the release summary.
    for virus in ("HSV1", "HSV2"):
        q = rel["queries"][virus]
        check("%s query term is quoted" % virus,
              "`%s`" % q["query_term"] in rpflat, True)
        check("%s query date is quoted" % virus,
              q["query_date"] in rpflat, True)
        check("%s taxid is quoted" % virus,
              "| %d |" % q["taxid"] in rpflat, True)
        check("%s returned count is quoted" % virus,
              str(q["n_returned"]) in rpflat, True)
    check("the two queries total 1,143 records",
          sum(rel["queries"][v]["n_returned"] for v in ("HSV1", "HSV2")), 1143)
    check("and REPRODUCIBILITY.md says so", "1,143 records in total" in rpflat,
          True)

    # 2. the re-query check, thirty-three days after the freeze.
    check("the re-query timestamp is quoted", req["checked_at"] in rpflat, True)
    for virus in ("HSV1", "HSV2"):
        f = req["frozen_queries"][virus]
        check("%s re-query is unchanged in the source" % virus,
              (f["frozen_n"], f["n_now"], f["delta"]),
              (f["frozen_n"], f["frozen_n"], 0))
        check("%s re-query row is quoted" % virus,
              "| %d | %d | %d |" % (f["frozen_n"], f["n_now"], f["delta"])
              in rpflat, True)
    _fz = datetime.date(*[int(x) for x in req["frozen_at"].split("-")])
    _ck = datetime.date(*[int(x) for x in req["checked_at"][:10].split("-")])
    check("the gap between freeze and re-query", (_ck - _fz).days, 33)
    check("and REPRODUCIBILITY.md calls it thirty-three days",
          "thirty-three days after the freeze" in rpflat, True)
    for key, virus, want in (("any_length", "HSV1", None),
                             ("any_length", "HSV2", None),
                             ("under_10kb", "HSV1", None),
                             ("under_10kb", "HSV2", None),
                             ("relaxed_band_100_140kb", "HSV1", None),
                             ("relaxed_band_100_140kb", "HSV2", None)):
        n = req["context"][key][virus]
        check("the %s %s context count is quoted" % (key, virus),
              "{:,}".format(n) in rpflat or str(n) in rpflat, True)

    # 3. Crossref, which the temporal split reads from cache.
    check("the Crossref retrieval timestamp is quoted",
          dy["retrieved"] in rpflat, True)
    check("the number of resolved DOIs is quoted",
          "%d DOIs resolved" % len(dy["years"]) in rpflat, True)
    check("and the source host is quoted", dy["source"] in rpflat, True)

    # 4. the released artefacts, digest, bytes and rows.
    for path, meta in rel["files"].items():
        check("%s digest is quoted" % path, meta["sha256"] in rpflat, True)
        check("%s byte count is quoted" % path,
              "| {:,} |".format(meta["bytes"]) in rpflat, True)
        check("%s row count is quoted" % path,
              "{:,} |".format(meta["rows"]) in rpflat, True)
    # The two later tables carry no digest, so their row counts are the claim.
    for name, want in (("tier_provenance_table.tsv", 119),
                       ("primary_reference_table.tsv", 168)):
        with (ROOT / "data" / "release" / name).open(encoding="utf-8") as fh:
            n = sum(1 for _ in fh) - 1
        check("%s has %d rows on disk" % (name, want), n, want)
        check("and REPRODUCIBILITY.md quotes it",
              "`%s` (%d rows)" % (name, n) in rpflat, True)

    # 4b. the curation cascade, which must sum to the retrieved total.
    fates = rel["accession_fates"]
    check("the fates sum to the retrieved records", sum(fates.values()), 1143)
    for fate, n in fates.items():
        check("the %s fate count is quoted" % fate,
              "| %d |" % n in rpflat, True)

    # 5. one seed, and the stage list in run_all order.
    runall = (ROOT / "scripts" / "run_all.py").read_text(encoding="utf-8")
    seeds = set(re.findall(r"^SEED = (\d+)", runall, re.M))
    for s in (ROOT / "scripts").glob("*.py"):
        seeds |= set(re.findall(r"^SEED = (\d+)",
                                s.read_text(encoding="utf-8"), re.M))
    check("the project uses a single seed", len(seeds), 1)
    check("and REPRODUCIBILITY.md names it",
          "`%s`" % seeds.pop() in rpflat, True)
    block = runall[runall.index("STAGES = ["):]
    block = block[:block.index("\n]")]
    stages = re.findall(r"[\"\']((?:p\d|phase)[0-9a-z_]*\.py)[\"\']", block)
    check("run_all declares 30 stages", len(stages), 30)
    for st in stages:
        check("REPRODUCIBILITY.md lists stage %s" % st, st in rpflat, True)
    check("and no stage it lists is absent from run_all",
          sorted(set(re.findall(r"\b((?:p\d|phase)[0-9a-z_]*\.py)",
                                rp))) == sorted(set(stages)), True)
    # The release stage runs before the primary-reference stage, which is why
    # primary_reference_table.tsv has no digest in the release summary.
    check("the release stage precedes the primary-reference stage",
          stages.index("p4_03_release.py")
          < stages.index("p4_10_primary_refs.py"), True)
    check("and REPRODUCIBILITY.md gives that as the reason",
          "runs before `p4_10_primary_refs.py`, which is why" in rpflat, True)

    # 6. the one non-deterministic result, and 7's open items.
    check("the aligner tie-break is disclosed",
          "467 or 474" in rpflat, True)
    check("with the largest frequency shift it cannot move",
          "0.0137, in HSV-2 UL23 T270P" in rpflat, True)
    check("REPRODUCIBILITY.md does not quote a gate size",
          bool(re.search(r"\b\d{3} checks|\b\d,\d{3} checks", rpflat)),
          False)
    check("it points at the verification guide for them instead",
          "VERIFICATION_GUIDE.md" in rpflat, True)
    # A document nothing points at is a document nobody reads.
    check("README points at REPRODUCIBILITY.md",
          "`REPRODUCIBILITY.md` collects what identifies the inputs"
          in re.sub(r"\s+", " ",
                    (ROOT / "README.md").read_text(encoding="utf-8")),
          True)
    check("and so does the verification guide",
          "see `REPRODUCIBILITY.md` at the repository root" in vgflat,
          True)
    check("and it leaves the open items open",
          "[Author 1]" in rp and "repository URL" in rpflat, True)

    # The guide quotes the size of this gate, so the gate checks the quote.
    # The count includes this check, which is the fixed point to write down.
    m = re.search(r"runs \*\*(\d+) checks\*\*", guide)
    check("guide states this gate's size",
          int(m.group(1)) if m else None, checks + 1)

    if "--report" in sys.argv:
        i = sys.argv.index("--report")
        dest = sys.argv[i + 1] if len(sys.argv) > i + 1 \
            else str(REP / "phase4" / "verify_report.tsv")
        with open(dest, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["check", "reported_value", "source_value", "result"])
            for r in record:
                w.writerow([str(x) for x in r])
        print(f"{len(record)} checks written to {dest}")

    print(f"{checks} checks run")
    if failures:
        print(f"\n{len(failures)} MISMATCH(ES):", file=sys.stderr)
        for f in failures:
            print(f"  - {f}", file=sys.stderr)
        return 1
    print("all reported figures match their source summaries")
    return 0


if __name__ == "__main__":
    sys.exit(main())
