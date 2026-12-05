"""Does pN/pS depend on the alignment scheme?

`p1_05_msa_check.py` showed that variant *calls* are almost unchanged by
replacing the reference-anchored pairwise alignment with a codon-aware multiple
alignment. That is a different question from the one this script asks.

`p2_02_selection.py` compares each isolate codon against the population
consensus codon at the same reference position, and it is the protein alignment
that decides which isolate codon sits at which reference position. Move a gap
and a different pair of codons is compared, which can turn a synonymous
difference into a nonsynonymous one. pN/pS is a ratio of exactly those counts,
so the alignment is an input to the answer and not a preprocessing step.

Design. Every piece of arithmetic is imported from `p2_02_selection` rather
than reimplemented, so the two arms cannot differ through a transcription
mistake. Only the reference-position -> isolate-codon mapping is swapped:

  pairwise  the mapping `p2_02_selection.analyse_gene` builds, reproduced here
            as a control. It must reproduce the committed
            `selection_by_gene.tsv` exactly, and the script fails if it does
            not -- otherwise a difference in the MSA arm could not be
            attributed to the alignment.

  msa       the mapping induced by a FAMSA protein alignment of the reference
            and all isolates together, with codons expanded from it in the
            pal2nal construction, exactly as in `p1_05_msa_check.py`
            (UPGMA guide tree, single thread; that removes thread
            scheduling as a source of variation but not tie-breaking
            inside the aligner, and HSV-2 UL23 does vary between calls).

Output
    reports/phase2/selection_msa_check.json
"""

import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))

import p2_02_selection as sel  # noqa: E402  (path set above)

from pyfamsa import Aligner, Sequence  # noqa: E402

OUT = ROOT / "reports" / "phase2" / "selection_msa_check.json"
GENE_DIR = ROOT / "data" / "processed" / "genes"
REF_DIR = ROOT / "data" / "raw" / "reference"
COMMITTED = ROOT / "data" / "processed" / "selection_by_gene.tsv"


# --------------------------------------------------------------- the mappings

def map_pairwise(ref_aa, prots, nts, n_ref_codons, aligner):
    """Reference codon index -> isolate codon, by pairwise alignment.

    This is the body of p2_02_selection.analyse_gene's first pass.
    """
    mapped = {}
    for acc, aa in prots.items():
        nt = nts.get(acc)
        if not nt:
            continue
        codons = [nt[i:i + 3] for i in range(0, len(nt) - 2, 3)]
        if len(codons) < len(aa):
            continue
        aln = aligner.align(ref_aa, aa)[0]
        m = {}
        for (rs, re_), (qs, _) in zip(*aln.aligned):
            for off in range(re_ - rs):
                ri, qi = rs + off, qs + off
                if ri >= n_ref_codons or qi >= len(codons):
                    continue
                c = codons[qi]
                if sel.translate(c) is None:
                    continue
                m[ri] = c
        if m:
            mapped[acc] = m
    return mapped


def map_msa(ref_aa, prots, nts, n_ref_codons, _aligner):
    """Reference codon index -> isolate codon, by codon-aware MSA.

    All isolate proteins and the reference are aligned in one pass; the codon
    alignment is induced by expanding each aligned residue back to its own
    codon, so gaps fall on codon boundaries by construction. Reference
    positions are the alignment columns where the reference carries a residue.
    """
    usable, codon_of = [], {}
    for acc, aa in prots.items():
        nt = nts.get(acc)
        if not nt:
            continue
        codons = [nt[i:i + 3] for i in range(0, len(nt) - 2, 3)]
        if len(codons) < len(aa):
            continue
        usable.append((acc, aa))
        codon_of[acc] = codons
    if not usable:
        return {}

    seqs = [Sequence(b"__REF__", ref_aa.encode())]
    seqs += [Sequence(acc.encode(), aa.encode()) for acc, aa in usable]
    msa = Aligner(threads=1, guide_tree="upgma").align(seqs)
    rows = {s.id.decode(): s.sequence.decode() for s in msa}
    ref_row = rows.pop("__REF__")

    cols = [i for i, ch in enumerate(ref_row) if ch != "-"]
    assert len(cols) == len(ref_aa), "reference row lost residues in the MSA"

    mapped = {}
    for acc, aa in usable:
        row = rows[acc]
        codons = codon_of[acc]
        # Residue index of this isolate at each alignment column.
        qi = -1
        col_to_qi = {}
        for i, ch in enumerate(row):
            if ch != "-":
                qi += 1
                col_to_qi[i] = qi
        m = {}
        for ri, col in enumerate(cols):
            if ri >= n_ref_codons:
                continue
            q = col_to_qi.get(col)
            if q is None or q >= len(codons):
                continue
            c = codons[q]
            if sel.translate(c) is None:
                continue
            m[ri] = c
        if m:
            mapped[acc] = m
    return mapped


# ------------------------------------------------------- the shared machinery

def analyse(virus, gene, ref_nt, aligner, build_map):
    """p2_02_selection.analyse_gene with the mapping step injected."""
    faa = GENE_DIR / f"{virus}_{gene}.faa"
    fna = GENE_DIR / f"{virus}_{gene}.fna"
    if not (faa.exists() and fna.exists()):
        return None

    prots = dict(sel.read_fasta(faa))
    nts = dict(sel.read_fasta(fna))
    ref_aa = "".join((REF_DIR / f"{virus}_{gene}.faa")
                     .read_text(encoding="utf-8").splitlines()[1:])
    n_ref_codons = len(ref_nt) // 3

    mapped = build_map(ref_aa, prots, nts, n_ref_codons, aligner)

    codon_pool = defaultdict(Counter)
    for m in mapped.values():
        for ri, c in m.items():
            codon_pool[ri][c] += 1
    consensus = {ri: pool.most_common(1)[0][0]
                 for ri, pool in codon_pool.items()}
    per_codon_sites = {ri: sel.site_counts(c) for ri, c in consensus.items()}

    per_isolate, site_nonsyn = [], defaultdict(int)
    for acc, m in mapped.items():
        Sd = Nd = S = N = 0.0
        for ri, c2 in m.items():
            sc = per_codon_sites.get(ri)
            if sc is None:
                continue
            S += sc[0]
            N += sc[1]
            d = sel.pathway_diffs(consensus[ri], c2)
            if d is None:
                continue
            Sd += d[0]
            Nd += d[1]
            if d[1] > 0:
                site_nonsyn[ri + 1] += 1
        if S > 0 and N > 0:
            per_isolate.append({"accession": acc, "Sd": Sd, "Nd": Nd,
                                "S": S, "N": N})

    if not per_isolate:
        return None
    est = sel.pn_ps(per_isolate)
    boot = sel.bootstrap_ratio(per_isolate)
    ns = sorted(site_nonsyn.values(), reverse=True)
    top5 = (sum(ns[:5]) / sum(ns)) if ns and sum(ns) else 0.0
    return {
        "per_isolate": per_isolate,
        "n_isolates": len(per_isolate),
        "pN_pS": est.get("ratio"),
        "ci": [boot["lo"], boot["hi"]] if boot else None,
        "Sd": est["Sd"], "Nd": est["Nd"],
        "top5_site_share_of_nonsyn": top5,
        "reliable": bool(est["Sd"] >= sel.MIN_SYN_DIFFS and top5 < 0.6),
    }


def contrast(store, virus):
    """The Aim 2 contrast, bootstrapped exactly as p2_02_selection does."""
    a, b = store.get((virus, "UL23")), store.get((virus, "UL30"))
    if not (a and b and a["pN_pS"] and b["pN_pS"]):
        return None
    if not (a["reliable"] and b["reliable"]):
        return {"skipped": "one or both genes unreliable"}
    ra_, rb_ = a["per_isolate"], b["per_isolate"]
    rng = random.Random(sel.SEED)
    diffs = []
    for _ in range(sel.N_BOOTSTRAP):
        sa = [ra_[rng.randrange(len(ra_))] for _ in range(len(ra_))]
        sb = [rb_[rng.randrange(len(rb_))] for _ in range(len(rb_))]
        x, y = sel.pn_ps(sa), sel.pn_ps(sb)
        if x and y and x.get("ratio") and y.get("ratio"):
            diffs.append(x["ratio"] - y["ratio"])
    diffs.sort()
    return {
        "UL23_pN_pS": a["pN_pS"], "UL30_pN_pS": b["pN_pS"],
        "difference": a["pN_pS"] - b["pN_pS"],
        "ci_low": diffs[int(0.025 * len(diffs))] if diffs else None,
        "ci_high": diffs[int(0.975 * len(diffs)) - 1] if diffs else None,
        "fraction_of_resamples_UL23_higher":
            round(sum(1 for d in diffs if d > 0) / len(diffs), 4)
            if diffs else None,
    }


def committed():
    """The committed pN/pS per gene, for the control check."""
    import csv
    out = {}
    with open(COMMITTED, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[(r["virus"], r["gene"])] = r
    return out


def main():
    aligner = sel.make_aligner()
    refs = sel.reference_cds()
    ref_table = committed()

    arms = {}
    for label, build in (("pairwise", map_pairwise), ("msa", map_msa)):
        store = {}
        for (virus, gene), ref_nt in sorted(refs.items()):
            res = analyse(virus, gene, ref_nt, aligner, build)
            if res:
                store[(virus, gene)] = res
        arms[label] = store
        print("[%s] %d genes" % (label, len(store)))

    # ---- control: the pairwise arm must reproduce the committed numbers ----
    control = []
    for key, res in sorted(arms["pairwise"].items()):
        row = ref_table.get(key)
        if not row or not row["pN_pS"]:
            continue
        got, want = round(res["pN_pS"], 4), float(row["pN_pS"])
        control.append({"gene": "%s:%s" % key, "recomputed": got,
                        "committed": want, "match": abs(got - want) < 5e-4,
                        "n_isolates_recomputed": res["n_isolates"],
                        "n_isolates_committed": int(row["n_isolates"])})
    bad = [c for c in control if not c["match"]]
    for c in control:
        print("  control %-14s recomputed %.4f vs committed %.4f  %s"
              % (c["gene"], c["recomputed"], c["committed"],
                 "ok" if c["match"] else "MISMATCH"))
    if bad:
        raise AssertionError(
            "the pairwise control does not reproduce selection_by_gene.tsv for "
            "%s; a difference in the MSA arm could not be attributed to the "
            "alignment" % ", ".join(c["gene"] for c in bad))

    # ---- the comparison ----
    per_gene = {}
    print()
    print("%-14s %-28s %-28s %s" % ("gene", "pairwise pN/pS [CI]",
                                    "MSA pN/pS [CI]", "delta"))
    for key in sorted(set(arms["pairwise"]) | set(arms["msa"])):
        p, m = arms["pairwise"].get(key), arms["msa"].get(key)
        name = "%s:%s" % key
        rec = {
            "pairwise": None if not p else {
                "pN_pS": p["pN_pS"], "ci": p["ci"], "n_isolates": p["n_isolates"],
                "Sd": round(p["Sd"], 1), "reliable": p["reliable"],
                "top5_site_share_of_nonsyn": round(p["top5_site_share_of_nonsyn"], 3)},
            "msa": None if not m else {
                "pN_pS": m["pN_pS"], "ci": m["ci"], "n_isolates": m["n_isolates"],
                "Sd": round(m["Sd"], 1), "reliable": m["reliable"],
                "top5_site_share_of_nonsyn": round(m["top5_site_share_of_nonsyn"], 3)},
        }
        if p and m and p["pN_pS"] and m["pN_pS"]:
            rec["delta_pN_pS"] = m["pN_pS"] - p["pN_pS"]
            rec["reliable_agrees"] = p["reliable"] == m["reliable"]
            rec["msa_within_pairwise_ci"] = bool(
                p["ci"] and p["ci"][0] <= m["pN_pS"] <= p["ci"][1])
            print("%-14s %-28s %-28s %+.4f%s"
                  % (name,
                     "%.4f [%.4f, %.4f]" % (p["pN_pS"], p["ci"][0], p["ci"][1]),
                     "%.4f [%.4f, %.4f]" % (m["pN_pS"], m["ci"][0], m["ci"][1]),
                     rec["delta_pN_pS"],
                     "" if rec["msa_within_pairwise_ci"] else "  OUTSIDE CI"))
        per_gene[name] = rec

    contrasts = {}
    print()
    print("Aim 2 contrast, UL23 against UL30:")
    for virus in sel.REFSEQ:
        c = {lab: contrast(arms[lab], virus) for lab in ("pairwise", "msa")}
        contrasts[virus] = c
        for lab in ("pairwise", "msa"):
            v = c[lab]
            if not v:
                print("  %-5s %-9s not computed" % (virus, lab))
            elif "skipped" in v:
                print("  %-5s %-9s %s" % (virus, lab, v["skipped"]))
            else:
                print("  %-5s %-9s difference %+.4f [%+.4f, %+.4f]  support %.1f%%"
                      % (virus, lab, v["difference"], v["ci_low"], v["ci_high"],
                         100 * v["fraction_of_resamples_UL23_higher"]))

    deltas = [r["delta_pN_pS"] for r in per_gene.values()
              if r.get("delta_pN_pS") is not None]
    report = {
        "question": "Do the pN/pS estimates depend on the alignment scheme?",
        "aligner_msa": "FAMSA via pyfamsa, guide_tree=upgma, threads=1",
        "arithmetic": "imported from p2_02_selection.py; only the "
                      "reference-position to isolate-codon mapping differs",
        "control_pairwise_reproduces_committed": not bad,
        "control": control,
        "n_genes": len(per_gene),
        "max_abs_delta_pN_pS": max(abs(d) for d in deltas) if deltas else None,
        "genes_where_msa_outside_pairwise_ci": sorted(
            k for k, v in per_gene.items()
            if v.get("msa_within_pairwise_ci") is False),
        "genes_where_reliability_flag_changes": sorted(
            k for k, v in per_gene.items() if v.get("reliable_agrees") is False),
        "per_gene": per_gene,
        "aim2_contrast": contrasts,
        "n_bootstrap": sel.N_BOOTSTRAP,
        "seed": sel.SEED,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True),
                   encoding="utf-8")
    print()
    print("max |delta pN/pS| = %.4f over %d genes"
          % (report["max_abs_delta_pN_pS"], len(deltas)))
    print("MSA estimate outside the pairwise CI: %s"
          % (report["genes_where_msa_outside_pairwise_ci"] or "none"))
    print("reliability flag changes: %s"
          % (report["genes_where_reliability_flag_changes"] or "none"))
    print("wrote %s" % OUT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
