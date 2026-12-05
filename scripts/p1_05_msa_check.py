"""Phase 1, step 5 -- does a codon-aware multiple alignment move the frequencies?

The frequency estimates in this work are derived from reference-anchored
PAIRWISE alignment (`p1_04_frequencies.py`): every isolate protein is aligned to
the reference protein on its own, and residues are read off at reference
coordinates. That is adequate for in-frame coding sequences at 70-80% identity,
but it is not what a reviewer means by an alignment, and the objection is fair:
pairwise alignment decides each indel in isolation, with no information from the
other 200-300 sequences that span the same region.

This script answers the objection empirically rather than by argument. It
rebuilds the same per-position counts from a genuine codon-aware multiple
sequence alignment and reports every variant whose count or coverage moves.

Method, which is the standard pal2nal / TranslatorX construction:

  1. translate each isolate CDS (the nucleotide records, not the cached
     proteins, so that the codon mapping is derived here and not assumed),
  2. align the reference protein together with every isolate protein in one
     pass using FAMSA (Deorowicz et al. 2016), a published progressive MSA,
  3. induce the codon alignment by expanding each aligned residue back to its
     own codon, so that gaps fall on codon boundaries by construction,
  4. take the alignment columns in which the REFERENCE carries a residue --
     these are the reference coordinates -- and read each isolate's residue
     there, applying the same skips as the pairwise path (gaps and ambiguous
     residues do not contribute to coverage).

Nothing downstream consumes this file. It exists so that the alignment choice
is a measured sensitivity analysis rather than a stated limitation.
"""

import csv
import json
import os
from collections import defaultdict

from Bio.Seq import Seq
from pyfamsa import Aligner, Sequence

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GENE_DIR = os.path.join(ROOT, "data", "processed", "genes")
REF_DIR = os.path.join(ROOT, "data", "raw", "reference")
PROC = os.path.join(ROOT, "data", "processed")
REP = os.path.join(ROOT, "reports", "phase4")

SKIP = set("XB Z*-")


def read_fasta(path):
    out, name, buf = [], None, []
    for line in open(path, encoding="utf-8"):
        if line.startswith(">"):
            if name:
                out.append((name, "".join(buf)))
            name, buf = line[1:].strip(), []
        elif line.strip():
            buf.append(line.strip())
    if name:
        out.append((name, "".join(buf)))
    return out


def codon_align(ref_aa, isolates):
    """Return {accession: aligned_protein} plus the aligned reference.

    `isolates` is [(accession, nucleotide_cds)]. Proteins are derived here by
    translation; the codon alignment is induced from the protein alignment so
    that every gap is a whole codon.
    """
    prots, codons = [], {}
    for acc, nt in isolates:
        nt = nt[:len(nt) - len(nt) % 3]
        aa = str(Seq(nt).translate())
        if aa.endswith("*"):
            aa, nt = aa[:-1], nt[:-3]
        prots.append((acc, aa))
        codons[acc] = [nt[i:i + 3] for i in range(0, len(nt), 3)]

    seqs = [Sequence(b"__REF__", ref_aa.encode())]
    seqs += [Sequence(acc.encode(), aa.encode()) for acc, aa in prots]
    msa = Aligner(threads=1, guide_tree="upgma").align(seqs)

    aligned = {s.id.decode(): s.sequence.decode() for s in msa}
    ref_row = aligned.pop("__REF__")

    # Induce the codon alignment, and check it: every ungapped residue must
    # have a codon, and the codon must translate back to that residue.
    bad = 0
    for acc, row in aligned.items():
        cods, i = codons[acc], 0
        for ch in row:
            if ch == "-":
                continue
            if i >= len(cods):
                bad += 1
                break
            if str(Seq(cods[i]).translate()) != ch and ch not in SKIP:
                bad += 1
            i += 1
    return ref_row, aligned, bad


def main():
    old = defaultdict(dict)
    for r in csv.DictReader(open(os.path.join(PROC, "allele_frequencies.tsv"),
                                 encoding="utf-8"), delimiter="\t"):
        if r["stratum"] != "naive_proxy":
            continue
        old[(r["virus"], r["gene"])][(int(r["position"]), r["ref_aa"],
                                      r["alt_aa"])] = (int(r["count"]),
                                                       int(r["coverage"]))

    report = {"aligner": "FAMSA via pyfamsa 0.7.0, guide_tree=upgma, threads=1", "schemes_compared":
              ["reference_anchored_pairwise", "codon_aware_msa"], "genes": {}}
    tot_old = tot_new = tot_shared = 0
    moved_all = []

    for fna in sorted(f for f in os.listdir(GENE_DIR) if f.endswith(".fna")):
        virus, gene = fna[:-4].split("_", 1)
        ref_path = os.path.join(REF_DIR, f"{virus}_{gene}.faa")
        if not os.path.exists(ref_path):
            continue
        ref_aa = read_fasta(ref_path)[0][1]
        isolates = read_fasta(os.path.join(GENE_DIR, fna))

        ref_row, aligned, bad = codon_align(ref_aa, isolates)

        # Alignment columns where the reference carries a residue ARE the
        # reference coordinates, in order.
        cols = [i for i, ch in enumerate(ref_row) if ch != "-"]
        assert len(cols) == len(ref_aa), (len(cols), len(ref_aa))

        counts = defaultdict(lambda: defaultdict(int))
        coverage = defaultdict(int)
        for acc, row in aligned.items():
            for pos, col in enumerate(cols, start=1):
                obs = row[col]
                if obs in SKIP:
                    continue
                coverage[pos] += 1
                counts[pos][obs] += 1

        new = {}
        for pos in counts:
            r = ref_aa[pos - 1]
            for obs, k in counts[pos].items():
                if obs != r:
                    new[(pos, r, obs)] = (k, coverage[pos])

        o = old[(virus, gene)]
        shared = set(o) & set(new)
        moved = [(k, o[k], new[k]) for k in sorted(shared) if o[k] != new[k]]
        g = {"n_isolates": len(isolates), "reference_length": len(ref_aa),
             "alignment_columns": len(ref_row),
             "codon_mapping_errors": bad,
             "variants_pairwise": len(o), "variants_msa": len(new),
             "variants_in_both": len(shared),
             "only_pairwise": sorted("%s%d%s" % (k[1], k[0], k[2])
                                     for k in set(o) - set(new)),
             "only_msa": [{"variant": "%s%d%s" % (k[1], k[0], k[2]),
                           "count": new[k][0], "coverage": new[k][1],
                           "frequency": round(new[k][0] / new[k][1], 6)}
                          for k in sorted(set(new) - set(o))],
             "shared_but_moved": [
                 {"variant": "%s%d%s" % (k[1], k[0], k[2]),
                  "pairwise": {"count": a[0], "coverage": a[1]},
                  "msa": {"count": b[0], "coverage": b[1]},
                  "freq_pairwise": round(a[0] / a[1], 6),
                  "freq_msa": round(b[0] / b[1], 6),
                  "delta_freq": round(b[0] / b[1] - a[0] / a[1], 6)}
                 for k, a, b in moved]}
        report["genes"]["%s:%s" % (virus, gene)] = g
        tot_old += len(o); tot_new += len(new); tot_shared += len(shared)
        moved_all += g["shared_but_moved"]
        print("%-12s n=%3d  pairwise %3d  msa %3d  shared %3d  moved %2d  "
              "codon-errors %d" % ("%s:%s" % (virus, gene), len(isolates),
                                   len(o), len(new), len(shared), len(moved),
                                   bad), flush=True)

    deltas = [abs(m["delta_freq"]) for m in moved_all]
    report["totals"] = {
        "variants_pairwise": tot_old, "variants_msa": tot_new,
        "variants_in_both": tot_shared,
        "shared_but_moved": len(moved_all),
        "max_abs_delta_frequency": round(max(deltas), 6) if deltas else 0.0}
    path = os.path.join(REP, "msa_sensitivity.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
    print("\ntotals: pairwise %d, msa %d, in both %d, moved %d, max |dfreq| %s"
          % (tot_old, tot_new, tot_shared, len(moved_all),
             report["totals"]["max_abs_delta_frequency"]), flush=True)
    print("wrote %s" % path, flush=True)


if __name__ == "__main__":
    main()
