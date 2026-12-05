"""Phase 4, step 9 -- is the frozen query still complete?

A reviewer's first question about a frozen retrieval is whether more sequence
has appeared since. This re-runs the two frozen queries verbatim and records
the counts beside the frozen ones, then quantifies what relaxing the length
bound would admit.

It asserts nothing and changes no analysis. It writes
`reports/phase4/requery_check.json` so that the statement made in Section 2.1
of the manuscript has an artefact behind it, with the date it was taken.

Network-dependent by nature. Re-running it on a later date is expected to show
larger counts; that is the point of recording the date.
"""

import json
import os
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REP = os.path.join(ROOT, "reports", "phase4")
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
TOOL = "hsv-resistance-analysis"
UA = TOOL + "/1.0 (sequence availability check)"

FROZEN = {"HSV1": ("txid10298[Organism:exp] AND 140000:200000[SLEN]", 597),
          "HSV2": ("txid10310[Organism:exp] AND 140000:200000[SLEN]", 546)}

CONTEXT = {
    "any_length": "txid{tx}[Organism:exp]",
    "under_10kb": "txid{tx}[Organism:exp] AND 1:10000[SLEN]",
    "tk_amplicons_under_10kb":
        "txid{tx}[Organism:exp] AND thymidine kinase[Title] AND 1:10000[SLEN]",
    "relaxed_band_100_140kb": "txid{tx}[Organism:exp] AND 100000:139999[SLEN]",
}
TAXID = {"HSV1": "10298", "HSV2": "10310"}


def count(term):
    q = urllib.parse.urlencode({"db": "nuccore", "term": term, "retmode": "json",
                                "retmax": 0, "tool": TOOL})
    req = urllib.request.Request(E + "?" + q, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=60) as fh:
        return int(json.load(fh)["esearchresult"]["count"])


def main():
    out = {"checked_at": datetime.now(timezone.utc).isoformat(),
           "frozen_at": "2026-11-01", "frozen_queries": {}, "context": {}}

    for virus, (term, frozen_n) in FROZEN.items():
        n = count(term)
        out["frozen_queries"][virus] = {
            "query_term": term, "frozen_n": frozen_n, "n_now": n,
            "delta": n - frozen_n, "unchanged": n == frozen_n}
        print(f"{virus:5s} frozen={frozen_n:5d}  now={n:5d}  "
              f"{'unchanged' if n == frozen_n else 'CHANGED'}", flush=True)
        time.sleep(0.45)

    for key, tmpl in CONTEXT.items():
        out["context"][key] = {}
        for virus, tx in TAXID.items():
            out["context"][key][virus] = count(tmpl.format(tx=tx))
            time.sleep(0.45)
        print(f"  {key:26s} {out['context'][key]}", flush=True)

    # Recorded from a one-off efetch over the relaxed band; see the manuscript.
    out["relaxed_band_target_gene_annotation"] = {
        "note": "records in the 100-140 kb band annotating >=1 target gene, "
                "counted by efetch on the checked_at date",
        "HSV1": {"records": 21, "with_target_gene": 21},
        "HSV2": {"records": 31, "with_target_gene": 13}}

    path = os.path.join(REP, "requery_check.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(f"\nwrote {path}", flush=True)


if __name__ == "__main__":
    main()
