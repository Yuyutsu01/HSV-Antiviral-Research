"""Trace a claim in PAPER.md back to the rows and records behind it.

This is a reading tool for checking the paper by hand, not a pipeline stage,
so `run_all.py` does not call it and nothing depends on its output. It answers
the three questions that come up when verifying a number one at a time:

    where does this variant's every value come from?
        python scripts/trace.py --variant "HSV1 UL30 P920S"

    where does this number appear in the artefacts?
        python scripts/trace.py --number 0.916

    what is in this table, and what did the gate compare it against?
        python scripts/trace.py --table 12

`--variant` prints the released row, the modelled features and label, every
out-of-fold prediction, the tier provenance, the per-record phenotype
measurements with their DOIs, and the raw HerpesDRG rows those came from, so a
single substitution can be followed from the catalogue download to the figure.

`--number` searches every released and processed table and every committed
summary for a literal match, which is how to find out whether a figure quoted
in the text exists in any artefact at all.

`--table` needs `reports/phase4/reconcile_report.tsv`, written by
`p4_11_reconcile_paper.py --report`.
"""

import csv
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

RELEASE = os.path.join("data", "release")
PROC = os.path.join("data", "processed")
PAPER = os.path.join("reports", "phase4", "PAPER.md")
RECON = os.path.join("reports", "phase4", "reconcile_report.tsv")


def rows(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def say(text=""):
    """Print without dying on a console that cannot encode an en dash."""
    enc = sys.stdout.encoding or "ascii"
    print(str(text).encode(enc, "replace").decode(enc))


def banner(text):
    say()
    say("=" * 78)
    say(text)
    say("=" * 78)


def parse_variant(arg):
    """Accept HSV1:UL30:P920S, HSV1 UL30 P920S or HSV-1/UL30/P920S."""
    parts = [p for p in re.split(r"[:\s/,]+", arg.strip()) if p]
    if len(parts) != 3:
        raise SystemExit("give a virus, a gene and a change, e.g. "
                         '--variant "HSV1 UL30 P920S"')
    virus, gene, change = parts
    virus = virus.upper().replace("-", "")
    return virus, gene.upper(), change.upper()


def show_row(row, skip_empty=True):
    width = max(len(k) for k in row)
    for k, v in row.items():
        if skip_empty and (v is None or str(v).strip() == ""):
            continue
        say("  %-*s  %s" % (width, k, v))


# --------------------------------------------------------------- --variant

def trace_variant(arg):
    virus, gene, change = parse_variant(arg)
    key = (virus, gene, change)
    say("tracing %s %s %s" % key)

    def match(r):
        return (r.get("virus", "").upper(), r.get("gene", "").upper(),
                r.get("aa_change", "").upper()) == key

    banner("1. the released row  (data/release/master_variant_table.tsv)")
    hit = [r for r in rows(os.path.join(RELEASE, "master_variant_table.tsv"))
           if match(r)]
    if not hit:
        say("  not in the master table -- check the spelling of the change")
    for r in hit:
        show_row(r)

    banner("2. the reclassification row  "
           "(data/release/reclassification_table.tsv)")
    hit = [r for r in rows(os.path.join(RELEASE, "reclassification_table.tsv"))
           if match(r)]
    if not hit:
        say("  not catalogued, so not in this table")
    for r in hit:
        show_row(r)

    banner("3. the modelled features and label  "
           "(data/processed/model_dataset.tsv)")
    hit = [r for r in rows(os.path.join(PROC, "model_dataset.tsv"))
           if match(r)]
    if not hit:
        say("  no numeric phenotype on record, so not modelled")
    for r in hit:
        show_row(r, skip_empty=False)

    banner("4. the out-of-fold predictions  "
           "(data/processed/model_predictions_primary_tier_A.tsv)")
    pred = os.path.join(PROC, "model_predictions_primary_tier_A.tsv")
    hit = [r for r in rows(pred) if match(r)]
    if not hit:
        say("  not in the primary tier A set of 119")
    for r in hit:
        say("  observed log10 fold change: %s   resistant at 2x: %s"
            % (r["log10_fc"], r["resistant"]))
        say("  predictions, position-block scheme:")
        for k, v in sorted(r.items()):
            if k.startswith("position_blocks|"):
                say("    %-52s %s" % (k.split("|", 1)[1], v))

    banner("5. where the label's number came from  "
           "(data/release/tier_provenance_table.tsv)")
    hit = [r for r in rows(os.path.join(RELEASE, "tier_provenance_table.tsv"))
           if match(r)]
    if not hit:
        say("  no tier A label, so no provenance row")
    for r in hit:
        show_row(r, skip_empty=False)

    banner("6. the per-record measurements and their sources  "
           "(data/release/primary_reference_table.tsv)")
    hit = [r for r in rows(os.path.join(RELEASE,
                                        "primary_reference_table.tsv"))
           if match(r)]
    if not hit:
        say("  this table covers the variants named in Tables 7, 8 and 9 "
            "only")
    for r in hit:
        say("  %-14s %-10s %-9s %-22s %s"
            % (r["drug"], r["value"], r["value_kind"], r["strain_generation"],
               r["ref_doi"]))
        say("      %s" % r["ref_title"])

    banner("7. the raw catalogue rows  (data/raw/herpesdrg-db.tsv)")
    raw = rows(os.path.join("data", "raw", "herpesdrg-db.tsv"))
    hit = [r for r in raw
           if r["virus"].upper().replace("-", "") == virus
           and r["gene"].upper() == gene
           and r["aa_change"].upper() == change]
    if not hit:
        say("  no row in the frozen HerpesDRG download")
    drugcols = ["Aciclovir", "Penciclovir", "Ganciclovir", "Cidofovir",
                "Foscarnet", "Brivudine", "Amenamevir", "Pritelivir",
                "Brincidofovir", "Letermovir", "Maribavir", "Tomeglovir",
                "Cyclopropavir"]
    for r in hit:
        vals = ", ".join("%s %s" % (d, r[d]) for d in drugcols
                         if r.get(d, "").strip())
        say("  mutation_id %-6s status %-3s strain %-18s assay %s"
            % (r["mutation_id"], r["status"], r["strain_generation"],
               r["test_method"]))
        say("      %s" % (vals or "no drug value on this row"))
        say("      %s" % r["ref_doi"])
    say()
    say("Rows with status other than A are excluded everywhere in this "
        "project; phase0_audit.py applies that filter.")


# ---------------------------------------------------------------- --number

def trace_number(arg):
    needle = arg.strip()
    say("searching the artefacts for %r" % needle)
    say("exact = the value stands alone; longer = it is the leading part of a")
    say("value carried to more places, which is what a figure rounded for")
    say("prose looks like in the artefact it came from")
    say()
    say("  %-6s %-6s  %s" % ("exact", "longer", "file"))
    esc = re.escape(needle)
    exact_re = re.compile(r"(?<![\d.])" + esc + r"(?![\d])")
    longer_re = re.compile(r"(?<![\d.])" + esc + r"(?=\d)")
    found = 0
    for base in (RELEASE, PROC, os.path.join("reports")):
        for dirpath, _dirs, files in os.walk(base):
            if "figures" in dirpath and not dirpath.endswith("figures"):
                continue
            for fn in sorted(files):
                if not fn.endswith((".tsv", ".json")):
                    continue
                path = os.path.join(dirpath, fn)
                try:
                    with open(path, encoding="utf-8") as fh:
                        text = fh.read()
                except (OSError, UnicodeDecodeError):
                    continue
                n_exact = len(exact_re.findall(text))
                n_longer = len(longer_re.findall(text))
                if n_exact or n_longer:
                    found += 1
                    say("  %-6d %-6d  %s"
                        % (n_exact, n_longer, path.replace("\\", "/")))
    if not found:
        say("  no artefact contains that string.")
        say("  Try fewer decimal places: summaries round to 3 or 4 places,")
        say("  and a figure the paper rounds for prose will not match the")
        say("  stored value character for character.")


# ----------------------------------------------------------------- --table

def read_table(n):
    lines = open(PAPER, encoding="utf-8").read().split("\n")
    for i, line in enumerate(lines):
        if re.match(r"^Table %d:" % n, line):
            for rng in (range(i + 1, min(i + 8, len(lines))),
                        range(i - 1, max(i - 250, -1), -1)):
                for j in rng:
                    if lines[j].startswith("|"):
                        a = b = j
                        while a > 0 and lines[a - 1].startswith("|"):
                            a -= 1
                        while b + 1 < len(lines) and lines[b + 1].startswith("|"):
                            b += 1
                        return line, lines[a:b + 1]
    return None, None


def trace_table(arg):
    n = int(arg)
    caption, block = read_table(n)
    if not block:
        raise SystemExit("PAPER.md has no Table %d" % n)
    banner("%s" % caption)
    for line in block:
        say(line)

    banner("what the gate compared these cells against")
    if not os.path.exists(RECON):
        say("  %s is missing." % RECON.replace("\\", "/"))
        say("  Write it with:")
        say("    python scripts/p4_11_reconcile_paper.py --report %s"
            % RECON.replace("\\", "/"))
        return
    pat = re.compile(r"^T%d\b" % n)
    hits = [r for r in rows(RECON) if pat.match(r["check"])]
    if not hits:
        say("  No check in this gate is tagged T%d." % n)
        say("  This table's cells are not machine-compared against an")
        say("  artefact. Check it by hand against the source named in")
        say("  reports/phase4/VERIFICATION_GUIDE.md.")
        return
    say("  %-44s %-14s %-14s %s"
        % ("check", "paper", "source", "result"))
    for r in hits:
        say("  %-44s %-14s %-14s %s"
            % (r["check"][:44], r["paper_value"][:14],
               r["source_value"][:14], r["result"]))


# ------------------------------------------------------------------ --refs

def trace_refs(_arg=None):
    """Audit PAPER.md's numbered reference list.

    `p4_05_verify.py` audits the citations in MANUSCRIPT.md, which uses
    author-year keys. PAPER.md numbers its references instead, so that check
    does not reach it and this one does: every bracketed number in the body
    must have an entry, every entry must be cited, the numbering must run
    without a gap, and every DOI must be well formed.
    """
    text = open(PAPER, encoding="utf-8").read()
    body, marker, refs = text.partition("## References")
    if not marker:
        raise SystemExit("PAPER.md has no References heading")

    entries = {}
    for line in refs.split("\n"):
        m = re.match(r"^(\d+)\.\s+(\S.*)$", line.strip())
        if m:
            entries[int(m.group(1))] = m.group(2)

    # A bracketed group is a citation only if every part is an integer in the
    # range the list actually covers. That excludes the Wilson intervals the
    # text writes as `[0, 0]` and the bootstrap intervals written with
    # decimals, both of which an earlier form of this check read as citations.
    top = max([int(m.group(1)) for m in
               re.finditer(r"^(\d+)\.\s+\S", refs, re.M)] or [0])
    cited = set()
    for m in re.finditer(r"\[([\d,\s–-]+)\]", body):
        group = set()
        ok = True
        for part in m.group(1).split(","):
            part = part.strip()
            rng = re.match(r"^(\d+)\s*[–-]\s*(\d+)$", part)
            if part.isdigit():
                group.add(int(part))
            elif rng:
                group.update(range(int(rng.group(1)), int(rng.group(2)) + 1))
            else:
                ok = False
        if ok and group and all(1 <= n <= top for n in group):
            cited |= group

    banner("PAPER.md reference list")
    say("  entries in the list          %d" % len(entries))
    say("  distinct numbers cited       %d" % len(cited))
    nums = sorted(entries)
    gaps = [n for n in range(1, (max(nums) if nums else 0) + 1)
            if n not in entries]
    say("  numbering runs 1 to %-8s %s"
        % (max(nums) if nums else 0,
           "no gaps" if not gaps else "GAPS AT %s" % gaps))
    missing = sorted(n for n in cited if n not in entries)
    uncited = sorted(n for n in entries if n not in cited)
    say("  cited with no entry          %s" % (missing or "none"))
    say("  entry never cited            %s" % (uncited or "none"))

    # A DOI runs to whitespace, not to the first full stop: the suffix of
    # 10.1016/j.cmi.2025.04.046 is mostly full stops. The trailing sentence
    # period is stripped afterwards.
    dois = [d.rstrip(".") for d in re.findall(r"doi:(10\.\S+)", refs)]
    bad = [d for d in dois if not re.match(r"^10\.\d{4,9}/\S+$", d)]
    dupes = sorted({d for d in dois if dois.count(d) > 1})
    say("  entries carrying a DOI       %d of %d" % (len(dois), len(entries)))
    say("  malformed DOIs               %s" % (bad or "none"))
    say("  DOIs appearing twice         %s" % (dupes or "none"))
    say()
    say("A DOI being well formed is not a DOI being correct. To check that the")
    say("reference exists and says what the sentence citing it claims, resolve")
    say("it: https://doi.org/<the DOI>. Nothing in this repository can do that")
    say("for you, and eight of these are catalogue-sourced phenotype records")
    say("rather than papers read for this study -- Sections 2.3 and 3.2 say")
    say("which, and how far the check on each was taken.")
    return 0 if not (gaps or missing or uncited or bad) else 1


# ------------------------------------------------------------------- main

def main(argv):
    if len(argv) < 2 or argv[1] not in ("--variant", "--number", "--table",
                                        "--refs"):
        say(__doc__)
        return 2
    if argv[1] == "--refs":
        return trace_refs()
    if len(argv) < 3:
        say(__doc__)
        return 2
    {"--variant": trace_variant,
     "--number": trace_number,
     "--table": trace_table}[argv[1]](argv[2])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
