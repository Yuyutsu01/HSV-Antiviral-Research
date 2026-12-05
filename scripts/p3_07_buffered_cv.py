"""Does the structural result survive a buffered position-block split?

A reviewer pointed out that the write-up claimed too much for the position-block
scheme. Grouping by `floor(pos/50)` assigns whole 50-residue blocks to folds,
which keeps residues *inside* a block together, but it does not keep a test
residue 50 positions away from every training residue: two residues either side
of a block boundary land in different blocks and can therefore land in different
folds. In this dataset the minimum separation across a boundary is three
residues (HSV-1 UL30 697 and 700), and 139 of the 356 same-gene pairs within 50
residues of each other sit in different blocks. The claim was false and has been
corrected; this stage measures what it was trying to assert.

The test adds an explicit buffer. After the outer split, every training row
within `BUFFER` residues of any test row in the same virus and gene is dropped,
so the guarantee the text claimed now holds by construction. A buffer only ever
removes training rows, so some loss is expected and the question is its size.

Every piece of arithmetic is imported from `p3_04_baselines`, so the buffered
and unbuffered arms differ only in which training rows survive. The unbuffered
arm is run first as a control and must reproduce the committed average
precisions; if it does not, a difference in the buffered arm could not be
attributed to the buffer.

Outputs
    reports/phase3/buffered_cv.json
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p3_04_baselines as bl                                    # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "reports" / "phase3" / "buffered_cv.json"
COMMITTED = ROOT / "reports" / "phase4" / "metrics_summary.json"

BUFFER = 50
# The feature sets the paper's headline comparison rests on.
REPORTED = [
    ("baseline:structure_only", "forest"),
    ("baseline:structure_only", "ridge"),
    ("baseline:frequency_only", "ridge"),
    ("baseline:conservation_only", "ridge"),
    ("baseline:esm_only", "ridge"),
    ("staged:stage5_plus_esm", "ridge"),
]


def feature_set(name):
    kind, key = name.split(":", 1)
    return bl.FEATURE_SETS[key] if kind == "baseline" else bl.STAGES[key]


def buffered_predict(X, y, rows, groups, estimator, grid, buffer):
    """Out-of-fold predictions with a residue buffer around every test fold.

    The outer split, the inner hyperparameter loop and its scoring are the
    same as `p3_04_baselines.nested_predict`, deliberately line for line: the
    buffer must be the only thing that differs. With `buffer=0` this is that
    function, which is why the control reproduces the committed numbers.
    """
    outer = GroupKFold(n_splits=min(5, len(set(groups))))
    pos = np.array([int(r["position"]) for r in rows])
    gene = np.array([r["virus"] + ":" + r["gene"] for r in rows])
    pred = np.full(len(y), np.nan)
    dropped = []
    for tr, te in outer.split(X, y, groups):
        if buffer:
            keep = [i for i in tr
                    if not (len(te[gene[te] == gene[i]])
                            and np.min(np.abs(pos[te[gene[te] == gene[i]]]
                                              - pos[i])) <= buffer)]
            dropped.append(len(tr) - len(keep))
            tr = np.array(keep, dtype=int)
        else:
            dropped.append(0)
        if len(tr) < 10 or len(set(y[tr])) < 2:
            continue
        g_tr = groups[tr]
        n_inner = min(3, len(set(g_tr)))
        best, best_score = None, -np.inf
        if n_inner < 2:
            best = {k: v[0] for k, v in grid.items()}
        else:
            inner = GroupKFold(n_splits=n_inner)
            keys = list(grid)
            import itertools
            for combo in itertools.product(*(grid[k] for k in keys)):
                params = dict(zip(keys, combo))
                scores = []
                for itr, ite in inner.split(X[tr], y[tr], g_tr):
                    est = estimator.set_params(**params)
                    est.fit(X[tr][itr], y[tr][itr])
                    p = est.predict(X[tr][ite])
                    if np.std(p) < 1e-12 or len(set(y[tr][ite])) < 2:
                        scores.append(0.0)
                    else:
                        rho = spearmanr(y[tr][ite], p).statistic
                        scores.append(0.0 if np.isnan(rho) else rho)
                s = float(np.mean(scores))
                if s > best_score:
                    best, best_score = params, s
        estimator.set_params(**best)
        estimator.fit(X[tr], y[tr])
        pred[te] = estimator.predict(X[te])
    return pred, dropped


def main():
    rng = np.random.default_rng(bl.SEED)
    rows = bl.load_dataset(("A",))
    y = np.array([float(r["log10_fc"]) for r in rows])
    binary = np.array([int(r["resistant"]) for r in rows])
    groups = bl.groups_for(rows, "position_blocks")
    models = bl.make_models()

    committed = json.loads(COMMITTED.read_text(encoding="utf-8"))
    cm = (committed["label_sets"]["primary_tier_A"]["schemes"]
          ["position_blocks"]["models"])

    print("n=%d  positives=%d  blocks=%d  buffer=%d residues\n"
          % (len(rows), binary.sum(), len(set(groups)), BUFFER))

    report = {"question": "does the structural advantage survive a buffered "
                          "position-block split?",
              "buffer_residues": BUFFER,
              "n": len(rows), "n_positive": int(binary.sum()),
              "n_blocks": len(set(groups)),
              "seed": bl.SEED, "models": {}}

    ok = True
    for name, mname in REPORTED:
        est, grid = models[mname]
        feats = feature_set(name)
        X = bl.matrix(rows, feats)

        p0, _ = buffered_predict(X, y, rows, groups, est, grid, 0)
        e0 = bl.evaluate(y, p0, binary, np.random.default_rng(bl.SEED))
        want = cm["%s|%s" % (name, mname)]["average_precision"]
        got = e0.get("ap")
        agree = got is not None and abs(got - want) < 0.0051
        ok = ok and agree
        print("control %-28s %-7s AP %.4f vs committed %.4f  %s"
              % (name, mname, got or float('nan'), want,
                 "ok" if agree else "DIFFERS"))

        pb, dropped = buffered_predict(X, y, rows, groups, est, grid, BUFFER)
        eb = bl.evaluate(y, pb, binary, np.random.default_rng(bl.SEED))
        report["models"]["%s|%s" % (name, mname)] = {
            "unbuffered_ap": got, "committed_ap": want,
            "control_agrees": bool(agree),
            "buffered_ap": eb.get("ap"),
            "buffered_n_scored": eb.get("n"),
            "delta_ap": (None if eb.get("ap") is None or got is None
                         else round(eb["ap"] - got, 4)),
            "training_rows_dropped_per_fold": dropped,
            "buffered_spearman": eb.get("spearman"),
        }

    if not ok:
        raise SystemExit(
            "the unbuffered control does not reproduce the committed average "
            "precisions; a difference under the buffer could not be attributed "
            "to the buffer")

    prev = float(binary.sum()) / len(binary)
    print("\n%-36s %-10s %-10s %s" % ("model", "unbuffered", "buffered", "delta"))
    for k, v in report["models"].items():
        print("%-36s %-10s %-10s %+0.4f"
              % (k, "%.4f" % v["unbuffered_ap"],
                 "%.4f" % v["buffered_ap"], v["delta_ap"]))
    print("\nprevalence floor %.4f" % prev)
    report["prevalence"] = round(prev, 4)
    report["median_training_rows_dropped_per_fold"] = int(np.median(
        [d for v in report["models"].values()
         for d in v["training_rows_dropped_per_fold"]]))

    OUT.write_text(json.dumps(report, indent=2, sort_keys=True),
                   encoding="utf-8")
    print("wrote %s" % OUT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
