"""Check that the Python and R implementations give the same point estimates.

    python tests/compare.py DIR_PYTHON DIR_R

Compares every deterministic quantity: excess-test statistics of every lemma
and design, the summary and rolling counts, the markers and thresholds, and
the point bounds (with observed and expected rates) of every period and group
comparison.  Bootstrap intervals and the randomised validation tests use
different random number generators in R and Python and are not compared.
Exits with status 1 on any difference larger than 1e-8 (relative).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TOL = 1e-8


def read(d, name):
    return pd.read_csv(Path(d) / name, keep_default_na=False, na_values=["NA", ""])


def check(name, a, b, keys, cols):
    a = a.sort_values(keys).reset_index(drop=True)
    b = b.sort_values(keys).reset_index(drop=True)
    bad = 0
    if len(a) != len(b) or not (a[keys].astype(str).values == b[keys].astype(str).values).all():
        print(f"{name}: rows differ ({len(a)} in Python, {len(b)} in R)")
        m = a[keys].astype(str).merge(b[keys].astype(str), how="outer", indicator=True)
        print(m[m["_merge"] != "both"].head(10).to_string())
        return 1
    for c in cols:
        x, y = a[c].to_numpy(), b[c].to_numpy()
        if x.dtype == object or y.dtype == object:
            diff = (a[c].astype(str) != b[c].astype(str)).sum()
        else:
            x, y = x.astype(float), y.astype(float)
            both_nan = np.isnan(x) & np.isnan(y)
            err = np.abs(x - y) / np.maximum(1.0, np.abs(x))
            diff = int(((err > TOL) & ~both_nan).sum() + (np.isnan(x) != np.isnan(y)).sum())
        if diff:
            print(f"{name}: column {c}: {diff} differences")
            bad += 1
    print(f"{name}: {len(a)} rows, {'OK' if not bad else 'DIFFERENT'}")
    return bad


def main(dp, dr):
    bad = 0
    bad += check("excess_lemmas", read(dp, "excess_lemmas.csv.gz"), read(dr, "excess_lemmas.csv.gz"),
                 ["type", "lang", "design", "lemma"],
                 ["pos", "pbar_base", "q", "p", "delta", "ratio", "z", "pval", "qval", "phi",
                  "slope", "excess"])
    bad += check("excess_summary", read(dp, "excess_summary.csv"), read(dr, "excess_summary.csv"),
                 ["type", "lang", "design"], ["n_base", "n_post", "n_tested", "n_excess",
                                              "n_excess_style"])
    bad += check("excess_rolling", read(dp, "excess_rolling.csv"), read(dr, "excess_rolling.csv"),
                 ["type", "lang", "time"], ["n_docs", "n_tested", "n_excess"])
    bad += check("markers", read(dp, "markers.csv"), read(dr, "markers.csv"),
                 ["type", "lang", "train_half", "lemma"], ["weight", "threshold", "mode"])
    bad += check("prevalence", read(dp, "prevalence.csv"), read(dr, "prevalence.csv"),
                 ["type", "lang", "design", "kind", "label"], ["n", "observed", "expected", "bound"])
    if (Path(dp) / "compare.csv").exists():
        bad += check("compare", read(dp, "compare.csv"), read(dr, "compare.csv"),
                     ["type", "lang", "kind", "label"], ["bound"])
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main(*sys.argv[1:3])
