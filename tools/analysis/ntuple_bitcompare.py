#!/usr/bin/env python3
"""Column-by-column bit comparison of two simulation ntuples.

Bit-identity evidence for sim changes (E02 used the same check by hand): the
untouched generator/geometry path must reproduce every pre-existing ntuple
column exactly, not just statistically.  Under multithreading the row *order*
differs, so rows are sorted on a key first.

usage: uv run python tools/analysis/ntuple_bitcompare.py A.root B.root
           [--tree events] [--tree bars] [--key event] [--key event,layer,bar]
       prints one line per tree and exits non-zero on any difference.
"""
from __future__ import annotations

import sys

import numpy as np
import uproot

DEFAULT_TREES = ("events", "bars")


def compare(path_a, path_b, tree="events", key=("event",)):
    """Compare every column of ``tree`` after sorting rows on ``key``."""
    ta = uproot.open(path_a)[tree]
    tb = uproot.open(path_b)[tree]
    a = ta.arrays(library="np")
    b = tb.arrays(library="np")
    out = {"tree": tree, "rows_a": int(ta.num_entries),
           "rows_b": int(tb.num_entries), "missing": [], "identical": {},
           "different": []}
    if ta.num_entries != tb.num_entries:
        return out
    if ta.num_entries == 0:
        return out
    for name in a:
        if name not in b:
            out["missing"].append(name)
            continue
        order_a = np.lexsort([a[k] for k in reversed(key)])
        order_b = np.lexsort([b[k] for k in reversed(key)])
        same = np.array_equal(np.asarray(a[name])[order_a],
                             np.asarray(b[name])[order_b])
        out["identical"][name] = bool(same)
        if not same:
            out["different"].append(name)
    out["ok"] = (not out["missing"] and not out["different"]
                 and out["rows_a"] == out["rows_b"])
    return out


def main(argv):
    paths = [s for s in argv[1:] if not s.startswith("--")]
    trees = list(DEFAULT_TREES)
    keys = {"events": ("event",), "bars": ("event", "layer", "bar")}
    i = 1
    while i < len(argv):
        if argv[i] == "--tree":
            trees = [argv[i + 1]]
            i += 2
        elif argv[i] == "--key":
            keys[trees[0]] = tuple(argv[i + 1].split(","))
            i += 2
        else:
            i += 1
    if len(paths) != 2:
        print(__doc__)
        return 2
    ok = True
    for tree in trees:
        try:
            res = compare(paths[0], paths[1], tree, keys[tree])
        except KeyError:
            continue
        n = sum(res["identical"].values())
        print(f"{tree}: rows {res['rows_a']}/{res['rows_b']}, "
              f"{n}/{len(res['identical'])} compared columns bit-identical"
              + (f", DIFFERENT {res['different']}" if res["different"] else "")
              + (f", MISSING {res['missing']}" if res["missing"] else ""))
        ok = ok and res.get("ok", False)
    print("BIT-IDENTICAL" if ok else "NOT BIT-IDENTICAL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
