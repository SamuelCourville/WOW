"""
Compare two WOW regression outputs written by run_case.py.

Usage:
    python regression/compare.py regression/reference/demo50 /path/to/new_run [--rtol 1e-6]

Exit code 0 if every field agrees within tolerance, 1 otherwise.
"""
import argparse
import gzip
import json
import os
import pickle
import sys

import numpy as np


def load(d):
    s = dict(np.load(os.path.join(d, "scalars.npz")))
    with gzip.open(os.path.join(d, "dicts.pkl.gz"), "rb") as f:
        dicts = pickle.load(f)
    with open(os.path.join(d, "meta.json")) as f:
        meta = json.load(f)
    return s, dicts, meta


def rel_diff(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    both_nan = np.isnan(a) & np.isnan(b)
    denom = np.maximum(np.maximum(np.abs(a), np.abs(b)), 1e-300)
    d = np.abs(a - b) / denom
    d[both_nan] = 0.0
    d[np.isnan(d)] = np.inf  # one NaN, other not
    return d


def dict_grid_diff(ga, gb):
    """Max relative difference over a [t][cell]{key: value} structure."""
    worst, where = 0.0, None
    for j in range(min(len(ga), len(gb))):
        for i in range(min(len(ga[j]), len(gb[j]))):
            da, db = ga[j][i], gb[j][i]
            if not isinstance(da, dict):
                continue
            for key in set(da) | set(db):
                va, vb = da.get(key, 0.0), db.get(key, 0.0)
                try:
                    d = rel_diff([va], [vb])[0]
                except (TypeError, ValueError):
                    continue
                # ignore entries that are negligible in both runs
                if abs(va) < 1e-30 and abs(vb) < 1e-30:
                    continue
                if d > worst:
                    worst, where = d, (j, i, key, va, vb)
    return worst, where


def main():
    p = argparse.ArgumentParser()
    p.add_argument("ref")
    p.add_argument("new")
    p.add_argument("--rtol", type=float, default=1e-6)
    args = p.parse_args()

    sa, da, ma = load(args.ref)
    sb, db, mb = load(args.new)
    ok = True

    print(f"ref: {ma['status']}, {ma['steps_completed']} steps, {ma['wall_total_s']:.0f} s")
    print(f"new: {mb['status']}, {mb['steps_completed']} steps, {mb['wall_total_s']:.0f} s")
    if ma["steps_completed"] != mb["steps_completed"] or ma["status"] != mb["status"]:
        print("!! run length/status differ; comparing common rows only")
        ok = False

    n = min(len(sa["times"]), len(sb["times"]))
    print(f"\n{'field':14s} {'max rel diff':>13s}  location (step, cell)")
    for key in sorted(sa):
        if key not in sb:
            continue
        a, b = sa[key][:n], sb[key][:n]
        d = rel_diff(a, b)
        m = float(np.max(d)) if d.size else 0.0
        loc = np.unravel_index(int(np.argmax(d)), d.shape) if d.size else ()
        flag = "" if m <= args.rtol else "  <-- DIFF"
        ok &= m <= args.rtol
        print(f"{key:14s} {m:13.3e}  {tuple(int(x) for x in loc)}{flag}")

    for key in sorted(da):
        if key == "RockPhases":
            mism = sum(da[key][j][i] != db[key][j][i]
                       for j in range(n) for i in range(len(da[key][j])))
            flag = "" if mism == 0 else "  <-- DIFF"
            ok &= mism == 0
            print(f"{key:14s} {mism:13d}  cells with different phase lists{flag}")
            continue
        m, where = dict_grid_diff(da[key][:n], db[key][:n])
        flag = "" if m <= args.rtol else "  <-- DIFF"
        ok &= m <= args.rtol
        print(f"{key:14s} {m:13.3e}  {where if m > 0 else ''}{flag}")

    print("\nMATCH" if ok else "\nMISMATCH")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
