#!/usr/bin/env python3
# =============================================================================
# Helper:     summarize_selection.py
# Project:    onychophora-vitellogenin
# Purpose:    Step 27 summary: per focal gene RELAX k and p, BUSTED (SRV+MH) p, aBSREL foreground
#             branches with corrected p < 0.05, codeml two-ratio vs M0 LRT (omega foreground/background) and
#             branch-site A vs null LRT (p halved, 50:50 mixture); Benjamini-Hochberg q across focal genes; percentile
#             of each focal RELAX k within the BUSCO background distribution.
# Usage:      summarize_selection.py <step27_dir> > table.tsv   |   --test
# Author:     Sergio Marchant        Date: 2026-11-17
# =============================================================================
import glob
import json
import math
import os
import re
import sys


def chi2_sf1(x):            # survival function of chi-square with 1 df
    return math.erfc(math.sqrt(max(x, 0) / 2))


def bh(ps):
    idx = sorted(range(len(ps)), key=lambda i: ps[i])
    q, prev = [0] * len(ps), 1.0
    for rank, i in reversed(list(enumerate(idx, 1))):
        prev = min(prev, ps[i] * len(ps) / rank); q[i] = prev
    return q


def lnl(path):
    m = re.search(r"lnL\(ntime:\s*\d+\s+np:\s*\d+\):\s+(-?[\d.]+)", open(path).read()) if os.path.exists(path) else None
    return float(m.group(1)) if m else None


def omegas(path):
    m = re.search(r"w \(dN/dS\) for branches:\s+([\d.\s]+)", open(path).read()) if os.path.exists(path) else None
    return [float(x) for x in m.group(1).split()] if m else []


def load(path):
    """parsed HyPhy JSON, or None if missing/empty/corrupt (a failed run)"""
    try:
        return json.load(open(path))
    except (OSError, ValueError):
        return None


def relax(path):
    j = load(path)
    if j is None:
        return None, None
    t = j["test results"]
    return t.get("relaxation or intensification parameter"), t.get("p-value")


def test():
    assert abs(chi2_sf1(3.841) - 0.05) < 1e-3
    assert [round(x, 3) for x in bh([0.01, 0.04, 0.03])] == [0.03, 0.04, 0.04]
    print("summarize_selection.py: tests OK")


def main(d):
    bg = [k for k, _ in (relax(f) for f in glob.glob(f"{d}/background/*/relax.json")) if k is not None]
    rows = []
    for g in sorted(os.listdir(f"{d}/focal")):
        gd = f"{d}/focal/{g}"
        k, pk = relax(f"{gd}/relax.json")
        jb, ja = load(f"{gd}/busted.json"), load(f"{gd}/absrel.json")
        pb = jb["test results"]["p-value"] if jb else None
        nabs = None
        if ja:
            br = ja["branch attributes"]["0"]
            nabs = sum(1 for v in br.values() if v.get("Corrected P-value") is not None and v["Corrected P-value"] < 0.05)
        m0, tr, a, a0 = (lnl(f"{gd}/codeml_{m}/out.txt") for m in ("M0", "tworatio", "bsA", "bsA0"))
        p2 = chi2_sf1(2 * (tr - m0)) if None not in (m0, tr) else None
        pbs = chi2_sf1(2 * (a - a0)) / 2 if None not in (a, a0) else None
        w = omegas(f"{gd}/codeml_tworatio/out.txt")
        pct = 100 * sum(1 for x in bg if x <= k) / len(bg) if bg and k is not None else None
        rows.append([g, k, pk, pct, pb, nabs, w[0] if len(w) > 1 else None, w[1] if len(w) > 1 else None, p2, pbs])
    qr = bh([r[2] if r[2] is not None else 1 for r in rows])
    qb = bh([r[4] if r[4] is not None else 1 for r in rows])
    f = lambda x: "NA" if x is None else (f"{x:.3g}" if isinstance(x, float) else str(x))
    print("gene\tRELAX_k\tRELAX_p\tRELAX_q\tk_percentile_in_BUSCO_background\tBUSTED_p\tBUSTED_q\taBSREL_FG_branches_p<0.05\t"
          "omega_background\tomega_foreground\ttworatio_vs_M0_p\tbranchsite_A_p")
    for r, a, b in zip(rows, qr, qb):
        print("\t".join(map(f, [r[0], r[1], r[2], a, r[3], r[4], b, r[5], r[6], r[7], r[8], r[9]])))
    if bg:
        s = sorted(bg)
        print(f"# BUSCO background: {len(s)} genes; RELAX k median {s[len(s)//2]:.3g}, 2.5-97.5% "
              f"{s[int(.025*(len(s)-1))]:.3g}-{s[int(.975*(len(s)-1))]:.3g}")


if __name__ == "__main__":
    test() if sys.argv[1] == "--test" else main(sys.argv[1])
