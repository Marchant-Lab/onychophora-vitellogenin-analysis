#!/usr/bin/env python3
# =============================================================================
# Helper:     omega_background.py (used by 31_omega_background.sh)
# Project:    onychophora-vitellogenin
# Purpose:    Per-gene dN/dS of test and reference branches (HyPhy RELAX JSON, "MG94xREV with separate rates for
#             branch sets"), share of codons with omega < 1 in the test branches (RELAX alternative), and the
#             percentile of the focal genes (Vg, Hc) in the BUSCO background.
# Usage:      omega_background.py <step29_dir> <per_gene.tsv> <summary.tsv>   |   --test
# Author:     Sergio Marchant        Date: 2026-11-29
# =============================================================================
import glob, json, re, sys

FOCAL = ["Vg", "Hc"]
MG = "MG94xREV with separate rates for branch sets"


def read(path):
    """-> (omega_test, omega_ref, share of test codons with omega < 1) or None"""
    try:
        j = json.load(open(path))
        rd = j["fits"][MG]["Rate Distributions"]
        wt = rd["non-synonymous/synonymous rate ratio for *Test*"][0][0]
        wr = rd["non-synonymous/synonymous rate ratio for *Reference*"][0][0]
        alt = j["fits"]["RELAX alternative"]["Rate Distributions"]["Test"].values()
        alt = list(alt)
        pur = sum(c["proportion"] for c in alt if c["omega"] < 1)
        main = max(alt, key=lambda c: c["proportion"])["omega"]      # omega of the largest class
        return wt, wr, pur, main
    except (OSError, ValueError, KeyError, IndexError):
        return None


def pct(x, xs):
    """percentile rank: share of background values <= x (in %)"""
    return 100 * sum(v <= x for v in xs) / len(xs)


def median(xs):
    s = sorted(xs); n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


def test():
    assert pct(2, [1, 2, 3, 4]) == 50 and median([3, 1, 2]) == 2 and median([1, 2, 3, 4]) == 2.5
    print("omega_background.py: tests OK")


if __name__ == "__main__":
    if sys.argv[1] == "--test":
        test(); sys.exit()
    d, out_genes, out_sum = sys.argv[1:4]
    bg = {}
    for f in glob.glob(f"{d}/background/*/relax.json"):
        r = read(f)
        if r:
            bg[f.split("/")[-2]] = r
    foc = {g: read(f"{d}/focal/{g}/relax.json") for g in FOCAL}
    m0 = {}
    for g in FOCAL:
        m = re.search(r"omega \(dN/dS\) =\s+([\d.]+)", open(f"{d}/focal/{g}/codeml_M0/out.txt").read())
        m0[g] = float(m.group(1))
    with open(out_genes, "w") as fh:
        fh.write("gene\tset\tomega_test\tomega_reference\tshare_test_codons_omega_lt1\n")
        for g, r in list(foc.items()) + sorted(bg.items()):
            fh.write(f"{g}\t{'focal' if g in foc else 'BUSCO'}\t{r[0]:.4f}\t{r[1]:.4f}\t{r[2]:.4f}\n")
    wt = [r[0] for r in bg.values()]; wr = [r[1] for r in bg.values()]; pu = [r[2] for r in bg.values()]
    with open(out_sum, "w") as fh:
        fh.write("item\tvalue\n")
        fh.write(f"BUSCO genes\t{len(bg)}\n")
        fh.write(f"BUSCO median omega test branches\t{median(wt):.3f}\n")
        fh.write(f"BUSCO median omega reference branches\t{median(wr):.3f}\n")
        fh.write(f"BUSCO genes with omega test < 1\t{sum(w < 1 for w in wt)}\n")
        fh.write(f"BUSCO median share of test codons with omega < 1\t{median(pu):.3f}\n")
        for g, r in foc.items():
            fh.write(f"{g} codeml M0 omega (all branches)\t{m0[g]:.3f}\n")
            fh.write(f"{g} omega test branches\t{r[0]:.3f}\n")
            fh.write(f"{g} omega reference branches\t{r[1]:.3f}\n")
            fh.write(f"{g} omega test percentile in BUSCO\t{pct(r[0], wt):.1f}\n")
            fh.write(f"{g} share of test codons with omega < 1\t{r[2]:.3f}\n")
            fh.write(f"{g} omega of the largest RELAX class, test branches\t{r[3]:.3f}\n")
