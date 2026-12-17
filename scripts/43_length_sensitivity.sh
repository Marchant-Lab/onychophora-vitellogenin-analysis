#!/usr/bin/env bash
# =============================================================================
# Step:       43_length_sensitivity.sh
# Project:    onychophora-vitellogenin
# Purpose:    Does gene length bias the comparison of Vg with the BUSCO background?. Longer alignments give more
#             power and less noisy estimates of RELAX k, and most BUSCO genes are shorter than Vg. From the existing
#             RELAX fits (no new runs), for both designs (steps 29 and 42): alignment length in codons of Vg, Hc and
#             every background gene; Spearman correlation of length with |log10 k| (estimate noise) and with p; share of
#             background genes with p < 0.05 by length tercile; and the percentile of the Vg and Hc k among background
#             genes of similar length (0.5-2 times the focal length) next to the percentile among all genes.
# Input:      results/{29_selection_crossfamily,42_selection_reduced_yolk}/{focal,background}/*/{aln.aln.fasta,relax.json}
# Output:     reports/43_length_sensitivity.tsv
# Environment: system python3 (standard library)
# Usage:      bash scripts/43_length_sensitivity.sh
# Depends on: 29, 42
# Author:     Sergio Marchant        Date: 2026-12-01
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
STEP=43_length_sensitivity
mkdir -p logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
python3 - > reports/${STEP}.tsv <<'PY'
import glob, json, math, os


def codons(aln):
    """alignment length in codons (first sequence)"""
    seq, first = "", True
    for l in open(aln):
        if l.startswith(">"):
            if not first:
                break
            first = False
        else:
            seq += l.strip()
    return len(seq) // 3


def relax(f):
    try:
        t = json.load(open(f))["test results"]
        return t["relaxation or intensification parameter"], t["p-value"]
    except (OSError, ValueError, KeyError):
        return None


def ranks(x):
    o = sorted(range(len(x)), key=lambda i: x[i]); r = [0.0] * len(x); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and x[o[j + 1]] == x[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def spearman(x, y):
    rx, ry = ranks(x), ranks(y); n = len(x); mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    return num / math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))


assert abs(spearman([1, 2, 3, 4], [10, 20, 30, 40]) - 1) < 1e-9 and abs(spearman([1, 2, 3], [3, 2, 1]) + 1) < 1e-9


def pct(v, xs):
    return 100 * sum(x < v for x in xs) / len(xs)


print("design\tgene\tcodons\tRELAX_k\tbackground_genes\tbackground_median_codons\tk_pctl_all\tsimilar_length_genes"
      "\tk_pctl_similar_length\trho_length_abslogk\trho_length_p\tsig_p05_short_tercile\tsig_p05_mid_tercile\tsig_p05_long_tercile")
for design, d in (("main", "results/29_selection_crossfamily"), ("reduced_yolk", "results/42_selection_reduced_yolk")):
    bg = []
    for f in glob.glob(f"{d}/background/*/relax.json"):
        r = relax(f)
        if r and r[0] > 0:
            bg.append((codons(os.path.join(os.path.dirname(f), "aln.aln.fasta")), r[0], r[1]))
    L = [b[0] for b in bg]; K = [b[1] for b in bg]; P = [b[2] for b in bg]
    rho_k = spearman(L, [abs(math.log10(k)) for k in K]); rho_p = spearman(L, P)
    s = sorted(bg); n = len(s); terc = [s[:n // 3], s[n // 3:2 * n // 3], s[2 * n // 3:]]
    sig = [f"{100 * sum(b[2] < 0.05 for b in t) / len(t):.1f}%" for t in terc]
    for g in ("Vg", "Hc"):
        r = relax(f"{d}/focal/{g}/relax.json")
        if not r:
            continue
        c = codons(f"{d}/focal/{g}/aln.aln.fasta")
        sim = [b[1] for b in bg if 0.5 * c <= b[0] <= 2 * c]
        print(f"{design}\t{g}\t{c}\t{r[0]:.3g}\t{n}\t{sorted(L)[n // 2]}\t{pct(r[0], K):.1f}\t{len(sim)}\t"
              f"{pct(r[0], sim):.1f}\t{rho_k:.3f}\t{rho_p:.3f}\t" + "\t".join(sig))
PY
column -t -s$'\t' reports/${STEP}.tsv
echo "[$(date '+%F %T')] End $STEP"
