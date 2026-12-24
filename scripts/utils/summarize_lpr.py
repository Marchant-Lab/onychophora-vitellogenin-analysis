#!/usr/bin/env python3
# =============================================================================
# Helper:     summarize_lpr.py (used by step 46)
# Project:    onychophora-vitellogenin
# Purpose:    Table of the selection tests on the lipophorin-receptor paralogs: per gene and design, taxa, codons,
#             RELAX k and p, percentile of k in the BUSCO background of the design, BUSTED p on the test branches, MG94 dN/dS of test and
#             reference branches,
#             names of the aBSREL test branches with corrected p < 0.05, and whole-tree BUSTED p.
# Usage:      summarize_lpr.py <step46_dir> <step29_dir> <step42_dir> > table.tsv
# Author:     Sergio Marchant        Date: 2026-12-07
# =============================================================================
import glob
import json
import sys


def load(f):
    try:
        return json.load(open(f))
    except (OSError, ValueError):
        return None


def bgk(d):
    return [j["test results"]["relaxation or intensification parameter"] for j in map(load, glob.glob(f"{d}/background/*/relax.json")) if j]


def mg(r, group):
    """dN/dS of a branch set under the MG94 model with separate rates for branch sets (RELAX output)"""
    try:
        return r["fits"]["MG94xREV with separate rates for branch sets"]["Rate Distributions"][
            f"non-synonymous/synonymous rate ratio for *{group}*"][0][0]
    except (KeyError, TypeError, IndexError):
        return None


def f(x):
    return "NA" if x is None else f"{x:.3g}"


out, s29, s42 = sys.argv[1:4]
bg = {"main": bgk(s29), "reduced_yolk": bgk(s42)}
print("gene\tdesign\ttaxa\ttest_taxa\treference_taxa\tcodons\tRELAX_k\tRELAX_p\tk_pctl_BUSCO\tBUSTED_test_p\taBSREL_test_branches\tBUSTED_whole_tree_p\t"
      "dNdS_test\tdNdS_reference")
for G in sorted(glob.glob(f"{out}/LpR-*/")):
    gene = G.rstrip("/").split("/")[-1]
    taxa = [l[1:].strip() for l in open(f"{G}aln.aln.fasta") if l.startswith(">")]
    codons = len("".join(l.strip() for l in open(f"{G}aln.aln.fasta").read().split(">")[1].split("\n")[1:])) // 3
    ball = load(f"{G}busted_all.json")
    for design, src in (("main", s29), ("reduced_yolk", s42)):
        d = f"{G}{design}"
        fg = set(open(f"{src}/fg.txt").read().split()); ref = set(open(f"{src}/ref.txt").read().split())
        r, b, a = load(f"{d}/relax.json"), load(f"{d}/busted.json"), load(f"{d}/absrel.json")
        k = r["test results"]["relaxation or intensification parameter"] if r else None
        ks = bg[design]
        pct = 100 * sum(x < k for x in ks) / len(ks) if k is not None and ks else None
        nsel = (",".join(b_ for b_, v in a["branch attributes"]["0"].items()
                         if v.get("Corrected P-value") is not None and v["Corrected P-value"] < 0.05) or "none" if a else None)
        print(f"{gene}\t{design}\t{len(taxa)}\t{sum(t in fg for t in taxa)}\t{sum(t in ref for t in taxa)}\t{codons}\t{f(k)}\t"
              f"{f(r['test results']['p-value'] if r else None)}\t{f(pct)}\t{f(b['test results']['p-value'] if b else None)}\t"
              f"{nsel if nsel is not None else 'NA'}\t{f(ball['test results']['p-value'] if ball else None)}\t"
              f"{f(mg(r, 'Test'))}\t{f(mg(r, 'Reference'))}")
