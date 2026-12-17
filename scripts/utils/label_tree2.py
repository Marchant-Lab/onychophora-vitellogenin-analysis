#!/usr/bin/env python3
# =============================================================================
# Helper:     label_tree2.py
# Project:    onychophora-vitellogenin
# Purpose:    Two-group branch labels for RELAX with nuisance branches: prune a rooted Newick tree to the taxa
#             of an alignment, drop supports, and label a branch {FG} (test) or {REF} (reference) when all tips below it
#             belong to that group; every other branch (mixed groups, e.g. the deep branch between families, the root,
#             and taxa in neither group) stays unlabelled = nuisance. --codeml writes " #1" for FG only.
# Usage:      label_tree2.py <rooted.nwk> <alignment.fasta> <fg.txt> <ref.txt> [--codeml] > labelled.nwk | --test
# Author:     Sergio Marchant        Date: 2026-11-20
# =============================================================================
import io
import sys
from Bio import Phylo


def labelled(nwk, keep, fg, ref, codeml=False):
    tree = Phylo.read(io.StringIO(nwk), "newick")
    for tip in list(tree.get_terminals()):
        if tip.name not in keep:
            tree.prune(tip)

    def fmt(c):
        tips = {t.name for t in c.get_terminals()}
        s = c.name if c.is_terminal() else "(" + ",".join(fmt(x) for x in c.clades) + ")"
        if c is tree.root:
            return s
        if tips <= fg:
            return s + (" #1" if codeml else "{FG}")
        if tips <= ref and not codeml:
            return s + "{REF}"
        return s
    return fmt(tree.root) + ";"


def test():
    t = "(((A:1,B:1):1,C:1):1,((D:1,E:1):1,F:1):1);"
    out = labelled(t, set("ABCDEF"), {"A", "B"}, {"C", "D", "E"})
    assert out == "(((A{FG},B{FG}){FG},C{REF}),((D{REF},E{REF}){REF},F));", out
    assert labelled(t, set("ABCDEF"), {"A", "B"}, {"C"}, codeml=True) == "(((A #1,B #1) #1,C),((D,E),F));"
    print("label_tree2.py: tests OK")


if __name__ == "__main__":
    if sys.argv[1] == "--test":
        test()
    else:
        nwk = open(sys.argv[1]).read().strip()
        keep = {l[1:].strip().split()[0] for l in open(sys.argv[2]) if l.startswith(">")}
        rd = lambda p: {l.strip() for l in open(p) if l.strip()}
        print(labelled(nwk, keep, rd(sys.argv[3]), rd(sys.argv[4]), "--codeml" in sys.argv))
