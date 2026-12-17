#!/usr/bin/env python3
# =============================================================================
# Helper:     label_tree.py
# Project:    onychophora-vitellogenin
# Purpose:    Prune a Newick tree to the taxa of an alignment, drop support values and mark foreground branches:
#             terminal branches of foreground taxa and internal branches whose descendant tips are all foreground
#. Writes the codeml form ("#1") or the HyPhy form ("{FG}").
# Usage:      label_tree.py <tree.nwk> <alignment.fasta> <foreground_taxa.txt> codeml|hyphy > labelled.nwk
#             label_tree.py --test
# Author:     Sergio Marchant        Date: 2026-11-07
# =============================================================================
import io
import sys
from Bio import Phylo


def labelled(tree, keep, fg, style):
    tree = Phylo.read(io.StringIO(tree), "newick") if isinstance(tree, str) else tree
    for tip in list(tree.get_terminals()):
        if tip.name not in keep:
            tree.prune(tip)
    tag = " #1" if style == "codeml" else "{FG}"

    def fmt(c):
        if c.is_terminal():
            s = c.name
            mark = c.name in fg
        else:
            s = "(" + ",".join(fmt(x) for x in c.clades) + ")"
            mark = all(t.name in fg for t in c.get_terminals())
        return s + (tag if mark and c is not tree.root else "")
    return fmt(tree.root) + ";"


def test():
    t = "((A:1,B:1)90/100:1,(C:1,(D:1,E:1)80/99:1):1);"
    assert labelled(t, {"A", "B", "C", "D"}, {"A", "B", "D"}, "codeml") == "((A #1,B #1) #1,(C,D #1));"
    assert labelled(t, {"A", "B", "C", "D", "E"}, {"D"}, "hyphy") == "((A,B),(C,(D{FG},E)));"
    print("label_tree.py: tests OK")


if __name__ == "__main__":
    if sys.argv[1] == "--test":
        test()
    else:
        nwk = open(sys.argv[1]).read().strip()
        keep = {l[1:].strip().split()[0] for l in open(sys.argv[2]) if l.startswith(">")}
        fg = {l.strip() for l in open(sys.argv[3]) if l.strip()}
        print(labelled(nwk, keep, fg, sys.argv[4]))
