#!/usr/bin/env python3
# =============================================================================
# Helper:     tree_taxa_only.py (used by step 46)
# Project:    onychophora-vitellogenin
# Purpose:    Keep the sequences of the species present in a Newick tree, renaming them with a name map (as step 29).
# Usage:      tree_taxa_only.py <in.fasta> <names.tsv> <tree.nwk> <out.fasta>   |   --test
# Author:     Sergio Marchant        Date: 2026-12-07
# =============================================================================
import re
import sys


def keep(fasta_text, names, tree_text):
    in_tree = set(re.findall(r"[(,]([^(),:;]+):", tree_text))
    seqs, name = {}, None
    for line in fasta_text.splitlines():
        if line.startswith(">"):
            name = names.get(line[1:].strip(), line[1:].strip()); seqs[name] = ""
        elif name:
            seqs[name] += line.strip()
    return "".join(f">{k}\n{v}\n" for k, v in seqs.items() if k in in_tree)


def test():
    out = keep(">a\nAC\nGT\n>x\nTT\n>b1\nGG\n", {"b1": "b"}, "((a:1,b:1):1,c:1);")
    assert out == ">a\nACGT\n>b\nGG\n", out
    print("tree_taxa_only.py: tests OK")


if __name__ == "__main__":
    if sys.argv[1] == "--test":
        test(); sys.exit()
    fa, nm, tr, out = sys.argv[1:5]
    names = dict(l.rstrip("\n").split("\t") for l in open(nm))
    open(out, "w").write(keep(open(fa).read(), names, open(tr).read()))
