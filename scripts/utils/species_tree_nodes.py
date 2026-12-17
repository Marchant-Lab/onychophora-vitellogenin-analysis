#!/usr/bin/env python3
# =============================================================================
# Helper:     species_tree_nodes.py (used by 24_busco_species_tree.sh)
# Project:    onychophora-vitellogenin
# Purpose:    Summary of the BUSCO species tree for the text: number of gene alignments in the matrix and, for every
#             internal node of the concordance tree (IQ-TREE --gcf/--scf labels "UFBoot/gCF/sCF"), its tips with
#             ultrafast bootstrap, gene and site concordance factors; each bipartition is reported as the clade that
#             lies within one family (rooting between Peripatidae and Peripatopsidae) without rerooting the tree.
# Usage:      species_tree_nodes.py <concord.cf.tree> <trim_dir> <peripatopsidae.txt> <out_summary.tsv> <out_nodes.tsv>
#             | --test
# Environment: conda "onychophora-phylo" (DendroPy)
# Author:     Sergio Marchant        Date: 2026-11-29
# =============================================================================
import glob, sys


def parse_label(lab):
    """'100/36.8/41.2' -> (100.0, 36.8, 41.2); missing parts -> None"""
    parts = (lab or "").split("/")
    vals = []
    for p in parts[:3]:
        try:
            vals.append(float(p))
        except ValueError:
            vals.append(None)
    return tuple(vals + [None] * (3 - len(vals)))


def test():
    assert parse_label("100/36.8/41.2") == (100.0, 36.8, 41.2)
    assert parse_label("") == (None, None, None) and parse_label("95/50") == (95.0, 50.0, None)
    print("species_tree_nodes.py: tests OK")


if __name__ == "__main__":
    if sys.argv[1] == "--test":
        test(); sys.exit()
    import dendropy
    tree_f, trim_dir, pp_f, out_sum, out_nodes = sys.argv[1:6]
    t = dendropy.Tree.get(path=tree_f, schema="newick", preserve_underscores=True)
    pp = set(open(pp_f).read().split())
    allt = {l.taxon.label for l in t.leaf_node_iter()}
    # no rerooting: node labels are branch supports and would move to other nodes. Each internal node defines a
    # bipartition; the clade reported is the side that lies within one family (between-family rooting)
    n_genes = len(glob.glob(f"{trim_dir}/*.trim"))
    with open(out_sum, "w") as fh:
        fh.write("item\tvalue\n")
        fh.write(f"gene alignments in the matrix\t{n_genes}\n")
        fh.write(f"taxa\t{len(t.leaf_nodes())}\n")
    with open(out_nodes, "w") as fh:
        fh.write("n_tips\tUFBoot\tgCF\tsCF\ttips\n")
        for nd in t.postorder_internal_node_iter():
            if nd.parent_node is None:
                continue
            uf, gcf, scf = parse_label(nd.label)
            below = {l.taxon.label for l in nd.leaf_iter()}
            other = allt - below
            tips = sorted(below if (below <= pp or not below & pp) else other)
            f = lambda x: "" if x is None else f"{x:g}"
            fh.write(f"{len(tips)}\t{f(uf)}\t{f(gcf)}\t{f(scf)}\t{','.join(tips)}\n")
