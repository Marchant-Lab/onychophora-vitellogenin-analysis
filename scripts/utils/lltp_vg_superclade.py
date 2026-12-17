#!/usr/bin/env python3
# =============================================================================
# Helper:     lltp_vg_superclade.py (used by 12_lltp_treeB.sh)
# Project:    onychophora-vitellogenin
# Purpose:    Print the original IDs of the Vg superclade of Tree A: the smallest clade of the MTP-rooted
#             tree holding every panarthropod and nematode sequence with a Vg_CTCK domain.
# Input:      <tree_dir>/{iqtree.rooted_MTP.treefile, names.tsv}, results/08_lltp_dataset/lltp_metadata.tsv
# Output:     stdout, one ID per line
# Usage:      python3 scripts/utils/lltp_vg_superclade.py results/10_lltp_tree_robustness/treeA_region/pmsf_c20
# Environment: conda "onychophora-phylo" (DendroPy)
# =============================================================================
import csv, sys
import dendropy

D = sys.argv[1]
safe2id = dict(l.rstrip("\n").split("\t")[::-1] for l in open(f"{D}/names.tsv"))
meta = {r["id"]: r for r in csv.DictReader(open("results/08_lltp_dataset/lltp_metadata.tsv"), delimiter="\t")}
t = dendropy.Tree.get(path=f"{D}/iqtree.rooted_MTP.treefile", schema="newick", preserve_underscores=True,
                      rooting="force-rooted")
groups = {"Onychophora", "Tardigrada", "Chelicerata", "Myriapoda", "Crustacea", "Hexapoda", "Nematoda"}
seed = [l.taxon.label for l in t.leaf_node_iter()
        if meta[safe2id[l.taxon.label]]["group"] in groups and "Vg_CTCK" in meta[safe2id[l.taxon.label]]["domains"]]
for l in t.mrca(taxon_labels=seed).leaf_iter():
    print(safe2id[l.taxon.label])
