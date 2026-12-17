#!/usr/bin/env python3
# =============================================================================
# Helper:     lltp_au_constraints.py (used by 11_lltp_au_test.sh)
# Project:    onychophora-vitellogenin
# Purpose:    Write IQ-TREE constraint trees for the AU test of the onychophoran Vg placement. Groups come from
#             the data: OnyVg = onychophoran leaves of the smallest clade holding the onychophoran Vg_CTCK sequences; Arth = smallest clade of the ML tree holding every
#             arthropod Vg_CTCK sequence; Tard / Nem = tardigrade / nematode leaves of the smallest clade holding
#             OnyVg and the C. elegans Vgs. Each constraint forces one group to be monophyletic (split vs the rest).
# Input:      <tree_dir>/{iqtree.rooted_<outgroup>.treefile, names.tsv}, results/08_lltp_dataset/lltp_metadata.tsv
# Output:     <out_dir>/{T2_ony_arth,T3_ony_tard_nem,T4_ony_arth_tard}.constraint, groups.tsv
# Usage:      python3 scripts/utils/lltp_au_constraints.py <tree_dir> <out_dir>
# Environment: conda "onychophora-phylo" (DendroPy)
# =============================================================================
import csv, glob, sys
import dendropy

tree_dir, out = sys.argv[1], sys.argv[2]
safe2id = dict(l.rstrip("\n").split("\t")[::-1] for l in open(f"{tree_dir}/names.tsv"))
meta = {r["id"]: r for r in csv.DictReader(open("results/08_lltp_dataset/lltp_metadata.tsv"), delimiter="\t")}
rooted = glob.glob(f"{tree_dir}/iqtree.rooted_*.treefile")   # Tree A: rooted_MTP; Tree B: rooted_Lophotrochozoa
assert len(rooted) == 1, rooted
t = dendropy.Tree.get(path=rooted[0], schema="newick", preserve_underscores=True,
                      rooting="force-rooted")
leaves = [l.taxon.label for l in t.leaf_node_iter()]
group = lambda x: meta[safe2id[x]]["group"]
vg = lambda x: "Vg_CTCK" in meta[safe2id[x]]["domains"]
clade = lambda xs: [l.taxon.label for l in t.mrca(taxon_labels=xs).leaf_iter()]

ony_ctck = [x for x in leaves if group(x) == "Onychophora" and vg(x)]
# OnyVg = every onychophoran leaf of the smallest clade holding the Vg_CTCK sequences: Vg orthologs truncated before the
# CTCK domain (e.g. Metaperipatus, phase 2) belong to the group; leaving them in "rest" would force them out
ony = [x for x in clade(ony_ctck) if group(x) == "Onychophora"]
arth = clade([x for x in leaves if group(x) in {"Chelicerata", "Hexapoda", "Crustacea", "Myriapoda"} and vg(x)])
nem_vg = [x for x in leaves if group(x) == "Nematoda" and vg(x)]
near = clade(ony + nem_vg)
tard = [x for x in near if group(x) == "Tardigrada"]
nem = [x for x in near if group(x) == "Nematoda"]
assert ony and not set(ony) & set(arth), "OnyVg must not fall inside the arthropod clade"

hyp = {"T2_ony_arth": ony + arth, "T3_ony_tard_nem": ony + tard + nem, "T4_ony_arth_tard": ony + arth + tard}
for name, members in hyp.items():
    rest = [x for x in leaves if x not in members]
    open(f"{out}/{name}.constraint", "w").write(f"(({','.join(members)}),{','.join(rest)});\n")
with open(f"{out}/groups.tsv", "w") as f:
    for name, xs in [("OnyVg", ony), ("Arth", arth), ("Tard", tard), ("Nem", nem)]:
        f.write(f"{name}\t{len(xs)}\t{','.join(safe2id[x] for x in xs)}\n")
        print(name, len(xs))
