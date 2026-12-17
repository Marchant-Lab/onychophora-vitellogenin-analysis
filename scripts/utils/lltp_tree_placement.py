#!/usr/bin/env python3
# =============================================================================
# Helper:     lltp_tree_placement.py (used by 09_lltp_tree.sh)
# Project:    onychophora-vitellogenin
# Purpose:    Root an LLTP tree on the MTP clade (default) or on a metadata group (2nd argument), and report, for every onychophoran sequence, the first
#             clade that also holds non-onychophoran sequences, with its SH-aLRT/UFBoot support and composition.
# Input:      <tree_dir>/{iqtree.treefile, names.tsv}, results/08_lltp_dataset/lltp_metadata.tsv, data/ref/lltp_refs/
# Output:     stdout report; <tree_dir>/iqtree.rooted_<root>.treefile
# Usage:      python3 scripts/utils/lltp_tree_placement.py <tree_dir> [root_group, default MTP]
# Environment: conda "onychophora-phylo" (DendroPy)
# =============================================================================
import csv, glob, re, sys
import dendropy

D = sys.argv[1]
ROOT = sys.argv[2] if len(sys.argv) > 2 else "MTP"
safe2id = dict(l.rstrip("\n").split("\t")[::-1] for l in open(f"{D}/names.tsv"))
meta = {r["id"]: r for r in csv.DictReader(open("results/08_lltp_dataset/lltp_metadata.tsv"), delimiter="\t")}
names = {}
for f in glob.glob("data/ref/lltp_refs/*.faa"):
    for l in open(f):
        m = re.match(r">\S+\|(\S+)\|\S+ (.*?) OS=", l)
        if m:
            names[m.group(1)] = m.group(2)


def info(safe):
    i = safe2id[safe]
    m, dom = meta[i], meta[i]["domains"]
    cat = ("MTP" if "MTP_lip_bd" in dom else "apoLp/apoB-like" if "DUF1081" in dom
           else "Vg-like(CTCK)" if "Vg_CTCK" in dom else "LLTP-other")
    return cat, m["group"], m["taxon"], names.get(i.split("|")[2], "")


t = dendropy.Tree.get(path=f"{D}/iqtree.treefile", schema="newick", preserve_underscores=True)
leaves = frozenset(l.taxon.label for l in t.leaf_node_iter())
# IQ-TREE support labels sit on nodes; key them by bipartition so rerooting cannot misplace them
support = {}
for n in t.postorder_node_iter():
    if n.is_internal() and n.label:
        s = frozenset(l.taxon.label for l in n.leaf_iter())
        support[s] = support[leaves - s] = n.label
in_root = (lambda x: info(x)[0] == "MTP") if ROOT == "MTP" else (lambda x: info(x)[1] == ROOT)
out = [x for x in leaves if in_root(x)]
other = next(x for x in leaves if not in_root(x))
t.reroot_at_node(t.find_node_with_taxon_label(other).parent_node, update_bipartitions=False)
m = t.mrca(taxon_labels=out)
t.reroot_at_edge(m.edge, update_bipartitions=False)
print(f"Rooted on {ROOT}: {len(out)} sequences, clade size {len(list(m.leaf_iter()))} (monophyletic if equal)")


def composition(n):
    c = {}
    for l in n.leaf_iter():
        k = "{}:{}".format(*info(l.taxon.label)[:2])
        c[k] = c.get(k, 0) + 1
    return ", ".join(f"{k}={v}" for k, v in sorted(c.items(), key=lambda x: -x[1]))


for l in t.leaf_node_iter():
    cat, group, _, _ = info(l.taxon.label)
    if group != "Onychophora":
        continue
    n = l.parent_node
    while n.parent_node and all(info(x.taxon.label)[1] == "Onychophora" for x in n.leaf_iter()):
        n = n.parent_node
    s = frozenset(x.taxon.label for x in n.leaf_iter())
    refs = sorted({f"{info(x)[2]} {info(x)[3][:40]}" for x in s if info(x)[1] != "Onychophora"})
    print(f"\n{safe2id[l.taxon.label]} [{cat}] {meta[safe2id[l.taxon.label]]['length']} aa")
    print(f"  first mixed clade: {len(s)} leaves, SH-aLRT/UFBoot {support.get(s, 'NA')}: {composition(n)}")
    print(f"  non-onychophoran: {'; '.join(refs)}")
t.write(path=f"{D}/iqtree.rooted_{ROOT}.treefile", schema="newick", suppress_rooting=True)
