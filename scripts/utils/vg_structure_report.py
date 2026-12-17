#!/usr/bin/env python3
# =============================================================================
# Helper:     vg_structure_report.py (used by 13_vg_structure.sh)
# Project:    onychophora-vitellogenin
# Purpose:    For each ColabFold top-ranked model: mean pLDDT overall and per Pfam domain (hmmsearch envelope), and
#             US-align TM-scores against the reference Vg structures.
# Input:      <out_dir>/targets.tsv (name, original id), <out_dir>/segments.tsv, <out_dir>/colabfold_segments/<name>_<seg>_*rank_001*.pdb,
#             results/08_lltp_dataset/work/all.domtbl, data/ref/structures/*.pdb
# Output:     stdout TSV
# Usage:      python3 scripts/utils/vg_structure_report.py results/13_vg_structure
# Environment: conda "onychophora-structure" (USalign)
# =============================================================================
import glob, re, subprocess, sys

out = sys.argv[1]
refs = sorted(glob.glob("data/ref/structures/*.pdb"))
domains = {}
for l in open("results/08_lltp_dataset/work/all.domtbl"):
    if not l.startswith("#"):
        f = l.split()
        domains.setdefault(f[0], []).append((f[3], int(f[19]), int(f[20])))    # name, env from, env to


def plddt(pdb):
    return {int(l[22:26]): float(l[60:66]) for l in open(pdb) if l.startswith("ATOM") and l[12:16].strip() == "CA"}


def tm(model, ref):
    o = subprocess.run(["USalign", model, ref, "-ter", "0"], capture_output=True, text=True, check=True).stdout
    s = re.findall(r"TM-score= ([0-9.]+)", o)
    return s[0], s[1]    # normalized by model, by reference


print("target\tsegment\tdomain\tfrom\tto\tmean_pLDDT\t" + "\t".join(f"TM_{r.split('/')[-1][:-4]}(model/ref)" for r in refs))
oid = dict(l.rstrip("\n").split("\t") for l in open(f"{out}/targets.tsv"))
for line in open(f"{out}/segments.tsv"):     # name, segment, from, to (coordinates in the full protein)
    name, seg, a0, b0 = line.rstrip("\n").split("\t")
    a0, b0 = int(a0), int(b0)
    pdb = sorted(glob.glob(f"{out}/colabfold_segments/{name}_{seg}_*rank_001*.pdb"))[0]
    p = {i + a0 - 1: v for i, v in plddt(pdb).items()}      # back to full-protein numbering
    tms = "\t".join("/".join(tm(pdb, r)) for r in refs)
    print(f"{name}\t{seg}\tall\t{a0}\t{b0}\t{sum(p.values()) / len(p):.1f}\t{tms}")
    seen = set()
    for d, a, b in sorted(domains.get(oid[name], []), key=lambda x: x[1]):
        if (d, a) in seen or b < a0 or a > b0:
            continue
        seen.add((d, a))
        v = [p[i] for i in range(a, b + 1) if i in p]
        if v:
            print(f"{name}\t{seg}\t{d}\t{a}\t{b}\t{sum(v) / len(v):.1f}\t")
