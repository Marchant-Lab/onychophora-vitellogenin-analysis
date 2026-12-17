#!/usr/bin/env python3
# =============================================================================
# Helper:     sex_marker_report.py (used by 14_sex_markers.sh)
# Project:    onychophora-vitellogenin
# Purpose:    Compare A2 vs A3 gene TPM for sex / reproductive-state markers, annotated by the TransDecoder Swiss-Prot
#             top hit: sperm/flagellar, oocyte/yolk, developmental regulators (embryos in utero), and annotated genes
#             present in only one animal. Keyword panels, descriptive only (n = 1 per animal).
# Input:      results/05_assembly_qc/salmon.gene.TPM.not_cross_norm, data/ref/uniprot_sprot.fasta,
#             results/06_transdecoder/Trinity.fasta.transdecoder_dir/blastp.outfmt6
# Output:     stdout report
# Usage:      python3 scripts/utils/sex_marker_report.py
# =============================================================================
import re, math, collections
tpm = {}
for i, l in enumerate(open("results/05_assembly_qc/salmon.gene.TPM.not_cross_norm")):
    if i == 0: continue
    g, a2, a3 = l.split()[:3]; tpm[g] = (float(a2), float(a3))
names = {}
for l in open("data/ref/uniprot_sprot.fasta"):
    if l[0] == ">":
        m = re.match(r">sp\|(\S+)\|(\S+) (.*?) OS=", l); names[m.group(1)] = (m.group(2), m.group(3))
best = {}
for l in open("results/06_transdecoder/Trinity.fasta.transdecoder_dir/blastp.outfmt6"):
    f = l.split("\t"); g = re.sub(r"_i\d+\.p\d+$", "", f[0]); acc = f[1].split("|")[1]
    if g not in best or float(f[11]) > best[g][1]: best[g] = (acc, float(f[11]), float(f[2]))
male = re.compile(r"tektin|testis|sperm|outer dense fiber|protamine|boule|axonemal dynein|radial spoke|flagell|acrosin|TSSK|cilia- and flagella", re.I)
female = re.compile(r"vitellogenin|zona pellucida|oocyte|chorion|yolk|ovar|nanos|oskar", re.I)
rows = []
for g, (acc, bs, pid) in best.items():
    if g not in tpm: continue
    a2, a3 = tpm[g]; nm = names.get(acc, ("", ""))[1]
    rows.append((g, a2, a3, math.log2((a2 + 1) / (a3 + 1)), acc, nm, pid))
for lab, rx in [("MALE-like", male), ("FEMALE-like", female)]:
    sel = [r for r in rows if rx.search(r[5]) and max(r[1], r[2]) >= 5]
    s2 = sum(r[1] for r in sel); s3 = sum(r[2] for r in sel)
    up2 = sum(1 for r in sel if r[3] > 1); up3 = sum(1 for r in sel if r[3] < -1)
    print(f"== {lab}: {len(sel)} genes (max TPM>=5); summed TPM A2={s2:.0f} A3={s3:.0f}; >2x in A2: {up2}, >2x in A3: {up3}")
    for r in sorted(sel, key=lambda r: -max(r[1], r[2]))[:15]:
        print(f"   {r[0]:22s} A2={r[1]:9.1f} A3={r[2]:9.1f} log2FC={r[3]:6.2f}  {r[5][:60]} ({r[6]:.0f}%)")
print("\n== strongest A2-only and A3-only annotated genes (TPM>=20 in one, <1 in the other)")
for lab, cond in [("A2-only", lambda r: r[1] >= 20 and r[2] < 1), ("A3-only", lambda r: r[2] >= 20 and r[1] < 1)]:
    sel = sorted([r for r in rows if cond(r)], key=lambda r: -max(r[1], r[2]))
    print(f" {lab}: {len(sel)} genes")
    for r in sel[:20]: print(f"   {r[0]:22s} A2={r[1]:9.1f} A3={r[2]:9.1f}  {r[5][:70]}")

print("\n== developmental regulators (embryos in utero would raise these)")
dev = re.compile(r"Homeobox protein (Hox|abdominal|Antennapedia|Ultrabithorax|labial|proboscipedia|Deformed|Sex combs|zerknullt|fushi|caudal)|engrailed|Protein wingless|Wnt-|Protein hedgehog|even-skipped|Segmentation polarity|Paired box|Protein patched|Twist|Snail|Brachyury|Distal-less|Homeobox protein (Hox|HOX)", re.I)
sel = sorted([r for r in rows if dev.search(r[5]) and max(r[1], r[2]) >= 1], key=lambda r: -max(r[1], r[2]))
print(f" {len(sel)} genes; summed TPM A2={sum(r[1] for r in sel):.1f} A3={sum(r[2] for r in sel):.1f}; >2x A2: {sum(r[3]>1 for r in sel)}, >2x A3: {sum(r[3]<-1 for r in sel)}")
for r in sel[:25]: print(f"   {r[0]:22s} A2={r[1]:8.1f} A3={r[2]:8.1f} log2FC={r[3]:6.2f}  {r[5][:60]}")
