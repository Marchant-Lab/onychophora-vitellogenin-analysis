#!/usr/bin/env bash
# =============================================================================
# Step:       47_receptor_architecture.sh
# Project:    onychophora-vitellogenin
# Purpose:    Two checks on the Vg-receptor results. (1) Domain architecture of the reference receptors, the
#             tardigrade LDLR-family proteins and the Andean candidates: length, ligand-binding (Pfam Ldl_recept_a) and
#             YWTD (Ldl_recept_b) repeats, and LDLa clusters (repeats closer than 100 aa, as step 44), with the step-45
#             placement; do the tardigrade models in the yolkless-type clade have its two-cluster architecture?
#             (2) Amino-acid identity between the two Andean lipophorin-receptor paralogs (DN166_c1_g1, DN166_c1_g2;
#             MAFFT L-INS-i, identity over aligned positions where neither has a gap).
# Input:      results/44_vg_receptor/{refs.faa,andean_candidates.faa,ldlr.hmm}; results/45_vgr_tardigrades/
#             tardigrade_candidates.faa; reports/45_vgr_tardigrades_placement.txt
# Output:     results/47_receptor_architecture/, reports/47_receptor_architecture.tsv, reports/47_lpr_paralog_identity.txt
# Environment: conda "onychophora-transcriptome-colombia" (HMMER), "onychophora-phylo" (MAFFT)
# Usage:      bash scripts/47_receptor_architecture.sh [threads=8]
# Depends on: 44, 45
# Author:     Sergio Marchant        Date: 2026-12-07
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
STEP=47_receptor_architecture
THREADS=${1:-8}
OUT=results/$STEP; S44=results/44_vg_receptor; S45=results/45_vgr_tardigrades
E=$(conda info --base)/envs; TC=$E/onychophora-transcriptome-colombia/bin; PH=$E/onychophora-phylo/bin
mkdir -p "$OUT" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"

# tip names as in the step-45 tree: GROUP__name__id
sed -E 's/^>([A-Z]+)\|([^|]+)\|(.*)$/>\1__\2__\3/' "$S44/refs.faa" "$S44/andean_candidates.faa" > "$OUT/proteins.faa"
cat "$S45/tardigrade_candidates.faa" >> "$OUT/proteins.faa"
$TC/hmmsearch --cut_ga --cpu "$THREADS" --domtblout "$OUT/proteins.domtbl" "$S44/ldlr.hmm" "$OUT/proteins.faa" > /dev/null
python3 - "$OUT" reports/45_vgr_tardigrades_placement.txt > reports/${STEP}.tsv <<'PY'
import collections, re, sys
out, place = sys.argv[1:3]
L, seqs, name = {}, {}, None
for l in open(f"{out}/proteins.faa"):
    if l.startswith(">"):
        name = l[1:].split()[0]; seqs[name] = ""
    else:
        seqs[name] += l.strip()
dom = collections.defaultdict(list)
for l in open(f"{out}/proteins.domtbl"):
    if not l.startswith("#"):
        f = l.split(); dom[f[0]].append((f[3], int(f[19])))   # domain name, envelope start
vgr_clade = re.search(r"non-reference members: (.*)", open(place).readline()).group(1).split(", ")
sup = {l.split("\t")[0]: l.split("\t")[1] for l in open(place) if "\t" in l}
def clusters(a):
    return 1 + sum(1 for x, y in zip(a, a[1:]) if y - x > 100) if a else 0
print("protein\tlength\tLDLa\tYWTD\tLDLa_clusters\tin_VgR_clade")
for p in seqs:
    a = sorted(s for d, s in dom[p] if d == "Ldl_recept_a")
    inv = "yes" if p.startswith("REF__VgR") or p.startswith("REF__RME-2") or p in vgr_clade else "no"
    print(f"{p}\t{len(seqs[p])}\t{len(a)}\t{sum(d == 'Ldl_recept_b' for d, _ in dom[p])}\t{clusters(a)}\t{inv}")
PY
grep -E 'VgR|RME-2|VLDLR|TAR__|DN166' reports/${STEP}.tsv | column -t

# identity between the two Andean lipophorin-receptor paralogs
grep -A1 -E 'DN166_c1_g[12]$' "$S44/andean_candidates.faa" | grep -v '^--' > "$OUT/lpr_paralogs.faa"
$PH/mafft --localpair --maxiterate 1000 --quiet "$OUT/lpr_paralogs.faa" > "$OUT/lpr_paralogs.aln.faa"
python3 - "$OUT/lpr_paralogs.aln.faa" > reports/47_lpr_paralog_identity.txt <<'PY'
import sys
s = [x.split("\n", 1) for x in open(sys.argv[1]).read().split(">")[1:]]
(n1, a), (n2, b) = [(h.strip(), q.replace("\n", "").upper()) for h, q in s]
pairs = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]
same = sum(x == y for x, y in pairs)
print(f"{n1} vs {n2}: identity {100 * same / len(pairs):.1f}% over {len(pairs)} aligned positions "
      f"(lengths {len(a.replace('-', ''))} and {len(b.replace('-', ''))} aa)")
PY
cat reports/47_lpr_paralog_identity.txt
echo "[$(date '+%F %T')] End $STEP"
