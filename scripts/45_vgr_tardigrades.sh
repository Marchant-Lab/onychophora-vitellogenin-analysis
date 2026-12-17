#!/usr/bin/env bash
# =============================================================================
# Step:       45_vgr_tardigrades.sh
# Project:    onychophora-vitellogenin
# Purpose:    Is the absence of a yolkless-type Vg receptor in onychophorans (step 44) shared with their closest
#             Vg relatives, the tardigrades?. LDLR-family proteins (>= 2 LDLa and >= 1 YWTD repeats, >= 600 aa)
#             of the reference proteomes of Hypsibius exemplaris (UP000192578) and Ramazzottius varieornatus
#             (UP000186922) are added to the step-44 data set, and the family tree is re-inferred with the same
#             settings; the placement of every tardigrade and onychophoran sequence is reported.
# Input:      results/44_vg_receptor/{family.faa,ldlr.hmm}; UniProt proteomes (network)
# Output:     results/45_vgr_tardigrades/, reports/45_vgr_tardigrades_placement.txt
# Environment: conda "onychophora-transcriptome-colombia" (HMMER), "onychophora-phylo" (MAFFT, ClipKIT, IQ-TREE 3,
#             DendroPy)
# Usage:      bash scripts/45_vgr_tardigrades.sh [threads=32]
# Depends on: 44
# Author:     Sergio Marchant        Date: 2026-12-03
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
STEP=45_vgr_tardigrades
THREADS=${1:-32}
OUT=results/$STEP; S44=results/44_vg_receptor
E=$(conda info --base)/envs; TC=$E/onychophora-transcriptome-colombia/bin; PH=$E/onychophora-phylo/bin
mkdir -p "$OUT" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"

: > "$OUT/tardigrade_candidates.faa"
for p in UP000192578:Hypsibius_exemplaris UP000186922:Ramazzottius_varieornatus; do
    up=${p%%:*}; sp=${p#*:}
    for try in 1 2 3 4 5 6; do   # UniProt answers 429 (rate limit) to quick successive requests
        [[ -s $OUT/$up.faa ]] && break
        curl -fsS "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=proteome:$up" > "$OUT/$up.faa.tmp" \
            && mv "$OUT/$up.faa.tmp" "$OUT/$up.faa" || sleep 60
    done
    echo "$sp: $(grep -c '>' "$OUT/$up.faa") proteins"
    $TC/hmmsearch --cut_ga --cpu "$THREADS" --domtblout "$OUT/$up.domtbl" "$S44/ldlr.hmm" "$OUT/$up.faa" > /dev/null
    python3 - "$OUT" "$up" "$sp" >> "$OUT/tardigrade_candidates.faa" <<'PY'
import collections, sys
out, up, sp = sys.argv[1:4]
c = collections.defaultdict(collections.Counter); L = {}
for l in open(f"{out}/{up}.domtbl"):
    if not l.startswith("#"):
        f = l.split(); c[f[0]][f[3]] += 1; L[f[0]] = int(f[2])
keep = {k for k, v in c.items() if v["Ldl_recept_a"] >= 2 and v["Ldl_recept_b"] >= 1 and L[k] >= 600}
for rec in open(f"{out}/{up}.faa").read().split(">")[1:]:
    h, _, seq = rec.partition("\n")
    if h.split()[0] in keep:
        acc = h.split("|")[1]
        sys.stdout.write(f">TAR__{sp}__{acc}\n{seq}")
print(f"{sp}: {len(keep)} LDLR-family proteins", file=sys.stderr)
PY
done
cat "$S44/family.faa" "$OUT/tardigrade_candidates.faa" > "$OUT/family.faa"
[[ -s $OUT/family.aln.faa ]] || $PH/mafft --localpair --maxiterate 1000 --thread "$THREADS" "$OUT/family.faa" > "$OUT/family.aln.faa" 2> /dev/null
$PH/clipkit "$OUT/family.aln.faa" -m smart-gap -o "$OUT/family.trim.faa" > "$OUT/clipkit.log"
[[ -s $OUT/iqtree.treefile ]] || $PH/iqtree3 -s "$OUT/family.trim.faa" -m MFP -B 1000 -alrt 1000 -T AUTO --threads-max "$THREADS" \
    --seed 20261203 --prefix "$OUT/iqtree" --quiet
grep -E '^Best-fit model' "$OUT/iqtree.iqtree" || true
$PH/python3 - "$OUT" > reports/${STEP}_placement.txt <<'PY'
import sys, dendropy
out = sys.argv[1]
t = dendropy.Tree.get(path=f"{out}/iqtree.treefile", schema="newick", preserve_underscores=True)
t.is_rooted = True
o = [l.taxon for l in t.leaf_node_iter() if "LRP1_Homo" in l.taxon.label or "LRP2_Homo" in l.taxon.label]
m = t.mrca(taxa=o)
if m.parent_node is not None:
    t.reroot_at_edge(m.edge, update_bipartitions=False)
vgr = [l.taxon for l in t.leaf_node_iter() if "REF__VgR" in l.taxon.label]
mv = t.mrca(taxa=vgr)
inside = sorted(l.taxon.label for l in mv.leaf_iter() if not l.taxon.label.startswith("REF__"))
print(f"VgR clade (all reference VgRs): support {mv.label}; {len(list(mv.leaf_iter()))} tips; non-reference members: "
      f"{', '.join(inside) or 'none'}")
for lf in t.leaf_node_iter():
    lab = lf.taxon.label
    if not lab.startswith(("TAR__", "AND__", "ONY__")):
        continue
    n = lf.parent_node
    while n is not None and sum(1 for x in n.leaf_iter() if x.taxon.label.startswith("REF__")) < 2:
        n = n.parent_node
    refs = sorted({x.taxon.label.split("__")[1] for x in n.leaf_iter() if x.taxon.label.startswith("REF__")}) if n else []
    print(f"{lab}\tsupport {n.label if n is not None else 'NA'}\tnearest references: {', '.join(refs)}")
PY
grep -E '^VgR clade|^TAR__' reports/${STEP}_placement.txt
echo "[$(date '+%F %T')] End $STEP"
