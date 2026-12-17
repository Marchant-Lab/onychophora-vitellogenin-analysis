#!/usr/bin/env bash
# =============================================================================
# Step:       09_lltp_tree.sh
# Project:    onychophora-vitellogenin
# Purpose:    ML tree of an LLTP sequence set: MAFFT L-INS-i, ClipKIT smart-gap, IQ-TREE 3 ModelFinder +
#             UFBoot2 1000 + SH-aLRT 1000. Tree A = treeA_region (Vitellogenin_N..TPR); Tree B = Vg clade (later).
# Input:      results/08_lltp_dataset/<set>.faa or the FASTA given as 3rd argument
# Output:     results/09_lltp_tree/<set>/{<set>.aln.faa, <set>.trim.faa, iqtree.*}, reports/09_lltp_tree_<set>_placement.txt
# Environment: conda "onychophora-phylo" (envs/onychophora-phylo.yml)
# Usage:      bash scripts/09_lltp_tree.sh [threads=32] [set=treeA_region] [input.faa] [root_group=MTP]
# Depends on: 08_lltp_dataset
# Author:     Sergio Marchant        Date: 2026-11-10
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=09_lltp_tree
THREADS=${1:-32}
SET=${2:-treeA_region}
IN=${3:-results/08_lltp_dataset/$SET.faa}
ROOT=${4:-MTP}
OUT=results/$STEP/$SET
mkdir -p "$OUT" logs
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD) | set $SET"
[[ -z $(git status --porcelain -- scripts) ]] || echo "WARNING: uncommitted changes in scripts/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-phylo
mafft --version 2>&1; clipkit --version; iqtree3 --version | sed -n 1p

# IQ-TREE and Newick viewers choke on '|' and ':' in names: write safe names and keep the map
seqkit replace -p '[|:]' -r '_' "$IN" > "$OUT/$SET.safe.faa"
paste <(grep '>' "$IN" | cut -c2-) <(grep '>' "$OUT/$SET.safe.faa" | cut -c2-) > "$OUT/names.tsv"
[[ $(cut -f2 "$OUT/names.tsv" | sort | uniq -d | wc -l) -eq 0 ]] || { echo "ERROR: duplicate safe names"; exit 1; }

[[ -s $OUT/$SET.aln.faa ]] || mafft --localpair --maxiterate 1000 --thread "$THREADS" "$OUT/$SET.safe.faa" \
    > "$OUT/$SET.aln.faa"
clipkit "$OUT/$SET.aln.faa" -m smart-gap -o "$OUT/$SET.trim.faa" > "$OUT/clipkit.log"
seqkit stats -a "$OUT/$SET.aln.faa" "$OUT/$SET.trim.faa"
iqtree3 -s "$OUT/$SET.trim.faa" -m MFP -B 1000 -alrt 1000 -T AUTO --threads-max "$THREADS" --seed 20261110 \
    --prefix "$OUT/iqtree" -redo
grep -E '^Best-fit model|^Log-likelihood of the tree' "$OUT/iqtree.iqtree"
python3 scripts/utils/lltp_tree_placement.py "$OUT" "$ROOT" > "reports/${STEP}_${SET}_placement.txt"
grep -A1 'Vg-like' "reports/${STEP}_${SET}_placement.txt"
echo "[$(date '+%F %T')] End $STEP"
