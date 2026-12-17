#!/usr/bin/env bash
# =============================================================================
# Step:       10_lltp_tree_robustness.sh
# Project:    onychophora-vitellogenin
# Purpose:    Robustness of the LLTP tree: (a) stricter trimming (ClipKIT gappy, 50% gap threshold) with the
#             same model; (b) LG+C20+F+G PMSF site-heterogeneous model on the gappy50 alignment (8% gaps; the
#             smart-gap one has 59%), guided by the gappy50 ML tree. Each tree gets the MTP-rooted placement report.
# Input:      results/09_lltp_tree/<set>/{<set>.aln.faa, <set>.trim.faa, iqtree.treefile, iqtree.iqtree, names.tsv}
# Output:     results/10_lltp_tree_robustness/<set>/{gappy50,pmsf_c20}/, reports/10_lltp_tree_robustness_<set>_*.txt
# Environment: conda "onychophora-phylo" (envs/onychophora-phylo.yml)
# Usage:      bash scripts/10_lltp_tree_robustness.sh [threads=32] [set=treeA_region] [root_group=MTP]
# Depends on: 09_lltp_tree
# Author:     Sergio Marchant        Date: 2026-11-10
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=10_lltp_tree_robustness
THREADS=${1:-32}
SET=${2:-treeA_region}
ROOT=${3:-MTP}
IN=results/09_lltp_tree/$SET
OUT=results/$STEP/$SET
mkdir -p "$OUT/gappy50" "$OUT/pmsf_c20" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD) | set $SET"
[[ -z $(git status --porcelain -- scripts) ]] || echo "WARNING: uncommitted changes in scripts/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-phylo
MODEL=$(sed -n 's/^Best-fit model according to BIC: //p' "$IN/iqtree.iqtree")
echo "ML model of 09: $MODEL"

# (a) stricter trimming, same model
clipkit "$IN/$SET.aln.faa" -m gappy -g 0.5 -o "$OUT/gappy50/$SET.trim.faa" > "$OUT/gappy50/clipkit.log"
seqkit stats -a "$OUT/gappy50/$SET.trim.faa"
[[ -s $OUT/gappy50/iqtree.treefile ]] || iqtree3 -s "$OUT/gappy50/$SET.trim.faa" -m "$MODEL" -B 1000 -alrt 1000 \
    -T AUTO --threads-max "$THREADS" --seed 20261110 --prefix "$OUT/gappy50/iqtree"

# (b) site-heterogeneous mixture via PMSF, guide = gappy50 ML tree; fixed threads: -T AUTO aborts in the PMSF
#     site-frequency step (IQ-TREE 3.1.4 assertion in computePartialParsimonyFast, 2026-11-10)
[[ -s $OUT/pmsf_c20/iqtree.treefile ]] || iqtree3 -s "$OUT/gappy50/$SET.trim.faa" -m LG+C20+F+G \
    -ft "$OUT/gappy50/iqtree.treefile" -B 1000 -alrt 1000 -T "$THREADS" --seed 20261110 --prefix "$OUT/pmsf_c20/iqtree"

for run in gappy50 pmsf_c20; do
    cp "$IN/names.tsv" "$OUT/$run/"
    python3 scripts/utils/lltp_tree_placement.py "$OUT/$run" "$ROOT" > "reports/${STEP}_${SET}_$run.txt"
    echo "== $run"; grep -A1 'Vg-like' "reports/${STEP}_${SET}_$run.txt" | sed -n 1,2p
done
echo "[$(date '+%F %T')] End $STEP"
