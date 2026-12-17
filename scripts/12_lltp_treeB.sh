#!/usr/bin/env bash
# =============================================================================
# Step:       12_lltp_treeB.sh
# Project:    onychophora-vitellogenin
# Purpose:    Tree B: full-length proteins of the Vg superclade of Tree A (PMSF tree, step 10), rooted on the
#             lophotrochozoan Vgs; built with the same tree steps as Tree A (09 ML tree, 10 robustness).
# Input:      results/10_lltp_tree_robustness/treeA_region/pmsf_c20/, results/08_lltp_dataset/lltp_full.faa
# Output:     results/12_lltp_treeB/treeB_vg.faa; trees in results/09_lltp_tree/treeB_vg/ and
#             results/10_lltp_tree_robustness/treeB_vg/; reports/0{9,10}_*treeB_vg*.txt
# Environment: conda "onychophora-phylo" (envs/onychophora-phylo.yml)
# Usage:      bash scripts/12_lltp_treeB.sh [threads=32]
# Depends on: 08, 10 (Tree A)
# Author:     Sergio Marchant        Date: 2026-11-11
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=12_lltp_treeB
THREADS=${1:-32}
OUT=results/$STEP
mkdir -p "$OUT" logs
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts) ]] || echo "WARNING: uncommitted changes in scripts/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-phylo

python3 scripts/utils/lltp_vg_superclade.py results/10_lltp_tree_robustness/treeA_region/pmsf_c20 > "$OUT/treeB_vg.ids"
seqkit grep -n -f "$OUT/treeB_vg.ids" results/08_lltp_dataset/lltp_full.faa > "$OUT/treeB_vg.faa"
[[ $(grep -c '>' "$OUT/treeB_vg.faa") -eq $(wc -l < "$OUT/treeB_vg.ids") ]] || { echo "ERROR: missing sequences"; exit 1; }
seqkit stats -a "$OUT/treeB_vg.faa"
cut -d'|' -f1 "$OUT/treeB_vg.ids" | sort | uniq -c

bash scripts/09_lltp_tree.sh "$THREADS" treeB_vg "$OUT/treeB_vg.faa" Lophotrochozoa
bash scripts/10_lltp_tree_robustness.sh "$THREADS" treeB_vg Lophotrochozoa
echo "[$(date '+%F %T')] End $STEP"
