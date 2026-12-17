#!/usr/bin/env bash
# =============================================================================
# Step:       11_lltp_au_test.sh
# Project:    onychophora-vitellogenin
# Purpose:    AU test of the onychophoran Vg placement under the PMSF LG+C20 model of step 10: T1 = ML tree;
#             T2 = OnyVg + arthropod Vg clade (species-tree congruent); T3 = OnyVg + tardigrade + nematode Vg;
#             T4 = OnyVg + arthropod + tardigrade (panarthropod Vg). Constrained ML searches, then -au with 10,000 RELL.
# Input:      results/10_lltp_tree_robustness/<set>/{gappy50/<set>.trim.faa, pmsf_c20/{iqtree.treefile,
#             iqtree.sitefreq, iqtree.rooted_<outgroup>.treefile, names.tsv}}
#             Sets: treeA_region (main AU test) and treeB_vg (full-length Vg superclade)
# Output:     results/11_lltp_au_test/<set>/, reports/11_lltp_au_test_<set>.txt
# Environment: conda "onychophora-phylo" (envs/onychophora-phylo.yml)
# Usage:      bash scripts/11_lltp_au_test.sh [threads=32] [set=treeA_region]
# Depends on: 10_lltp_tree_robustness
# Author:     Sergio Marchant        Date: 2026-11-11
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=11_lltp_au_test
THREADS=${1:-32}
SET=${2:-treeA_region}
IN=results/10_lltp_tree_robustness/$SET
ALN=$IN/gappy50/$SET.trim.faa
PMSF=(-m LG+C20+F+G -fs "$IN/pmsf_c20/iqtree.sitefreq")
OUT=results/$STEP/$SET
mkdir -p "$OUT" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD) | set $SET"
[[ -z $(git status --porcelain -- scripts) ]] || echo "WARNING: uncommitted changes in scripts/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-phylo
iqtree3 --version | sed -n 1p

python3 scripts/utils/lltp_au_constraints.py "$IN/pmsf_c20" "$OUT"
cp "$IN/pmsf_c20/iqtree.treefile" "$OUT/T1_ml.treefile"
for T in T2_ony_arth T3_ony_tard_nem T4_ony_arth_tard; do
    # 5 independent constrained searches (seeds 1-5), best log-likelihood kept (a single search can stop in a
    # local optimum with 200+ taxa; IQ-TREE --runs hung in its summary step with the C20 mixture, so runs are separate)
    if [[ ! -s $OUT/$T.treefile ]]; then
        for r in 1 2 3 4 5; do
            [[ -s $OUT/$T.r$r.treefile ]] || iqtree3 -s "$ALN" "${PMSF[@]}" -g "$OUT/$T.constraint" -T "$THREADS" \
                --seed $((20261110 + r)) --prefix "$OUT/$T.r$r" > /dev/null
        done
        best=$(for r in 1 2 3 4 5; do echo "$(grep -m1 'BEST SCORE FOUND' "$OUT/$T.r$r.log" | awk '{print $NF}') $r"; done | sort -g -r | head -1)
        echo "$T: best of 5 runs = run ${best#* } (lnL ${best% *})"
        cp "$OUT/$T.r${best#* }.treefile" "$OUT/$T.treefile"
    fi
done
cat "$OUT"/T1_ml.treefile "$OUT"/T2_ony_arth.treefile "$OUT"/T3_ony_tard_nem.treefile \
    "$OUT"/T4_ony_arth_tard.treefile > "$OUT/candidates.trees"
iqtree3 -s "$ALN" "${PMSF[@]}" -z "$OUT/candidates.trees" -n 0 -zb 10000 -au -T "$THREADS" --seed 20261111 \
    --prefix "$OUT/au" > /dev/null
{
    echo "Trees: 1 = ML (PMSF LG+C20); 2 = OnyVg + arthropod Vg; 3 = OnyVg + tardigrade + nematode;"
    echo "       4 = OnyVg + arthropod + tardigrade. AU p < 0.05: topology rejected."
    cut -f1,2 "$OUT/groups.tsv"
    sed -n '/^Tree      logL/,/^$/p' "$OUT/au.iqtree"
} > "reports/${STEP}_$SET.txt"
cat "reports/${STEP}_$SET.txt"
echo "[$(date '+%F %T')] End $STEP"
