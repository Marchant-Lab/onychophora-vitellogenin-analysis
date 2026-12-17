#!/usr/bin/env bash
# =============================================================================
# Step:       34_relax_power.sh
# Project:    onychophora-vitellogenin
# Purpose:    Power of RELAX to detect relaxed selection on vitellogenin. Parametric
#             simulations of the Vg data (utils/relax_power.py, pyvolve): real tree, branch lengths, codon frequencies,
#             GTR rates, missing-data pattern and the three-class omega distribution of the RELAX null fit; test
#             branches get omega^k for true k in 1 (null), 0.9, 0.8, 0.7, 0.5, 0.3. Each replicate is analysed with
#             HyPhy RELAX exactly as in step 29. (1) calibration: 4 replicates at k = 1 give the factor that converts
#             HyPhy branch lengths to pyvolve units (real tree length / refitted tree length); (2) N replicates per k;
#             (3) power (p < 0.05 and k < 1), false positives at k = 1, median estimated k, and the share of replicates
#             whose estimated k reaches the observed k (1.17), an approximate test of each true k against the data.
# Input:      results/29_selection_crossfamily/focal/Vg/{relax.json,aln.aln.fasta,tree_hyphy.nwk}
# Output:     results/34_relax_power/, reports/34_relax_power.tsv, reports/34_relax_power_calibration.tsv
# Environment: conda "onychophora-sim" (envs/onychophora-sim.yml), "onychophora-selection" (HyPhy), GNU parallel
# Usage:      bash scripts/34_relax_power.sh [parallel_jobs=16] [replicates=50]
# Depends on: 29
# Author:     Sergio Marchant        Date: 2026-11-29
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
STEP=34_relax_power
JOBS=${1:-16}; N=${2:-50}
E=$(conda info --base)/envs
PY=$E/onychophora-sim/bin/python; HY=$E/onychophora-selection/bin/hyphy
PAR=$E/onychophora-transcriptome-colombia/bin/parallel
G=results/29_selection_crossfamily/focal/Vg
OUT=results/$STEP
mkdir -p "$OUT" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD) | jobs $JOBS | replicates $N"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
$PY scripts/utils/relax_power.py --test
$HY --version | head -1
KOBS=$(python3 -c "import json; print(round(json.load(open('$G/relax.json'))['test results']['relaxation or intensification parameter'], 3))")

relax_job() {  # <dir>: simulated sim.fasta -> relax.json (same options as step 29)
    echo "[[ -s $1/relax.json ]] || $HY relax --alignment $1/sim.fasta --tree $G/tree_hyphy.nwk --code Universal --test FG --reference REF --output $1/relax.json CPU=1 ENV=TOLERATE_NUMERICAL_ERRORS=1 > $1/relax.log 2>&1"
}

# 1. calibration of branch-length units
C=$OUT/calibration; : > "$OUT/jobs_cal.txt"
for r in 1 2 3 4; do
    mkdir -p "$C/r$r"
    [[ -s $C/r$r/sim.fasta ]] || $PY scripts/utils/relax_power.py sim "$G/relax.json" "$G/aln.aln.fasta" 1 $((9000 + r)) 1 "$C/r$r/sim.fasta"
    relax_job "$C/r$r" >> "$OUT/jobs_cal.txt"
done
$PAR -j "$JOBS" < "$OUT/jobs_cal.txt"
# the factor is fixed once (scale.txt) so that a rerun uses the factor of the existing simulations
[[ -s $OUT/scale.txt ]] || $PY scripts/utils/relax_power.py scale "$G/relax.json" "$C" > "$OUT/scale.txt"
SCALE=$(cat "$OUT/scale.txt")
printf "item\tvalue\nbranch-length factor (HyPhy -> pyvolve)\t%s\nobserved k (Vg, step 29)\t%s\n" "$SCALE" "$KOBS" > reports/${STEP}_calibration.tsv
cat reports/${STEP}_calibration.tsv

# 2. simulations and RELAX
: > "$OUT/jobs.txt"
for k in 1 0.9 0.8 0.7 0.5 0.3; do
    for r in $(seq 1 "$N"); do
        d=$OUT/k$k/r$r; mkdir -p "$d"
        [[ -s $d/sim.fasta ]] || $PY scripts/utils/relax_power.py sim "$G/relax.json" "$G/aln.aln.fasta" "$k" "$r" "$SCALE" "$d/sim.fasta"
        relax_job "$d" >> "$OUT/jobs.txt"
    done
done
echo "RELAX jobs: $(wc -l < "$OUT/jobs.txt")"
$PAR -j "$JOBS" --joblog "$OUT/jobs.log" < "$OUT/jobs.txt" || echo "WARNING: some RELAX runs failed (see $OUT/jobs.log)"

# 3. summary; check of the calibration: k = 1 replicates must recover the real tree length (factor ~ 1)
printf "real / median refitted tree length, k = 1 replicates (check, ~1)\t%s\n" \
    "$($PY scripts/utils/relax_power.py scale "$G/relax.json" "$OUT/k1")" >> reports/${STEP}_calibration.tsv
$PY scripts/utils/relax_power.py summary "$OUT" "$KOBS" reports/${STEP}.tsv
column -t -s$'\t' reports/${STEP}.tsv
echo "[$(date '+%F %T')] End $STEP"
