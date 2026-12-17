#!/usr/bin/env bash
# =============================================================================
# Step:       48_relax_stability.sh
# Project:    onychophora-vitellogenin
# Purpose:    Is the RELAX estimate of k stable across optimizations?. Two runs of the same LpR-a data gave
#             k = 1.03 and k = 0.28 (the second with a class of omega > 1000 on < 1% of sites), so RELAX is rerun for
#             the focal genes (Vg, Hc, LpR-a) in both designs with 10 random starting points per run and three
#             replicate runs; the fit with the highest likelihood of the alternative model is reported, with the range
#             of k and LRT p over the replicates and the original run of steps 29, 42 and 46. Because the low-k fit of
#             LpR-a acts only on that rare high-omega class, the same runs are repeated with synonymous rate variation
#             and multiple-nucleotide substitutions (--srv Yes --multiple-hits Double+Triple), the model of BUSTED[S]+MH,
#             which absorbs high-omega artifacts from multi-nucleotide changes (Lucaci et al. 2021).
# Input:      results/29_selection_crossfamily/focal/{Vg,Hc}, results/42_selection_reduced_yolk/focal/{Vg,Hc},
#             results/46_lpr_selection/LpR-a/{main,reduced_yolk}
# Output:     results/48_relax_stability/<gene>/<design>/{rep<N>,srv_mh_rep<N>}.json, reports/48_relax_stability.tsv
# Environment: conda "onychophora-selection" (HyPhy 2.5.103), "onychophora-transcriptome-colombia" (GNU parallel)
# Usage:      bash scripts/48_relax_stability.sh [jobs=18]
# Depends on: 29, 42, 46
# Author:     Sergio Marchant        Date: 2026-12-07
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
STEP=48_relax_stability
JOBS=${1:-18}
E=$(conda info --base)/envs; SEL=$E/onychophora-selection/bin
OUT=results/$STEP
mkdir -p "$OUT" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
$SEL/hyphy --version | head -1

# gene design alignment tree original_relax_json
cat > "$OUT/sets.tsv" <<EOF
Vg	main	results/29_selection_crossfamily/focal/Vg/aln.aln.fasta	results/29_selection_crossfamily/focal/Vg/tree_hyphy.nwk	results/29_selection_crossfamily/focal/Vg/relax.json
Vg	reduced_yolk	results/42_selection_reduced_yolk/focal/Vg/aln.aln.fasta	results/42_selection_reduced_yolk/focal/Vg/tree_hyphy.nwk	results/42_selection_reduced_yolk/focal/Vg/relax.json
Hc	main	results/29_selection_crossfamily/focal/Hc/aln.aln.fasta	results/29_selection_crossfamily/focal/Hc/tree_hyphy.nwk	results/29_selection_crossfamily/focal/Hc/relax.json
Hc	reduced_yolk	results/42_selection_reduced_yolk/focal/Hc/aln.aln.fasta	results/42_selection_reduced_yolk/focal/Hc/tree_hyphy.nwk	results/42_selection_reduced_yolk/focal/Hc/relax.json
LpR-a	main	results/46_lpr_selection/LpR-a/aln.aln.fasta	results/46_lpr_selection/LpR-a/main/tree_hyphy.nwk	results/46_lpr_selection/LpR-a/main/relax.json
LpR-a	reduced_yolk	results/46_lpr_selection/LpR-a/aln.aln.fasta	results/46_lpr_selection/LpR-a/reduced_yolk/tree_hyphy.nwk	results/46_lpr_selection/LpR-a/reduced_yolk/relax.json
EOF
: > "$OUT/jobs.txt"
while IFS=$'\t' read -r gene design aln tree orig; do
    d=$OUT/$gene/$design; mkdir -p "$d"
    for rep in 1 2 3; do
        base="$SEL/hyphy relax --alignment $aln --tree $tree --code Universal --test FG --reference REF --models Minimal --starting-points 10"
        [[ -s $d/rep$rep.json ]] || echo "$base --output $d/rep$rep.json CPU=1 ENV=TOLERATE_NUMERICAL_ERRORS=1 > $d/rep$rep.log 2>&1" >> "$OUT/jobs.txt"
        [[ -s $d/srv_mh_rep$rep.json ]] || echo "$base --srv Yes --multiple-hits Double+Triple --output $d/srv_mh_rep$rep.json CPU=1 ENV=TOLERATE_NUMERICAL_ERRORS=1 > $d/srv_mh_rep$rep.log 2>&1" >> "$OUT/jobs.txt"
    done
done < "$OUT/sets.tsv"
$E/onychophora-transcriptome-colombia/bin/parallel -j "$JOBS" < "$OUT/jobs.txt" || echo "WARNING: some HyPhy runs failed"

python3 - "$OUT" > reports/${STEP}.tsv <<'PY'
import json, sys
out = sys.argv[1]
def fit(f):
    try:
        j = json.load(open(f))
    except (OSError, ValueError):
        return None
    t = j["test results"]; a = j["fits"]["RELAX alternative"]
    w, q = max((x["omega"], x["proportion"]) for g, v in a["Rate Distributions"].items() if g in ("Reference", "Test") for x in v.values())
    return a["Log Likelihood"], t["relaxation or intensification parameter"], t["p-value"], w, q
print("gene\tdesign\tmodel\trun\tlogL_alternative\tk\tp\tmax_omega\tmax_omega_site_share\tbest")
for l in open(f"{out}/sets.tsv"):
    gene, design, _, _, orig = l.rstrip("\n").split("\t")
    for model, pre, extra in (("default", "rep", [("original", fit(orig))]), ("SRV+MH", "srv_mh_rep", [])):
        runs = extra + [(f"rep{r} (10 starts)", fit(f"{out}/{gene}/{design}/{pre}{r}.json")) for r in (1, 2, 3)]
        runs = [(n, x) for n, x in runs if x]
        best = max(runs, key=lambda r: r[1][0])[0] if runs else None
        for n, (ll, k, p, w, q) in runs:
            print(f"{gene}\t{design}\t{model}\t{n}\t{ll:.2f}\t{k:.3g}\t{p:.3g}\t{w:.3g}\t{q:.3g}\t{'yes' if n == best else ''}")
PY
column -t -s$'\t' reports/${STEP}.tsv
echo "[$(date '+%F %T')] End $STEP"
