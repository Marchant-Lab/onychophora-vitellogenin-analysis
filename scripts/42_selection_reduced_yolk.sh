#!/usr/bin/env bash
# =============================================================================
# Step:       42_selection_reduced_yolk.sh
# Project:    onychophora-vitellogenin
# Purpose:    Second test/reference design (co-author review): the prediction concerns the reduction of yolk,
#             not the placenta itself, and yolk was reduced independently in the matrotrophic Peripatopsidae of
#             South Africa and Chile. Test branches = every reduced-yolk lineage, placentotrophic (mode P) and
#             matrotrophic (mode M), each with its stem and internal branches; reference = yolky lineages (V, O),
#             as in step 29; branches joining groups unlabelled. Same alignments, rooted species tree and HyPhy
#             settings as step 29: RELAX, BUSTED (SRV + multiple hits) and aBSREL on the test branches for Vg and Hc;
#             RELAX on every BUSCO background gene with >= 3 test and >= 2 reference taxa.
# Input:      docs/reproductive_modes.tsv (yolk column: yolky / little or no yolk / yolkless), results/29_selection_crossfamily/{species_rooted.nwk,
#             focal/{Vg,Hc}/aln.aln.fasta, background/*/aln.aln.fasta}
# Output:     results/42_selection_reduced_yolk/, reports/42_selection_reduced_yolk.tsv, reports/42_*_background.tsv
# Environment: as step 29 (onychophora-selection: HyPhy 2.5.103; onychophora-phylo: python, DendroPy)
# Usage:      bash scripts/42_selection_reduced_yolk.sh [parallel_jobs=32]
# Depends on: 29
# Author:     Sergio Marchant        Date: 2026-12-01
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
STEP=42_selection_reduced_yolk
JOBS=${1:-32}
E=$(conda info --base)/envs
SEL=$E/onychophora-selection/bin; PY=$E/onychophora-phylo/bin/python3
PAR=$E/onychophora-transcriptome-colombia/bin/parallel
S29=results/29_selection_crossfamily; OUT=results/$STEP
mkdir -p "$OUT/focal" "$OUT/background" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
$SEL/hyphy --version | head -1

# 1. groups from the yolk coding: test = reduced yolk (P, M), reference = yolky (V, O)
python3 - "$OUT" <<'PY'
import csv, sys
out = sys.argv[1]
lab = lambda t: t.replace(" ", "_").replace(".", "")
rows = list(csv.DictReader(open("docs/reproductive_modes.tsv"), delimiter="\t"))
reduced = lambda r: r["yolk"] in ("yolkless", "little or no yolk")        # Mayer et al. (2015) yolk classes
assert all(reduced(r) == (r["mode_code"] in "PM") for r in rows) and all(reduced(r) or r["yolk"].startswith("yolky") for r in rows)
open(f"{out}/fg.txt", "w").write("".join(lab(r["taxon"]) + "\n" for r in rows if reduced(r)))
open(f"{out}/ref.txt", "w").write("".join(lab(r["taxon"]) + "\n" for r in rows if not reduced(r)))
PY
echo "test taxa: $(wc -l < "$OUT/fg.txt"), reference taxa: $(wc -l < "$OUT/ref.txt")"

# 2. labelled trees on the step-29 alignments, and jobs
: > "$OUT/jobs.txt"
HY="CPU=1 ENV=TOLERATE_NUMERICAL_ERRORS=1"
label() {  # <step-29 gene dir> <out dir>: returns 1 if < 3 test or < 2 reference taxa
    local a=$1/aln.aln.fasta d=$2 nf nr
    [[ -s $a ]] || return 1
    nf=$(grep -c -Fxf "$OUT/fg.txt" <(grep '>' "$a" | tr -d '>') || true)
    nr=$(grep -c -Fxf "$OUT/ref.txt" <(grep '>' "$a" | tr -d '>') || true)
    [[ $nf -ge 3 && $nr -ge 2 ]] || return 1
    mkdir -p "$d"; ln -sf "$(realpath "$a")" "$d/aln.aln.fasta"
    $PY scripts/utils/label_tree2.py "$S29/species_rooted.nwk" "$a" "$OUT/fg.txt" "$OUT/ref.txt" > "$d/tree_hyphy.nwk"
}
for g in Vg Hc; do
    d=$OUT/focal/$g
    label "$S29/focal/$g" "$d" || { echo "$g: too few taxa"; continue; }
    [[ -s $d/relax.json ]] || echo "$SEL/hyphy relax --alignment $d/aln.aln.fasta --tree $d/tree_hyphy.nwk --code Universal --test FG --reference REF --output $d/relax.json $HY > $d/relax.log 2>&1" >> "$OUT/jobs.txt"
    [[ -s $d/busted.json ]] || echo "$SEL/hyphy busted --alignment $d/aln.aln.fasta --tree $d/tree_hyphy.nwk --code Universal --branches FG --srv Yes --multiple-hits Double+Triple --output $d/busted.json $HY > $d/busted.log 2>&1" >> "$OUT/jobs.txt"
    [[ -s $d/absrel.json ]] || echo "$SEL/hyphy absrel --alignment $d/aln.aln.fasta --tree $d/tree_hyphy.nwk --code Universal --branches FG --output $d/absrel.json $HY > $d/absrel.log 2>&1" >> "$OUT/jobs.txt"
done
nb=0
for s in "$S29"/background/*/; do
    g=$(basename "$s"); d=$OUT/background/$g
    label "$s" "$d" || continue
    nb=$((nb + 1))
    [[ -s $d/relax.json ]] || echo "$SEL/hyphy relax --alignment $d/aln.aln.fasta --tree $d/tree_hyphy.nwk --code Universal --test FG --reference REF --output $d/relax.json $HY > $d/relax.log 2>&1" >> "$OUT/jobs.txt"
done
echo "background genes: $nb | jobs: $(wc -l < "$OUT/jobs.txt")"
$PAR -j "$JOBS" --joblog "$OUT/jobs.log" < "$OUT/jobs.txt" || echo "WARNING: some jobs failed (see $OUT/jobs.log)"

# 3. summaries (same summary code and background tables as step 29)
python3 scripts/utils/summarize_selection.py "$OUT" | cut -f1-8 > reports/${STEP}.tsv
python3 - "$OUT" > reports/${STEP}_background.tsv <<'PY'
import glob, json, sys
def bh(ps):
    n = len(ps); o = sorted(range(n), key=lambda i: ps[i]); q = [0.0] * n; prev = 1.0
    for rank, i in reversed(list(enumerate(o, 1))):
        prev = min(prev, ps[i] * n / rank); q[i] = prev
    return q
ks, ps = [], []
for f in glob.glob(f"{sys.argv[1]}/background/*/relax.json"):
    try:
        t = json.load(open(f))["test results"]
    except (OSError, ValueError, KeyError):
        continue
    ks.append(t["relaxation or intensification parameter"]); ps.append(t["p-value"])
q = bh(ps)
s = sorted(ks)
print("genes\tmedian_k\trelaxed_p05\tintensified_p05\trelaxed_q05\tintensified_q05")
print(f"{len(ks)}\t{s[len(s) // 2]:.3g}\t{sum(k < 1 and p < 0.05 for k, p in zip(ks, ps))}\t"
      f"{sum(k > 1 and p < 0.05 for k, p in zip(ks, ps))}\t{sum(k < 1 and x < 0.05 for k, x in zip(ks, q))}\t"
      f"{sum(k > 1 and x < 0.05 for k, x in zip(ks, q))}")
PY
# taxa of the focal genes by group
python3 - "$OUT" > reports/${STEP}_taxa.tsv <<'PY'
import glob, sys
o = sys.argv[1]
fg, ref = (set(open(f"{o}/{x}.txt").read().split()) for x in ("fg", "ref"))
print("gene\tn_taxa\ttest_taxa\treference_taxa")
for a in sorted(glob.glob(f"{o}/focal/*/aln.aln.fasta")):
    t = [l[1:].strip() for l in open(a) if l.startswith(">")]
    print(f"{a.split('/')[-2]}\t{len(t)}\t{','.join(x for x in t if x in fg)}\t{','.join(x for x in t if x in ref)}")
PY
column -t -s$'\t' reports/${STEP}.tsv reports/${STEP}_background.tsv reports/${STEP}_taxa.tsv
echo "[$(date '+%F %T')] End $STEP"
