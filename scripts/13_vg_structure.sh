#!/usr/bin/env bash
# =============================================================================
# Step:       13_vg_structure.sh
# Project:    onychophora-vitellogenin
# Purpose:    Structural integrity of the onychophoran Vg: AlphaFold2 via local ColabFold (GPU), per segment
#             (N lipid-binding module, C VWD + CTCK), with MSAs from
#             the public ColabFold MMseqs2 server, for our Vg, the E. broadwayi genome Vg and a tardigrade Vg;
#             pLDDT per domain and US-align TM-scores vs Apis Vg (AlphaFold DB) and lamprey lipovitellin (1LSH).
# Input:      results/08_lltp_dataset/{lltp_full.faa, work/all.domtbl}, data/ref/structures/ (04)
# Output:     results/13_vg_structure/{targets.faa, colabfold/}, reports/13_vg_structure.tsv
# Environment: conda "onychophora-structure" (envs/onychophora-structure.yml)
# Usage:      bash scripts/13_vg_structure.sh
# Depends on: 04, 08
# Author:     Sergio Marchant        Date: 2026-11-11
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=13_vg_structure
OUT=results/$STEP
mkdir -p "$OUT" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts) ]] || echo "WARNING: uncommitted changes in scripts/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-structure
export PYTHONNOUSERSITE=1    # ~/.local holds Python 3.8 packages that shadow the environment
python3 -c "import importlib.metadata as m; print('colabfold', m.version('colabfold'), 'jax', m.version('jax'))"

# short job names -> original IDs (the three complete Vgs of Tree B: ours, E. broadwayi genome, tardigrade)
cat > "$OUT/targets.tsv" <<'TSV'
Ony_Peripatidae_sp_Andean_DN206	Onychophora|Peripatidae_sp_Andean|DN206_c0_g1
Ony_Epiperipatus_broadwayi_genome	Onychophora|Epiperipatus_broadwayi|GCA_028023455.1:JAQFVV010000021.1:11422842-11729771
Tard_Ramazzottius_A0A1D1UL42	Tardigrada|Ramazzottius_varieornatus|A0A1D1UL42
TSV
: > "$OUT/targets.faa"
while IFS=$'\t' read -r name oid; do
    seqkit grep -n -p "$oid" results/08_lltp_dataset/lltp_full.faa | seqkit replace -p '.*' -r "$name" >> "$OUT/targets.faa"
done < "$OUT/targets.tsv"
[[ $(grep -c '>' "$OUT/targets.faa") -eq 3 ]] || { echo "ERROR: targets missing"; exit 1; }
seqkit fx2tab -n -l "$OUT/targets.faa"

# per-segment folding, no unified memory (unified memory on 1,676 aa hung the RTX 4090):
#   N = lipid-binding module (Vitellogenin_N start - 20 .. Vit_open_b-sht end + 10)
#   C = VWD start - 100 .. C-terminus (VWD + Vg_CTCK)
python3 - "$OUT/targets.tsv" results/08_lltp_dataset/work/all.domtbl "$OUT/targets.faa" > "$OUT/segments.tsv" <<'PY'
import sys
names = dict(l.rstrip("\n").split("\t")[::-1] for l in open(sys.argv[1]))
dom = {}
for l in open(sys.argv[2]):
    if not l.startswith("#"):
        f = l.split()
        if f[0] in names:
            dom.setdefault(names[f[0]], {}).setdefault(f[3], (int(f[19]), int(f[20])))
length = {}
for l in open(sys.argv[3]):
    if l.startswith(">"): n = l[1:].strip(); length[n] = 0
    else: length[n] += len(l.strip())
for n, d in dom.items():
    print(f"{n}\tN\t{max(1, d['Vitellogenin_N'][0] - 20)}\t{d['Vit_open_b-sht'][1] + 10}")
    print(f"{n}\tC\t{d['VWD'][0] - 100}\t{length[n]}")
PY
cat "$OUT/segments.tsv"
: > "$OUT/segments.faa"
while IFS=$'\t' read -r name seg a b; do
    seqkit grep -p "$name" "$OUT/targets.faa" | seqkit subseq -r "$a:$b" | seqkit replace -p '.*' -r "${name}_$seg" >> "$OUT/segments.faa"
done < "$OUT/segments.tsv"
seqkit fx2tab -n -l "$OUT/segments.faa"
unset TF_FORCE_UNIFIED_MEMORY
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.95
colabfold_batch --num-models 5 --random-seed 20261111 "$OUT/segments.faa" "$OUT/colabfold_segments"

python3 scripts/utils/vg_structure_report.py "$OUT" > reports/${STEP}.tsv
column -t -s $'\t' reports/${STEP}.tsv
echo "[$(date '+%F %T')] End $STEP"
