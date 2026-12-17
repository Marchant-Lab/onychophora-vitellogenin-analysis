#!/usr/bin/env bash
# =============================================================================
# Step:       15b_isoseq_redundancy.sh
# Project:    onychophora-vitellogenin
# Purpose:    Reduce the redundancy of the PacBio Iso-Seq read sets used as transcripts:
#             2.3 M redundant reads (4.9 + 3.5 GB) made BUSCO and miniprot impractically slow. CD-HIT-EST at 98% identity,
#             local identity (-G 0) with the shorter sequence covered >= 95% (-aS 0.95), keeping the longest read
#             per cluster. The original reads are kept as <run>.reads.fna; <run>.fna is replaced by the representatives
#             so that steps 20/24-26 use them unchanged.
# Input:      results/15_public_rnaseq/<run>.fna for the pacbio rows of docs/phase2_rnaseq.tsv
# Output:     results/15_public_rnaseq/<run>.fna (representatives), <run>.reads.fna, reports/15b_isoseq_redundancy.tsv
# Environment: conda "onychophora-phylo" (CD-HIT 4.8.1, seqkit)
# Usage:      bash scripts/15b_isoseq_redundancy.sh [threads=16]
# Depends on: 15
# Author:     Sergio Marchant        Date: 2026-11-16
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=15b_isoseq_redundancy
THREADS=${1:-16}
D=results/15_public_rnaseq
mkdir -p logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-phylo
cd-hit-est -h 2>&1 | sed -n 1p || true

printf "run\treads\treads_bp\trepresentatives\trepresentatives_bp\n" > reports/${STEP}.tsv
awk -F'\t' 'NR > 1 && $2 == "pacbio" {print $1}' docs/phase2_rnaseq.tsv | while read -r run; do
    [[ -s $D/$run.reads.fna ]] || mv "$D/$run.fna" "$D/$run.reads.fna"
    if [[ ! -s $D/$run.fna ]]; then
        cd-hit-est -i "$D/$run.reads.fna" -o "$D/$run.cdhit.tmp" -c 0.98 -G 0 -aS 0.95 -n 10 -d 0 -M 0 -T "$THREADS" \
            > "$D/$run.cdhit.log" 2>&1
        mv "$D/$run.cdhit.tmp" "$D/$run.fna"; mv "$D/$run.cdhit.tmp.clstr" "$D/$run.clstr"
        rm -f "$D/$run.fna.fai"
    fi
    a=$(seqkit stats -T "$D/$run.reads.fna" | tail -1); b=$(seqkit stats -T "$D/$run.fna" | tail -1)
    printf "%s\t%s\t%s\t%s\t%s\n" "$run" "$(cut -f4 <<< "$a")" "$(cut -f5 <<< "$a")" "$(cut -f4 <<< "$b")" "$(cut -f5 <<< "$b")" >> reports/${STEP}.tsv
done
column -t -s$'\t' reports/${STEP}.tsv
echo "[$(date '+%F %T')] End $STEP"
