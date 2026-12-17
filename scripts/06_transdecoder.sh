#!/usr/bin/env bash
# =============================================================================
# Step:       06_transdecoder.sh
# Project:    onychophora-vitellogenin
# Purpose:    Predict ORFs/proteins with TransDecoder 7, retaining ORFs with Swiss-Prot (DIAMOND) or Pfam-A
#             (hmmsearch) homology; default TransDecoder parameters otherwise.
# Input:      results/03_trinity_assembly[/<tag>]/{Trinity.fasta, .gene_trans_map}, data/ref/ (04)
# Output:     results/06_transdecoder[/<tag>]/Trinity.fasta.transdecoder.{pep,cds,gff3,bed}
# Environment: conda "onychophora-transcriptome-colombia" (envs/onychophora-transcriptome-colombia.yml)
# Usage:      bash scripts/06_transdecoder.sh [threads=32] [tag, e.g. test_1000000]
# Depends on: 03_trinity_assembly, 04_download_references
# Author:     Sergio Marchant        Date: 2026-11-09
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=06_transdecoder
THREADS=${1:-32}
TAG=${2:-}
ASM=results/03_trinity_assembly${TAG:+/$TAG}
REF=data/ref
OUT=results/$STEP${TAG:+/$TAG}
mkdir -p "$OUT" logs
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD) | assembly $ASM"
[[ -z $(git status --porcelain -- scripts) ]] || echo "WARNING: uncommitted changes in scripts/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-transcriptome-colombia
TransDecoder --version
sed -n 2p "$REF/uniprot_sprot.reldate.txt"; grep -m1 -i 'release' "$REF/Pfam-A.relnotes.txt" || true

STRAND=()
[[ $(cat "$ASM/ss_lib_type.txt") != none ]] && STRAND=(-S)    # stranded assembly: ORFs on the top strand only
export HMMER_NCPU=$THREADS    # the TransDecoder 7 wrapper calls hmmsearch without --cpu
TransDecoder -t "$ASM/Trinity.fasta" "${STRAND[@]}" --gene_trans_map "$ASM/Trinity.fasta.gene_trans_map" \
    --blast_search_pep "$REF/uniprot_sprot.fasta" --blast_tool diamond --blast_threads "$THREADS" \
    --pfam-search-db "$REF/Pfam-A.hmm" -O "$OUT"

PEP=$OUT/Trinity.fasta.transdecoder.pep
seqkit stats -a "$PEP"
grep '^>' "$PEP" | grep -o 'type:[a-z0-9_]*' | sort | uniq -c
echo "[$(date '+%F %T')] End $STEP"
