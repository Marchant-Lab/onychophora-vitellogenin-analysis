#!/usr/bin/env bash
# =============================================================================
# Step:       07_homolog_search.sh
# Project:    onychophora-vitellogenin
# Purpose:    Find homologs of velvet worm slime proteins and vitellogenin / LLTP proteins:
#             tblastn (SEG off and on) vs the assembly, blastp vs TransDecoder proteins, hmmsearch --cut_ga with
#             the LLTP Pfam models; one row per hit with salmon TPM per individual.
# Input:      results/03_trinity_assembly[/<tag>]/Trinity.fasta, results/06_transdecoder[/<tag>]/,
#             results/05_assembly_qc[/<tag>]/salmon.isoform.TPM.not_cross_norm, data/ref/queries/ (04)
# Output:     results/07_homolog_search[/<tag>]/, reports/07_homologs_{slime,lltp}.tsv (tag: in the output dir)
# Environment: conda "onychophora-transcriptome-colombia" (envs/onychophora-transcriptome-colombia.yml)
# Usage:      bash scripts/07_homolog_search.sh [threads=32] [tag, e.g. test_1000000]
# Depends on: 03, 04, 05, 06
# Author:     Sergio Marchant        Date: 2026-11-09
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=07_homolog_search
THREADS=${1:-32}
TAG=${2:-}
ASM=results/03_trinity_assembly${TAG:+/$TAG}/Trinity.fasta
PEP=results/06_transdecoder${TAG:+/$TAG}/Trinity.fasta.transdecoder.pep
TPM=results/05_assembly_qc${TAG:+/$TAG}/salmon.isoform.TPM.not_cross_norm
Q=data/ref/queries
OUT=results/$STEP${TAG:+/$TAG}
REP=reports
[[ -n $TAG ]] && REP=$OUT
EVAL=1e-5
mkdir -p "$OUT" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD) | assembly $ASM"
[[ -z $(git status --porcelain -- scripts) ]] || echo "WARNING: uncommitted changes in scripts/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-transcriptome-colombia
tblastn -version | sed -n 1p; hmmsearch -h | sed -n 2p

makeblastdb -in "$ASM" -dbtype nucl -out "$OUT/assembly" > /dev/null
makeblastdb -in "$PEP" -dbtype prot -out "$OUT/pep" > /dev/null
FMT="6 sseqid qseqid evalue bitscore pident length qlen slen"
for SET in slime lltp; do
    for SEG in no yes; do    # repetitive low-complexity slime proteins: compare without and with the SEG filter
        tblastn -query "$Q/$SET.faa" -db "$OUT/assembly" -seg "$SEG" -evalue "$EVAL" -max_target_seqs 500 \
            -num_threads "$THREADS" -outfmt "$FMT" > "$OUT/$SET.tblastn_seg_$SEG.tsv"
    done
    blastp -query "$Q/$SET.faa" -db "$OUT/pep" -evalue "$EVAL" -max_target_seqs 500 -num_threads "$THREADS" \
        -outfmt "$FMT" > "$OUT/$SET.blastp.tsv"
done
hmmsearch --cut_ga --cpu "$THREADS" --domtblout "$OUT/lltp.hmmsearch.domtbl" "$Q/lltp.hmm" "$PEP" > /dev/null
# same columns as BLAST; one row per protein x model (domtbl repeats a model per domain); NA where not applicable
awk '!/^#/ {print $1 "\t" $4 "\t" $7 "\t" $8 "\tNA\tNA\t" $6 "\t" $3}' "$OUT/lltp.hmmsearch.domtbl" | sort -u \
    > "$OUT/lltp.hmmsearch.tsv"

# long table: one row per hit; protein IDs (TRINITY_..._i1.p1) mapped to their transcript; TPM per individual
for SET in slime lltp; do
    for f in "$OUT/$SET".*.tsv; do
        s=$(basename "$f" .tsv)
        sed "s/^/${s#"$SET".}\t/" "$f"    # prefix the search name
    done | awk -F'\t' -v OFS='\t' -v tpmf="$TPM" '
        BEGIN { while ((getline l < tpmf) > 0) { split(l, t, "\t"); a2[t[1]] = t[2]; a3[t[1]] = t[3] }
                print "transcript", "search", "subject", "query", "evalue", "bitscore", "pident", "aln_length", "query_len", "subject_len", "TPM_A2", "TPM_A3" }
        { tr = $2; sub(/\.p[0-9]+$/, "", tr)
          print tr, $1, $2, $3, $4, $5, $6, $7, $8, $9, a2[tr], a3[tr] }' |
        { IFS= read -r h; echo "$h"; sort -t$'\t' -k1,1 -k6,6gr; } > "$REP/07_homologs_$SET.tsv"
    [[ $(sed 1d "$REP/07_homologs_$SET.tsv" | wc -l) -eq $(cat "$OUT/$SET".*.tsv | wc -l) ]] ||
        { echo "ERROR: $SET report lost rows"; exit 1; }
    printf "== %s: %d hits on %d transcripts\n" "$SET" "$(($(wc -l < "$REP/07_homologs_$SET.tsv") - 1))" \
        "$(cut -f1 "$REP/07_homologs_$SET.tsv" | sed 1d | sort -u | wc -l)"
done
echo "[$(date '+%F %T')] End $STEP"
