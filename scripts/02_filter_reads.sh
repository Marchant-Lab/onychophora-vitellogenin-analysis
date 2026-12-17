#!/usr/bin/env bash
# =============================================================================
# Step:       02_filter_reads.sh
# Project:    onychophora-vitellogenin
# Purpose:    Drop read pairs that Rcorrector flagged unfixable and strip its header tags.
# Input:      $RAW_DIR/ONI_A{2,3}.TRIM_{1,2}P.cor.fq.gz: Trimmomatic + Rcorrector output, deposited in NCBI SRA as
#             SRR37786084 (A2) and SRR37786083 (A3); RAW_DIR defaults to data/raw/rnaseq (MD5 checked
#             against $RAW_DIR/../md5sums.txt when present)
# Output:     results/02_filter_reads/ONI_A{2,3}_{1,2}.fq.gz, reports/02_filter_reads_summary.tsv
# Environment: none (coreutils, awk, pigz)
# Usage:      [RAW_DIR=dir] bash scripts/02_filter_reads.sh [threads=16] [max_pairs=0 (all; >0 = test subset)]
# Depends on: —
# Author:     Sergio Marchant        Date: 2026-11-09
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=02_filter_reads
THREADS=${1:-16}
MAX=${2:-0}
RAW=${RAW_DIR:-data/raw/rnaseq}
OUT=results/$STEP
[[ $MAX -gt 0 ]] && OUT=$OUT/test_$MAX
mkdir -p "$OUT" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD) | max_pairs $MAX"
[[ -z $(git status --porcelain -- scripts) ]] || echo "WARNING: uncommitted changes in scripts/"

if [[ $MAX -eq 0 && -s $RAW/../md5sums.txt ]]; then (cd "$RAW" && md5sum -c ../md5sums.txt); fi
[[ $MAX -gt 0 ]] && set +o pipefail    # head closes the pipe early in test mode (SIGPIPE upstream is expected)

SUM=reports/${STEP}_summary.tsv
[[ $MAX -gt 0 ]] && SUM=$OUT/summary.tsv
printf "library\tpairs_in\tpairs_unfixable\tpairs_out\n" > "$SUM"
for LIB in ONI_A2 ONI_A3; do
    # one pair per line (8 tab fields); keep only "@name 1:N:0:index" of each header
    paste <(zcat "$RAW/$LIB.TRIM_1P.cor.fq.gz" | paste - - - -) <(zcat "$RAW/$LIB.TRIM_2P.cor.fq.gz" | paste - - - -) |
        { if [[ $MAX -gt 0 ]]; then head -n "$MAX"; else cat; fi; } |
        awk -F'\t' -v r1="$OUT/${LIB}_1.fq" -v r2="$OUT/${LIB}_2.fq" -v lib="$LIB" -v sum="$SUM" '
            { n++
              split($1, a, " "); split($5, b, " ")
              if (a[1] != b[1]) { print "ERROR: mates out of sync at pair " n > "/dev/stderr"; exit 1 }
              if ($1 ~ /unfixable_error/ || $5 ~ /unfixable_error/) { bad++; next }
              print a[1] " " a[2] "\n" $2 "\n+\n" $4 > r1
              print b[1] " " b[2] "\n" $6 "\n+\n" $8 > r2 }
            END { printf "%s\t%d\t%d\t%d\n", lib, n, bad, n - bad >> sum }'
    pigz -f -p "$THREADS" "$OUT/${LIB}_1.fq" "$OUT/${LIB}_2.fq"
done
column -t "$SUM"
echo "[$(date '+%F %T')] End $STEP"
