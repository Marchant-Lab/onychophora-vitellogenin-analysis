#!/usr/bin/env bash
# =============================================================================
# Step:       15_public_rnaseq_assembly.sh
# Project:    onychophora-vitellogenin
# Purpose:    assemble public onychophoran RNA-seq (docs/phase2_rnaseq.tsv) one run at a time:
#             SRA download (NCBI AWS open-data mirror, ~12x faster than ENA here), fasterq-dump, fastp (defaults,
#             paired), Trinity 2.15.2 unstranded (strandedness of public
#             libraries unknown); PacBio Iso-Seq reads are used directly as transcripts. Only the final FASTA is
#             kept per run; reads and Trinity work files are deleted to save disk.
# Input:      docs/phase2_rnaseq.tsv
# Output:     results/15_public_rnaseq/<run>.fna, reports/15_public_rnaseq_summary.tsv
# Environment: conda "onychophora-transcriptome-colombia" (envs/onychophora-transcriptome-colombia.yml)
# Usage:      bash scripts/15_public_rnaseq_assembly.sh [threads=32]
# Depends on: —
# Author:     Sergio Marchant        Date: 2026-11-11
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=15_public_rnaseq
THREADS=${1:-32}
OUT=results/$STEP
mkdir -p "$OUT" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-transcriptome-colombia
Trinity --version | sed -n 1p; fastp --version 2>&1

# .sra from the NCBI open-data mirror, downloaded to .tmp then validated and moved
fetch_sra() {
    [[ -s $2 ]] && return 0
    # transient "Empty reply from server" seen 2026-11-11: retry on any error and resume the partial file
    curl -fsS --retry 5 --retry-all-errors -C - "https://sra-pub-run-odp.s3.amazonaws.com/sra/$1/$1" -o "$2.tmp" || return 1
    vdb-validate "$2.tmp" || return 1
    mv "$2.tmp" "$2"
}

tail -n +2 docs/phase2_rnaseq.tsv | while IFS=$'\t' read -r run platform taxon _; do
    fna=$OUT/$run.fna
    [[ -s $fna ]] && { echo "$run done"; continue; }
    W=$OUT/work_$run
    mkdir -p "$W"
    echo "[$(date '+%F %T')] $run ($taxon, $platform)"
    # fastp writes its JSON last: if present, the reads are ready and an interrupted run resumes at Trinity
    if [[ ! -s $W/fastp.json ]]; then
        fetch_sra "$run" "$W/$run.sra"
        fasterq-dump --split-3 --threads 16 --temp "$W" --outdir "$W" "$W/$run.sra"
        rm "$W/$run.sra"
    fi
    if [[ $platform == pacbio ]]; then
        seqkit fq2fa "$W/$run.fastq" | seqkit seq -m 200 > "$fna.tmp"
    else
        [[ -s $W/fastp.json ]] || fastp -i "$W/${run}_1.fastq" -I "$W/${run}_2.fastq" -o "$W/r1.fq.gz" \
            -O "$W/r2.fq.gz" -w 16 -j "$W/fastp.json" -h /dev/null
        rm -f "$W"/*.fastq    # raw reads are not needed by Trinity; frees ~20 GB per run
        Trinity --seqType fq --left "$W/r1.fq.gz" --right "$W/r2.fq.gz" --CPU "$THREADS" --max_memory 200G \
            --min_contig_length 200 --output "$W/trinity_out" \
            --grid_exec "parallel -j $THREADS --joblog $PWD/$W/trinity_out/phase2.joblog --resume -a" > "$W/trinity.log" 2>&1
        cp "$W/trinity_out.Trinity.fasta" "$fna.tmp"    # Trinity 2.15 writes <output>.Trinity.fasta
    fi
    mv "$fna.tmp" "$fna"
    rm -rf "$W"
done

{
    printf "run\ttaxon\tsequences\tbases\tN50\n"
    tail -n +2 docs/phase2_rnaseq.tsv | while IFS=$'\t' read -r run _ taxon _; do
        seqkit stats -a -T "$OUT/$run.fna" | awk -F'\t' -v r="$run" -v t="$taxon" 'NR == 2 {print r "\t" t "\t" $4 "\t" $5 "\t" $13}'
    done
} > reports/${STEP}_summary.tsv
column -t -s $'\t' reports/${STEP}_summary.tsv
echo "[$(date '+%F %T')] End $STEP"
