#!/usr/bin/env bash
# =============================================================================
# Step:       03_trinity_assembly.sh
# Project:    onychophora-vitellogenin
# Purpose:    De novo reference transcriptome of A2 + A3 pooled with Trinity 2.15.2. With a test tag
#             (subset made by 02) it also checks library strandedness (examine_strand_specificity.pl).
# Input:      results/02_filter_reads[/<tag>]/ONI_A{2,3}_{1,2}.fq.gz
# Output:     results/03_trinity_assembly[/<tag>]/{Trinity.fasta, Trinity.longest.fasta, .gene_trans_map, ss_lib_type.txt}
# Environment: conda "onychophora-transcriptome-colombia" (envs/onychophora-transcriptome-colombia.yml)
# Usage:      bash scripts/03_trinity_assembly.sh [threads=32] [ss_lib_type=none|RF|FR] [tag, e.g. test_1000000]
# Depends on: 02_filter_reads
# Author:     Sergio Marchant        Date: 2026-11-09
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=03_trinity_assembly
THREADS=${1:-32}
SS=${2:-none}
TAG=${3:-}
READS=results/02_filter_reads${TAG:+/$TAG}
OUT=results/$STEP${TAG:+/$TAG}
mkdir -p "$OUT" logs
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD) | ss $SS | reads $READS"
[[ -z $(git status --porcelain -- scripts) ]] || echo "WARNING: uncommitted changes in scripts/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-transcriptome-colombia
Trinity --version | sed -n 1p

R=$PWD/$READS
printf "ONI\tONI_A2\t%s\t%s\nONI\tONI_A3\t%s\t%s\n" \
    "$R/ONI_A2_1.fq.gz" "$R/ONI_A2_2.fq.gz" "$R/ONI_A3_1.fq.gz" "$R/ONI_A3_2.fq.gz" > "$OUT/samples.txt"
SSOPT=()
[[ $SS != none ]] && SSOPT=(--SS_lib_type "$SS")
TRI=$OUT/trinity_out    # not --full_cleanup: Trinity resumes from its checkpoints if rerun
# bioconda ParaFly runs phase 2 serially (8 x sleep 1 = 8 s, 2026-11-09): GNU parallel instead; the joblog resumes
[[ -s $TRI.Trinity.fasta ]] || Trinity --seqType fq --samples_file "$OUT/samples.txt" "${SSOPT[@]}" \
    --CPU "$THREADS" --max_memory 200G --min_contig_length 200 --output "$TRI" \
    --grid_exec "parallel -j $THREADS --joblog $PWD/$TRI/phase2.joblog --resume -a"
cp "$TRI.Trinity.fasta" "$OUT/Trinity.fasta"    # Trinity 2.15 writes <output>.Trinity.fasta next to the dir
cp "$TRI.Trinity.fasta.gene_trans_map" "$OUT/Trinity.fasta.gene_trans_map"
echo "$SS" > "$OUT/ss_lib_type.txt"    # read by 05 (salmon) and 06 (TransDecoder -S)

UT=$(dirname "$(readlink -f "$(command -v Trinity)")")/util
"$UT/TrinityStats.pl" "$OUT/Trinity.fasta" > "$OUT/Trinity.stats.txt"
"$UT/misc/get_longest_isoform_seq_per_trinity_gene.pl" "$OUT/Trinity.fasta" > "$OUT/Trinity.longest.fasta"
cat "$OUT/Trinity.stats.txt"
seqkit stats -a "$OUT"/Trinity*.fasta

if [[ -n $TAG ]]; then    # strandedness on the subset: A2 reads mapped back to the unstranded test assembly
    bowtie2-build --threads "$THREADS" -q "$OUT/Trinity.fasta" "$OUT/Trinity"
    bowtie2 -p "$THREADS" --no-unal -x "$OUT/Trinity" -1 "$R/ONI_A2_1.fq.gz" -2 "$R/ONI_A2_2.fq.gz" |
        samtools sort -@ 4 -o "$OUT/A2.bam" -
    samtools index "$OUT/A2.bam"
    (cd "$OUT" && "$UT/misc/examine_strand_specificity.pl" A2.bam strand_check)
fi
echo "[$(date '+%F %T')] End $STEP"
