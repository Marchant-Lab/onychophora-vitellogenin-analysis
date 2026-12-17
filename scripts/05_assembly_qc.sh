#!/usr/bin/env bash
# =============================================================================
# Step:       05_assembly_qc.sh
# Project:    onychophora-vitellogenin
# Purpose:    Assembly QC and quantification: salmon per individual (TPM and % reads mapped), ExN50,
#             BUSCO 6.1.0 (metazoa, arthropoda; odb12 and odb10) on the longest isoform per gene.
# Input:      results/03_trinity_assembly[/<tag>]/, results/02_filter_reads/ (always the full filtered reads),
#             data/ref/busco_downloads/ (04)
# Output:     results/05_assembly_qc[/<tag>]/, reports/05_assembly_qc_summary.tsv (tag: in the output dir)
# Environment: conda "onychophora-transcriptome-colombia" and "onychophora-busco" (envs/)
# Usage:      bash scripts/05_assembly_qc.sh [threads=32] [tag, e.g. test_1000000]
# Depends on: 03_trinity_assembly, 04_download_references
# Author:     Sergio Marchant        Date: 2026-11-09
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=05_assembly_qc
THREADS=${1:-32}
TAG=${2:-}
ASM=$PWD/results/03_trinity_assembly${TAG:+/$TAG}    # absolute: Trinity's util scripts run inside $OUT
READS=$PWD/results/02_filter_reads
OUT=results/$STEP${TAG:+/$TAG}
SUM=reports/${STEP}_summary.tsv
[[ -n $TAG ]] && SUM=$OUT/summary.tsv
LINEAGES="metazoa_odb12 arthropoda_odb12 metazoa_odb10 arthropoda_odb10"
mkdir -p "$OUT" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD) | assembly $ASM"
[[ -z $(git status --porcelain -- scripts) ]] || echo "WARNING: uncommitted changes in scripts/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-transcriptome-colombia
salmon --version
UT=$(dirname "$(readlink -f "$(command -v Trinity)")")/util

# 1. salmon per individual -> TPM matrix (used by 07), % mapped, ExN50
printf "ONI\tONI_A2\t%s\t%s\nONI\tONI_A3\t%s\t%s\n" "$READS/ONI_A2_1.fq.gz" "$READS/ONI_A2_2.fq.gz" \
    "$READS/ONI_A3_1.fq.gz" "$READS/ONI_A3_2.fq.gz" > "$OUT/samples.txt"
SS=$(cat "$ASM/ss_lib_type.txt")
SSOPT=()
[[ $SS != none ]] && SSOPT=(--SS_lib_type "$SS")
if [[ ! -s $OUT/salmon.isoform.TPM.not_cross_norm ]]; then
    (cd "$OUT" && "$UT/align_and_estimate_abundance.pl" --transcripts "$ASM/Trinity.fasta" --seqType fq \
        --samples_file samples.txt "${SSOPT[@]}" --est_method salmon --gene_trans_map "$ASM/Trinity.fasta.gene_trans_map" \
        --prep_reference --thread_count "$THREADS" &&
     "$UT/abundance_estimates_to_matrix.pl" --est_method salmon --out_prefix salmon --name_sample_by_basedir \
        --gene_trans_map "$ASM/Trinity.fasta.gene_trans_map" ONI_A2/quant.sf ONI_A3/quant.sf)
fi
(cd "$OUT" && "$UT/misc/contig_ExN50_statistic.pl" salmon.isoform.TPM.not_cross_norm "$ASM/Trinity.fasta" > ExN50.stats)    # writes helper files in cwd
grep -E '^(#|E90)' "$OUT/ExN50.stats" || true

# 2. BUSCO on the longest isoform per gene (absolute lineage path: BUSCO symlinks refseq_db.faa into tmp/)
conda activate onychophora-busco
busco --version
for L in $LINEAGES; do
    [[ -s $OUT/busco_$L/short_summary.specific.$L.busco_$L.txt ]] ||
        busco -i "$ASM/Trinity.longest.fasta" -m transcriptome -l "$PWD/data/ref/busco_downloads/lineages/$L" \
            --offline -c "$THREADS" --out_path "$OUT" -o "busco_$L" -f
done

# 3. one table: Trinity counts and N50s, % reads mapped per individual, BUSCO per lineage
{
    printf "metric\tvalue\n"
    awk -F'\t' '/^Total trinity .genes/ {print "trinity_genes\t" $2}
                /^Total trinity transcripts/ {print "trinity_transcripts\t" $2}
                /Contig N50:/ {split($0, a, ": "); print (++n == 1 ? "N50_all_isoforms" : "N50_longest_isoform") "\t" a[2]}' \
        "$ASM/Trinity.stats.txt"
    for LIB in ONI_A2 ONI_A3; do
        printf "%s_percent_mapped\t%s\n" "$LIB" "$(grep -o '"percent_mapped": [0-9.]*' "$OUT/$LIB/aux_info/meta_info.json" | cut -d' ' -f2)"
    done
    for L in $LINEAGES; do
        printf "BUSCO_%s\t%s\n" "$L" "$(grep -m1 'C:' "$OUT/busco_$L/short_summary.specific.$L.busco_$L.txt" | tr -d ' \t')"
    done
} > "$SUM"
column -t -s $'\t' "$SUM"
echo "[$(date '+%F %T')] End $STEP"
