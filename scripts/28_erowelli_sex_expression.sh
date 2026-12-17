#!/usr/bin/env bash
# =============================================================================
# Step:       28_erowelli_sex_expression.sh
# Project:    onychophora-vitellogenin
# Purpose:    Vg expression in a yolk-producing onychophoran by sex: Euperipatoides rowelli whole-organism female
#             (SRR1946792) and male (SRR1946791) RNA-seq (i5K; ENA labels them WGS/GENOMIC, but 53% of a 200k-read
#             sample maps to the E. rowelli transcriptome and the study title is "RNAseq": RNA-seq, 2026-11-18).
#             salmon 1.10.3 against the E. rowelli TSA GKOI (best E. rowelli data set, contains the complete Vg);
#             TPM of the LLTP genes (step 08 coordinates) and of the hemocyanin-like contig (blastn of our Hc CDS),
#             with their rank among all transcripts.
# Input:      SRA runs (NCBI AWS mirror, to data/raw/public/), data/ref/onychophora/GKOI.fna, results/08_lltp_dataset/
# Output:     results/28_erowelli_sex_expression/, reports/28_erowelli_sex_expression.tsv
# Environment: conda "onychophora-transcriptome-colombia" (salmon 1.10.3, BLAST+)
# Usage:      bash scripts/28_erowelli_sex_expression.sh [threads=8]
# Depends on: 04, 08, 26
# Author:     Sergio Marchant        Date: 2026-11-18
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=28_erowelli_sex_expression
THREADS=${1:-8}
REF=data/ref/onychophora/GKOI.fna
RAW=data/raw/public
OUT=results/$STEP
mkdir -p "$OUT" "$RAW" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-transcriptome-colombia
salmon --version

# 1. reads: NCBI SRA open-data mirror on AWS (as step 15; ENA FTP ran at ~10 kB/s on 2026-11-18), validated,
#    fasterq-dump; FASTQ deleted after quantification
for r in SRR1946792 SRR1946791; do
    [[ -s $OUT/$r/quant.sf ]] && continue
    if [[ ! -s $RAW/${r}_1.fastq ]]; then
        [[ -s $RAW/$r.sra ]] || { curl -fsS --retry 5 --retry-all-errors -C - "https://sra-pub-run-odp.s3.amazonaws.com/sra/$r/$r" -o "$RAW/$r.sra.tmp" &&
            vdb-validate "$RAW/$r.sra.tmp" && mv "$RAW/$r.sra.tmp" "$RAW/$r.sra"; }
        fasterq-dump --split-3 --threads "$THREADS" --temp "$RAW" --outdir "$RAW" "$RAW/$r.sra"
        rm "$RAW/$r.sra"
    fi
done

# 2. salmon index + quant
[[ -s $OUT/index/info.json ]] || salmon index -t "$REF" -i "$OUT/index" -p "$THREADS" > "$OUT/index.log" 2>&1
for r in SRR1946792 SRR1946791; do
    [[ -s $OUT/$r/quant.sf ]] || salmon quant -i "$OUT/index" -l A -1 "$RAW/${r}_1.fastq" -2 "$RAW/${r}_2.fastq" \
        -p "$THREADS" --validateMappings -o "$OUT/$r" > "$OUT/$r.log" 2>&1
    grep -m1 'Mapping rate' "$OUT/$r/logs/salmon_quant.log" | sed "s/^/$r: /"
    rm -f "$RAW/${r}"_*.fastq "$RAW/${r}".fastq
done

# 3. genes of interest: LLTP contigs of E. rowelli GKOI (step 08) + the contig matching our hemocyanin CDS
grep -o 'GKOI01[0-9]*\.1' <(grep 'Euperipatoides_rowelli|GKOI' results/08_lltp_dataset/lltp_metadata.tsv) | sort -u > "$OUT/lltp_contigs.txt"
awk 'BEGIN{p=0} /^>/{p=($0 ~ /^>Peripatidae_sp_Andean/)} p' results/26_ortholog_cds/Hc.cds.fna > "$OUT/hc_query.fna"
blastn -query "$OUT/hc_query.fna" -subject "$REF" -outfmt '6 sseqid pident length' -max_hsps 1 -max_target_seqs 1 2>/dev/null | head -1 | cut -f1 > "$OUT/hc_contig.txt"
python3 - "$OUT" results/08_lltp_dataset/lltp_metadata.tsv > reports/${STEP}.tsv <<'PY'
import csv, sys
out, meta = sys.argv[1:3]
cls = {}
for r in csv.DictReader(open(meta), delimiter="\t"):
    if "Euperipatoides_rowelli|GKOI" in r["id"]:
        c = r["id"].split(":")[1]
        d = r["domains"]
        cls[c] = ("Vg" if "Vg_CTCK" in d else "MTP" if "MTP_lip_bd" in d else "apoLp" if "DUF1081" in d else "LLTP-other") + f" ({r['length']} aa)"
hc = open(f"{out}/hc_contig.txt").read().split()
for c in hc:
    cls[c] = "Hc (best blastn hit of our Hc CDS)"
tpm = {}
for r in ("SRR1946792", "SRR1946791"):
    rows = [l.rstrip("\n").split("\t") for l in list(open(f"{out}/{r}/quant.sf"))[1:]]
    order = sorted(rows, key=lambda x: -float(x[3]))
    rank = {x[0]: i + 1 for i, x in enumerate(order)}
    tpm[r] = {x[0]: (float(x[3]), rank[x[0]], len(order)) for x in rows}
print("contig\tclass\tTPM_female\trank_female\tTPM_male\trank_male\tfemale_to_male")
for c, k in sorted(cls.items(), key=lambda x: x[1]):
    f, m = tpm["SRR1946792"].get(c), tpm["SRR1946791"].get(c)
    if f and m:
        ratio = f"{(f[0] + 0.1) / (m[0] + 0.1):.1f}"
        print(f"{c}\t{k}\t{f[0]:.1f}\t{f[1]}/{f[2]}\t{m[0]:.1f}\t{m[1]}/{m[2]}\t{ratio}")
PY
column -t -s$'\t' reports/${STEP}.tsv
echo "[$(date '+%F %T')] End $STEP"
