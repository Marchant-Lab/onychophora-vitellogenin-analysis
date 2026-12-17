#!/usr/bin/env bash
# =============================================================================
# Step:       22_fcs_decontamination.sh
# Project:    onychophora-vitellogenin
# Purpose:    Contamination screening of the Trinity assembly before TSA submission with NCBI FCS:
#             FCS-adaptor (eukaryotic vector/adaptor screen) and FCS-GX (cross-species contamination, our taxid
#             2603755, the NCBI Taxonomy ID under which the Andean peripatid is registered), then `fcs.py clean`: all flags (gx_clean) and, for TSA,
#             non-animal flags only (tsa_clean).
#             Checks that none of the genes analysed in the article (Tables 2-3) is flagged.
#             "setup" downloads the Singularity images and the FCS-GX database (~499 GB) to a data disk;
#             "run" screens the assembly.
# Input:      results/03_trinity_assembly/Trinity.fasta (03)
# Output:     results/22_fcs/, reports/22_fcs_summary.tsv; database in $FCS_DB (symlink data/ref/fcs_gx_db)
# Environment: Singularity/Apptainer (system), images fcs-gx.sif + fcs-adaptor.sif (NCBI FCS 0.5.5)
# Usage:      bash scripts/22_fcs_decontamination.sh setup | run [threads=32]
# Depends on: 03
# Author:     Sergio Marchant        Date: 2026-11-14
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=22_fcs
MODE=${1:?usage: setup | run [threads]}
THREADS=${2:-32}
TAXID=2603755                     # NCBI Taxonomy ID of the Andean peripatid (undescribed species)
FCS_VER=0.5.5
FCS_DB=${FCS_DB:-/path/to/fcs_gx_db}     # 2.2 TB free on 2026-11-14; own folder, outside the repository
REL=https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/FCS/releases/$FCS_VER
MFT=https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/FCS/database/latest/all.manifest
IMG=data/ref/fcs_images
OUT=results/$STEP
mkdir -p "$OUT" "$IMG" logs reports
exec > >(tee -a "logs/${STEP}_${MODE}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP $MODE | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
singularity --version

fetch() { [[ -s $2 ]] || { curl -fsSL --retry 5 -o "$2.tmp" "$1" && mv "$2.tmp" "$2"; }; }
fetch "$REL/fcs-gx.sif" "$IMG/fcs-gx.sif"
fetch "$REL/fcs-adaptor.sif" "$IMG/fcs-adaptor.sif"
fetch "https://raw.githubusercontent.com/ncbi/fcs/v$FCS_VER/dist/fcs.py" "$IMG/fcs.py"
FCS="python3 $IMG/fcs.py --image $IMG/fcs-gx.sif"

if [[ $MODE == setup ]]; then
    mkdir -p "$FCS_DB"
    ln -sfn "$FCS_DB" data/ref/fcs_gx_db
    # resumable; files are checked against the manifest md5
    $FCS db get --mft "$MFT" --dir "$FCS_DB/gxdb"
    $FCS db check --mft "$MFT" --dir "$FCS_DB/gxdb"
    du -sh "$FCS_DB/gxdb"
    echo "[$(date '+%F %T')] End $STEP setup"
    exit 0
fi

ASM=results/03_trinity_assembly/Trinity.fasta
# 1. adaptors / vectors (eukaryote mode)
mkdir -p "$OUT/adaptor"
[[ -s $OUT/adaptor/fcs_adaptor_report.txt ]] || singularity exec "$IMG/fcs-adaptor.sif" /app/fcs/bin/av_screen_x -o "$PWD/$OUT/adaptor" --euk "$PWD/$ASM"
# 2. cross-species contamination; the database is memory-mapped from disk (499 GB does not fit in /dev/shm)
export GX_NUM_CORES=$THREADS
ls "$OUT"/gx/*.fcs_gx_report.txt > /dev/null 2>&1 || $FCS screen genome --fasta "$ASM" --out-dir "$OUT/gx" --gx-db "$FCS_DB/gxdb/all" --tax-id $TAXID
REPORT=$(ls "$OUT"/gx/*.fcs_gx_report.txt)
# 3. clean: drop EXCLUDE and trim TRIM transcripts
$FCS clean genome --input "$ASM" --action-report "$REPORT" --output "$OUT/Trinity.gx_clean.fasta" \
    --contam-fasta-out "$OUT/contaminants.fasta"
# 4. TSA version: drop only non-animal contaminants. The 2023 GX database has no
#    onychophoran genome and treats the query as "anml:worms", so conserved onychophoran genes are flagged as
#    insects, molluscs, fishes...; those are expressed in both animals, unlike the microsporidians (A2 only)
awk -F'\t' '/^#/ || $6 !~ /^anml:/' "$REPORT" > "$OUT/gx_report.nonanimal.txt"
$FCS clean genome --input "$ASM" --action-report "$OUT/gx_report.nonanimal.txt" --output "$OUT/Trinity.tsa_clean.fasta" \
    --contam-fasta-out "$OUT/contaminants.nonanimal.fasta"
python3 - "$REPORT" "$OUT/adaptor/fcs_adaptor_report.txt" > reports/${STEP}_summary.tsv <<'PY'
import collections, sys
gx, ad = sys.argv[1:3]
act, tax, flag = collections.Counter(), collections.Counter(), set()
for l in open(gx):
    if l.startswith("#"):
        continue
    f = l.rstrip("\n").split("\t")
    act[f[4]] += 1; tax[f"{f[5]} | {f[6]}"] += 1; flag.add(f[0])
nad = sum(1 for l in open(ad) if not l.startswith("#"))
genes = {"Vg": "TRINITY_DN206_c0_g1", "MTP": "TRINITY_DN386_c0_g1", "apoLp": "TRINITY_DN1190_c0_g1",
         "apoLp-2": "TRINITY_DN566_c0_g2", "VgR-like": "TRINITY_DN5394_c0_g1", "PH1-like": "TRINITY_DN29_c0_g1",
         "PH2-like": "TRINITY_DN3942_c0_g1", "PM2-like": "TRINITY_DN56_c0_g1", "PM1-like": "TRINITY_DN5_c0_g1"}
print("item\tvalue")
for a, n in act.most_common():
    print(f"GX action {a}\t{n} transcripts")
for t, n in tax.most_common(15):
    print(f"GX contaminant (division | top taxon) {t}\t{n}")
print(f"adaptor/vector hits\t{nad}")
for g, n in genes.items():
    hit = sorted(x for x in flag if x.startswith(n + "_"))
    print(f"article gene {g} ({n}) flagged\t{','.join(hit) or 'no'}")
PY
column -t -s$'\t' reports/${STEP}_summary.tsv
grep -c '>' "$ASM" "$OUT/Trinity.gx_clean.fasta" "$OUT/Trinity.tsa_clean.fasta"
echo "[$(date '+%F %T')] End $STEP run"
