#!/usr/bin/env bash
# =============================================================================
# Step:       25_hemocyanin_tree.sh
# Project:    onychophora-vitellogenin
# Purpose:    Orthology of onychophoran hemocyanin: arthropod hemocyanin superfamily tree (type-3 copper
#             proteins: hemocyanins, phenoloxidases, hexamerins, pseudo-hemocyanins), built as the LLTP tree:
#             UniProt references with Pfam Hemocyanin_M (PF00372) from the 27 reference taxa (>= 400 aa, CD-HIT 90% per
#             taxon); our proteins with Hemocyanin_M (TransDecoder, longest per gene); other onychophorans (best data
#             set per species of step 24) located with miniprot using our proteins; Hemocyanin_N/M/C domains by
#             hmmsearch --cut_ga; MAFFT L-INS-i, ClipKIT smart-gap, IQ-TREE 3 (MFP, UFBoot 1000, SH-aLRT 1000).
# Input:      results/06_transdecoder/, reports/24_busco_species_tree.tsv, docs/species_tree_datasets.tsv,
#             docs/lltp_reference_taxa.tsv, data/ref/Pfam-A.hmm
# Output:     results/25_hemocyanin_tree/, reports/25_hemocyanin_onychophora.tsv
# Environment: conda "onychophora-phylo"
# Usage:      bash scripts/25_hemocyanin_tree.sh [threads=16]
# Depends on: 04, 06, 15, 24
# Author:     Sergio Marchant        Date: 2026-11-15
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=25_hemocyanin_tree
THREADS=${1:-16}
OUT=results/$STEP; W=$OUT/work
mkdir -p "$W/refs" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-phylo

# 1. Pfam models
[[ -s $W/hcy.hmm ]] || { hmmfetch data/ref/Pfam-A.hmm Hemocyanin_N > "$W/hcy.hmm"; hmmfetch data/ref/Pfam-A.hmm Hemocyanin_M >> "$W/hcy.hmm"
    hmmfetch data/ref/Pfam-A.hmm Hemocyanin_C >> "$W/hcy.hmm"; }

# 2. references by domain, one FASTA per taxon (atomic downloads)
tail -n +2 docs/lltp_reference_taxa.tsv | while IFS=$'\t' read -r group taxon taxid; do
    f=$W/refs/${taxon// /_}.faa
    [[ -s $f ]] || { curl -fsS --retry 3 "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=%28organism_id%3A${taxid}%29%20AND%20%28xref%3Apfam-PF00372%29" > "$f.tmp" && mv "$f.tmp" "$f"; }
done
: > "$W/refs.faa"
tail -n +2 docs/lltp_reference_taxa.tsv | while IFS=$'\t' read -r group taxon _; do
    t=${taxon// /_}
    [[ -s $W/refs/$t.faa ]] || continue
    seqkit seq -m 400 "$W/refs/$t.faa" > "$W/refs/$t.m400.faa"
    [[ -s $W/refs/$t.m400.faa ]] || continue
    cd-hit -i "$W/refs/$t.m400.faa" -o "$W/refs/$t.cdhit.faa" -c 0.9 -T 4 -M 4000 -d 0 > /dev/null
    seqkit replace -p '^\S+\|(\S+)\|\S+ (.*?) OS=.*' -r "$group|$t|\$1|\$2" "$W/refs/$t.cdhit.faa" | sed 's/ /_/g' >> "$W/refs.faa"
done

# published onychophoran hemocyanins as labelled references (Epiperipatus sp., Kusche et al. 2002; Peripatopsis sedgwicki)
[[ -s $W/published.faa ]] || { curl -fsS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=CAD12808.1,CCC55784.1&rettype=fasta" |
    sed -E 's/^>(\S+) hemocyanin \[(\S+) (\S+).*/>Onychophora|PUBLISHED_\2_\3_hemocyanin|\1/' > "$W/published.faa.tmp" && mv "$W/published.faa.tmp" "$W/published.faa"; }
cat "$W/published.faa" >> "$W/refs.faa"

# 3. ours: longest protein per gene with Hemocyanin_M
PEP=results/06_transdecoder/Trinity.fasta.transdecoder.pep
[[ -s $W/ours_hmm.tbl ]] || hmmsearch --cut_ga --cpu "$THREADS" --tblout "$W/ours_hmm.tbl" "$W/hcy.hmm" "$PEP" > /dev/null
awk '!/^#/ && $3 == "Hemocyanin_M" {print $1}' "$W/ours_hmm.tbl" | sort -u > "$W/ours.ids"
seqkit grep -f "$W/ours.ids" "$PEP" | seqkit sort -l -r | seqkit replace -s -p '\*$' -r '' |
    seqkit replace -p '^TRINITY_(DN\d+_c\d+_g\d+)_i\d+\.p\d+.*' -r 'Onychophora|Peripatidae_sp_Andean|$1' | seqkit rmdup -n |
    seqkit seq -m 300 > "$W/ours.faa"
echo "our hemocyanin-superfamily genes: $(grep -c '>' "$W/ours.faa")"

# 4. other onychophorans: best data set per species (step 24), miniprot with our proteins, greedy non-overlap per target
: > "$W/onychophora.faa"
python3 - <<'PY' > "$W/datasets.tsv"
import csv
sel = {r["taxon"]: r["dataset"] for r in csv.DictReader(open("reports/24_busco_species_tree.tsv"), delimiter="\t")}
src = {r["dataset"]: r["source"] for r in csv.DictReader(open("docs/species_tree_datasets.tsv"), delimiter="\t")}
for taxon, ds in sel.items():
    if src[ds] == "ours":
        continue
    path = {"tsa": f"data/ref/onychophora/{ds}.fna", "genome": f"data/ref/onychophora/{ds}.fna",
            "phase2": f"results/15_public_rnaseq/{ds}.fna"}[src[ds]]
    print(f"{taxon.replace(' ', '_').replace('.', '')}\t{ds}\t{path}")
PY
while IFS=$'\t' read -r taxon ds path; do
    [[ -s $W/$ds.paf ]] || { miniprot -t "$THREADS" --trans "$path" "$W/ours.faa" > "$W/$ds.paf.tmp" 2> /dev/null && mv "$W/$ds.paf.tmp" "$W/$ds.paf"; }
    awk -F'\t' -v OFS='\t' '/^##STA/ {print row, $2; next} {split($14, a, ":"); row = a[3] OFS $6 OFS $8 OFS $9}' "$W/$ds.paf" |
        sort -t$'\t' -k1,1gr |
        awk -F'\t' -v tag="Onychophora|$taxon|$ds" '
            { for (i = 1; i <= n; i++) if (t[i] == $2 && $3 < e[i] && $4 > b[i]) next
              n++; t[n] = $2; b[n] = $3; e[n] = $4
              print ">" tag ":" $2 ":" $3 "-" $4 "\n" $5 }' >> "$W/onychophora.faa"
done < "$W/datasets.tsv"
seqkit replace -s -p '\*' -r 'X' "$W/onychophora.faa" | seqkit seq -m 300 > "$W/onychophora.clean.faa"

# 5. keep sequences with Hemocyanin_M; domain table
cat "$W/ours.faa" "$W/onychophora.clean.faa" "$W/refs.faa" | seqkit rmdup -n > "$W/candidates.faa"
hmmsearch --cut_ga --cpu "$THREADS" --domtblout "$W/all.domtbl" "$W/hcy.hmm" "$W/candidates.faa" > /dev/null
awk '!/^#/ && $4 == "Hemocyanin_M" {print $1}' "$W/all.domtbl" | sort -u > "$W/keep.ids"
seqkit grep -f "$W/keep.ids" "$W/candidates.faa" > "$OUT/hcy.faa"
awk '!/^#/ {print $1 "\t" $4}' "$W/all.domtbl" | sort -u | awk -F'\t' '{d[$1] = d[$1] ? d[$1] "," $2 : $2} END {for (k in d) print k "\t" d[k]}' |
    sort > "$OUT/domains.tsv"
echo "sequences: $(grep -c '>' "$OUT/hcy.faa") (onychophoran: $(grep -c '>Onychophora' "$OUT/hcy.faa"))"

# 6. tree (safe names for IQ-TREE)
seqkit replace -p '[|:]' -r '_' "$OUT/hcy.faa" | seqkit replace -p '[^A-Za-z0-9_.-]' -r '' > "$W/hcy.safe.faa"
mafft --localpair --maxiterate 1000 --thread "$THREADS" --quiet "$W/hcy.safe.faa" > "$OUT/hcy.aln.faa"
clipkit "$OUT/hcy.aln.faa" -m smart-gap -o "$OUT/hcy.trim.faa" > /dev/null
iqtree3 -s "$OUT/hcy.trim.faa" -m MFP -B 1000 -alrt 1000 -T "$THREADS" --prefix "$OUT/iqtree" -redo --quiet
grep '>Onychophora' "$OUT/hcy.faa" | sed 's/>//' | while read -r id; do
    printf "%s\t%s\t%s\n" "$id" "$(seqkit grep -n -p "$id" "$OUT/hcy.faa" | seqkit fx2tab -n -l | cut -f2)" \
        "$(awk -F'\t' -v k="$id" '$1 == k {print $2}' "$OUT/domains.tsv")"
done > reports/25_hemocyanin_onychophora.tsv
column -t -s$'\t' reports/25_hemocyanin_onychophora.tsv | cut -c1-160
echo "[$(date '+%F %T')] End $STEP"
