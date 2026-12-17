#!/usr/bin/env bash
# =============================================================================
# Step:       08_lltp_dataset.sh
# Project:    onychophora-vitellogenin
# Purpose:    Build the LLTP sequence set for the vitellogenin trees: our LLTP proteins, LLTP loci in the
#             onychophoran genomes / TSA assemblies (miniprot), UniProt references (length >= 600 aa, CD-HIT 90% per
#             taxon); domains with hmmsearch --cut_ga; Tree A region = Vitellogenin_N start .. TPR_Vitellogenin end.
# Input:      results/06_transdecoder/Trinity.fasta.transdecoder.pep, results/07_homolog_search/lltp.hmmsearch.tsv,
#             data/ref/{queries/lltp.*, lltp_refs/, onychophora/} (04), docs/{lltp_reference_taxa,onychophora_datasets}.tsv
# Output:     results/08_lltp_dataset/{lltp_full.faa, treeA_region.faa, lltp_metadata.tsv}
# Environment: conda "onychophora-phylo" (envs/onychophora-phylo.yml)
# Usage:      bash scripts/08_lltp_dataset.sh [threads=32]
# Depends on: 04, 06, 07; 20 (optional: phase-2 LLTPs)
# Author:     Sergio Marchant        Date: 2026-11-10
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=08_lltp_dataset
THREADS=${1:-32}
PEP=results/06_transdecoder/Trinity.fasta.transdecoder.pep
HITS=results/07_homolog_search/lltp.hmmsearch.tsv
REF=data/ref
OUT=results/$STEP
W=$OUT/work
OURS="Onychophora|Peripatidae_sp_Andean"    # label of the Andean peripatid (undescribed species)
mkdir -p "$W" logs
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts) ]] || echo "WARNING: uncommitted changes in scripts/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-phylo
miniprot --version; { cd-hit -h 2>&1 || true; } | sed -n 1p    # cd-hit -h exits 1

# 1. our LLTP proteins: longest protein per Trinity gene with an LLTP N-terminal module (Vitellogenin_N or TPR)
awk -F'\t' '$2 == "Vitellogenin_N" || $2 == "TPR_Vitellogenin" {print $1}' "$HITS" | sort -u > "$W/ours.ids"
seqkit grep -f "$W/ours.ids" "$PEP" | seqkit sort -l -r |
    seqkit replace -p '^(TRINITY_(DN\d+_c\d+_g\d+)_i\d+\.p\d+).*' -r '$2' | seqkit rmdup -n | seqkit replace -p '^' -r "$OURS|" | seqkit replace -s -p '\*$' -r '' \
    > "$W/ours.faa"

# 2. onychophoran genomes / TSA: miniprot with our proteins + LLTP seeds (not the VgR P98163) as queries;
#    per target sequence keep the best-scoring alignment and every other one that does not overlap it
cat "$W/ours.faa" <(seqkit grep -v -r -p 'P98163' "$REF/queries/lltp.faa") > "$W/miniprot_queries.faa"
: > "$W/onychophora.faa"
tail -n +2 docs/onychophora_datasets.tsv | while IFS=$'\t' read -r ds _ taxon _; do
    tag="Onychophora|${taxon// /_}|$ds"
    [[ -s $W/$ds.paf ]] || { miniprot -t "$THREADS" --trans "$REF/onychophora/$ds.fna" "$W/miniprot_queries.faa" \
        > "$W/$ds.paf.tmp" 2> /dev/null && mv "$W/$ds.paf.tmp" "$W/$ds.paf"; }
    # one row per alignment (score, target, start, end, protein), best first, then greedy non-overlap per target
    awk -F'\t' -v OFS='\t' '/^##STA/ {print row, $2; next} {split($14, a, ":"); row = a[3] OFS $6 OFS $8 OFS $9}' \
        "$W/$ds.paf" | sort -t$'\t' -k1,1gr |
        awk -F'\t' -v tag="$tag" '
            { for (i = 1; i <= n; i++) if (t[i] == $2 && $3 < e[i] && $4 > b[i]) next
              n++; t[n] = $2; b[n] = $3; e[n] = $4
              print ">" tag ":" $2 ":" $3 "-" $4 "\n" $5 }' >> "$W/onychophora.faa"
done
seqkit replace -s -p '\*' -r 'X' "$W/onychophora.faa" | seqkit seq -m 100 > "$W/onychophora.clean.faa"
# 2b. LLTPs of the phase-2 public assemblies (step 20, same miniprot procedure and length filter)
P2=results/20_phase2_lltp/phase2.clean.faa
if [[ -s $P2 ]]; then cat "$P2" >> "$W/onychophora.clean.faa"; echo "phase-2 sequences added: $(grep -c '>' "$P2")"; fi

# 3. references: >= 600 aa, CD-HIT 90% per taxon, headers Group|Taxon|Accession
: > "$W/refs.faa"
tail -n +2 docs/lltp_reference_taxa.tsv | while IFS=$'\t' read -r group taxon _; do
    t=${taxon// /_}
    seqkit seq -m 600 "$REF/lltp_refs/$t.faa" > "$W/$t.faa"
    cd-hit -i "$W/$t.faa" -o "$W/$t.cdhit.faa" -c 0.9 -T 4 -M 4000 -d 0 > /dev/null
    seqkit replace -p '^\S+\|(\S+)\|\S+.*' -r "$group|$t|\$1" "$W/$t.cdhit.faa" >> "$W/refs.faa"
done

# 4. domains on every candidate; keep those with an LLTP domain (VWD alone is not diagnostic); Tree A region
cat "$W/ours.faa" "$W/onychophora.clean.faa" "$W/refs.faa" | seqkit rmdup -n > "$W/candidates.faa"
hmmsearch --cut_ga --cpu "$THREADS" --domtblout "$W/all.domtbl" "$REF/queries/lltp.hmm" "$W/candidates.faa" > /dev/null
awk '!/^#/ && $4 != "VWD" {print $1}' "$W/all.domtbl" | sort -u > "$W/lltp.ids"
seqkit grep -f "$W/lltp.ids" "$W/candidates.faa" > "$OUT/lltp_full.faa"
awk '!/^#/ {print $1 "\t" $4 "\t" $18 "\t" $19 "\t" $14}' "$W/all.domtbl" | grep -Fwf "$W/lltp.ids" |
    sort -k1,1 -k3,3n > "$W/domains.tsv"
awk -F'\t' '
    { if (!($1 SUBSEP $2 in sc) || $5 > sc[$1, $2]) { sc[$1, $2] = $5; b[$1, $2] = $3; e[$1, $2] = $4 }
      d[$1] = index("," d[$1] ",", "," $2 ",") ? d[$1] : (d[$1] ? d[$1] "," $2 : $2) }
    END { for (k in d) { n = k SUBSEP "Vitellogenin_N"; c = k SUBSEP "TPR_Vitellogenin"
          r = (n in b && c in e && e[c] > b[n]) ? b[n] "-" e[c] : "NA"
          print k "\t" d[k] "\t" r } }' "$W/domains.tsv" | sort > "$W/arch.tsv"
seqkit fx2tab -n -i -l "$OUT/lltp_full.faa" | sort > "$W/len.tsv"
{
    printf "id\tgroup\ttaxon\tsource\tlength\tdomains\ttreeA_region\n"
    join -t$'\t' -a1 -e NA -o 0,1.2,2.2,2.3 "$W/len.tsv" "$W/arch.tsv" |
        awk -F'\t' -v OFS='\t' '{split($1, h, "|"); print $1, h[1], h[2], h[3], $2, $3, $4}'
} > "$OUT/lltp_metadata.tsv"
awk -F'\t' 'NR > 1 && $7 != "NA" {split($7, r, "-"); print $1 "\t" r[1] "\t" r[2]}' "$OUT/lltp_metadata.tsv" |
    while IFS=$'\t' read -r id b e; do seqkit grep -n -p "$id" "$OUT/lltp_full.faa" | seqkit subseq -r "$b:$e"; done \
    > "$OUT/treeA_region.faa"

echo "sequences: $(grep -c '>' "$OUT/lltp_full.faa") total, $(grep -c '>' "$OUT/treeA_region.faa") with a Tree A region"
awk -F'\t' 'NR > 1 {n[$2]++; if ($7 != "NA") a[$2]++} END {for (g in n) print g "\t" n[g] "\t" a[g] + 0}' \
    "$OUT/lltp_metadata.tsv" | sort | column -t
awk -F'\t' 'NR == 1 || $2 == "Onychophora"' "$OUT/lltp_metadata.tsv" | column -t -s $'\t'
echo "[$(date '+%F %T')] End $STEP"
