#!/usr/bin/env bash
# =============================================================================
# Step:       04_download_references.sh
# Project:    onychophora-vitellogenin
# Purpose:    Download every external reference once, atomically (.tmp then mv), with release info:
#             Swiss-Prot, Pfam-A, BUSCO lineages, and the homolog queries of docs/homolog_queries.tsv
#             (slime proteins; vitellogenin/LLTP proteins and Pfam HMMs); for the LLTP trees the
#             UniProt LLTP proteins of docs/lltp_reference_taxa.tsv and the onychophoran genomes / TSA assemblies of
#             docs/onychophora_datasets.tsv.
# Input:      docs/homolog_queries.tsv, docs/lltp_reference_taxa.tsv, docs/onychophora_datasets.tsv
# Output:     data/ref/{uniprot_sprot.fasta, Pfam-A.hmm, busco_downloads/, queries/, lltp_refs/, onychophora/, structures/}
# Environment: conda "onychophora-transcriptome-colombia", "onychophora-busco", "onychophora-phylo" (envs/)
# Usage:      bash scripts/04_download_references.sh
# Depends on: —
# Author:     Sergio Marchant        Date: 2026-11-10
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=04_download_references
REF=data/ref
Q=$REF/queries
TSV=docs/homolog_queries.tsv
LINEAGES="metazoa_odb12 arthropoda_odb12 metazoa_odb10 arthropoda_odb10"
UNIPROT=https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete
PFAM=https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release
mkdir -p "$Q" logs
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"

# fetch URL DEST [gunzip]: an interrupted or failed download never leaves DEST behind
fetch() {
    [[ -s $2 ]] && return 0
    # explicit || return: set -e does not apply inside a function called from an && / || list
    # generic browser-like agent: AlphaFold DB answers 403 to curl's default one (2026-11-11)
    local c=(curl -fsS --retry 3 -A "Mozilla/5.0 (compatible; bioinformatics-pipeline)")
    if [[ ${3:-} == gunzip ]]; then "${c[@]}" "$1" | gunzip > "$2.tmp" || return 1
    else "${c[@]}" "$1" > "$2.tmp" || return 1; fi
    mv "$2.tmp" "$2"
}
ids() { awk -F'\t' -v s="$1" -v src="$2" 'NR > 1 && $1 == s && $2 == src {print $3}' "$TSV"; }

fetch "$UNIPROT/uniprot_sprot.fasta.gz" "$REF/uniprot_sprot.fasta" gunzip
fetch "$UNIPROT/reldate.txt" "$REF/uniprot_sprot.reldate.txt"
fetch "$PFAM/Pfam-A.hmm.gz" "$REF/Pfam-A.hmm" gunzip
fetch "$PFAM/relnotes.txt" "$REF/Pfam-A.relnotes.txt"

fetch "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=fasta&retmode=text&id=$(ids slime ncbi_protein | paste -sd,)" "$Q/slime.faa"
for u in $(ids lltp uniprot); do fetch "https://rest.uniprot.org/uniprotkb/$u.fasta" "$Q/lltp.$u.faa"; done
cat $(ids lltp uniprot | sed "s#^#$Q/lltp.#; s#\$#.faa#") > "$Q/lltp.faa"
for p in $(ids lltp pfam); do fetch "https://www.ebi.ac.uk/interpro/api/entry/pfam/$p?annotation=hmm" "$Q/lltp.$p.hmm" gunzip; done
cat $(ids lltp pfam | sed "s#^#$Q/lltp.#; s#\$#.hmm#") > "$Q/lltp.hmm"

# LLTP references by Pfam domain (not by name), one FASTA per taxon
mkdir -p "$REF/lltp_refs" "$REF/onychophora"
LLTP_PFAM="xref:pfam-PF29934 OR xref:pfam-PF01347 OR xref:pfam-PF09172 OR xref:pfam-PF06448 OR xref:pfam-PF19444"
tail -n +2 docs/lltp_reference_taxa.tsv | while IFS=$'\t' read -r _ taxon taxid; do
    fetch "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=$(python3 -c 'import sys, urllib.parse; print(urllib.parse.quote(sys.argv[1]))' "(organism_id:$taxid) AND ($LLTP_PFAM)")" \
        "$REF/lltp_refs/${taxon// /_}.faa"
done
# reference Vg structures: AlphaFold DB Apis mellifera Vg, lamprey lipovitellin crystal structure
mkdir -p "$REF/structures"
fetch https://alphafold.ebi.ac.uk/files/AF-Q868N5-F1-model_v6.pdb "$REF/structures/AF-Q868N5-F1-model_v6.pdb"
fetch https://files.rcsb.org/download/1LSH.pdb "$REF/structures/1LSH.pdb"
# onychophoran TSA assemblies (NCBI trace servers wgs01-04) and genomes (NCBI datasets)
for tsa in $(awk -F'\t' 'NR > 1 && $2 == "tsa" {print $1}' docs/onychophora_datasets.tsv); do
    d=$REF/onychophora/$tsa.fna
    for w in wgs04 wgs03 wgs02 wgs01; do
        fetch "https://sra-download.ncbi.nlm.nih.gov/traces/$w/wgs_aux/${tsa:0:2}/${tsa:2:2}/${tsa}01/${tsa}01.1.fsa_nt.gz" "$d" gunzip 2>/dev/null && break
        rm -f "$d.tmp"
    done
    [[ -s $d ]] || { echo "ERROR: TSA $tsa not found"; exit 1; }
done
# onychophoran mitogenomes (GenBank, 10-20 kb): baits and comparison set for the ONT mitogenome
EU=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
MITO_IDS=$(curl -fsS "$EU/esearch.fcgi?db=nuccore&retmax=500&term=Onychophora%5BOrganism%5D+AND+mitochondrion%5Bfilter%5D+AND+10000%3A20000%5BSLEN%5D" |
    grep -oE '<Id>[0-9]+' | cut -c5- | paste -sd,)
fetch "$EU/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id=$MITO_IDS" "$REF/onychophora/mitogenomes.fasta"
fetch "$EU/efetch.fcgi?db=nuccore&rettype=gb&retmode=text&id=$MITO_IDS" "$REF/onychophora/mitogenomes.gb"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-phylo
for gca in $(awk -F'\t' 'NR > 1 && $2 == "genome" {print $1}' docs/onychophora_datasets.tsv); do
    d=$REF/onychophora/$gca.fna
    [[ -s $d ]] || { datasets download genome accession "$gca" --include genome --filename "$d.zip" &&
        unzip -p "$d.zip" "ncbi_dataset/data/$gca/*.fna" > "$d.tmp" && mv "$d.tmp" "$d" && rm "$d.zip"; }
done

conda activate onychophora-busco
for L in $LINEAGES; do
    [[ -d $REF/busco_downloads/lineages/$L ]] || busco --download_path "$REF/busco_downloads" --download "$L"
done

# every query in the table arrived, and the big databases are complete
check() { [[ $2 -eq $3 ]] || { echo "ERROR: $1 has $2 entries, expected $3"; exit 1; }; }
check slime.faa "$(grep -c '>' "$Q/slime.faa")" "$(ids slime ncbi_protein | wc -l)"
check lltp.faa "$(grep -c '>' "$Q/lltp.faa")" "$(ids lltp uniprot | wc -l)"
check lltp.hmm "$(grep -c '^NAME' "$Q/lltp.hmm")" "$(ids lltp pfam | wc -l)"
[[ $(tail -c 3 "$REF/Pfam-A.hmm") == "//" ]] || { echo "ERROR: Pfam-A.hmm truncated"; exit 1; }
for L in $LINEAGES; do ls "$REF/busco_downloads/lineages/$L"/refseq_db.faa* > /dev/null || { echo "ERROR: BUSCO $L incomplete"; exit 1; }; done
for f in "$REF"/lltp_refs/*.faa; do printf "%s\t%s\n" "$(basename "$f" .faa)" "$(grep -c '>' "$f")"; done | column -t
printf "mitogenomes.fasta\t%s seqs\n" "$(grep -c '>' "$REF/onychophora/mitogenomes.fasta")"
for f in "$REF"/onychophora/*.fna; do printf "%s\t%s seqs\n" "$(basename "$f" .fna)" "$(grep -c '>' "$f")"; done | column -t
sed -n 1,2p "$REF/uniprot_sprot.reldate.txt"; grep -m1 -i 'release' "$REF/Pfam-A.relnotes.txt" || true
printf "Swiss-Prot entries: %s | Pfam-A models: %s\n" "$(grep -c '>' "$REF/uniprot_sprot.fasta")" "$(grep -c '^NAME' "$REF/Pfam-A.hmm")"
echo "[$(date '+%F %T')] End $STEP"
