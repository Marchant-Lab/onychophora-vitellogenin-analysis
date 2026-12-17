#!/usr/bin/env bash
# =============================================================================
# Step:       46_lpr_selection.sh
# Project:    onychophora-vitellogenin
# Purpose:    Selection on the two lipophorin-receptor paralogs of onychophorans (LpR-a, TRINITY_DN166_c1_g2; LpR-b,
#             DN166_c1_g1; 54% identity), the most plausible Vg receptors of the group (step 44). In parasitoid
#             wasps that lost Vg, most species also lost the Vg receptor and some show relaxed selection on it (Zhao et al.
#             2025). Orthologous CDS are extracted with the procedure of step 26 (tag "receptor", so the genes of the main
#             screen are unchanged); codon alignment, species tree and branch labels of steps 29 (main design) and 42
#             (reduced-yolk design); HyPhy RELAX, BUSTED (SRV + multiple hits) and aBSREL on the test branches, and
#             whole-tree BUSTED; percentile of k in the BUSCO background of each design.
# Input:      docs/selection_genes_receptor.tsv; results/29_selection_crossfamily/{species_rooted.nwk,fg.txt,ref.txt,
#             names.tsv,background}; results/42_selection_reduced_yolk/{fg.txt,ref.txt,background}
# Output:     results/26_ortholog_cds_receptor/, results/46_lpr_selection/<gene>/, reports/46_lpr_selection.tsv
# Environment: as steps 26 and 29
# Usage:      bash scripts/46_lpr_selection.sh [threads=16]
# Depends on: 26, 29, 42, 44
# Author:     Sergio Marchant        Date: 2026-12-03 (both paralogs: 2026-12-07)
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
STEP=46_lpr_selection
THREADS=${1:-16}
E=$(conda info --base)/envs
SEL=$E/onychophora-selection/bin; PY=$E/onychophora-phylo/bin/python3
export PATH=$E/onychophora-phylo/bin:$PATH   # MAFFT for codon_align.py
OUT=results/$STEP; S29=results/29_selection_crossfamily; S42=results/42_selection_reduced_yolk
mkdir -p "$OUT" logs reports
bash scripts/26_ortholog_cds.sh "$THREADS" docs/selection_genes_receptor.tsv receptor
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
$SEL/hyphy --version | head -1
HY="CPU=1 ENV=TOLERATE_NUMERICAL_ERRORS=1"
: > "$OUT/jobs.txt"
for gene in $(tail -n +2 docs/selection_genes_receptor.tsv | cut -f1); do
    G=$OUT/$gene; mkdir -p "$G"
    CDS=results/26_ortholog_cds_receptor/$gene.cds.fna
    echo "$gene orthologs: $(grep -c '>' "$CDS") species"
    # species of the species tree only, named as in the tree
    $PY scripts/utils/tree_taxa_only.py "$CDS" "$S29/names.tsv" "$S29/species_rooted.nwk" "$G/all.cds.fna"
    [[ -s $G/aln.aln.fasta ]] || $PY scripts/utils/codon_align.py "$G/all.cds.fna" "$G/aln"
    for design in main reduced_yolk; do
        d=$G/$design; mkdir -p "$d"
        src=$S29; [[ $design == reduced_yolk ]] && src=$S42
        $PY scripts/utils/label_tree2.py "$S29/species_rooted.nwk" "$G/aln.aln.fasta" "$src/fg.txt" "$src/ref.txt" > "$d/tree_hyphy.nwk"
        [[ -s $d/relax.json ]] || echo "$SEL/hyphy relax --alignment $G/aln.aln.fasta --tree $d/tree_hyphy.nwk --code Universal --test FG --reference REF --output $d/relax.json $HY > $d/relax.log 2>&1" >> "$OUT/jobs.txt"
        [[ -s $d/busted.json ]] || echo "$SEL/hyphy busted --alignment $G/aln.aln.fasta --tree $d/tree_hyphy.nwk --code Universal --branches FG --srv Yes --multiple-hits Double+Triple --output $d/busted.json $HY > $d/busted.log 2>&1" >> "$OUT/jobs.txt"
        [[ -s $d/absrel.json ]] || echo "$SEL/hyphy absrel --alignment $G/aln.aln.fasta --tree $d/tree_hyphy.nwk --code Universal --branches FG --output $d/absrel.json $HY > $d/absrel.log 2>&1" >> "$OUT/jobs.txt"
    done
    $PY scripts/utils/label_tree2.py "$S29/species_rooted.nwk" "$G/aln.aln.fasta" "$S29/fg.txt" "$S29/ref.txt" | sed 's/{[A-Z]*}//g' > "$G/tree_plain.nwk"
    [[ -s $G/busted_all.json ]] || echo "$SEL/hyphy busted --alignment $G/aln.aln.fasta --tree $G/tree_plain.nwk --code Universal --srv Yes --multiple-hits Double+Triple --output $G/busted_all.json $HY > $G/busted_all.log 2>&1" >> "$OUT/jobs.txt"
done
$E/onychophora-transcriptome-colombia/bin/parallel -j 14 < "$OUT/jobs.txt" || echo "WARNING: some HyPhy runs failed"
python3 scripts/utils/summarize_lpr.py "$OUT" "$S29" "$S42" > reports/${STEP}.tsv
column -t -s$'\t' reports/${STEP}.tsv
echo "[$(date '+%F %T')] End $STEP"
