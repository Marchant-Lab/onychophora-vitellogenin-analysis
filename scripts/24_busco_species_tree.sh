#!/usr/bin/env bash
# =============================================================================
# Step:       24_busco_species_tree.sh
# Project:    onychophora-vitellogenin
# Purpose:    Onychophoran species tree from BUSCO metazoa_odb10 single-copy genes. BUSCO is run on every
#             data set of docs/species_tree_datasets.tsv not yet analysed (transcriptome mode; genome mode for the
#             E. broadwayi genome); one data set per species (most single-copy BUSCOs); genes in >= 70% of species; MAFFT
#             L-INS-i + ClipKIT smart-gap per gene; IQ-TREE 3 partitioned MFP+MERGE (rcluster 10), UFBoot 1000, gCF/sCF.
#             Runs on the data sets present; rerun when step 15 has finished.
# Input:      docs/species_tree_datasets.tsv, data/ref/onychophora/, results/15_public_rnaseq/, results/05, results/20
# Output:     reports/24_busco_species_tree_{summary,nodes}.tsv, results/24_busco_species_tree/, reports/24_busco_species_tree.tsv
# Environment: conda "onychophora-busco" (BUSCO 6.1.0) + "onychophora-phylo" (MAFFT, ClipKIT, IQ-TREE 3)
# Usage:      bash scripts/24_busco_species_tree.sh [threads=16]
# Depends on: 04, 05, 15, 20
# Author:     Sergio Marchant        Date: 2026-11-15
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=24_busco_species_tree
THREADS=${1:-16}
L=metazoa_odb10
LIN=$PWD/data/ref/busco_downloads/lineages/$L
MINFRAC=0.7
OUT=results/$STEP
mkdir -p "$OUT/busco" "$OUT/genes" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
source "$(conda info --base)/etc/profile.d/conda.sh"

# 1. BUSCO run directory of each data set (reusing 05 and 20 where they exist)
run_dir() {  # dataset source -> directory holding run_metazoa_odb10/
    case $2 in
        ours)   echo results/05_assembly_qc/busco_$L ;;
        phase2) echo results/20_phase2_lltp/busco_$1 ;;
        *)      echo "$OUT/busco/$1" ;;
    esac
}
conda activate onychophora-busco
tail -n +2 docs/species_tree_datasets.tsv | while IFS=$'\t' read -r ds src _; do
    d=$(run_dir "$ds" "$src")
    [[ -d $d/run_$L/busco_sequences ]] && continue
    case $src in
        tsa)    busco -i "data/ref/onychophora/$ds.fna" -m transcriptome -l "$LIN" --offline -c "$THREADS" \
                    --out_path "$OUT/busco" -o "$ds" -f > "$OUT/busco/$ds.log" 2>&1 ;;
        genome) busco -i "data/ref/onychophora/$ds.fna" -m genome -l "$LIN" --offline -c "$THREADS" \
                    --out_path "$OUT/busco" -o "$ds" -f > "$OUT/busco/$ds.log" 2>&1 ;;
        phase2) echo "$ds: phase-2 BUSCO not available yet (run step 20 after 15)";;
    esac
done

# 2. one data set per species (highest C), single-copy protein per BUSCO gene, genes in >= MINFRAC of species
conda activate onychophora-phylo
python3 - "$OUT" "$L" "$MINFRAC" > "$OUT/selection.tsv" <<'PY'
import csv, glob, os, re, sys
out, L, minfrac = sys.argv[1], sys.argv[2], float(sys.argv[3])
def rdir(ds, src):
    return {"ours": f"results/05_assembly_qc/busco_{L}", "phase2": f"results/20_phase2_lltp/busco_{ds}"}.get(src, f"{out}/busco/{ds}")
best = {}
for r in csv.DictReader(open("docs/species_tree_datasets.tsv"), delimiter="\t"):
    d = rdir(r["dataset"], r["source"]); summ = glob.glob(f"{d}/short_summary*.txt")
    sc = f"{d}/run_{L}/busco_sequences/single_copy_busco_sequences"
    if not summ or not os.path.isdir(sc):
        continue
    # choose by single-copy count: a TSA with many isoform duplicates can have a high C but few single-copy genes
    c = len(glob.glob(f"{sc}/*.faa"))
    if r["taxon"] not in best or c > best[r["taxon"]][0]:
        best[r["taxon"]] = (c, r["dataset"], sc, r["family"], r["reproductive_mode"])
genes = {}
for taxon, (c, ds, sc, fam, mode) in best.items():
    for f in glob.glob(f"{sc}/*.faa"):
        seq = "".join(l.strip() for l in open(f) if not l.startswith(">")).replace("*", "")
        genes.setdefault(os.path.basename(f)[:-4], {})[taxon] = seq
n = len(best)
keep = {g: s for g, s in genes.items() if len(s) >= minfrac * n}
import shutil
for sub in ("genes", "trim"):   # a rerun with other species must not keep genes of the previous selection
    shutil.rmtree(f"{out}/{sub}", ignore_errors=True)
os.makedirs(f"{out}/genes", exist_ok=True)
for g, s in keep.items():
    with open(f"{out}/genes/{g}.faa", "w") as fh:
        for t, seq in s.items():
            fh.write(f">{t.replace(' ', '_').replace('.', '')}\n{seq}\n")
print("taxon\tdataset\tfamily\treproductive_mode\tsingle_copy_BUSCOs\tgenes_in_matrix")
for t, (c, ds, sc, fam, mode) in sorted(best.items(), key=lambda x: (x[1][3], x[0])):
    print(f"{t}\t{ds}\t{fam}\t{mode}\t{c}\t{sum(1 for s in keep.values() if t in s)}")
print(f"# {n} species, {len(keep)} genes in >= {minfrac:.0%} of species", file=sys.stderr)
PY
cat "$OUT/selection.tsv" | column -t -s$'\t'

# 3. alignments, trimming, concatenated partitioned tree with concordance factors
ls "$OUT"/genes/*.faa | xargs -P "$THREADS" -I{} sh -c 'mafft --localpair --maxiterate 1000 --quiet "$1" > "${1%.faa}.aln" && clipkit "${1%.faa}.aln" -m smart-gap -o "${1%.faa}.trim" > /dev/null' _ {}
mkdir -p "$OUT/trim"; cp "$OUT"/genes/*.trim "$OUT/trim/"
echo "genes in the matrix: $(ls "$OUT"/trim/*.trim | wc -l)"
iqtree3 -p "$OUT/trim" -m MFP+MERGE -rcluster 10 -B 1000 -T "$THREADS" --prefix "$OUT/concat" -redo --quiet
iqtree3 -S "$OUT/trim" -T "$THREADS" --prefix "$OUT/loci" -redo --quiet
iqtree3 -t "$OUT/concat.treefile" --gcf "$OUT/loci.treefile" -p "$OUT/trim" --scf 100 -T "$THREADS" --prefix "$OUT/concord" -redo --quiet
cp "$OUT/selection.tsv" reports/${STEP}.tsv
echo "species tree: $(cat "$OUT/concat.treefile")"
# summary for the text: genes in the matrix; support (UFBoot/gCF/sCF) of every clade, read without rerooting
python3 scripts/utils/species_tree_nodes.py --test
awk -F'\t' 'NR > 1 && $3 == "Peripatopsidae" {print $1}' "$OUT/selection.tsv" | sed 's/ /_/g; s/\.//g' > "$OUT/peripatopsidae.txt"
python3 scripts/utils/species_tree_nodes.py "$OUT/concord.cf.tree" "$OUT/trim" "$OUT/peripatopsidae.txt" \
    reports/${STEP}_summary.tsv reports/${STEP}_nodes.tsv
echo "[$(date '+%F %T')] End $STEP"
