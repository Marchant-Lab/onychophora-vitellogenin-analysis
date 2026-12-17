#!/usr/bin/env bash
# =============================================================================
# Step:       27_selection.sh
# Project:    onychophora-vitellogenin
# Purpose:    Selection tests within Peripatidae: foreground = placentotrophic Neopatida (stem +
#             all branches), reference = Eoperipatus (lecithotrophic). Focal genes (step 26 orthologs: Vg, Hc, slime
#             proteins, 2-AEP enzymes): codon alignment (protein MAFFT L-INS-i, back-translated), HyPhy RELAX, BUSTED
#             (SRV + multiple hits), aBSREL; codeml M0, two-ratio, branch-site A and its null. Background control:
#             RELAX on every BUSCO single-copy gene with >= MIN_TAXA Peripatidae including >= 1 Eoperipatus.
#             Species tree of step 24 rooted between families and pruned per gene.
# Input:      results/26_ortholog_cds/, results/24_busco_species_tree/, docs/reproductive_modes.tsv
# Output:     results/27_selection/, reports/27_selection.tsv
# Environment: conda "onychophora-selection" (HyPhy 2.5.103, PAML 4.10.10) + "onychophora-phylo" (MAFFT, Biopython)
#             + "onychophora-figures" (ape) + "onychophora-transcriptome-colombia" (GNU parallel)
# Usage:      bash scripts/27_selection.sh [parallel_jobs=16]
# Depends on: 24, 26
# Author:     Sergio Marchant        Date: 2026-11-17
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=27_selection
JOBS=${1:-16}
MIN_TAXA=6          # background genes need >= 6 Peripatidae, >= 1 Eoperipatus
E=$(conda info --base)/envs
SEL=$E/onychophora-selection/bin; PY=$E/onychophora-phylo/bin/python3; RS=$E/onychophora-figures/bin/Rscript
PAR=$E/onychophora-transcriptome-colombia/bin/parallel
export PATH=$E/onychophora-phylo/bin:$PATH      # mafft for codon_align.py
OUT=results/$STEP
mkdir -p "$OUT/focal" "$OUT/background" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
$SEL/hyphy --version 2>&1 | head -1
for t in label_tree codon_align; do $PY scripts/utils/$t.py --test; done
python3 scripts/utils/summarize_selection.py --test

# 1. taxa, foreground, rooted species tree (between families)
python3 - "$OUT" <<'PY'
import csv, sys
out = sys.argv[1]
lab = lambda t: t.replace(" ", "_").replace(".", "")
rows = list(csv.DictReader(open("docs/reproductive_modes.tsv"), delimiter="\t"))
open(f"{out}/peripatidae.txt", "w").write("".join(lab(r["taxon"]) + "\n" for r in rows if r["family"] == "Peripatidae"))
open(f"{out}/foreground.txt", "w").write("".join(lab(r["taxon"]) + "\n" for r in rows if r["mode_code"] == "P"))
open(f"{out}/peripatopsidae.txt", "w").write("".join(lab(r["taxon"]) + "\n" for r in rows if r["family"] == "Peripatopsidae"))
# step-26 / ours naming -> species-tree naming
open(f"{out}/names.tsv", "w").write("Peripatidae_sp_Andean\tPeripatidae_sp_Andean\n")
PY
$RS -e 'suppressMessages(library(ape)); a <- commandArgs(TRUE)
  t <- read.tree(a[1]); pp <- intersect(t$tip.label, readLines(a[2]))
  t <- root(t, pp, resolve.root = TRUE); t$node.label <- NULL; write.tree(t, a[3])' \
  results/24_busco_species_tree/concat.treefile "$OUT/peripatopsidae.txt" "$OUT/species_rooted.nwk"

# 2. focal genes: Peripatidae codon alignments + jobs
: > "$OUT/jobs.txt"
codeml_job() {  # dir phy tree model NSsites fix_omega omega
    mkdir -p "$1"; cp "$2" "$1/aln.phy"; cp "$3" "$1/tree.nwk"
    printf "seqfile = aln.phy\ntreefile = tree.nwk\noutfile = out.txt\nnoisy = 0\nverbose = 0\nrunmode = 0\nseqtype = 1\nCodonFreq = 2\nclock = 0\nmodel = %s\nNSsites = %s\nicode = 0\nfix_kappa = 0\nkappa = 2\nfix_omega = %s\nomega = %s\ncleandata = 0\n" \
        "$4" "$5" "$6" "$7" > "$1/codeml.ctl"
    # PAML 4.10 can exit 1 after a complete run: success = lnL written to out.txt
    grep -qs 'lnL(ntime' "$1/out.txt" || echo "cd $1 && { $SEL/codeml codeml.ctl > codeml.log 2>&1; grep -q 'lnL(ntime' out.txt; }"
}
hyphy_jobs() {  # dir aln tree_hyphy [relax_only]
    [[ -s $1/relax.json ]] || echo "$SEL/hyphy relax --alignment $2 --tree $3 --code Universal --test FG --reference 'Unlabeled branches' --output $1/relax.json CPU=1 ENV=TOLERATE_NUMERICAL_ERRORS=1 > $1/relax.log 2>&1"
    [[ -n ${4:-} ]] && return 0
    [[ -s $1/busted.json ]] || echo "$SEL/hyphy busted --alignment $2 --tree $3 --code Universal --branches FG --srv Yes --multiple-hits Double+Triple --output $1/busted.json CPU=1 ENV=TOLERATE_NUMERICAL_ERRORS=1 > $1/busted.log 2>&1"
    [[ -s $1/absrel.json ]] || echo "$SEL/hyphy absrel --alignment $2 --tree $3 --code Universal --branches FG --output $1/absrel.json CPU=1 ENV=TOLERATE_NUMERICAL_ERRORS=1 > $1/absrel.log 2>&1"
}
prep() {  # cds.fna dir -> Peripatidae-only codon alignment + labelled trees; returns 1 if too few taxa
    local cds=$1 d=$2
    mkdir -p "$d"
    $PY - "$cds" "$OUT/peripatidae.txt" "$OUT/names.tsv" "$d/peri.cds.fna" <<'PY'
import sys
names = dict(l.rstrip("\n").split("\t") for l in open(sys.argv[3]))
keep = {l.strip() for l in open(sys.argv[2])}
out, name, seqs = open(sys.argv[4], "w"), None, {}
for l in open(sys.argv[1]):
    if l.startswith(">"): name = names.get(l[1:].strip(), l[1:].strip()); seqs[name] = ""
    else: seqs[name] += l.strip()
for k, v in seqs.items():
    if k in keep: out.write(f">{k}\n{v}\n")
PY
    local n e
    n=$(grep -c '>' "$d/peri.cds.fna" || true); e=$(grep -c '>Eoperipatus' "$d/peri.cds.fna" || true)
    [[ $n -ge 4 && $e -ge 1 ]] || { echo "$(basename "$d"): $n Peripatidae, $e Eoperipatus -> skipped"; return 1; }
    [[ -s $d/aln.aln.fasta ]] || $PY scripts/utils/codon_align.py "$d/peri.cds.fna" "$d/aln"
    $PY scripts/utils/label_tree.py "$OUT/species_rooted.nwk" "$d/aln.aln.fasta" "$OUT/foreground.txt" hyphy > "$d/tree_hyphy.nwk"
    $PY scripts/utils/label_tree.py "$OUT/species_rooted.nwk" "$d/aln.aln.fasta" "$OUT/foreground.txt" codeml > "$d/tree_codeml.nwk"
    sed 's/ #1//g' "$d/tree_codeml.nwk" > "$d/tree_plain.nwk"
}
for f in results/26_ortholog_cds/*.cds.fna; do
    g=$(basename "$f" .cds.fna); d=$OUT/focal/$g
    prep "$f" "$d" || continue
    hyphy_jobs "$d" "$d/aln.aln.fasta" "$d/tree_hyphy.nwk" >> "$OUT/jobs.txt"
    codeml_job "$d/codeml_M0" "$d/aln.aln.phy" "$d/tree_plain.nwk" 0 0 0 0.2 >> "$OUT/jobs.txt"
    codeml_job "$d/codeml_tworatio" "$d/aln.aln.phy" "$d/tree_codeml.nwk" 2 0 0 0.2 >> "$OUT/jobs.txt"
    codeml_job "$d/codeml_bsA" "$d/aln.aln.phy" "$d/tree_codeml.nwk" 2 2 0 1.5 >> "$OUT/jobs.txt"
    codeml_job "$d/codeml_bsA0" "$d/aln.aln.phy" "$d/tree_codeml.nwk" 2 2 1 1 >> "$OUT/jobs.txt"
done

# 3. BUSCO background (RELAX only): CDS of the single-copy BUSCO genes of the step-24 data sets
$PY - "$OUT" <<'PY'
import csv, glob, os, sys
out = sys.argv[1]
lab = lambda t: t.replace(" ", "_").replace(".", "")
src = {r["dataset"]: r["source"] for r in csv.DictReader(open("docs/species_tree_datasets.tsv"), delimiter="\t")}
peri = {l.strip() for l in open(f"{out}/peripatidae.txt")}
genes = {}
for r in csv.DictReader(open("reports/24_busco_species_tree.tsv"), delimiter="\t"):
    t = lab(r["taxon"])
    if t not in peri:
        continue
    ds = r["dataset"]
    d = {"ours": "results/05_assembly_qc/busco_metazoa_odb10", "phase2": f"results/20_phase2_lltp/busco_{ds}"}.get(src[ds], f"results/24_busco_species_tree/busco/{ds}")
    for f in glob.glob(f"{d}/run_metazoa_odb10/busco_sequences/single_copy_busco_sequences/*.fna"):
        s = "".join(l.strip() for l in open(f) if not l.startswith(">")).upper()
        if len(s) % 3 == 0:
            genes.setdefault(os.path.basename(f)[:-4], {})[t] = s
os.makedirs(f"{out}/background_cds", exist_ok=True)
n = 0
for g, d in genes.items():
    if len(d) >= 6 and any(k.startswith("Eoperipatus") for k in d):
        open(f"{out}/background_cds/{g}.cds.fna", "w").write("".join(f">{k}\n{v}\n" for k, v in d.items())); n += 1
print(f"background genes: {n}")
PY
for f in "$OUT"/background_cds/*.cds.fna; do
    g=$(basename "$f" .cds.fna); d=$OUT/background/$g
    prep "$f" "$d" > /dev/null || continue
    hyphy_jobs "$d" "$d/aln.aln.fasta" "$d/tree_hyphy.nwk" relax_only >> "$OUT/jobs.txt"
done
echo "jobs: $(wc -l < "$OUT/jobs.txt")"
$PAR -j "$JOBS" --joblog "$OUT/jobs.log" < "$OUT/jobs.txt" || echo "WARNING: some jobs failed (see $OUT/jobs.log)"

python3 scripts/utils/summarize_selection.py "$OUT" > reports/${STEP}.tsv
column -t -s$'\t' reports/${STEP}.tsv
echo "[$(date '+%F %T')] End $STEP"
