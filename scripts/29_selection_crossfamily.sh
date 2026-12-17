#!/usr/bin/env bash
# =============================================================================
# Step:       29_selection_crossfamily.sh
# Project:    onychophora-vitellogenin
# Purpose:    Main selection analysis (step 27 = within-Peripatidae sensitivity analysis): both families,
#             test = placentotrophic Neopatida (P), reference = yolky/oviparous taxa (V, O: Eoperipatus and
#             Peripatopsidae), nuisance = matrotrophic taxa (M) and branches mixing groups (the deep branch between
#             families, root). Focal genes (step 26): HyPhy RELAX (test FG vs reference REF), BUSTED (SRV + multiple
#             hits) and aBSREL on FG; codeml M0 for branch dS (saturation of the deep branch). Background: RELAX on every
#             BUSCO single-copy gene of the step-24 matrix with >= 3 FG and >= 2 REF taxa.
# Input:      results/26_ortholog_cds/, results/24_busco_species_tree/, docs/reproductive_modes.tsv
# Output:     results/29_selection_crossfamily/, reports/29_selection_crossfamily.tsv, reports/29_deep_branch_dS.tsv
# Environment: as step 27
# Usage:      bash scripts/29_selection_crossfamily.sh [parallel_jobs=16]
# Depends on: 24, 26, 27 (rooted species tree)
# Author:     Sergio Marchant        Date: 2026-11-20
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=29_selection_crossfamily
JOBS=${1:-16}
E=$(conda info --base)/envs
SEL=$E/onychophora-selection/bin; PY=$E/onychophora-phylo/bin/python3; RS=$E/onychophora-figures/bin/Rscript
PAR=$E/onychophora-transcriptome-colombia/bin/parallel
export PATH=$E/onychophora-phylo/bin:$PATH
OUT=results/$STEP
mkdir -p "$OUT/focal" "$OUT/background" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
for t in label_tree2 codon_align; do $PY scripts/utils/$t.py --test; done
python3 scripts/utils/summarize_selection.py --test

# 1. groups (mode codes of docs/reproductive_modes.tsv) and the species tree rooted between families
python3 - "$OUT" <<'PY'
import csv, sys
out = sys.argv[1]
lab = lambda t: t.replace(" ", "_").replace(".", "")
rows = list(csv.DictReader(open("docs/reproductive_modes.tsv"), delimiter="\t"))
open(f"{out}/fg.txt", "w").write("".join(lab(r["taxon"]) + "\n" for r in rows if r["mode_code"] == "P"))
open(f"{out}/ref.txt", "w").write("".join(lab(r["taxon"]) + "\n" for r in rows if r["mode_code"] in ("V", "O")))
open(f"{out}/peripatopsidae.txt", "w").write("".join(lab(r["taxon"]) + "\n" for r in rows if r["family"] == "Peripatopsidae"))
open(f"{out}/names.tsv", "w").write("Peripatidae_sp_Andean\tPeripatidae_sp_Andean\n")
PY
$RS -e 'suppressMessages(library(ape)); a <- commandArgs(TRUE)
  t <- read.tree(a[1]); pp <- intersect(t$tip.label, readLines(a[2]))
  t <- root(t, pp, resolve.root = TRUE); t$node.label <- NULL; write.tree(t, a[3])' \
  results/24_busco_species_tree/concat.treefile "$OUT/peripatopsidae.txt" "$OUT/species_rooted.nwk"

# 2. per-gene data and jobs
: > "$OUT/jobs.txt"
prep() {  # cds.fna dir min_fg min_ref -> codon alignment + labelled trees; returns 1 if too few taxa
    local d=$2
    mkdir -p "$d"
    $PY - "$1" "$OUT/names.tsv" "$OUT/species_rooted.nwk" "$OUT/ref.txt" "$d/all.cds.fna" <<'PY'
import re, sys
names = dict(l.rstrip("\n").split("\t") for l in open(sys.argv[2]))
in_tree = set(re.findall(r"[(,]([^(),:;]+):", open(sys.argv[3]).read()))   # species of the tree only
seqs, name = {}, None
for l in open(sys.argv[1]):
    if l.startswith(">"): name = names.get(l[1:].strip(), l[1:].strip()); seqs[name] = ""
    else: seqs[name] += l.strip()
open(sys.argv[5], "w").write("".join(f">{k}\n{v}\n" for k, v in seqs.items() if k in in_tree))
PY
    local nf nr
    nf=$(grep -c -Fxf "$OUT/fg.txt" <(grep '>' "$d/all.cds.fna" | tr -d '>') || true)
    nr=$(grep -c -Fxf "$OUT/ref.txt" <(grep '>' "$d/all.cds.fna" | tr -d '>') || true)
    [[ $nf -ge $3 && $nr -ge $4 ]] || { echo "$(basename "$d"): FG $nf, REF $nr -> skipped"; return 1; }
    [[ -s $d/aln.aln.fasta ]] || $PY scripts/utils/codon_align.py "$d/all.cds.fna" "$d/aln"
    $PY scripts/utils/label_tree2.py "$OUT/species_rooted.nwk" "$d/aln.aln.fasta" "$OUT/fg.txt" "$OUT/ref.txt" > "$d/tree_hyphy.nwk"
    $PY scripts/utils/label_tree2.py "$OUT/species_rooted.nwk" "$d/aln.aln.fasta" "$OUT/fg.txt" "$OUT/ref.txt" --codeml | sed 's/ #1//g' > "$d/tree_plain.nwk"
}
HY="CPU=1 ENV=TOLERATE_NUMERICAL_ERRORS=1"
for f in results/26_ortholog_cds/*.cds.fna; do
    g=$(basename "$f" .cds.fna); d=$OUT/focal/$g
    prep "$f" "$d" 3 2 || continue
    [[ -s $d/relax.json ]] || echo "$SEL/hyphy relax --alignment $d/aln.aln.fasta --tree $d/tree_hyphy.nwk --code Universal --test FG --reference REF --output $d/relax.json $HY > $d/relax.log 2>&1" >> "$OUT/jobs.txt"
    [[ -s $d/busted.json ]] || echo "$SEL/hyphy busted --alignment $d/aln.aln.fasta --tree $d/tree_hyphy.nwk --code Universal --branches FG --srv Yes --multiple-hits Double+Triple --output $d/busted.json $HY > $d/busted.log 2>&1" >> "$OUT/jobs.txt"
    [[ -s $d/absrel.json ]] || echo "$SEL/hyphy absrel --alignment $d/aln.aln.fasta --tree $d/tree_hyphy.nwk --code Universal --branches FG --output $d/absrel.json $HY > $d/absrel.log 2>&1" >> "$OUT/jobs.txt"
    m=$d/codeml_M0; mkdir -p "$m"; cp "$d/aln.aln.phy" "$m/aln.phy"; cp "$d/tree_plain.nwk" "$m/tree.nwk"
    printf "seqfile = aln.phy\ntreefile = tree.nwk\noutfile = out.txt\nnoisy = 0\nverbose = 0\nrunmode = 0\nseqtype = 1\nCodonFreq = 2\nclock = 0\nmodel = 0\nNSsites = 0\nicode = 0\nfix_kappa = 0\nkappa = 2\nfix_omega = 0\nomega = 0.2\ncleandata = 0\n" > "$m/codeml.ctl"
    grep -qs 'lnL(ntime' "$m/out.txt" || echo "cd $m && { $SEL/codeml codeml.ctl > codeml.log 2>&1; grep -q 'lnL(ntime' out.txt; }" >> "$OUT/jobs.txt"
done
# background: BUSCO CDS of every step-24 data set
$PY - "$OUT" <<'PY'
import csv, glob, os, sys
out = sys.argv[1]
lab = lambda t: t.replace(" ", "_").replace(".", "")
src = {r["dataset"]: r["source"] for r in csv.DictReader(open("docs/species_tree_datasets.tsv"), delimiter="\t")}
genes = {}
for r in csv.DictReader(open("reports/24_busco_species_tree.tsv"), delimiter="\t"):
    ds = r["dataset"]
    d = {"ours": "results/05_assembly_qc/busco_metazoa_odb10", "phase2": f"results/20_phase2_lltp/busco_{ds}"}.get(src[ds], f"results/24_busco_species_tree/busco/{ds}")
    for f in glob.glob(f"{d}/run_metazoa_odb10/busco_sequences/single_copy_busco_sequences/*.fna"):
        s = "".join(l.strip() for l in open(f) if not l.startswith(">")).upper()
        if len(s) % 3 == 0:
            genes.setdefault(os.path.basename(f)[:-4], {})[lab(r["taxon"])] = s
os.makedirs(f"{out}/background_cds", exist_ok=True)
for g, d in genes.items():
    open(f"{out}/background_cds/{g}.cds.fna", "w").write("".join(f">{k}\n{v}\n" for k, v in d.items()))
print(f"BUSCO genes with CDS: {len(genes)}")
PY
nb=0
for f in "$OUT"/background_cds/*.cds.fna; do
    g=$(basename "$f" .cds.fna); d=$OUT/background/$g
    prep "$f" "$d" 3 2 > /dev/null || continue
    nb=$((nb + 1))
    [[ -s $d/relax.json ]] || echo "$SEL/hyphy relax --alignment $d/aln.aln.fasta --tree $d/tree_hyphy.nwk --code Universal --test FG --reference REF --output $d/relax.json $HY > $d/relax.log 2>&1" >> "$OUT/jobs.txt"
done
echo "background genes: $nb | jobs: $(wc -l < "$OUT/jobs.txt")"
$PAR -j "$JOBS" --joblog "$OUT/jobs.log" < "$OUT/jobs.txt" || echo "WARNING: some jobs failed (see $OUT/jobs.log)"

# 3. summaries: selection table; dS of the deep branch (the root edge between families) from codeml M0
python3 scripts/utils/summarize_selection.py "$OUT" | cut -f1-8 > reports/${STEP}.tsv
python3 - "$OUT" > reports/29_deep_branch_dS.tsv <<'PY'
import glob, os, re, sys
print("gene\tbranches\tmax_branch_dS\troot_edge_dS\tmedian_branch_dS")
for f in sorted(glob.glob(f"{sys.argv[1]}/focal/*/codeml_M0/out.txt")):
    txt = open(f).read()
    # branch t N S dN/dS dN dS N*dN S*dS -> dS is the 6th number after the branch
    rows = re.findall(r"^\s*(\d+)\.\.(\d+)\s+(?:[\d.]+\s+){5}([\d.]+)\s+[\d.]+\s+[\d.]+\s*$", txt, re.M)
    if not rows:
        continue
    ds = [float(r[2]) for r in rows]
    root = min(int(r[0]) for r in rows)                      # codeml numbers the root node first among internals
    rds = sum(float(r[2]) for r in rows if int(r[0]) == root)
    s = sorted(ds)
    print(f"{f.split('/')[-3]}\t{len(ds)}\t{max(ds):.3f}\t{rds:.3f}\t{s[len(s)//2]:.3f}")
PY
column -t -s$'\t' reports/${STEP}.tsv reports/29_deep_branch_dS.tsv
# background: how many BUSCO genes show significant relaxation or intensification (power of the design)
python3 - "$OUT" > reports/${STEP}_background.tsv <<'PY'
import glob, json, sys
rows = []
for f in glob.glob(f"{sys.argv[1]}/background/*/relax.json"):
    try:
        t = json.load(open(f))["test results"]
        rows.append((t["relaxation or intensification parameter"], t["p-value"]))
    except (OSError, ValueError, KeyError):
        pass
ps = sorted(p for _, p in rows); n = len(ps)
q = {}   # Benjamini-Hochberg across the background
prev = 1.0
for rank, p in reversed(list(enumerate(ps, 1))):
    prev = min(prev, p * n / rank); q.setdefault(p, prev)
print("item\tvalue")
print(f"BUSCO genes with a RELAX result\t{n}")
for lab, cond in [("relaxed (k < 1)", lambda k: k < 1), ("intensified (k > 1)", lambda k: k > 1)]:
    print(f"{lab}, p < 0.05\t{sum(1 for k, p in rows if cond(k) and p < 0.05)}")
    print(f"{lab}, BH q < 0.05\t{sum(1 for k, p in rows if cond(k) and q[p] < 0.05)}")
PY
column -t -s$'\t' reports/${STEP}_background.tsv
# taxa per focal gene and group (FG test, REF reference, other = nuisance)
python3 - "$OUT" > reports/${STEP}_taxa.tsv <<'PY'
import glob, os, sys
o = sys.argv[1]
fg, ref = (set(open(f"{o}/{x}.txt").read().split()) for x in ("fg", "ref"))
print("gene\tn_taxa\tn_FG\tn_REF\tREF_taxa\tother_taxa")
for a in sorted(glob.glob(f"{o}/focal/*/aln.aln.fasta")):
    t = [l[1:].strip() for l in open(a) if l.startswith(">")]
    r = [x for x in t if x in ref]; oth = [x for x in t if x not in fg and x not in ref]
    print(f"{a.split('/')[-2]}\t{len(t)}\t{sum(x in fg for x in t)}\t{len(r)}\t{','.join(r)}\t{','.join(oth)}")
PY
column -t -s$'\t' reports/${STEP}_taxa.tsv
echo "[$(date '+%F %T')] End $STEP"
