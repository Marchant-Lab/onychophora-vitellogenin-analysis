#!/usr/bin/env bash
# =============================================================================
# Step:       26_ortholog_cds.sh
# Project:    onychophora-vitellogenin
# Purpose:    Ortholog CDS for the selection tests: for each gene of docs/selection_genes.tsv (Vg,
#             hemocyanin, slime proteins and 2-AEP enzymes) and each species (best data set of step 24), miniprot
#             (--gff) on every data set of the species with our protein as query; best-scoring model; CDS fetched and checked (no frameshift/stop,
#             >= 50% of the query); orthology by reciprocal best hit: the translated CDS must hit the same Trinity gene
#             first in our whole proteome (blastp). Our own CDS from TransDecoder.
# Input:      docs/selection_genes.tsv, reports/24_busco_species_tree.tsv, docs/species_tree_datasets.tsv, 06
# Output:     results/26_ortholog_cds/<gene>.cds.fna, reports/26_ortholog_cds.tsv
# Environment: conda "onychophora-phylo" (miniprot, seqkit) + "onychophora-mitogenome" (samtools) +
#             "onychophora-transcriptome-colombia" (BLAST+)
# Usage:      bash scripts/26_ortholog_cds.sh [threads=16] [gene_table=docs/selection_genes.tsv] [tag]
#             (a tag writes to results/26_ortholog_cds_<tag>/ and reports/26_ortholog_cds_<tag>*.tsv, e.g. the Vg
#             receptor of step 46, so that the genes of the main screen are not changed)
# Depends on: 06, 15, 24
# Author:     Sergio Marchant        Date: 2026-11-16
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

THREADS=${1:-16}
export GENES=${2:-docs/selection_genes.tsv}
STEP=26_ortholog_cds${3:+_$3}
MINCOV=0.5      # keep CDS covering >= 50% of the query protein
E=$(conda info --base)/envs
MP=$E/onychophora-phylo/bin; ST=$E/onychophora-mitogenome/bin; BL=$E/onychophora-transcriptome-colombia/bin
PEP=results/06_transdecoder/Trinity.fasta.transdecoder.pep; CDS=results/06_transdecoder/Trinity.fasta.transdecoder.cds
OUT=results/$STEP; W=$OUT/work
mkdir -p "$W" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
export PATH=$ST:$PATH STEP     # samtools for extract_orthologs.py
python3 scripts/utils/extract_orthologs.py --test

# 1. queries: longest protein per selected Trinity gene (named by gene label) and our CDS
: > "$W/queries.faa"; : > "$W/ours.cds.fna"
tail -n +2 "$GENES" | while IFS=$'\t' read -r gene tg _; do
    id=$($MP/seqkit grep -r -p "^${tg}_i" "$PEP" | $MP/seqkit sort -l -r | $MP/seqkit head -n 1 | $MP/seqkit seq -n -i)
    $MP/seqkit grep -p "$id" "$PEP" | $MP/seqkit replace -p '.*' -r "$gene" | $MP/seqkit replace -s -p '\*$' -r '' >> "$W/queries.faa"
    $MP/seqkit grep -p "$id" "$CDS" | $MP/seqkit replace -p '.*' -r "$gene|Peripatidae_sp_Andean" >> "$W/ours.cds.fna"
done
$MP/seqkit fx2tab -n -l "$W/queries.faa" > "$W/qlen.tsv"
cat "$W/qlen.tsv"
[[ -s $W/proteome.pdb ]] || $BL/makeblastdb -in "$PEP" -dbtype prot -out "$W/proteome" > /dev/null

# 2. other species: EVERY data set of each species (several TSAs per species differ in completeness per gene);
#    the best ortholog per species and gene is chosen below
python3 - > "$W/datasets.tsv" <<'PY'
import csv, os
for r in csv.DictReader(open("docs/species_tree_datasets.tsv"), delimiter="\t"):
    if r["source"] == "ours":
        continue
    path = f"results/15_public_rnaseq/{r['dataset']}.fna" if r["source"] == "phase2" else f"data/ref/onychophora/{r['dataset']}.fna"
    if os.path.exists(path):
        print(f"{r['taxon'].replace(' ', '_').replace('.', '')}\t{r['dataset']}\t{path}")
PY
: > "$W/hits.tsv"
while IFS=$'\t' read -r taxon ds path; do
    [[ -s $path.fai ]] || $ST/samtools faidx "$path"
    [[ -s $W/$ds.gff ]] || { $MP/miniprot --gff -t "$THREADS" "$path" "$W/queries.faa" > "$W/$ds.gff.tmp" 2>/dev/null && mv "$W/$ds.gff.tmp" "$W/$ds.gff"; }
    python3 scripts/utils/extract_orthologs.py "$W/$ds.gff" "$path" "$MINCOV" "$W/qlen.tsv" | sed "s/^/$taxon\t$ds\t/" >> "$W/hits.tsv"
done < "$W/datasets.tsv"

# 2b. frameshift correction: proovframe against our protein of the gene,
#     accepted only at homopolymer (>= 3) / N sites, corrected codons masked (NNN); then the same stop/RBH checks
PF=$E/onychophora-proovframe/bin
python3 scripts/utils/frameshift_fix.py --test
printf "record\tdecision\tn_edits\tedits(op@pos)\tcontext_ok\n" > reports/${STEP}_frameshifts.tsv
mkdir -p "$W/fs"
awk -F'\t' '$6 == "frameshift" {print $3}' "$W/hits.tsv" | sort -u | while read -r g; do
    awk -F'\t' -v g="$g" '$6 == "frameshift" && $3 == g {print ">" $1 "|" $2 "|" $3; print $4}' "$W/hits.tsv" > "$W/fs/$g.raw.fna"
    $MP/seqkit grep -p "$g" "$W/queries.faa" > "$W/fs/$g.query.faa"
    PATH=$PF:$PATH proovframe map -a "$W/fs/$g.query.faa" -d "$W/fs/$g.query.dmnd" -t 4 -o "$W/fs/$g.o6" "$W/fs/$g.raw.fna" > "$W/fs/$g.map.log" 2>&1
    PATH=$PF:$PATH proovframe fix -g 1 -o "$W/fs/$g.fixed.fna" "$W/fs/$g.raw.fna" "$W/fs/$g.o6" > "$W/fs/$g.fix.log" 2>&1
    python3 scripts/utils/frameshift_fix.py "$W/fs/$g.raw.fna" "$W/fs/$g.fixed.fna" "$W/fs/$g.ok.fna" reports/${STEP}_frameshifts.tsv
done
# accepted corrections re-enter as candidates when in frame and without internal stops (masked codons -> X);
# the corrected region already spans the CDS coordinates of the miniprot model
cat "$W"/fs/*.ok.fna > "$W/fs/accepted.fna" 2>/dev/null || true
python3 - "$W" "$MINCOV" <<'PY'
import sys
sys.path.insert(0, "scripts/utils")
from extract_orthologs import translate
w = sys.argv[1]
cov = {(f[0], f[1], f[2]): f[4] for f in (l.rstrip("\n").split("\t") for l in open(f"{w}/hits.tsv")) if f[5] == "frameshift"}
recs, name = {}, None
for l in open(f"{w}/fs/accepted.fna"):
    if l.startswith(">"):
        name = l[1:].strip(); recs[name] = ""
    else:
        recs[name] += l.strip().upper()
with open(f"{w}/hits.tsv", "a") as out:
    for h, seq in recs.items():
        sp, ds, g = h.split("|")
        p = translate(seq).rstrip("*")
        note = "ok" if len(seq) % 3 == 0 and "*" not in p else "frameshift corrected, but stop/frame fails"
        if note == "ok" and float(cov[(sp, ds, g)]) < float(sys.argv[2]):   # same coverage rule as uncorrected models
            note = f"frameshift corrected, but covers < {sys.argv[2]} of the query"
        out.write(f"{sp}\t{ds}\t{g}\t{seq}\t{cov[(sp, ds, g)]}\t{note}\n")
    # correction rejected: longest in-frame piece, if it covers >= MINCOV and has no internal stop
    for l in open(f"{w}/hits.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 8 and f[5] == "frameshift" and f"{f[0]}|{f[1]}|{f[2]}" not in recs:
            piece, pcov = f[6], float(f[7])
            if pcov >= float(sys.argv[2]) and "*" not in translate(piece).rstrip("*"):
                out.write(f"{f[0]}\t{f[1]}\t{f[2]}\t{piece}\t{pcov:.3f}\tok\n")
PY

# 3. reciprocal best hit against our proteome
awk -F'\t' '$6 == "ok" {print ">" $1 "|" $2 "|" $3; print $4}' "$W/hits.tsv" > "$W/hits.cds.fna"
$MP/seqkit translate -T 1 "$W/hits.cds.fna" 2>/dev/null | $MP/seqkit replace -s -p '\*$' -r '' > "$W/hits.pep.faa"
$BL/blastp -query "$W/hits.pep.faa" -db "$W/proteome" -outfmt '6 qseqid sseqid bitscore' -max_target_seqs 5 -evalue 1e-10 \
    -num_threads "$THREADS" | sort -k1,1 -k3,3gr | awk '!s[$1]++' > "$W/rbh.tsv"
python3 - "$W" "$OUT" <<'PY' > reports/${STEP}.tsv
import csv, os, re, sys
w, out = sys.argv[1:3]
genes = {r["gene"]: r["trinity_gene"] for r in csv.DictReader(open(os.environ["GENES"]), delimiter="\t")}
top = {q: re.sub(r"_i\d+\.p\d+$", "", s) for q, s, _ in (l.split("\t") for l in open(f"{w}/rbh.tsv"))}
seqs = {g: [] for g in genes}
for b in open(f"{w}/ours.cds.fna").read().split(">")[1:]:
    h, s = b.split("\n", 1); g, sp = h.split("|"); seqs[g].append((sp, s.replace("\n", "")))
print("species\tdataset\tgene\tquery_cov\tstatus")
best = {}   # (species, gene) -> (coverage, CDS): longest-covering reciprocal ortholog over the species' data sets
for l in open(f"{w}/hits.tsv"):
    sp, ds, g, s, cov, note = l.rstrip("\n").split("\t")[:6]   # frameshift rows carry 2 extra fields
    if note == "ok":
        hit = top.get(f"{sp}|{ds}|{g}")
        note = "ok" if hit == genes[g] else f"not reciprocal (best hit {hit})"
        if note == "ok" and float(cov) > best.get((sp, g), (0, ""))[0]:
            best[(sp, g)] = (float(cov), s)
    print(f"{sp}\t{ds}\t{g}\t{cov}\t{note}")
for (sp, g), (cov, s) in best.items():
    seqs[g].append((sp, s))
for g, v in seqs.items():
    with open(f"{out}/{g}.cds.fna", "w") as fh:
        for sp, s in v:
            fh.write(f">{sp}\n{s}\n")
PY
python3 - <<'PY'
import csv, collections, os
c = collections.defaultdict(lambda: collections.Counter())
for r in csv.DictReader(open(f"reports/{os.environ['STEP']}.tsv"), delimiter="\t"):
    c[r["gene"]]["ok" if r["status"] == "ok" else "other"] += 1
for g, v in c.items():
    print(f"{g}: {v['ok']} accepted hits over all data sets, {v['other']} rejected")
PY
for f in "$OUT"/*.cds.fna; do echo "$(basename "$f" .cds.fna): $(grep -c '>' "$f") species"; done
echo "[$(date '+%F %T')] End $STEP"
