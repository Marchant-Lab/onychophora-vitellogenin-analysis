#!/usr/bin/env bash
# =============================================================================
# Step:       20_phase2_lltp.sh
# Project:    onychophora-vitellogenin
# Purpose:    locate LLTP genes in the public onychophoran assemblies of step 15 as in step 08
#             (miniprot with the step-08 queries, greedy non-overlapping hits per transcript, hmmsearch --cut_ga with the
#             LLTP models) and classify each hit by its best blastp match among our classified LLTPs (Vg DN206, MTP
#             DN386, apoLp DN1190 / DN566) plus its domain architecture. Runs on the assemblies present; rerun when 15
#             has finished.
# Input:      results/15_public_rnaseq/<run>.fna, docs/phase2_rnaseq.tsv, results/08_lltp_dataset/work/miniprot_queries.faa
# Output:     results/20_phase2_lltp/, reports/20_phase2_lltp.tsv (one row per run and LLTP class)
# Environment: conda "onychophora-phylo" (miniprot, HMMER, seqkit) + "onychophora-transcriptome-colombia" (BLAST+)
# Usage:      bash scripts/20_phase2_lltp.sh [threads=16]
# Depends on: 08, 15
# Author:     Sergio Marchant        Date: 2026-11-14
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=20_phase2_lltp
THREADS=${1:-16}
Q=results/08_lltp_dataset/work/miniprot_queries.faa
HMM=data/ref/queries/lltp.hmm
OUT=results/$STEP
mkdir -p "$OUT" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate onychophora-phylo
miniprot --version

# our classified LLTPs (Table 2) as the classification reference
seqkit grep -r -p 'DN206_c0_g1$|DN386_c0_g1$|DN1190_c0_g1$|DN566_c0_g2$' "$Q" |
    seqkit replace -p '.*DN206_c0_g1$' -r 'Vg' | seqkit replace -p '.*DN386_c0_g1$' -r 'MTP' |
    seqkit replace -p '.*DN1190_c0_g1$' -r 'apoLp-1' | seqkit replace -p '.*DN566_c0_g2$' -r 'apoLp-2' > "$OUT/classes.faa"

: > "$OUT/phase2.faa"
tail -n +2 docs/phase2_rnaseq.tsv | while IFS=$'\t' read -r run _ taxon _; do
    fna=results/15_public_rnaseq/$run.fna
    [[ -s $fna ]] || { echo "$run: assembly not ready, skipped"; continue; }
    tag="Onychophora|${taxon// /_}|$run"
    [[ -s $OUT/$run.paf ]] || { miniprot -t "$THREADS" --trans "$fna" "$Q" > "$OUT/$run.paf.tmp" 2> /dev/null &&
        mv "$OUT/$run.paf.tmp" "$OUT/$run.paf"; }
    awk -F'\t' -v OFS='\t' '/^##STA/ {print row, $2; next} {split($14, a, ":"); row = a[3] OFS $6 OFS $8 OFS $9}' "$OUT/$run.paf" |
        sort -t$'\t' -k1,1gr |
        awk -F'\t' -v tag="$tag" '
            { for (i = 1; i <= n; i++) if (t[i] == $2 && $3 < e[i] && $4 > b[i]) next
              n++; t[n] = $2; b[n] = $3; e[n] = $4
              print ">" tag ":" $2 ":" $3 "-" $4 "\n" $5 }' >> "$OUT/phase2.faa"
done
seqkit replace -s -p '\*' -r 'X' "$OUT/phase2.faa" | seqkit seq -m 100 > "$OUT/phase2.clean.faa"

# completeness of each assembly (BUSCO metazoa_odb10 on the longest isoform per Trinity gene, as in step 05), so
# that "not detected" can be read against it; Iso-Seq read sets are used as they are
conda activate onychophora-transcriptome-colombia
: > "$OUT/busco.tsv"
tail -n +2 docs/phase2_rnaseq.tsv | cut -f1 | while read -r run; do
    fna=results/15_public_rnaseq/$run.fna; b=$OUT/busco_$run
    [[ -s $fna ]] || continue
    if [[ ! -s $b/short_summary.txt ]]; then
        if grep -q -m1 '^>TRINITY_' "$fna"; then
            "$(dirname "$(readlink -f "$(which Trinity)")")/util/misc/get_longest_isoform_seq_per_trinity_gene.pl" "$fna" > "$OUT/$run.longest.fna"
        else cp "$fna" "$OUT/$run.longest.fna"; fi
        (conda activate onychophora-busco && busco -i "$OUT/$run.longest.fna" -m transcriptome --offline -f -c "$THREADS" \
            -l "$PWD/data/ref/busco_downloads/lineages/metazoa_odb10" --out_path "$OUT" -o "busco_$run") > "$OUT/busco_$run.log" 2>&1
        cp "$b/short_summary.specific.metazoa_odb10.busco_$run.txt" "$b/short_summary.txt"
        rm -f "$OUT/$run.longest.fna"
    fi
    printf "%s\t%s\n" "$run" "$(grep -m1 'C:' "$b/short_summary.txt" | tr -d ' \t' | cut -d'[' -f1)" >> "$OUT/busco.tsv"
done
cat "$OUT/busco.tsv"
conda activate onychophora-phylo

# domains (VWD alone is not diagnostic) and best match among our classified LLTPs
hmmsearch --cut_ga --cpu "$THREADS" --domtblout "$OUT/phase2.domtbl" "$HMM" "$OUT/phase2.clean.faa" > /dev/null
awk '!/^#/ && $4 != "VWD" {print $1}' "$OUT/phase2.domtbl" | sort -u > "$OUT/lltp.ids"
seqkit grep -f "$OUT/lltp.ids" "$OUT/phase2.clean.faa" > "$OUT/phase2_lltp.faa"
conda activate onychophora-transcriptome-colombia
blastp -query "$OUT/phase2_lltp.faa" -subject "$OUT/classes.faa" -outfmt '6 qseqid sseqid pident length qlen slen bitscore' \
    -max_hsps 1 -evalue 1e-10 | sort -k1,1 -k7,7gr | awk '!s[$1]++' > "$OUT/best_class.tsv"
python3 - "$OUT/phase2_lltp.faa" "$OUT/phase2.domtbl" "$OUT/best_class.tsv" docs/phase2_rnaseq.tsv "$OUT/busco.tsv" > reports/${STEP}.tsv <<'PY'
import sys
from collections import defaultdict
fa, dom, best, runs = sys.argv[1:5]
busco = dict(l.rstrip("\n").split("\t") for l in open(sys.argv[5]) if "\t" in l)
length, seq = {}, None
for l in open(fa):
    if l.startswith(">"): seq = l[1:].split()[0]; length[seq] = 0
    else: length[seq] += len(l.strip())
doms = defaultdict(set)
for l in open(dom):
    if not l.startswith("#"):
        f = l.split(); doms[f[0]].add(f[3])
cls = {f[0]: (f[1], float(f[2]), int(f[3])) for f in (l.split("\t") for l in open(best))}
meta = {r.split("\t")[0]: r.rstrip("\n").split("\t") for r in list(open(runs))[1:]}
print("run\ttaxon\tfamily\treproductive_mode\tBUSCO_metazoa\tclass\thits\tlongest_aa\tidentity_to_ours_pct\tdomains_of_longest\tlongest_id")
rows = defaultdict(list)
for s, L in length.items():
    run = s.split("|")[2].split(":")[0]
    c = cls.get(s, ("unclassified", 0, 0))[0].split("-")[0]
    rows[(run, c)].append((L, s))
import os
for run, m in meta.items():
    if not os.path.exists(f"results/15_public_rnaseq/{run}.fna"):
        print(f"{run}\t{m[2]}\t{m[3]}\t{m[4]}\tNA\tassembly pending\tNA\tNA\tNA\tNA\tNA"); continue
    for c in ("Vg", "apoLp", "MTP", "unclassified"):
        h = sorted(rows.get((run, c), []), reverse=True)
        if not h and c == "unclassified": continue
        L, s = h[0] if h else (0, "NA")
        ident = f"{cls[s][1]:.1f}" if s in cls else "NA"
        print(f"{run}\t{m[2]}\t{m[3]}\t{m[4]}\t{busco.get(run, 'NA')}\t{c}\t{len(h)}\t{L}\t{ident}\t{','.join(sorted(doms.get(s, []))) or 'NA'}\t{s}")
PY
column -t -s$'\t' reports/${STEP}.tsv | cut -c1-220
echo "[$(date '+%F %T')] End $STEP"
