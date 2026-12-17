#!/usr/bin/env bash
# =============================================================================
# Step:       44_vg_receptor.sh
# Project:    onychophora-vitellogenin
# Purpose:    The vitellogenin receptor (co-author request). Vg is taken up by oocytes through a receptor of the
#             low-density lipoprotein receptor (LDLR) family: in insects and crustaceans a "yolkless"-type receptor with
#             two clusters of ligand-binding (LDLa) repeats, in vertebrates (VLDLR) and nematodes (RME-2) a receptor with a
#             single cluster. (1) LDLR-family proteins of the Andean proteome: >= 2 LDLa (Pfam Ldl_recept_a) and >= 1
#             YWTD (Ldl_recept_b) repeats, longest ORF per gene, LDLa clusters (repeats closer than 100 aa), expression.
#             (2) The same family in the E. broadwayi genome and the TSA of Principapillatus hitoyensis and Euperipatoides
#             rowelli (miniprot, queries = Andean candidates + insect and mite Vg receptors). (3) Phylogeny of the
#             family with UniProt references (VgR of insects, crustaceans and a mite; insect lipophorin receptors; human
#             LDLR, VLDLR, LRP8, LRP1, LRP2, LRP4, LRP6 and SorLA; chicken VLDLR, the avian VgR; C. elegans RME-2;
#             Drosophila LRP4): MAFFT L-INS-i, ClipKIT smart-gap, IQ-TREE 3 (ModelFinder, 1,000 SH-aLRT and UFBoot).
# Input:      results/06_transdecoder/Trinity.fasta.transdecoder.pep, results/05_assembly_qc/salmon.gene.TPM.not_cross_norm,
#             data/ref/Pfam-A.hmm, data/ref/onychophora/{GCA_028023455.1,GKOF-GKOP,GJKN,GJKO}.fna; UniProt (network)
# Output:     results/44_vg_receptor/, reports/44_vg_receptor.tsv, reports/44_vg_receptor_placement.txt
# Environment: conda "onychophora-transcriptome-colombia" (HMMER), "onychophora-phylo" (miniprot, MAFFT, ClipKIT,
#             IQ-TREE 3, DendroPy)
# Usage:      bash scripts/44_vg_receptor.sh [threads=32]
# Depends on: 05, 06
# Author:     Sergio Marchant        Date: 2026-12-03
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
STEP=44_vg_receptor
THREADS=${1:-32}
OUT=results/$STEP; REF=data/ref/onychophora
E=$(conda info --base)/envs; TC=$E/onychophora-transcriptome-colombia/bin; PH=$E/onychophora-phylo/bin
mkdir -p "$OUT" logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
[[ -z $(git status --porcelain -- scripts docs) ]] || echo "WARNING: uncommitted changes in scripts/ or docs/"
$TC/hmmsearch -h | sed -n 2p; $PH/miniprot --version; $PH/iqtree3 --version | sed -n 1p

# 1. reference proteins (UniProt; cached)
REFS="P98163:VgR_Drosophila_melanogaster Q6X0I2:VgR_Solenopsis_invicta A0A6B7HKU0:VgR_Locusta_migratoria
Q1T728:VgR_Rhyparobia_maderae A0A7M7L114:VgR_Apis_mellifera A0A6J2K480:VgR_Bombyx_mandarina A0A8R2H3M4:VgR_Acyrthosiphon_pisum
A8TEF0:VgR_Penaeus_monodon G8Z9Y7:VgR_Macrobrachium_rosenbergii A0A164K5K2:VgR_Daphnia_magna A0A7R9M134:VgR_Oppiella_nova
Q9VBN2:LpR2_Drosophila_melanogaster Q9VBN0:LpR1_Drosophila_melanogaster Q7YW57:LpR_Aedes_aegypti O46131:LpR_Locusta_migratoria
Q2PGW2:LpR_Bombyx_mori A3KL83:LpR_Blattella_germanica A0A290G7Y7:LpR_Lepeophtheirus_salmonis
P01130:LDLR_Homo_sapiens P98155:VLDLR_Homo_sapiens Q14114:LRP8_Homo_sapiens P98165:VLDLR-VgR_Gallus_gallus
Q9U4E4:RME-2_Caenorhabditis_elegans Q07954:LRP1_Homo_sapiens P98164:LRP2_Homo_sapiens O75096:LRP4_Homo_sapiens
O75581:LRP6_Homo_sapiens Q92673:SORL1_Homo_sapiens Q9VXM0:LRP4_Drosophila_melanogaster"
if [[ ! -s $OUT/refs.faa ]]; then
    for r in $REFS; do
        acc=${r%%:*}; name=${r#*:}
        curl -fsS --retry 5 "https://rest.uniprot.org/uniprotkb/$acc.fasta" | sed "1s/.*/>REF|$name|$acc/" >> "$OUT/refs.faa.tmp"
    done
    mv "$OUT/refs.faa.tmp" "$OUT/refs.faa"
fi
echo "reference proteins: $(grep -c '>' "$OUT/refs.faa")"

# 2. LDLR-family proteins of the Andean proteome
$TC/hmmfetch data/ref/Pfam-A.hmm Ldl_recept_a > "$OUT/ldlr.hmm"; $TC/hmmfetch data/ref/Pfam-A.hmm Ldl_recept_b >> "$OUT/ldlr.hmm"
[[ -s $OUT/andean.domtbl ]] || $TC/hmmsearch --cut_ga --cpu "$THREADS" --domtblout "$OUT/andean.domtbl" "$OUT/ldlr.hmm" \
    results/06_transdecoder/Trinity.fasta.transdecoder.pep > /dev/null
python3 - "$OUT" <<'PY'
import collections, csv, re, sys
out = sys.argv[1]
dom = collections.defaultdict(list); L = {}
for l in open(f"{out}/andean.domtbl"):
    if l.startswith("#"):
        continue
    f = l.split()
    dom[f[0]].append((f[3], int(f[17]), int(f[18]))); L[f[0]] = int(f[2])
best = {}
for p in dom:
    g = p.split(".p")[0].rsplit("_i", 1)[0]
    if g not in best or L[p] > L[best[g]]:
        best[g] = p
keep = [p for p in best.values() if sum(d[0] == "Ldl_recept_a" for d in dom[p]) >= 2 and any(d[0] == "Ldl_recept_b" for d in dom[p])]
seqs, name = {}, None
for l in open("results/06_transdecoder/Trinity.fasta.transdecoder.pep"):
    if l.startswith(">"):
        name = l[1:].split()[0]; seqs[name] = [l.strip()]
    elif name:
        seqs[name].append(l.strip())
with open(f"{out}/andean_candidates.faa", "w") as fo, open(f"{out}/andean_domains.tsv", "w") as ft:
    ft.write("protein\tlength\tLDLa\tYWTD\tLDLa_clusters\theader\n")
    for p in sorted(keep, key=lambda x: -L[x]):
        a = sorted(d[1] for d in dom[p] if d[0] == "Ldl_recept_a")
        clusters = 1 + sum(1 for x, y in zip(a, a[1:]) if y - x > 100)
        g = p.split(".p")[0].rsplit("_i", 1)[0].replace("TRINITY_", "")
        fo.write(f">AND|Andean_peripatid|{g}\n" + "".join(seqs[p][1:]).rstrip("*") + "\n")
        ft.write(f"{p}\t{L[p]}\t{len(a)}\t{sum(d[0] == 'Ldl_recept_b' for d in dom[p])}\t{clusters}\t{seqs[p][0][:300]}\n")
print(f"Andean LDLR-family candidates: {len(keep)}")
PY

# 3. other onychophorans: miniprot (queries = Andean candidates + insect and mite VgR), translated models >= 600 aa with
#    >= 2 LDLa and >= 1 YWTD; one model per locus
python3 -c "
import sys
r=sys.stdin.read().split('>')[1:]
sys.stdout.write(''.join('>'+x for x in r if any(k in x.split('\n')[0] for k in ('VgR_Drosophila','VgR_Oppiella','VgR_Penaeus'))))" < "$OUT/refs.faa" > "$OUT/vgr_queries.faa"
cat "$OUT/andean_candidates.faa" "$OUT/vgr_queries.faa" > "$OUT/miniprot_queries.faa"
: > "$OUT/onychophora_models.faa"
for ds in GCA_028023455.1 GKOF GKOG GKOH GKOI GJKN GJKO GKOJ GKOK GKOL GKOM GKON GKOO GKOP; do
    [[ -s $REF/$ds.fna ]] || continue
    [[ -s $OUT/$ds.gff ]] || { $PH/miniprot --gff --trans -t "$THREADS" "$REF/$ds.fna" "$OUT/miniprot_queries.faa" > "$OUT/$ds.gff.tmp" 2> /dev/null \
        && mv "$OUT/$ds.gff.tmp" "$OUT/$ds.gff"; }
done
python3 - "$OUT" <<'PY' > "$OUT/onychophora_models.faa"
import glob, os, re, sys
out = sys.argv[1]
taxon = {"GCA_028023455.1": "Epiperipatus_broadwayi"}
taxon.update({k: "Euperipatoides_rowelli" for k in ("GKOF", "GKOG", "GKOH", "GKOI", "GJKN", "GJKO")})
taxon.update({k: "Principapillatus_hitoyensis" for k in ("GKOJ", "GKOK", "GKOL", "GKOM", "GKON", "GKOO", "GKOP")})
for gff in sorted(glob.glob(f"{out}/*.gff")):
    ds = os.path.basename(gff)[:-4]
    loci = []    # (contig, start, end, length, protein) of the best model per locus
    prot = None
    for l in open(gff):
        if l.startswith("##PAF"):
            f = l.split("\t"); prot = None
        elif l.startswith("##STA"):
            prot = l.split("\t")[1].strip().replace("*", "")
        elif "\tmRNA\t" in l and prot:
            f = l.split("\t"); c, s, e = f[0], int(f[3]), int(f[4])
            if len(prot) >= 600:
                for i, x in enumerate(loci):
                    if x[0] == c and s < x[2] and e > x[1]:
                        if len(prot) > x[3]:
                            loci[i] = (c, s, e, len(prot), prot)
                        break
                else:
                    loci.append((c, s, e, len(prot), prot))
            prot = None
    for c, s, e, n, p in loci:
        print(f">ONY|{taxon[ds]}|{ds}_{c}_{s}\n{p}")
PY
$TC/hmmsearch --cut_ga --cpu "$THREADS" --domtblout "$OUT/onychophora_models.domtbl" "$OUT/ldlr.hmm" "$OUT/onychophora_models.faa" > /dev/null
python3 - "$OUT" <<'PY'
import collections, sys
out = sys.argv[1]
c = collections.defaultdict(collections.Counter)
for l in open(f"{out}/onychophora_models.domtbl"):
    if not l.startswith("#"):
        f = l.split(); c[f[0]][f[3]] += 1
keep = {k for k, v in c.items() if v["Ldl_recept_a"] >= 2 and v["Ldl_recept_b"] >= 1}
seqs = open(f"{out}/onychophora_models.faa").read().split(">")[1:]
with open(f"{out}/onychophora_models.ldlr.faa", "w") as f:
    for s in seqs:
        if s.split("\n")[0] in keep:
            f.write(">" + s)
print(f"LDLR-family models in other onychophorans: {len(keep)}")
PY

# 4. phylogeny
cat "$OUT/refs.faa" "$OUT/andean_candidates.faa" "$OUT/onychophora_models.ldlr.faa" | sed 's/[|]/__/g' > "$OUT/family.faa"
[[ -s $OUT/family.aln.faa ]] || $PH/mafft --localpair --maxiterate 1000 --thread "$THREADS" "$OUT/family.faa" > "$OUT/family.aln.faa" 2> /dev/null
$PH/clipkit "$OUT/family.aln.faa" -m smart-gap -o "$OUT/family.trim.faa" > "$OUT/clipkit.log"
[[ -s $OUT/iqtree.treefile ]] || $PH/iqtree3 -s "$OUT/family.trim.faa" -m MFP -B 1000 -alrt 1000 -T AUTO --threads-max "$THREADS" \
    --seed 20261203 --prefix "$OUT/iqtree" --quiet
grep -E '^Best-fit model' "$OUT/iqtree.iqtree" || true

# 5. placement of each onychophoran sequence: the reference sequences of the smallest clade (>= 2 references) that
#    contains it, with its support; rooted on the large multi-cluster receptors (LRP1, LRP2) as an assumption
$PH/python3 - "$OUT" > reports/${STEP}_placement.txt <<'PY'
import sys, dendropy
out = sys.argv[1]
t = dendropy.Tree.get(path=f"{out}/iqtree.treefile", schema="newick", preserve_underscores=True)
out_tips = [l for l in t.leaf_node_iter() if "LRP1_Homo" in l.taxon.label or "LRP2_Homo" in l.taxon.label]
mrca = t.mrca(taxa=[l.taxon for l in out_tips])
t.reroot_at_edge(mrca.edge, update_bipartitions=False) if mrca.parent_node else None
for lf in t.leaf_node_iter():
    lab = lf.taxon.label
    if not (lab.startswith("AND__") or lab.startswith("ONY__")):
        continue
    n = lf.parent_node
    while n is not None and sum(1 for x in n.leaf_iter() if x.taxon.label.startswith("REF__")) < 2:
        n = n.parent_node
    refs = sorted({x.taxon.label.split("__")[1] for x in n.leaf_iter() if x.taxon.label.startswith("REF__")}) if n else []
    print(f"{lab}\tsupport {n.label if n is not None else 'NA'}\tnearest references: {', '.join(refs)}")
PY
cat reports/${STEP}_placement.txt

# 6. summary table of the Andean candidates (domains, clusters, expression, best Swiss-Prot hit from TransDecoder)
python3 - "$OUT" > reports/${STEP}.tsv <<'PY'
import csv, re, sys
out = sys.argv[1]
tpm = {r[0]: r[1:3] for r in csv.reader(open("results/05_assembly_qc/salmon.gene.TPM.not_cross_norm"), delimiter="\t") if r[0]}
place = {l.split("\t")[0].split("__")[-1]: l.split("\t", 1)[1].strip() for l in open(f"reports/44_vg_receptor_placement.txt")
         if l.startswith("AND__")}
print("gene\tlength_aa\tORF_type\tLDLa\tYWTD\tLDLa_clusters\tTPM_A2\tTPM_A3\tbest_SwissProt_hit\tplacement")
for r in csv.DictReader(open(f"{out}/andean_domains.tsv"), delimiter="\t"):
    g = r["protein"].split(".p")[0].rsplit("_i", 1)[0]
    orf = re.search(r"ORF type:(\S+?)[ ,]", r["header"]); sp = re.search(r"sp\|(\w+)\|(\w+)\|([\d.]+)", r["header"])
    print(f"{g.replace('TRINITY_', '')}\t{r['length']}\t{orf.group(1) if orf else 'NA'}\t{r['LDLa']}\t{r['YWTD']}\t{r['LDLa_clusters']}\t"
          f"{float(tpm[g][0]):.1f}\t{float(tpm[g][1]):.1f}\t{sp.group(2) + ' ' + sp.group(3) + '%' if sp else 'NA'}\t"
          f"{place.get(g.replace('TRINITY_', ''), 'NA')}")
PY
column -t -s$'\t' reports/${STEP}.tsv | cut -c1-250
echo "[$(date '+%F %T')] End $STEP"
