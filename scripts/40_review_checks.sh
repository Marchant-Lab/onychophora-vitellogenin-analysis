#!/usr/bin/env bash
# =============================================================================
# Step:       40_review_checks.sh
# Project:    onychophora-vitellogenin
# Purpose:    Checks requested in the co-author review of 2026-12-01:
#             (1) cricket contamination of A2 (fed live crickets for 10 days): are transcripts that FCS-GX assigned to
#                 insects biased towards A2, and where does the apolipophorin DN1190 (TPM 389 in A2 vs 209 in A3) fall
#                 in the LLTP tree (step 09)?
#             (2) origin of the E. rowelli TSA GKOI01 (whose Vg has TPM 0 in the whole-body libraries of step 28):
#                 tissue, sex and stage from the GenBank record;
#             (3) tissue, sex and stage of the public RNA-seq libraries (ENA metadata);
#             (4) LLTP genes located in the fragmented E. rowelli genome (step 08).
# Input:      results/22_fcs/gx/*.fcs_gx_report.txt, results/05_assembly_qc/salmon.isoform.TPM.not_cross_norm,
#             results/09_lltp_tree/treeA_region/iqtree.treefile, results/08_lltp_dataset/lltp_metadata.tsv,
#             docs/phase2_rnaseq.tsv; NCBI E-utilities and ENA portal (network)
# Output:     reports/40_review_checks.txt, reports/40_public_library_metadata.tsv
# Environment: system python3; conda "onychophora-phylo" (DendroPy)
# Usage:      bash scripts/40_review_checks.sh
# Depends on: 05, 08, 09, 22
# Author:     Sergio Marchant        Date: 2026-12-01
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
STEP=40_review_checks
mkdir -p logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
PY=$(conda info --base)/envs/onychophora-phylo/bin/python3
{
echo "== (1a) FCS-GX 'insects' division: A2 vs A3 expression (cricket contamination would be A2-biased)"
python3 - <<'PY'
import csv, glob, re
rep = [l.rstrip("\n").split("\t") for l in open(glob.glob("results/22_fcs/gx/*.fcs_gx_report.txt")[0]) if not l.startswith("#")]
tpm = {r[0]: [float(x) for x in r[1:3]] for r in csv.reader(open("results/05_assembly_qc/salmon.isoform.TPM.not_cross_norm"), delimiter="\t") if r[0]}
ins = [r for r in rep if r[5] == "anml:insects"]
orth = [r for r in ins if re.search(r"Gryll|Acheta|Teleogryll|Locust|Schistocerca|Laupala", r[7], re.I)]
for name, rows in (("insects division", ins), ("orthopteran top hit", orth)):
    a2 = sum(tpm.get(r[0], [0, 0])[0] for r in rows); a3 = sum(tpm.get(r[0], [0, 0])[1] for r in rows)
    print(f"{name}: {len(rows)} transcripts; summed TPM A2 {a2:.1f}, A3 {a3:.1f}")
b2 = sum(1 for r in ins if r[0] in tpm and tpm[r[0]][0] > 1 and tpm[r[0]][0] > 10 * tpm[r[0]][1])
b3 = sum(1 for r in ins if r[0] in tpm and tpm[r[0]][1] > 1 and tpm[r[0]][1] > 10 * tpm[r[0]][0])
print(f"insects-division transcripts > 10x higher in A2: {b2}; > 10x higher in A3: {b3}")
print("LLTP genes flagged by FCS-GX:", [r[0] for r in rep if re.match(r"TRINITY_DN(1190|566|206|386)_", r[0])] or "none")
PY
echo; echo "== (1b) nearest relatives of DN1190 in LLTP tree A (smallest clade with >= 6 tips)"
$PY - results/09_lltp_tree/treeA_region/iqtree.treefile <<'PY'
import sys, dendropy
t = dendropy.Tree.get(path=sys.argv[1], schema="newick", preserve_underscores=True)
for lf in t.leaf_node_iter():
    if "DN1190" in lf.taxon.label:
        n = lf.parent_node
        while len(list(n.leaf_iter())) < 6:
            n = n.parent_node
        for x in n.leaf_iter():
            print("  ", x.taxon.label)
PY
echo; echo "== (2) GenBank record of the E. rowelli TSA GKOI01"
id=$(curl -fsS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=nuccore&term=GKOI00000000&retmode=json" | python3 -c "import json,sys; print(json.load(sys.stdin)['esearchresult']['idlist'][0])")
curl -fsS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$id&rettype=gb&retmode=text" |
    grep -E 'DEFINITION|Assembly Name|/isolate|/sex|/tissue_type|/dev_stage|/geo_loc_name|/collection_date' | sed 's/^ */  /'
echo; echo "== (4) LLTP genes located in the E. rowelli genome GCA_003024985.2 (step 08; domains)"
grep 'GCA_003024985' results/08_lltp_dataset/lltp_metadata.tsv | cut -f4-6 | sed 's/^/  /' || echo "  none"
} > reports/${STEP}.txt

echo -e "run\tsample\tsample_title\ttissue\tsex\tdev_stage" > reports/40_public_library_metadata.tsv
for r in $(cut -f1 docs/phase2_rnaseq.tsv | grep -oE '[SE]RR[0-9]+'); do
    curl -fsS "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$r&result=read_run&fields=sample_accession,sample_title,tissue_type,sex,dev_stage" |
        tail -1 | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,($5==""?"not recorded":$5),($6==""?"not recorded":$6)}'
done >> reports/40_public_library_metadata.tsv
cat reports/${STEP}.txt; column -t -s$'\t' reports/40_public_library_metadata.tsv
echo "[$(date '+%F %T')] End $STEP"
