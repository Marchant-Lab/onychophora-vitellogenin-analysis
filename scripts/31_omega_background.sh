#!/usr/bin/env bash
# =============================================================================
# Step:       31_omega_background.sh
# Project:    onychophora-vitellogenin
# Purpose:    Absolute strength of selection: is Vg under purifying selection, not only
#             "not relaxed"? From the step-29 RELAX fits (no new runs): dN/dS of the test (placentotrophic) and
#             reference branches under MG94xREV with separate rates per branch set, and the share of codons in the
#             omega < 1 class of the RELAX alternative model, for Vg, Hc and every BUSCO background gene; percentile
#             of each focal value in the background. Also the global codeml M0 omega of the focal genes.
# Input:      results/29_selection_crossfamily/{focal,background}/*/relax.json, focal/*/codeml_M0/out.txt
# Output:     reports/31_omega_background.tsv, reports/31_omega_background_summary.tsv
# Environment: system python3 (standard library)
# Usage:      bash scripts/31_omega_background.sh
# Depends on: 29
# Author:     Sergio Marchant        Date: 2026-11-29
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
STEP=31_omega_background
mkdir -p logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
python3 scripts/utils/omega_background.py --test
python3 scripts/utils/omega_background.py results/29_selection_crossfamily reports/${STEP}.tsv reports/${STEP}_summary.tsv
column -t -s$'\t' reports/${STEP}_summary.tsv
echo "[$(date '+%F %T')] End $STEP"
