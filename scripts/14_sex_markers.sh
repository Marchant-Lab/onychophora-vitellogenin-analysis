#!/usr/bin/env bash
# =============================================================================
# Step:       14_sex_markers.sh
# Project:    onychophora-vitellogenin
# Purpose:    Try to infer the sex / reproductive state of A2 and A3 from marker expression (sex unknown).
# Input:      results/05_assembly_qc/, results/06_transdecoder/, data/ref/uniprot_sprot.fasta
# Output:     reports/14_sex_markers.txt
# Environment: none (system python3)
# Usage:      bash scripts/14_sex_markers.sh
# Depends on: 05, 06
# Author:     Sergio Marchant        Date: 2026-11-11
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
STEP=14_sex_markers
mkdir -p logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
python3 scripts/utils/sex_marker_report.py > reports/${STEP}.txt
cat reports/${STEP}.txt
echo "[$(date '+%F %T')] End $STEP"
