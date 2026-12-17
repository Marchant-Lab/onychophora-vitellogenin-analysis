#!/usr/bin/env bash
# =============================================================================
# Step:       00_setup_environment.sh
# Project:    onychophora-vitellogenin
# Purpose:    Create (or update) every project conda environment defined in envs/.
# Input:      envs/*.yml (environment name = file name)
# Output:     one conda environment per envs/*.yml
# Environment: conda (or mamba) base
# Usage:      bash scripts/00_setup_environment.sh
# Depends on: —
# Author:     Sergio Marchant        Date: 2026-11-07
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

STEP=00_setup_environment
mkdir -p logs
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"

# mamba prompts without -y; plain conda is forced to libmamba (this server's .condarc says "classic", >20 min solves)
if command -v mamba >/dev/null; then CONDA=(mamba); Y=(-y); else CONDA=(conda); Y=(--solver=libmamba); fi
for YML in envs/*.yml; do
    ENV=$(basename "$YML" .yml)
    if conda env list | awk '{print $1}' | grep -qx "$ENV"; then
        "${CONDA[@]}" env update "${Y[@]}" -n "$ENV" -f "$YML" --prune
    else
        "${CONDA[@]}" env create "${Y[@]}" -n "$ENV" -f "$YML"
    fi
    # R packages not on conda (one per line in envs/<env>.cran.txt), installed from CRAN into the env
    if [[ -f envs/$ENV.cran.txt ]]; then
        conda run -n "$ENV" Rscript -e "p <- readLines('envs/$ENV.cran.txt'); p <- p[!p %in% rownames(installed.packages())];
            if (length(p)) install.packages(p, repos = 'https://cloud.r-project.org')
            for (x in readLines('envs/$ENV.cran.txt')) cat('CRAN', x, as.character(packageVersion(x)), '\n')"
    fi
    conda list -n "$ENV"
done

echo "[$(date '+%F %T')] End $STEP"
