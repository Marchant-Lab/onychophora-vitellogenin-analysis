#!/usr/bin/env bash
# =============================================================================
# Step:       38_site_elevation.sh
# Project:    onychophora-vitellogenin
# Purpose:    Elevation of the collection site from digital elevation models: SRTM 30 m and ASTER 30 m
#             (OpenTopoData public API) and Open-Elevation, for the collection site of A2 and A3 (Hacienda El Roble,
#             Mesa de Los Santos; GPS). Reported elevation = median of the three models, rounded to 10 m.
# Input:      coordinates below (decimal degrees, WGS84)
# Output:     reports/38_site_elevation.tsv
# Environment: system python3 (standard library); internet access to api.opentopodata.org and api.open-elevation.com
# Usage:      bash scripts/38_site_elevation.sh
# Author:     Sergio Marchant        Date: 2026-11-29
# =============================================================================
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
STEP=38_site_elevation
mkdir -p logs reports
exec > >(tee -a "logs/${STEP}_$(date +%Y%m%d-%H%M%S).log") 2>&1
echo "[$(date '+%F %T')] Start $STEP | commit $(git rev-parse --short HEAD)"
python3 - > reports/${STEP}.tsv.tmp <<'PY'
import json, statistics, time, urllib.request
SITES = [("Hacienda El Roble, Mesa de Los Santos", 6.865639, -73.046806, "this study (GPS)")]
def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "dem-elevation-script"})
    for attempt in range(6):                             # the public APIs answer 503 when busy
        try:
            return json.load(urllib.request.urlopen(req, timeout=60))
        except OSError:
            time.sleep(30)
    return None                                          # service down: recorded as NA, median of the others
print("site\tlatitude\tlongitude\tcoordinates_source\tSRTM30m\tASTER30m\tOpenElevation\tmedian_m\treported_m")
for name, lat, lon, src in SITES:
    v = []
    for url in [f"https://api.opentopodata.org/v1/{ds}?locations={lat},{lon}" for ds in ("srtm30m", "aster30m")] + \
               [f"https://api.open-elevation.com/api/v1/lookup?locations={lat},{lon}"]:
        j = get(url)
        v.append(j["results"][0]["elevation"] if j else None)
        time.sleep(1.1)                                   # public API: 1 request per second
    ok = [x for x in v if x is not None]
    assert ok, "no elevation service answered"
    m = statistics.median(ok)
    print(f"{name}\t{lat}\t{lon}\t{src}\t" + "\t".join("NA" if x is None else f"{x:.0f}" for x in v) +
          f"\t{m:.0f}\t{round(m, -1):.0f}")
PY
mv reports/${STEP}.tsv.tmp reports/${STEP}.tsv
column -t -s$'\t' reports/${STEP}.tsv
echo "[$(date '+%F %T')] End $STEP"
