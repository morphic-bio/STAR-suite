#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
star=${STAR_BIN:-$root/core/legacy/source/STAR}
requant=${SLAM_REQUANT_BIN:-$root/slam/tools/slam_requant/slam_requant}
out=${OUT_ROOT:-$(mktemp -d "${TMPDIR:-/tmp}/star-slam-bulk.XXXXXXXX")}
mkdir -p "$out"
echo "Bulk SLAM regression outputs in $out/bulk"
python3 "$root/tests/slam/test_bulk_slam.py" "$star" "$out/bulk" --requant "$requant" "$@"
