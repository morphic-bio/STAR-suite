#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
star=${STAR_BIN:-$root/core/legacy/source/STAR}
requant=${SLAM_REQUANT_BIN:-$root/slam/tools/slam_requant/slam_requant}
if [[ -n "${OUT_ROOT:-}" ]]; then
    mkdir -p "$OUT_ROOT"
    echo "Bulk SLAM regression outputs in $OUT_ROOT/bulk"
    python3 "$root/tests/slam/test_bulk_slam.py" "$star" "$OUT_ROOT/bulk" --requant "$requant" "$@"
else
    # Without OUT_ROOT the test works in its own scratch directory, which it
    # removes after a pass and keeps after a failure.
    python3 "$root/tests/slam/test_bulk_slam.py" "$star" --requant "$requant" "$@"
fi
