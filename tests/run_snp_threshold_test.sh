#!/bin/bash
# Run the SNP threshold auto-estimation unit tests

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
SOURCE_DIR="${ROOT_DIR}/slam/source"
TEST_DIR="${ROOT_DIR}/tests/slam"

test_binary=$(mktemp)
trap 'rm -f "$test_binary"' EXIT
core="$ROOT_DIR/core/legacy/source"
g++ -std=c++17 -O2 -pthread -I"$SOURCE_DIR" -I"$core" \
    "$TEST_DIR/test_snp_threshold.cpp" "$SOURCE_DIR"/{SlamQuant,SlamSolver,SlamCompat,SlamDump,SlamReadBuffer,SlamVarianceAnalysis}.cpp \
    "$core/htslib/libhts.a" -lz -o "$test_binary"
"$test_binary"
