#!/usr/bin/env bash
# Historical script name. Check the production PfMulti parser without an
# alignment or any installed feature counter.
set -euo pipefail
cd "$(dirname "$0")/.."
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
core=core/legacy/source
"${CXX:-g++}" -std=c++11 -I"$core" -I"$core/htslib" -Icore/features/process_features/include \
    tests/test_pf_multi_config.cpp "$core/PfMultiConfig.cpp" -o "$scratch/config-test"
cd "$scratch"
./config-test
