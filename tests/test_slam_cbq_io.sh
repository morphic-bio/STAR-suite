#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
core="$PWD/core/legacy/source"
make -C "$core" cbq-ordered-encoder CbqWriter.o
g++ -std=c++17 -O1 -ffunction-sections -fdata-sections -Wl,--gc-sections \
    -Islam/source -I"$core" tests/test_slam_cbq_io.cpp slam/source/SlamDump.cpp \
    slam/source/SlamReadBuffer.cpp "$core/CbqWriter.o" -lz -ldl -o "$scratch/test-io"
cd "$scratch"
./test-io
printf '@pair0\nACCTGATT\n+\nIIIIIIII\n' > input.fq
"$core/cbq_ordered_encoder" --readFilesIn input.fq --outFile cli.cbq
cmp library.cbq cli.cbq
if "$core/cbq_ordered_encoder" --readFilesIn input.fq --outFile /dev/full 2>error.log; then
    echo "CBQ encoder accepted a failed output" >&2
    exit 1
fi
grep -F /dev/full error.log
echo "PASS: CBQ encoder parity and late write handling"
