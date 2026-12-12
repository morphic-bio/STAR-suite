#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
core="$PWD/core/legacy/source"
make -C "$core" cbq-ordered-encoder
OUT_ROOT="$scratch/ordered" bash tests/run_cbq_ordered_encoder_smoke.sh
g++ -std=c++17 -O1 -ffunction-sections -fdata-sections -Wl,--gc-sections \
    -Islam/source -I"$core" tests/test_slam_cbq_io.cpp slam/source/SlamDump.cpp \
    slam/source/SlamReadBuffer.cpp "$core/CbqWriter.o" -lz -ldl -o "$scratch/test-io"
cd "$scratch"
./test-io
# Frozen from de6817f on little-endian Linux, before the writers were shared.
sha256sum -c - <<'SUMS'
4d66f74758924a7f3ae80966a78e3298c8ffdd3425e706fe0be692f8df9228e2  dump-v1
cfa6257ecd89ccdf8382600664f1a12652ce1b557ea4e02a8e18c864634ea9ee  dump-v2
7890ea34500745172f0d718b526981721673883e8d6c117def4b48027795c686  dump-v3
1ba3e1705fc11b5cc63817758514d683f2e051d51bb9abc81a523282f1b38343  vb-0
aa03043284ea494f571a25f49885dc66b2c0742c1b09736a0ec73d297320d937  plain-0
SUMS
encoder="$core/cbq_ordered_encoder"
: > empty.fq
"$encoder" --readFilesIn empty.fq --blockSize 64 --outFile empty-cli.cbq
cmp empty.cbq empty-cli.cbq
"$encoder" --readFilesIn one.fq two.fq --blockSize 90 -l 3 --outFile cli-pairs.cbq
cmp library-pairs.cbq cli-pairs.cbq
sed '1s/name/other/' two.fq > wrong.fq
if "$encoder" --readFilesIn one.fq wrong.fq --outFile wrong.cbq 2>error.log; then
    echo "CBQ encoder accepted mismatched mates" >&2
    exit 1
fi
grep -F 'read-name mismatch' error.log
"$encoder" --readFilesIn one.fq wrong.fq --no-validate-read-names --outFile unchecked.cbq
printf '@pair0\nACCTGATT\n+\nIIIIIIII\n' > input.fq
"$core/cbq_ordered_encoder" --readFilesIn input.fq --outFile cli.cbq
cmp library.cbq cli.cbq
if "$core/cbq_ordered_encoder" --readFilesIn input.fq --outFile /dev/full 2>error.log; then
    echo "CBQ encoder accepted a failed output" >&2
    exit 1
fi
grep -F /dev/full error.log
echo "PASS: CBQ encoder parity and late write handling"
