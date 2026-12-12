"""Exercise feature UMI connected components from paired FASTQs to the output MEX."""

import gzip
from itertools import product
import random
import subprocess
import sys
import tempfile
from pathlib import Path


GUIDES = {"guideA": "ACCTTACCGGTAGTCCGACT", "guideB": "GGATCGAACTAGTTCCAGAC"}


def cases(length):
    parent = "TGCAGTACGATCTGAC"[:length]
    for pos, original in enumerate(parent):
        for alt in "ACGT":
            if alt != original:
                child = parent[:pos] + alt + parent[pos + 1:]
                yield f"base {pos + 1} to {alt}", [("guideA", parent), ("guideA", child)], {"guideA": 1}

    # Positions 1 and 5 are the high bits of two different packed bytes.
    bridge = "A" + parent[1:]
    distant = bridge[:4] + "C" + bridge[5:]
    yield "identical", [("guideA", parent)] * 2, {"guideA": 1}
    yield "two mismatches", [("guideA", parent), ("guideA", distant)], {"guideA": 2}
    yield "transitive", [("guideA", umi) for umi in (parent, bridge, distant)], {"guideA": 1}
    yield "competing guides", [("guideA", parent)] * 2 + [("guideB", bridge)], {"guideA": 1}
    yield "tied guides", [("guideA", parent), ("guideB", bridge)], {}

    # Every start vertex of a 7-dimensional binary cube has 21 distance-two
    # neighbors and 35 distance-three neighbors. Traversal must grow the FIFO
    # twice without dropping the intermediates connecting the outer layers.
    # Each vertex has a private leaf. Adjacent vertices use different leaf
    # bases so dropping a vertex from the queue strands its leaf.
    cube = []
    for bits in product("AC", repeat=7):
        leaf = "AG"[bits.count("C") % 2]
        for marker in ("T", leaf):
            cube.append(("guideA", "".join(bits) + marker + parent[8:]))
    yield "wide component", cube, {"guideA": 1}


def run(binary, root, length, cb_length=16):
    inputs = root / "reads"
    inputs.mkdir(parents=True)
    output = root / "output"
    output.mkdir()
    panel = root / "features.csv"
    panel.write_text("name,sequence\n" + "".join(f"{g},{s}\n" for g, s in GUIDES.items()))

    rng = random.Random(42)
    expected = {}
    read_count = 0
    with gzip.open(inputs / "test_R1_001.fastq.gz", "wt") as r1, gzip.open(
        inputs / "test_R2_001.fastq.gz", "wt"
    ) as r2:
        for name, reads, counts in cases(length):
            barcode = "".join(rng.choices("ACGT", k=cb_length))
            assert barcode not in expected
            expected[barcode] = (name, counts)
            for guide, umi in reads:
                for handle, sequence in ((r1, barcode + umi), (r2, GUIDES[guide])):
                    handle.write(f"@read{read_count}\n{sequence}\n+\n{'I' * len(sequence)}\n")
                read_count += 1
    whitelist = root / "whitelist.txt"
    whitelist.write_text("\n".join(expected) + "\n")
    command = [binary, "-w", whitelist, "-f", panel, "-d", output, "-u", str(length),
               "-b", str(cb_length), "-m", "0", "-o", "0", inputs]
    proc = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    mex = output / "reads"
    if proc.returncode or not (mex / "matrix.mtx").exists():
        raise RuntimeError(f"{command} failed\n{proc.stdout}")

    barcodes = (mex / "barcodes.txt").read_text().splitlines()
    guides = (mex / "features.txt").read_text().splitlines()
    assert set(guides) == GUIDES.keys() and set(barcodes) <= expected.keys()
    stats = (mex / "stats.txt").read_text().splitlines()
    assert f"Total feature counts {read_count}" in stats, "Reads lost before UMI correction"
    rows = [line.split() for line in (mex / "matrix.mtx").read_text().splitlines()
            if not line.startswith("%")]
    assert list(map(int, rows[0])) == [len(guides), len(barcodes), len(rows) - 1]
    observed = {cell: {} for cell in expected}
    for row, col, count in rows[1:]:
        observed[barcodes[int(col) - 1]][guides[int(row) - 1]] = float(count)
    return [f"{cb_length} bp cell barcode, {length} bp UMI, {name}: expected {counts}, got {observed[cell]}"
            for cell, (name, counts) in expected.items() if observed[cell] != counts]


if __name__ == "__main__":
    binary = Path(sys.argv[1]).resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="star_feature_umi_neighbors_") as tmp:
        errors = []
        for length in range(9, 17):
            errors.extend(run(binary, Path(tmp) / str(length), length))
        # The first UMI byte follows three barcode bytes in the combined key.
        errors.extend(run(binary, Path(tmp) / "short-barcode", 10, 12))
    if errors:
        sys.exit("\n".join(errors))
    print("PASS: all single substitutions and component controls at 9 through 16 bases")
