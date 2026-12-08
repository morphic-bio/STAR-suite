"""Exercise feature UMI grouping from paired FASTQs to the output MEX.

Default (connected component): every chain of one-mismatch UMIs in a cell is one molecule.
--umi_dedup directional (UMI-tools): UMI b joins neighbour a only if reads(a) >= 2 * reads(b) - 1.
Each case lists the expected counts for both rules.
"""

import gzip
import random
import subprocess
import sys
import tempfile
from pathlib import Path


GUIDES = {"guideA": "ACCTTACCGGTAGTCCGACT", "guideB": "GGATCGAACTAGTTCCAGAC"}


def cases(length, mode):
    def pick(component, directional):
        return directional if mode == "directional" else component

    parent = "TGCAGTACGATCTGAC"[:length]
    for pos, original in enumerate(parent):
        for alt in "ACGT":
            if alt != original:
                child = parent[:pos] + alt + parent[pos + 1:]
                # One read each: 1 >= 2 * 1 - 1, so both rules merge.
                yield f"base {pos + 1} to {alt}", [("guideA", parent), ("guideA", child)], {"guideA": 1}

    # Positions 1 and 5 are the high bits of two different packed bytes.
    bridge = "A" + parent[1:]
    distant = bridge[:4] + "C" + bridge[5:]
    yield "identical", [("guideA", parent)] * 2, {"guideA": 1}
    yield "two mismatches", [("guideA", parent), ("guideA", distant)], {"guideA": 2}
    yield "transitive", [("guideA", umi) for umi in (parent, bridge, distant)], {"guideA": 1}
    yield "competing guides", [("guideA", parent)] * 2 + [("guideB", bridge)], {"guideA": 1}
    yield "tied guides", [("guideA", parent), ("guideB", bridge)], {}
    a, b = ("guideA", parent), ("guideA", bridge)
    yield "error satellite", [a] * 3 + [b], {"guideA": 1}
    yield "boundary 5 and 3", [a] * 5 + [b] * 3, {"guideA": 1}  # 5 >= 2 * 3 - 1
    yield "supported pair 5 and 4", [a] * 5 + [b] * 4, pick({"guideA": 1}, {"guideA": 2})
    yield "supported chain 20, 18, 25", [a] * 20 + [b] * 18 + [("guideA", distant)] * 25, pick({"guideA": 1}, {"guideA": 3})
    yield "error chain 20, 3, 1", [a] * 20 + [b] * 3 + [("guideA", distant)], {"guideA": 1}
    yield "supported pair, two guides", [a] * 5 + [("guideB", bridge)] * 5, pick({}, {"guideA": 1, "guideB": 1})


def run(binary, root, length, mode=None):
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
        for name, reads, counts in cases(length, mode):
            barcode = "".join(rng.choices("ACGT", k=16))
            assert barcode not in expected
            expected[barcode] = (name, counts)
            for guide, umi in reads:
                for handle, sequence in ((r1, barcode + umi), (r2, GUIDES[guide])):
                    handle.write(f"@read{read_count}\n{sequence}\n+\n{'I' * len(sequence)}\n")
                read_count += 1
    whitelist = root / "whitelist.txt"
    whitelist.write_text("\n".join(expected) + "\n")
    command = [binary, "-w", whitelist, "-f", panel, "-d", output, "-u", str(length),
               "-m", "0", "-o", "0", inputs]
    if mode:
        command[1:1] = ["--umi_dedup", mode]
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
    return [f"{length} bp, {mode or 'default'}, {name}: expected {counts}, got {observed[cell]}"
            for cell, (name, counts) in expected.items() if observed[cell] != counts]


if __name__ == "__main__":
    binary = Path(sys.argv[1]).resolve(strict=True)
    # The older counter in core/features/feature_barcodes has only the default rule.
    default_only = sys.argv[2:] == ["--default-only"]
    assert len(sys.argv) == 2 or default_only, "usage: test_umi_neighbors.py BINARY [--default-only]"
    with tempfile.TemporaryDirectory(prefix="star_feature_umi_neighbors_") as tmp:
        errors = []
        for length in (9, 10, 11, 12, 16):
            for mode in (None,) if default_only else (None, "directional"):
                errors.extend(run(binary, Path(tmp) / f"{length}_{mode}", length, mode))
        if not default_only:
            errors.extend(run(binary, Path(tmp) / "10_component", 10, "component"))
        bad = None if default_only else subprocess.run([binary, "--umi_dedup", "cluster", "-w", "x", "-f", "y", "-d", tmp, tmp],
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if bad and (bad.returncode == 0 or "--umi_dedup must be component or directional" not in bad.stdout):
            errors.append(f"--umi_dedup cluster was not refused: {bad.returncode} {bad.stdout[-300:]}")
    if errors:
        sys.exit("\n".join(errors))
    print("PASS: all single substitutions and component controls at 9, 10, 11, 12 and 16 bases, "
          + ("default UMI grouping" if default_only else "default and directional UMI grouping"))
