"""Exercise feature UMI correction from paired FASTQs to the output MEX."""

import gzip
from itertools import combinations, product
import random
import subprocess
import sys
import tempfile
from pathlib import Path


GUIDES = {"guideA": "ACCTTACCGGTAGTCCGACT", "guideB": "GGATCGAACTAGTTCCAGAC",
          "guideC": "TCCATGTCATGCTAGCTGAT"}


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


def vote_cases(length, exclusive=False):
    a, b, c = "guideA", "guideB", "guideC"
    u = "TGCAGTACGATCTGACT"[:length]
    yield "one feature", [(a, u)] * 2, {a: 1}
    yield "unequal shared", [(a, u)] * 3 + [(b, u)], {} if exclusive else {a: 1}
    yield "equal shared", [(a, u), (b, u)], {}
    yield "4-3-2", [(a, u)] * 4 + [(b, u)] * 3 + [(c, u)] * 2, {} if exclusive else {a: 1}
    yield "two leaders", [(a, u)] * 4 + [(b, u)] * 4 + [(c, u)] * 2, {}


def threshold_cases(length, cutoff):
    u = "ACGTTGACAGCT"[:length]
    a, b, c = "guideA", "guideB", "guideC"
    yield "below half", [(a, u)] * 4 + [(b, u)] * 3 + [(c, u)] * 2, (
        {a: 1, b: 1, c: 1} if cutoff == 0 else {})
    yield "exactly half", [(a, u)] * 3 + [(b, u)] * 2 + [(c, u)], (
        {a: 1, b: 1, c: 1} if cutoff == 0 else {})
    yield "above half", [(a, u)] * 4 + [(b, u)] * 2 + [(c, u)], (
        {a: 1, b: 1, c: 1} if cutoff == 0 else {a: 1})


def legacy_cases(length):
    yield from vote_cases(length)
    a, b = "guideA", "guideB"
    u = "TGCAGTACGATCTGACT"[:length]
    v = "A" + u[1:]
    w = v[:-1] + ("A" if v[-1] != "A" else "G")
    for pos, original in enumerate(u):
        for alt in "ACGT":
            if original == alt:
                continue
            neighbor = u[:pos] + alt + u[pos+1:]
            yield f"weaker UMI at {pos}", [(a, u)] * 2 + [(a, neighbor)], {a: 1}
    # Stress repeated buffer growth with many nodes and votes.
    # Adjacent vertices alternate features, so no vote can move.
    cube = []
    for bits in product("AC", repeat=7):
        umi = "".join(bits) + u[7:]
        winner = (a, b)[bits.count("C") % 2]
        cube.extend([(winner, umi)] * 2)
    yield "wide legacy component", cube, {a: 64, b: 64}
    yield "isolated after wide component", [(a, u)], {a: 1}
    yield "separate features", [(a, u)] * 3 + [(b, v)], {a: 1, b: 1}
    yield "equal UMIs", [(a, u), (a, v)], {a: 1}
    # Put the other guide at the selected destination. An erroneous tie
    # break would produce two molecules instead of dropping the tied vote.
    for pos in range(length):
        for left, right in combinations("ACGT", 2):
            low = u[:pos] + left + u[pos + 1:]
            high = u[:pos] + right + u[pos + 1:]
            yield f"equal {left}/{right} at {pos}", [(a, low), (a, high), (b, high), (b, high)], {}
    yield "depth before sequence", [(a, v)] * 2 + [(a, u)] + [(b, v)] * 3, {}
    yield "tie order across packed bytes", [(a, u)] * 3 + [(a, v)] + [(a, w)] * 3 + [(b, u)] * 4, {a: 1}
    yield "equal support chain", [(a, 'A' * length), (a, 'C' + 'A' * (length-1)),
                                  (a, 'CC' + 'A' * (length-2))], {a: 2}
    yield "one hop", [(a, u)] * 5 + [(a, v)] * 3 + [(a, w)], {a: 2}
    yield "two equally strong neighbors", [(a, u)] * 3 + [(a, v)] + [(a, w)] * 3, {a: 2}
    yield "vote after correction", [(a, u)] * 3 + [(a, v)] * 2 + [(b, u)] * 4, {a: 1}
    yield "tie after correction", [(a, u)] * 3 + [(a, v)] * 2 + [(b, u)] * 5, {}
    yield "split shared source", [(a, u)] * 3 + [(a, v)] + [(b, v)] + [(b, w)] * 2, {a: 1, b: 1}
    yield "strongest neighbor", [(a, u)] * 2 + [(a, v)] + [(a, w)] * 3 + [(b, w)] * 3, {a: 2}


def unique_cases(length):
    yield from vote_cases(length)
    a, b, c = GUIDES
    u = "TGCAGTACGATC"
    neighbor = "A" + u[1:]
    yield "adjacent singletons", [(a, u), (a, neighbor)], {a: 2}
    yield "separate votes", [(a, u), (b, u), (a, neighbor)], {a: 1}
    yield "last wins after tie", [(a, u), (b, u), (c, u), (c, u)], {c: 1}


def weighted_cases(length, reverse, minimum):
    # The fixture uses fixed barcodes in generation order. With seed 20261220
    # the same UMI with 4/3/2 reads draws 7, 1 and 5 in three different cells.
    a, b, c = GUIDES
    u = "TGCAGTACGATC"
    votes = [(a, u)] * 4 + [(b, u)] * 3 + [(c, u)] * 2
    tie = [(a, u), (b, u)]
    if reverse:
        votes.reverse()
        tie.reverse()
    yield "minority", votes, {c: 1}
    yield "tie", tie, {b: 1} if minimum < 2 else {}
    yield "strongest", votes, {a: 1}
    yield "middle", votes, {b: 1}
    yield "neighbors", [(a, u), (a, "A" + u[1:])], {a: 2} if minimum == 0 else {}


def run(binary, root, length, cb_length=16, *, inputs_for=cases, flags=(), reverse=False):
    inputs = root / "reads"
    inputs.mkdir(parents=True)
    output = root / "output"
    output.mkdir()
    panel = root / "features.csv"
    panel_rows = list(GUIDES.items())
    if reverse:
        panel_rows.reverse()
    panel.write_text("name,sequence\n" + "".join(f"{g},{s}\n" for g, s in panel_rows))

    rng = random.Random(42)
    expected = {}
    read_count = 0
    with gzip.open(inputs / "test_R1_001.fastq.gz", "wt") as r1, gzip.open(
        inputs / "test_R2_001.fastq.gz", "wt"
    ) as r2:
        for name, reads, counts in inputs_for(length):
            barcode = "".join(rng.choices("ACGT", k=cb_length))
            assert barcode not in expected
            expected[barcode] = (name, counts)
            for guide, umi in (reversed(reads) if reverse else reads):
                for handle, sequence in ((r1, barcode + umi), (r2, GUIDES[guide])):
                    handle.write(f"@read{read_count}\n{sequence}\n+\n{'I' * len(sequence)}\n")
                read_count += 1
    whitelist = root / "whitelist.txt"
    whitelist.write_text("\n".join(expected) + "\n")
    command = [binary, "-w", whitelist, "-f", panel, "-d", output, "-u", str(length),
               "-b", str(cb_length), "-m", "0", "-o", "0", *flags, inputs]
    proc = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    mex = output / "reads"
    if proc.returncode or not (mex / "matrix.mtx").exists():
        raise RuntimeError(f"{command} failed\n{proc.stdout}")

    barcodes = (mex / "barcodes.txt").read_text().splitlines()
    guides = (mex / "features.txt").read_text().splitlines()
    assert set(guides) == GUIDES.keys() and set(barcodes) <= expected.keys()
    stats = (mex / "stats.txt").read_text().splitlines()
    if "weighted" in flags:
        assert "umiDedup weighted" in stats and "umiDedupRule identical_read_weighted_v1" in stats
        assert "umiSeed 20261220" in stats
        assert "umiMinCounts " + flags[flags.index("-i") + 1] in stats
    else:
        assert not any(line.startswith("umiSeed ") for line in stats)
        if "unique" in flags:
            assert "umiDedup unique" in stats and "umiDedupRule identical_unique_max_v1" in stats
            assert "umiMinCounts 0" in stats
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
        for cutoff in (0, 500):
            errors.extend(run(binary, Path(tmp) / f"threshold-{cutoff}", 12,
                              inputs_for=lambda n: threshold_cases(n, cutoff), flags=("-s", str(cutoff))))
        for reverse in (False, True):
            for cutoff in (1000, 1001):
                errors.extend(run(binary, Path(tmp) / f"exclusive-{cutoff}-{reverse}", 12,
                                  inputs_for=lambda n: vote_cases(n, True),
                                  flags=("-s", str(cutoff)), reverse=reverse))
            if "--legacy" in sys.argv:
                for cb_length, length in ((16, 12), (12, 10), (16, 16), (12, 17)):
                    errors.extend(run(binary, Path(tmp) / f"legacy-{length}-{reverse}", length, cb_length,
                                      inputs_for=legacy_cases, flags=("--umi_dedup", "legacy"),
                                      reverse=reverse))
        if "--legacy" in sys.argv:
            errors.extend(run(binary, Path(tmp) / "connected", 12, inputs_for=vote_cases,
                              flags=("--umi_dedup", "connected")))
            errors.extend(run(binary, Path(tmp) / "exclusive-legacy", 12,
                              inputs_for=lambda n: vote_cases(n, True),
                              flags=("--umi_dedup", "legacy", "-s", "1000")))
            for cutoff in (0, 500):
                errors.extend(run(binary, Path(tmp) / f"threshold-legacy-{cutoff}", 12,
                                  inputs_for=lambda n: threshold_cases(n, cutoff),
                                  flags=("--umi_dedup", "legacy", "-s", str(cutoff))))
            for reverse, threads in [(False, 1), (True, 2)]:
                errors.extend(run(binary, Path(tmp) / f"unique-{threads}", 12,
                                  inputs_for=unique_cases, reverse=reverse,
                                  flags=("--umi_dedup", "unique", "-c", str(threads), "-S", "1")))
            for option, value in [("--umi_seed", "1"), ("--stringency", "0"),
                                  ("--stringency", "500"), ("--min_counts", "65536")]:
                invalid = subprocess.run([binary, "--umi_dedup", "unique", option, value],
                                         capture_output=True, text=True)
                assert invalid.returncode and option in invalid.stderr, invalid.stderr
            for reverse, threads, minimum in [(False, 1, 0), (True, 2, 0), (False, 1, 2)]:
                errors.extend(run(binary, Path(tmp) / f"weighted-{threads}-{minimum}", 12,
                                  inputs_for=lambda n: weighted_cases(n, reverse, minimum),
                                  flags=("--umi_dedup", "weighted", "--umi_seed", "20261220",
                                         "-c", str(threads), "-S", "1", "-i", str(minimum))))
            for option, value in [("--umi_seed", "-1"), ("--umi_seed", "18446744073709551616"),
                                  ("--umi_seed", "5.0"), ("--stringency", "500"),
                                  ("--stringency", "65537"), ("--min_counts", "65536")]:
                invalid = subprocess.run([binary, "--umi_dedup", "weighted", option, value],
                                         capture_output=True, text=True)
                assert invalid.returncode and option in invalid.stderr, invalid.stderr
            invalid = subprocess.run([binary, "--umi_dedup", "unknown"], capture_output=True, text=True)
            assert invalid.returncode and "--umi_dedup" in invalid.stderr
    if errors:
        sys.exit("\n".join(errors))
    print("PASS: feature UMI corrections, voting and exclusive stringency", *sys.argv[2:])
