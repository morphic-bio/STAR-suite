"""Check raw UMI quality voting with known winners and seeded residual ties."""
import gzip
import random
import subprocess
import sys
import tempfile
from pathlib import Path

GUIDES = ["ACCTTACCGGTAGTCCGAC", "GGATCGAACTAGTTCCAGAC", "TCCATGTCATGCTAGCTGATT"]
UMI = "TGCAGTACGATC"


def check(exe, tmp, mode, seed, threads, reverse):
    root = tmp / f"{mode}-{seed}-{threads}-{reverse}"
    fq = root / "fq"
    fq.mkdir(parents=True)
    panel = root / "panel.csv"
    panel.write_text("name,sequence,pattern\n" + "".join(
        f"g{i},{s},ACGT(BC)TAGC\n" for i, s in enumerate(GUIDES)))
    # Each observation is (0-based guide, UMI Phred, guide Phred).
    # Non-scoring bases carry opposing quality to detect a misplaced window.
    cases = [
        ([(0, 5, 5)] * 2 + [(1, 40, 40)], 0),          # depth comes first
        ([(0, 30, 40), (1, 31, 0)], 1),                # then UMI
        ([(0, 30, 31), (2, 30, 30)], 0),               # mean beats longer guide
        ([(0, 40, 20), (1, 0, 40), (0, 0, 20), (1, 40, 5)], 1),  # pooled means
        ([(0, 35, 0), (1, 35, 33), (2, 34, 40)], 1),  # compare only UMI leaders
        ([(0, 0, 0), (1, 0, 0), (2, 0, 1)], 2),        # zero is a valid Phred
    ]
    cases.extend([([(0, 25, 25), (1, 25, 24), (2, 25, 25)], None)] * 100)
    rng = random.Random(17)
    bars = ["".join(rng.choices("ACGT", k=16)) for _ in cases]
    assert len(set(bars)) == len(bars)
    wl = root / "wl"
    wl.write_text("\n".join(bars) + "\n")
    records = []
    for cb, (reads, _) in zip(bars, cases):
        for feat, uq, gq in reads:
            seq = GUIDES[feat]
            extra = "G" * (feat + 1)
            records.append((("TGA"+cb+UMI, chr(73-uq)*19 + chr(33+uq)*12),
                            (extra+"ACGT"+seq+"TAGC",
                             chr(73-gq)*(len(extra)+4) + chr(33+gq)*len(seq) + chr(73-gq)*4)))
    if reverse:
        records.reverse()
    for mate in range(2):
        with gzip.open(fq / f"test_R{mate+1}_001.fastq.gz", "wt") as out:
            for k, record in enumerate(records):
                seq, qual = record[mate]
                out.write(f"@r{k}\n{seq}\n+\n{qual}\n")
    cmd = [exe, "-f", panel, "-w", wl, "-d", root/"out", "-B", "3", "-b", "16",
           "-u", "12", "-m", "0", "-c", str(threads), "-S", "1", "--guide_anchor", "exact",
           "--skip_empty_drops", "--skip_heatmaps", "--skip_qc_outputs",
           "--umi_dedup", mode, "--umi_seed", str(seed), fq]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
    assert proc.returncode == 0, proc.stderr
    mex = root/"out/fq"
    lines = [line.split() for line in (mex/"matrix.mtx").read_text().splitlines()
             if not line.startswith("%")]
    cells = (mex/"barcodes.txt").read_text().splitlines()
    stats = (mex/"stats.txt").read_text().splitlines()
    drop = mode == "quality-drop"
    assert f"umiDedup {mode}" in stats and "umiMinCounts 0" in stats
    assert f"umiDedupRule identical_max_phred_{'drop' if drop else 'draw'}_v1" in stats
    assert [v for v in stats if v.startswith("umiSeed ")] == ([] if drop else [f"umiSeed {seed}"])
    winners = {}
    for row, col, value in lines[1:]:
        cb = cells[int(col)-1]
        assert value == "1" and cb not in winners
        winners[cb] = int(row)-1
    for cb, (_, expected) in zip(bars, cases):
        if expected is None and not drop:
            assert winners.get(cb) in (0, 2)
        else:
            assert winners.get(cb) == expected, (cb, expected, winners.get(cb))
    assert len(winners) == (6 if drop else 106)
    return winners


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="pf-quality-") as folder:
        exe, tmp = Path(sys.argv[1]).resolve(), Path(folder)
        for mode, seed in [("quality-drop", 0), ("quality", 20261220), ("quality", 0)]:
            result = check(exe, tmp, mode, seed, 1, False)
            assert result == check(exe, tmp, mode, seed, 3, True)
            if seed:
                seeded = result
            elif mode == "quality":
                assert 25 < sum(result[k] != seeded[k] for k in result) < 75
        for mode, option, value in [("quality-drop", "--umi_seed", "1"),
                                    ("quality", "--stringency", "0"),
                                    ("quality-drop", "--stringency", "2")]:
            bad = subprocess.run([exe, "--umi_dedup", mode, option, value],
                                 capture_output=True, text=True, timeout=10)
            assert bad.returncode and option in bad.stderr, bad.stderr
        print("PASS read depth, UMI Phred, guide Phred, seeded draw or discard, read order and workers")
