"""Check the fractional guide matrices against values worked out by hand."""
import gzip
import random
import subprocess
import sys
import tempfile
from pathlib import Path

# Guides 0 and 1 stand for two guides of one element.
GUIDES = ["ACCTTACCGGTAGTCCGAC", "GGATCGAACTAGTTCCAGAC",
          "TCCATGTCATGCTAGCTGATT", "CAGTGACGTTAGCAACGGTA"]
MODES = ["connected", "legacy", "weighted", "unique", "quality", "quality-drop"]
U1, U1_NEIGHBOR = "TGCAGTACGATC", "TGCAGTACGATG"
U2, U3 = "GATTACAGGTCA", "CCTGAAGTTGCA"


def case(*groups):
    """groups: (umi, {guide: reads})"""
    return [(umi, guide, n) for umi, guides in groups for guide, n in guides.items()]


# name: (observations, {guide: (expected, presence)})
CASES = {
    "four_three_two": (case((U1, {0: 4, 1: 3, 2: 2})),
                       {0: (4 / 9, 4 / 9), 1: (3 / 9, 1 - (1 - 3 / 9)), 2: (2 / 9, 1 - (1 - 2 / 9))}),
    "tie": (case((U1, {0: 4, 2: 4})), {0: (0.5, 0.5), 2: (0.5, 0.5)}),
    "alone": (case((U1, {2: 3})), {2: (1.0, 1.0)}),
    "neighbors_one_guide": (case((U1, {2: 1}), (U1_NEIGHBOR, {2: 1})), {2: (2.0, 1.0)}),
    "neighbors_two_guides": (case((U1, {2: 1}), (U1_NEIGHBOR, {3: 5})),
                             {2: (1.0, 1.0), 3: (1.0, 1.0)}),
    "two_half_umis": (case((U1, {0: 1, 2: 1}), (U2, {0: 2, 3: 2})),
                      {0: (1.0, 0.75), 2: (0.5, 0.5), 3: (0.5, 0.5)}),
    "three_thirds": (case((U1, {0: 1, 1: 1, 2: 1}), (U2, {0: 1, 1: 2}), (U3, {0: 2, 3: 4})),
                     None),
    "one_element_one_umi": (case((U1, {0: 3, 1: 3})), {0: (0.5, 0.5), 1: (0.5, 0.5)}),
}


def reference(observations, minimum):
    """The definition, adding and multiplying by group size and then reads."""
    totals, shares = {}, {}
    for umi, _, n in observations:
        totals[umi] = totals.get(umi, 0) + n
    for umi, guide, n in observations:
        if totals[umi] > minimum:
            shares.setdefault(guide, []).append((totals[umi], n))
    result = {}
    for guide, values in shares.items():
        total, miss = 0.0, 1.0
        for size, n in sorted(values):
            total += n / size
            miss *= 1.0 - n / size
        result[guide] = (total, 1.0 - miss)
    return result


def barcodes(n):
    rng = random.Random(5)
    out = []
    while len(out) < n:
        bar = "".join(rng.choices("ACGT", k=16))
        # Keep the listed barcodes far apart so each error has one candidate.
        if len(out) >= 64 or all(sum(a != b for a, b in zip(bar, o)) > 3 for o in out):
            out.append(bar)
    return out


def fixture():
    cells = dict(CASES)
    # A read whose barcode carries one error joins the listed cell.
    cells["rescued_barcode"] = (case((U1, {2: 1, 3: 1})), {2: (0.5, 0.5), 3: (0.5, 0.5)})
    # Filler cells give several workers something to interleave.
    rng = random.Random(11)
    for i in range(1500):
        groups = []
        for _ in range(rng.randint(1, 6)):
            umi = "".join(rng.choices("ACGT", k=12))
            groups.append((umi, {g: rng.randint(1, 5) for g in rng.sample(range(4), rng.randint(1, 3))}))
        cells[f"filler{i}"] = (case(*groups), None)
    bars = dict(zip(cells, barcodes(len(cells))))
    records = []
    for name, (observations, _) in cells.items():
        bar = bars[name]
        if name == "rescued_barcode":
            wrong = bar[:7] + ("A" if bar[7] != "A" else "C") + bar[8:]
        for umi, guide, n in observations:
            for k in range(n):
                seen = wrong if name == "rescued_barcode" and guide == 3 else bar
                records.append((seen + umi, "GGACGT" + GUIDES[guide] + "TAGCAA"))
    return cells, bars, records


def run(exe, root, bars, records, threads, mode, soft=True, minimum=0, seed=0, shuffle=0, keep=None):
    fq = root / "fq"
    fq.mkdir(parents=True)
    (root / "panel.csv").write_text("name,sequence,pattern\n" + "".join(
        f"g{i},{s},ACGT(BC)TAGC\n" for i, s in enumerate(GUIDES)))
    (root / "wl").write_text("\n".join(bars.values()) + "\n")
    records = list(records)
    if shuffle:
        random.Random(shuffle).shuffle(records)
    for mate in range(2):
        with gzip.open(fq / f"test_R{mate + 1}_001.fastq.gz", "wt", compresslevel=1) as out:
            for k, record in enumerate(records):
                seq = record[mate]
                out.write(f"@r{k}\n{seq}\n+\n{'I' * len(seq)}\n")
    cmd = [exe, "-f", root / "panel.csv", "-w", root / "wl", "-d", root / "out", "-b", "16",
           "-u", "12", "-m", "0", "-c", str(threads), "-S", "1", "-R", "64", "-i", str(minimum),
           "--guide_anchor", "exact", "--skip_empty_drops", "--skip_heatmaps",
           "--skip_qc_outputs", "--umi_dedup", mode, "--umi_seed", str(seed)]
    if soft:
        cmd.append("--soft_guide_matrix")
    if keep:
        (root / "keep").write_text("\n".join(keep) + "\n")
        cmd += ["--filtered_barcodes", root / "keep", "--source_namespace", "TRU",
                "--target_namespace", "TRU"]
    proc = subprocess.run(cmd + [fq], capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stderr
    return root / "out/fq"


def matrix(path, columns, ordered=True):
    lines = [line.split() for line in path.read_text().splitlines() if not line.startswith("%")]
    assert int(lines[0][0]) == len(GUIDES) and int(lines[0][1]) == len(columns)
    assert int(lines[0][2]) == len(lines) - 1
    order = [(int(c), int(r)) for r, c, _ in lines[1:]]
    assert len(order) == len(set(order))
    assert not ordered or order == sorted(order), "entries are column major"
    return {(columns[int(c) - 1], int(r) - 1): float(v) for r, c, v in lines[1:]}


def files(directory):
    return {p.name: p.read_bytes() for p in sorted(directory.iterdir())}


def check_values(mex, cells, bars, minimum):
    columns = (mex / "soft/barcodes.txt").read_text().splitlines()
    assert columns == sorted(columns)
    reads = matrix(mex / "soft/reads.mtx", columns)
    umi_counts = matrix(mex / "soft/umis.mtx", columns)
    for name, kind in (("expected", "real"), ("presence", "real"), ("reads", "integer"), ("umis", "integer")):
        head = (mex / f"soft/{name}.mtx").read_text().split("\n", 1)[0]
        assert head == f"%%MatrixMarket matrix coordinate {kind} general", head
    expected = matrix(mex / "soft/expected.mtx", columns)
    presence = matrix(mex / "soft/presence.mtx", columns)
    assert expected.keys() == presence.keys()
    want, umis, support = {}, 0, {}
    for name, (observations, hand) in cells.items():
        values = reference(observations, minimum)
        if hand and not minimum:
            assert values.keys() == hand.keys(), name
            for guide, pair in hand.items():
                assert all(abs(a - b) < 1e-15 for a, b in zip(values[guide], pair)), (name, guide)
        totals = {}
        for umi, _, n in observations:
            totals[umi] = totals.get(umi, 0) + n
        umis += sum(total > minimum for total in totals.values())
        for guide, pair in values.items():
            want[bars[name], guide] = pair
        for umi, guide, n in observations:
            if totals[umi] > minimum:
                have = support.get((bars[name], guide), (0, 0))
                support[bars[name], guide] = (have[0] + n, have[1] + 1)
    assert {k: (reads[k], umi_counts[k]) for k in reads} == support
    assert {k: (expected[k], presence[k]) for k in expected} == want
    assert all(0 < v <= 1 for v in presence.values())
    summary = dict(line.split("\t") for line in (mex / "soft/soft_summary.tsv").read_text().splitlines())
    assert summary["rule"] == "identical_read_share_v1" and int(summary["min_counts"]) == minimum
    assert int(summary["qualified_umis"]) == umis
    assert int(summary["entries"]) == len(want) and int(summary["cells"]) == len(columns)
    assert abs(float(summary["total_expected"]) - umis) < 1e-7 * umis
    return len(want), umis


def main(exe, tmp):
    cells, bars, records = fixture()
    reference_soft = None
    for mode in MODES:
        on = run(exe, tmp / f"{mode}-on", bars, records, 2, mode)
        off = run(exe, tmp / f"{mode}-off", bars, records, 2, mode, soft=False)
        assert not (off / "soft").exists()
        names = {p.name for p in off.iterdir()}
        assert names == {p.name for p in on.iterdir()} - {"soft"}
        entries, umis = check_values(on, cells, bars, 0)
        reference_soft = reference_soft or files(on / "soft")
        assert files(on / "soft") == reference_soft, mode
    print(f"PASS hand-made and {len(cells)} cells: {entries} entries, {umis} UMIs, same in all six modes")
    for threads in (1, 2, 6):
        for shuffle in (0, 3, 4):
            mex = run(exe, tmp / f"order-{threads}-{shuffle}", bars, records, threads,
                      "connected", shuffle=shuffle)
            assert files(mex / "soft") == reference_soft, (threads, shuffle)
    print("PASS identical bytes for 1, 2 and 6 workers and shuffled reads")
    for minimum in (1, 4):
        mex = run(exe, tmp / f"min-{minimum}", bars, records, 2, "unique", minimum=minimum)
        entries, umis = check_values(mex, cells, bars, minimum)
        print(f"PASS minimum read support {minimum}: {entries} entries, {umis} UMIs")


def filtered(exe, tmp):
    cells, bars, records = fixture()
    keep = list(bars.values())[::2]
    on = run(exe, tmp / "filtered-on", bars, records, 2, "unique", keep=keep)
    off = run(exe, tmp / "filtered-off", bars, records, 2, "unique", soft=False, keep=keep)
    assert not (off / "filtered/soft").exists()
    columns = (on / "soft/barcodes.txt").read_text().splitlines()
    subset = (on / "filtered/soft/barcodes.txt").read_text().splitlines()
    assert subset == sorted(set(columns) & set(keep)) and subset
    for name in ("expected.mtx", "presence.mtx", "reads.mtx", "umis.mtx"):
        raw = matrix(on / "soft" / name, columns)
        assert matrix(on / "filtered/soft" / name, subset) == {
            key: value for key, value in raw.items() if key[0] in set(subset)}
    print(f"PASS filtered matrices hold {len(subset)} of {len(columns)} cells with the raw values")


def draws(exe, tmp):
    """The mean of 200 weighted draws approaches the expected count."""
    observations = case((U1, {0: 4, 1: 3, 2: 2}), (U2, {0: 1, 2: 1}), (U3, {1: 7, 3: 1}))
    bars = {"cell": barcodes(1)[0]}
    records = [(bars["cell"] + umi, "GGACGT" + GUIDES[g] + "TAGCAA")
               for umi, g, n in observations for _ in range(n)]
    expected = reference(observations, 0)
    total = [0] * len(GUIDES)
    for seed in range(1, 201):
        mex = run(exe, tmp / f"draw-{seed}", bars, records, 1, "weighted", seed=seed)
        columns = (mex / "barcodes.txt").read_text().splitlines()
        for (_, guide), value in matrix(mex / "matrix.mtx", columns, ordered=False).items():
            total[guide] += value
    for guide, (want, _) in sorted(expected.items()):
        mean = total[guide] / 200
        shares = []
        for umi in (U1, U2, U3):
            size = sum(n for u, _, n in observations if u == umi)
            shares += [n / size for u, g, n in observations if u == umi and g == guide]
        error = (sum(p * (1 - p) for p in shares) / 200) ** 0.5
        print(f"  guide {guide}: expected {want:.4f}, mean of 200 draws {mean:.4f}, "
              f"standard error {error:.4f}")
        assert abs(mean - want) < 4 * error
    print("PASS 200 weighted draws approach the expected count")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="pf-soft-") as folder:
        exe, tmp = Path(sys.argv[1]).resolve(), Path(folder)
        main(exe, tmp)
        filtered(exe, tmp)
        draws(exe, tmp)
