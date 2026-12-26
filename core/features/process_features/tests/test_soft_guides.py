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
MODES = ["connected", "legacy", "weighted", "unique", "quality", "quality-drop", "corroborated"]
U1, U1_NEIGHBOR = "TGCAGTACGATC", "TGCAGTACGATG"
U2, U3 = "GATTACAGGTCA", "CCTGAAGTTGCA"


def case(*groups):
    """groups: (umi, {guide: reads})"""
    return [(umi, guide, n) for umi, guides in groups for guide, n in guides.items()]


CASES = {
    "shared": (case((U1, {0: 4, 1: 3, 2: 2})), None),
    "tie": (case((U1, {0: 4, 2: 4})), None),
    "neighbors": (case((U1, {2: 1}), (U1_NEIGHBOR, {2: 1})), None),
    "empty": ([], None),
}


def reference(observations, minimum):
    expected = {}
    for umi, guide, reads in observations:
        total = sum(n for u, _, n in observations if u == umi)
        if total > minimum:
            expected[guide] = expected.get(guide, 0.0) + reads / total
    return expected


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
    cells["rescued_barcode"] = (case((U1, {2: 1, 3: 1})), None)
    # Filler cells give several workers something to interleave.
    rng = random.Random(11)
    for i in range(2000):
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


def run(exe, root, bars, records, threads, mode, soft=True, minimum=0, seed=0, shuffle=0, keep=None, invalid=None):
    fq = root / "fq"
    fq.mkdir(parents=True, exist_ok=True)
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
        cmd += ["--soft_guide_matrix", "--guide_fit_iterations", "2", "--guide_fit_seed", "29"]
    if keep:
        (root / "keep").write_text("\n".join(keep) + "\n")
        cmd += ["--filtered_barcodes", root / "keep", "--source_namespace", "TRU",
                "--target_namespace", "TRU"]
    if invalid:
        cmd.remove("--skip_empty_drops")
        if invalid == "missing":
            (root / "keep").unlink()
        elif invalid == "empty":
            (root / "keep").write_text(" \n\n")
        elif invalid == "disabled":
            cmd.remove("--soft_guide_matrix")
    proc = subprocess.run(cmd + [fq], capture_output=True, text=True, timeout=120)
    if invalid == "disabled":
        assert proc.returncode and "require --soft_guide_matrix" in proc.stderr, proc.stderr
        return
    if soft and (not keep or invalid):
        assert proc.returncode and "called cells" in proc.stderr, proc.stderr
        return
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


def main(exe, tmp):
    cells, bars, records = fixture()
    columns = sorted(bars.values())
    run(exe, tmp / "missing", bars, records, 1, "connected")
    for invalid in ("missing", "empty", "disabled"):
        run(exe, tmp / ("bad-" + invalid), bars, records, 1, "unique", keep=columns, invalid=invalid)
    baseline = None
    for j, mode in enumerate(MODES):
        floor = int(mode == "unique")
        path = tmp / mode
        mex = run(exe, path, bars, records, [1, 2, 6][j % 3], mode,
                  keep=columns + [""], shuffle=j, minimum=floor)
        assert not (mex / "soft").exists()
        soft = mex / "filtered/soft"
        assert (soft / "barcodes.txt").read_text().splitlines() == columns
        meta = dict(x.split("\t") for x in (soft / "soft_summary.tsv").read_text().splitlines())
        assert meta["rule"] == "fitted_presence_v1" and meta["status"] == "fitted"
        assert meta["iterations"] == "2" and meta["seed"] == "29" and meta["sweeps"] == "100"
        assert int(meta["merged_umis"]) > 0
        keep = ("guide_model.tsv", "probability.mtx", "presence.mtx")
        actual = {k: (soft / k).read_bytes() for k in keep}
        baseline = baseline or actual
        assert actual == baseline
        q = matrix(soft / "probability.mtx", columns)
        adjusted = matrix(soft / "presence.mtx", columns)
        assert all(0 <= x <= 1 for x in q.values())
        assert adjusted and all(.01 < x <= 1 for x in adjusted.values())
        assert q.keys() == {(bars[name], g) for name, (obs, _) in cells.items() for _, g, _ in obs}
        expected = matrix(soft / "expected.mtx", columns)
        reads = matrix(soft / "reads.mtx", columns)
        umis = matrix(soft / "umis.mtx", columns)
        want = {}
        for name, (obs, _) in cells.items():
            for g, v in reference(obs, floor).items():
                key = bars[name], g
                want[key] = v
                counts = [n for u, h, n in obs if h == g and
                          sum(r for t, _, r in obs if t == u) > floor]
                assert (reads[key], umis[key]) == (sum(counts), len(counts))
        assert expected.keys() == reads.keys() == umis.keys() == want.keys()
        assert all(abs(expected[k] - v) < 1e-12 for k, v in want.items())
        if j == 0:
            off = run(exe, tmp / "off", bars, records, 1, mode, soft=False, keep=columns)
            for m in (Path("matrix.mtx"), Path("filtered/matrix.mtx")):
                assert (mex / m).read_bytes() == (off / m).read_bytes()
            run(exe, path, bars, records, 1, mode, keep=columns[:1999])
            assert not any((soft / k).exists() for k in keep)
            assert "too_few_cells" in (soft / "soft_summary.tsv").read_text()
            assert (soft / "reads.mtx").is_file()
    print("PASS fitted guide outputs, empty cells, integer isolation, support and stale cleanup")



def deep_counts(exe, tmp):
    bars = dict(enumerate(barcodes(2000)))
    # Equal depth, four reads per UMI. No two such UMIs are merged.
    def deep(name, depth, extra):
        reads = []
        for j in range(depth + extra):
            barcode = bars[max(0, j - depth + 1)]
            umi = "".join("ACGT"[(j >> k) & 3] for k in range(0, 24, 2))
            reads.extend([(barcode + umi, "GGACGT" + GUIDES[0] + "TAGCAA")] * 4)
        return run(exe, tmp / name, bars, reads, 2, "unique", keep=sorted(bars.values()))

    for n in (215, 1024):
        out = deep(f"deep{n}", n, 100) / "filtered/soft"
        columns = sorted(bars.values())
        assert matrix(out / "umis.mtx", columns)[bars[0], 0] == n
        q = matrix(out / "probability.mtx", columns)
        assert len(q) == 101 and all(0 <= p <= 1 for p in q.values())
    for n, extra, status in [(1025, 100, "molecule_limit"), (161, 0, "capture_grid_limit")]:
        mex = deep(f"outside{n}", n, extra)
        out = mex / "filtered/soft"
        meta = dict(x.split("\t") for x in (out / "soft_summary.tsv").read_text().splitlines())
        assert meta["status"] == status and int(meta["raw_umis"]) == n + extra
        if status == "molecule_limit":
            assert int(meta["cell_column"]) == columns.index(bars[0]) + 1 and meta["guide_row"] == "1"
        assert (mex / "matrix.mtx").is_file() and (mex / "filtered/matrix.mtx").is_file()
        assert matrix(out / "umis.mtx", columns)[bars[0], 0] == n
        assert not any((out / f).exists() for f in ("presence.mtx", "probability.mtx", "guide_model.tsv"))
        assert not (mex / ".pf-guide-votes.tmp").exists()
    print("PASS per-guide table bounds, absent guides and capture limit")


def draws(exe, tmp):
    """The mean of 200 weighted draws approaches the expected count."""
    observations = case((U1, {0: 4, 1: 3, 2: 2}), (U2, {0: 1, 2: 1}), (U3, {1: 7, 3: 1}))
    bars = {"cell": barcodes(1)[0]}
    records = [(bars["cell"] + umi, "GGACGT" + GUIDES[g] + "TAGCAA")
               for umi, g, n in observations for _ in range(n)]
    expected = reference(observations, 0)
    total = [0] * len(GUIDES)
    for seed in range(1, 201):
        mex = run(exe, tmp / f"draw-{seed}", bars, records, 1, "weighted", seed=seed, soft=False)
        columns = (mex / "barcodes.txt").read_text().splitlines()
        for (_, guide), value in matrix(mex / "matrix.mtx", columns, ordered=False).items():
            total[guide] += value
    for guide, want in sorted(expected.items()):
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
        deep_counts(exe, tmp)
        draws(exe, tmp)
