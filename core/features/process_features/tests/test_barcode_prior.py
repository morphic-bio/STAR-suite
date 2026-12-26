"""Cell barcode evidence from all input reads versus matched reads only."""
import gzip
import os
from pathlib import Path
import subprocess
import sys
import tempfile


A, B, OBS = "CCGTAGCACATCGTAC", "ATGTAGCACATCGTAC", "ACGTAGCACATCGTAC"
GUIDE = "AGATGCGA"
GOOD = GUIDE + "TTGAC"
MISSING = "CCCCCCCCCCCCC"
U, V, W = "ACGTTGAGCTAC", "GCATAGTTCCTT", "TAGGACCCTCGT"


def check(
    binary,
    root,
    name,
    reads,
    prior,
    pc,
    expected,
    *,
    mode="connected",
    translated=False,
    bootstrap=False,
    workers=2,
    cap=7,
):
    folder = root / name
    folder.mkdir()
    fq, out = folder / "fq", folder / "result"
    fq.mkdir()
    wl = folder / "wl.txt"
    panel = folder / "features.csv"
    panel.write_text(f"name,sequence,pattern\ng,{GUIDE},(BC)TTGAC\n")

    def ns(cb):
        return (
            cb[:7] + cb[7:9].translate(str.maketrans("ACGT", "TGCA")) + cb[9:] if translated else cb
        )

    wl.write_text(f"{ns(A)}\n{ns(B)}\n")
    prefix = "TGA"
    for mate in (1, 2):
        with gzip.open(fq / f"sample_R{mate}_001.fastq.gz", "wt") as f:
            for i, (cb, umi, r2) in enumerate(reads):
                seq = prefix + cb + umi if mate == 1 else r2
                f.write(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    args = [
        binary,
        "-f",
        panel,
        "-w",
        wl,
        "-d",
        out,
        "-o",
        "0",
        "-B",
        str(len(prefix)),
        "-c",
        str(workers),
        "-S",
        "1",
        "-m",
        "0",
        "--skip_empty_drops",
        "--skip_heatmaps",
        "--skip_qc_outputs",
        "--max_barcode_mismatches",
        str(cap),
        "--umi_dedup",
        mode,
    ]
    if prior:
        args += ["--barcode_prior", prior, "--barcode_pseudocount", str(pc)]
    if translated:
        args += ["--translate_NXT"]
    if bootstrap:
        args += [
            "--feature_mode_bootstrap_reads",
            "4",
            "--use_feature_anchor_search",
            "--require_feature_anchor_match",
        ]
    else:
        args += ["--guide_anchor", "exact"]
    trace = folder / "rescue.log"
    result = subprocess.run(
        [*args, fq],
        cwd=folder,
        capture_output=True,
        text=True,
        timeout=30,
        env=dict(
            os.environ, OMP_NUM_THREADS="1", PF_TRACE_RESCUE="1", PF_TRACE_RESCUE_LOG=str(trace)
        ),
    )
    assert result.returncode == 0, (name, result.stderr)
    assert f"[pf-cb] prior={prior or 'matched'} pseudocount={pc} " in result.stderr
    mex = out / "fq"
    bars = (mex / "barcodes.txt").read_text().splitlines()
    rows = [
        line.split()
        for line in (mex / "matrix.mtx").read_text().splitlines()
        if not line.startswith("%")
    ]
    assert {bars[int(c) - 1]: int(n) for g, c, n in rows[1:]} == expected, (name, bars, rows)
    return trace.read_text() if trace.exists() else ""


def main(binary, tmp, stream):
    # Equal Q, observed A = 20 and B = 0. With a half count the posterior
    # is 20.5/21. With a full count it is 21/22. Only the former clears 0.975.
    target = (OBS, V, GOOD)
    supporting = [(A, U, GOOD)] * 20
    for mode in ("connected", "legacy"):
        for prior in ("matched", "exact"):
            for pc in (1, 0.5):
                check(
                    binary,
                    tmp,
                    f"{mode}-{prior}-{pc}",
                    supporting + [target],
                    prior,
                    pc,
                    {A: 2 if pc == 0.5 else 1},
                    mode=mode,
                )
    check(binary, tmp, "default", supporting + [target], None, 1, {A: 1})
    # Unmatched R2 and a rejected UMI still provide exact R1 evidence.
    # Only 19 exact observations come from the first two groups. The last
    # one is needed to exceed (rather than equal) the cutoff.
    mixed = [(A, U, GOOD)] + [(A, U, MISSING)] * 18 + [(A, "N" * 12, GOOD)]
    check(binary, tmp, "matched", mixed + [target], "matched", 0.5, {A: 1})
    # A common Q40 factor rounds 19.5 / 20 up by one ulp if retained.
    for prior in ("matched", "exact"):
        check(binary, tmp, "boundary-" + prior, supporting[:-1] + [target], prior, 0.5, {A: 1})
    check(binary, tmp, "all", mixed + [target], "exact", 0.5, {A: 2})
    if stream:
        panel = tmp / "all/features.csv"
        whitelist = tmp / "all/wl.txt"
        for prior, expected in (("matched", "matched"), ("exact", "all")):
            base = tmp / f"api-{prior}"
            proc = subprocess.run(
                [stream, panel, whitelist, base, prior],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=30,
                env=dict(os.environ, OMP_NUM_THREADS="1"),
            )
            assert proc.returncode == 0, proc.stderr
            for method in ("direct", "stream"):
                for name in ("barcodes.txt", "matrix.mtx"):
                    output = base / method / name
                    assert (
                        output.read_bytes() == (tmp / expected / "result/fq" / name).read_bytes()
                    ), output
        print("PASS stream and direct worker rescue match FASTQ matrices")
        base = tmp / "api-weighted"
        weighted_ref = tmp / "weighted.csv"
        weighted_ref.write_text("name,sequence,pattern\na,AGATGCGA,(BC)TTGAC\n"
                                "b,GCTACGTC,(BC)TTGAC\nc,CTGTATAG,(BC)TTGAC\n")
        wl = tmp / "weighted.txt"
        wl.write_text("AAACCCAAGAAACCAT\n")
        proc = subprocess.run([stream, weighted_ref, wl, base, "exact", "weighted"],
                              cwd=tmp, capture_output=True, text=True, timeout=30,
                              env=dict(os.environ, OMP_NUM_THREADS="1"))
        assert proc.returncode == 0, proc.stderr
        assert proc.stderr.count("rule=identical_read_weighted_v1 seed=20261220") == 2, proc.stderr
        for method in ("direct", "stream"):
            rows = (base / method / "matrix.mtx").read_text().splitlines()
            assert [r.split() for r in rows if not r.startswith("%")] == [
                ["3", "1", "1"], ["3", "1", "1"]
            ], (method, rows)
        print("PASS weighted vote combines support across workers and batches")
        base = tmp / "api-quality"
        proc = subprocess.run([stream, weighted_ref, whitelist, base, "exact", "quality"],
                              cwd=tmp, capture_output=True, text=True, timeout=30,
                              env=dict(os.environ, OMP_NUM_THREADS="1"))
        assert proc.returncode == 0, proc.stderr
        assert proc.stderr.count("rule=identical_max_phred_drop_v1") == 2, proc.stderr
        for method in ("direct", "stream"):
            rows = (base / method / "matrix.mtx").read_text().splitlines()
            assert [r.split() for r in rows if not r.startswith("%")] == [
                ["3", "1", "1"], ["1", "1", "1"]
            ], (method, rows)
            assert (base / method / "barcodes.txt").read_text().strip() == A
        print("PASS Phred vote after pending barcode rescue, offset and worker merge")
    check(binary, tmp, "reverse", [target] + mixed, "exact", 0.5, {A: 2}, workers=1)
    check(binary, tmp, "translate", mixed + [target], "exact", 0.5, {A: 2}, translated=True)
    check(binary, tmp, "cap", mixed + [target], "exact", 0.5, {A: 1}, cap=1)
    # A uniquely rescued barcode is evidence only in matched mode.
    corrected = [(A, U, GOOD)] + [("G" + A[1:], U, GOOD)] * 19 + [target]
    check(binary, tmp, "unique-matched", corrected, "matched", 0.5, {A: 2})
    check(binary, tmp, "unique-exact", corrected, "exact", 0.5, {A: 1})
    # With zero smoothing and no support, leave the pending read unassigned.
    log = check(binary, tmp, "unseen", [target], "exact", 0, {})
    assert "chosen=none" in log and "nan" not in log.lower(), log
    # Replaying a missing feature during bootstrap must not double count R1.
    log = check(
        binary,
        tmp,
        "replay",
        [(A, U, GOOD), (A, W, MISSING), (A, U, GOOD), target],
        "exact",
        0.5,
        {A: 1},
        bootstrap=True,
    )
    assert "total=3.5 " in log, log
    for args in (
        ["--barcode_prior", "bad"],
        ["--barcode_prior", "exact", "--legacy-cb-rescue"],
        *[["--barcode_pseudocount", v] for v in ("-1", "nan", "inf", "1x", "")],
    ):
        proc = subprocess.run([binary, *args], cwd=tmp, capture_output=True, text=True, timeout=10)
        assert proc.returncode > 0 and args[0] in proc.stderr, (args, proc.stderr)
    print("PASS barcode prior, pseudocount, bootstrap, translation and candidate limits")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="pf-barcode-prior-") as tmp:
        stream = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else None
        main(Path(sys.argv[1]).resolve(), Path(tmp), stream)
