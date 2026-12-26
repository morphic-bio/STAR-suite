"""Check explicit cell lists through star_feature_call and assignBarcodes."""
from pathlib import Path
import subprocess
import sys
import tempfile

from test_soft_guides import fixture, run


def check(counter, caller, root):
    _, bars, records = fixture()
    reference = run(counter, root, bars, records, 1, "corroborated", keep=sorted(bars.values()))
    command = [caller, "--extract-only", "--feature-ref", root / "panel.csv",
               "--whitelist", root / "wl", "--filtered-barcodes", root / "keep",
               "--fastq-dir", root / "fq", "--output-dir", root / "standalone",
               "--skip-empty-drops", "--guide-anchor", "exact", "--max-hamming", "0",
               "--threads", "2", "--consumer-threads", "2", "--search-threads", "1",
               "--umi-dedup", "corroborated", "--soft-guide-matrix",
               "--guide-fit-iterations", "2", "--guide-fit-seed", "29"]
    absent = [a for a in command if a not in ("--filtered-barcodes", root / "keep", "--skip-empty-drops")]
    p = subprocess.run(absent, capture_output=True, text=True, timeout=30)
    assert p.returncode and "--filtered-barcodes" in p.stderr, p.stderr
    for args in [[], ["--source-namespace", "TRU"], ["--target-namespace", "bad"]]:
        p = subprocess.run(command + args, capture_output=True, text=True, timeout=30)
        assert p.returncode and "namespace" in p.stderr, p.stderr
    p = subprocess.run(command + ["--source-namespace", "TRU", "--target-namespace", "TRU"],
                       capture_output=True, text=True, timeout=120)
    assert p.returncode == 0, p.stderr
    fitted = root / "standalone/fq/filtered/soft"
    expected = reference / "filtered/soft"
    for path in expected.iterdir():
        assert (fitted / path.name).read_bytes() == path.read_bytes(), path.name
    print("PASS explicit namespaces, called cells and standalone fitted outputs")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="pf-guide-cli-") as temp:
        check(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(temp))
