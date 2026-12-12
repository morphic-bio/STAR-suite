"""An R1 prefix must not change which cell receives a deferred barcode."""
import gzip
import os
from pathlib import Path
import subprocess
import sys
import tempfile

A, B, OBS = "CCGTAGCACATCGTAC", "ATGTAGCACATCGTAC", "ACGTAGCACATCGTAC"
ANCHOR, RESCUE = "GGATCGAACTAGTTCCAGAC", "ACCTTACCGGTAGTCCGACT"


def check(binary, api, prefix, length, blocked=False):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        reads, output = root / "reads", root / "output"
        reads.mkdir()
        output.mkdir()
        if blocked == "full":
            (output / "reads").mkdir()
            (output / "reads/matrix.mtx").symlink_to("/dev/full")
        elif blocked:
            (output / "reads").write_text("blocked")
        wl, panel = root / "whitelist.txt", root / "features.csv"
        wl.write_text(f"{A}\n{B}\n")
        panel.write_text(f"name,sequence\nanchor,{ANCHOR}\nrescue,{RESCUE}\n")
        with gzip.open(reads / "test_R1_001.fastq.gz", "wt") as r1, \
             gzip.open(reads / "test_R2_001.fastq.gz", "wt") as r2:
            # Same exact counts. Only OBS position 0 has low quality.
            for i, barcode in enumerate([A, B, OBS] * 2):
                seq = prefix + barcode + ("TGCAGTACGATC" if barcode != OBS else "CTGATAGCTAGT")[:length]
                q = "I" * len(prefix) + ("!" if barcode == OBS else "I") + "I" * (15 + length)
                r1.write(f"@r{i}\n{seq}\n+\n{q}\n")
                r2.write(f"@r{i}\n{RESCUE if barcode == OBS else ANCHOR}\n+\n{'I'*20}\n")
        offset = str(len(prefix))
        args = ([wl, panel, reads, output, offset, str(length)] if api else
                ["-w", wl, "-f", panel, "-d", output, "-u", str(length),
                 "-m", "0", "-o", "0", "-B", offset, reads])
        proc = subprocess.run([binary, *args], cwd=root, text=True, timeout=30,
                              env=dict(os.environ, OMP_NUM_THREADS="1"),
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if blocked:
            assert proc.returncode > 0, proc.stdout
            assert ("reported an error" if api else "Sample process") in proc.stdout, proc.stdout
            if blocked == "full":
                assert "Error writing counts" in proc.stdout, proc.stdout
            return
        matrices = [p for p in output.rglob("matrix.mtx") if p.parent.name != "filtered"]
        assert proc.returncode == 0 and len(matrices) == 1, (matrices, proc.stdout)
        matrix = matrices[0]
        cells = (matrix.parent / "barcodes.txt").read_text().splitlines()
        features = (matrix.parent / "features.txt").read_text().splitlines()
        rows = [s.split() for s in matrix.read_text().splitlines() if not s.startswith("%")]
        counts = sorted((cells[int(c)-1], features[int(f)-1], float(n)) for f, c, n in rows[1:])
        expected = sorted([(A, "anchor", 1), (B, "anchor", 1), (A, "rescue", 1)])
        assert counts == expected, (binary, prefix, length, counts, proc.stdout)


if __name__ == "__main__":
    for i, executable in enumerate(sys.argv[1:]):
        path = Path(executable).resolve()
        for n in (9, 10, 11, 12):
            for prefix in ("", "T"):
                check(path, i > 0, prefix, n)
        for fault in ("full", "blocked"):
            check(path, i > 0, "T", 10, blocked=fault)
        print("PASS barcode rescue", path)
