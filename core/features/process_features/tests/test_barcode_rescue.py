"""An R1 prefix must not change which cell receives a deferred barcode."""
import gzip
import os
from pathlib import Path
import subprocess
import sys
import tempfile

A, B, OBS = "CCGTAGCACATCGTAC", "ATGTAGCACATCGTAC", "ACGTAGCACATCGTAC"
ANCHOR, RESCUE = "GGATCGAACTAGTTCCAGAC", "ACCTTACCGGTAGTCCGACT"


def check(binary, api, prefix, length, blocked=False, low=0, cb_length=16, filter_length=None,
          reverse_whitelist=False, infer=False):
    first, second, observed = (s[:cb_length] for s in (A, B, OBS))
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
        entries = [first, second]
        if reverse_whitelist:
            complement = str.maketrans("ACGT", "TGCA")
            entries = [s.translate(complement)[::-1] for s in entries]
        wl.write_text("\n".join(entries) + "\n")
        panel.write_text(f"name,sequence\nanchor,{ANCHOR}\nrescue,{RESCUE}\n")
        with gzip.open(reads / "test_R1_001.fastq.gz", "wt") as r1, \
             gzip.open(reads / "test_R2_001.fastq.gz", "wt") as r2:
            # Same exact counts. Only the selected OBS mismatch has low quality.
            for i, barcode in enumerate([first, second, observed] * 2):
                seq = prefix + barcode + ("TGCAGTACGATCTGAA" if barcode != observed else "CTGATAGCTAGTACAG")[:length]
                q = "I" * len(seq)
                if barcode == observed:
                    pos = len(prefix) + low
                    q = q[:pos] + "!" + q[pos+1:]
                r1.write(f"@r{i}\n{seq}\n+\n{q}\n")
                r2.write(f"@r{i}\n{RESCUE if barcode == observed else ANCHOR}\n+\n{'I'*20}\n")
        offset = str(len(prefix))
        configured = "0" if infer else str(cb_length)
        args = ([wl, panel, reads, output, offset, str(length), configured] if api else
                ["-w", wl, "-f", panel, "-d", output, "-u", str(length),
                 "-m", "0", "-o", "0", "-B", offset, "-b", configured, reads])
        if reverse_whitelist:
            if api:
                args.append("1")
            else:
                args.insert(-1, "--reverse_complement_whitelist")
        if filter_length is not None:
            selector = root / "external.txt"
            selector.write_text(first.ljust(filter_length, "A") + "\n")
            args[-1:-1] = ["--filtered_barcodes", selector]
            if binary.parent.name == "process_features":
                args[-1:-1] = ["--source_namespace", "NXT", "--target_namespace", "NXT"]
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
        # Both reads with the ambiguous barcode are rescued, so all six are matched.
        assert not api or "  Reads: 6\n  Matched: 6\n  Unmatched: 0\n" in proc.stdout, proc.stdout
        matrix = matrices[0]
        cells = (matrix.parent / "barcodes.txt").read_text().splitlines()
        features = (matrix.parent / "features.txt").read_text().splitlines()
        rows = [s.split() for s in matrix.read_text().splitlines() if not s.startswith("%")]
        counts = sorted((cells[int(c)-1], features[int(f)-1], float(n)) for f, c, n in rows[1:])
        # v1.13.4 uses the complete packed bytes for both labels and filters.
        labels = [s.ljust(4 * ((cb_length + 3) // 4), "A") for s in (first, second)]
        expected = sorted([(labels[0], "anchor", 1), (labels[1], "anchor", 1),
                           (labels[low], "rescue", 1)])
        assert counts == expected, (binary, prefix, length, cb_length, reverse_whitelist,
                                    counts, proc.stdout)
        if filter_length is not None:
            filtered = (matrix.parent / "filtered/barcodes.txt").read_text().splitlines()
            assert filtered == ([labels[0]] if filter_length == 16 else []), (filtered, proc.stdout)


if __name__ == "__main__":
    for i, executable in enumerate(sys.argv[1:]):
        path = Path(executable).resolve()
        for n in (9, 10, 11, 12):
            for prefix in ("", "T"):
                check(path, i > 0, prefix, n)
        for n in (13, 14, 15, 16):
            check(path, i > 0, "TGCA", n, low=1)
        for cb in (8, 9, 11, 12, 13, 14, 15):
            check(path, i > 0, "AC", 10, cb_length=cb)
            check(path, i > 0, "AC", 10, cb_length=cb, reverse_whitelist=True)
        check(path, i > 0, "AC", 10, cb_length=12, infer=True)
        if i == 0:
            for size in (13, 16):
                check(path, False, "ACGT", 10, cb_length=13, filter_length=size)
        for fault in ("full", "blocked"):
            check(path, i > 0, "T", 10, blocked=fault)
        print("PASS barcode rescue", path)
