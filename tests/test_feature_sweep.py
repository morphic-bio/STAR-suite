"""Exercise sweep reporting with each real counter and explicit input policies."""
import csv
import gzip
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts/a375_feature_sweep.sh"


def check(tmp):
    barcodes = ["CCGTAGCACATCGTAC", "ATGTAGCACATCGTAC"]
    guide = "ACCTTACCGGTAGTCCGACT"
    reads = tmp / "input reads"
    reads.mkdir()
    for mate in (1, 2):
        with gzip.open(reads / f"test_R{mate}_001.fastq.gz", "wt") as stream:
            for index, barcode in enumerate(barcodes):
                sequence = barcode + "TGCAGTACGA" if mate == 1 else guide
                # Give each UMI support above both counters' minimums.
                for replicate in range(3):
                    stream.write(f"@test{index}_{replicate}\n{sequence}\n+\n{'I' * len(sequence)}\n")
    whitelist = tmp / "whitelist.txt"
    whitelist.write_text("\n".join(barcodes) + "\n")
    filtered = tmp / "subset.txt"
    filtered.write_text(barcodes[0] + "-1\n")
    features = tmp / "features.csv"
    features.write_text("id,name,sequence,feature_type\n"
                        f"guideA,guideA,{guide},CRISPR Guide Capture\n")
    supplied = tmp / "supplied"
    supplied.mkdir()
    (supplied / "barcodes.tsv").write_text(barcodes[0] + "\n")
    (supplied / "features.tsv").write_text("gex\tgene\tGene Expression\na\tA\tCRISPR Guide Capture\n")
    # Row 2 is a guide. Counting the dimensions line would add two to its seven.
    with gzip.open(supplied / "matrix.mtx.gz", "wt") as stream:
        stream.write("%%MatrixMarket matrix coordinate integer general\n% comment\n2 1 2\n1 1 10\n2 1 7\n")
    common = dict(PATH=os.environ["PATH"], FASTQ_DIR=str(reads), FEATURE_REF=str(features),
                  WHITELIST=str(whitelist), CR_MATRIX_DIR=str(supplied), UMI_LEN="10",
                  MAX_HAMMING_LIST="0", FEATURE_N_LIST="0", MAX_BARCODE_MISMATCHES_LIST="0",
                  MIN_POSTERIOR="0.95", SEARCH_THREADS="1")
    for module in ("feature_barcodes", "process_features"):
        binary = ROOT / "core/features" / module / "assignBarcodes"
        for subset in (False, True):
            out = tmp / f"{module}-{subset}"
            env = dict(common, OUT_ROOT=str(out))
            if subset:
                env["FILTERED_BARCODES"] = str(filtered)
            if module == "process_features":
                env["ASSIGN_BIN"] = str(binary)
                if subset:
                    env.update(SOURCE_NAMESPACE="NXT", TARGET_NAMESPACE="NXT")
            result = subprocess.run(["bash", SCRIPT], env=env, cwd=tmp, capture_output=True, text=True)
            if result.returncode:
                logs = [p.read_text() for p in out.glob("*/assignBarcodes.log")]
                raise AssertionError((result, logs))
            with (out / "summary.tsv").open() as stream:
                row, = csv.DictReader(stream, delimiter="\t")
            expected = 1 if subset else 2
            assert int(row["total_counts"]) == int(row["barcodes"]) == expected, row
            assert row["cr_total_counts"] == "7" and row["cr_features"] == "1", row
            assert int(row["counts_delta"]) == expected - 7, row
            command, = out.glob("*/command.txt")
            args = shlex.split(command.read_text())
            assert args[0] == str(binary) and args[-1] == str(reads), args
            assert args[args.index("--min_posterior") + 1] == "0.95"
            assert ("--filtered_barcodes" in args) == subset
    # Conflicting representations, incomplete axes and invalid reference
    # counts must stop the comparison without publishing a data row.
    matrix = gzip.decompress((supplied / "matrix.mtx.gz").read_bytes())
    for case, name, data in (
        ("extra", "barcodes.tsv", b"one\ntwo\n"),
        ("short", "features.tsv", b"gex\tgene\tGene Expression\n"),
        ("mixed", "matrix.mtx", matrix.replace(b"2 1 7", b"2 1 99")),
        ("negative", "matrix.mtx.gz", gzip.compress(matrix.replace(b"1 1 10", b"1 1 -10"))),
        ("banner", "matrix.mtx.gz", gzip.compress(matrix.replace(b"general", b"symmetric"))),
    ):
        path = supplied / name
        old = path.read_bytes() if path.exists() else None
        path.write_bytes(data)
        out = tmp / ("invalid-" + case)
        result = subprocess.run(["bash", SCRIPT], env=dict(common, OUT_ROOT=str(out)),
                                cwd=tmp, capture_output=True, text=True)
        assert result.returncode and "Invalid MEX" in result.stderr, result
        assert len((out / "summary.tsv").read_text().splitlines()) == 1
        if old is None:
            path.unlink()
        else:
            path.write_bytes(old)

    # A missing requested matrix must never cause a fallback to its sibling.
    fake = tmp / "one-matrix"
    fake.write_text("""#!/usr/bin/env bash
set -eu
while [[ "$1" != --directory ]]; do shift; done
out="$2/input reads/$SUBDIR"
mkdir -p "$out"
printf '%%%%MatrixMarket matrix coordinate integer general\\n1 1 1\\n1 1 9\\n' > "$out/matrix.mtx"
""")
    fake.chmod(0o755)
    for subdir in ("filtered", "."):
        env = dict(common, ASSIGN_BIN=str(fake), SUBDIR=subdir, OUT_ROOT=str(tmp / ("only-" + subdir)))
        if subdir == ".":
            env["FILTERED_BARCODES"] = str(filtered)
        result = subprocess.run(["bash", SCRIPT], env=env, cwd=tmp, capture_output=True, text=True)
        assert result.returncode and "selected matrix missing" in result.stderr, result
    env = dict(common, ASSIGN_BIN=str(tmp / "missing"), OUT_ROOT=str(tmp / "fail"))
    result = subprocess.run(["bash", SCRIPT], env=env, cwd=tmp, capture_output=True, text=True)
    assert result.returncode and env["ASSIGN_BIN"] in result.stderr


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp))
    print("PASS: sweep CLI selection, saved arguments, raw/filtered and supplied matrix totals")
