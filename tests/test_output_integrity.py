"""Run the same synthetic matrix cases through the required core and feature jobs."""
import argparse
import csv
import gzip
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "core/legacy/source"
STAR = SRC / "STAR"
MERGE = SRC / "mex_integrity_harness"
FLEX = ROOT / "flex/tools/flexfilter/run_flexfilter_mex"
CALLER = ROOT / "core/features/process_features/call_features"
HEADER = "%%MatrixMarket matrix coordinate integer general\n%\n"
FEATURES = "alpha\talpha\tGene Expression\nbeta\tbeta\tGene Expression\n"
CELLS = "ACGTACTCTGGATGCAAGCTAGCT\nGTTGCATGAGCAGTACAGCTAGCT\n"
BODY = "1 1 11\n2 2 6\n1 2 30\n"
VALID = "2 2 3\n" + BODY
FLEX_BODY = "2 2 3\n1 1 1001\n2 1 208\n2 2 9\n"
PREFIX = "InlineHashDedup_"


def invoke(argv, success):
    p = subprocess.run(argv, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       env={**os.environ, "OMP_NUM_THREADS": "1"})
    if success:
        ok = p.returncode == 0
    else:
        ok = p.returncode > 0 and any(error in p.stdout for error in
                                      ("Invalid MEX", "No complete MEX file set", "fatal MEX input error",
                                       "MEX count out of range"))
    if not ok:
        raise AssertionError(f"Expected success={success}, exit {p.returncode}: {argv}\n{p.stdout}")
    return p.stdout


def populate(path, body, prefix="", cells=CELLS):
    path.mkdir(exist_ok=True)
    for name, contents in [("features.tsv", FEATURES), ("barcodes.tsv", cells),
                           ("matrix.mtx", HEADER + body)]:
        (path / (prefix + name)).write_text(contents)


def snapshot(path):
    return {p.name: (p.lstat().st_ino, os.readlink(p) if p.is_symlink() else p.read_bytes())
            for p in path.iterdir()}


def flex(path, out, success):
    before = snapshot(path)
    out.mkdir()
    invoke([FLEX, "--mex-dir", path, "--output-prefix", out, "--total-expected", "1"], success)
    if before != snapshot(path):
        raise AssertionError(f"Flex changed input files in {path}")
    if not success and list(out.rglob("matrix.mtx")):
        raise AssertionError(f"Flex exported invalid input {path}")


def check_flex(root):
    for case in ("plain", "prefixed", "regular-files", "symlink", "both", "readonly",
                 "incomplete", "bad-prefixed"):
        path = root / case
        out = root / (case + "-out")
        populate(path, FLEX_BODY, "" if case == "plain" else PREFIX)
        if case in ("regular-files", "bad-prefixed"):
            for name in ("features.tsv", "barcodes.tsv"):
                (path / name).write_text("unrelated file\n")
        if case == "bad-prefixed":
            (path / (PREFIX + "matrix.mtx")).write_text(HEADER + "2 2 4\n" + BODY)
        if case == "symlink":
            (path / "features.tsv").symlink_to("missing.tsv")
        if case == "both":
            populate(path, FLEX_BODY)
            (path / (PREFIX + "matrix.mtx")).write_text("wrong layout\n")
        if case == "incomplete":
            (path / (PREFIX + "features.tsv")).rename(path / "features.tsv")
        if case == "readonly":
            path.chmod(0o555)
        success = case not in ("incomplete", "bad-prefixed")
        try:
            flex(path, out, success)
        finally:
            path.chmod(0o755)
        if success:
            result = out / "BC001/Gene/filtered"
            expected = {"barcodes.tsv": CELLS[:16] + "\n", "features.tsv": FEATURES,
                        "matrix.mtx": HEADER + "2 1 2\n1 1 1001\n2 1 208\n"}
            for name, text in expected.items():
                if (result / name).read_text() != text:
                    raise AssertionError(f"Wrong {name} in {case}")


def check_caller(path, out, success):
    invoke([CALLER, "-m", "1", "-f", "0", "-g", "1", "--min-ratio", "3", path, out], success)
    calls = out / "feature_calls.csv"
    if not success:
        if calls.exists():
            raise AssertionError(f"Unexpected guide calls for {path}")
        return
    with calls.open() as handle:
        values = {row["barcode"]: (row["feature_call"], int(row["num_umis"]))
                  for row in csv.DictReader(handle)}
    if values != {CELLS[:24]: ("alpha", 11), CELLS[25:49]: ("alpha", 30)}:
        raise AssertionError(values)


def check_core(path, out, success, compressed):
    result = invoke([MERGE, "merge", path], success)
    if success and result != BODY:
        raise AssertionError(result)
    invoke([MERGE, "subset", path], success)
    if success:
        with gzip.open(path / "subset.mtx.gz", "rt") as handle:
            if handle.read() != HEADER + "2 1 2\n2 1 6\n1 1 30\n":
                raise AssertionError("Incorrect projected entries")
    if compressed:
        return
    if not success:
        flex(path, out.with_name(out.name + "-flex"), False)
    out.mkdir()
    prefix = str(out) + "/"
    invoke([STAR, "--runMode", "soloCellFiltering", path, prefix, "--outFileNamePrefix",
            prefix, "--soloCellFilter", "TopCells", "1"], success)
    if success:
        if (out / "barcodes.tsv").read_text().strip() != CELLS.splitlines()[1]:
            raise AssertionError("Wrong highest-count cell")
    elif (out / "matrix.mtx").exists() or (out / "features.tsv").exists():
        raise AssertionError(f"Solo published a result for {path}")


def matrix_cases(root):
    cases = {
        "valid": VALID,
        "extra": "2 2 2\n" + BODY,
        "short": "2 2 4\n" + BODY,
        "bad-row": "2 2 1\n3 1 7\n",
        "bad-column": "2 2 1\n1 0 7\n",
        "broken": "2 2 1\n1 1\n",
        "extra-field": "2 2 1\n1 1 3 4\n",
        "negative": "2 2 1\n1 1 -1\n",
        "nonfinite": "2 2 1\n1 1 nan\n",
        "bad-shape": "2 2\n",
        "bad-banner": VALID,
        "extra-dimension": "2 2 3 4\n" + BODY,
        "count-overflow": "2 2 1\n1 1 4294967296\n",
        "axis-rows": "3 2 3\n" + BODY,
        "axis-cols": "2 3 3\n" + BODY,
        "gzip-ok": VALID,
        "gzip-short": "2 2 4\n" + BODY,
        "gzip-damaged": VALID,
    }
    for name, body in cases.items():
        path, out = root / name, root / (name + "-out")
        populate(path, body)
        if name == "bad-banner":
            (path / "matrix.mtx").write_text(HEADER.replace("coordinate", "array") + body)
        success = name in ("valid", "gzip-ok")
        compressed = name.startswith("gzip")
        if compressed:
            m = path / "matrix.mtx"
            data = gzip.compress(m.read_bytes())
            (path / "matrix.mtx.gz").write_bytes(data[:-5] if name == "gzip-damaged" else data)
            m.unlink()
        yield name, path, out, success, compressed


def check_matrices(root, caller):
    for _, path, out, success, compressed in matrix_cases(root):
        if caller:
            check_caller(path, out, success)
        else:
            check_core(path, out, success, compressed)


def check_numeric_contracts(root):
    path = root / "fractional"
    populate(path, "2 2 2\n1 1 2.7\n2 2 1.2\n")
    matrix = path / "matrix.mtx"
    matrix.write_text(matrix.read_text().replace("integer general", "real general"))
    if invoke([MERGE, "merge", path], True) != "1 1 2\n2 2 1\n":
        raise AssertionError("Merge must preserve its conversion of real counts")
    out = root / "fractional-out"
    out.mkdir()
    prefix = str(out) + "/"
    invoke([STAR, "--runMode", "soloCellFiltering", path, prefix, "--outFileNamePrefix", prefix,
            "--soloCellFilter", "TopCells", "1"], True)
    if (out / "matrix.mtx").read_text().splitlines()[-1] != "1 1 3":
        raise AssertionError("Solo must preserve rounding of real counts")
    empty = root / "empty"
    populate(empty, "2 2 0\n")
    if invoke([MERGE, "merge", empty], True):
        raise AssertionError("Unexpected entries in empty matrix")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("suite", choices=["core", "caller"])
    suite = parser.parse_args().suite
    with tempfile.TemporaryDirectory(prefix="star-output-integrity-") as tmp:
        root = Path(tmp)
        if suite == "core":
            check_flex(root)
            (root / "writer").mkdir()
            invoke([MERGE, "writer", root / "writer"], True)
            check_numeric_contracts(root)
        check_matrices(root, suite == "caller")
    print(f"PASS: {suite} output integrity")
