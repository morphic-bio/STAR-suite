"""Check feature MEX adapters against the shared corruption corpus and v1.13.4 outputs."""
import gzip
from pathlib import Path
import subprocess
import tempfile
from test_output_integrity import (
    CELLS, HEADER, ROOT, VALID, check_caller, invoke, matrix_cases, populate, snapshot,
)

HARNESS = ROOT / "core/features/process_features/tests/mex_reader_harness"
REAL = ('%%MatrixMarket matrix coordinate real general\n%metadata_json: {"test":1}\n'
        '%another\n2 2 5\n1 2 2.7\n2 1 6.5\n1 2 1\n2 2 0\n1 1 1e3\n')
CONVERTED = ('%%MatrixMarket matrix coordinate integer general\n%metadata_json: {"test":1}\n'
             '%another\n2 2 5\n1 2 3\n2 1 7\n1 2 1\n2 2 0\n1 1 1000\n')


def axes(path):
    (path / "barcodes.txt").write_text(CELLS)
    (path / "features.txt").write_text("alpha\nbeta\n")


def compress(path, damage=False):
    data = gzip.compress(path.read_bytes())
    path.with_suffix(path.suffix + ".gz").write_bytes(data[:-5] if damage else data)
    path.unlink()


def run(mode, path, out, success):
    out.mkdir(exist_ok=True)
    result = invoke([HARNESS, mode, path, out], success)
    assert not list(out.glob(".mex-*"))
    assert not list(out.glob(".star-output-*"))
    if mode == "ed":
        assert ("INPUT " in result) == success, result
        assert (out / "filtered_barcodes.txt").exists() == success, result
    elif not success and path != out:
        assert not list(out.iterdir()), out
    return result


def check_adapters(root):
    for name, path, out, success, _ in matrix_cases(root):
        axes(path)
        run("ed", path, out, success)
        for mode in ("adt", "ref"):
            # The protein exporter uses long, while EmptyDrops takes uint32.
            ok = success or name == "count-overflow"
            converted = root / f"{name}-{mode}"
            run(mode, path, converted, ok)
            if ok:
                for base in ("barcodes.tsv", "features.tsv", "matrix.mtx"):
                    assert (converted / base).read_bytes() == gzip.decompress(
                        (converted / (base + ".gz")).read_bytes())
                if name == "count-overflow":
                    assert (converted / "matrix.mtx").read_text().endswith("1 1 4294967296\n")

    for compressed in (True, False):
        path = root / f"numeric-{compressed}"
        populate(path, VALID)
        axes(path)
        (path / "matrix.mtx").write_text(REAL)
        if compressed:
            for part in path.iterdir():
                compress(part)
        result = run("ed", path, root / f"ed-{compressed}", True)
        a, b = CELLS.splitlines()
        assert ("INPUT 2 2 5 1 1 1\nFEATURE alpha\nFEATURE beta\n"
                f"CELL {a} 7 0 2 1=6 0=1\nCELL {b} 3 2 3 0=2 0=1 1=0\n") in result, result
        for mode in ("adt", "ref", "plain"):
            out = root / f"{mode}-{compressed}"
            run(mode, path, out, True)
            assert (out / "matrix.mtx").read_text() == CONVERTED
            assert (out / "barcodes.tsv").read_text() == CELLS
            first, second = ("alpha", "beta") if mode == "adt" else ("id1", "id2")
            assert (out / "features.tsv").read_text() == (
                f"{first}\talpha\tAntibody Capture\n{second}\tbeta\tAntibody Capture\n")
            if mode == "plain":
                assert not list(out.glob("*.gz"))
            else:
                assert gzip.decompress((out / "matrix.mtx.gz").read_bytes()).decode() == CONVERTED

    for name, data, mode in [
        ("cell-overflow", "2 2 2\n1 2 4294967295\n2 2 1\n", "ed"),
        ("long-overflow", "2 2 1\n1 2 1e25\n", "adt"),
        ("too-many", "2 2 4294967296\n", "ed"),
    ]:
        path = root / name
        populate(path, data)
        axes(path)
        run(mode, path, root / (name + "-out"), False)


def check_axes(root):
    for name in ("features", "barcodes"):
        path = root / (name + "-damaged")
        populate(path, VALID)
        compress(path / (name + ".tsv"), damage=True)
        check_caller(path, root / (name + "-caller"), False)
        run("ed", path, root / (name + "-ed"), False)
        axes(path)
        compress(path / (name + ".txt"), damage=True)
        run("adt", path, root / (name + "-adt"), False)
    for ext in ("txt", "tsv"):
        path = root / ("gzip-" + ext)
        populate(path, VALID)
        axes(path)
        for part in list(path.iterdir()):
            if part.suffix == ".mtx" or part.suffix == "." + ext:
                compress(part)
            else:
                part.unlink()
        check_caller(path, root / ("caller-gzip-" + ext), True)


def check_sparse_columns(root):
    # Empty columns share offsets with their successor. Explicit zeros still
    # occupy one record. Check the actual arrays received by libscrna.
    for name, body, expected in (
        ("empty", "2 4 0\n", ["A 0 0 0", "B 0 0 0", "C 0 0 0", "D 0 0 0"]),
        ("gaps", "2 4 3\n2 4 0\n1 2 9\n2 2 3\n",
         ["A 0 0 0", "B 12 0 2 0=9 1=3", "C 0 2 0", "D 0 2 1 1=0"]),
    ):
        path = root / name
        populate(path, body, cells="A\nB\nC\nD\n")
        result = run("ed", path, root / (name + "-ed"), True)
        cells = [line[5:] for line in result.splitlines() if line.startswith("CELL ")]
        assert cells == expected, result


def check_optional_names(root):
    # Without a name table the first cell still has two positive guides.
    # The separator must fit even when both fields are empty.
    path = root / "optional-names"
    rows = ["1 1 101", "2 1 10"] + [f"1 {i} {100 if i <= 11 else 1}" for i in range(2, 101)]
    populate(path, f"2 100 {len(rows)}\n" + "\n".join(rows) + "\n",
             cells="".join(f"cell{i}\n" for i in range(1, 101)))
    result = run("labels", path, root / "labels", True)
    assert "UNLABELED 2 111 [|] [Unknown]" in result, result


def check_input_precedence(root):
    path = root / "both"
    populate(path, VALID)
    axes(path)
    # A valid gzip copy must never hide damage to the selected plain input.
    matrix = path / "matrix.mtx"
    (path / "matrix.mtx.gz").write_bytes(gzip.compress(matrix.read_bytes()))
    matrix.write_text(HEADER + "2 2 1\n2 2 8\n1 1 7\n")
    check_caller(path, root / "both-caller", False)
    run("ed", path, root / "both-ed", False)
    dest = root / "previous-export"
    dest.mkdir()
    for name in ("barcodes.tsv", "features.tsv", "matrix.mtx"):
        (dest / name).write_text("previous " + name)
        (dest / (name + ".gz")).write_bytes(gzip.compress((dest / name).read_bytes()))
    before = snapshot(dest)
    invoke([HARNESS, "adt", path, dest], False)
    assert snapshot(dest) == before

    # A gzip-only source remains byte-for-byte intact during in-place export.
    matrix.unlink()
    compressed = path / "matrix.mtx.gz"
    compressed.write_bytes(gzip.compress(REAL.encode()))
    original = compressed.read_bytes()
    run("ref", path, path, True)
    assert compressed.read_bytes() == original
    assert matrix.read_text() == CONVERTED
    before = snapshot(path)
    alias = root / "compressed-alias"
    alias.symlink_to(path, target_is_directory=True)
    for dest in (path, alias):
        invoke([HARNESS, "ref", path, dest], False)
        assert snapshot(path) == before


def check_in_place(root):
    path = root / "in-place"
    populate(path, VALID)
    axes(path)
    matrix = path / "matrix.mtx"
    matrix.write_text(REAL)
    alias = root / "alias"
    alias.symlink_to(path, target_is_directory=True)
    run("ref", path, alias, True)
    assert matrix.read_text() == REAL
    assert gzip.decompress((path / "matrix.mtx.gz").read_bytes()).decode() == CONVERTED
    # An identical retry is safe and does not rewrite the compressed matrix.
    gz_before = snapshot(path)["matrix.mtx.gz"]
    run("ref", alias, path, True)
    assert snapshot(path)["matrix.mtx.gz"] == gz_before
    matrix.write_text(HEADER + "2 2 1\n1 2 0 extra\n")
    run("plain", path, path, False)
    assert matrix.read_text().endswith("0 extra\n")
    matrix.write_text(REAL)
    for leaf in ("features.tsv", "matrix.mtx.gz"):
        out = root / ("blocked-" + leaf)
        out.mkdir()
        (out / leaf).symlink_to("/dev/full")
        fail = subprocess.run([HARNESS, "adt", path, out])
        assert fail.returncode == 1 and (out / leaf).is_symlink()
        assert not list(out.glob(".mex-*"))
        assert not list(out.glob(".star-output-*"))
        assert list(out.iterdir()) == [out / leaf]


def check_subset_writes(root):
    path = root / "subset"
    path.mkdir()
    (path / "barcodes.txt").write_text("ACGTACTCTGGATGCA\n")
    for leaf in ("barcodes.tsv", "matrix.mtx", "matrix.mtx.gz"):
        out = root / ("subset-" + leaf)
        out.mkdir()
        (out / leaf).symlink_to("/dev/full")
        previous = out / "features.tsv"
        previous.write_text("previous feature names")
        version = previous.stat().st_ino
        result = subprocess.run([HARNESS, "subset", path, out], capture_output=True)
        assert result.returncode == 1, (leaf, result)
        assert not (out / "matrix_body.tmp").exists()
        assert previous.stat().st_ino == version and previous.read_text() == "previous feature names"
        assert {p.name for p in out.iterdir()} == {leaf, "features.tsv"}


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="star-feature-mex-") as tmp:
        check_adapters(Path(tmp))
        check_axes(Path(tmp))
        check_sparse_columns(Path(tmp))
        check_optional_names(Path(tmp))
        check_input_precedence(Path(tmp))
        check_in_place(Path(tmp))
        check_subset_writes(Path(tmp))
    print("PASS EmptyDrops sparse input, protein MEX conversion, axes and corrupt input handling")
