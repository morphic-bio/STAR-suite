"""Check OCM MEX routing without a second build or an alignment dataset."""
import gzip
from pathlib import Path
import tempfile
from run_ocm_direct_counts_regression import check_invalid, compare, payload, prepare, run

ROOT = Path(__file__).resolve().parents[1]
BINARY = ROOT / "core/legacy/source/ocm_multi_unit_tests"
FIXTURE = ROOT / "tests/fixtures/ocm_multi_tiny"
RAW = "run/Solo.out/GeneFull/raw/matrix.mtx"
SPLICED = "run/Solo.out/Velocyto/raw/spliced.mtx"
HEADER = "%%MatrixMarket matrix coordinate real general\n% meta\n"
BODY = "2 5 6\n2 4 4\n1 1 1.6\n1 3 3\n2 2 2\n1 1 1\n2 1 0\n"


def entries(path):
    return [s for s in payload(path).decode().splitlines() if not s.startswith("%")]


def check_routing(root, native):
    plain = prepare(FIXTURE, root / f"plain-{native}", native)
    (plain / RAW).write_text(HEADER + BODY)
    if native:
        (plain / SPLICED).write_text(HEADER + "2 4 2\n1 1 5.6\n2 2 7\n")
    compressed = prepare(plain, root / f"gzip-{native}", native)
    for name in [RAW, SPLICED] if native else [RAW]:
        path = compressed / name
        path.with_suffix(".mtx.gz").write_bytes(gzip.compress(path.read_bytes()))
        path.unlink()
    run(BINARY, plain)
    run(BINARY, compressed, threads=1, memory=0)
    compare(plain, compressed)
    assert entries(plain / "outs/multi/count/raw_feature_bc_matrix/matrix.mtx.gz") == [
        "2 5 6", "2 2 4", "1 5 1", "1 3 3", "2 4 2", "1 5 1", "2 5 0"]
    sample = plain / "samples/GCM1-Day-4/run/outs"
    expected = (["2 1 2", "1 1 2", "1 1 1"] if native else
                ["2 1 3", "1 1 1", "1 1 1", "2 1 0"])
    assert entries(sample / "raw_feature_bc_matrix/matrix.mtx.gz") == expected
    velo = sample / "raw_velocyto_feature_bc_matrix"
    for layer in ("spliced", "matrix"):
        assert entries(velo / (layer + ".mtx.gz")) == ["2 1 1", "1 1 6" if native else "1 1 5"]


def check_failures(root):
    check_invalid(BINARY, FIXTURE, root, {})
    cases = [
        (True, RAW, HEADER + "2 5 1 extra\n1 1 2\n"),
        (False, RAW, HEADER + "2 5 1\n1 1 2 trailing\n"),
        (True, RAW, HEADER.replace("coordinate", "array") + BODY),
        (True, RAW, HEADER + "2 5 0\n1 1 2\n"),
        (True, SPLICED, HEADER + "2 4 1\n1 1 2 trailing\n"),
        (True, SPLICED, HEADER + "3 4 1\n1 1 2\n"),
    ]
    for i, (native, name, data) in enumerate(cases):
        path = prepare(FIXTURE, root / f"rejected-{i}", native)
        (path / name).write_text(data)
        # Native Velocyto follows GEX, so GEX files may already exist.
        run(BINARY, path, success=False, late_failure=name == SPLICED)
        log = (path / "caller.log").read_text()
        assert "Invalid MEX" in log or "rows disagree with feature axis" in log, log


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="star-ocm-mex-") as temp:
        for native in (True, False):
            check_routing(Path(temp), native)
        check_failures(Path(temp))
    print("PASS OCM pooled, native, existing and Velocyto MEX routing and validation")
