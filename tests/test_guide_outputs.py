"""Inject a failure after the guide files have started replacing old results."""
import os
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from guide_outputs import MEX, guide_outputs


def test_rollback():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        table, report, mex = root / "old.tsv", root / "report.tsv", root / "mex"
        mex.mkdir()
        (mex / "matrix.mtx").write_text("old matrix")
        table.write_text("old table")
        report.write_text("old report")
        replace = os.replace

        def fail_last(src, dest):
            if dest == table:
                raise OSError("injected publication failure")
            replace(src, dest)

        with patch("guide_outputs.os.replace", fail_last):
            try:
                with guide_outputs([], table, mex, report) as (_, counts, matrix, metrics):
                    counts.write_text("new table")
                    metrics.write_text("new report")
                    for name in MEX:
                        (matrix / name).write_text("new data")
            except OSError as error:
                assert "injected publication failure" in str(error)
            else:
                raise AssertionError("failure was ignored")
        assert table.read_text() == "old table"
        assert report.read_text() == "old report"
        assert list(mex.iterdir()) == [mex / "matrix.mtx"]
        assert (mex / "matrix.mtx").read_text() == "old matrix"


if __name__ == "__main__":
    test_rollback()
