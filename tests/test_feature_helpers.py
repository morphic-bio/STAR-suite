"""Exercise both counters' production objects using their own struct definitions."""
import json
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def exercise(module, work):
    directory = ROOT / "core/features" / module
    work.mkdir()
    flags = []
    if module == "feature_barcodes":
        flags = subprocess.check_output(["pkg-config", "--cflags", "glib-2.0"], text=True).split()
    subprocess.run(["gcc", "-Iinclude", *flags, str(ROOT / "tests/test_feature_helpers.c"),
                    "memory.o", "queue.o", "heatmap.o", "globals.o", "-lm", "-o", work / "test"],
                   check=True, cwd=directory)
    subprocess.run(["./test"], check=True, cwd=work)
    outputs = {}
    for kind in ("types", "counts"):
        name = f"Feature_{kind}_heatmap"
        data = json.loads((work / f"{name}.json").read_text())
        assert data["feature_labels"] == ["A", "B"], data
        assert data["matrix"] == [[4, 1], [3, 2]], data
        # The type histogram corrects each richness bin for multiplicity.
        assert data["column_sums"] == [7, 1 if kind == "types" else 3], data
        assert "Plotly.newPlot('heatmap'" in (work / f"{name}.html").read_text()
        for ext in ("json", "html"):
            outputs[name, ext] = (work / f"{name}.{ext}").read_bytes()
    return outputs


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        assert exercise("process_features", root / "pf") == exercise("feature_barcodes", root / "fb")
    print("PASS: both counters' queues, memory pools and heatmap HTML/JSON")
