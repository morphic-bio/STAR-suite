"""Identical-UMI votes only. No tied UMI can become evidence for another."""
from pathlib import Path
import sys
import tempfile
from test_soft_guides import GUIDES, U1, U2, U3, U1_NEIGHBOR, barcodes, case, run, matrix


def test(exe, tmp):
    groups = [
        case((U1, {0: 2, 1: 2}), (U2, {0: 2})),
        case((U1, {0: 2, 1: 2}), (U2, {0: 3}), (U3, {1: 2}), (U1_NEIGHBOR, {1: 2})),
        case((U1, {0: 4, 1: 4}), (U2, {0: 2}), (U3, {1: 2})),
        case((U1, {0: 2, 1: 2}), (U2, {1: 3, 2: 3})),
        case((U1, {0: 3, 1: 3}), (U2, {1: 1})),
        case((U1, {0: 3, 1: 3}), (U2, {0: 4, 2: 2}), (U3, {1: 3, 0: 3, 2: 2}),
             (U1_NEIGHBOR, {2: 4})),
        case((U1, {0: 2, 1: 2}), (U2, {0: 3}), (U3, {2: 3}), (U1_NEIGHBOR, {0: 2, 2: 2})),
    ]
    bars = dict(enumerate(barcodes(len(groups))))
    reads = [(bars[i] + u, "GGACGT" + GUIDES[g] + "TAGCAA")
             for i, group in enumerate(groups) for u, g, n in group for _ in range(n)]
    for minimum in (0, 1):
        expected = [{0: 2}, {0: 1, 1: 3}, {0: 1, 1: 1}, {}, {} if minimum else {1: 2},
                    {0: 3, 2: 1}, {0: 2, 2: 1}]
        for shuffle in (0, 7):
            out = run(exe, tmp / f"run-{minimum}-{shuffle}", bars, reads, 2, "corroborated",
                      soft=False, minimum=minimum, shuffle=shuffle)
            cols = (out / "barcodes.txt").read_text().splitlines()
            actual = matrix(out / "matrix.mtx", cols, ordered=False)
            assert actual == {(bars[i], g): n for i, row in enumerate(expected)
                              for g, n in row.items()}, actual
    print("PASS corroborated counts, minimum, ties, non-leaders and fixed outright wins")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        test(Path(sys.argv[1]).resolve(), Path(work))
