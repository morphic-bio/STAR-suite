"""End-to-end PIP-seq guide counting on synthetic paired FASTQs."""
import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CLI = ROOT / "scripts/count_pipseq_guides.py"

# Tier lists; the last entry of each makes an all-A read tie across phases.
TIERS = [["ACGTACGT", "TTGGCCAA", "GATCGATC", "AAAAAAAA"],
         ["AACCGG", "AACCTT", "CTAGTC", "AAAAAA"],
         ["CAGTCA", "GTCAGT", "AAAAAA"],
         ["TGCATGCA", "CCAAGGTT", "AAAAAAAA"]]
TARGET = "GATTCCAGTCGGAACT"      # upstream target; the spacer follows it
HOOK = "GTTCAGAGCTAGCTGA"        # downstream hook; the spacer is 20 bases before it
ALPHA = "ACGTTGACCATGCAGTTCGA"
BETA = "TTGACCGTAGGCATCGATGC"
CLOSE = ALPHA[:10] + "A" + ALPHA[11:]   # one substitution from ALPHA
BETWEEN = ALPHA[:10] + "G" + ALPHA[11:]  # one substitution from both ALPHA and CLOSE
TAIL = "GTTTAAGAGC"


def barcode_read(tiers=(0, 0, 0, 0), phase="", bi="ACG", words=None):
    w = words or [TIERS[t][i] for t, i in enumerate(tiers)]
    return phase + w[0] + "ATG" + w[1] + "GAG" + w[2] + "TCGAG" + w[3] + bi + "TTTTT"


def cell(tiers):
    return "".join(TIERS[t][i] for t, i in enumerate(tiers))


X, Y = (0, 0, 0, 0), (1, 1, 1, 1)


def upstream(spacer, lead="TT"):
    return lead + TARGET + spacer + TAIL


class GuideCounts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        subprocess.run(["make", "pipseq-guide-counts"], cwd=ROOT, check=True, capture_output=True)

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.tiers = []
        for i, words in enumerate(TIERS, 1):
            path = self.tmp / f"tier{i}.tsv"
            path.write_text("".join(w + "\n" for w in words))
            self.tiers.append(path)
        self.panel = self.panel_file("panel.csv", [("alpha", TARGET, 16, ALPHA), ("beta", TARGET, 16, BETA),
                                                   ("close", TARGET, 16, CLOSE)])
        self.output = self.tmp / "counts.tsv"

    def panel_file(self, name, rows, header="id,name,read,target,position,sequence,feature_type"):
        path = self.tmp / name
        with path.open("w") as out:
            out.write(header + "\n")
            for gid, target, position, seq in rows:
                out.write(f"{gid},{gid},R2,{target},{position},{seq},CRISPR\n")
        return path

    def fastq(self, lane, records):
        paths = [self.tmp / f"{lane}.R{mate}.fq" for mate in (1, 2)]
        with paths[0].open("w") as r1, paths[1].open("w") as r2:
            for i, (bc, guide) in enumerate(records):
                for mate, handle, seq in [(1, r1, bc), (2, r2, guide)]:
                    handle.write(f"@{lane}.{i}/{mate}\n{seq}\n+\n{'I' * len(seq)}\n")
        return paths

    def run_cli(self, lanes, *options, panel=None, check=True):
        command = [sys.executable, CLI, "--r1", *(p[0] for p in lanes), "--r2", *(p[1] for p in lanes),
                   "--panel", panel or self.panel, "--tiers", *self.tiers, "--output", self.output, *options]
        run = subprocess.run(command, capture_output=True, text=True)
        if check:
            self.assertEqual(run.returncode, 0, run.stderr)
        return run

    def table(self):
        with self.output.open() as handle:
            return {(r["barcode"], r["guide"]): (int(r["reads"]), int(r["exact_barcode_reads"]), int(r["bi_bins"]))
                    for r in csv.DictReader(handle, delimiter="\t")}

    def metrics(self, path=None):
        path = path or self.output.with_name(self.output.stem + ".metrics.tsv")
        with path.open() as handle:
            return {r["metric"]: int(r["value"]) for r in csv.DictReader(handle, delimiter="\t")}

    def standard_records(self):
        corrected = list(TIERS[0][0])
        corrected[7] = "A"
        return [
            (barcode_read(X), upstream(ALPHA)),
            (barcode_read(X, phase="G", bi="CCG"), upstream(ALPHA)),
            (barcode_read(X, phase="CT"), upstream("G" + ALPHA[1:])),       # spacer one substitution off
            (barcode_read(phase="TAC", words=["".join(corrected)] + [TIERS[t][0] for t in (1, 2, 3)]),
             upstream(ALPHA)),                                                # tier 1 corrected
            (barcode_read(Y, bi="GGG"), "TT" + TARGET[:5] + "A" + TARGET[6:] + BETA + TAIL),  # target off by one
            (barcode_read(Y), upstream(CLOSE)),                               # exact beats the neighbor
            (barcode_read(Y), upstream(BETWEEN)),                             # one from ALPHA and CLOSE
            (barcode_read(Y), "ACGT" * 15),                                   # no target
            (barcode_read(Y), "TTTT" + TARGET + ALPHA[:12]),                  # spacer runs off the read
            (barcode_read(Y), upstream("CATCATCATCATCATCATCA")),              # target, unknown spacer
            (barcode_read(Y, bi="ANG"), upstream(BETA)),                      # invalid BI still counts
            (barcode_read(Y), TARGET + ALPHA + "C" + TARGET + BETA),          # two placements, two guides
            (barcode_read(Y), TARGET + ALPHA + "C" + TARGET + ALPHA),         # two placements, one guide
            (barcode_read(words=[TIERS[0][1], "AACCGT", TIERS[2][1], TIERS[3][1]]), upstream(BETA)),  # tier 2 tie
            (barcode_read(words=["CCCCCCCC"] + [TIERS[t][1] for t in (1, 2, 3)]), upstream(BETA)),    # no match
            ("A" * 60, upstream(BETA)),                                       # phases tie
            ("ACGTACGTATG", upstream(BETA)),                                  # too short
        ]

    def test_output_aliases_preserve_inputs_and_old_counts(self):
        mex = self.tmp / "mex"
        mex.mkdir()
        matrix = mex / "matrix.mtx"
        matrix.write_text("previous matrix")
        panel = self.panel.read_bytes()
        lane = self.fastq("alias", [(barcode_read(X), upstream(ALPHA))])

        def reject(*args):
            result = self.run_cli([lane], "--mex-dir", mex, *args, check=False)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(matrix.read_text(), "previous matrix")

        self.output.write_text("previous table")
        reject("--metrics", self.output)
        reject("--metrics", self.tmp / "missing" / "metrics")
        self.assertEqual(self.output.read_text(), "previous table")

        self.output = matrix
        reject()
        self.output = self.tmp / "alias.tsv"
        self.output.hardlink_to(self.panel)
        reject()
        self.assertEqual(self.panel.read_bytes(), panel)

    def test_counts_and_outcomes(self):
        self.run_cli([self.fastq("L1", self.standard_records())])
        self.assertEqual(self.table(), {
            (cell(X), "alpha"): (4, 3, 2),
            (cell(Y), "beta"): (2, 2, 1),
            (cell(Y), "close"): (1, 1, 1),
            (cell(Y), "alpha"): (1, 1, 1),
        })
        m = self.metrics()
        self.assertEqual(m["pairs"], 17)
        self.assertEqual((m["barcode_exact"], m["barcode_corrected"], m["barcode_ambiguous"],
                          m["barcode_nonmatch"], m["barcode_phase_tie"], m["barcode_invalid"]), (12, 1, 1, 1, 1, 1))
        self.assertEqual(m["bi_invalid_with_valid_barcode"], 1)
        self.assertEqual((m["target_not_found"], m["target_without_guide"], m["guide_ambiguous"],
                          m["guide_assigned"]), (1, 2, 2, 8))
        self.assertEqual(m["cell_guide_pairs"], 4)

    def test_first_listed_takes_the_tied_tier(self):
        self.run_cli([self.fastq("L1", self.standard_records())], "--multi-match", "first-listed")
        m = self.metrics()
        self.assertEqual((m["barcode_ambiguous"], m["barcode_corrected"]), (0, 2))
        tied = TIERS[0][1] + TIERS[1][0] + TIERS[2][1] + TIERS[3][1]
        self.assertEqual(self.table()[(tied, "beta")], (1, 0, 1))

    def test_cells_lanes_and_matrix(self):
        lane1 = self.fastq("L1", self.standard_records())
        lane2 = self.fastq("L2", [(barcode_read(X, bi="TTT"), upstream(BETA))])
        cells = self.tmp / "barcodes.tsv"
        cells.write_text(cell(Y) + "\n" + cell(X) + "\n" + cell(Y) + "\n")
        mex = self.tmp / "mex"
        self.run_cli([lane1, lane2], "--cells", cells, "--mex-dir", mex)
        self.assertEqual(self.table(), {
            (cell(X), "alpha"): (4, 3, 2), (cell(X), "beta"): (1, 1, 1),
            (cell(Y), "beta"): (2, 2, 1), (cell(Y), "close"): (1, 1, 1), (cell(Y), "alpha"): (1, 1, 1),
        })
        m = self.metrics()
        self.assertEqual((m["pairs"], m["listed_cells"], m["assigned_outside_listed_cells"]), (18, 2, 0))
        self.assertEqual((mex / "features.txt").read_text().split(), ["alpha", "beta", "close"])
        self.assertEqual((mex / "barcodes.txt").read_text().split(), [cell(Y), cell(X)])
        lines = (mex / "matrix.mtx").read_text().splitlines()
        self.assertEqual(lines[1], "3 2 5")
        self.assertEqual(lines[2:], ["1 1 1", "2 1 2", "3 1 1", "1 2 4", "2 2 1"])
        self.run_cli([lane1, lane2], "--cells", cells, "--mex-dir", mex, "--mex-count", "bins")
        self.assertEqual((mex / "matrix.mtx").read_text().splitlines()[2:],
                         ["1 1 1", "2 1 1", "3 1 1", "1 2 2", "2 2 1"])

    def test_reads_outside_cells_are_left_out(self):
        cells = self.tmp / "barcodes.tsv"
        cells.write_text(cell(X) + "\n")
        self.run_cli([self.fastq("L1", self.standard_records())], "--cells", cells)
        self.assertEqual(self.table(), {(cell(X), "alpha"): (4, 3, 2)})
        m = self.metrics()
        self.assertEqual((m["guide_assigned"], m["assigned_outside_listed_cells"]), (8, 4))

    def test_hook_before_and_read_start(self):
        hook = self.panel_file("hook.csv", [("alpha", HOOK, -20, ALPHA), ("beta", HOOK, -20, BETA)])
        lane = self.fastq("L1", [(barcode_read(X), "CA" + ALPHA + HOOK + "TTTT"),
                                 (barcode_read(X), ALPHA[5:] + HOOK + "TTTT"),        # spacer before the read
                                 (barcode_read(Y), "GGGG" + BETA + HOOK[:-1] + "C")])  # hook one off
        self.run_cli([lane], panel=hook)
        self.assertEqual(self.table(), {(cell(X), "alpha"): (1, 1, 1), (cell(Y), "beta"): (1, 1, 1)})
        self.assertEqual(self.metrics()["target_without_guide"], 1)
        start = self.panel_file("start.csv", [("alpha", "5p", 5, ALPHA), ("beta", "", 5, BETA)])
        lane = self.fastq("L2", [(barcode_read(X), "GGGGG" + BETA + TAIL),
                                 (barcode_read(X), "GGGGG" + BETA[:10])])
        self.run_cli([lane], panel=start)
        self.assertEqual(self.table(), {(cell(X), "beta"): (1, 1, 1)})
        m = self.metrics()
        self.assertEqual((m["target_not_found"], m["target_without_guide"]), (0, 1))

    def test_barcode_offset(self):
        lane = self.fastq("L1", [("NNNNNNN" + barcode_read(X, phase="C"), upstream(ALPHA))])
        self.run_cli([lane])
        self.assertEqual(self.table(), {})
        self.run_cli([lane], "--barcode-offset", "7")
        self.assertEqual(self.table(), {(cell(X), "alpha"): (1, 1, 1)})

    def test_guide_reads_only(self):
        lane = self.fastq("L1", self.standard_records())
        run = subprocess.run([sys.executable, CLI, "--guide-reads-only", "--r2", lane[1], "--panel", self.panel,
                              "--output", self.output], capture_output=True, text=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        with self.output.open() as handle:
            totals = {r["guide"]: int(r["reads"]) for r in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(totals, {"alpha": 5, "beta": 6, "close": 1})
        m = self.metrics()
        self.assertEqual(m["reads"], 17)
        self.assertEqual(m["guide_assigned"] + m["guide_ambiguous"] + m["target_without_guide"]
                         + m["target_not_found"], 17)

    def test_global_ties_include_ambiguous_spacers(self):
        read = "ACGTTGACCATGCAGTTCGAT"
        shifted = read[1:11] + "A" + read[12:]
        pair = [("first", "5p", 0, read[:19] + "C"),
                ("second", "5p", 0, read[:19] + "G")]
        third = ("third", "5p", 1, shifted)
        exact = ("third", "5p", 1, read[1:])
        lane = self.fastq("groups", [(barcode_read(X), read)])
        for panel, winner in [(pair + [third], False), ([third] + pair, False),
                              ([pair[0], third], False), (pair + [exact], True),
                              ([exact] + pair, True)]:
            with self.subTest(panel=panel):
                self.run_cli([lane], panel=self.panel_file("groups.csv", panel))
                self.assertEqual(self.table(), {(cell(X), "third"): (1, 1, 1)} if winner else {})
                self.assertEqual(self.metrics()["guide_ambiguous"], int(not winner))

    def test_repeated_best_placements_of_one_guide(self):
        read = TARGET + ALPHA + TARGET + ALPHA
        lane = self.fastq("repeat", [(barcode_read(X), read)])
        self.run_cli([lane])
        self.assertEqual(self.table(), {(cell(X), "alpha"): (1, 1, 1)})
        self.assertEqual(self.metrics()["guide_ambiguous"], 0)

    def test_rejects_bad_input(self):
        lane = self.fastq("L1", self.standard_records()[:2])
        mates = list(lane)
        mates[1].write_text(mates[1].read_text().replace("@L1.1/2", "@L1.9/2"))
        run = self.run_cli([mates], check=False)
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("mate mismatch", run.stderr)
        good = self.fastq("L2", self.standard_records()[:2])
        bad_panels = {
            "r1.csv": [("a", TARGET, 16, ALPHA)],
            "dup_id.csv": [("a", TARGET, 16, ALPHA), ("a", TARGET, 16, BETA)],
            "dup_seq.csv": [("a", TARGET, 16, ALPHA), ("b", TARGET, 16, ALPHA)],
            "lengths.csv": [("a", TARGET, 16, ALPHA), ("b", TARGET, 16, BETA[:19])],
            "start.csv": [("a", "5p", -1, ALPHA)],
            "bases.csv": [("a", TARGET, 16, ALPHA[:19] + "N")],
        }
        for name, rows in bad_panels.items():
            path = self.panel_file(name, rows)
            if name == "r1.csv":
                path.write_text(path.read_text().replace(",R2,", ",R1,"))
            run = self.run_cli([good], panel=path, check=False)
            self.assertNotEqual(run.returncode, 0, name)
        cells = self.tmp / "short.tsv"
        cells.write_text("ACGT\n")
        self.assertNotEqual(self.run_cli([good], "--cells", cells, check=False).returncode, 0)


if __name__ == "__main__":
    unittest.main()
