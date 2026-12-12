"""End-to-end Parse v3 guide policy boundaries, using synthetic FASTQs."""
import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CLI = ROOT / "scripts/count_splitseq_guides.py"
ANCHOR = "CGTTCGCTAGCA"
SCAFFOLD = "GTCGATTCGAGCTATC"
ALPHA = "ACCTTACCGGTAGTCCGACT"
PARTNER = ALPHA[4:] + "AGCA"
CLOSE = "GG" + ALPHA[2:]
WELLS = ["ATCGACTG", "TTGCAACC", "CGTATGCC"]
UMIS = ["ACGTACGTAA", "ACGTACGTAC", "ACGTACGTAG", "ACGTACGTAT", "ACGTACGTCA"]


def anchored(spacer, offset=35, anchor=ANCHOR):
    return "T" * (offset - len(anchor)) + anchor + spacer


class GuideCounts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        subprocess.run(["make", "splitseq-guide-counts"], cwd=ROOT, check=True, capture_output=True)

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.panel = self.tmp / "panel.csv.gz"
        with gzip.open(self.panel, "wt") as handle:
            handle.write("#Guide_Name,Prefix,Guide_Sequence,Suffix\n")
            for name, spacer in [("alpha", ALPHA), ("partner", PARTNER), ("close", CLOSE)]:
                handle.write(f"{name},{ANCHOR},{spacer},{SCAFFOLD}\n")
        for i, well in enumerate(WELLS, 1):
            (self.tmp / f"round{i}.tsv").write_text(well + "\n")
        (self.tmp / "overlaps.tsv").write_text("guide\tpartner\tshift\nalpha\tpartner\t4\n")
        self.output = self.tmp / "counts.tsv"

    def fastq(self, lane, records):
        paths = [self.tmp / f"{lane}.R{mate}.fq" for mate in (1, 2)]
        with paths[0].open("w") as r1, paths[1].open("w") as r2:
            for i, (spacer_read, umi, exact) in enumerate(records):
                first = WELLS[0] if exact else "C" + WELLS[0][1:]
                barcode = umi + WELLS[2] + "T"*12 + WELLS[1] + "T"*12 + first
                for mate, handle, seq in [(1, r1, spacer_read), (2, r2, barcode)]:
                    handle.write(f"@{lane}.{i}/{mate}\n{seq}\n+\n{'I' * len(seq)}\n")
        return paths

    def command(self, lanes):
        return [sys.executable, CLI, "--r1", *(p[0] for p in lanes), "--r2", *(p[1] for p in lanes),
                "--panel", self.panel, "--whitelist-dir", self.tmp, "--overlaps", self.tmp / "overlaps.tsv",
                "--output", self.output]

    def run_lanes(self, lanes, *options):
        run = subprocess.run(self.command(lanes) + list(options), capture_output=True, text=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        with self.output.open() as handle:
            pairs = {row.pop("guide"): row for row in csv.DictReader(handle, delimiter="\t")}
        return pairs, dict(ln.split("\t") for ln in run.stderr.splitlines())

    def test_output_aliases_preserve_inputs_and_old_counts(self):
        mex = self.tmp / "mex"
        mex.mkdir()
        matrix = mex / "matrix.mtx"
        matrix.write_text("previous matrix")
        panel = self.panel.read_bytes()
        lane = self.fastq("alias", [(anchored(ALPHA), UMIS[0], True)])

        def reject():
            result = subprocess.run(self.command([lane]) + ["--mex-dir", mex], capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(matrix.read_text(), "previous matrix")

        self.output = matrix
        reject()
        self.output = self.tmp / "alias.tsv"
        self.output.hardlink_to(self.panel)
        reject()
        self.assertEqual(self.panel.read_bytes(), panel)

    def test_fixed_position_uses_one_guide_per_read(self):
        shifted = anchored(ALPHA, 31) + PARTNER[-4:]  # partner begins at 35
        reads = [shifted, "T"*35 + ALPHA[:-1] + "A", "T"*35 + "GC" + ALPHA[2:],
                 anchored(ALPHA, 30), "T"*35 + ALPHA[:-1]]
        lane = self.fastq("fixed", [(r, UMIS[0], True) for r in reads])
        pairs, metrics = self.run_lanes([lane], "--guide-position-policy", "fixed")
        self.assertEqual({g: r["reads"] for g, r in pairs.items()}, {"alpha": "1", "partner": "1"})
        self.assertEqual((metrics["fixed_position"], metrics["unassigned_after_cell_and_umi_filters"]), ("2", "3"))
        # A library whose guide starts in the first cycle.
        lane = self.fastq("offset", [(ALPHA, UMIS[0], True)])
        pairs, _ = self.run_lanes([lane], "--guide-position-policy", "fixed", "--expected-offset", "0")
        self.assertEqual(set(pairs), {"alpha"})

    def test_fixed_radius_both_sides_and_read_ends(self):
        reads = ["T" * p + ALPHA for p in range(32, 39)]
        lane = self.fastq("shifts", [(r, UMIS[0], True) for r in reads])
        fixed = ["--guide-position-policy", "fixed"]
        for radius, hits in [(0, 1), (1, 3), (2, 5)]:
            with self.subTest(radius=radius):
                pairs, _ = self.run_lanes([lane], *fixed, "--guide-offset-tolerance", str(radius))
                self.assertEqual({g: int(r["reads"]) for g, r in pairs.items()}, {"alpha": hits})
        lane = self.fastq("edges", [(r, UMIS[0], True) for r in (ALPHA, "TT"+ALPHA, ALPHA[:-1])])
        pairs, _ = self.run_lanes([lane], *fixed, "--expected-offset", "0", "--guide-offset-tolerance", "2")
        self.assertEqual(pairs["alpha"]["reads"], "2")

    def test_fixed_radius_ranks_sequence_then_position_and_rejects_ties(self):
        read = "G" + ALPHA + "T"
        left, center, right = read[:20], read[1:21], read[2:]
        lane = self.fastq("rank", [(read, UMIS[0], True)])
        # Use only these deliberately overlapping spacers.
        (self.tmp / "overlaps.tsv").write_text("guide\tpartner\tshift\n")
        def call(spacers, radius):
            with gzip.open(self.panel, "wt") as handle:
                handle.write("#Guide_Name,Prefix,Guide_Sequence,Suffix\n")
                for name, spacer in spacers.items():
                    handle.write(f"{name},{ANCHOR},{spacer},{SCAFFOLD}\n")
            pairs, _ = self.run_lanes([lane], "--guide-position-policy", "fixed", "--expected-offset", "1",
                                      "--guide-offset-tolerance", str(radius))
            return {g: int(r["reads"]) for g, r in pairs.items()}
        weak = {"center": "T"+center[1:], "left": left}
        self.assertEqual(call(weak, 0), {"center": 1})
        self.assertEqual(call(weak, 1), {"left": 1})
        self.assertEqual(call({"left":left, "center":center, "right":right}, 1), {"center": 1})
        self.assertEqual(call({"left":left, "right":right}, 1), {})
        # Two Hamming-one guides at the left tie with a Hamming-one guide on the right.
        self.assertEqual(call({"l1":"A"+left[1:], "l2":"C"+left[1:], "r":right[:-1]+"A"}, 1), {})
        # One repeated spacer on both sides is a single observation.
        lane = self.fastq("repeat", [("AC"*11, UMIS[0], True)])
        self.assertEqual(call({"repeated":"AC"*10}, 1), {"repeated": 1})

    def test_fixed_radius_rejects_invalid_arguments(self):
        lane = self.fastq("invalid", [(ALPHA, UMIS[0], True)])
        for options in (["--guide-offset-tolerance", "1"],
                        ["--guide-position-policy", "fixed", "--guide-offset-tolerance", "-1"]):
            run = subprocess.run(self.command([lane]) + options, capture_output=True, text=True)
            self.assertNotEqual(run.returncode, 0)
            self.assertIn("tolerance", run.stderr)

    def test_umi_pairing_uses_each_singleton_once(self):
        # AA and AC each have two reads; the AG singleton can pair with either.
        # The singleton for a different guide and the distant singleton are ineligible.
        rows = [(anchored(ALPHA), u, True) for u in [UMIS[0], UMIS[1], UMIS[0], UMIS[1],
                                                     UMIS[2], "TGCATGCAAC"]]
        rows += [(anchored(PARTNER), UMIS[3], True)]
        lanes = [self.fastq("a", rows[:3]), self.fastq("b", rows[3:])]
        options = ["--calling-policy", "absolute", "--min-family-reads", "3", "--min-guide-umis", "1"]
        raw, _ = self.run_lanes(lanes, *options)
        self.assertEqual(raw["alpha"]["called"], "0")
        merged, metrics = self.run_lanes(lanes, "--umi-family-policy", "merge-2-plus-1", *options)
        self.assertEqual([merged["alpha"][k] for k in ("reads", "raw_umis", "qualifying_umis", "called")],
                         ["6", "4", "1", "1"])
        self.assertEqual((merged["partner"]["called"], metrics["merged_two_plus_one"]), ("0", "1"))

    def test_directional_umi_merge(self):
        # Neighbors of B: B1, B2 and B3 differ at the last base, F at the first. C is two from B, one from B1.
        # W is one from C and at least two from B and B1.
        B, B1, B2, B3, C, F, W = ("ACGTACGTAA", "ACGTACGTAC", "ACGTACGTAG", "ACGTACGTAT", "ACGTACGTCC",
                                  "CCGTACGTAA", "TCGTACGTCC")
        far = [B, "TGCATGCAAC", "CATGCATGGT", "GTACGTACTG", "AACCGGTTAC"]
        directional = ["--umi-family-policy", "directional", "--calling-policy", "absolute"]
        def run(name, families, min_reads, min_umis=1, policy=directional):
            lane = self.fastq(name, [(anchored(ALPHA), u, True) for u, n in families for _ in range(n)])
            pairs, metrics = self.run_lanes([lane], *policy, "--min-family-reads", str(min_reads),
                                            "--min-guide-umis", str(min_umis))
            row = pairs["alpha"]
            return tuple(int(row[k]) for k in ("reads", "raw_umis", "qualifying_umis", "called")), metrics
        # (families, family read minimum, guide UMI minimum, expected reads/raw/qualifying/called, UMIs absorbed)
        cases = {
            "child_absorbed": ([(B, 10), (B1, 5)], 15, 1, (15, 2, 1, 1), 1),
            "child_too_large": ([(B, 10), (B1, 6)], 6, 2, (16, 2, 2, 1), 0),
            "child_too_large_floor": ([(B, 10), (B1, 6)], 11, 1, (16, 2, 0, 0), 0),
            "chain": ([(B, 100), (B1, 20), (C, 5)], 125, 1, (125, 3, 1, 1), 2),
            "chain_blocked": ([(B, 100), (B1, 20), (C, 15)], 120, 1, (135, 3, 1, 1), 1),
            "chain_blocked_both": ([(B, 100), (B1, 20), (C, 15)], 15, 2, (135, 3, 2, 1), 1),
            "two_singletons": ([(B, 1), (B1, 1)], 2, 1, (2, 2, 1, 1), 1),
            "equal_threes": ([(B, 3), (B1, 3)], 3, 2, (6, 2, 2, 1), 0),
            "two_joins_three": ([(B, 3), (B1, 2)], 5, 1, (5, 2, 1, 1), 1),
            "first_base": ([(B, 10), (F, 2)], 12, 1, (12, 2, 1, 1), 1),
            "siblings": ([(B, 10), (B1, 3), (B2, 3)], 16, 1, (16, 3, 1, 1), 2),
            "a_to_t": ([(B, 10), (B3, 4)], 14, 1, (14, 2, 1, 1), 1),
            # B and C tie at two reads; B sorts first and takes B1, then C takes W: 3 + 3. C first would
            # take B1 and W: 4 + 2.
            "tie_by_sequence": ([(B, 2), (C, 2), (B1, 1), (W, 1)], 3, 2, (6, 4, 2, 1), 2),
            # B takes B1 first, so C, which could have absorbed B1, stays alone.
            "larger_parent_first": ([(B, 10), (C, 9), (B1, 4)], 14, 1, (23, 3, 1, 1), 1),
            "larger_parent_first_both": ([(B, 10), (C, 9), (B1, 4)], 9, 2, (23, 3, 2, 1), 1),
            "called_five": ([(u, 3) for u in far], 3, 5, (15, 5, 5, 1), 0),
            "four_and_a_two": ([(u, 3) for u in far[:4]] + [(far[4], 2)], 3, 5, (14, 5, 4, 0), 0),
        }
        for name, (families, min_reads, min_umis, expected, absorbed) in cases.items():
            with self.subTest(case=name):
                row, metrics = run(name, families, min_reads, min_umis)
                self.assertEqual(row, expected)
                self.assertEqual(metrics["merged_directional"], str(absorbed))
                self.assertNotIn("merged_two_plus_one", metrics)
        # Without merging, the 15-read floor rejects both raw families.
        row, metrics = run("raw", [(B, 10), (B1, 5)], 15, policy=["--calling-policy", "absolute"])
        self.assertEqual(row, (15, 2, 0, 0))
        self.assertNotIn("merged_directional", metrics)
        # Families are merged within a cell and guide, never across guides, and lanes are summed first.
        rows = [(anchored(ALPHA), B, True)] * 10 + [(anchored(PARTNER), B1, True)]
        lanes = [self.fastq("guide_a", rows[:6]), self.fastq("guide_b", rows[6:])]
        pairs, metrics = self.run_lanes(lanes, *directional, "--min-family-reads", "1", "--min-guide-umis", "1")
        self.assertEqual([pairs["alpha"][k] for k in ("reads", "raw_umis", "qualifying_umis")], ["10", "1", "1"])
        self.assertEqual([pairs["partner"][k] for k in ("reads", "raw_umis", "qualifying_umis")], ["1", "1", "1"])
        self.assertEqual(metrics["merged_directional"], "0")
        # The relative family floor of the supported policy uses the merged families: 3% of 140 reads
        # needs 5 reads, while 3% of the largest raw family, 100 reads, needs 3.
        supported = ["--min-family-reads", "4", "--min-guide-umis", "2", "--min-family-percent", "3"]
        for small, policy, expected in [(4, "directional", ["3", "1", "0"]), (5, "directional", ["3", "2", "1"]),
                                        (4, "raw", ["3", "3", "1"])]:
            with self.subTest(small=small, policy=policy):
                lane = self.fastq(f"supported{small}", [(anchored(ALPHA), u, True)
                                                        for u, n in [(B, 100), (B1, 40), (far[1], small)]
                                                        for _ in range(n)])
                pairs, _ = self.run_lanes([lane], "--umi-family-policy", policy, *supported)
                self.assertEqual([pairs["alpha"][k] for k in ("raw_umis", "qualifying_umis", "called")], expected)

    def test_evidence_and_precedence(self):
        rescue = "T"*35 + ALPHA
        r1 = [
            anchored(ALPHA, 20), anchored(ALPHA, 110), anchored(ALPHA, 28, "A"+ANCHOR[1:]),
            anchored(ALPHA, 22) + anchored(PARTNER),  # first exact anchor wins
            "T"*34 + ALPHA + SCAFFOLD, "T"*36 + ALPHA + SCAFFOLD[:-1]+"T",
            rescue + PARTNER[-4:] + SCAFFOLD, rescue, rescue + PARTNER[-4:],
            anchored("GC" + ALPHA[2:]),  # equally close to alpha and close
            anchored(ALPHA, 111), anchored(ALPHA, 19),
            anchored(ALPHA[:-1] + "N"), anchored(ALPHA, 35, "A"+ANCHOR[1:]) + anchored(PARTNER, 35, "A"+ANCHOR[1:]),
            anchored("T"*20, 20) + anchored(PARTNER, 25),  # no retry at later exact anchor
        ]
        pairs, metrics = self.run_lanes([self.fastq("l", [(r, UMIS[0], True) for r in r1])])
        self.assertEqual(set(pairs), {"alpha"})
        self.assertEqual((metrics["upstream_anchor"], metrics["immediate_scaffold"], metrics["overlapping_spacer"]),
                         ("5", "2", "1"))
        self.assertEqual(pairs["alpha"]["reads"], "8")

    def test_family_and_exact_barcode_boundaries_across_lanes(self):
        first, second = [], []
        # At 1,350 reads the relative floor is 41. Split each family across lanes.
        for i, size in enumerate([1350, 41, 41, 41, 40]):
            row = (anchored(ALPHA), UMIS[i], True)
            first.extend([row] * (size//2))
            second.extend([row] * (size - size//2))
        # Exactly 10% exact-barcode reads passes. One fewer exact read fails.
        for spacer, exact_reads in [(PARTNER, 16), (CLOSE, 15)]:
            first.extend((anchored(spacer), UMIS[j//40], j < exact_reads) for j in range(160))
        first.extend([(anchored(ALPHA), "A"*10, True), (anchored(ALPHA), "N"+UMIS[0][1:], True)])
        pairs, _ = self.run_lanes([self.fastq("x", first), self.fastq("y", second)])
        self.assertEqual(pairs["alpha"]["barcode"], "".join(WELLS))
        self.assertEqual([pairs["alpha"][k] for k in ("raw_umis", "qualifying_umis", "called")], ["5","4","1"])
        self.assertEqual([pairs["partner"][k] for k in ("reads","exact_barcode_reads","called")], ["160","16","1"])
        self.assertEqual(pairs["close"]["called"], "0")

    def test_cc_barcode_geometry(self):
        pair = self.fastq("cc", [(anchored(ALPHA, 37), UMIS[0], True)])
        # Keep the UMI and round 3 fixed. CC uses 30- and 22-base linkers in R2.
        lines = pair[1].read_text().splitlines()
        lines[1] = UMIS[0] + WELLS[2] + "T"*30 + WELLS[1] + "T"*22 + WELLS[0]
        lines[3] = "I"*len(lines[1])
        pair[1].write_text("\n".join(lines)+"\n")
        subprocess.run(self.command([pair]) + ["--barcode-offsets","78","48","10","--expected-offset","37"],
                       capture_output=True, check=True)
        with self.output.open() as handle:
            row, = csv.DictReader(handle, delimiter="\t")
        self.assertEqual((row["barcode"], row["guide"], row["exact_barcode_reads"]),
                         ("".join(WELLS), "alpha", "1"))

    def test_absolute_thresholds_from_fastq(self):
        reads = [(anchored(ALPHA), umi, False) for umi, n in zip(UMIS, [110, 3, 2])
                 for _ in range(n)]
        cmd = self.command([self.fastq("s", reads)]) + ["--calling-policy", "absolute"]
        for min_reads, min_umis, expected in [(3, 1, (2, 1)), (3, 2, (2, 1)),
                                              (3, 3, (2, 0)), (4, 2, (1, 0)), (2, 3, (3, 1))]:
            with self.subTest(min_reads=min_reads, min_umis=min_umis):
                subprocess.run(cmd + ["--crsp_read_thresh", str(min_reads), "--crsp_tscp_thresh", str(min_umis)],
                               check=True, capture_output=True)
                with self.output.open() as handle:
                    row, = csv.DictReader(handle, delimiter="\t")
                self.assertEqual((int(row["qualifying_umis"]), int(row["called"])), expected)
                self.assertEqual(row["exact_barcode_reads"], "0")

    def test_support_threshold_overrides(self):
        reads = [(anchored(ALPHA), umi, i == 0) for umi, n in zip(UMIS, [90, 10])
                 for i in range(n)]
        cmd = self.command([self.fastq("support", reads)]) + ["--min-family-reads", "1", "--min-guide-umis", "2"]
        for relative, exact_n, exact_pct, expected in [(11, 2, 2, "1"), (12, 2, 2, "0"),
                                                      (11, 3, 2, "0"), (11, 2, 3, "0")]:
            subprocess.run(cmd + ["--min-family-percent", str(relative), "--min-exact-barcode-reads",
                                  str(exact_n), "--min-exact-barcode-percent", str(exact_pct)],
                           check=True, capture_output=True)
            with self.output.open() as handle:
                row, = csv.DictReader(handle, delimiter="\t")
            self.assertEqual(row["called"], expected)

    def test_mex_feeds_dominance_caller(self):
        cell = "".join(WELLS)
        cells = self.tmp / "cells.txt"
        # File order is kept and a repeated barcode is listed once.
        cells.write_text(f"{'T' * 24}\n{cell}\n{'T' * 24}\n")
        reads = [(anchored(ALPHA), umi, True) for umi in UMIS[:3] for _ in range(3)]
        reads += [(anchored(CLOSE), UMIS[3], True)] * 3 + [(anchored(CLOSE), UMIS[4], True)]
        mex = self.tmp / "mex"
        run = subprocess.run(self.command([self.fastq("mex", reads)]) + [
            "--cells", cells, "--calling-policy", "absolute", "--crsp_read_thresh", "2",
            "--crsp_tscp_thresh", "1", "--mex-dir", mex], capture_output=True, text=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(sorted(p.name for p in mex.iterdir()), ["barcodes.txt", "features.txt", "matrix.mtx"])
        self.assertEqual((mex / "features.txt").read_text(), "alpha\npartner\nclose\n")
        self.assertEqual((mex / "barcodes.txt").read_text(), f"{'T' * 24}\n{cell}\n")
        self.assertEqual((mex / "matrix.mtx").read_text(),
                         "%%MatrixMarket matrix coordinate integer general\n3 2 2\n1 2 3\n3 2 1\n")

        subprocess.run(["make", "-C", "core/features/process_features", "call_features"],
                       cwd=ROOT, check=True, capture_output=True)
        caller = ROOT / "core/features/process_features/call_features"
        for ratio, expected in [("3", "alpha"), ("4", "Multiplet")]:
            with self.subTest(ratio=ratio):
                calls = self.tmp / f"calls_{ratio}"
                subprocess.run([caller, "-m", "1", "-f", "0", "-g", "1", "--min-ratio", ratio, mex, calls],
                               check=True, capture_output=True)
                with (calls / "feature_calls.csv").open() as handle:
                    row, = csv.DictReader(handle)
                self.assertEqual((row["barcode"], row["feature_call"]), (cell, expected))
                with (calls / "feature_call_details.csv").open() as handle:
                    row, = csv.DictReader(handle)
                self.assertEqual([row[k] for k in ("top_feature", "top_umis", "second_feature", "second_umis",
                                                   "total_umis", "top_second_ratio")],
                                 ["alpha", "3", "close", "1", "4", "3"])

    def test_mate_error_preserves_existing_output(self):
        pair = self.fastq("x", [(anchored(ALPHA), UMIS[0], True)])
        pair[1].write_text(pair[1].read_text().replace("@x.0", "@different"))
        self.output.write_text("original\n")
        run = subprocess.run(self.command([pair]) + ["--mex-dir", self.tmp / "mex"], capture_output=True, text=True)
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("FASTQ mate mismatch", run.stderr)
        self.assertEqual(self.output.read_text(), "original\n")
        self.assertFalse((self.tmp / "mex").exists())


if __name__ == "__main__":
    unittest.main()
