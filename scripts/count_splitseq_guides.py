#!/usr/bin/env python3
"""Apply the Parse guide policy to paired split-pool guide FASTQs from one sublibrary."""
import argparse
import csv
import gzip
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LISTS = ROOT / "share/star-suite/barcode_lists/splitseq_v3"
BINARY = ROOT / "core/features/splitseq_guides/splitseq_guide_counts"


def write_panel(panel, overlaps, out):
    opener = gzip.open if panel.suffix == ".gz" else open
    names = {}
    guides = []
    spacers = set()
    anchor = None
    with opener(panel, "rt", newline="") as handle:
        rows = csv.DictReader(handle)
        required = {"#Guide_Name", "Prefix", "Guide_Sequence", "Suffix"}
        if not required.issubset(rows.fieldnames or []):
            raise ValueError(f"{panel} requires columns {', '.join(sorted(required))}")
        for row in rows:
            name = row["#Guide_Name"]
            if not name or name in names or any(c.isspace() for c in name):
                raise ValueError(f"missing, duplicate, or whitespace-containing guide name on row {rows.line_num}")
            spacer = (row["Guide_Sequence"] or "").upper()
            upstream = (row["Prefix"] or "").upper()[-12:]
            downstream = (row["Suffix"] or "").upper()[:16]
            if (len(spacer), len(upstream), len(downstream)) != (20, 12, 16) or set(spacer + upstream + downstream) - set("ACGT"):
                raise ValueError(f"invalid spacer or flanks for {name}")
            if spacer in spacers:
                raise ValueError(f"duplicate spacer for {name}")
            if anchor is not None and upstream != anchor:
                raise ValueError("this library layout requires a shared terminal 12-base upstream anchor")
            anchor = upstream
            names[name] = len(guides)
            guides.append((name, spacer, downstream))
            spacers.add(spacer)
    if not guides:
        raise ValueError("empty guide panel")
    print(anchor, len(guides), file=out)
    for guide in guides:
        print(*guide, file=out)
    if overlaps:
        with overlaps.open(newline="") as handle:
            rows = csv.DictReader(handle, delimiter="\t")
            if rows.fieldnames != ["guide", "partner", "shift"]:
                raise ValueError("overlap TSV header must be guide, partner, shift")
            for row in rows:
                first, second = row["guide"], row["partner"]
                if first not in names or second not in names or first == second:
                    raise ValueError(f"invalid overlap pair on row {rows.line_num}")
                shift = int(row["shift"])
                if not 1 <= shift < 20:
                    raise ValueError("an overlapping spacer must start 1–19 bases after the first")
                print(names[first], names[second], shift, file=out)
    return [guide[0] for guide in guides]


def write_mex(table, guides, cells, directory):
    """Write qualifying UMI counts as features.txt, barcodes.txt and matrix.mtx (guides by barcodes)."""
    with table.open(newline="") as handle:
        pairs = [(row["barcode"], row["guide"], int(row["qualifying_umis"]))
                 for row in csv.DictReader(handle, delimiter="\t")]
    barcodes = cells if cells is not None else sorted({barcode for barcode, _, _ in pairs})
    column = {barcode: j for j, barcode in enumerate(barcodes, 1)}
    row = {guide: i for i, guide in enumerate(guides, 1)}
    entries = sorted((column[barcode], row[guide], n) for barcode, guide, n in pairs if n)
    (directory / "features.txt").write_text("".join(guide + "\n" for guide in guides))
    (directory / "barcodes.txt").write_text("".join(barcode + "\n" for barcode in barcodes))
    with (directory / "matrix.mtx").open("w") as out:
        out.write("%%MatrixMarket matrix coordinate integer general\n")
        out.write(f"{len(guides)} {len(barcodes)} {len(entries)}\n")
        out.writelines(f"{i} {j} {n}\n" for j, i, n in entries)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--r1", type=Path, nargs="+", required=True, help="guide reads, in lane order")
    parser.add_argument("--r2", type=Path, nargs="+", required=True, help="matched barcode/UMI reads")
    parser.add_argument("--panel", type=Path, required=True, help="guide CSV or CSV.gz with #Guide_Name,Prefix,Guide_Sequence,Suffix")
    parser.add_argument("--whitelist-dir", type=Path, required=True, help=f"directory of round1.tsv through round3.tsv, e.g. {LISTS}/48_wells")
    parser.add_argument("--barcode-offsets", type=int, nargs=3, default=(50, 30, 10),
                        metavar=("ROUND1", "ROUND2", "ROUND3"),
                        help="zero-based R2 starts of the three 8-base barcodes, in cell-ID order (default 50 30 10)")
    parser.add_argument("--cells", type=Path, help="one canonical 24-base expression barcode per line for this sublibrary")
    parser.add_argument("--overlaps", type=Path, help="verified panel overlaps, TSV with columns guide, partner, shift")
    parser.add_argument("--expected-offset", type=int, default=35, help="zero-based spacer start for fixed matching or anchored rescue (default 35)")
    parser.add_argument("--guide-position-policy", choices=("anchored", "fixed"), default="anchored",
                        help="fixed matches a 20-base spacer near --expected-offset, allowing one substitution")
    parser.add_argument("--guide-offset-tolerance", type=int, default=0, metavar="N",
                        help="for fixed matching, search N bases either side of --expected-offset (default 0); "
                             "prefer fewer substitutions, then the nearer start; skip tied guides")
    parser.add_argument("--umi-family-policy", choices=("raw", "merge-2-plus-1", "directional"), default="raw",
                        help="merge UMIs at Hamming distance one within the same cell and guide before applying "
                             "the thresholds: merge-2-plus-1 pairs a two-read UMI with one unused singleton; "
                             "directional merges a UMI into a neighbor with at least 2n-1 reads, n its own reads "
                             "(default raw)")
    parser.add_argument("--min-family-reads", "--crsp_read_thresh", type=int, default=40,
                        help="minimum reads per UMI family, after any merging (STAR default 40)")
    parser.add_argument("--min-guide-umis", "--crsp_tscp_thresh", type=int, default=4,
                        help="minimum qualifying UMI families per cell and guide (STAR default 4)")
    parser.add_argument("--calling-policy", choices=("supported", "absolute"), default="supported",
                        help="absolute uses only the two count thresholds; supported also requires "
                             "relative family size and exact barcode evidence (default supported)")
    parser.add_argument("--min-family-percent", type=int,
                        help="minimum percent of the largest family for this cell and guide (supported default 3)")
    parser.add_argument("--min-exact-barcode-reads", type=int,
                        help="minimum reads with three exact barcode rounds per cell and guide (supported default 3)")
    parser.add_argument("--min-exact-barcode-percent", type=int,
                        help="minimum percent of assigned reads with three exact rounds (supported default 10)")
    parser.add_argument("--output", type=Path, required=True, help="sparse cell–guide count table (TSV)")
    parser.add_argument("--mex-dir", type=Path,
                        help="also write the qualifying UMI counts as a MEX matrix (features.txt, barcodes.txt, "
                             "matrix.mtx) for process_features call_features; barcodes are the --cells list in "
                             "file order, or else every barcode in the table")
    args = parser.parse_args()
    if len(args.r1) != len(args.r2):
        parser.error("provide one R2 for each R1")
    if args.guide_position_policy == "anchored" and not 20 <= args.expected_offset <= 110:
        parser.error("expected offset must be 20–110 for anchored matching")
    if not 0 <= args.expected_offset <= 2**32-1:
        parser.error("expected offset must be a nonnegative 32-bit integer")
    if not 0 <= args.guide_offset_tolerance <= 2**32-1:
        parser.error("guide offset tolerance must be a nonnegative 32-bit integer")
    if args.guide_offset_tolerance and args.guide_position_policy != "fixed":
        parser.error("--guide-offset-tolerance requires --guide-position-policy fixed")
    if not all(1 <= n <= 2**32-1 for n in (args.min_family_reads, args.min_guide_umis)):
        parser.error("the family read and guide UMI minimums must be positive 32-bit integers")
    support = [args.min_family_percent, args.min_exact_barcode_reads, args.min_exact_barcode_percent]
    if args.calling_policy == "absolute":
        if any(n not in (None, 0) for n in support):
            parser.error("absolute calling uses only the family read and guide UMI minimums")
        support = [0, 0, 0]
    else:
        support = [default if n is None else n for n, default in zip(support, (3, 3, 10))]
    if not (0 <= support[0] <= 100 and 0 <= support[2] <= 100 and 0 <= support[1] <= 2**32-1):
        parser.error("percentages must be 0–100 and the exact read minimum a nonnegative 32-bit integer")
    if not BINARY.is_file():
        parser.error("build the guide counter with make splitseq-guide-counts")
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        config = Path(tmp) / "panel.txt"
        with config.open("w") as handle:
            guides = write_panel(args.panel, args.overlaps, handle)
        command = [BINARY, config, args.cells or "-", str(args.expected_offset), str(args.min_family_reads)]
        command.extend(args.whitelist_dir / f"round{i}.tsv" for i in (1, 2, 3))
        command.extend(f"{offset}_8" for offset in args.barcode_offsets)
        command.extend(["--thresholds", str(args.min_guide_umis), *map(str, support)])
        if args.guide_position_policy != "anchored" or args.umi_family_policy != "raw":
            command.extend(["--policies", args.guide_position_policy, args.umi_family_policy])
        if args.guide_offset_tolerance:
            command.extend(["--offset-tolerance", str(args.guide_offset_tolerance)])
        for pair in zip(args.r1, args.r2):
            command.extend(pair)
        table = Path(tmp) / "counts.tsv"
        with table.open("w") as output:
            subprocess.run(command, stdout=output, check=True)
        if args.mex_dir:
            cells = list(dict.fromkeys(args.cells.read_text().split())) if args.cells else None
            args.mex_dir.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=args.mex_dir) as stage:
                write_mex(table, guides, cells, Path(stage))
                for name in ("features.txt", "barcodes.txt", "matrix.mtx"):
                    os.replace(Path(stage) / name, args.mex_dir / name)
        os.replace(table, args.output)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        sys.exit(str(exc))
