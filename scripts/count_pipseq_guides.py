#!/usr/bin/env python3
"""Count PIP-seq guide reads per cell and guide from paired guide-library FASTQs.

R1 is the barcode read, decoded exactly as the PIP RNA mode decodes it. R2 is the guide read: each panel row gives a
target ("hook") sequence, or 5p for the read start, and the displacement from the target's start to the spacer.
"""
import argparse
import csv
import gzip
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LISTS = ROOT / "share/star-suite/barcode_lists/pipseq_readderived"
BINARY = ROOT / "core/features/pipseq_guides/pipseq_guide_counts"
BASES = set("ACGT")


def opener(path):
    return gzip.open(path, "rt", newline="") if path.suffix == ".gz" else path.open(newline="")


def read_panel(path):
    """Rows of a guide reference CSV in the published direct-capture format, validated."""
    with opener(path) as handle:
        rows = csv.DictReader(handle)
        fields = set(rows.fieldnames or [])
        required = {"id", "read", "position", "sequence"}
        if not required <= fields:
            raise ValueError(f"{path} requires columns {', '.join(sorted(required))} (target, name optional)")
        guides, ids, groups = [], set(), {}
        for row in rows:
            gid = (row["id"] or "").strip()
            if not gid or any(c.isspace() for c in gid) or gid in ids:
                raise ValueError(f"missing, duplicate or whitespace-containing id on row {rows.line_num}")
            if (row["read"] or "").strip().upper() != "R2":
                raise ValueError(f"{gid}: guides must be on R2; R1 is the barcode read")
            target = (row.get("target") or "").strip().upper() or "5P"
            target = "5p" if target == "5P" else target
            if target != "5p" and (not target or set(target) - BASES):
                raise ValueError(f"{gid}: target must be 5p or A/C/G/T")
            try:
                position = int((row["position"] or "").strip())
            except ValueError:
                raise ValueError(f"{gid}: position must be an integer") from None
            if target == "5p" and position < 0:
                raise ValueError(f"{gid}: a 5p target needs a position of 0 or more")
            spacer = (row["sequence"] or "").strip().upper()
            if not spacer or set(spacer) - BASES:
                raise ValueError(f"{gid}: sequence must be A/C/G/T")
            group = groups.setdefault((target, position), {"length": len(spacer), "spacers": set()})
            if len(spacer) != group["length"]:
                raise ValueError(f"{gid}: guides sharing a target and position must have equal lengths")
            if spacer in group["spacers"]:
                raise ValueError(f"{gid}: duplicate sequence for the same target and position")
            group["spacers"].add(spacer)
            ids.add(gid)
            guides.append((gid, target, position, spacer))
    if not guides:
        raise ValueError("empty guide panel")
    return guides


def read_cells(path):
    """Barcodes of the RNA run's called cells (barcodes.tsv, first column), in file order without repeats."""
    cells = []
    with opener(path) as handle:
        for line in handle:
            fields = line.split()
            if not fields:
                continue
            cell = fields[0]
            if len(cell) != 28 or set(cell) - BASES:
                raise ValueError(f"expected a 28-base PIP cell barcode, got {cell!r}")
            cells.append(cell)
    if not cells:
        raise ValueError(f"no cells in {path}")
    return list(dict.fromkeys(cells))


def write_mex(table, guides, cells, column, directory):
    """Write one count column as features.txt, barcodes.txt and matrix.mtx (guides by barcodes)."""
    with table.open(newline="") as handle:
        pairs = [(row["barcode"], row["guide"], int(row[column])) for row in csv.DictReader(handle, delimiter="\t")]
    barcodes = cells if cells is not None else sorted({barcode for barcode, _, _ in pairs})
    col = {barcode: j for j, barcode in enumerate(barcodes, 1)}
    row = {guide: i for i, guide in enumerate(guides, 1)}
    entries = sorted((col[barcode], row[guide], n) for barcode, guide, n in pairs if n)
    (directory / "features.txt").write_text("".join(guide + "\n" for guide in guides))
    (directory / "barcodes.txt").write_text("".join(barcode + "\n" for barcode in barcodes))
    with (directory / "matrix.mtx").open("w") as out:
        out.write("%%MatrixMarket matrix coordinate integer general\n")
        out.write(f"{len(guides)} {len(barcodes)} {len(entries)}\n")
        out.writelines(f"{i} {j} {n}\n" for j, i, n in entries)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--r1", type=Path, nargs="+", help="barcode reads, in lane order")
    parser.add_argument("--r2", type=Path, nargs="+", required=True, help="guide reads, matched to --r1")
    parser.add_argument("--panel", type=Path, required=True,
                        help="guide CSV or CSV.gz with columns id, read (R2), target (sequence or 5p; empty means "
                             "5p), position (displacement from the target's start to the spacer) and sequence")
    parser.add_argument("--tiers", type=Path, nargs=4, metavar=("TIER1", "TIER2", "TIER3", "TIER4"),
                        default=[LISTS / f"readderived_tier{i}.tsv" for i in range(1, 5)],
                        help="the four tier lists of the RNA run (default: the bundled read-derived lists)")
    parser.add_argument("--multi-match", choices=("reject", "first-listed"), default="reject",
                        help="as --soloPipseqMultiMatch of the RNA run (default reject)")
    parser.add_argument("--barcode-offset", type=int, default=0, metavar="N",
                        help="skip N bases at the start of R1 before the 0-3 phase bases (default 0)")
    parser.add_argument("--cells", type=Path,
                        help="the RNA run's called cells, e.g. Solo.out/<feature>/filtered/barcodes.tsv; "
                             "reads of other barcodes are left out")
    parser.add_argument("--guide-reads-only", action="store_true",
                        help="read --r2 alone and write read totals per guide, to check a panel and read layout")
    parser.add_argument("--output", type=Path, required=True, help="count table (TSV)")
    parser.add_argument("--metrics", type=Path, help="read outcome counts (TSV; default <output stem>.metrics.tsv)")
    parser.add_argument("--mex-dir", type=Path,
                        help="also write a MEX matrix (features.txt, barcodes.txt, matrix.mtx) for "
                             "process_features call_features; barcodes are the --cells list in file order, or "
                             "else every barcode in the table")
    parser.add_argument("--mex-count", choices=("reads", "bins"), default="reads",
                        help="matrix values: reads, or occupied BI bins (default reads)")
    args = parser.parse_args()
    if args.guide_reads_only:
        if args.r1 or args.cells or args.mex_dir:
            parser.error("--guide-reads-only takes --r2 alone, without --r1, --cells or --mex-dir")
    elif not args.r1 or len(args.r1) != len(args.r2):
        parser.error("provide one --r1 for each --r2")
    if not 0 <= args.barcode_offset <= 1000:
        parser.error("--barcode-offset must be 0-1000")
    if not BINARY.is_file():
        parser.error("build the guide counter with make pipseq-guide-counts")
    metrics = args.metrics or args.output.with_name(args.output.stem + ".metrics.tsv")
    guides = read_panel(args.panel)
    cells = read_cells(args.cells) if args.cells else None
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        tmp = Path(tmp)
        config = tmp / "panel.txt"
        config.write_text(f"{len(guides)}\n" + "".join(f"{g} {t} {p} {s}\n" for g, t, p, s in guides))
        command = [str(BINARY), "--panel", str(config), "--metrics", str(tmp / "metrics.tsv")]
        if args.guide_reads_only:
            command += ["--guide-reads-only", "--reads", *map(str, args.r2)]
        else:
            command += ["--tiers", *map(str, args.tiers), "--multi-match", args.multi_match,
                        "--barcode-offset", str(args.barcode_offset)]
            if cells is not None:
                (tmp / "cells.txt").write_text("".join(c + "\n" for c in cells))
                command += ["--cells", str(tmp / "cells.txt")]
            command.append("--reads")
            for pair in zip(args.r1, args.r2):
                command += [str(pair[0]), str(pair[1])]
        table = tmp / "counts.tsv"
        with table.open("w") as output:
            subprocess.run(command, stdout=output, check=True)
        if args.mex_dir:
            args.mex_dir.mkdir(parents=True, exist_ok=True)
            column = "reads" if args.mex_count == "reads" else "bi_bins"
            with tempfile.TemporaryDirectory(dir=args.mex_dir) as stage:
                write_mex(table, [g[0] for g in guides], cells, column, Path(stage))
                for name in ("features.txt", "barcodes.txt", "matrix.mtx"):
                    os.replace(Path(stage) / name, args.mex_dir / name)
        os.replace(tmp / "metrics.tsv", metrics)
        os.replace(table, args.output)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        sys.exit(str(exc))
