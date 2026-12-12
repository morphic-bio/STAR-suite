"""Exercise production CLIs on synthetic aliases, incomplete inputs and conflicting counts."""
import argparse
import csv
import gzip
import os
import resource
import signal
from pathlib import Path
import subprocess
import tempfile
import zlib

from test_output_integrity import CALLER, FLEX, ROOT, FLEX_BODY, populate, snapshot

ENCODER = ROOT / "core/legacy/source/cbq_ordered_encoder"


def run(*args, error=None, file_limit=None):
    def limit():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (file_limit, file_limit))
    p = subprocess.run(args, capture_output=True, text=True, preexec_fn=limit if file_limit else None,
                       env=dict(os.environ, OMP_NUM_THREADS="1"), timeout=30)
    if error is None:
        assert p.returncode == 0, p
    else:
        assert p.returncode > 0 and error in p.stderr, p
    return p


def saved_files(directory):
    return {p.relative_to(directory): (p.stat().st_ino, p.read_bytes())
            for p in directory.rglob("*") if p.is_file() and not p.is_symlink()}


def check_rollback(root):
    program = root / "test_output_batch"
    run("cc", "-std=gnu11", "-Wall", "-Wextra", "-I", ENCODER.parent,
        ROOT / "tests/test_output_batch.c", "-Wl,--wrap=rename", "-o", program)
    work = root / "rollback"
    work.mkdir()
    subprocess.run([program], cwd=work, check=True, timeout=10)


def check_cbq(root):
    r1, r2 = root / "one.fq", root / "two.fq.gz"
    first = b"@pair/2\nCTTC\n+\nIIII\n"
    second = b"@pair2/2\nATTC\n+\nIIII\n"
    r1.write_bytes((first + second).replace(b"/2", b"/1"))
    compressor = zlib.compressobj(wbits=31)
    prefix = compressor.compress(first) + compressor.flush(zlib.Z_SYNC_FLUSH)
    stream = prefix + compressor.compress(second) + compressor.flush()
    r2.write_bytes(stream)
    cmd = [ENCODER, "--readFilesIn", r1, r2, "--outFile"]
    out = root / "reads.cbq"
    run(*cmd, out)
    previous = out.read_bytes()
    out.chmod(0o600)
    for target in (r1, r2):
        alias = root / (target.name + ".link")
        link = root / (target.name + ".hard")
        alias.symlink_to(target)
        os.link(target, link)
        expected = target.read_bytes()
        for dest in (target, alias, link):
            run(*cmd, dest, error="overlaps input")
            assert target.read_bytes() == expected and alias.is_symlink() and link.samefile(target)

    for damaged in (prefix, stream[:-8]):
        r2.write_bytes(damaged)
        run(ENCODER, "--readFilesIn", r2, "--outFile", out, error="gzip FASTQ")
        assert out.read_bytes() == previous
    r2.write_bytes(gzip.compress(first + second.rstrip()))
    run(*cmd, out)
    assert out.read_bytes() == previous and (out.stat().st_mode & 0o777) == 0o600
    assert not list(root.glob(".star-output-*"))


def check_flex(root):
    src = root / "in"
    populate(src, FLEX_BODY)
    before = snapshot(src)
    def flex(out, *options, error=None, source=src):
        return run(FLEX, "--mex-dir", source, "--output-prefix", out,
                   "--total-expected", "1", *options, error=error)

    for mode in ("same", "symlink", "hard", "dir", "blocked", "diagnostic"):
        out = root / mode
        dest = out / "BC001/Gene/filtered"
        dest.parent.mkdir(parents=True)
        if mode == "dir":
            dest.symlink_to(src, target_is_directory=True)
        else:
            dest.mkdir()
        if mode == "same":
            populate(dest, FLEX_BODY)
        elif mode == "hard":
            os.link(src / "matrix.mtx", dest / "barcodes.tsv")
        elif mode == "symlink":
            (dest / "features.tsv").symlink_to(src / "features.tsv")
        elif mode == "blocked":
            (out / "flexfilter_summary.tsv").mkdir()
        elif mode == "diagnostic":
            (dest / "EmptyDrops").mkdir()
            (dest / "EmptyDrops/emptydrops_results.tsv").symlink_to(src / "matrix.mtx")
        flex(out, error="Flex output", source=dest if mode == "same" else src)
        assert snapshot(src) == before
        if mode == "same":
            assert (dest / "matrix.mtx").read_bytes() == before["matrix.mtx"][1]
        elif mode != "dir":
            assert not (dest / "matrix.mtx").exists()

    for option in ("--sample-whitelist", "--allowed-tags"):
        missing = root / (option + "-missing")
        flex(missing, option, root / "missing.tsv", error="Could not open sample file")
        assert not missing.exists()
        bad = root / (option + "-invalid.tsv")
        bad.write_text("bad\n")
        flex(missing, option, bad, error="Invalid sample file")
        assert not missing.exists()

        for blank in ("", " \t# no samples\r\n\n"):
            bad.write_text(blank)
            flex(missing, option, bad, error="No samples to process")
            assert not missing.exists()

    two = root / "two-samples"
    populate(two, "2 2 3\n1 1 1500\n2 2 1350\n2 1 30\n",
             cells="ACGTACTCTGGATGCAAGCTAGCT\nGTTGCATGAGCAGTACCCTTGGAA\n")
    automatic = root / "automatic"
    flex(automatic, source=two)
    with (automatic / "flexfilter_summary.tsv").open() as fp:
        rows = list(csv.DictReader(fp, delimiter="\t"))
    assert sorted(int(r["Total_UMIs"]) for r in rows) == [1350, 1530, 2880], rows
    tags = root / "samples.tsv"
    tags.write_text("AGCTAGCT\n")
    allowed = root / "allowed"
    flex(allowed, "--allowed-tags", tags, source=two)
    assert (allowed / "flexfilter_summary.tsv").read_text().splitlines()[-1].endswith("\t1530")
    flex(root / "conflicting", "--allowed-tags", tags, "--sample-whitelist", tags,
         source=two, error="Provide one")

    tags.write_text("One\tAGCTAGCT\n")
    selected = root / "selected"
    flex(selected, "--sample-whitelist", tags, source=two)
    assert (selected / "One/Gene/filtered/matrix.mtx").exists()
    assert (selected / "flexfilter_summary.tsv").read_text().splitlines()[-1].endswith("\t1530")
    tags.write_text("One\tAGCTAGCT\nAbsent\tGGGGCCCC\nOther\tGATCTAGC\n")
    absent = root / "absent"
    flex(absent, "--sample-whitelist", tags, source=two)
    with (absent / "flexfilter_summary.tsv").open() as fp:
        results = {row["Sample"]: row for row in csv.DictReader(fp, delimiter="\t")}
    assert set(results) == {"One", "Absent", "Other", "TOTAL"}
    assert results["One"]["Total_UMIs"] == results["TOTAL"]["Total_UMIs"] == "1530"
    for name in ("Absent", "Other"):
        assert results[name]["Final"] == results[name]["Total_UMIs"] == "0"
        assert not (absent / name / "Gene/filtered/matrix.mtx").exists()

    tags.write_text("One\tAGCTAGCT\nOne\tCCTTGGAA\n")
    flex(root / "duplicate", "--sample-whitelist", tags, source=two, error="Duplicate sample output")
    assert not (root / "duplicate").exists()
    tags.write_text("One\tAGCTAGCT\nTwo\tCCTTGGAA\n")
    collision = root / "shared-diagnostics"
    shared = collision / "One/Gene/filtered/EmptyDrops"
    shared.mkdir(parents=True)
    other = collision / "Two/Gene/filtered"
    other.mkdir(parents=True)
    (other / "EmptyDrops").symlink_to(shared, target_is_directory=True)
    flex(collision, "--sample-whitelist", tags, source=two, error="Flex output")
    assert not (shared.parent / "matrix.mtx").exists()

    alias = root / "alias"
    (alias / "Two/Gene/filtered").mkdir(parents=True)
    os.link(two / "features.tsv", alias / "Two/Gene/filtered/barcodes.tsv")
    flex(alias, "--sample-whitelist", tags, error="Flex output", source=two)
    assert not (alias / "One/Gene/filtered/matrix.mtx").exists()

    # The per-sample matrices fit, but the two-sample summary does not.
    # A write error here must leave the previous samples and summary together.
    previous = root / "previous"
    for name in ("One", "Two"):
        dest = previous / name / "Gene/filtered"
        dest.mkdir(parents=True)
        (dest / "matrix.mtx").write_text("previous " + name)
    (previous / "flexfilter_summary.tsv").write_text("previous summary")
    before_retry = saved_files(previous)
    run(FLEX, "--mex-dir", two, "--output-prefix", previous, "--total-expected", "2",
        "--sample-whitelist", tags, file_limit=160, error="Failed to write")
    assert saved_files(previous) == before_retry
    assert not list(previous.rglob(".star-output-*"))
    assert snapshot(src) == before

    low = root / "low"
    populate(low, "2 2 2\n1 1 3\n2 2 1\n")
    fresh = root / "fresh"
    flex(fresh, source=low)
    assert (fresh / "flexfilter_summary.tsv").read_text().splitlines()[-1].endswith("\t0\t0")
    stale = root / "stale"
    prior = stale / "BC001/Gene/filtered"
    prior.mkdir(parents=True)
    populate(prior, "2 2 1\n1 1 4567\n")
    old = snapshot(prior)
    flex(stale, source=low, error="Stale MEX")
    assert snapshot(prior) == old and not (stale / "flexfilter_summary.tsv").exists()


def check_calls(root):
    def call(case, entries, mode, features=None, error=None):
        path = root / case
        path.mkdir()
        (path / "features.txt").write_text("alpha\nbeta\n")
        if features is not None:
            (path / "features.tsv.gz").write_bytes(gzip.compress(features.encode()))
        (path / "barcodes.txt").write_text("".join(f"cell{x}\n" for x in range(1, 101)))
        entries = list(entries) + [f"1 {x} {100 if x <= 11 else 1}" for x in range(2, 101)]
        (path / "matrix.mtx").write_text("%%MatrixMarket matrix coordinate integer general\n"
                                         f"2 100 {len(entries)}\n" + "\n".join(entries) + "\n")
        out = path / "calls"
        out.mkdir()
        args = ["--gmm"] if mode == "gmm" else ["-m", "1", "-f", "0", "-g", "1"]
        run(CALLER, *args, path, out, error=error)
        if error:
            assert not list(out.glob("*.csv"))
            return
        filename = "protospacer_calls_per_cell.csv" if mode == "gmm" else "feature_calls.csv"
        with (out / filename).open() as fp:
            return next(row for row in csv.reader(fp) if row[0] == "cell1")

    guide = "g1\talpha\tCRISPR Guide Capture\n"
    gene = "g2\tbeta\tGene Expression\n"
    sample = ["1 1 95", "2 1 105"]
    assert call("ordered.gz.inputs", sample, "gmm", guide + gene)[2:] == ["alpha", "95"]
    for i, table in enumerate((gene + guide, guide, guide + gene + guide)):
        call("metadata" + str(i), sample, "gmm", table, "inconsistent feature rows")
    for mode in ("gmm", "dominant"):
        for i, amounts in enumerate(((100, 1), (1, 100), (1, 1), (1500000000, 1500000000))):
            entries = [f"1 1 {amounts[0]}", "2 2 10", "2 1 10", f"1 1 {amounts[1]}"]
            call(mode + "-duplicate" + str(i), entries, mode,
                 error="duplicate feature total at row 1, column 1 (alpha, cell1)")
        expected = ["alpha|beta", "111"] if mode == "gmm" else ["alpha", "2", "101"]
        for i, valid in enumerate((["1 1 101", "2 1 10"], ["2 1 10", "1 1 101"])):
            result = call(mode + "-valid" + str(i), valid, mode)
            assert result[-len(expected):] == expected, result
        for i, bad in enumerate((["1 1 2147483648"], ["1 1 1500000000", "2 1 1500000000"],
                                 ["1 1 2147483647", "2 1 1"])):
            call(mode + str(i), bad, mode, error="out of range")
    call("row-overflow", ["1 1 2147483647"], "gmm", error="out of range")


def check_writes(root):
    src = root / "input"
    populate(src, "2 2 3\n1 1 15\n2 2 5\n1 2 10\n", cells="cell1\ncell2\n")
    raw = root / "raw.gz.inputs"
    populate(raw, "2 3 4\n1 1 15\n2 2 5\n1 2 10\n2 3 7\n", cells="cell1\ncell2\ncell3\n")
    for folder in (src, raw):
        (folder / "features.tsv").write_text(
            "a\talpha\tCRISPR Guide Capture\nb\tbeta\tCRISPR Guide Capture\n")
    raw_axis = raw / "features.tsv"
    (raw / "features.tsv.gz").write_bytes(gzip.compress(raw_axis.read_bytes()))
    raw_axis.unlink()
    for i, (options, names) in enumerate((
        ([], ["feature_calls.csv", "feature_calls_summary.txt", "feature_call_details.csv"]),
        (["--gmm"], ["protospacer_calls_per_cell.csv", "protospacer_calls_summary.csv",
                     "protospacer_umi_thresholds.csv", "protospacer_umi_thresholds.json"]),
        (["--nb-em"], ["protospacer_calls_per_cell.csv", "protospacer_calls_summary.csv",
                       "nbem_feature_params.csv", "nbem_cell_posteriors.mtx", "nbem_summary.json"]),
        (["--guide-caller", "ambient-fdr", "--raw-mex-dir", raw],
         ["guide_fdr_summary.json", "guide_fdr_qc.json", "guide_fdr_calls_per_cell.csv",
          "guide_ambient_rates.tsv", "guide_qvalues.mtx", "guide_qvalues_barcodes.tsv",
          "guide_qvalues_features.tsv", "guide_fdr_threshold_sweep.tsv"]),
    )):
        control = root / f"control-{i}"
        run(CALLER, *options, src, control)
        previous = root / f"previous-{i}"
        previous.mkdir()
        old = previous / names[0]
        old.write_bytes(b"prior call")
        old.chmod(0o600)
        before = saved_files(previous)
        run(CALLER, *options, src, previous, file_limit=8, error="Error writing counts")
        assert saved_files(previous) == before
        assert not list(previous.rglob(".star-output-*"))
        run(CALLER, *options, src, previous)
        assert old.read_bytes() == (control / names[0]).read_bytes()
        assert old.stat().st_mode & 0o777 == 0o600
        for name in names:
            assert (control / name).stat().st_size > 0
            dest = root / f"full-{i}-{name}"
            dest.mkdir()
            (dest / name).symlink_to("/dev/full")
            (dest / next(n for n in names if n != name)).write_text("old results")
            before = saved_files(dest)
            run(CALLER, *options, src, dest, error="Error writing counts")
            assert saved_files(dest) == before and (dest / name).is_symlink()
            assert not list(dest.rglob(".star-output-*"))
        if options == ["--gmm"]:
            blocked = root / "blocked"
            (blocked / names[0]).mkdir(parents=True)
            run(CALLER, *options, src, blocked, error="Failed to write guide output")
    # A skip summary is also a required output.
    out = root / "skipped"
    out.mkdir()
    (out / "guide_fdr_summary.json").symlink_to("/dev/full")
    run(CALLER, "--guide-caller", "ambient-fdr", "--raw-mex-dir", src, src, out,
        error="Error writing counts")


def check_both(root, wrapper):
    cells, raw, dest = root / "cells", root / "all", root / "combined"
    populate(cells, "2 2 3\n1 1 22\n2 2 15\n1 2 6\n", cells="a\nb\n")
    populate(raw, "2 3 4\n1 1 22\n2 2 15\n1 2 6\n2 3 8\n", cells="a\nb\nc\n")
    for path in (cells, raw):
        (path / "features.tsv").write_text("a\tA\tCRISPR Guide Capture\nb\tB\tCRISPR Guide Capture\n")
    args = ([ENCODER.with_name("star_feature_call"), "--call-only", "--mex-dir", cells,
             "--output-dir", dest] if wrapper else [CALLER])
    args += ["--guide-caller", "both", "--raw-mex-dir", raw]
    if not wrapper:
        args += [cells, dest]
    ambient = dest / "ambient_fdr"
    ambient.mkdir(parents=True)
    calls = dest / "protospacer_calls_per_cell.csv"
    calls.write_text("previous GMM")
    summary = ambient / "guide_fdr_summary.json"
    summary.write_text("previous ambient")
    original = saved_files(dest)
    matrix = raw / "matrix.mtx"
    intact = matrix.read_bytes()
    matrix.write_bytes(intact.rsplit(b"2 3 8", 1)[0])
    run(*args, error="Invalid MEX")
    assert saved_files(dest) == original and not list(dest.rglob(".star-output-*"))
    matrix.write_bytes(intact)
    blocked = ambient / "guide_fdr_qc.json"
    blocked.mkdir()
    run(*args, error="Error writing counts")
    assert saved_files(dest) == original and not list(dest.rglob(".star-output-*"))
    blocked.rmdir()
    run(*args)
    assert "previous" not in calls.read_text() and "previous" not in summary.read_text()
    assert blocked.stat().st_size and not list(dest.rglob(".star-output-*"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("group", choices=("core", "caller", "wrapper"))
    group = parser.parse_args().group
    with tempfile.TemporaryDirectory(prefix="star-hardening-") as scratch:
        directory = Path(scratch)
        if group == "core":
            check_rollback(directory)
            check_cbq(directory)
            check_flex(directory)
        elif group == "wrapper":
            check_both(directory, True)
        else:
            check_calls(directory)
            check_writes(directory)
            check_both(directory, False)
    print("PASS: input preservation and count consistency", group)
