"""Exercise the real range pipeline on run_transcriptvb_scatter_gather_smoke.sh data."""

import hashlib
from pathlib import Path
import shutil
import struct
import subprocess
import sys


def main(binary, root):
    index = root / "g"
    fasta = root / "txome.fa"
    sidecars = [root / f"s{i}/evidence.stvb" for i in range(2)]
    work = root / "range_checks"
    work.mkdir()
    ranges, results = work / "ranges", work / "results"
    ranges.mkdir()
    results.mkdir()

    def run(*args, error=None):
        proc = subprocess.run([str(binary), *map(str, args)], stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE, universal_newlines=True)
        if error is None:
            if proc.returncode:
                raise AssertionError(f"{proc.args} failed: {proc.stdout} {proc.stderr}")
        elif proc.returncode != 1 or error not in proc.stderr:
            raise AssertionError(f"expected {error!r} from {proc.args}, got "
                                 f"{proc.returncode}: {proc.stdout} {proc.stderr}")
        return proc.stdout

    # Use the same GC correction in setup and the standalone reference.
    common = ["--genome-dir", index, "--transcriptome", fasta, "--threads", 1]
    run(*common, "--out-prefix", work / "reference_", *sidecars)
    n_tx = int((index / "transcriptInfo.tab").read_text().split()[0])
    n_ranges = n_tx + 2  # Include at least two legitimate empty ranges.
    run(*common, "--out-prefix", work / "setup_", "--emit-ranges", n_ranges,
        "--range-dir", ranges, *sidecars)
    workers = sorted(ranges.glob("*.tvbr"))
    assert len(workers) == n_ranges
    outputs = []
    for i, worker in enumerate(workers):
        # Assembly must use each result's embedded identity, independent of filename.
        output = results / f"answer_{n_ranges - i:03d}.bin"
        info = run("--range-file", worker, "--range-out", output)
        if i == 0:
            assert ": 0 tx," not in info
        if i >= n_tx:
            assert ": 0 tx," in info
        outputs.append(output)

    def assemble(label, error=None, genome=index, folder=results, setup=ranges):
        run("--assemble", "--genome-dir", genome, "--range-dir", setup,
            "--shard-out", folder, "--out-prefix", work / (label + "_"), error=error)
        for suffix in ("quant.sf", "quant.genes.sf"):
            path = work / (label + "_" + suffix)
            if error is None:
                assert path.read_bytes() == (work / ("reference_" + suffix)).read_bytes(), path
            else:
                assert not path.exists(), path

    assemble("complete")
    for i in (0, -1):
        missing = outputs[i].with_suffix(".saved")
        outputs[i].rename(missing)
        assemble("missing_" + str(i), "worker .bin files")
        missing.rename(outputs[i])
    empty = work / "empty"
    assemble("absent_directory", "cannot open worker output directory", folder=empty)
    empty.mkdir()
    assemble("no_results", "worker .bin files", folder=empty)
    extra = results / "extra.bin"
    shutil.copyfile(outputs[0], extra)
    assemble("extra", "worker .bin files")
    extra.unlink()

    def changed(path, data, label, error):
        original = path.read_bytes()
        path.write_bytes(data)
        assemble(label, error)
        path.write_bytes(original)

    changed(outputs[-1], outputs[-2].read_bytes(), "duplicate_empty", "duplicate range")
    result = outputs[0].read_bytes()
    changed(outputs[0], result[:-1], "short_result", "truncated")
    changed(outputs[0], result + b"x", "long_result", "trailing")
    changed(outputs[0], result[:-1] + bytes([result[-1] ^ 1]), "checksum", "checksum mismatch")

    # Simulate a worker reporting the wrong membership with a valid checksum.
    payload = bytearray(result[:-32])
    first_id = struct.calcsize("=II16sIIQ")  # v2 header, range count, ordinal, local count
    struct.pack_into("=I", payload, first_id, n_tx)
    changed(outputs[0], payload + hashlib.sha256(payload).digest(), "wrong_ids", "transcript IDs")
    manifest = ranges / "manifest.tvbm"
    data = manifest.read_bytes()
    changed(manifest, data[:110], "short_lengths", "truncated")
    changed(manifest, data[:-1], "short_manifest", "truncated")
    changed(manifest, struct.pack("=II", 0x4D425654, 1), "old_manifest", "rerun --emit-ranges")

    short = work / "short.tvbr"
    short.write_bytes(workers[0].read_bytes()[:-1])
    run("--range-file", short, "--range-out", work / "bad.bin", error="truncated")
    assert not (work / "bad.bin").exists()
    if Path("/dev/full").exists():
        run("--range-file", workers[0], "--range-out", "/dev/full", error="failed")

    # FASTA order can change, while numeric index order determines transcript identity.
    permuted = work / "permuted.fa"
    seqs = fasta.read_text().split(">")[1:]
    permuted.write_text("".join(">" + seq for seq in reversed(seqs)))
    other = work / "other_setup"
    other.mkdir()
    run("--genome-dir", index, "--transcriptome", permuted, "--threads", 1,
        "--out-prefix", work / "other_", "--emit-ranges", n_ranges, "--range-dir", other,
        *sidecars)
    assemble("stale", "different setup", setup=other)
    wrong = work / "wrong_index"
    wrong.mkdir()
    for table in ("geneInfo.tab", "exonInfo.tab", "transcriptInfo.tab"):
        shutil.copyfile(index / table, wrong / table)
    table = wrong / "transcriptInfo.tab"
    lines = table.read_text().splitlines()
    lines[1], lines[2] = lines[2], lines[1]
    table.write_text("\n".join(lines) + "\n")
    assemble("wrong_index", "transcript dictionary", genome=wrong)
    run("--genome-dir", wrong, "--transcriptome", fasta, "--out-prefix", work / "wrong_",
        *sidecars, error="sidecar transcript dictionary")
    assert not (work / "wrong_quant.sf").exists()
    print(f"PASS: {n_ranges} ranges, byte-identical transcript and gene output, "
          "invalid workers, manifests, and indices rejected")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
