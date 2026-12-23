"""Compare two assignBarcodes builds on a synthetic large library, including trace order."""
import argparse
import gzip
import os
from pathlib import Path
import random
import subprocess
import tempfile


def library(root):
    rng = random.Random(255)
    # Unique tag numbers with a random 50-base sequence. Include both ends of the index.
    tags = ["".join(rng.choices("ACGT", k=50)) for _ in range(250000)]
    assert len(set(tags)) == len(tags)
    ref = root / "features.csv"
    ref.write_text("name,sequence\n" + "".join(f"g{i},{s}\n" for i, s in enumerate(tags)))
    cell = "ACGT" * 4
    (root / "wl").write_text(cell + "\n")
    lane = root / "lane"
    lane.mkdir()
    with gzip.open(lane / "lane_S1_L001_R1_001.fastq.gz", "wt") as cb, \
            gzip.open(lane / "lane_S1_L001_R2_001.fastq.gz", "wt") as seq:
        row = 0
        for umi, votes in [
            ("A"*12, [249999, 0, 249999, 7]),
            ("A"*11+"G", [0, 0]),
            ("C"*12, [7, 249999]),
            ("G"*12, [50000, 50000, 50000]),
            ("T"*12, [0, 0, 0, 2048, 7]),
            ("T"*11+"C", [7]),
            ("T"*10+"CC", [7, 0, 1]),
        ]:
            for i in votes:
                for out, bases in ((cb, cell + umi), (seq, tags[i])):
                    out.write(f"@r{row}\n{bases}\n+\n{'I'*len(bases)}\n")
                row += 1
    return lane


def run(exe, root, out, lane, mode, cutoff):
    out.mkdir()
    env = dict(os.environ, PF_TRACE_DEDUP="1", PF_TRACE_DEDUP_LOG=str(out / "trace.txt"))
    result = subprocess.run([exe, "-w", root / "wl", "-f", root / "features.csv",
                             "-d", out, "-m", "0", "-o", "0", "-s", str(cutoff),
                             "--feature_prehash_max_hamming", "0", "--limit_search", "0",
                             "--skip_empty_drops", "--skip_qc_outputs", "--umi_dedup", mode,
                             "-t", "1", "-c", "1", "-S", "1", lane],
                            env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    assert result.returncode == 0, result.stdout.decode(errors="replace")[-3000:]
    trace = (out / "trace.txt").read_text()
    assert "250000:" in trace and "1:" in trace and "winner=" in trace, trace
    return {name: (out / "lane" / name).read_bytes() for name in
            ("matrix.mtx", "barcodes.txt", "features.txt", "deduped_counts_histograms.txt")} | {"trace": trace}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("baseline")
    parser.add_argument("candidate")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        lane = library(root)
        for mode in ("connected", "legacy"):
            for cutoff in (0, 1, 500, 1000):
                a, b = [run(exe, root, root / f"{i}-{mode}-{cutoff}", lane, mode, cutoff)
                        for i, exe in enumerate((args.baseline, args.candidate))]
                assert a == b, [k for k in a if a[k] != b[k]]
                print(mode, cutoff, "PASS", flush=True)
