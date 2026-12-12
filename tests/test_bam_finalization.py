"""A failed BGZF destination must prevent a successful STAR run, even on close."""
import os
from pathlib import Path
import random
import subprocess
import tempfile

STAR = Path(os.environ.get("STAR_BIN", Path(__file__).resolve().parents[1] / "core/legacy/source/STAR")).resolve()
SORTED = "Aligned.sortedByCoord.out.bam"
UNSORTED = "Aligned.out.bam"


def check(root):
    def run(*args):
        return subprocess.run([STAR, "--runThreadN", "1", *args], cwd=root, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)

    ref = "".join(random.Random(942).choices("ACGT", k=16384))
    (root / "ref.fa").write_text(">chrTest\n" + ref + "\n")
    (root / "reads.fq").write_text("".join(
        f"@record{i}\n{ref[i*126:i*126+75]}\n+\n{'I'*75}\n" for i in range(1, 25)))
    (root / "index").mkdir()
    p = run("--runMode", "genomeGenerate", "--genomeDir", "index", "--genomeFastaFiles", "ref.fa",
            "--genomeSAindexNbases", "4")
    if p.returncode:
        raise RuntimeError(p.stdout)

    # The 24 records fit in the backing stream's buffer, exercising late errors.
    for backend, modes, files in [
        ("samtools", ["Unsorted"], [UNSORTED]),
        ("samtools", ["SortedByCoordinate"], [SORTED]),
        ("star", ["SortedByCoordinate"], [SORTED]),
        ("samtools", ["Unsorted", "SortedByCoordinate"], [UNSORTED, SORTED]),
    ]:
        for fault in [None, *files]:
            out = root / (backend + "-".join(modes) + (fault or "ok"))
            out.mkdir()
            if fault:
                (out / fault).symlink_to("/dev/full")
            p = run("--genomeDir", "index", "--readFilesIn", "reads.fq", "--outBAMsortMethod", backend,
                    "--limitBAMsortRAM", "100000000", "--outSAMtype", "BAM", *modes,
                    "--outFileNamePrefix", str(out) + "/")
            if fault:
                # A successful first output must not mask failure of the second.
                if fault == SORTED and UNSORTED in files:
                    subprocess.run(["samtools", "quickcheck", out / UNSORTED], check=True)
                if (p.returncode <= 0 or "BAM output error" not in p.stdout or fault not in p.stdout
                        or "finished successfully" in p.stdout or (out / "Log.final.out").exists()):
                    raise AssertionError(f"{out.name} did not report the failed destination\n{p.stdout}")
            else:
                if p.returncode or not (out / "Log.final.out").is_file():
                    raise AssertionError(f"{out.name} failed\n{p.stdout}")
                for name in files:
                    subprocess.run(["samtools", "quickcheck", out / name], check=True)
                    n = subprocess.check_output(["samtools", "view", "-c", out / name], text=True)
                    if int(n) != 24:
                        raise AssertionError(f"{name} retained {n.strip()} of 24 records")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="star-bam-final-") as directory:
        check(Path(directory))
    print("PASS: BAM finalization for direct, sorted and simultaneous outputs")
