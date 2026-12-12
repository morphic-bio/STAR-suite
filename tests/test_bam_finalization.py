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


def check_split(root):
    root.mkdir()
    rng = random.Random(2942)
    refs = ["".join(rng.choices("ACGT", k=16384)) for _ in range(2)]
    (root / "ref.fa").write_text(">chr1\n" + refs[0] + "\n>chrY\n" + refs[1] + "\n")
    (root / "ref.gtf").write_text("".join(
        f'chr{ch}\tfixture\texon\t101\t15600\t.\t+\t.\tgene_id "G{ch}"; transcript_id "T{ch}";\n'
        for ch in ["1", "Y"]))
    (root / "reads.fq").write_text("".join(
        f"@r{i}\n{refs[i%2][i*7+101:i*7+176]}\n+\n{'I'*75}\n" for i in range(2100)))
    (root / "index").mkdir()
    subprocess.run([STAR, "--runMode", "genomeGenerate", "--genomeDir", "index",
                    "--genomeFastaFiles", "ref.fa", "--genomeSAindexNbases", "4",
                    "--sjdbGTFfile", "ref.gtf", "--sjdbOverhang", "74"], cwd=root, check=True)

    def names(path):
        subprocess.run(["samtools", "quickcheck", path], check=True)
        lines = subprocess.check_output(["samtools", "view", path], text=True).splitlines()
        return sorted(int(row.split("\t", 1)[0][1:]) for row in lines)

    quant = "Aligned.toTranscriptome.out.bam"
    for mode, keep in [("Unsorted", "yes"), ("Unsorted", "no"), ("SortedByCoordinate", "yes")]:
        for fault in ([None, "Y.bam", "noY.bam", quant] if keep == "yes" else [None]):
            out = root / (mode + keep + (fault or "ok"))
            out.mkdir()
            if fault:
                (out / fault).symlink_to("/dev/full")
            p = subprocess.run([STAR, "--runThreadN", "2", "--genomeDir", "index",
                                "--readFilesIn", "reads.fq", "--outSAMtype", "BAM", mode,
                                "--outBAMsortMethod", "samtools", "--limitBAMsortRAM", "100000000",
                                "--quantMode", "TranscriptomeSAM", "--emitNoYBAM", "yes",
                                "--keepBAM", keep, "--YOutput", out / "Y.bam", "--noYOutput", out / "noY.bam",
                                "--outFileNamePrefix", str(out) + "/"], cwd=root, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if fault:
                assert p.returncode > 0 and "BAM output error" in p.stdout and fault in p.stdout, p.stdout
                assert not (out / "Log.final.out").exists()
                continue
            assert p.returncode == 0, p.stdout
            assert names(out / "Y.bam") == list(range(1, 2100, 2))
            assert names(out / "noY.bam") == list(range(0, 2100, 2))
            assert names(out / quant) == list(range(2100))
            if keep == "yes":
                assert names(out / (SORTED if mode == "SortedByCoordinate" else UNSORTED)) == list(range(2100))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="star-bam-final-") as directory:
        check(Path(directory))
        check_split(Path(directory) / "split")
    print("PASS: BAM finalization for direct, sorted and simultaneous outputs")
