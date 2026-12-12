"""Exercise FASTQ split and output preservation with real gzip streams."""
import gzip
from pathlib import Path
import subprocess
import tempfile

BIN = Path(__file__).resolve().parents[1] / "core/features/yremove_fastq/tools/remove_y_reads/remove_y_reads"
Y = b"@r1/1 comment\nACTG\n+\nIIII\n"
NOY = b"@r2/1\nTTTA\n+\nIIII\n"


def check(root):
    sam = root / "y.sam"
    sam.write_text("@HD\tVN:1.5\n@SQ\tSN:chrY\tLN:200\nr1\t0\tchrY\t1\t60\t4M\t*\t0\t0\tACTG\tIIII\n")
    dest = root / "out"
    dest.mkdir()
    reads = root / "R1.fq.gz"
    reads.write_bytes(gzip.compress(Y + NOY))

    def run(*files, success=False, threads=2):
        p = subprocess.run([BIN, "-y", sam, "-o", dest, "-t", str(threads), *files],
                           capture_output=True, timeout=10)
        assert p.returncode == 0 if success else p.returncode > 0, (files, p.stderr)

    run(reads, success=True)
    assert gzip.decompress((dest / "R1_Y.fq.gz").read_bytes()) == Y
    assert gzip.decompress((dest / "R1_noY.fq.gz").read_bytes()) == NOY
    old = {p: p.read_bytes() for p in dest.iterdir()}
    reads.write_bytes(gzip.compress(NOY))
    other = root / "other.fq.gz"
    run(reads, other)
    for data in [gzip.compress(Y + NOY[:-3]), gzip.compress(Y + b"@bad\nACGT\n"),
                 gzip.compress(Y + NOY)[:-5], gzip.compress(Y)[:-8] + b"x"*8,
                 gzip.compress(Y + b"bad header\n")]:
        other.write_bytes(data)
        run(reads, other)
        assert {p: p.read_bytes() for p in dest.iterdir()} == old
    lane = root / "lane2" / reads.name
    lane.parent.mkdir()
    lane.write_bytes(gzip.compress(Y))
    run(reads, lane, threads=1)
    assert {p: p.read_bytes() for p in dest.iterdir()} == old
    other.write_bytes(gzip.compress(Y + NOY))
    (dest / "other_Y.fq.gz").symlink_to("/dev/full")
    run(reads, other)
    (dest / "other_Y.fq.gz").unlink()
    assert {p: p.read_bytes() for p in dest.iterdir()} == old
    run(reads, other, success=True)
    assert gzip.decompress((dest / "R1_Y.fq.gz").read_bytes()) == b""
    assert gzip.decompress((dest / "other_Y.fq.gz").read_bytes()) == Y
    assert len(list(dest.iterdir())) == 4


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        check(Path(d))
    print("PASS: FASTQ splitting and failure handling")
