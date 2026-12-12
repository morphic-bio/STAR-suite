"""Both STARsolo BAM writers must retain every tagged read when sharing scratch."""

import os
from pathlib import Path
import random
import subprocess
import tempfile


STAR = Path(os.environ.get("STAR_BIN", Path(__file__).resolve().parents[1] / "core/legacy/source/STAR")).resolve()
BAMS = {"Unsorted": "Aligned.out.bam", "SortedByCoordinate": "Aligned.sortedByCoord.out.bam"}


def check_dual_output(root):
    def star(*args):
        p = subprocess.run([str(STAR), "--runThreadN", "1", *map(str, args)],
                           cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if p.returncode:
            raise RuntimeError(f"STAR exited with {p.returncode}\n{p.stdout}")

    rng = random.Random(405)
    ref = "".join(rng.choices("ACGT", k=12000))
    (root / "ref.fa").write_text(">chrTest\n" + ref + "\n")
    (root / "ref.gtf").write_text(
        'chrTest\tfixture\texon\t1001\t4500\t.\t+\t.\tgene_id "GENE"; transcript_id "TX";\n')
    cells = ["ACGCTGCACTGACTAG", "TGACTGACTATCGACT"]
    (root / "whitelist").write_text("\n".join(cells) + "\n")
    expected = {}
    with (root / "cdna.fq").open("w") as cdna, (root / "barcode.fq").open("w") as barcode:
        for i, start in enumerate(rng.sample(range(1200, 4200), 96)):
            name = f"r{i:03d}"
            cell, umi = cells[i % 2], "".join(rng.choices("ACGT", k=12))
            expected[name] = (cell, umi)
            cdna.write(f"@{name}\n{ref[start:start+75]}\n+\n{'I' * 75}\n")
            barcode.write(f"@{name}\n{cell}{umi}\n+\n{'I' * 28}\n")

    (root / "index").mkdir()
    star("--runMode", "genomeGenerate", "--genomeDir", "index", "--genomeFastaFiles", "ref.fa",
         "--sjdbGTFfile", "ref.gtf", "--sjdbOverhang", 74, "--genomeSAindexNbases", 4)

    def run(label, ram, *modes):
        out = root / label
        out.mkdir()
        star("--genomeDir", "index", "--readFilesIn", "cdna.fq", "barcode.fq",
             "--outBAMsortMethod", "samtools", "--limitBAMsortRAM", ram,
             "--outSAMtype", "BAM", *modes, "--outSAMattributes", "NH", "HI", "AS", "nM", "CB", "UB",
             "--outFileNamePrefix", str(out) + "/", "--soloType", "CB_UMI_Simple",
             "--soloCBwhitelist", "whitelist", "--soloCBmatchWLtype", "Exact",
             "--soloFeatures", "GeneFull", "--soloStrand", "Forward", "--soloUMIlen", 12,
             "--soloBarcodeReadLength", 0, "--soloCellFilter", "None", "--outFilterMultimapNmax", 1)
        records = {}
        for mode in modes:
            bam = out / BAMS[mode]
            subprocess.run(["samtools", "quickcheck", bam], check=True)
            rows = subprocess.check_output(["samtools", "view", bam], text=True).splitlines()
            if len(rows) != len(expected):
                raise AssertionError(f"{bam}: expected {len(expected)} reads, found {len(rows)}")
            observed = {}
            for row in rows:
                name, *fields = row.split("\t")
                tags = {tag[:2]: tag[5:] for tag in fields[10:] if tag.startswith(("CB:Z:", "UB:Z:"))}
                observed[name] = (tags.get("CB"), tags.get("UB"))
            if observed != expected:
                raise AssertionError(f"{bam}: read IDs or CB/UB assignments differ from input")
            records[mode] = rows
        return records

    # Only simultaneous tagged output activates two sorters in the same directory.
    memory = run("memory", 500000000, *BAMS)
    spilled = run("spilled", 1500, *BAMS)
    for mode in BAMS:
        single = run(mode, 1500, mode)
        if spilled[mode] != memory[mode] or spilled[mode] != single[mode]:
            raise AssertionError(f"{mode}: records or order differ across BAM output modes")
    print("PASS: all 96 reads and CB/UB tags match the single-output and in-memory controls")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="star-bam-dual-") as directory:
        check_dual_output(Path(directory))
