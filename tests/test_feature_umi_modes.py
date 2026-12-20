"""End-to-end STAR feature UMI regression with synthetic libraries and a tiny genome."""
import csv
import gzip
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path

BARCODE = "AAACCCAAGAAACCAT"
SEQUENCES = ("ACCTTACCGGTAGTCCGACT", "GGATCGAACTAGTTCCAGAC", "TCCATGTCATGCTAGCTGAT")
LIBRARIES = [
    ("guide", "CRISPR Guide Capture", "CRISPR Guide Capture"),
    ("adt", "Antibody Capture", "Protein"),
    ("hto", "Multiplexing Capture", "Multiplexing Capture"),
    ("tag", "Custom", "Custom"),
    ("split", "CRISPR Guide Capture", "CRISPR Guide Capture"),
]


def run(star, root, *args, invalid=None, env=None):
    proc = subprocess.run([star, *args], cwd=root, text=True, capture_output=True, env=env)
    if invalid:
        assert proc.returncode and invalid in proc.stderr + proc.stdout, proc.stderr
    elif proc.returncode:
        raise RuntimeError(f"{proc.args}\n{proc.stdout}\n{proc.stderr}")


def fixture(root):
    rng = random.Random(19)
    (root / "genome.fa").write_text(">chr1\n" + "".join(rng.choices("ACGT", k=8192)) + "\n")
    wl = root / "wl.txt"
    wl.write_text(BARCODE + "\n")
    # Same UMI, unique maximum below 50%. A second pair is one base apart
    # across features, so connected drops both and legacy retains both.
    reads = [(i, "TGCAGTACGATC") for i, count in enumerate([4, 3, 2]) for _ in range(count)]
    reads.extend([(0, "AGAATGCTACGT"), (1, "TGAATGCTACGT")])
    # A same-feature tie must select the larger UMI before voting. At that
    # destination two reads support each feature, so neither receives a count.
    reads.extend([(0, "CCGGTTCCTGAC"), (0, "CCGGTTCCTGAT"),
                  (1, "CCGGTTCCTGAT"), (1, "CCGGTTCCTGAT")])
    with (root / "multi.csv").open("w") as stream:
        stream.write("[libraries]\n")
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("fastqs sample library_type feature_types star_chemistry star_library_id "
                        "star_feature_ref star_whitelist star_layout star_barcode_read star_barcode_format "
                        "star_umi_read star_umi_start star_umi_length star_feature_read star_capture_read "
                        "star_capture_sequences star_capture_max_hamming star_feature_search_mode".split())
        for name, kind, label in LIBRARIES:
            d = root / name
            d.mkdir()
            ref = d / "panel.csv"
            ref.write_text("id,name,sequence,feature_type\n" + "".join(
                f"{name}{i},{name}{i},{seq},{kind}\n" for i, seq in enumerate(SEQUENCES)))
            split = name == "split"
            layout = ["catatac_guide", "R2", "bc:8:23:-", "R1", "0", "12", "R3", "R1",
                      "CAAGTTGATAACGGACTAGCC", "0", "free"] if split else [""] * 11
            writer.writerow([d, name, kind, label, "" if split else "TRU", name, ref, wl, *layout])
            for mate in range(3 if split else 2):
                with gzip.open(d / f"{name}_R{mate + 1}_001.fastq.gz", "wt") as f:
                    for j, (feat, umi) in enumerate(reads):
                        seq = SEQUENCES[feat] + "ACGTACGTACGT"
                        if split:
                            rc = BARCODE.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                            read = (umi + "CAAGTTGATAACGGACTAGCC", "ACGTACGT" + rc, seq)[mate]
                        else:
                            read = (BARCODE + umi, seq)[mate]
                        f.write(f"@read{j}\n{read}\n+\n{'I' * len(read)}\n")


def test(star, root):
    fixture(root)
    genome = root / "genome"
    genome.mkdir()
    run(star, root, "--runMode", "genomeGenerate", "--genomeDir", genome,
        "--genomeFastaFiles", root / "genome.fa", "--genomeSAindexNbases", "4",
        "--genomeChrBinNbits", "10", "--runThreadN", "2")
    for option in ("--crAssignUmiDedup", "--crAssignGuideAnchor"):
        run(star, root, option, "bad", invalid=option)
    args = ["--genomeDir", genome, "--readFilesIn", root / "guide/guide_R2_001.fastq.gz",
            root / "guide/guide_R1_001.fastq.gz", "--readFilesCommand", "zcat",
            "--outSAMtype", "None", "--soloType", "None",
            "--runThreadN", "4", "--pfMultiConfig", root / "multi.csv", "--crWhitelist", root / "wl.txt",
            "--crGuideCaller", "none", "--dynamicThreadInterface", "1",
            "--crAssignConsumerThreads", "-1", "--crAssignSearchThreads", "1"]

    def check(mode, anchor=None, bootstrap=3):
        out = root / ("out-" + mode + (anchor or "") + str(bootstrap))
        extra = ["--crAssignUmiDedup", mode] if mode == "legacy" else []
        if anchor:
            extra.extend(["--crAssignGuideAnchor", anchor])
        run(star, root, *args, "--outFileNamePrefix", str(out) + "/", *extra,
            env=dict(os.environ, STAR_PF_FEATURE_BOOTSTRAP_READS=str(bootstrap)) if anchor else None)
        receipts = list((out / "cr_assign").rglob("assignBarcodes.api_run.txt"))
        assert {r.parent.name for r in receipts} == {x[0] for x in LIBRARIES}, receipts
        for receipt in receipts:
            fields = receipt.read_text().splitlines()
            rule = "legacy_one_hop_max_lex_v2" if mode == "legacy" else "connected_v1"
            assert "umiDedup=" + mode in fields
            assert "umiDedupRule=" + rule in fields, (receipt, fields)
            guide = receipt.parent.name == "guide"
            policy = (anchor or "auto") if guide else "not_applicable"
            assert "guideAnchor=" + policy in fields, (receipt, fields)
            mex, = receipt.parent.glob("*/matrix.mtx")
            lines = [line for line in mex.read_text().splitlines() if not line.startswith("%")]
            counts = {int(r): int(v) for r, col, v in (row.split() for row in lines[1:])}
            expected = {1: 1} if mode == "connected" else {1: 2, 2: 1}
            if guide and anchor:
                expected = {1: 3, 2: 1, 3: 1} if anchor == "exact" else {1: 3, 2: 2}
                effective = 0 if anchor == "exact" else bootstrap
                assert "featureModeBootstrapReads=" + str(effective) in fields
            assert ("guideAnchorRule=anchor_first_hamming_v1" in fields) == (policy == "exact")
            assert counts == expected, (mode, mex, counts, expected)
            print("PASS", mode, policy, receipt.parent.name, counts)

    for mode in ("connected", "legacy"):
        check(mode)
    run(star, root, *args, "--outFileNamePrefix", str(root / "missing") + "/",
        "--crAssignGuideAnchor", "exact", invalid="Exact guide anchor")
    # The same guide with a changed flank is still a sequence match.
    # Learn from the first two records and test both sides after learning.
    (root / "guide/panel.csv").write_text(
        "id,name,sequence,feature_type,pattern\n" +
        "".join(f"guide{i},guide{i},{seq},CRISPR Guide Capture,ACNT(BC)TAGC\n"
                for i, seq in enumerate(SEQUENCES)))
    reads = [
        ("AACAGACTGTGA", "ACGT" + SEQUENCES[0] + "TAGC"),
        ("TTCTTGCATGGT", "ACAT" + SEQUENCES[1] + "TAGC"),
        ("ACTTCCAGATAC", "ACGT" + SEQUENCES[0] + "TACC"),
        ("GCAGATAATCTT", "TCGT" + SEQUENCES[1] + "TAGC"),
        ("CTTAACGACTCA", "ACTT" + "T" + SEQUENCES[0][1:] + "TAGC"),
        # A guide beyond the learned window and a guide absent during learning.
        ("ACTGCAGTATGC", "GGGGGACGT" + SEQUENCES[0] + "TAGC"),
        ("AGGAGACTGTTA", "GGGGGACGT" + SEQUENCES[2] + "TAGC"),
    ]
    for mate in (1, 2):
        with gzip.open(root / f"guide/guide_R{mate}_001.fastq.gz", "wt") as f:
            for i, (umi, seq) in enumerate(reads):
                read = BARCODE + umi if mate == 1 else seq + "AAGTTT"
                f.write(f"@read{i}\n{read}\n+\n{'I' * len(read)}\n")
    for mode in ("connected", "legacy"):
        for anchor in ("auto", "exact"):
            check(mode, anchor)
    # A different requested bootstrap size cannot change the exact search.
    check("legacy", "exact", bootstrap=5)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="star-feature-umi-") as tmp:
        test(Path(sys.argv[1]).resolve(strict=True), Path(tmp))
