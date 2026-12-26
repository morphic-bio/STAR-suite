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


def test(star, root, caller=None):
    fixture(root)
    genome = root / "genome"
    genome.mkdir()
    run(star, root, "--runMode", "genomeGenerate", "--genomeDir", genome,
        "--genomeFastaFiles", root / "genome.fa", "--genomeSAindexNbases", "4",
        "--genomeChrBinNbits", "10", "--runThreadN", "2")
    for option in ("--crAssignUmiDedup", "--crAssignGuideAnchor", "--crAssignBarcodePrior",
                   "--crAssignBarcodePseudocount"):
        run(star, root, option, "bad", invalid=option)
    for bad in ("0.5foo", "nan", "inf", "-1"):
        run(star, root, "--crAssignBarcodePseudocount", bad, invalid="--crAssignBarcodePseudocount")
    run(star, root, "--crAssignBarcodePrior", "exact", "--crAssignLegacyCbRescue", "1",
        invalid="--crAssignLegacyCbRescue")
    args = ["--genomeDir", genome, "--readFilesIn", root / "guide/guide_R2_001.fastq.gz",
            root / "guide/guide_R1_001.fastq.gz", "--readFilesCommand", "zcat",
            "--outSAMtype", "None", "--soloType", "None",
            "--runThreadN", "4", "--pfMultiConfig", root / "multi.csv", "--crWhitelist", root / "wl.txt",
            "--crGuideCaller", "none", "--dynamicThreadInterface", "1",
            "--crAssignConsumerThreads", "-1", "--crAssignSearchThreads", "1"]

    # The two shared UMIs have 4/3/2 and 1/2 reads. The first draws the
    # second, third and first feature respectively at these three seeds.
    weighted_counts = {None: {1: 2, 2: 3}, 20261220: {1: 2, 2: 2, 3: 1},
                       2**64 - 1: {1: 3, 2: 2}}

    def check(mode, anchor=None, bootstrap=3, prior=None, seed=None):
        out = root / ("out-" + mode + (anchor or "") + str(bootstrap) + (prior or "") + str(seed))
        extra = ["--crAssignUmiDedup", mode] if mode != "connected" else []
        if seed is not None:
            extra.extend(["--crAssignUmiSeed", str(seed)])
        if anchor:
            extra.extend(["--crAssignGuideAnchor", anchor])
        if prior:
            extra.extend(["--crAssignBarcodePrior", prior, "--crAssignBarcodePseudocount", "0.5",
                          "--crAssignFeatureN", "1", "--crAssignMaxBarcodeMismatches", "7",
                          "--crAssignMinPosterior", "0.975"])
        run(star, root, *args, "--outFileNamePrefix", str(out) + "/", *extra,
            env=dict(os.environ, STAR_PF_FEATURE_BOOTSTRAP_READS=str(bootstrap)) if anchor else None)
        receipts = list((out / "cr_assign").rglob("assignBarcodes.api_run.txt"))
        assert {r.parent.name for r in receipts} == {x[0] for x in LIBRARIES}, receipts
        for receipt in receipts:
            fields = receipt.read_text().splitlines()
            guide_reads = receipt.parent.name in ("guide", "split")
            effective_mode = "connected" if mode in ("weighted", "unique", "quality", "quality-drop") and not guide_reads else mode
            sampled = effective_mode in ("weighted", "quality")
            rule = {"connected": "connected_v1", "legacy": "legacy_one_hop_max_lex_v2",
                    "unique": "identical_unique_max_v1", "weighted": "identical_read_weighted_v1",
                    "quality": "identical_max_phred_draw_v1",
                    "quality-drop": "identical_max_phred_drop_v1"}[effective_mode]
            assert "umiDedup=" + effective_mode in fields, (receipt, fields)
            seeds = [field for field in fields if field.startswith("umiSeed=")]
            assert seeds == ([f"umiSeed={seed or 0}"] if sampled else []), (receipt, fields)
            assert "umiDedupRule=" + rule in fields, (receipt, fields)
            assert "barcodePrior=" + (prior or "matched") in fields, fields
            assert "barcodePseudocount=" + ("0.5" if prior else "1") in fields, fields
            assert float(dict(line.split("=", 1) for line in fields if "=" in line)["minPosterior"]) == 0.975
            if prior:
                assert "maxBarcodeMismatches=7" in fields and "featureN=1" in fields, fields
            guide = receipt.parent.name == "guide"
            policy = (anchor or "auto") if guide else "not_applicable"
            assert "guideAnchor=" + policy in fields, (receipt, fields)
            mex, = receipt.parent.glob("*/matrix.mtx")
            lines = [line for line in mex.read_text().splitlines() if not line.startswith("%")]
            counts = {int(r): int(v) for r, col, v in (row.split() for row in lines[1:])}
            expected = {1: 1} if effective_mode == "connected" else {1: 2, 2: 1}
            if effective_mode == "weighted":
                expected = weighted_counts[seed]
            elif effective_mode in ("unique", "quality", "quality-drop"):
                expected = {1: 3, 2: 2}
            if guide and anchor:
                expected = {1: 3, 2: 1, 3: 1} if anchor == "exact" else {1: 4, 2: 3}
                effective = 0 if anchor == "exact" else bootstrap
                assert "featureModeBootstrapReads=" + str(effective) in fields
            assert ("guideAnchorRule=anchor_first_hamming_v1" in fields) == (policy == "exact")
            assert counts == expected, (mode, mex, counts, expected)
            print("PASS", mode, policy, receipt.parent.name, counts)

    for mode in ("connected", "legacy"):
        check(mode)
    check("unique")
    check("quality-drop")
    check("quality", seed=2**64-1)
    for seed, expected in weighted_counts.items():
        check("weighted", seed=seed)
        if caller:
            standalone = root / f"caller-weighted-{seed}"
            extra = [] if seed is None else ["--umi-seed", str(seed)]
            run(caller, root, "--extract-only", "--skip-empty-drops",
                "--feature-ref", root / "guide/panel.csv", "--whitelist", root / "wl.txt",
                "--fastq-dir", root / "guide", "--output-dir", standalone,
                "--umi-dedup", "weighted", "--threads", "2", "--search-threads", "1", *extra)
            mex, = standalone.rglob("matrix.mtx")
            lines = [line.split() for line in mex.read_text().splitlines() if not line.startswith("%")]
            assert {int(r): int(v) for r, col, v in lines[1:]} == expected, lines
            stats = (mex.parent / "stats.txt").read_text().splitlines()
            assert f"umiSeed {seed or 0}" in stats and "umiMinCounts 0" in stats, stats
            print("PASS star_feature_call weighted", seed, expected)

    # Verify a guide-free run warns once and records the actual mode.
    panel = (root / "multi.csv").read_text().splitlines()
    no_guides = root / "no-guides.csv"
    no_guides.write_text("\n".join(row for row in panel if "CRISPR Guide Capture" not in row) + "\n")
    nonguide_args = list(args)
    nonguide_args[nonguide_args.index("--pfMultiConfig") + 1] = no_guides
    for mode in ("unique", "weighted", "quality", "quality-drop"):
        no_out = root / f"out-no-guides-{mode}"
        run(star, root, *nonguide_args, "--outFileNamePrefix", str(no_out) + "/",
            "--crAssignUmiDedup", mode, *(["--crAssignUmiSeed", "123"] if mode in ("weighted", "quality") else []))
        assert (no_out / "Log.out").read_text().count(f"{mode} has no read-based CRISPR Guide Capture") == 1
        other_receipts = list((no_out / "cr_assign").rglob("assignBarcodes.api_run.txt"))
        assert {r.parent.name for r in other_receipts} == {"hto", "tag", "adt"}
        for receipt in other_receipts:
            assert "umiDedup=connected" in receipt.read_text() and "umiSeed=" not in receipt.read_text()
        print("PASS", mode, "warning without guide reads")
    run(star, root, *args, "--outFileNamePrefix", str(root / "bad-count") + "/",
        "--crAssignUmiDedup", "weighted", "--crAssignMinCounts", "65536", invalid="--crAssignMinCounts")
    for mode, seed in [("weighted", str(2**64)), ("weighted", "3.5"), ("legacy", "1"), ("unique", "2"), ("quality-drop", "3"), ("quality", "-1")]:
        run(star, root, *args, "--outFileNamePrefix", str(root / f"bad-{seed}") + "/",
            "--crAssignUmiDedup", mode, "--crAssignUmiSeed", seed, invalid="--crAssignUmiSeed")
        if caller:
            run(caller, root, "--umi-dedup", mode, "--umi-seed", seed, invalid="--umi-seed")
    if caller:
        for mode in ("weighted", "unique", "quality", "quality-drop"):
            run(caller, root, "--call-only", "--umi-dedup", mode, invalid="requires extraction")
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
        # Limited auto search accepts the learned position +/-1 even
        # without either flank. A shift of two requires a different rule.
        ("TCTTCGGTCGAG", "CCG" + SEQUENCES[0] + "CCGA"),
        ("TTAGTCGGTGAG", "CCGTT" + "T" + SEQUENCES[1][1:] + "CCGA"),
        ("GATTCGGTACCT", "CCGATT" + SEQUENCES[0] + "CCGA"),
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
            check(mode, anchor, prior="exact")
    # A different requested bootstrap size cannot change the exact search.
    check("legacy", "exact", bootstrap=5)
    check("weighted", "exact", prior="exact", seed=20261220)
    check("unique", "exact", prior="exact")
    check("quality", "exact", prior="exact", seed=20261220)
    check("quality-drop", "exact", prior="exact")

    # Use opposing quality preferences in the UMI and guide, plus one
    # unresolved tie. Exercise standard pairs and split R1/R2/R3 reads.
    for name in ("guide", "split"):
        split = name == "split"
        for mate in range(3 if split else 2):
            with gzip.open(root / name / f"{name}_R{mate+1}_001.fastq.gz", "wt") as f:
                for group, umi in enumerate(["AACAGACTGTGA", "TTCTTGCATGGT", "ACTTCCAGATAC"]):
                    for feat in [0, 1]:
                        uq = "!" if group == 0 and feat == 0 else "I"
                        gq = "!" if group < 2 and feat == 1 else "I"
                        if split:
                            parts = [(umi + "CAAGTTGATAACGGACTAGCC", uq*12 + "I"*21),
                                     ("ACGTACGT" + BARCODE.translate(str.maketrans("ACGT","TGCA"))[::-1], "I"*24),
                                     (SEQUENCES[feat], gq*20)]
                        else:
                            parts = [(BARCODE + umi, "I"*16 + uq*12),
                                     ("ACGT" + SEQUENCES[feat] + "TAGC", "I"*4 + gq*20 + "I"*4)]
                        read, qual = parts[mate]
                        f.write(f"@read{2*group+feat}\n{read}\n+\n{qual}\n")
    for mode in ("quality", "quality-drop"):
        out = root / ("tied-" + mode)
        seed_args = ["--crAssignUmiSeed", "20261220"] if mode == "quality" else []
        run(star, root, *args, "--outFileNamePrefix", str(out) + "/", "--crAssignUmiDedup", mode,
            "--crAssignGuideAnchor", "exact", *seed_args)
        both = []
        for name in ("guide", "split"):
            record, = (out / "cr_assign").rglob(name + "/assignBarcodes.api_run.txt")
            mex, = record.parent.glob("*/matrix.mtx")
            values = [row.split() for row in mex.read_text().splitlines() if not row.startswith("%")]
            hits = {int(r): int(v) for r,col,v in values[1:]}
            assert set(hits) == {1,2} and sum(hits.values()) == (3 if mode == "quality" else 2), hits
            both.append(hits)
        assert both[0] == both[1], both
        print("PASS tied quality in both layouts", mode, both[0])

    if caller:
        # Same guide, two distant UMIs with two and one reads. Only the
        # read floor can change the count. Keep matching fixed in all runs.
        panel = root / "guide"
        for mate in (1, 2):
            with gzip.open(panel / f"guide_R{mate}_001.fastq.gz", "wt") as f:
                for i, umi in enumerate(["AACAGACTGTGA", "AACAGACTGTGA", "TTCTTGCATGGT"]):
                    seq = BARCODE + umi if mate == 1 else "ACGT" + SEQUENCES[0] + "TAGC"
                    f.write(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")
        for mode in ("connected", "legacy", "unique", "weighted", "quality", "quality-drop"):
            for compat in (False, True):
                standalone = root / f"floor-{mode}-{compat}"
                run(caller, root, "--extract-only", "--skip-empty-drops",
                    "--feature-ref", panel / "panel.csv", "--whitelist", root / "wl.txt",
                    "--fastq-dir", panel, "--output-dir", standalone, "--guide-anchor", "exact",
                    "--umi-dedup", mode, "--threads", "2", "--search-threads", "1",
                    *(["--compat-perturb"] if compat else []))
                mex, = standalone.rglob("matrix.mtx")
                values = [row.split() for row in mex.read_text().splitlines() if not row.startswith("%")]
                expected = 2 if compat or mode in ("unique", "weighted", "quality", "quality-drop") else 1
                assert values[1:] == [["1", "1", str(expected)]], (mode, compat, values)
                print("PASS star_feature_call read floor", mode, compat, expected)

    # One matched R2 and nineteen misses have the same valid input cell
    # barcode. Only the all-exact prior with half-count smoothing recovers
    # the final, equally distant read. Check the actual MEX, not just flags.
    observed = "C" + BARCODE[1:]
    other = "CT" + BARCODE[2:]
    (root / "wl.txt").write_text(f"{BARCODE}\n{other}\n")
    good = "ACGT" + SEQUENCES[0] + "TAGC"
    rows = [(BARCODE, "AACAGACTGTGA", good)] + [(BARCODE, "AACAGACTGTGA", "C"*28)] * 19
    rows.append((observed, "TTCTTGCATGGT", good))
    for mate in (1, 2):
        with gzip.open(root / f"guide/guide_R{mate}_001.fastq.gz", "wt") as f:
            for i, (cb, umi, seq) in enumerate(rows):
                read = cb + umi if mate == 1 else seq
                f.write(f"@read{i}\n{read}\n+\n{'I' * len(read)}\n")
    for mode in ("connected", "legacy", "unique", "weighted", "quality", "quality-drop"):
        for prior, pc, want in [("matched", "0.5", 1), ("exact", "1", 1), ("exact", "0.5", 2)]:
            out = root / f"rescue-{mode}-{prior}-{pc}"
            run(star, root, *args, "--outFileNamePrefix", str(out) + "/",
                "--crAssignUmiDedup", mode, "--crAssignGuideAnchor", "exact",
                "--crAssignBarcodePrior", prior, "--crAssignBarcodePseudocount", pc,
                "--crAssignMaxBarcodeMismatches", "7", "--crAssignMinPosterior", "0.975")
            receipt, = (out / "cr_assign").rglob("guide/assignBarcodes.api_run.txt")
            mex, = receipt.parent.glob("*/matrix.mtx")
            lines = [r.split() for r in mex.read_text().splitlines() if not r.startswith("%")]
            assert lines[1:] == [["1", "1", str(want)]], (mode, prior, pc, lines)
            assert (mex.parent / "barcodes.txt").read_text().strip() == BARCODE
            print("PASS", mode, prior, pc, want)
            if caller:
                standalone = root / f"caller-{mode}-{prior}-{pc}"
                run(caller, root, "--extract-only", "--skip-empty-drops", "--compat-perturb",
                    "--feature-ref", root / "guide/panel.csv", "--whitelist", root / "wl.txt",
                    "--fastq-dir", root / "guide", "--output-dir", standalone,
                    "--umi-dedup", mode, "--guide-anchor", "exact", "--max-hamming", "1",
                    "--barcode-prior", prior, "--barcode-pseudocount", pc,
                    "--max-barcode-mismatches", "7", "--threads", "2", "--search-threads", "1")
                other_mex, = standalone.rglob("matrix.mtx")
                for file in ("barcodes.txt", "matrix.mtx"):
                    assert (other_mex.parent / file).read_bytes() == (mex.parent / file).read_bytes()
                print("PASS star_feature_call", mode, prior, pc, want)
    if caller:
        for option, value in [("--barcode-prior", "unknown"), ("--barcode-pseudocount", "inf"),
                              ("--barcode-pseudocount", "-1"), ("--max-barcode-mismatches", "49")]:
            run(caller, root, option, value, invalid=option)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="star-feature-umi-") as tmp:
        caller = Path(sys.argv[2]).resolve(strict=True) if len(sys.argv) > 2 else None
        test(Path(sys.argv[1]).resolve(strict=True), Path(tmp), caller)
