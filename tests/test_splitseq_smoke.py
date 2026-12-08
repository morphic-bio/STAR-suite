#!/usr/bin/env python3
"""Synthetic split-pool FASTQ -> standard UMI counts -> default EmptyDrops."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import shutil
import subprocess


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--star", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--resume-receipt", type=Path,
                        help="reuse completed cases from a retained validation manifest with the same STAR hash")
    args = parser.parse_args()
    star, out = args.star.resolve(), args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    commands, results = [], {}
    previous, prior_commands = None, {}
    if args.resume_receipt:
        receipt = json.loads(args.resume_receipt.read_text())
        assert receipt["star_sha256"] == hashlib.sha256(star.read_bytes()).hexdigest(), "STAR binary changed"
        previous = Path(receipt["artifacts"]) / "smoke"
        prior_commands = {item["label"]: item for item in json.loads((previous / "commands.json").read_text())}

    def run(label, argv, error=None):
        commands.append({"label": label, "argv": [str(x) for x in argv]})
        prior = prior_commands.get(label)
        if prior and prior.get("exit_code") == 0 and label in ("index", "default", "threads4", "exact"):
            normalized = [s.replace(str(previous), str(out)) for s in prior["argv"]]
            assert normalized == commands[-1]["argv"], "reused command arguments changed: " + label
            target = out / label
            target.rmdir()  # the caller created an empty destination
            shutil.copytree(previous / label, target)
            commands[-1].update(exit_code=0, reused_from=str(previous / label))
            (out / "commands.json").write_text(json.dumps(commands, indent=2) + "\n")
            return
        (out / "commands.json").write_text(json.dumps(commands, indent=2) + "\n")
        with (out / (label + ".stdout")).open("w") as log:
            proc = subprocess.run(commands[-1]["argv"], stdout=log, stderr=subprocess.STDOUT)
        commands[-1]["exit_code"] = proc.returncode
        (out / "commands.json").write_text(json.dumps(commands, indent=2) + "\n")
        text = (out / (label + ".stdout")).read_text()
        if error:
            assert proc.returncode and error in text, (label, proc.returncode, text[-4000:])
        else:
            assert proc.returncode == 0, (label, text[-4000:])

    rng = random.Random(2703)
    genome = "".join(rng.choice("ACGT") for _ in range(8000))
    # The copied 50-mers give known two-locus alignments on the same strand.
    rescue_chr = list("".join(rng.choices("ACGT", k=2400)))
    for src, dest in ((500, 1500), (700, 2100), (1560, 1820)):
        rescue_chr[dest:dest + 50] = rescue_chr[src:src + 50]
    rescue_chr = "".join(rescue_chr)
    (out / "genome.fa").write_text(f">chrSynthetic\n{genome}\n>chrRescue\n{rescue_chr}\n")
    (out / "genes.gtf").write_text(
        'chrSynthetic\tfixture\texon\t501\t3500\t.\t+\t.\tgene_id "PLUS"; transcript_id "PLUS.1"; gene_name "PLUS";\n'
        'chrSynthetic\tfixture\texon\t4501\t7500\t.\t-\t.\tgene_id "MINUS"; transcript_id "MINUS.1"; gene_name "MINUS";\n')
    with (out / "genes.gtf").open("a") as gtf:
        for gene, start, end in (("HOST", 101, 170), ("HOST", 1301, 1400),
                                 ("NESTED", 301, 410), ("SHARED_A", 901, 980),
                                 ("SHARED_B", 901, 980), ("EXON", 1501, 1640),
                                 ("COMPETITOR", 1801, 1900), ("DECOY", 2071, 2190)):
            biotype = "processed_pseudogene" if gene == "DECOY" else "protein_coding"
            gtf.write(f'chrRescue\tfixture\texon\t{start}\t{end}\t.\t+\t.\tgene_id "{gene}"; '
                      f'transcript_id "{gene}.1"; gene_name "{gene}"; gene_type "{biotype}";\n')
    index = out / "index"
    index.mkdir()
    run("index", [star, "--runMode", "genomeGenerate", "--genomeDir", index,
                  "--genomeFastaFiles", out / "genome.fa", "--sjdbGTFfile", out / "genes.gtf",
                  "--sjdbOverhang", "49", "--genomeSAindexNbases", "3", "--genomeChrBinNbits", "12",
                  "--runThreadN", "1", "--outFileNamePrefix", str(out / "index_")])
    # Same final 16 bases for both cells: truncation to a 32-bit CB would merge them.
    lists = [out / ("round%d.tsv" % i) for i in (1, 2, 3)]
    lists[0].write_text("ACGTACGT TGCATGCA\nTGCATGCA TGCATGCA\nGCTAGCTA GCTAGCTA\n")
    lists[1].write_text("GACTGACT\n")
    lists[2].write_text("CTAGCTAG\nCTAGCTAA\n")
    cell_a, cell_b = "TGCATGCAGACTGACTCTAGCTAG", "GCTAGCTAGACTGACTCTAGCTAG"
    u1, u1_error, u2 = "ACGTACGTAC", "ACGTACGTAT", "GCTAGCTAGC"
    plus = genome[700:750]
    minus = genome[5000:5050].translate(str.maketrans("ACGT", "TGCA"))[::-1]

    def barcode(first="ACGTACGT", second="GACTGACT", third="CTAGCTAG", umi=u1):
        bases = list("A" * 86)
        for offset, sequence in ((0, umi), (10, third), (48, second), (78, first)):
            bases[offset:offset + len(sequence)] = sequence
        return "".join(bases)

    records = [(plus, barcode(), cell_a, u1)] * 4
    records += [(plus, barcode(umi=u1_error), cell_a, u1_error),
                (plus, barcode(umi=u2), cell_a, u2),
                (plus, barcode(first="TGCATGCA"), cell_a, u1),  # replacement alias
                (plus, barcode(first="NCGTACGT"), cell_a, u1),  # one N: corrected like a substitution
                (plus, barcode(first="CCGTACGT", second="AACTGACT", third="ATAGCTAG"), cell_a, u1),
                (minus, barcode(umi=u2), cell_a, u2),
                (plus, barcode(first="GCTAGCTA"), cell_b, u1)]
    # Include a cell with only corrected evidence: no whole-tuple exact anchor is required.
    cell_c = "GCTAGCTAGACTGACTCTAGCTAA"
    records += [(plus, barcode(first="ACTAGCTA", third="CTAGCTAA"), cell_c, u2)]
    invalid = [(plus, barcode(third="CTAGCTAC"), None, None),  # equally close to two tier entries
               (plus, barcode(first="NNGTACGT"), None, None),  # two non-ACGT bases in one round
               (plus, barcode(second="AAAAAAAA"), None, None),
               (plus, barcode()[:85], None, None),
               (plus, barcode(umi="N" + u1[1:]), None, None),
               (plus, barcode(umi="AAAAAAAAAA"), None, None)]
    records += invalid + [("N" * 50, barcode(), None, None)]
    # Multiple input chunks exercise independent per-thread decoding and sparse key remapping.
    records *= 1500

    def fastqs(prefix, rows, flat=False):
        rna, cb = out / (prefix + "_RNA.fastq"), out / (prefix + "_CB.fastq")
        with rna.open("w") as a, cb.open("w") as b:
            for i, (seq, bar, canonical, umi) in enumerate(rows):
                if flat:
                    bar = canonical + umi
                for stream, sequence in ((a, seq), (b, bar)):
                    stream.write("@r%d\n%s\n+\n%s\n" % (i, sequence, "I" * len(sequence)))
        return rna, cb

    rna, cb = fastqs("split", records)
    if previous:
        for path in (rna, cb, *lists, out / "genome.fa", out / "genes.gtf"):
            assert hashlib.sha256(path.read_bytes()).digest() == hashlib.sha256((previous / path.name).read_bytes()).digest(), "reused fixture input changed"
    base = [star, "--genomeDir", index, "--outSAMtype", "None", "--alignIntronMax", "1000",
            "--soloStrand", "Forward", "--limitIObufferSize", "1000000", "1000000"]
    split = ["--soloSplitseqMode", "Fixed", "--soloSplitseqCBposition", "78_8", "48_8", "10_8",
             "--soloSplitseqUMIposition", "0_10", "--soloSplitseqWhitelist", *lists]
    common = base + ["--readFilesIn", rna, cb] + split

    def matrix(directory):
        barcodes = (directory / "barcodes.tsv").read_text().splitlines()
        genes = [s.split("\t")[0] for s in (directory / "features.tsv").read_text().splitlines()]
        lines = [s for s in (directory / "matrix.mtx").read_text().splitlines() if not s.startswith("%")]
        dims = [int(s) for s in lines[0].split()]
        assert dims == [len(genes), len(barcodes), len(lines) - 1], dims
        return {(barcodes[int(c)-1], genes[int(g)-1]): int(n)
                for g, c, n in (s.split() for s in lines[1:])}

    expected = {(cell_a, "PLUS"): 2, (cell_a, "MINUS"): 1, (cell_b, "PLUS"): 1, (cell_c, "PLUS"): 1}
    # Exercise a Levenshtein-only rescue and keep the two tied wells auditable
    # even when the UMI itself would fail the downstream gate.
    edit_reads = [(plus, barcode(second="ACTGACTG"), cell_a, u1),
                  (plus, barcode(third="CTAGCTAC", umi="AAAAAAAAAA"), None, None)]
    edit_rna, edit_cb = fastqs("edit2", edit_reads)
    edit_mode = split.copy()
    edit_mode[1] = "FixedEdit2"
    target = out / "edit2"
    target.mkdir()
    run("edit2", base + ["--readFilesIn", edit_rna, edit_cb] + edit_mode +
        ["--runThreadN", "2", "--soloCellFilter", "None", "--outFileNamePrefix", str(target) + "/"])
    assert matrix(target / "Solo.out/GeneFull/raw") == {(cell_a, "PLUS"): 1}
    with (target / "Splitseq.ties.tsv").open() as stream:
        tie, = csv.DictReader(stream, delimiter="\t")
    assert (tie["read_name"], tie["raw_umi"], tie["total_edits"], tie["round_edits"]) == (
        "r1", "AAAAAAAAAA", "1", "0,0,1")
    assert tie["canonical_candidates"] == "TGCATGCA|GACTGACT|CTAGCTAA,CTAGCTAG"
    assert tie["assigned_barcode"] == "-" and float(tie["best_posterior"]) == 0.5

    # A later lane supplies the entire prior for a tied read. Half its exact
    # observations fail UMI QC and half have unmapped cDNA. The alternate
    # primer aliases the same physical well but has no exact observations.
    ambiguous = "CTAGCTAC"
    queries = [(plus, barcode(third=ambiguous), None, None),
               (minus, barcode(third=ambiguous, umi="AAAAAAAAAA"), None, None),
               (minus, barcode(first="TGCATGCA", third=ambiguous), None, None)]
    training = [(plus, barcode(umi="AAAAAAAAAA"), None, None)] * 9
    training += [("N" * 50, barcode(), None, None)] * 9
    qr, qb = fastqs("query", queries)
    tr, tb = fastqs("training", training)
    target = out / "edit_bayes"
    target.mkdir()
    bayes_args = base + ["--readFilesIn", f"{qr},{tr}", f"{qb},{tb}"] + edit_mode + [
        "--runThreadN", "4", "--soloCellFilter", "None"]
    run("edit_bayes", bayes_args + ["--outFileNamePrefix", str(target) + "/"])
    assert "[SPLIT effective] soloSplitseqMinPosterior = 0.95\n" in (target / "Log.out").read_text()
    assert matrix(target / "Solo.out/GeneFull/raw") == {(cell_a, "PLUS"): 1}
    with (target / "Splitseq.ties.tsv").open() as stream:
        decisions = {r["read_name"]: r for r in csv.DictReader(stream, delimiter="\t")}
    assert set(decisions) == {"r0", "r1", "r2"}
    for name in ("r0", "r1"):
        assert decisions[name]["assigned_barcode"] == cell_a
        assert float(decisions[name]["best_posterior"]) == 0.95
    assert decisions["r2"]["assigned_barcode"] == "-" and float(decisions["r2"]["best_posterior"]) == 0.5
    with (target / "Solo.out/Splitseq.metrics.tsv").open() as stream:
        counts = dict(csv.reader(stream, delimiter="\t"))
    assert [int(counts[k]) for k in ("reads_total", "barcode_exact", "barcode_corrected",
            "umi_homopolymer", "barcode_ambiguous")] == [21, 9, 1, 10, 1], counts
    strict = out / "edit_bayes_strict"
    strict.mkdir()
    run("edit_bayes_strict", bayes_args + ["--soloSplitseqMinPosterior", "0.975", "--soloSplitseqFrequencyBackup", "no",
                                          "--outFileNamePrefix", str(strict) + "/"])
    assert matrix(strict / "Solo.out/GeneFull/raw") == {}
    with (strict / "Splitseq.ties.tsv").open() as stream:
        stricter = {r["read_name"]: r for r in csv.DictReader(stream, delimiter="\t")}
    assert stricter.keys() == decisions.keys()
    for name, row in stricter.items():
        assert row["assigned_barcode"] == "-"
        assert row["assignment_method"] == "unresolved" and row["candidate_exact_counts"] == "-"
        assert row["candidate_posteriors"] == decisions[name]["candidate_posteriors"]
    # A shorter input uses its available pairs for the prefix. The strict
    # Bayesian cutoff leaves two cases eligible for the frequency fallback.
    short_prefix = out / "edit_short_prefix"
    short_prefix.mkdir()
    run("edit_short_prefix", bayes_args + ["--soloSplitseqMinPosterior", "0.975",
                                          "--outFileNamePrefix", str(short_prefix) + "/"])
    with (short_prefix / "Splitseq.ties.tsv").open() as stream:
        short_rows = {r["read_name"]: r for r in csv.DictReader(stream, delimiter="\t")}
    assert {n: r["assignment_method"] for n, r in short_rows.items()} == {
        "r0": "prefix_frequency", "r1": "prefix_frequency", "r2": "unresolved"}
    assert matrix(short_prefix / "Solo.out/GeneFull/raw") == {(cell_a, "PLUS"): 1}
    for value in ("-0.01", "95", "nan", "0.95extra"):
        run("invalid_posterior_" + value, bayes_args + ["--soloSplitseqMinPosterior", value,
            "--outFileNamePrefix", str(out / ("invalid_" + value + "_"))], error="probability from 0 to 1")
    for label, extra in (("default", ["--runThreadN", "1"]),
                         ("threads4", ["--runThreadN", "4"]),
                         ("exact", ["--runThreadN", "2", "--soloUMIdedup", "Exact", "--soloCellFilter", "None"]),
                         # A deterministic test-only threshold forces no calls. EmptyDrops defaults
                         # are exercised above; its bootstrap deliberately supersedes legacy knee settings.
                         ("zero_called", ["--runThreadN", "1", "--soloCellFilter", "CellRanger2.2", "1", "0.99", "0.01"])):
        target = out / label
        target.mkdir()
        run(label, common + extra + ["--outFileNamePrefix", str(target) + "/"])
        actual = matrix(target / "Solo.out/GeneFull/raw")
        want = dict(expected)
        if label == "exact":
            want[(cell_a, "PLUS")] = 3
        assert actual == want, (label, actual, want)
        metrics = dict(csv.reader((target / "Solo.out/Splitseq.metrics.tsv").open(), delimiter="\t"))
        for key in ("read_too_short", "barcode_non_acgt", "barcode_no_match", "barcode_ambiguous", "umi_non_acgt", "umi_homopolymer"):
            assert metrics[key] == "1500", (label, key, metrics)
        assert metrics["barcode_corrected"] == "4500", metrics
        exclusive = ("barcode_exact", "barcode_corrected", "read_too_short", "barcode_non_acgt",
                     "barcode_no_match", "barcode_ambiguous", "umi_non_acgt", "umi_homopolymer")
        assert sum(int(metrics[key]) for key in exclusive) == int(metrics["reads_total"]), metrics
        assert metrics["round1_corrected"] == "4500" and metrics["round2_corrected"] == "1500" and metrics["round3_corrected"] == "1500"
        filtered = target / "Solo.out/GeneFull/filtered"
        if label == "exact":
            assert not filtered.exists()
        else:
            called = matrix(filtered)
            assert set(called).issubset(actual)
            if label == "zero_called":
                assert called == {} and (filtered / "barcodes.tsv").read_text() == ""
        if label in ("default", "threads4"):
            assert "[SPLIT effective] soloCellFilter = EmptyDrops_CR" in (target / "Log.out").read_text()
        assert not (target / "Aligned.out.cb_ub.bin").exists()
        results[label] = {"counts": {c + "/" + g: n for (c, g), n in actual.items()}, "metrics": metrics}
    assert results["default"] == results["threads4"]

    # CC-Perturb-seq keeps homopolymer UMIs. The AAAAAAAAAA reads of cell_a
    # become one more PLUS molecule; the N-containing UMI stays rejected.
    target = out / "keep_homopolymer"
    target.mkdir()
    run("keep_homopolymer", common + ["--runThreadN", "2", "--soloSplitseqUMIhomopolymer", "keep",
                                      "--outFileNamePrefix", str(target) + "/"])
    assert "[SPLIT effective] soloSplitseqUMIhomopolymer = keep\n" in (target / "Log.out").read_text()
    assert "[SPLIT effective] soloSplitseqUMIhomopolymer = remove\n" in (out / "default/Log.out").read_text()
    kept = dict(expected)
    kept[(cell_a, "PLUS")] += 1
    assert matrix(target / "Solo.out/GeneFull/raw") == kept
    metrics = dict(csv.reader((target / "Solo.out/Splitseq.metrics.tsv").open(), delimiter="\t"))
    default_metrics = results["default"]["metrics"]
    assert metrics["umi_homopolymer"] == "0" and metrics["umi_non_acgt"] == "1500", metrics
    assert int(metrics["barcode_exact"]) == int(default_metrics["barcode_exact"]) + 1500, metrics
    assert sum(int(metrics[key]) for key in exclusive) == int(metrics["reads_total"]), metrics
    # FixedEdit2: the kept homopolymer UMI also counts on a tie resolved after the full pass.
    target = out / "edit_bayes_keep"
    target.mkdir()
    run("edit_bayes_keep", bayes_args + ["--soloSplitseqUMIhomopolymer", "keep", "--outFileNamePrefix", str(target) + "/"])
    assert matrix(target / "Solo.out/GeneFull/raw") == {(cell_a, "PLUS"): 2, (cell_a, "MINUS"): 1}
    with (target / "Solo.out/Splitseq.metrics.tsv").open() as stream:
        counts = dict(csv.reader(stream, delimiter="\t"))
    assert [int(counts[k]) for k in ("reads_total", "barcode_exact", "barcode_corrected",
            "umi_homopolymer", "barcode_ambiguous")] == [21, 18, 2, 0, 1], counts
    run("invalid_umi_homopolymer", common + ["--soloSplitseqUMIhomopolymer", "drop",
        "--outFileNamePrefix", str(out / "invalid_umi_homopolymer_")], error="must be remove or keep")
    run("umi_homopolymer_without_mode", base + ["--readFilesIn", rna, cb, "--soloSplitseqUMIhomopolymer", "keep",
        "--outFileNamePrefix", str(out / "umi_homopolymer_without_mode_")],
        error="--soloSplitseqUMIhomopolymer requires --soloSplitseqMode Fixed or FixedEdit2")

    # One distinct gene per expected positive. Shared exons and two competing
    # exonic loci must add zero entries to the final unique-gene matrix.
    policy_reads = [rescue_chr[pos:pos + 50] for pos in (300, 500, 700, 900, 1560)] + [plus]
    policy_umis = [u1, u2, "GTAGCTACGA", "TACGTGAGCA", "CAGTAGCTGA", "ATAGAGCATA"]
    policy_records = [(seq, barcode(umi=umi), cell_a, umi) for seq, umi in zip(policy_reads, policy_umis)]
    policy_rna, policy_cb = fastqs("policy", policy_records)
    for label, feature, extra, genes, rescues in (
        ("policy_default", "GeneFull", [], ["PLUS", "NESTED", "EXON", "HOST"], (1, 1)),
        ("policy_release", "GeneFull", ["--soloCrMultimapRescue", "no"], ["PLUS"], None),
        ("policy_ex50", "GeneFull_Ex50pAS", [], ["PLUS", "NESTED", "EXON", "HOST"], (1, 1)),
        ("policy_exon_priority", "GeneFull_ExonOverIntron", [], ["PLUS", "NESTED", "EXON", "HOST"], (1, 1)),
    ):
        target = out / label
        target.mkdir()
        run(label, base + ["--readFilesIn", policy_rna, policy_cb] + split + extra +
            ["--soloFeatures", feature, "--soloCellFilter", "None", "--runThreadN", "1",
             "--outFileNamePrefix", str(target) + "/"])
        actual = matrix(target / "Solo.out" / feature / "raw")
        assert actual == {(cell_a, gene): 1 for gene in genes}, (label, actual)
        log = (target / "Log.final.out").read_text()
        if rescues:
            stats = {k.strip(): v.strip() for k, v in (line.split("|", 1) for line in log.splitlines() if "|" in line)}
            assert stats["Rescued by exonic winner (Phase 3)"] == str(rescues[0]), (label, stats)
            assert stats["Rescued by intronic fallback (Phase 3)"] == str(rescues[1]), (label, stats)
            assert stats["No rescue: multiple exonic loci"] == "1", (label, stats)
        else:
            assert "Multimap reads entering rescue block" not in log
        results[label] = {"counted_genes": sorted(genes)}

    # Exon-priority gene assignment is accepted and gives the same counts here.
    target = out / "ex50pas"
    target.mkdir()
    run("ex50pas", common + ["--runThreadN", "2", "--soloFeatures", "GeneFull_Ex50pAS", "--soloCellFilter", "None",
                             "--outFileNamePrefix", str(target) + "/"])
    assert matrix(target / "Solo.out/GeneFull_Ex50pAS/raw") == expected

    # Mode-off reference: the same accepted records, flattened to canonical CB+UMI.
    flat_rna, flat_cb = fastqs("flat", [r for r in records if r[2]], flat=True)
    ordinary = ["--soloType", "CB_UMI_Simple", "--soloCBwhitelist", "None", "--soloCBlen", "24",
                "--soloUMIstart", "25", "--soloUMIlen", "10", "--soloFeatures", "GeneFull",
                "--soloCellFilter", "None", "--runThreadN", "1"]
    target = out / "ordinary"
    target.mkdir()
    run("ordinary", base + ["--readFilesIn", flat_rna, flat_cb] + ordinary + ["--outFileNamePrefix", str(target) + "/"])
    assert matrix(target / "Solo.out/GeneFull/raw") == expected
    assert not (target / "Solo.out/Splitseq.metrics.tsv").exists()

    # Ordinary GEX must resolve the same genomic placements as split-pool GEX.
    flat_rna, flat_cb = fastqs("flat_policy", policy_records, flat=True)
    target = out / "ordinary_policy"
    target.mkdir()
    run("ordinary_policy", base + ["--readFilesIn", flat_rna, flat_cb] + ordinary +
        ["--soloCrGexFeature", "GeneFull", "--soloCrMultimapRescue", "yes", "--soloMultiMappers", "Unique",
         "--outFileNamePrefix", str(target) + "/"])
    assert matrix(target / "Solo.out/GeneFull/raw") == matrix(out / "policy_default/Solo.out/GeneFull/raw")

    empty_rna, empty_cb = fastqs("invalid", [invalid[1]])
    target = out / "empty"
    target.mkdir()
    run("empty", base + ["--readFilesIn", empty_rna, empty_cb] + split +
        ["--runThreadN", "1", "--outFileNamePrefix", str(target) + "/"])
    assert matrix(target / "Solo.out/GeneFull/raw") == {}
    assert matrix(target / "Solo.out/GeneFull/filtered") == {}

    # Internal routing: aliases, multiple wells per sample, an absent sample,
    # and an unassigned well. Preserve full CBs even when suffixes are identical.
    extra_wells = ["AACCGGTT", "TTGGCCAA", "AGCTAGCT"]
    demux_list = out / "demux_round1.tsv"
    demux_list.write_text(lists[0].read_text())
    with demux_list.open("a") as f:
        for well in extra_wells:
            f.write(well + "\n")
    sample_map = out / "samples.tsv"
    sample_map.write_text("round1_sequence\tsample\nACGTACGT\tS1\nTGCATGCA\tS1\n"
                          "AACCGGTT\tS1\nGCTAGCTA\tS2\nAGCTAGCT\tAbsent\n")
    extra_cells = [well + "GACTGACTCTAGCTAG" for well in extra_wells[:2]]
    demux_rows = [r for r in records if r[2]] + [
        (plus, barcode(first=w), c, u1) for w, c in zip(extra_wells, extra_cells)]
    # Different UMI depths plus a high-count unassigned cell expose an
    # aggregate median incorrectly computed from the pooled rank order.
    extra_umis = ["CCCAAACCCG", "GGGAAAGGGT", "TTTAAATTTG", "CCCGGGAAAC", "GGGTTTAAAC"]
    for cell, well in zip(extra_cells, extra_wells):
        demux_rows += [(plus, barcode(first=well, umi=u), cell, u) for u in extra_umis]
    demux_rna, demux_cb = fastqs("demux", demux_rows)
    demux_split = [demux_list if x == lists[0] else x for x in split]
    demux_args = base + ["--readFilesIn", demux_rna, demux_cb] + demux_split
    for label, opts in (("demux", []), ("demux_none", ["--soloCellFilter", "None"])):
        target = out / label
        target.mkdir()
        run(label, demux_args + ["--soloSplitseqSampleMap", sample_map, "--runThreadN", "2",
                                 "--outFileNamePrefix", str(target) + "/"] + opts)
        root = target / "Solo.out/GeneFull"
        pooled = matrix(root / "raw")
        assert pooled == expected | {(c, "PLUS"): 6 for c in extra_cells}
        groups = {"S1": {cell_a, extra_cells[0]}, "S2": {cell_b, cell_c}, "Absent": set(),
                  "unassigned": {extra_cells[1]}}
        all_counts = {}
        all_filtered = {}
        for sample, cells in groups.items():
            sample_root = root / "samples" / sample
            raw = matrix(sample_root / "raw")
            assert raw == {k: v for k, v in pooled.items() if k[0] in cells}
            assert not (all_counts.keys() & raw.keys())
            all_counts.update(raw)
            if sample == "unassigned" or label == "demux_none":
                assert not (sample_root / "filtered").exists()
            else:
                filtered = matrix(sample_root / "filtered")
                assert all(raw[k] == v for k, v in filtered.items())
                all_filtered.update(filtered)
        assert all_counts == pooled
        if label == "demux":
            assert all_filtered == matrix(root / "filtered")
            totals = {}
            for (cell, gene), n in all_filtered.items():
                totals[cell] = totals.get(cell, 0) + n
            summary = dict(csv.reader((root / "Summary.csv").open()))
            assert int(summary["Median UMI per Cell"]) == sorted(totals.values(), reverse=True)[len(totals) // 2]
        else:
            assert not (root / "filtered").exists()
        stats = list(csv.DictReader((root / "Sample.stats.tsv").open(), delimiter="\t"))
        assert sum(int(r["raw_umis"]) for r in stats) == sum(pooled.values())
        by_sample = {r["sample"]: r for r in stats}
        assert list(by_sample) == ["S1", "S2", "Absent", "unassigned"], list(by_sample)
        for sample, cells in groups.items():
            row = by_sample[sample]
            assert int(row["raw_barcodes"]) == int(row["counted_barcodes"]) == len(cells), row
            assert int(row["raw_umis"]) == sum(v for k, v in pooled.items() if k[0] in cells), row
            if label == "demux" and sample != "unassigned":
                called = (root / "samples" / sample / "filtered" / "barcodes.tsv").read_text().split()
                assert int(row["called_cells"]) == len(called), (row, called)
            else:
                assert int(row["called_cells"]) == 0, row
        if label == "demux":
            union = (root / "filtered" / "barcodes.tsv").read_text().split()
            summary = dict(csv.reader((root / "Summary.csv").open()))
            assert int(summary["Estimated Number of Cells"]) == len(union) == sum(
                int(r["called_cells"]) for r in stats), (summary, union)
            assert int(summary["UMIs in Cells"]) == sum(all_filtered.values()), summary
        results[label] = {"raw_umis": sum(pooled.values()), "samples": stats}
    # A sample with a single counted barcode still gets its own caller run.
    one_map = out / "samples_one_barcode.tsv"
    one_map.write_text("ACGTACGT\tS1\nTGCATGCA\tS1\nAACCGGTT\tSolo\nGCTAGCTA\tS2\n")
    target = out / "demux_one_barcode"
    target.mkdir()
    run("demux_one_barcode", demux_args + ["--soloSplitseqSampleMap", one_map, "--runThreadN", "2",
                                            "--outFileNamePrefix", str(target) + "/"])
    one_root = target / "Solo.out/GeneFull"
    one_stats = {r["sample"]: r for r in csv.DictReader((one_root / "Sample.stats.tsv").open(), delimiter="\t")}
    assert int(one_stats["Solo"]["counted_barcodes"]) == 1, one_stats
    solo_filtered = matrix(one_root / "samples/Solo/filtered")
    assert set(k[0] for k in solo_filtered) <= {extra_cells[0]}, solo_filtered
    assert int(one_stats["Solo"]["called_cells"]) == len(set(k[0] for k in solo_filtered)), one_stats
    # Independent complete single-sample processing must give identical raw and
    # default EmptyDrops calls. This detects accidental use of a pooled ambient.
    for name, cells in (("S1", {cell_a, extra_cells[0]}), ("S2", {cell_b, cell_c})):
        a, b = fastqs("separate_" + name, [r for r in demux_rows if r[2] in cells])
        target = out / ("separate_" + name)
        target.mkdir()
        run("separate_" + name, base + ["--readFilesIn", a, b] + demux_split +
            ["--runThreadN", "2", "--outFileNamePrefix", str(target) + "/"])
        for kind in ("raw", "filtered"):
            assert matrix(target / "Solo.out/GeneFull" / kind) == matrix(out / "demux/Solo.out/GeneFull/samples" / name / kind)
    for label, text, error in (
        ("alias_conflict", "ACGTACGT S1\nTGCATGCA S2\n", "conflicting sample assignments"),
        ("unsafe_sample", "ACGTACGT ../escape\n", "invalid or reserved"),
        ("unknown_well", "CCCCCCCC S1\n", "absent from round-1 allowlist"),
        ("case_collision", "ACGTACGT S1\nGCTAGCTA s1\n", "differ only by case"),
        ("reserved_case", "ACGTACGT Unassigned\n", "invalid or reserved"),
    ):
        bad_map = out / (label + ".tsv")
        bad_map.write_text(text)
        run(label, demux_args + ["--soloSplitseqSampleMap", bad_map,
            "--outFileNamePrefix", str(out / (label + "_"))], error=error)
    run("demux_unsupported_caller", demux_args + ["--soloSplitseqSampleMap", sample_map,
        "--soloCellFilter", "TopCells", "1", "--outFileNamePrefix", str(out / "badcaller_")],
        error="supports default libscrna")
    # Routing and read-through trimming were validated with the Hamming-1
    # decoder only; FixedEdit2 must reject them rather than run unvalidated.
    assert demux_split[:2] == ["--soloSplitseqMode", "Fixed"], demux_split[:2]
    edit2_args = base + ["--readFilesIn", demux_rna, demux_cb, "--soloSplitseqMode", "FixedEdit2"] + demux_split[2:]
    for label, argv, error in (
        ("edit2_sample_map", edit2_args + ["--soloSplitseqSampleMap", sample_map], "FixedEdit2 is not supported"),
        ("edit2_trim", edit2_args + ["--soloSplitseqTrimAdapter", "50_8"], "FixedEdit2 is not supported"),
        # An explicit value equal to the default still counts as given.
        ("edit2_trim_overlap", edit2_args + ["--soloSplitseqTrimMinOverlap", "21"], "FixedEdit2 is not supported"),
        ("fixed_overlap_only", demux_args + ["--soloSplitseqTrimMinOverlap", "21"],
         "requires --soloSplitseqTrimAdapter"),
        ("none_sample_map", base + ["--readFilesIn", demux_rna, demux_cb, "--soloSplitseqMode", "None",
                                    "--soloSplitseqSampleMap", sample_map], "requires --soloSplitseqMode Fixed"),
    ):
        run(label, argv + ["--outFileNamePrefix", str(out / (label + "_"))], error=error)

    for label, extra, error in (
        ("bad_cb_mode", ["--soloCBmatchWLtype", "1MM"], "conflicts with split-seq mode"),
        ("both_modes", ["--soloPipseqMode", "Illumina"], "mutually exclusive"),
        ("bad_layout", ["--soloSplitseqUMIposition", "10_10"], "must not overlap"),
        ("bam_unsupported", ["--outSAMtype", "BAM", "Unsorted"], "requires --outSAMtype None"),
        ("orphan", ["--soloSplitseqMode", "None"], "require --soloSplitseqMode Fixed"),
        ("fixed_posterior", ["--soloSplitseqMinPosterior", "0.9"], "requires --soloSplitseqMode FixedEdit2"),
    ):
        # STAR rejects repeated parameter assignments; replace the existing argument when overriding.
        argv = list(common)
        name = extra[0]
        if name in argv:
            start = argv.index(name)
            end = start + 1
            while end < len(argv) and not str(argv[end]).startswith("--"):
                end += 1
            del argv[start:end]
        run(label, argv + extra + ["--outFileNamePrefix", str(out / (label + "_"))], error=error)
    results["status"] = "PASS"
    results["star_sha256"] = hashlib.sha256(star.read_bytes()).hexdigest()
    results["input_sha256"] = {str(p.relative_to(out)): hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in [rna, cb, *lists, out / "genome.fa", out / "genes.gtf"]}
    (out / "RESULTS.json").write_text(json.dumps(results, indent=2) + "\n")
    print("PASS split-seq FASTQ decoding, sparse cell identity, UMI collapse, EmptyDrops and mode-off regression")


if __name__ == "__main__":
    main()
