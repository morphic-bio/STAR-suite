#!/usr/bin/env python3
"""Check the PIP RNA gene policies, and the --soloPipseqGeneEnd rules, with isolated, hand-labeled reads."""
import argparse
import csv
import random
import subprocess
from pathlib import Path
from typing import NamedTuple

from compare_flex_hash_screen_mex import read_mex


NO_GENE = "reads_no_unique_gene"
MULTIMAPPED = "reads_multimapped"
COUNTED = "reads_counted"
CELL = "ACGTACGTGACTGCCTAGCATGCATGCA"
BARCODE_READ = "ACGTACGTATGGACTGCGAGCTAGCATCGAGTGCATGCA" + "ACT"


class Case(NamedTuple):
    name: str
    reads: tuple
    gene_full: str
    exon_priority: str   # GeneFull_Ex50pAS with --soloPipseqGeneEnd Reject
    fragments: int = 1
    body20: str = None   # GeneFull_Ex50pAS with the default, Body20; None: as exon_priority
    exon50: str = None   # GeneFull_Ex50pAS with --soloPipseqGeneEnd Exon50; None: as exon_priority
    flags: tuple = ()    # extra STAR options for every run of the case

    def outcome(self, policy):
        value = {"GeneFull": self.gene_full, "Reject": self.exon_priority,
                 "Body20": self.body20, "Exon50": self.exon50}[policy]
        return self.exon_priority if value is None else value


def write_reference(out):
    rng = random.Random(1742)
    # The first 10,000 bases are those of the original fixture; the genes
    # after them test --soloPipseqGeneEnd.
    genome = list("".join(rng.choices("ACGT", k=12500)))
    genome[6200:6202] = "GT"
    genome[6398:6400] = "AG"
    genome[9100:9220] = genome[8400:8520]
    genome = "".join(genome)
    (out / "genome.fa").write_text(">chrPip\n" + genome + "\n")

    # All coordinates in this test are zero-based, half-open. Each gene has
    # one plus-strand transcript. FOCUS and HOST span every exon-threshold read.
    exons = {
        "OUTER": [(400, 600), (2200, 2400)], "INNER": [(950, 1120)],
        "HOST": [(2600, 2700), (4200, 4300)], "FOCUS": [(3300, 3600), (3850, 3950)],
        "END": [(5000, 5100), (5310, 5320)], "SPLICE": [(6000, 6200), (6400, 6600)],
        "SHARED_A": [(7500, 7800)], "SHARED_B": [(7500, 7800)],
        "COPY_A": [(8400, 8520)], "COPY_B": [(9100, 9220)],
        # Gene-end rules: one exon per gene unless stated.
        "TAIL": [(10000, 10350)], "LEAD": [(10500, 10600)],
        "NEAR_A": [(10700, 10800)], "NEAR_B": [(10820, 10900)],
        "SOLO": [(11000, 11100)],
    }
    transcripts = [(gene, gene + ".1", "+", blocks) for gene, blocks in exons.items()]
    transcripts += [
        ("ANTI", "ANTI.1", "-", [(11150, 11300)]),
        # TWO spans 11500-11650, but no transcript covers 11550-11600.
        ("TWO", "TWO.1", "+", [(11500, 11550)]), ("TWO", "TWO.2", "+", [(11600, 11650)]),
        # The exons of MULTI's two transcripts overlap: 11850-11950 is in both.
        ("MULTI", "MULTI.1", "+", [(11800, 11950)]), ("MULTI", "MULTI.2", "+", [(11850, 11950)]),
    ]
    with (out / "genes.gtf").open("w") as gtf:
        for gene, transcript, strand, blocks in transcripts:
            for start, end in blocks:
                gtf.write(f'chrPip\tfixture\texon\t{start + 1}\t{end}\t.\t{strand}\t.\t'
                          f'gene_id "{gene}"; transcript_id "{transcript}"; gene_name "{gene}";\n')
    return genome


def cases(genome):
    def read(start):
        return genome[start:start + 100]

    # The three junction reads occupy one BI. Two share a 5' coordinate;
    # the third starts one base earlier, so the group has two fragments.
    def reverse(sequence):
        return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]

    junction = genome[6150:6200] + genome[6400:6450]
    shifted = genome[6149:6200] + genome[6400:6449]
    antisense = reverse(read(5000))
    clip = ("--clip3pNbases", "30")
    return [
        Case("nested_exon", (read(1000),), NO_GENE, "INNER"),
        Case("outer_intron", (read(1500),), "OUTER", "OUTER"),
        Case("exonic_49", (read(3551),), NO_GENE, NO_GENE),
        Case("exonic_50", (read(3550),), NO_GENE, NO_GENE),
        Case("exonic_51", (read(3549),), NO_GENE, "FOCUS"),
        # Each read crosses the END gene boundary. At most ten bases are
        # exonic; 19, 20 or 21 bases overlap its gene body.
        Case("gene_body_19", (read(5301),), "END", NO_GENE),
        Case("gene_body_20", (read(5300),), "END", NO_GENE, body20="END"),
        Case("gene_body_21", (read(5299),), "END", NO_GENE, body20="END"),
        # The read length counts the clipped bases: 130 bases, 20% is 26.
        Case("clipped_gene_body_25", (read(5295) + "A" * 30,), "END", NO_GENE, flags=clip),
        Case("clipped_gene_body_26", (read(5294) + "A" * 30,), "END", NO_GENE, body20="END", flags=clip),
        Case("antisense", (antisense,), NO_GENE, NO_GENE),
        Case("splice", (junction, junction, shifted), "SPLICE", "SPLICE", fragments=2),
        Case("shared_exon", (read(7550),), NO_GENE, NO_GENE),
        Case("two_genomic_placements", (read(8410),), MULTIMAPPED, MULTIMAPPED),
        # Past the 3' end of TAIL with 49, 50 or 51 exonic bases.
        Case("tail_exon_49", (read(10301),), "TAIL", NO_GENE, body20="TAIL"),
        Case("tail_exon_50", (read(10300),), "TAIL", NO_GENE, body20="TAIL", exon50="TAIL"),
        Case("tail_exon_51", (read(10299),), "TAIL", NO_GENE, body20="TAIL", exon50="TAIL"),
        Case("tail_antisense", (reverse(read(10300)),), NO_GENE, NO_GENE),
        Case("five_prime_end", (read(10450),), "LEAD", NO_GENE, body20="LEAD", exon50="LEAD"),
        # 40 bases in each of two same-strand genes.
        Case("two_gene_bodies", (read(10760),), NO_GENE, NO_GENE),
        # 40 bases in SOLO and 10 in ANTI on the other strand: GeneFull counts
        # same-strand genes only; the gene-end rules allow no other gene.
        Case("opposite_strand_neighbor", (read(11060),), "SOLO", NO_GENE),
        # Inside the TWO gene body, in neither transcript: no gene end is crossed.
        Case("between_transcripts", (read(11520),), "TWO", NO_GENE),
        # 45 bases in the exons of both MULTI transcripts count once.
        Case("overlapping_transcripts", (read(11905),), "MULTI", NO_GENE, body20="MULTI"),
    ]


def run_star(command, target):
    with (target / "stdout.log").open("w") as log:
        result = subprocess.run(command + ["--outFileNamePrefix", str(target) + "/"],
                                stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"STAR exited {result.returncode} in {target}: "
                           + (target / "stdout.log").read_text()[-2000:])


def check_counts(solo, case, outcome, policy=None):
    with (solo / "Pipseq.metrics.tsv").open() as stream:
        metrics = dict(csv.reader(stream, delimiter="\t"))
    if policy is None:
        assert "gene_end_policy" not in metrics and "reads_counted_gene_end" not in metrics, solo
    else:
        by_rule = outcome not in (NO_GENE, MULTIMAPPED) and case.exon_priority == NO_GENE
        assert metrics["gene_end_policy"] == policy, (solo, metrics["gene_end_policy"])
        assert int(metrics["reads_counted_gene_end"]) == (len(case.reads) if by_rule else 0), solo
    with (solo / "Pipseq.groups.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    _, barcodes, matrix = read_mex(solo / "raw")

    accepted = outcome not in (NO_GENE, MULTIMAPPED)
    reason = COUNTED if accepted else outcome
    n = len(case.reads)
    assert int(metrics["reads_total"]) == int(metrics["barcode_exact"]) == n, solo
    for key in (COUNTED, NO_GENE, MULTIMAPPED, "reads_rejected_barcode", "reads_rejected_bi", "reads_unmapped"):
        assert int(metrics[key]) == (n if key == reason else 0), (solo, key, metrics[key], reason)

    expected_rows = []
    expected_matrix = {}
    if accepted:
        expected_rows.append({"barcode": CELL, "gene_id": outcome, "reads": str(n),
                              "occupied_bins": "1", "unique_bi_imi": str(case.fragments),
                              "estimated_transcripts": "1"})
        expected_matrix[(outcome, CELL)] = 1
    assert rows == expected_rows, (solo, rows, expected_rows)
    assert barcodes == ([CELL] if accepted else []), (solo, barcodes)
    assert matrix == expected_matrix, (solo, matrix, expected_matrix)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--star", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    star = args.star.resolve()
    genome = write_reference(out)
    index = out / "index"
    index.mkdir()
    run_star([star, "--runMode", "genomeGenerate", "--genomeDir", index, "--genomeFastaFiles", out / "genome.fa",
              "--sjdbGTFfile", out / "genes.gtf", "--sjdbOverhang", "99", "--genomeSAindexNbases", "3",
              "--genomeChrBinNbits", "12", "--runThreadN", "1"], index)

    tiers = []
    for number, sequence in enumerate(("ACGTACGT", "GACTGC", "CTAGCA", "TGCATGCA"), 1):
        path = out / f"tier{number}.tsv"
        path.write_text(sequence + "\n")
        tiers.append(path)
    base = [star, "--genomeDir", index, "--soloPipseqMode", "Illumina", "--soloPipseqWhitelist", *tiers,
            "--soloStrand", "Forward", "--soloPipseqTrim", "None", "--soloCellFilter", "None",
            "--outSAMtype", "None", "--runThreadN", "1", "--alignEndsType", "EndToEnd", "--outFilterMismatchNmax", "0"]
    probes = cases(genome)
    for case in probes:
        source = out / case.name
        source.mkdir()
        cdna, barcode = source / "cDNA.fastq", source / "barcode.fastq"
        for path, reads in ((cdna, case.reads), (barcode, [BARCODE_READ] * len(case.reads))):
            with path.open("w") as fastq:
                for i, sequence in enumerate(reads):
                    fastq.write(f"@{case.name}_{i}\n{sequence}\n+\n{'I' * len(sequence)}\n")
        for policy in ("GeneFull", "Reject", "Body20", "Exon50"):
            target = source / policy
            target.mkdir()
            feature = "GeneFull" if policy == "GeneFull" else "GeneFull_Ex50pAS"
            # Omit --soloFeatures for the bare CLI and --soloPipseqGeneEnd for
            # Body20. This also pins both defaults, and that the gene-end
            # default does nothing with GeneFull.
            flags = [] if feature == "GeneFull" else ["--soloFeatures", feature]
            if policy in ("Reject", "Exon50"):
                flags += ["--soloPipseqGeneEnd", policy]
            run_star(base + ["--readFilesIn", cdna, barcode] + flags + list(case.flags), target)
            check_counts(target / "Solo.out" / feature, case, case.outcome(policy),
                         policy if policy in ("Body20", "Exon50") else None)

    # Settings the rule does not accept.
    sample = out / probes[0].name
    reads = ["--readFilesIn", sample / "cDNA.fastq", sample / "barcode.fastq"]
    refusals = [
        (["--soloPipseqGeneEnd", "Body20"], "requires --soloFeatures GeneFull_Ex50pAS"),
        (["--soloFeatures", "GeneFull", "--soloPipseqGeneEnd", "Exon50"], "requires --soloFeatures GeneFull_Ex50pAS"),
        (["--soloFeatures", "GeneFull_Ex50pAS", "--soloPipseqGeneEnd", "Body25"], "must be Body20, Exon50 or Reject"),
    ]
    for number, (flags, message) in enumerate(refusals):
        target = out / f"refused_{number}"
        target.mkdir()
        try:
            run_star(base + reads + flags, target)
        except RuntimeError as error:
            assert message in str(error), (flags, str(error)[-400:])
        else:
            raise AssertionError(f"STAR accepted {flags}")
    target = out / "refused_without_pip"
    target.mkdir()
    try:
        run_star([star, "--genomeDir", index, "--readFilesIn", sample / "cDNA.fastq", "--outSAMtype", "None",
                  "--soloPipseqGeneEnd", "Exon50"], target)
    except RuntimeError as error:
        assert "require --soloPipseqMode Illumina" in str(error), str(error)[-400:]
    else:
        raise AssertionError("STAR accepted --soloPipseqGeneEnd without PIP mode")
    print(f"PASS: {len(probes)} PIP gene-assignment cases under four policies; {len(refusals) + 1} refused settings")


if __name__ == "__main__":
    main()
