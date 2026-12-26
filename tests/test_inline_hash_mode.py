#!/usr/bin/env python3
"""--soloInlineHashMode yes without Flex: same counts as the default path, or a refusal before mapping.

The mode used to need STAR_SOLO_NONFLEX_HASH_BRIDGE in the environment. Without
it STAR mapped every read and wrote no matrix. The test clears that variable,
then checks that setting it changes nothing.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import os
from pathlib import Path
import random
import subprocess
import tempfile

BRIDGE = "STAR_SOLO_NONFLEX_HASH_BRIDGE"
SUPPORTED = {
    "--soloType": ["CB_UMI_Simple"], "--soloCBlen": ["16"], "--soloUMIstart": ["17"], "--soloUMIlen": ["12"],
    "--soloBarcodeReadLength": ["0"], "--soloCBmatchWLtype": ["1MM_multi_Nbase_pseudocounts"],
    "--soloUMIfiltering": ["MultiGeneUMI_CR"], "--soloUMIdedup": ["1MM_CR"], "--soloMultiMappers": ["Unique"],
    "--soloCellFilter": ["TopCells", "3"], "--soloFeatures": ["Gene", "GeneFull"], "--soloStrand": ["Forward"],
    "--outSAMtype": ["None"],
}
# Changed options, and the words the message must contain.
REFUSED = {
    "bam": ({"--outSAMtype": ["BAM", "Unsorted"]}, "--outSAMtype"),
    "sorted_bam_tags": ({"--outSAMtype": ["BAM", "SortedByCoordinate"],
                         "--outSAMattributes": ["NH", "HI", "CB", "UB"]}, "--outSAMtype"),
    "multimappers": ({"--soloMultiMappers": ["Unique", "EM"]}, "--soloMultiMappers"),
    "umi_filtering": ({"--soloUMIfiltering": ["-"]}, "--soloUMIfiltering"),
    "umi_dedup": ({"--soloUMIfiltering": ["-"], "--soloUMIdedup": ["1MM_All"]}, "--soloUMI"),
    "junctions": ({"--soloFeatures": ["Gene", "SJ"]}, "--soloFeatures"),
    "long_umi": ({"--soloUMIlen": ["13"]}, "--soloUMIlen"),
    "no_whitelist": ({"--soloCBwhitelist": ["None"], "--soloCBmatchWLtype": ["Exact"]}, "--soloCBwhitelist"),
}


def fixture(out):
    """Two genes, three cells; barcode and UMI errors, PCR copies and a UMI shared by two genes."""
    rng = random.Random(20261225)
    genome = "".join(rng.choice("ACGT") for _ in range(6000))
    (out / "ref.fa").write_text(">chrTest\n" + genome + "\n")
    with (out / "ref.gtf").open("w") as stream:
        for gene, exons in {"A": ((1001, 1200), (1601, 1800)), "B": ((3001, 3400),)}.items():
            for start, end in exons:
                stream.write(f'chrTest\ttest\texon\t{start}\t{end}\t.\t+\t.\t'
                             f'gene_id "{gene}"; transcript_id "{gene}.1"; gene_name "{gene}";\n')
    cells = ["AAACCCTGTAAGCGCG", "AAACCCGCAACTAGAC", "AAACCATTCACCTGGG", "AAACCAAAGCATTGAT"]
    (out / "whitelist.txt").write_text("\n".join(cells) + "\n")
    places = [genome[1050:1125], genome[1170:1200] + genome[1600:1645], genome[1300:1375], genome[3100:3175]]
    reads = []
    for number, cell in enumerate(cells[:3]):
        for place in places:
            for _ in range(4 + number):
                umi = "".join(rng.choice("ACGT") for _ in range(12))
                reads += [(cell + umi, place)] * rng.randint(1, 4)
                reads.append((cell + umi[:-1] + ("A" if umi[-1] != "A" else "C"), place))  # UMI error
                reads.append(("T" + cell[1:] + umi, place))  # Barcode error
        shared = "ACGTTGCAAGTC"
        reads += [(cell + shared, places[0])] * 3 + [(cell + shared, places[3])]
    with gzip.open(out / "R1.gz", "wt") as r1, gzip.open(out / "R2.gz", "wt") as r2:
        for index, (barcode, cdna) in enumerate(reads):
            r1.write(f"@r{index}\n{barcode}A\n+\n{'I' * (len(barcode) + 1)}\n")
            r2.write(f"@r{index}\n{cdna}\n+\n{'I' * len(cdna)}\n")


def solo(star, out, name, changes, inline, bridge=None):
    run = out / name
    run.mkdir()
    options = {**SUPPORTED, "--soloCBwhitelist": [str(out / "whitelist.txt")], **changes}
    command = [str(star), "--genomeDir", str(out / "index"), "--runThreadN", "2",
               "--readFilesIn", str(out / "R2.gz"), str(out / "R1.gz"), "--readFilesCommand", "zcat",
               "--outFileNamePrefix", f"{run}/", "--soloInlineHashMode", inline]
    for option, values in options.items():
        command += [option, *values]
    env = {key: value for key, value in os.environ.items() if key != BRIDGE}
    if bridge is not None:
        env[BRIDGE] = bridge
    result = subprocess.run(command, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return run, result.returncode, result.stdout


def complex_barcode(umi_length):
    return {"--soloType": ["CB_UMI_Complex"], "--soloCBposition": ["0_0_0_15"],
            "--soloUMIposition": [f"0_16_0_{15 + umi_length}"], "--soloCBmatchWLtype": ["1MM"]}


def matrices(run):
    return {str(path.relative_to(run)): path.read_bytes()
            for path in sorted(run.glob("Solo.out/*/*/*")) if path.is_file() and path.suffix in (".mtx", ".tsv")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("star", type=Path, nargs="?", default=Path(os.environ.get("STAR_BIN", "core/legacy/source/STAR")))
    parser.add_argument("--outdir", type=Path)
    parser.add_argument("--report", action="store_true", help="Print what each run did without checking it")
    args = parser.parse_args()
    if args.outdir:
        check(args.star.resolve(), args.outdir, args.report)
    else:
        with tempfile.TemporaryDirectory(prefix="star-inline-hash-") as directory:
            check(args.star.resolve(), Path(directory), args.report)


def check(star, out, report):
    (out / "index").mkdir(parents=True)
    fixture(out)
    subprocess.run([str(star), "--runMode", "genomeGenerate", "--genomeDir", str(out / "index"),
                    "--outFileNamePrefix", f"{out}/index/", "--genomeFastaFiles", str(out / "ref.fa"),
                    "--sjdbGTFfile", str(out / "ref.gtf"), "--genomeSAindexNbases", "3", "--genomeChrBinNbits", "10",
                    "--sjdbOverhang", "74", "--runThreadN", "1"], check=True, stdout=subprocess.DEVNULL)

    velocyto = {"--soloFeatures": ["Gene", "GeneFull", "Velocyto"]}
    jobs = {"default": ({}, "no", None), "inline": ({}, "yes", None), "inline_env": ({}, "yes", "1"),
            "velocyto_default": (velocyto, "no", None), "velocyto_inline": (velocyto, "yes", None),
            **{f"refuse_{name}": (changes, "yes", None) for name, (changes, _) in REFUSED.items()},
            "refuse_env_long_umi": (REFUSED["long_umi"][0], "yes", "1"),
            "complex_default": (complex_barcode(12), "no", None), "complex_inline": (complex_barcode(12), "yes", None),
            "complex_long_umi": (complex_barcode(13), "yes", None)}
    with ThreadPoolExecutor(4) as pool:
        results = dict(zip(jobs, pool.map(lambda item: solo(star, out, item[0], *item[1]), jobs.items())))

    if report:
        for name, (run, code, text) in results.items():
            mapped = "mapped reads" if (run / "Log.progress.out").exists() and "finished mapping" in text else "did not map"
            print(f"{name}: exit {code}, {mapped}, {len(matrices(run))} matrix files; "
                  f"{next((line for line in text.splitlines() if 'EXITING' in line or 'ERROR' in line), '')[:150]}")
        return

    for name in ("default", "inline", "inline_env", "velocyto_default", "velocyto_inline"):
        assert results[name][1] == 0, (name, results[name][2][-2000:])
    expected = matrices(results["default"][0])
    assert {"Solo.out/Gene/raw/matrix.mtx", "Solo.out/GeneFull/raw/matrix.mtx",
            "Solo.out/GeneFull/filtered/matrix.mtx"} <= set(expected), sorted(expected)
    assert len(expected["Solo.out/GeneFull/raw/matrix.mtx"].splitlines()) > 5
    assert matrices(results["inline"][0]) == expected
    assert matrices(results["inline_env"][0]) == expected
    print("PASS: counts equal the default path, with and without the old environment variable")
    expected = matrices(results["velocyto_default"][0])
    assert "Solo.out/Velocyto/raw/spliced.mtx" in expected, sorted(expected)
    assert matrices(results["velocyto_inline"][0]) == expected
    print("PASS: Velocyto beside Gene and GeneFull")
    for name, (_, words) in {**REFUSED, "env_long_umi": REFUSED["long_umi"]}.items():
        run, code, text = results[f"refuse_{name}"]
        assert code != 0, (name, text[-2000:])
        assert "--soloInlineHashMode yes" in text and words in text and "SOLUTION" in text, (name, text[-2000:])
        assert "started mapping" not in text and not matrices(run), (name, text[-2000:])
    print(f"PASS: {len(REFUSED) + 1} unsupported combinations refused before mapping")
    _, code, text = results["complex_long_umi"]  # Length known only from the reads
    assert code != 0 and "--soloUMIlen" in text and not matrices(results["complex_long_umi"][0]), text[-2000:]
    assert matrices(results["complex_inline"][0]) == matrices(results["complex_default"][0])
    print("PASS: complex barcodes counted, and long complex UMIs refused")


if __name__ == "__main__":
    main()
