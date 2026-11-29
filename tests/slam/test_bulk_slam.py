"""Run ordinary bulk STAR on synthetic strand, genotype, mask and calibration fixtures."""
import argparse
import csv
import gzip
import random
import re
import shutil
import subprocess
import tempfile
from pathlib import Path


def run(directory, argv, success=True):
    directory.mkdir()
    with (directory / "console.log").open("w") as out:
        proc = subprocess.run(list(map(str, argv)), cwd=directory, stdout=out, stderr=subprocess.STDOUT)
    assert (proc.returncode == 0) == success, (directory, (directory / "console.log").read_text(errors="replace")[-1500:])


def table(directory):
    with (directory / "SlamQuant.out").open() as f:
        return {row["Gene"]: row for row in csv.DictReader(f, delimiter="\t")}


def counts(directory):
    return {g: tuple(float(row[k]) for k in ("ReadCount", "Conversions", "Coverage"))
            for g, row in table(directory).items()}


def fastq(path, reads):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt") as f:
        for name, seq in reads:
            f.write(f"@{name}\n{seq}\n+\n{'I'*len(seq)}\n")


def reverse(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def check_deep_pileup(star, root, genome):
    deep = root/"deep"
    deep.mkdir()
    seq = genome[1080:1180]
    first, second = [i for i,base in enumerate(seq) if base == "T" and 20 < i < 80][:2]
    depth, first_alt, second_alt = 140000, 70000, 12000
    reads = deep/"control.fq"
    def records():
        for i in range(depth):
            bases = list(seq)
            if i < first_alt: bases[first] = "C"
            if i < second_alt: bases[second] = "C"
            yield f"deep{i}", "".join(bases)
    fastq(reads,records())
    fofn = deep/"control.fofn"
    fofn.write_text(str(reads)+"\n")
    base = [star,"--genomeDir",root/"index","--runThreadN",2,"--outSAMtype","None","--slamQuantMode",1]
    for model in ("binom","em"):
        bed, summary = deep/(model+".bed.gz"), deep/(model+".tsv")
        run(deep/model,[*base,"--readFilesIn",root/"reads.fq","--slamSnpMaskBuildFastqs",fofn,
            "--slamSnpMaskOnly",1,"--slamSnpMaskModel",model,"--slamSnpMaskBedOut",bed,
            "--slamSnpMaskSummaryOut",summary,"--slamSnpMaskMinTcRatio",.1,"--slamSnpMaskKMode","conv"])
        rows = {int(row[1]):row for line in gzip.open(bed,"rt") if not line.startswith("#")
                for row in [line.strip().split("\t")]}
        assert rows[1080+first][5:8] == ["140000","70000","0.500000"], rows
        if model == "binom": assert 1080+second not in rows
        metrics = dict(line.rstrip().split("\t") for line in summary.read_text().splitlines())
        assert metrics["coverage_overflow_count"] == "0"
    d = deep/"detected"
    run(d,[*base,"--readFilesIn",reads,"--slamSnpDetect",1,"--slamSnpDetectFrac",.1])
    assert counts(d)["plus_sense"] == (depth,second_alt,depth*(seq.count("T")-1))
    print("PASS deep binomial, EM and two-pass masking at 140,000 observations")


def check_per_file_by_sjout(star, root, genome):
    # Each lane is below the support threshold. Together the reads support one
    # junction. Each has a second, contiguous exonic alignment with weight 1/2.
    paths = [root/f"junction-lane-{i}.fq" for i in range(2)]
    held = []
    for lane, path in enumerate(paths):
        records = []
        for j in range(8):
            left = 46 + lane*4 + j
            seq = genome[1111-left:1111] + genome[1191:1191+100-left]
            assert seq[left+4] == "T"
            if j < 5:
                seq = seq[:left+4] + "C" + seq[left+5:]
            records.append((f"junction{lane}_{j}", seq))
            held.append((lane, left))
        # Unspliced calibrators have a clean profile in lane 0 and a 5' artifact in lane 1.
        for j in range(300):
            start = 6500 + j % 250
            seq = genome[start:start+100]
            if lane and j % 3:
                seq = seq[:9].replace("T", "C") + seq[9:]
            records.append((f"cal{lane}_{j}", seq))
        records.append((f"unmapped{lane}", "N"*100))
        fastq(path, records)

    options = [star, "--genomeDir", root/"index", "--runThreadN", 2, "--slamQuantMode", 1,
               "--readFilesIn", ",".join(map(str, paths)), "--outSAMtype", "SAM", "--readFilesCommand", "cat",
               "--outReadsUnmapped", "Fastx", "--outFilterType", "BySJout", "--outSJfilterReads", "All",
               "--outSJfilterCountUniqueMin", 12, 12, 12, 12, "--outSJfilterCountTotalMin", 12, 12, 12, 12]
    def check_junction(directory):
        junctions = (directory/"SJ.out.tab").read_text().splitlines()
        assert any(row.split("\t")[1:8] == ["1112", "1191", "1", "1", "0", "0", "16"] for row in junctions)
        sam = (directory/"Aligned.out.sam").read_text().splitlines()
        assert sum(row.startswith("junction") for row in sam) == 32
        with (directory/"Unmapped.out.mate1").open() as um:
            names = sorted(line.split()[0] for line in um if line.startswith("@"))
        assert names == ["@unmapped0", "@unmapped1"], (directory, names)
        assert re.search(r"Number of input reads \|\s+618\b", (directory/"Log.final.out").read_text())

    for detect in (False, True):
        expected = None
        for scope in ("first", "per-file"):
            directory = root/f"junction-{scope}-{int(detect)}"
            run(directory, [*options, "--trimScope", scope, "--slamSnpDetect", int(detect), "--slamSnpDetectFrac", .3])
            check_junction(directory)
            observed = counts(directory)
            if expected is None:
                expected = observed
            assert observed == expected, (directory, observed, expected)
            assert observed["sj_copy"] == (8, 0 if detect else 5, 167 if detect else 175)

    directory = root/"junction-lane-trims"
    run(directory, [*options, "--trimScope", "per-file", "--autoTrim", "variance",
                    "--autoTrimMinReads", 10])
    check_junction(directory)
    trims = [(int(left), int(right)) for left, right in
             re.findall(r"mapping phase for file \d+ with trim5p_m1=(\d+) trim3p_m1=(\d+)",
                        (directory/"Log.out").read_text())]
    assert len(trims) == 2 and trims[0][0] == 0 and trims[1][0] > 0, trims
    trials = 0
    for lane, left in held:
        ref = genome[1111-left:1111] + genome[1191:1191+100-left]
        start, end = trims[lane]
        trials += ref[start:100-end].count("T") / 2
    assert counts(directory)["sj_copy"] == (8, 5, trials), (trims, trials, counts(directory))

    # A mask built from control lanes must count the reads held for stage two.
    # Here only held reads cover the planted site in the exonic copy.
    fofn = root/"junction-control.fofn"
    fofn.write_text("".join(f"{path}\n" for path in paths))
    outbed = root/"junction-control.bed.gz"
    directory = root/"junction-mask-build"
    run(directory, [*options, "--slamSnpMaskBuildFastqs", fofn, "--slamSnpMaskBedOut", outbed,
                    "--slamSnpMaskKMode", "conv", "--slamSnpMaskMinCov", 10, "--slamSnpMaskMinAlt", 3,
                    "--slamSnpMaskMinMapQ", 0, "--slamSnpMaskMinBaseQ", 0, "--slamSnpMaskMode", "position"])
    check_junction(directory)
    rows = [line.rstrip().split("\t") for line in gzip.open(outbed, "rt") if not line.startswith("#")]
    site = 7200 + 75 + 4
    assert [row[1:7] for row in rows] == [[str(site), str(site+1), "T", "C", "16", "10"]], rows
    assert counts(directory)["sj_copy"] == (8, 0, 167), counts(directory)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("star", type=Path)
    parser.add_argument("directory", type=Path, nargs="?",
                        help="fresh output directory; without it the test uses a scratch directory "
                             "that it removes after a pass and keeps after a failure")
    parser.add_argument("--requant", type=Path)
    parser.add_argument("--memcheck", action="store_true")
    parser.add_argument("--deep", action="store_true", help="exercise both mask callers at 140,000-fold depth")
    args = parser.parse_args()
    star = args.star.resolve()
    scratch = None
    if args.directory is None:
        scratch = Path(tempfile.mkdtemp(prefix="star-slam-bulk."))
        args.directory = scratch/"bulk"
        print(f"Bulk SLAM regression scratch outputs in {args.directory}", flush=True)
    root = args.directory.resolve()
    root.mkdir()
    index = root / "index"
    index.mkdir()
    genome = "".join(random.Random(13132).choices("ACGT", k=8000))
    # Two splice flanks, an indel flank and a clipped end have known genomic Ts.
    bases = list(genome)
    for pos in [6098, 6302, 6325, 6598, 6625, 6722, 6745]:
        bases[pos] = "T"
    bases[6100:6102] = "GT"
    bases[6298:6300] = "AG"
    # An exonic copy of this novel splice lets one held alignment contribute to a gene.
    bases[7200:7350] = bases[1036:1111] + bases[1191:1266]
    genome = "".join(bases)
    (root/"ref.fa").write_text(">chrToy\n"+genome+"\n")
    genes, reads, truth, sites = [], [], {}, {}
    for i, (strand, orient) in enumerate([("+","sense"), ("+","anti"), ("-","sense"), ("-","anti")]):
        start = 1000 + i*1000
        gene = ("plus_" if strand == "+" else "minus_")+orient
        genes.append((start, strand, gene))
        seq = genome[start+80:start+180]
        ref, alt = ("T","C") if strand == "+" else ("A","G")
        off = seq.index(ref, 25, 75)
        sites[gene] = start+80+off
        for j in range(12):
            r = seq[:off]+alt+seq[off+1:] if j<8 else seq
            if (strand == "-") != (orient == "anti"):
                r = reverse(r)
            reads.append((f"{gene}_{j}",r))
        truth[gene] = (12, 8, 12*seq.count(ref))
    genes.extend([(5000,"+","overlap_plus"),(5000,"-","overlap_minus")])
    gtf = root/"genes.gtf"
    gtf.write_text("".join(f'chrToy\ttest\texon\t{s+1}\t{s+300}\t.\t{d}\t.\tgene_id "{g}"; '
                           f'transcript_id "t{g}"; gene_name "{g}"; gene_type "protein_coding";\n'
                           for s,d,g in genes))
    with gtf.open("a") as annotations:
        for start,end,gene in [(6000,6100,"splice"),(6300,6400,"splice"),(6500,6900,"indel"),(7100,7450,"sj_copy")]:
            annotations.write(f'chrToy\ttest\texon\t{start+1}\t{end}\t.\t+\t.\tgene_id "{gene}"; '
                              f'transcript_id "t{gene}"; gene_name "{gene}"; gene_type "protein_coding";\n')
    run(root/"generate", [star,"--runMode","genomeGenerate","--genomeDir",index,"--genomeFastaFiles",
                          root/"ref.fa","--sjdbGTFfile",gtf,"--sjdbOverhang",99,"--genomeSAindexNbases",5,
                          "--genomeChrBinNbits",10,"--runThreadN",1])
    fq = root/"reads.fq"
    fastq(fq, reads)
    base = [star,"--genomeDir",index,"--runThreadN",1,"--outSAMtype","None","--slamQuantMode",1,
            "--slamCbOut",1,"--outSAMattrRGline","ID:main"]
    def align(label, options=(), files=(fq,), success=True):
        d = root/label
        run(d, [*base,"--readFilesIn",*files,*options], success)
        return d

    for mode in ("Sense", "Antisense", "Unspecific"):
        extra = ["--slamDumpBinary", root/"all.bin"] if mode == "Unspecific" else []
        result = align(mode, ["--slamStrandness",mode,*extra])
        expected = {g: val for g,val in truth.items() if mode == "Unspecific" or
                    g.endswith("_sense" if mode=="Sense" else "_anti")}
        assert counts(result) == expected, (mode,counts(result),expected)

    # A single-cell run assigns genes on either strand, so the SLAM strand filter
    # acts per gene. The debug tables must show each gene it removed.
    barcodes = root/"barcodes.fq"
    fastq(barcodes, [(name, "ACGTACGTTTGGCCAA") for name, _ in reads])
    listed = root/"debug-genes.txt"
    listed.write_text("".join(gene+"\n" for gene in truth))
    d = align("debug-strand", ["--slamStrandness","Sense","--soloType","CB_UMI_Simple","--soloCBwhitelist","None",
                               "--soloCBstart",1,"--soloCBlen",8,"--soloUMIstart",9,"--soloUMIlen",8,
                               "--soloStrand","Unstranded","--soloFeatures","Gene","--slamDebugGeneList",listed],
              (fq, barcodes))
    assert counts(d) == {g: val for g,val in truth.items() if g.endswith("_sense")}, counts(d)
    with (d/"SlamQuant.debug.gene.tsv").open() as f:
        drops = {row["Gene"]: int(row["DropsStrandness"]) for row in csv.DictReader(f, delimiter="\t")}
    assert drops == {g: 0 if g.endswith("_sense") else 12 for g in truth}, drops
    with (d/"SlamQuant.debug.reads.tsv").open() as f:
        logged = [(row["Gene"], row["Status"], row["OppositeStrand"]) for row in csv.DictReader(f, delimiter="\t")]
    for gene in truth:
        expected = (gene, "PASS", "0") if gene.endswith("_sense") else (gene, "DROP_STRANDNESS", "1")
        assert logged.count(expected) == 12 and sum(row[0] == gene for row in logged) == 12, (gene, logged)

    qc = align("overdisp", ["--slamVbOverdisp", 1, "--slamVbOverdispPhi", 50, "--slamQcReport", "report"])
    for ext in ("json", "html"):
        assert not (root/"Sense"/f"-.slam_qc.{ext}").exists()
        assert (qc/f"report.slam_qc.{ext}").stat().st_size > 0
    if args.memcheck:
        d = root/"memcheck"
        run(d, ["valgrind","--tool=memcheck","--error-exitcode=99","--leak-check=no","--track-origins=yes",
                "--log-file="+str(d/"memcheck.log"),*base,"--readFilesIn",fq])
        assert counts(d) == truth
    bed = root/"mask.bed"
    site = sites["plus_sense"]
    bed.write_text(f"chrToy\t{site}\t{site+1}\n")
    options = ["--slamSnpMaskIn",bed]
    position = align("position", [*options,"--slamSnpMaskMode","position"])
    masked = dict(truth, plus_sense=(12,0,264))
    assert counts(position) == masked
    assert counts(align("fragment", options)) == {g:v for g,v in truth.items() if g != "plus_sense"}
    if args.requant:
        replay = root/"replay"
        run(replay,[args.requant.resolve(),"--dump",root/"all.bin","--out","./",*options,
                    "--slamSnpMaskMode","position","--slamCbOut",1])
        assert table(replay) == table(position)
        for name in ("SlamQuant.cB.tsv","SlamQuant.out.transitions.tsv"):
            assert (replay/name).read_bytes() == (position/name).read_bytes(), name

    # Discovery needs every lane, including reference-matching and zero-conversion reads.
    all_sites = root/"discovered.bed"
    all_sites.write_text("".join(f"chrToy\t{pos}\t{pos+1}\n" for pos in sorted(sites.values())))
    supplied = ["--slamSnpMaskIn",all_sites,"--slamSnpMaskMode","position"]
    internal = ["--slamSnpDetect",1,"--slamSnpDetectFrac",.3]
    lane_paths = [root/"lane-a.fq", root/"lane-b.fq"]
    for i,path in enumerate(lane_paths):
        fastq(path,reads[i::2])
    lanes = (",".join(map(str,lane_paths)),)
    outputs = ("SlamQuant.out","SlamQuant.cB.tsv","SlamQuant.grandslam.tsv","SlamQuant.out.transitions.tsv")
    for scope in ("first","per-file"):
        common = [star,"--genomeDir",index,"--slamQuantMode",1,"--slamCbOut",1,
                  "--readFilesIn",*lanes,"--trimScope",scope,"--runThreadN",2,"--outSAMtype","SAM"]
        d, ref = root/("detected-"+scope), root/("supplied-"+scope)
        run(d,[*common,*internal])
        run(ref,[*common,*supplied])
        assert counts(d)["plus_sense"] == (12,0,264)
        for name in outputs:
            assert (d/name).read_bytes() == (ref/name).read_bytes(), (scope,name)
        sam = lambda directory: sorted(row for row in (directory/"Aligned.out.sam").read_text().splitlines()
                                       if not row.startswith("@"))
        assert len(sam(d)) == len(reads) and sam(d) == sam(ref)
        assert "snp_blacklist=4" in (d/"Log.out").read_text()
    limited = align("detected-all-masked",[*internal,"--slamMinCallableLength",100])
    assert not counts(limited)
    empty = align("detected-no-calls",["--slamSnpDetect",1,"--slamSnpDetectFrac",.9])
    assert counts(empty) == truth

    vcf = root/"sites.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=chrToy,length=8000>\n"
                   '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tone\ttwo\n"
                   f"chrToy\t{site+1}\t.\tT\tA,C\t60\tPASS\t.\tGT\t0/1\t0/2\n")
    for sample, expected in [("one",truth),("two",masked)]:
        d = align("gt-"+sample,["--slamSnpMaskVcfIn",vcf,"--slamSnpMaskVcfSample",sample,
                  "--slamSnpMaskVcfAlleles","conversion","--slamSnpMaskMode","position"])
        assert counts(d) == expected

    blank = [(f"blank{i}",genome[1080:1180]) for i in range(12)]
    for label, control, baseq, mapq, reader in [
            ("blank",blank,0,0,[]), ("compressed",blank,0,0,[]), ("command",blank,0,0,["--readFilesCommand","cat"]),
            ("variants",reads,0,0,[]), ("bq",reads,60,0,[]), ("mq",reads,0,30,[])]:
        ctrl = root/(label+(".fq.gz" if label=="compressed" else ".fq"))
        fastq(ctrl,control)
        fofn = root/(label+".fofn")
        fofn.write_text(str(ctrl)+"\n")
        outbed = root/(label+".bed.gz")
        d = align("build-"+label,["--slamSnpMaskBuildFastqs",fofn,"--slamSnpMaskBedOut",outbed,
                  "--slamSnpMaskMinCov",10,"--slamSnpMaskMinAlt",3,"--slamSnpMaskKMode","conv",
                  "--slamSnpMaskMinBaseQ",baseq,"--slamSnpMaskMinMapQ",mapq,
                  "--outSAMmapqUnique",20,*reader])
        rows = [line.rstrip().split("\t") for line in gzip.open(outbed,"rt") if not line.startswith("#")]
        if label == "variants":
            assert {int(r[1]) for r in rows} == set(sites.values()), rows
            for row in rows:
                ref = genome[int(row[1])]
                assert row[3:5] == [ref,{"A":"G","T":"C"}[ref]], row
        else:
            assert not rows and counts(d) == truth, (label,rows)

    # Verify the three artifact boundaries with each filter toggled independently.
    for kind, positions, sequence, flag in [
        ("splice", [6098,6302,6325], genome[6050:6100]+genome[6300:6350], "--slamSnpMaskJunctionFlank"),
        ("insert", [6598,6625], genome[6550:6600]+"CCC"+genome[6600:6650], "--slamSnpMaskIndelFlank"),
        ("softclip", [6722,6745], "N"*16+genome[6720:6800], "--slamSnpMaskIndelFlank")]:
        offsets = {"splice":[48,52,75],"insert":[48,78],"softclip":[18,41]}[kind]
        mutated = list(sequence)
        for off in offsets:
            assert mutated[off]=="T"
            mutated[off]="C"
        records = [(f"{kind}{i}", "".join(mutated) if i<8 else sequence) for i in range(12)]
        control = root/(kind+".fq")
        fastq(control, records)
        fofn = root/(kind+".fofn")
        fofn.write_text(str(control)+"\n")
        for flank in (0,6):
            outbed = root/f"{kind}-{flank}.bed.gz"
            align(f"{kind}-{flank}",["--slamSnpMaskBuildFastqs",fofn,"--slamSnpMaskBedOut",outbed,
                  "--slamSnpMaskOnly",1,"--slamSnpMaskKMode","conv","--slamSnpMaskMinCov",6,
                  "--slamSnpMaskMinAlt",3,flag,flank])
            got = {int(row.split("\t")[1]) for row in gzip.open(outbed,"rt") if not row.startswith("#")}
            assert got == set(positions if flank==0 else positions[-1:]), (kind,flank,got)

    # A single overlapping mate pair supports one conversion on each strand.
    seq = genome[5080:5180]
    mut = list(seq)
    for base_,alt in [("T","C"),("A","G")]:
        mut[seq.index(base_,35,65)] = alt
    mut = "".join(mut)
    r1,r2 = root/"pair1.fq",root/"pair2.fq"
    fastq(r1,[("pair",mut[:80])])
    fastq(r2,[("pair",reverse(mut[20:]))])
    ctrl1,ctrl2 = root/"ctrl1.fq",root/"ctrl2.fq"
    blankseq = genome[1080:1180]
    off = blankseq.index("T",80)
    labeled = blankseq[:off]+"C"+blankseq[off+1:]
    fastq(ctrl1,[(f"ctrl{i}",labeled[:80]) for i in range(12)])
    fastq(ctrl2,[(f"ctrl{i}",reverse(labeled[20:])) for i in range(12)])
    for reader,opts in [("direct",[]),("cat",["--readFilesCommand","cat"])]:
        dump = ["--slamDumpBinary",root/"overlap.bin"] if args.requant and reader=="direct" else []
        d = align("pe-"+reader,["--trimSource",ctrl1,"--trimSourceMate2",ctrl2,
                  "--slamErrorRateFromBlank",1,*dump,*opts],(r1,r2))
        assert counts(d) == {"overlap_plus":(1,1,seq.count("T")),"overlap_minus":(1,1,seq.count("A"))}, counts(d)
        assert "t_total=276 tc_total=12 " in (d/"Log.out").read_text()
        if dump:
            replay = root/"overlap-replay"
            run(replay, [args.requant.resolve(),"--dump",root/"overlap.bin","--out","./","--slamCbOut",1])
            for name in ("SlamQuant.out","SlamQuant.cB.tsv","SlamQuant.out.transitions.tsv"):
                assert (replay/name).read_bytes() == (d/name).read_bytes(), name

    # Overlapping mates share one call per genomic position, including opposite-strand genes.
    overlap_files = (root/"overlap-R1.fq",root/"overlap-R2.fq")
    for mate,path in enumerate(overlap_files):
        records = []
        for i in range(12):
            fragment = mut if i < 8 else seq
            records.append((f"pair{i}", fragment[:80] if mate == 0 else reverse(fragment[20:])))
        fastq(path,records)
    overlap_bed = root/"overlap.bed"
    overlap_bed.write_text("".join(f"chrToy\t{pos}\t{pos+1}\n" for pos in
                           (5080+seq.index(b,35,65) for b in ("T","A"))))
    detected_pair = align("detect-overlap",internal,overlap_files)
    supplied_pair = align("supply-overlap",["--slamSnpMaskIn",overlap_bed,
                                          "--slamSnpMaskMode","position"],overlap_files)
    assert counts(detected_pair) == {"overlap_plus":(12,0,12*(seq.count("T")-1)),
                                     "overlap_minus":(12,0,12*(seq.count("A")-1))}
    for name in outputs:
        assert (detected_pair/name).read_bytes() == (supplied_pair/name).read_bytes(), name

    # Only high-quality R1 supports the SNP. R2 calls reference at low quality.
    off = sites["plus_sense"]-1080
    labeled = blankseq[:off]+"C"+blankseq[off+1:]
    fastq(ctrl1,[(f"ctrl{i}",labeled[:80]) for i in range(12)])
    with ctrl2.open("w") as out:
        for i in range(12):
            quality = list("I"*80)
            quality[99-off] = "!"
            out.write(f"@ctrl{i}\n{reverse(blankseq[20:])}\n+\n{''.join(quality)}\n")
    pairs = root/"pairs.fofn"
    pairs.write_text(f"{ctrl1}\t{ctrl2}\n")
    for cutoff in (0,20):
        outbed = root/f"paired-{cutoff}.bed.gz"
        opts = ["--slamSnpMaskBuildFastqs",pairs,"--slamSnpMaskBedOut",outbed,
                "--slamSnpMaskOnly",1,"--slamSnpMaskMinCov",8,"--slamSnpMaskKMode","conv",
                "--slamSnpMaskMinBaseQ",cutoff]
        if args.memcheck and cutoff == 20:
            d = root/"paired-20"
            run(d, ["valgrind","--error-exitcode=99","--leak-check=no","--track-origins=yes",
                    "--log-file="+str(d/"memcheck.log"),*base,"--readFilesIn",fq,*opts])
        else:
            align(f"paired-{cutoff}", opts)
        rows = [r for r in gzip.open(outbed,"rt") if not r.startswith("#")]
        assert len(rows) == int(cutoff==20), (cutoff,rows)
        if rows: assert rows[0].split("\t")[5:7] == ["12","12"]
    align("missing-r2",["--trimSource",r1],(r1,r2),False)

    seq = genome[1080:1180]
    late = seq.index("T",70,90)
    wide = seq[:late]+"C"+seq[late+1:]
    records = [(f"wide{i}",wide) for i in range(11)]+[("short",seq[:50])]
    for order,rs in [("first",records[::-1]),("last",records)]:
        path = root/(order+".fq")
        fastq(path,rs)
        d = align("length-"+order,["--slamErrorRateFromBlank",1,"--slamCompatTrim3p",1],(path,))
        expected = 11*seq[:-1].count("T")+seq[:49].count("T")
        assert f"t_total={expected} tc_total=11 " in (d/"Log.out").read_text()
    lanes = ",".join(str(root/(name+".fq")) for name in ("first","last"))
    per_file = align("per-file", ["--trimScope","per-file","--slamErrorRateFromBlank",1,
                                "--slamCompatTrim3p",1], (lanes,))
    assert (per_file/"Log.out").read_text().count(f"t_total={expected} tc_total=11 ") == 2
    dump = root / "blank.bin"
    d = align("weak-auto", ["--slamConvRateMode", "auto", "--slamDumpBinary", dump], (root/"blank.fq",))
    assert "status=unavailable estimate=NA used=NA" in (d/"Log.out").read_text()
    assert counts(d) == {"plus_sense": (12, 0, 276)}
    assert all(row[k] == "NA" for row in table(d).values() for k in ("NTR", "MAP", "Sigma", "LogLikelihood"))
    with (d/"SlamQuant.grandslam.tsv").open() as f:
        row, = csv.DictReader(f, delimiter="\t")
        for name in ("0.05 quantile", "Mean", "MAP", "0.95 quantile", "alpha", "beta"):
            assert next(v for k, v in row.items() if k.endswith(" " + name)) == "NA"
    debugged = align("weak-auto-debug", ["--slamConvRateMode", "auto", "--slamDebugGeneList", listed],
                     (root/"blank.fq",))
    with (debugged/"SlamQuant.debug.gene.tsv").open() as f:
        fitted = {row["Gene"]: row["NTR"] for row in csv.DictReader(f, delimiter="\t")}
    assert fitted["plus_sense"] == "NA", fitted
    if args.requant:
        replay = root/"weak-auto-replay"
        requant = [args.requant.resolve(), "--dump", dump, "--out", "./"]
        run(replay, [*requant, "--convRate", "auto", "--slamQcReport", "-"])
        assert not list(replay.glob("-.slam_qc.*"))
        assert table(replay) == table(d)
        # The dump holds no usable rate. Replay without one must say so and still write the counts.
        stored = root/"weak-stored-replay"
        run(stored, requant)
        message = (stored/"console.log").read_text()
        assert "stores no conversion rate" in message and "--convRate" in message, message
        assert table(stored) == table(d)
        bad = root/"bad-mask-mode"
        run(bad, [*requant, "--slamSnpMaskMode", "invalid-unit"], success=False)
        message = (bad/"console.log").read_text()
        assert all(word in message for word in ("--slamSnpMaskMode", "invalid-unit", "fragment", "position"))
    rng = random.Random(84193)
    for rate in (.03, .11):
        records = []
        for gene,new_fraction in [(0,.25),(1,.8)]:
            template = genome[1080+gene*1000:1180+gene*1000]
            for i in range(2400):
                p = rate if rng.random() < new_fraction else .001
                labeled = "".join("C" if b=="T" and rng.random()<p else b for b in template)
                records.append((f"sample{gene}_{i}",labeled))
        input_path = root/f"labeled-{rate}.fq"
        fastq(input_path,records)
        d = align("rate-"+str(rate),["--slamConvRateMode","auto","--outFilterMismatchNmax",20,
                  "--outFilterMismatchNoverReadLmax",.20],(input_path,))
        log=(d/"Log.out").read_text()
        report=next(line for line in log.splitlines() if "SLAM conversion_rate" in line)
        assert "status=identified" in report and abs(float(report.split("used=")[1])-rate)<.008,report
        rows=table(d)
        assert abs(float(rows["plus_sense"]["NTR"])-.25)<.12 and abs(float(rows["plus_anti"]["NTR"])-.8)<.12, rows
    batch = root/"batch"
    rates = (.03, .11)
    inputs = ",".join(str(root/f"labeled-{r}.fq") for r in rates)
    # Each sample needs its own estimates even when both share a STAR process.
    run(batch, [star,"--genomeDir",index,"--runThreadN",1,"--outSAMtype","None",
                "--slamQuantMode",1,"--slamConvRateMode","auto","--batchMode",1,
                "--readFilesIn",inputs,"--outFileNamePrefix",str(batch)+"/",
                "--outFilterMismatchNmax",20,"--outFilterMismatchNoverReadLmax",.20])
    for rate in rates:
        name = f"labeled-{rate}"
        batched = batch/"counts"/name/(name+".SlamQuant.out")
        assert batched.read_bytes() == (root/f"rate-{rate}"/"SlamQuant.out").read_bytes()
    # The second sample covers the first sample's SNP with reference reads only.
    batch = root/"batch-detect"
    run(batch, [star,"--genomeDir",index,"--runThreadN",2,"--outSAMtype","None",
                "--slamQuantMode",1,*internal,"--batchMode",1,"--readFilesCommand","cat",
                "--readFilesIn",f"{fq},{root/'blank.fq'}","--outFileNamePrefix",str(batch)+"/"])
    for name in ("reads","blank"):
        path = batch/"counts"/name/(name+".SlamQuant.out")
        with path.open() as f:
            row = next(row for row in csv.DictReader(f,delimiter="\t") if row["Gene"] == "plus_sense")
        assert (float(row["Coverage"]),float(row["Conversions"])) == (264 if name=="reads" else 276,0)
    check_per_file_by_sjout(star, root, genome)
    if args.deep:
        check_deep_pileup(star,root,genome)
    print("PASS bulk strands, paired overlaps, two-pass SNP masks, controls, trim windows and sample-specific rates")
    if scratch is not None:
        shutil.rmtree(scratch)


if __name__ == "__main__":
    main()
