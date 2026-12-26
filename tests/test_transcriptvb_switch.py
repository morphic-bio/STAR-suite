#!/usr/bin/env python3
"""Check a STAR Suite host library built with TRANSCRIPTVB=no.

    make -C core/legacy/source TRANSCRIPTVB=no libstar_suite
    tests/test_transcriptvb_switch.py core/legacy/source/libstar_suite.a \
        [--star core/legacy/source/STAR]

The link list libstar_suite.link is read from beside the archive. --star also
checks the refusals of a STAR executable built with the same setting.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile

REMOVED_OBJECTS = (
    "TranscriptQuantEC.o", "TranscriptVBSidecar.o",
    "LibFormatDetection.o", "TranscriptQuantOutput.o",
    # libem members other than slam_snp_em.o
    "ec_loader.o", "em_engine.o", "vb_engine.o", "alignment_filter.o",
    "ec_builder.o", "extended_pruning.o", "alignment_model.o", "gc_bias.o",
    "effective_length.o", "effective_length_wrapper.o", "fld_accumulator.o",
)

# Defined or referenced symbols of the removed code. The bare type name
# libem::Transcriptome stays in the signatures of the mapping classes as a
# pointer that is never set, so only its members are listed.
REMOVED_SYMBOLS = re.compile(
    r"TranscriptQuantEC::|transcript_vb_sidecar::|LibFormatDetector::|"
    r"\bwriteQuant(SF|GeneSF|GeneSFTximport)\(|\bwriteTranscriptVB|"
    r"\b(parseLibFormat|formatName|run_vb|run_em|load_ec)\(|"
    r"\bcompute\w*EffectiveLengths\w*\(|"
    r"libem::(Transcriptome::|AlignmentModel|EffectiveLength)|"
    r"\b(FLDAccumulator|GCFragModel|ECBuilder)::"
)

REFUSED = (
    ["--quantMode", "TranscriptVB"],
    ["--quantMode", "GeneCounts", "TranscriptVB"],
    ["--defaultVbem", "yes"],
    ["--quantVBSidecarOut", "shard.bin"],
    ["--quantVBSidecarIn", "shard.bin"],
    ["--quantVBSidecarRoundTrip", "1"],
    ["--quantVBSidecarOnly", "1"],
    ["--slamDumpWeightsMode", "vbGene"],
)

MESSAGE = "built without bulk transcript quantification"


def output(command):
    return subprocess.check_output(command, universal_newlines=True)


def check_archive(archive):
    failures = []
    members = output(["ar", "t", archive]).split()
    failures += ["archive holds " + m for m in members if m in REMOVED_OBJECTS]
    if "slam_snp_em.o" not in members:
        failures.append("archive lacks slam_snp_em.o")

    symbols = output(["nm", "-C", archive]).splitlines()
    found = sorted({line.strip() for line in symbols if REMOVED_SYMBOLS.search(line)})
    failures += ["symbol of removed code: " + line for line in found]
    if not any(" T " in line and "SlamSnpEM::" in line for line in symbols):
        failures.append("archive does not define SlamSnpEM")

    linkfile = os.path.join(os.path.dirname(os.path.abspath(archive)), "libstar_suite.link")
    with open(linkfile) as handle:
        words = handle.read().split()
    failures += ["link list names " + w for w in words if os.path.basename(w) == "libem.a"]
    return failures


def check_star(star):
    failures = []
    star = os.path.abspath(star)
    for options in REFUSED:
        work = tempfile.mkdtemp(prefix="transcriptvb_switch_")
        try:
            run = subprocess.run(
                [star, "--genomeDir", work, "--readFilesIn", os.devnull] + options,
                cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                universal_newlines=True, timeout=60)
        finally:
            shutil.rmtree(work, ignore_errors=True)
        if run.returncode == 0 or MESSAGE not in run.stdout:
            failures.append("not refused: %s (status %d)\n%s"
                            % (" ".join(options), run.returncode, run.stdout[-600:]))
    return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("archive", help="libstar_suite.a built with TRANSCRIPTVB=no")
    parser.add_argument("--star", help="STAR executable built with TRANSCRIPTVB=no")
    args = parser.parse_args()

    failures = check_archive(args.archive)
    if args.star:
        failures += check_star(args.star)
    for failure in failures:
        print("FAIL: " + failure)
    if not failures:
        print("PASS")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
