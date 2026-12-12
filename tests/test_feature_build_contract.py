"""Check guide CI paths, feature aliases, header dependencies and failing tests."""
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
FEATURES = ROOT / "core/features"


def plan(root, *args):
    return subprocess.check_output(["make", "-n", "-j4", *args], cwd=root, text=True)


def paths():
    required = {"scripts/count_pipseq_guides.py", "scripts/count_splitseq_guides.py",
                "scripts/guide_outputs.py", "scripts/a375_feature_sweep.sh",
                "scripts/test_cr_multi.sh", "tools/feature_barcodes/assignbarcodes_mex_stub.py"}
    patterns = []
    for name in ("pr", "dev-release", "master"):
        workflow = (ROOT / f".github/workflows/ci-{name}.yml").read_text()
        block = workflow.split("    paths:\n", 1)[1].split("\n\n", 1)[0]
        selected = {line.strip().removeprefix("- ").strip('"') for line in block.splitlines()}
        assert required <= selected, (name, required - selected)
        patterns.append(selected)
    assert patterns[0] == patterns[1] == patterns[2]


def check():
    paths()
    for names in [["process-features-tools", "feature-barcodes-tools"], ["feature-barcodes-tools"]]:
        calls = [line for line in plan(ROOT, *names).splitlines() if line.endswith("process_features tools")]
        assert len(calls) == 1, calls
    pf = FEATURES / "process_features"
    for header, obj in [("mex_writer", "mex_writer"), ("call_features", "call_features")]:
        commands = plan(pf, "-W", f"src/../include/{header}.h", "call_features", "lib-integrated")
        for term in (f"-o {obj}.o", "-o call_features ", "libprocess_features_integrated.a"):
            assert term in commands, commands
    legacy = plan(FEATURES / "feature_barcodes", "-W", "src/../include/barcode_match.h", "assignBarcodes")
    assert "-o assignBarcodes.o" in legacy and "-o assignBarcodes " in legacy, legacy
    for module in (pf, FEATURES / "feature_barcodes"):
        commands = plan(module, "-W", "src/../include/../../feature_packed.h",
                        "-W", "../feature_packed.h", "assignBarcodes", "demux_fastq", "demux_bam")
        for term in ("-o feature_packed.o", "-o assignBarcodes.o", "-o assignBarcodes ",
                     "-o demux_fastq ", "-o demux_bam "):
            assert term in commands, commands
        for helper in ("memory", "heatmap", "queue"):
            source = FEATURES / "feature_helpers" / helper
            assert (module / "include" / (helper + ".h")).samefile(source.with_suffix(".h"))
            assert (module / "src" / (helper + ".c")).samefile(source.with_suffix(".c"))
            deps = (module / (helper + ".d")).read_text()
            assert f"src/{helper}.c" in deps and "include/common.h" in deps, deps
            commands = plan(module, "-W", f"include/{helper}.h", "assignBarcodes")
            assert f"-o {helper}.o" in commands and "-o assignBarcodes " in commands, commands
    commands = plan(pf, "-W", "src/../include/pf_mex_input.h", "lib-integrated")
    for source in ("pf_api", "call_features", "mex_10x"):
        assert f"-o {source}.o" in commands, commands
    with tempfile.TemporaryDirectory(dir=pf / "tests") as tmp:
        fail = Path(tmp) / "intentional_failure"
        fail.write_text("#!/bin/sh\necho failed-as-planned\nexit 73\n")
        fail.chmod(0o755)
        result = subprocess.run(["make", "test-native", f"NATIVE_TESTS={fail.relative_to(pf)}"],
                                cwd=pf, text=True, capture_output=True)
        assert result.returncode != 0 and "failed-as-planned" in result.stdout, result


if __name__ == "__main__":
    check()
    print("PASS: guide CI paths, feature tool dependencies and test failure propagation")
