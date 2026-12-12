"""Check the installed include paths and linked object owners after a clean host build."""
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
CORE = ROOT / "core/legacy/source"
FLEX = ROOT / "flex/source"
LIB = FLEX / "libflex"
SCRNA = ROOT / "core/features/libscrna"
INC = SCRNA / "include"
STAGES = ("OrdMagStage", "EmptyDropsMultinomial", "EmptyDropsCRSampler", "OccupancyGuard")


def members(archive):
    return subprocess.check_output(["ar", "t", archive], text=True).splitlines()


def check():
    host = members(CORE / "libstar_suite.a")
    flex = members(LIB / "libflex.a")
    scrna = members(SCRNA / "libscrna.a")
    for name in ("CrMultimapRescuePolicy", "SoloFeature_flexfilter", "CbqWriter", "SlamDump"):
        assert host.count(name + ".o") == 1, name
    for suffix in ("Assign", "Config", "Process", "Merge", "MexStub"):
        assert host.count("PfMulti" + suffix + ".o") == 1, suffix
        assert "CrMulti" + suffix + ".o" not in host
        for ext in (".cpp", ".h"):
            assert not (CORE / ("CrMulti" + suffix + ext)).exists()
    for name in STAGES:
        obj = name + ".o"
        assert scrna.count(obj) == 1 and obj not in flex and obj not in host, name
        assert (LIB / (name + ".cpp")).samefile(SCRNA / "src" / (name + ".cpp"))
    for name in (*STAGES, "CRLogProb", "SampleMatrixData"):
        assert (LIB / (name + ".h")).samefile(INC / (name + ".h"))
    for name in ("pcg_extras.hpp", "pcg_random.hpp", "pcg_uint128.hpp"):
        assert (LIB / name).samefile(INC / name)
    for directory in (CORE, FLEX):
        assert (directory / "SimpleGoodTuring/sgt.h").samefile(INC / "SimpleGoodTuring/sgt.h")
    for directory in (FLEX, ROOT / "core/features/vbem/source", ROOT / "core/features/yremove_bam/source"):
        assert (directory / "SoloFeature_flexfilter.cpp").samefile(CORE / "SoloFeature_flexfilter.cpp")
        assert (directory / "libflex/EmptyDropsMultinomial.cpp").samefile(SCRNA / "src/EmptyDropsMultinomial.cpp")

    # Check the standalone and core header search orders in separate translation units.
    includes = "".join(f'#include "{name}.h"\n#include "libscrna/{name}.h"\n'
                       for name in ("SampleMatrixData", *STAGES, "CRLogProb"))
    for first, second in ((LIB, INC), (INC, LIB)):
        subprocess.run(["g++", "-std=c++11", "-fsyntax-only", "-I", first, "-I", second,
                        "-x", "c++", "-"], input=includes, text=True, check=True)


if __name__ == "__main__":
    check()
    print("PASS: shared cell-calling headers, library ownership and active PfMulti objects")
