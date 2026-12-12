// Synthetic file-format and failure checks. Run in a fresh temporary directory.
#include "SlamDump.h"
#include "input/CbqWriter.h"
#include <cassert>
#include <iostream>

static void setVersion(const std::string& name, uint32_t version) {
    std::fstream file(name, std::ios::binary | std::ios::in | std::ios::out);
    file.seekp(8);
    file.write(reinterpret_cast<const char*>(&version), sizeof(version));
    file.close();
    assert(file.good());
}

static bool encode(const std::string& path) {
    star::input::CbqWriter writer;
    std::string error;
    return writer.open(path, 1, 0, 1048576, &error)
        && writer.add_record({{"pair0", "ACCTGATT", "IIIIIIII"}}, &error)
        && writer.finish(&error);
}

int main() {
    assert(encode("library.cbq"));
    assert(!encode("/dev/full"));
    std::string error;
    SlamDumpMetadata meta, output;
    meta.geneIds = {"G"};
    meta.geneNames = {"Gene"};
    SlamBufferedRead read{};
    read.readName = "R";
    read.readLength0 = 1;
    read.weight = 1.0;
    read.geneIds.push_back(0);
    SlamReadBuffer buffer(1);
    buffer.addRead(std::move(read));
    std::vector<const SlamReadBuffer*> source{&buffer};
    std::vector<SlamBufferedRead> reads;
    for (uint32_t version : {1, 2, 3}) {
        meta.version = version;
        assert(writeSlamDump("dump", meta, source, 0, &error));
        assert(readSlamDump("dump", &output, &reads, &error));
        assert(output.version == version && reads.size() == 1 && reads.front().readName == "R");
    }
    SlamDumpPartWriter part("part", 0, nullptr, &error);
    assert(part.writeRead(reads.front(), &error));
    part.close();
    assert(part.ok());
    std::vector<SlamDumpPartInfo> parts{{part.path(), part.written()}};
    assert(mergeSlamDumpParts("merged", meta, parts, &error));
    assert(readSlamDump("merged", &output, &reads, &error) && reads.size() == 1);
    assert(writeSlamWeights("weights", meta, source, 0, nullptr, &error));
    assert(writeSlamWeightsFromDump("dump", "replayed", nullptr, &error));
    SlamWeightMetadata weights;
    std::vector<SlamWeightRecord> records;
    for (const auto path : {"weights", "replayed"}) {
        assert(readSlamWeights(path, &weights, &records, &error));
        assert(records.size() == 1 && records.front().weight == 1.0);
    }
    assert(!writeSlamDump("/dev/full", meta, source, 0, &error));
    assert(!writeSlamWeights("/dev/full", meta, source, 0, nullptr, &error));
    assert(!writeSlamWeightsFromDump("dump", "/dev/full", nullptr, &error));
    assert(!mergeSlamDumpParts("/dev/full", meta, parts, &error));
    SlamDumpPartWriter bad("/dev/full", 0, nullptr, &error);
    bad.writeRead(reads.front(), &error);
    bad.close();
    assert(!bad.ok());
    for (uint32_t version : {0, 99}) {
        setVersion("dump", version);
        setVersion("weights", version);
        assert(!readSlamDump("dump", &output, &reads, &error));
        assert(!writeSlamWeightsFromDump("dump", "invalid", nullptr, &error));
        assert(!readSlamWeights("weights", &weights, &records, &error));
    }
    std::cout << "PASS: SLAM and CBQ library integrity\n";
}
