// Synthetic file-format and failure checks. Run in a fresh temporary directory.
#include "SlamDump.h"
#include "input/CbqWriter.h"
#include <cassert>
#include <iostream>
#include <iterator>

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


static std::string bytes(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    assert(in.good());
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

static void checkCbqPairs() {
    using namespace star::input;
    std::string error;
    CbqWriter writer;
    assert(writer.open("empty.cbq", 1, 0, 64, &error));
    assert(writer.finish(&error));
    assert(writer.open("library-pairs.cbq", 2, 3, 90, &error));
    assert(!writer.add_record({}, &error));
    assert(!writer.add_record({{"x", "A", "I"}, {"y", "G", ""}}, &error));
    std::ofstream first("one.fq"), second("two.fq");
    for (size_t n : {1, 31, 32, 33, 65}) {
        const auto id = "@name" + std::to_string(n);
        const std::string seq = std::string(n - 1, 'A') + "N";
        const std::string qual(n, 'I');
        first << "@" << id << "/1 a\n" << seq << "\n+\n" << qual << "\n";
        second << "@" << id << "/2 b\nGCT\n+\n###\n";
        // Both owning API prefixes strip one marker. The payload keeps its own '@'.
        assert(writer.add_record({{"@" + id + "/1 a", seq, qual},
                                  {">" + id + "/2 b", "GCT", "###"}}, &error));
    }
    assert(writer.finish(&error));
}

static void checkSlamParity() {
    std::string error;
    SlamDumpMetadata meta;
    meta.geneIds = {"g0", "g1", "g2"};
    meta.geneNames = {"first"};
    meta.chrNames = {"one", "two"};
    meta.chrStart = {42};
    meta.weightMode = 1;
    meta.phi = 0.25;
    meta.priorAlpha = 2;
    meta.priorBeta = 3;
    SlamReadBuffer a(3), b(3);
    auto add = [](SlamReadBuffer& buf, const char* name, uint32_t file, std::vector<uint32_t> genes) {
        SlamBufferedRead read{};
        read.readName = name;
        read.fileIndex = file;
        read.geneIds = std::move(genes);
        read.weight = 0.125;
        read.readLength0 = 4;
        read.isIntronic = true;
        read.mixedStrands = true;
        read.positions.push_back({2, 57, 1, 2, 35, false, true});
        assert(buf.addRead(std::move(read)));
    };
    add(a, "repeat", 0, {0, 1, 99});
    add(a, "zero", 0, {});
    add(a, "repeat", 1, {0});
    add(b, "repeat", 0, {2});
    add(b, "zero", 0, {99});
    add(b, "repeat", 0, {1});
    const std::vector<const SlamReadBuffer*> buffers{nullptr, &a, nullptr, &b};
    const std::vector<double> posterior{1, 2, 5};
    std::vector<double> weights;
    assert(!buildVbGeneWeights(buffers, posterior, 0, nullptr, &error));
    assert(buildVbGeneWeights({}, posterior, 0, &weights, &error) && weights.empty());
    std::vector<SlamDumpPartInfo> parts;
    for (const auto* buf : {&a, &b}) {
        SlamDumpPartWriter part("part" + std::to_string(parts.size()), 0, nullptr, &error);
        for (const auto& read : buf->reads()) assert(part.writeRead(read, &error));
        part.close();
        assert(part.ok());
        parts.push_back({part.path(), part.written()});
    }
    for (uint32_t v : {1, 2, 3}) {
        meta.version = v;
        const auto name = "dump-v" + std::to_string(v);
        assert(writeSlamDump(name, meta, buffers, 0, &error));
        assert(mergeSlamDumpParts("merged", meta, parts, &error));
        assert(bytes(name) == bytes("merged"));
    }
    meta.version = 1;
    meta.allowedGenes = {1, 0, 1}; // automatically promotes v1 to v2
    assert(mergeSlamDumpParts("merged", meta, parts, &error));
    for (unsigned limit : {0, 5, 2}) {
        assert(buildVbGeneWeights(buffers, posterior, limit, &weights, &error));
        if (!limit) assert(weights == std::vector<double>({0.3, 0.5, 1, 0.5, 0.5, 0.2}));
        if (limit == 5) assert(weights == std::vector<double>({0.375, 0.5, 1, 0.625, 0.5}));
        if (limit == 2) assert(weights == std::vector<double>({1, 1}));
        assert(writeSlamDump("direct", meta, buffers, limit, &error));
        if (!limit) assert(bytes("direct") == bytes("merged"));
        std::vector<SlamBufferedRead> reads;
        SlamDumpMetadata decoded;
        assert(readSlamDump("direct", &decoded, &reads, &error));
        assert(decoded.version == 2 && decoded.allowedGenes == meta.allowedGenes);
        assert(decoded.geneNames[1] == "g1" && decoded.chrStart[1] == 0);
        assert(reads.size() == weights.size());
        for (bool vb : {false, true}) {
            const auto name = std::string(vb ? "vb-" : "plain-") + std::to_string(limit);
            assert(writeSlamWeights(name, meta, buffers, limit, vb ? &weights : nullptr, &error));
            assert(writeSlamWeightsFromDump("direct", "replay", vb ? &posterior : nullptr, &error));
            assert(bytes(name) == bytes("replay"));
            SlamWeightMetadata header;
            std::vector<SlamWeightRecord> records;
            assert(readSlamWeights(name, &header, &records, &error));
            assert(header.weightMode == 1 && header.flags == 7 && records.size() == weights.size());
            for (size_t i = 0; i < records.size(); ++i) {
                assert(records[i].weight == (vb ? weights[i] : 0.125));
                const auto key = computeSlamWeightKey(reads[i]);
                assert(records[i].key.h1 == key.h1 && records[i].key.h2 == key.h2);
            }
        }
    }
}

int main() {
    checkCbqPairs();
    checkSlamParity();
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
    const auto good = bytes("merged");
    const auto record = bytes("part");
    auto rejectPart = [&](const std::string& data, uint64_t claimed) {
        std::ofstream("fault", std::ios::binary) << data;
        assert(!mergeSlamDumpParts("merged", meta, {{"fault", claimed}}, &error));
        assert(bytes("merged") == good && bytes("fault") == data);
    };
    rejectPart(record.substr(0, record.size() - 1), 1);
    rejectPart(record, 2);
    rejectPart(record + record, 1);
    rejectPart(record, 0);
    assert(!mergeSlamDumpParts("merged", meta, {{"missing", 1}}, &error));
    assert(bytes("merged") == good);
    std::ofstream("unused-worker", std::ios::binary).close();
    assert(mergeSlamDumpParts("merged", meta, {{"unused-worker", 0}, parts.front()}, &error));
    assert(bytes("merged") == good);
    assert(!mergeSlamDumpParts("part", meta, parts, &error) && bytes("part") == record);
    assert(!writeSlamWeightsFromDump("merged", "merged", nullptr, &error));
    assert(bytes("merged") == good);
    std::ofstream("extra", std::ios::binary) << good << record;
    assert(!readSlamDump("extra", &output, &reads, &error));
    assert(!writeSlamWeightsFromDump("extra", "merged", nullptr, &error));
    assert(bytes("merged") == good);
    assert(writeSlamWeights("weights", meta, source, 0, nullptr, &error));
    assert(writeSlamWeightsFromDump("dump", "replayed", nullptr, &error));
    SlamWeightMetadata weights;
    std::vector<SlamWeightRecord> records;
    for (const auto path : {"weights", "replayed"}) {
        assert(readSlamWeights(path, &weights, &records, &error));
        assert(records.size() == 1 && records.front().weight == 1.0);
    }
    std::ofstream("extra-weight", std::ios::binary) << bytes("weights") << "x";
    assert(!readSlamWeights("extra-weight", &weights, &records, &error));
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
