#include "SlamDump.h"
#include "../../core/legacy/source/CheckedOutput.h"
#include <fstream>
#include <cstring>
#include <unordered_map>

namespace {
constexpr char kMagic[8] = {'S','L','A','M','D','U','M','P'};
constexpr char kWeightMagic[8] = {'S','L','A','M','W','G','T','1'};
constexpr uint32_t kDumpVersionWithAllowedGenes = 2;
constexpr uint32_t kWeightModeMask = 0x3;
constexpr uint32_t kWeightFlagKeyed = 1u << 0;
constexpr uint32_t kWeightFlagOrdered = 1u << 1;

struct Fnv64 {
    uint64_t h;
    uint64_t prime;
    explicit Fnv64(uint64_t seed, uint64_t primeIn) : h(seed), prime(primeIn) {}
    void addBytes(const void* data, size_t len) {
        const uint8_t* p = static_cast<const uint8_t*>(data);
        for (size_t i = 0; i < len; ++i) {
            h ^= static_cast<uint64_t>(p[i]);
            h *= prime;
        }
    }
    template <typename T>
    void addValue(const T& v) {
        addBytes(&v, sizeof(T));
    }
};

bool supportedDumpVersion(uint32_t version, std::string* err) {
    if (version >= 1 && version <= 3) return true;
    if (err) *err = "Unsupported SLAM dump version " + std::to_string(version);
    return false;
}

bool finishOutput(std::ofstream& out, const std::string& path, std::string* err) {
    out.flush();
    out.close();
    if (out.good()) return true;
    if (err) *err = "Failed to finalize SLAM output: " + path;
    return false;
}

void writeString(std::ofstream& out, const std::string& s) {
    uint32_t len = static_cast<uint32_t>(s.size());
    out.write(reinterpret_cast<const char*>(&len), sizeof(len));
    if (len > 0) {
        out.write(s.data(), len);
    }
}

bool readString(std::ifstream& in, std::string* s, std::string* err) {
    uint32_t len = 0;
    if (!in.read(reinterpret_cast<char*>(&len), sizeof(len))) {
        if (err) *err = "Failed to read string length";
        return false;
    }
    s->assign(len, '\0');
    if (len > 0 && !in.read(&(*s)[0], len)) {
        if (err) *err = "Failed to read string payload";
        return false;
    }
    return true;
}

// Both direct output and part assembly use the same wire format. Return the
// count field so the direct writer can fill it after traversing the buffers.
std::streampos writeDumpHeader(std::ofstream& out, const SlamDumpMetadata& meta, uint64_t nReads) {
    out.write(kMagic, sizeof(kMagic));
    uint32_t version = meta.version;
    if (!meta.allowedGenes.empty() && version < kDumpVersionWithAllowedGenes) {
        version = kDumpVersionWithAllowedGenes;
    }
    uint32_t flags = meta.weightMode & kWeightModeMask;
    uint32_t nGenes = static_cast<uint32_t>(meta.geneIds.size());
    uint32_t nChrom = static_cast<uint32_t>(meta.chrNames.size());
    uint32_t nAllowed = static_cast<uint32_t>(meta.allowedGenes.size());
    out.write(reinterpret_cast<const char*>(&version), sizeof(version));
    out.write(reinterpret_cast<const char*>(&flags), sizeof(flags));
    out.write(reinterpret_cast<const char*>(&nGenes), sizeof(nGenes));
    out.write(reinterpret_cast<const char*>(&nChrom), sizeof(nChrom));
    std::streampos nReadsPos = out.tellp();
    out.write(reinterpret_cast<const char*>(&nReads), sizeof(nReads));
    out.write(reinterpret_cast<const char*>(&meta.errorRate), sizeof(meta.errorRate));
    out.write(reinterpret_cast<const char*>(&meta.convRate), sizeof(meta.convRate));
    if (version >= 3) {
        out.write(reinterpret_cast<const char*>(&meta.phi), sizeof(double));
        out.write(reinterpret_cast<const char*>(&meta.priorAlpha), sizeof(double));
        out.write(reinterpret_cast<const char*>(&meta.priorBeta), sizeof(double));
    }
    if (version >= kDumpVersionWithAllowedGenes) {
        out.write(reinterpret_cast<const char*>(&nAllowed), sizeof(nAllowed));
        if (nAllowed > 0) {
            out.write(reinterpret_cast<const char*>(meta.allowedGenes.data()), nAllowed * sizeof(uint8_t));
        }
    }

    // Gene metadata
    for (size_t i = 0; i < meta.geneIds.size(); ++i) {
        writeString(out, meta.geneIds[i]);
        if (i < meta.geneNames.size()) {
            writeString(out, meta.geneNames[i]);
        } else {
            writeString(out, meta.geneIds[i]);
        }
    }

    // Chrom metadata
    for (size_t i = 0; i < meta.chrNames.size(); ++i) {
        writeString(out, meta.chrNames[i]);
        uint64_t start = (i < meta.chrStart.size()) ? meta.chrStart[i] : 0;
        out.write(reinterpret_cast<const char*>(&start), sizeof(start));
    }
    return nReadsPos;
}

std::streampos writeWeightHeader(std::ofstream& out, const SlamDumpMetadata& dumpMeta, uint64_t nReads) {
    uint32_t version = 1;
    uint32_t flags = kWeightFlagKeyed | kWeightFlagOrdered | ((dumpMeta.weightMode & kWeightModeMask) << 2);
    out.write(kWeightMagic, sizeof(kWeightMagic));
    out.write(reinterpret_cast<const char*>(&version), sizeof(version));
    out.write(reinterpret_cast<const char*>(&flags), sizeof(flags));
    std::streampos nReadsPos = out.tellp();
    out.write(reinterpret_cast<const char*>(&nReads), sizeof(nReads));
    uint32_t weightMode = dumpMeta.weightMode;
    out.write(reinterpret_cast<const char*>(&weightMode), sizeof(weightMode));
    return nReadsPos;
}

void writeWeightRecord(std::ofstream& out, const SlamBufferedRead& read, double weight) {
    const auto key = computeSlamWeightKey(read);
    out.write(reinterpret_cast<const char*>(&key.h1), sizeof(key.h1));
    out.write(reinterpret_cast<const char*>(&key.h2), sizeof(key.h2));
    out.write(reinterpret_cast<const char*>(&weight), sizeof(weight));
}

// A limit applies across buffers. Use the same order for the dump, scores
// and sidecar, including when a worker supplied no buffer.
template <typename Visit>
uint64_t forEachBufferedRead(const std::vector<const SlamReadBuffer*>& buffers,
                             uint64_t maxReads, Visit visit) {
    uint64_t count = 0;
    for (const auto* buffer : buffers) {
        if (!buffer) continue;
        for (const auto& read : buffer->reads()) {
            visit(read, count);
            ++count;
            if (maxReads && count >= maxReads) return count;
        }
    }
    return count;
}

class VbGeneWeights {
    struct Totals {
        double sum = 0.0;
        size_t count = 0;
    };
    std::unordered_map<std::string, Totals> totals;

    static std::string key(const SlamBufferedRead& read) {
        return std::to_string(read.fileIndex) + "\t" + read.readName;
    }

public:
    void reserve(size_t n) { totals.reserve(n); }

    static double score(const SlamBufferedRead& read, const std::vector<double>& posterior) {
        double value = 0.0;
        for (uint32_t id : read.geneIds) {
            if (id < posterior.size()) value += posterior[id];
        }
        return value;
    }

    double add(const SlamBufferedRead& read, const std::vector<double>& posterior) {
        const double value = score(read, posterior);
        auto& group = totals[key(read)];
        group.sum += value;
        ++group.count;
        return value;
    }

    double normalize(const SlamBufferedRead& read, double value) const {
        const auto group = totals.find(key(read));
        if (group == totals.end()) return read.weight;
        const auto& t = group->second;
        return t.sum > 0.0 ? value / t.sum : 1.0 / static_cast<double>(t.count);
    }
};

bool writeDumpReadRecord(std::ofstream& out, const SlamBufferedRead& r) {
    writeString(out, r.readName);
    out.write(reinterpret_cast<const char*>(&r.readLength0), sizeof(r.readLength0));
    out.write(reinterpret_cast<const char*>(&r.readLength1), sizeof(r.readLength1));
    out.write(reinterpret_cast<const char*>(&r.isMinus), sizeof(r.isMinus));
    out.write(reinterpret_cast<const char*>(&r.oppositeStrand), sizeof(r.oppositeStrand));
    const uint8_t flags = unsigned(r.isIntronic) | (unsigned(r.mixedStrands) << 1);
    out.write(reinterpret_cast<const char*>(&flags), sizeof(flags));
    out.write(reinterpret_cast<const char*>(&r.fileIndex), sizeof(r.fileIndex));
    out.write(reinterpret_cast<const char*>(&r.weight), sizeof(r.weight));

    uint32_t geneCount = static_cast<uint32_t>(r.geneIds.size());
    out.write(reinterpret_cast<const char*>(&geneCount), sizeof(geneCount));
    if (geneCount > 0) {
        out.write(reinterpret_cast<const char*>(r.geneIds.data()), geneCount * sizeof(uint32_t));
    }

    uint32_t posCount = static_cast<uint32_t>(r.positions.size());
    out.write(reinterpret_cast<const char*>(&posCount), sizeof(posCount));
    for (const SlamBufferedPosition& p : r.positions) {
        out.write(reinterpret_cast<const char*>(&p.readPos), sizeof(p.readPos));
        out.write(reinterpret_cast<const char*>(&p.genomicPos), sizeof(p.genomicPos));
        out.write(reinterpret_cast<const char*>(&p.refBase), sizeof(p.refBase));
        out.write(reinterpret_cast<const char*>(&p.readBase), sizeof(p.readBase));
        out.write(reinterpret_cast<const char*>(&p.qual), sizeof(p.qual));
        out.write(reinterpret_cast<const char*>(&p.secondMate), sizeof(p.secondMate));
        out.write(reinterpret_cast<const char*>(&p.overlap), sizeof(p.overlap));
    }
    return out.good();
}

bool readDumpHeader(std::ifstream& in, SlamDumpMetadata* meta, std::streampos* readsPos, std::string* err) {
    if (meta == nullptr) {
        if (err) *err = "Null output pointer for dump header";
        return false;
    }
    char magic[8] = {0};
    if (!in.read(magic, sizeof(magic)) || std::memcmp(magic, kMagic, sizeof(kMagic)) != 0) {
        if (err) *err = "Invalid dump magic";
        return false;
    }
    uint32_t version = 0, flags = 0, nGenes = 0, nChrom = 0;
    uint64_t nReads = 0;
    if (!in.read(reinterpret_cast<char*>(&version), sizeof(version)) ||
        !in.read(reinterpret_cast<char*>(&flags), sizeof(flags)) ||
        !in.read(reinterpret_cast<char*>(&nGenes), sizeof(nGenes)) ||
        !in.read(reinterpret_cast<char*>(&nChrom), sizeof(nChrom)) ||
        !in.read(reinterpret_cast<char*>(&nReads), sizeof(nReads)) ||
        !in.read(reinterpret_cast<char*>(&meta->errorRate), sizeof(meta->errorRate)) ||
        !in.read(reinterpret_cast<char*>(&meta->convRate), sizeof(meta->convRate))) {
        if (err) *err = "Failed to read dump header";
        return false;
    }
    if (!supportedDumpVersion(version, err)) return false;
    meta->phi = 0;
    meta->priorAlpha = meta->priorBeta = 1;
    if (version >= 3 && (!in.read(reinterpret_cast<char*>(&meta->phi), sizeof(double)) ||
        !in.read(reinterpret_cast<char*>(&meta->priorAlpha), sizeof(double)) ||
        !in.read(reinterpret_cast<char*>(&meta->priorBeta), sizeof(double)))) {
        if (err) *err = "Incomplete SLAM model metadata";
        return false;
    }
    meta->version = version;
    meta->weightMode = flags & kWeightModeMask;
    meta->nReads = nReads;

    meta->geneIds.clear();
    meta->geneNames.clear();
    meta->allowedGenes.clear();
    meta->chrNames.clear();
    meta->chrStart.clear();

    if (version >= kDumpVersionWithAllowedGenes) {
        uint32_t nAllowed = 0;
        if (!in.read(reinterpret_cast<char*>(&nAllowed), sizeof(nAllowed))) {
            if (err) *err = "Failed to read allowed gene count";
            return false;
        }
        meta->allowedGenes.resize(nAllowed);
        if (nAllowed > 0 &&
            !in.read(reinterpret_cast<char*>(meta->allowedGenes.data()), nAllowed * sizeof(uint8_t))) {
            if (err) *err = "Failed to read allowed gene mask";
            return false;
        }
    }

    meta->geneIds.reserve(nGenes);
    meta->geneNames.reserve(nGenes);
    for (uint32_t i = 0; i < nGenes; ++i) {
        std::string gid, gname;
        if (!readString(in, &gid, err) || !readString(in, &gname, err)) {
            return false;
        }
        meta->geneIds.push_back(std::move(gid));
        meta->geneNames.push_back(std::move(gname));
    }

    meta->chrNames.reserve(nChrom);
    meta->chrStart.reserve(nChrom);
    for (uint32_t i = 0; i < nChrom; ++i) {
        std::string cname;
        if (!readString(in, &cname, err)) {
            return false;
        }
        uint64_t start = 0;
        if (!in.read(reinterpret_cast<char*>(&start), sizeof(start))) {
            if (err) *err = "Failed to read chrStart";
            return false;
        }
        meta->chrNames.push_back(std::move(cname));
        meta->chrStart.push_back(start);
    }
    if (readsPos) {
        *readsPos = in.tellg();
    }
    return true;
}

bool atEnd(std::ifstream& in, const std::string& path, std::string* err) {
    if (in.peek() == std::char_traits<char>::eof() && in.eof() && !in.bad()) return true;
    if (err) *err = "Trailing data or read failure in " + path;
    return false;
}

bool readDumpRead(std::ifstream& in, SlamBufferedRead* r, bool includePositions, std::string* err) {
    if (r == nullptr) {
        if (err) *err = "Null read pointer";
        return false;
    }
    r->positions.clear();
    uint8_t flags = 0;
    if (!readString(in, &r->readName, err)) return false;
    if (!in.read(reinterpret_cast<char*>(&r->readLength0), sizeof(r->readLength0)) ||
        !in.read(reinterpret_cast<char*>(&r->readLength1), sizeof(r->readLength1)) ||
        !in.read(reinterpret_cast<char*>(&r->isMinus), sizeof(r->isMinus)) ||
        !in.read(reinterpret_cast<char*>(&r->oppositeStrand), sizeof(r->oppositeStrand)) ||
        !in.read(reinterpret_cast<char*>(&flags), sizeof(flags)) ||
        !in.read(reinterpret_cast<char*>(&r->fileIndex), sizeof(r->fileIndex)) ||
        !in.read(reinterpret_cast<char*>(&r->weight), sizeof(r->weight))) {
        if (err) *err = "Failed to read read header";
        return false;
    }
    r->isIntronic = flags & 1;
    r->mixedStrands = flags & 2;
    uint32_t geneCount = 0;
    if (!in.read(reinterpret_cast<char*>(&geneCount), sizeof(geneCount))) {
        if (err) *err = "Failed to read geneCount";
        return false;
    }
    r->geneIds.resize(geneCount);
    if (geneCount > 0 &&
        !in.read(reinterpret_cast<char*>(r->geneIds.data()), geneCount * sizeof(uint32_t))) {
        if (err) *err = "Failed to read geneIds";
        return false;
    }
    uint32_t posCount = 0;
    if (!in.read(reinterpret_cast<char*>(&posCount), sizeof(posCount))) {
        if (err) *err = "Failed to read posCount";
        return false;
    }
    if (includePositions) {
        r->positions.resize(posCount);
        for (uint32_t p = 0; p < posCount; ++p) {
            SlamBufferedPosition bp;
            if (!in.read(reinterpret_cast<char*>(&bp.readPos), sizeof(bp.readPos)) ||
                !in.read(reinterpret_cast<char*>(&bp.genomicPos), sizeof(bp.genomicPos)) ||
                !in.read(reinterpret_cast<char*>(&bp.refBase), sizeof(bp.refBase)) ||
                !in.read(reinterpret_cast<char*>(&bp.readBase), sizeof(bp.readBase)) ||
                !in.read(reinterpret_cast<char*>(&bp.qual), sizeof(bp.qual)) ||
                !in.read(reinterpret_cast<char*>(&bp.secondMate), sizeof(bp.secondMate)) ||
                !in.read(reinterpret_cast<char*>(&bp.overlap), sizeof(bp.overlap))) {
                if (err) *err = "Failed to read position record";
                return false;
            }
            r->positions[p] = bp;
        }
    } else {
        for (uint32_t p = 0; p < posCount; ++p) {
            uint32_t readPos = 0;
            uint64_t genomicPos = 0;
            uint8_t refBase = 0;
            uint8_t readBase = 0;
            uint8_t qual = 0;
            bool secondMate = false;
            bool overlap = false;
            if (!in.read(reinterpret_cast<char*>(&readPos), sizeof(readPos)) ||
                !in.read(reinterpret_cast<char*>(&genomicPos), sizeof(genomicPos)) ||
                !in.read(reinterpret_cast<char*>(&refBase), sizeof(refBase)) ||
                !in.read(reinterpret_cast<char*>(&readBase), sizeof(readBase)) ||
                !in.read(reinterpret_cast<char*>(&qual), sizeof(qual)) ||
                !in.read(reinterpret_cast<char*>(&secondMate), sizeof(secondMate)) ||
                !in.read(reinterpret_cast<char*>(&overlap), sizeof(overlap))) {
                if (err) *err = "Failed to skip position record";
                return false;
            }
        }
    }
    return true;
}
} // namespace

SlamDumpPartWriter::SlamDumpPartWriter(const std::string& path,
                                       uint64_t maxReads,
                                       std::atomic<uint64_t>* globalCounter,
                                       std::string* err)
    : path_(path),
      maxReads_(maxReads),
      globalCounter_(globalCounter) {
    out_.open(path.c_str(), std::ios::binary);
    ok_ = out_.good();
    if (!ok_ && err) {
        *err = "Failed to open dump part for writing: " + path;
    }
}

bool SlamDumpPartWriter::limitReached() const {
    if (maxReads_ == 0) return false;
    if (globalCounter_ != nullptr) {
        return globalCounter_->load() >= maxReads_;
    }
    return written_ >= maxReads_;
}

bool SlamDumpPartWriter::writeRead(const SlamBufferedRead& read, std::string* err) {
    if (!ok_ || !out_.is_open()) {
        if (err) *err = "Dump part not open: " + path_;
        return false;
    }
    if (maxReads_ > 0) {
        if (globalCounter_ != nullptr) {
            uint64_t cur = globalCounter_->load();
            while (true) {
                if (cur >= maxReads_) {
                    return false;
                }
                if (globalCounter_->compare_exchange_weak(cur, cur + 1)) {
                    break;
                }
            }
        } else if (written_ >= maxReads_) {
            return false;
        }
    }
    if (!writeDumpReadRecord(out_, read)) {
        ok_ = false;
        if (err) *err = "Failed to write dump record";
        return false;
    }
    ++written_;
    return true;
}

void SlamDumpPartWriter::close() {
    if (out_.is_open()) {
        ok_ = finishOutput(out_, path_, nullptr) && ok_;
    }
}

SlamWeightKey computeSlamWeightKey(const SlamBufferedRead& read) {
    Fnv64 h1(1469598103934665603ull, 1099511628211ull);
    Fnv64 h2(1099511628211ull, 1469598103934665603ull);
    uint32_t nameLen = static_cast<uint32_t>(read.readName.size());
    h1.addValue(nameLen);
    h2.addValue(nameLen);
    if (nameLen > 0) {
        h1.addBytes(read.readName.data(), nameLen);
        h2.addBytes(read.readName.data(), nameLen);
    }
    h1.addValue(read.readLength0);
    h2.addValue(read.readLength0);
    h1.addValue(read.readLength1);
    h2.addValue(read.readLength1);
    h1.addValue(read.isMinus);
    h2.addValue(read.isMinus);
    h1.addValue(read.oppositeStrand);
    h2.addValue(read.oppositeStrand);
    h1.addValue(read.isIntronic);
    h2.addValue(read.isIntronic);
    h1.addValue(read.fileIndex);
    h2.addValue(read.fileIndex);
    uint32_t geneCount = static_cast<uint32_t>(read.geneIds.size());
    h1.addValue(geneCount);
    h2.addValue(geneCount);
    for (uint32_t gid : read.geneIds) {
        h1.addValue(gid);
        h2.addValue(gid);
    }
    uint32_t posCount = static_cast<uint32_t>(read.positions.size());
    h1.addValue(posCount);
    h2.addValue(posCount);
    for (const auto& p : read.positions) {
        h1.addValue(p.readPos);
        h2.addValue(p.readPos);
        h1.addValue(p.genomicPos);
        h2.addValue(p.genomicPos);
        h1.addValue(p.refBase);
        h2.addValue(p.refBase);
        h1.addValue(p.readBase);
        h2.addValue(p.readBase);
        h1.addValue(p.qual);
        h2.addValue(p.qual);
        h1.addValue(p.secondMate);
        h2.addValue(p.secondMate);
        h1.addValue(p.overlap);
        h2.addValue(p.overlap);
    }
    SlamWeightKey key;
    key.h1 = h1.h;
    key.h2 = h2.h;
    return key;
}

bool writeSlamDump(const std::string& path,
                   const SlamDumpMetadata& meta,
                   const std::vector<const SlamReadBuffer*>& buffers,
                   uint64_t maxReads,
                   std::string* err) {
    if (!supportedDumpVersion(meta.version, err)) return false;
    std::ofstream out(path.c_str(), std::ios::binary);
    if (!out.good()) {
        if (err) *err = "Failed to open dump file for writing: " + path;
        return false;
    }

    const auto nReadsPos = writeDumpHeader(out, meta, 0);

    const uint64_t written = forEachBufferedRead(buffers, maxReads,
        [&](const SlamBufferedRead& read, uint64_t) { writeDumpReadRecord(out, read); });

    // finalize nReads
    out.seekp(nReadsPos);
    out.write(reinterpret_cast<const char*>(&written), sizeof(written));
    return finishOutput(out, path, err);
}

bool readSlamDump(const std::string& path,
                  SlamDumpMetadata* meta,
                  std::vector<SlamBufferedRead>* reads,
                  std::string* err) {
    if (meta == nullptr || reads == nullptr) {
        if (err) *err = "Null output pointers for readSlamDump";
        return false;
    }
    std::ifstream in(path.c_str(), std::ios::binary);
    if (!in.good()) {
        if (err) *err = "Failed to open dump file for reading: " + path;
        return false;
    }

    if (!readDumpHeader(in, meta, nullptr, err)) return false;
    reads->clear();
    reads->reserve(meta->nReads);
    for (uint64_t i = 0; i < meta->nReads; ++i) {
        SlamBufferedRead r;
        if (!readDumpRead(in, &r, true, err)) return false;
        reads->push_back(std::move(r));
    }
    return atEnd(in, path, err);
}

bool buildVbGeneWeights(const std::vector<const SlamReadBuffer*>& buffers,
                        const std::vector<double>& genePosterior,
                        uint64_t maxReads,
                        std::vector<double>* out,
                        std::string* err) {
    if (!out) {
        if (err) *err = "Null output for VB gene weights";
        return false;
    }
    uint64_t size = 0;
    for (const auto* buffer : buffers) {
        if (buffer) size += buffer->size();
    }
    if (maxReads && size > maxReads) size = maxReads;
    VbGeneWeights weights;
    weights.reserve(size);
    out->resize(size);
    forEachBufferedRead(buffers, maxReads, [&](const SlamBufferedRead& read, uint64_t i) {
        (*out)[i] = weights.add(read, genePosterior);
    });
    forEachBufferedRead(buffers, maxReads, [&](const SlamBufferedRead& read, uint64_t i) {
        (*out)[i] = weights.normalize(read, (*out)[i]);
    });
    return true;
}

bool writeSlamWeights(const std::string& path,
                      const SlamDumpMetadata& dumpMeta,
                      const std::vector<const SlamReadBuffer*>& buffers,
                      uint64_t maxReads,
                      const std::vector<double>* overrideWeights,
                      std::string* err) {
    std::ofstream out(path.c_str(), std::ios::binary);
    if (!out.good()) {
        if (err) *err = "Failed to open weight file for writing: " + path;
        return false;
    }
    const auto nReadsPos = writeWeightHeader(out, dumpMeta, 0);

    const uint64_t written = forEachBufferedRead(buffers, maxReads,
        [&](const SlamBufferedRead& read, uint64_t i) {
            const double weight = overrideWeights && i < overrideWeights->size()
                ? (*overrideWeights)[i] : read.weight;
            writeWeightRecord(out, read, weight);
        });
    out.seekp(nReadsPos);
    out.write(reinterpret_cast<const char*>(&written), sizeof(written));
    return finishOutput(out, path, err);
}

bool readSlamWeights(const std::string& path,
                     SlamWeightMetadata* meta,
                     std::vector<SlamWeightRecord>* records,
                     std::string* err) {
    if (meta == nullptr || records == nullptr) {
        if (err) *err = "Null output pointers for readSlamWeights";
        return false;
    }
    std::ifstream in(path.c_str(), std::ios::binary);
    if (!in.good()) {
        if (err) *err = "Failed to open weight file for reading: " + path;
        return false;
    }
    char magic[8] = {0};
    if (!in.read(magic, sizeof(magic)) || std::memcmp(magic, kWeightMagic, sizeof(kWeightMagic)) != 0) {
        if (err) *err = "Invalid weight magic";
        return false;
    }
    uint32_t version = 0;
    uint32_t flags = 0;
    uint64_t nReads = 0;
    uint32_t weightMode = 0;
    if (!in.read(reinterpret_cast<char*>(&version), sizeof(version)) ||
        !in.read(reinterpret_cast<char*>(&flags), sizeof(flags)) ||
        !in.read(reinterpret_cast<char*>(&nReads), sizeof(nReads)) ||
        !in.read(reinterpret_cast<char*>(&weightMode), sizeof(weightMode))) {
        if (err) *err = "Failed to read weight header";
        return false;
    }
    if (version != 1) {
        if (err) *err = "Unsupported SLAM weight version " + std::to_string(version);
        return false;
    }
    meta->version = version;
    meta->flags = flags;
    meta->nReads = nReads;
    meta->weightMode = weightMode;

    records->clear();
    records->reserve(static_cast<size_t>(nReads));
    for (uint64_t i = 0; i < nReads; ++i) {
        SlamWeightRecord rec;
        if (!in.read(reinterpret_cast<char*>(&rec.key.h1), sizeof(rec.key.h1)) ||
            !in.read(reinterpret_cast<char*>(&rec.key.h2), sizeof(rec.key.h2)) ||
            !in.read(reinterpret_cast<char*>(&rec.weight), sizeof(rec.weight))) {
            if (err) *err = "Failed to read weight record";
            return false;
        }
        records->push_back(rec);
    }
    return atEnd(in, path, err);
}

bool mergeSlamDumpParts(const std::string& path,
                        const SlamDumpMetadata& meta,
                        const std::vector<SlamDumpPartInfo>& parts,
                        std::string* err) {
    if (!supportedDumpVersion(meta.version, err)) return false;
    uint64_t nReads = 0;
    std::vector<std::string> sources;
    for (const auto& part : parts) {
        sources.push_back(part.path);
        if (part.nReads > UINT64_MAX - nReads) {
            if (err) *err = "SLAM part counts overflow";
            return false;
        }
        nReads += part.nReads;
    }
    star::CheckedOutput output;
    if (!output.prepare(path, sources, err)) return false;
    std::ofstream out(output.path().c_str(), std::ios::binary);
    if (!out) {
        if (err) *err = "Failed to open dump file for writing: " + path;
        return false;
    }
    writeDumpHeader(out, meta, nReads);

    // The header describes individual records, not just the concatenated
    // byte count. Enforce each worker boundary, including empty workers.
    SlamBufferedRead read{};
    for (const auto& part : parts) {
        std::ifstream in(part.path.c_str(), std::ios::binary);
        if (!in) {
            if (err) *err = "Failed to open dump part: " + part.path;
            return false;
        }
        for (uint64_t i = 0; i < part.nReads; ++i) {
            if (!readDumpRead(in, &read, true, err)) {
                if (err) *err += " in dump part " + part.path;
                return false;
            }
            if (!writeDumpReadRecord(out, read)) {
                if (err) *err = "Failed to append dump part: " + part.path;
                return false;
            }
        }
        if (!atEnd(in, part.path, err)) return false;
    }
    return finishOutput(out, path, err) && output.publish(err);
}

bool writeSlamWeightsFromDump(const std::string& dumpPath,
                              const std::string& weightPath,
                              const std::vector<double>* vbGenePosterior,
                              std::string* err) {
    std::ifstream in(dumpPath.c_str(), std::ios::binary);
    if (!in.good()) {
        if (err) *err = "Failed to open dump for weights: " + dumpPath;
        return false;
    }
    SlamDumpMetadata meta;
    std::streampos readsPos;
    if (!readDumpHeader(in, &meta, &readsPos, err)) {
        return false;
    }
    uint64_t nReads = meta.nReads;

    VbGeneWeights weights;
    if (vbGenePosterior != nullptr) {
        weights.reserve(nReads);
        in.clear();
        in.seekg(readsPos);
        for (uint64_t i = 0; i < nReads; ++i) {
            SlamBufferedRead r;
            if (!readDumpRead(in, &r, false, err)) {
                return false;
            }
            weights.add(r, *vbGenePosterior);
        }
    }

    in.clear();
    in.seekg(readsPos);
    star::CheckedOutput output;
    if (!output.prepare(weightPath, {dumpPath}, err)) return false;
    std::ofstream out(output.path().c_str(), std::ios::binary);
    if (!out.good()) {
        if (err) *err = "Failed to open weight file for writing: " + weightPath;
        return false;
    }
    writeWeightHeader(out, meta, nReads);

    for (uint64_t i = 0; i < nReads; ++i) {
        SlamBufferedRead r;
        if (!readDumpRead(in, &r, true, err)) {
            return false;
        }
        const double weight = vbGenePosterior
            ? weights.normalize(r, VbGeneWeights::score(r, *vbGenePosterior)) : r.weight;
        writeWeightRecord(out, r, weight);
    }
    return atEnd(in, dumpPath, err) && finishOutput(out, weightPath, err) && output.publish(err);
}
