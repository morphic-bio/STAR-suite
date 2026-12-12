#ifndef STAR_SUITE_TRANSCRIPTVB_RANGE_IO_H
#define STAR_SUITE_TRANSCRIPTVB_RANGE_IO_H

#include <openssl/evp.h>
#include <openssl/rand.h>
#include <array>
#include <cstdint>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// Temporary native-endian files shared by setup, workers and --assemble.
// Each includes a setup ID and ends with a SHA-256 of all preceding bytes.
// Stream the digest to avoid a second copy of a potentially large EC table.
namespace range_io {

constexpr std::uint32_t manifestMagic = 0x4D425654u;  // TVBM
constexpr std::uint32_t rangeMagic = 0x52425654u;     // TVBR
constexpr std::uint32_t resultMagic = 0x4F425654u;    // TVBO
constexpr std::uint32_t version = 2;
using SetupId = std::array<unsigned char, 16>;
using Digest = std::array<unsigned char, 32>;

inline SetupId newSetupId() {
    SetupId id;
    if (RAND_bytes(id.data(), id.size()) != 1)
        throw std::runtime_error("cannot generate TranscriptVB setup ID");
    return id;
}

class CheckedFile {
    std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx{EVP_MD_CTX_new(), EVP_MD_CTX_free};
protected:
    const std::string path;
    explicit CheckedFile(const std::string& name) : path(name) {
        if (!ctx || EVP_DigestInit_ex(ctx.get(), EVP_sha256(), nullptr) != 1)
            fail("cannot initialize checksum");
    }
    void update(const void* p, std::size_t n) {
        if (EVP_DigestUpdate(ctx.get(), p, n) != 1) fail("cannot update checksum");
    }
    Digest digest() {
        Digest d;
        if (EVP_DigestFinal_ex(ctx.get(), d.data(), nullptr) != 1) fail("cannot compute checksum");
        return d;
    }
public:
    [[noreturn]] void fail(const std::string& reason) const {
        throw std::runtime_error(path + ": " + reason);
    }
};

class Writer : public CheckedFile {
    std::ofstream out;
public:
    Writer(const std::string& name, std::uint32_t magic, const SetupId& id)
        : CheckedFile(name), out(name, std::ios::binary) {
        if (!out) fail("cannot open for writing");
        put(magic);
        put(version);
        put(id);
    }
    void bytes(const void* p, std::size_t n) {
        if (n == 0) return;
        if (!out.write(static_cast<const char*>(p), n)) fail("write failed");
        update(p, n);
    }
    template<class T> void put(const T& value) { bytes(&value, sizeof(value)); }
    template<class T> void putVector(const std::vector<T>& v) { bytes(v.data(), sizeof(T) * v.size()); }
    std::uint64_t finish() {
        const Digest d = digest();
        out.write(reinterpret_cast<const char*>(d.data()), d.size());
        const auto size = out.tellp();
        out.close();
        if (!out || size < 0) fail("write or close failed");
        return static_cast<std::uint64_t>(size);
    }
};

class Reader : public CheckedFile {
    std::ifstream in;
    std::uint64_t remaining;
public:
    SetupId setup;
    Reader(const std::string& name, std::uint32_t magic)
        : CheckedFile(name), in(name, std::ios::binary | std::ios::ate) {
        if (!in) fail("cannot open for reading");
        const std::streamoff size = in.tellg();
        if (size < 8 || !in.seekg(0)) fail("truncated header");
        remaining = size;
        if (get<std::uint32_t>() != magic || get<std::uint32_t>() != version)
            fail("unsupported range format, rerun --emit-ranges and all workers from the sidecars");
        if (remaining < sizeof(Digest)) fail("truncated checksum");
        remaining -= sizeof(Digest);
        setup = get<SetupId>();
    }
    void bytes(void* p, std::size_t n) {
        if (n == 0) return;
        if (n > remaining || !in.read(static_cast<char*>(p), n)) fail("truncated data");
        remaining -= n;
        update(p, n);
    }
    template<class T> T get() {
        T value;
        bytes(&value, sizeof(value));
        return value;
    }
    template<class T> std::vector<T> getVector(std::uint64_t n) {
        if (n > remaining / sizeof(T)) fail("truncated or invalid vector length");
        std::vector<T> v(n);
        bytes(v.data(), sizeof(T) * n);
        return v;
    }
    void finish() {
        Digest expected;
        if (remaining != 0) fail("unexpected trailing data");
        if (!in.read(reinterpret_cast<char*>(expected.data()), expected.size()) ||
            in.peek() != std::char_traits<char>::eof() || in.bad() || expected != digest())
            fail("truncated file or checksum mismatch");
    }
};

}  // namespace range_io
#endif
