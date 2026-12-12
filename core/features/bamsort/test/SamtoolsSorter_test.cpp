#include "SamtoolsSorter.h"
#include "Parameters.h"
#include <sys/stat.h>
#include <cstring>
#include <vector>
#include <string>
#include <iostream>
#include <dirent.h>
#include <algorithm>
#include <cstdlib>
#include <unistd.h>
#include <sys/wait.h>
#include <sys/resource.h>
#include <csignal>
#include <fstream>
#include <stdexcept>

static std::vector<char> make_bam_record(int32_t tid, int32_t pos,
                                         const std::string& qname,
                                         uint16_t flag,
                                         int32_t mtid, int32_t mpos, int32_t isize) {
    uint8_t l_qname = static_cast<uint8_t>(qname.size() + 1); // include NUL
    uint16_t n_cigar = 1;
    int32_t l_seq = 1;

    uint32_t bin = 0;
    uint8_t mapq = 0;
    uint32_t bin_mq_nl = (bin << 16) | (mapq << 8) | l_qname;
    uint32_t flag_nc = (static_cast<uint32_t>(flag) << 16) | n_cigar;

    uint32_t data_len = 32 + l_qname + 4 * n_cigar + ((l_seq + 1) / 2) + l_seq;
    std::vector<char> buf(4 + data_len, 0);

    uint32_t* p32 = reinterpret_cast<uint32_t*>(buf.data());
    p32[0] = data_len;
    p32[1] = static_cast<uint32_t>(tid);
    p32[2] = static_cast<uint32_t>(pos);
    p32[3] = bin_mq_nl;
    p32[4] = flag_nc;
    p32[5] = static_cast<uint32_t>(l_seq);
    p32[6] = static_cast<uint32_t>(mtid);
    p32[7] = static_cast<uint32_t>(mpos);
    p32[8] = static_cast<uint32_t>(isize);

    char* p = buf.data() + 36; // 4 + 32
    memcpy(p, qname.c_str(), qname.size());
    p[qname.size()] = '\0';
    p += l_qname;

    uint32_t cigar = (1u << 4) | 0u; // 1M
    memcpy(p, &cigar, 4);
    p += 4;

    p[0] = 1 << 4; // seq 'A'
    p += 1;

    p[0] = 30; // qual
    return buf;
}

static std::string get_qname(const char* bam) {
    const uint8_t* core = reinterpret_cast<const uint8_t*>(bam + 4);
    uint8_t l_qname = core[8];
    const char* q = bam + 36;
    if (l_qname > 0 && q[l_qname - 1] == 0) l_qname--;
    return std::string(q, q + l_qname);
}

static std::vector<std::string> spills(const std::string& path) {
    std::vector<std::string> files;
    DIR* dir = opendir(path.c_str());
    if (!dir) throw std::runtime_error("cannot list test directory");
    while (auto* entry = readdir(dir)) {
        std::string name(entry->d_name);
        if (name.find("samtools_sort_spill_") == 0) files.push_back(path + "/" + name);
    }
    closedir(dir);
    return files;
}

static bool checkOrder(SamtoolsSorter& sorter, const std::vector<unsigned>& order) {
    const char* bam;
    uint32_t size, id;
    bool hasY;
    size_t i = 0;
    while (sorter.nextRecord(&bam, &size, &id, &hasY)) {
        if (i >= order.size() || !bam || size < 36 || id != order[i++] ||
            get_qname(bam) != "read" + std::to_string(id) || hasY != (id == 300))
            return false;
    }
    return i == order.size();
}

// Two sorters share a directory in STAR with coordinate BAM and unsorted CB/UB.
// Finish and destroy the coordinate sorter before draining the FIFO, as STAR does.
static bool checkBoth(Parameters& p, uint64_t limit, size_t expectedSpills) {
    SamtoolsSorter fifo(limit, 1, p.outBAMsortTmpDir, p, true);
    {
        SamtoolsSorter sorted(limit, 1, p.outBAMsortTmpDir, p);
        for (unsigned id : {400, 200, 800, 100, 300, 500, 600, 700}) {
            // Same position and strand retain insertion order, independent of read ID.
            auto r = make_bam_record(id == 800 ? -1 : 0, id == 800 ? -1 : (id <= 300 ? 10 : 20),
                                     "read" + std::to_string(id), id == 400 ? 16 : 0, -1, -1, 0);
            sorted.addRecord(r.data(), r.size(), id, id == 300);
            fifo.addRecord(r.data(), r.size(), id, id == 300);
        }
        if (spills(p.outBAMsortTmpDir).size() != 2 * expectedSpills ||
            !checkOrder(sorted, {200, 100, 300, 500, 600, 700, 400, 800})) return false;
    }
    return spills(p.outBAMsortTmpDir).size() == expectedSpills &&
           checkOrder(fifo, {400, 200, 800, 100, 300, 500, 600, 700});
}

// STAR reports a fatal I/O error by exiting. Exercise the real error path in
// a child and require the specific status, so a crash cannot count as a pass.
static bool checkFailure(Parameters& p, bool fifo, const std::string& fault, int expected) {
    pid_t child = fork();
    if (child < 0) return false;
    if (child == 0) {
        if (fault == "write") {
            struct rlimit limit = {1, 1};
            if (signal(SIGXFSZ, SIG_IGN) == SIG_ERR || setrlimit(RLIMIT_FSIZE, &limit)) _exit(2);
        }
        const bool late = fault == "late";
        auto r = make_bam_record(0, 10, "pair", 0, -1, -1, 0);
        if (late) {
            // A long auxiliary string keeps the second record beyond stream read-ahead.
            r.insert(r.end(), {'X', 'T', 'Z'});
            r.insert(r.end(), 1024 * 1024, 'A');
            r.push_back(0);
            const uint32_t blockSize = r.size() - 4;
            memcpy(r.data(), &blockSize, sizeof(blockSize));
        }
        SamtoolsSorter sorter(r.size() + 128, 1, p.outBAMsortTmpDir, p, fifo);
        for (int i = 0; i < 2; ++i) sorter.addRecord(r.data(), r.size(), i, false);
        const auto files = spills(p.outBAMsortTmpDir);
        if (files.size() != 1) _exit(3);
        const char* path = files[0].c_str();
        struct stat st;
        if (stat(path, &st)) _exit(4);
        if (late) {
            // Pass the initial file-size check, then lose part of the second record.
            sorter.finalize();
            if (truncate(path, st.st_size - 1)) _exit(5);
        } else if (fault == "missing") {
            if (unlink(path)) _exit(5);
        } else if (fault == "block_size") {
            // Keep the spill length intact but invalidate its first BAM block size.
            std::fstream file(path, std::ios::binary | std::ios::in | std::ios::out);
            file.seekp(sizeof(uint32_t) + sizeof(uint8_t) + sizeof(uint32_t) + sizeof(uint64_t));
            const uint32_t zero = 0;
            file.write(reinterpret_cast<const char*>(&zero), sizeof(zero));
            file.close();
            if (!file) _exit(7);
        } else {
            off_t len = st.st_size - 1;
            if (fault == "empty") len = 0;
            if (fault == "boundary") len = st.st_size / 2;
            if (fault == "header") len = 2;
            if (fault == "extra") len = st.st_size + 1;
            if (truncate(path, len)) _exit(6);
        }
        // A second healthy spill must never mask the failure of the first.
        if (!late) {
            for (int i = 2; i < 4; ++i) sorter.addRecord(r.data(), r.size(), i, false);
        }
        checkOrder(sorter, {0, 1, 2, 3});
        _exit(0);
    }
    int status = 0;
    if (waitpid(child, &status, 0) != child) return false;
    for (const auto& f : spills(p.outBAMsortTmpDir)) unlink(f.c_str());
    if (!WIFEXITED(status) || WEXITSTATUS(status) != expected) {
        std::cerr << "FAIL: " << fault << " fifo=" << fifo << " wait status=" << status << '\n';
        return false;
    }
    return true;
}

int main() {
    Parameters p;
    p.runThreadN = 1;
    char dir[] = "/tmp/samtools_sorter_test_XXXXXX";
    if (!mkdtemp(dir)) return 1;
    p.outBAMsortTmpDir = dir;
    // No spills, one record per spill, then groups of three plus an in-memory tail.
    if (!checkBoth(p, 0, 0) || !checkBoth(p, 64, 8) || !checkBoth(p, 310, 2)) {
        std::cerr << "FAIL: spill count, record lifetime, order, ID, or Y flag\n";
        return 1;
    }
    for (bool fifo : {false, true}) {
        for (const char* fault : {"empty", "header", "boundary", "payload", "extra", "block_size"})
            if (!checkFailure(p, fifo, fault, EXIT_CODE_INCONSISTENT_DATA)) return 1;
        if (!checkFailure(p, fifo, "late", EXIT_CODE_INPUT_FILES) ||
            !checkFailure(p, fifo, "missing", EXIT_CODE_FILE_OPEN) ||
            !checkFailure(p, fifo, "write", EXIT_CODE_FILE_WRITE)) return 1;
    }
    if (rmdir(dir)) return 1;
    std::cout << "PASS: sorted and FIFO BAM spill integrity, shared directory, order and metadata\n";
    return 0;
}
