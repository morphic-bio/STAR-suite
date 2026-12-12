#ifndef INOUTSTREAMS_DEF
#define INOUTSTREAMS_DEF

#include "IncludeDefine.h"
#include SAMTOOLS_BGZF_H
#include <mutex>
#include <vector>

class Parameters;

// Mapping threads can write under a lock. Record the first error there and
// report it on the controlling thread after all sibling outputs are closed.
class BamOutputStatus {
    std::mutex mutex_;
    BGZF *failed_ = nullptr;
    std::string error_;

    void record(BGZF *file, const char *operation) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (error_.empty()) {
            failed_ = file;
            error_ = operation;
        }
    }

public:
    void write(BGZF *file, const void *data, size_t size) {
        if (bgzf_write(file, data, size) != static_cast<ssize_t>(size))
            record(file, "write");
    }

    void flush(BGZF *file) {
        if (bgzf_flush(file) != 0) record(file, "flush");
    }

    void close(BGZF *&file, const std::string& path) {
        if (!file) return;
        flush(file);
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if (file == failed_) {
                error_ += " " + path;
                failed_ = nullptr;
            }
        }
        const int status = bgzf_close(file);
        file = nullptr;
        if (status != 0) {
            std::lock_guard<std::mutex> lock(mutex_);
            if (error_.empty()) error_ = "close " + path;
        }
    }

    void check(Parameters& p);
};

class InOutStreams {
    public:
    ostream *logStdOut, *outSAM;
    ofstream logStdOutFile, outSAMfile;
    BamOutputStatus bamStatus;
    BGZF *outBAMfileUnsorted, *outQuantBAMfile;
    BGZF *outBAMfileY, *outBAMfileNoY;  // Y-chromosome split BAM handles

    ofstream outChimSAM, outChimJunction, logMain, logProgress, logFinal, outUnmappedReadsStream[MAX_N_MATES];
    ofstream outYFastqStream[MAX_N_MATES], outNoYFastqStream[MAX_N_MATES];  // Y/noY FASTQ output streams (uncompressed)
    ifstream readIn[MAX_N_MATES];

    //compilation-optional streams
    ofstream outLocalChains;

    // Track heap-allocated streams created via streamFuns (ifstrOpen/ofstrOpen/fstrOpen)
    // so they can be deleted at shutdown and not show up as LSAN leaks.
    std::mutex ownedStreamsMutex;
    std::vector<std::ifstream*> ownedIfstreams;
    std::vector<std::ofstream*> ownedOfstreams;
    std::vector<std::fstream*> ownedFstreams;

    InOutStreams();
    ~InOutStreams();
};

#endif
