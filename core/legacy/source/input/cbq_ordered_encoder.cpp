#include "CbqWriter.h"
#include "../CheckedOutput.h"

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <zlib.h>

namespace {

const uint64_t DEFAULT_BLOCK_SIZE = 1024ULL * 1024ULL;

bool ends_with(const std::string& value, const std::string& suffix) {
    return value.size() >= suffix.size() &&
           value.compare(value.size() - suffix.size(), suffix.size(), suffix) == 0;
}

struct StringPiece {
    const char* data;
    size_t size;
};

StringPiece trim_fastq_header_payload(const std::string& header_line) {
    StringPiece out;
    if (!header_line.empty() && header_line[0] == '@') {
        out.data = header_line.data() + 1;
        out.size = header_line.size() - 1;
    } else {
        out.data = header_line.data();
        out.size = header_line.size();
    }
    return out;
}

std::string canonical_read_id(StringPiece header_payload) {
    size_t end = 0;
    while (end < header_payload.size) {
        const char ch = header_payload.data[end];
        if (ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n') {
            break;
        }
        ++end;
    }
    if (end > 2 && header_payload.data[end - 2] == '/' &&
        (header_payload.data[end - 1] == '1' ||
         header_payload.data[end - 1] == '2')) {
        end -= 2;
    }
    return std::string(header_payload.data, end);
}

std::string parse_error_context(const std::string& path, uint64_t record_ordinal) {
    std::ostringstream msg;
    msg << path << " record " << record_ordinal;
    return msg.str();
}

using star::input::CbqWriterSegment;

class FastqReader {
public:
    explicit FastqReader(const std::string& path)
        : path_(path),
          gzip_(ends_with(path, ".gz")),
          gz_(NULL),
          line_number_(0),
          record_ordinal_(0) {}

    ~FastqReader() {
        close();
    }

    bool open(std::string* error) {
        close();
        if (gzip_) {
            gz_ = gzopen(path_.c_str(), "rb");
            if (gz_ == NULL) {
                *error = "could not open gzip FASTQ: " + path_;
                return false;
            }
        } else {
            stream_.open(path_.c_str(), std::ios::in | std::ios::binary);
            if (!stream_.good()) {
                *error = "could not open FASTQ: " + path_;
                return false;
            }
        }
        return true;
    }

    bool close(std::string* error = nullptr) {
        bool ok = true;
        if (gz_) {
            ok = gzclose(gz_) == Z_OK;
            gz_ = nullptr;
        }
        if (stream_.is_open()) {
            stream_.clear();
            stream_.close();
            ok = !stream_.fail();
        }
        if (!ok && error) *error = "failed closing FASTQ: " + path_;
        return ok;
    }

    bool read_record(CbqWriterSegment* record, bool* got_record, std::string* error) {
        got_record = got_record == NULL ? &local_got_record_ : got_record;
        *got_record = false;
        std::string plus;

        if (!getline(&record->header_payload, error)) {
            return error->empty();
        }
        *got_record = true;
        ++record_ordinal_;
        if (!getline(&record->sequence, error) ||
            !getline(&plus, error) ||
            !getline(&record->quality, error)) {
            if (error->empty()) {
                *error = "truncated FASTQ at " + parse_error_context(path_, record_ordinal_);
            }
            return false;
        }
        if (record->header_payload.empty() || record->header_payload[0] != '@') {
            *error = "FASTQ header does not start with @ at " +
                     parse_error_context(path_, record_ordinal_);
            return false;
        }
        if (plus.empty() || plus[0] != '+') {
            *error = "FASTQ plus line does not start with + at " +
                     parse_error_context(path_, record_ordinal_);
            return false;
        }
        if (record->sequence.size() != record->quality.size()) {
            std::ostringstream msg;
            msg << "FASTQ sequence/quality length mismatch at "
                << parse_error_context(path_, record_ordinal_)
                << ": sequence=" << record->sequence.size()
                << " quality=" << record->quality.size();
            *error = msg.str();
            return false;
        }
        return true;
    }

    uint64_t record_ordinal() const {
        return record_ordinal_;
    }

private:
    bool getline(std::string* line, std::string* error) {
        line->clear();
        if (gzip_) {
            return getline_gzip(line, error);
        }

        if (!std::getline(stream_, *line)) {
            if (stream_.eof() && !stream_.bad()) {
                error->clear();
                return false;
            }
            *error = "failed while reading FASTQ: " + path_;
            return false;
        }
        ++line_number_;
        if (!line->empty() && (*line)[line->size() - 1] == '\r') {
            line->resize(line->size() - 1);
        }
        return true;
    }

    bool getline_gzip(std::string* line, std::string* error) {
        char buffer[65536];
        while (true) {
            char* result = gzgets(gz_, buffer, static_cast<int>(sizeof(buffer)));
            if (!result) {
                int zerr = Z_OK;
                const char* zmsg = gzerror(gz_, &zerr);
                if (gzeof(gz_) && (zerr == Z_OK || zerr == Z_STREAM_END)) {
                    error->clear();
                    if (line->empty()) return false;
                    ++line_number_;
                    if (line->back() == '\r') line->pop_back();
                    return true;
                }
                std::ostringstream msg;
                msg << "failed while reading gzip FASTQ " << path_;
                if (zmsg != NULL) {
                    msg << ": " << zmsg;
                }
                *error = msg.str();
                return false;
            }

            const size_t len = std::strlen(buffer);
            line->append(buffer, len);
            if (!line->empty() && (*line)[line->size() - 1] == '\n') {
                line->resize(line->size() - 1);
                if (!line->empty() && (*line)[line->size() - 1] == '\r') {
                    line->resize(line->size() - 1);
                }
                ++line_number_;
                return true;
            }
        }
    }

    std::string path_;
    bool gzip_;
    gzFile gz_;
    std::ifstream stream_;
    uint64_t line_number_;
    uint64_t record_ordinal_;
    bool local_got_record_;
};

struct Options {
    std::vector<std::string> read_files;
    std::string output;
    int compression_level;
    uint64_t block_size;
    bool validate_read_names;

    Options()
        : compression_level(0),
          block_size(DEFAULT_BLOCK_SIZE),
          validate_read_names(true) {}
};

void usage(std::ostream& out, const char* prog) {
    out << "Usage: " << prog << " --readFilesIn R1.fastq[.gz] [R2.fastq[.gz]] --outFile out.cbq [options]\n"
        << "Options:\n"
        << "  --compressionLevel N, -l N   Zstandard compression level (default: 0)\n"
        << "  --blockSize N                CBQ virtual block size in bytes (default: 1048576)\n"
        << "  --no-validate-read-names     Do not require paired FASTQ read ids to match\n";
}

bool parse_u64(const std::string& text, uint64_t* value) {
    char* end = NULL;
    errno = 0;
    unsigned long long parsed = std::strtoull(text.c_str(), &end, 10);
    if (errno != 0 || end == text.c_str() || *end != '\0') {
        return false;
    }
    *value = static_cast<uint64_t>(parsed);
    return true;
}

bool parse_i32(const std::string& text, int* value) {
    char* end = NULL;
    errno = 0;
    long parsed = std::strtol(text.c_str(), &end, 10);
    if (errno != 0 || end == text.c_str() || *end != '\0' ||
        parsed < std::numeric_limits<int>::min() ||
        parsed > std::numeric_limits<int>::max()) {
        return false;
    }
    *value = static_cast<int>(parsed);
    return true;
}

bool require_value(int argc, char** argv, int* index, std::string* value, std::string* error) {
    if (*index + 1 >= argc) {
        *error = std::string("missing value for ") + argv[*index];
        return false;
    }
    ++(*index);
    *value = argv[*index];
    return true;
}

bool parse_args(int argc, char** argv, Options* opts, std::string* error) {
    for (int ii = 1; ii < argc; ++ii) {
        const std::string arg = argv[ii];
        std::string value;
        if (arg == "--help" || arg == "-h") {
            usage(std::cout, argv[0]);
            std::exit(0);
        } else if (arg == "--readFilesIn") {
            while (ii + 1 < argc) {
                const std::string next = argv[ii + 1];
                if (!next.empty() && next[0] == '-') {
                    break;
                }
                ++ii;
                opts->read_files.push_back(argv[ii]);
                if (opts->read_files.size() == 2) {
                    break;
                }
            }
        } else if (arg == "--outFile" || arg == "-o") {
            if (!require_value(argc, argv, &ii, &opts->output, error)) {
                return false;
            }
        } else if (arg == "--compressionLevel" || arg == "-l") {
            if (!require_value(argc, argv, &ii, &value, error) ||
                !parse_i32(value, &opts->compression_level)) {
                *error = "invalid compression level: " + value;
                return false;
            }
        } else if (arg == "--blockSize") {
            if (!require_value(argc, argv, &ii, &value, error) ||
                !parse_u64(value, &opts->block_size) ||
                opts->block_size == 0) {
                *error = "invalid block size: " + value;
                return false;
            }
        } else if (arg == "--no-validate-read-names") {
            opts->validate_read_names = false;
        } else {
            *error = "unknown argument: " + arg;
            return false;
        }
    }

    if (opts->read_files.empty() || opts->read_files.size() > 2) {
        *error = "--readFilesIn requires one or two FASTQ paths";
        return false;
    }
    if (opts->output.empty()) {
        *error = "--outFile is required";
        return false;
    }
    return true;
}

bool encode_fastq_to_cbq(const Options& opts, std::string* error) {
    const bool paired = opts.read_files.size() == 2;
    FastqReader r1(opts.read_files[0]);
    FastqReader r2(paired ? opts.read_files[1] : std::string());
    if (!r1.open(error)) {
        return false;
    }
    if (paired && !r2.open(error)) {
        return false;
    }

    star::CheckedOutput output;
    if (!output.prepare(opts.output, opts.read_files, error)) return false;
    star::input::CbqWriter writer;
    if (!writer.open(output.path(), paired ? 2 : 1, opts.compression_level, opts.block_size, error)) {
        return false;
    }

    // Read directly into reusable writer segments. The writer strips the
    // FASTQ marker once, even when the payload itself starts with '@'.
    std::vector<CbqWriterSegment> segments(opts.read_files.size());
    uint64_t records = 0;
    while (true) {
        bool got1 = false;
        bool got2 = false;
        if (!r1.read_record(&segments[0], &got1, error)) {
            return false;
        }
        if (paired) {
            if (!r2.read_record(&segments[1], &got2, error)) {
                return false;
            }
            if (got1 != got2) {
                *error = "paired FASTQ files have different record counts";
                return false;
            }
        }
        if (!got1) {
            break;
        }

        if (paired && opts.validate_read_names) {
            const std::string id1 = canonical_read_id(trim_fastq_header_payload(segments[0].header_payload));
            const std::string id2 = canonical_read_id(trim_fastq_header_payload(segments[1].header_payload));
            if (id1 != id2) {
                std::ostringstream msg;
                msg << "paired FASTQ read-name mismatch at record " << (records + 1)
                    << ": " << id1 << " vs " << id2;
                *error = msg.str();
                return false;
            }
        }

        if (!writer.add_record(segments, error)) {
            return false;
        }
        ++records;
        if (records % 1000000ULL == 0) {
            std::cerr << "encoded " << records << " records\n";
        }
    }

    if (!r1.close(error) || !r2.close(error) || !writer.finish(error) || !output.publish(error)) {
        return false;
    }
    std::cerr << "encoded " << records << " records to " << opts.output << "\n";
    return true;
}

} // namespace

int main(int argc, char** argv) {
    Options opts;
    std::string error;
    if (!parse_args(argc, argv, &opts, &error)) {
        std::cerr << "ERROR: " << error << "\n\n";
        usage(std::cerr, argv[0]);
        return 2;
    }
    if (!encode_fastq_to_cbq(opts, &error)) {
        std::cerr << "ERROR: " << error << "\n";
        return 1;
    }
    return 0;
}
