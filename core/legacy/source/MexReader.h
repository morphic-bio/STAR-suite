#ifndef STAR_MEX_READER_H
#define STAR_MEX_READER_H

// Shared Matrix Market coordinate reader for STAR, Flex and the standalone C
// feature caller. Each record stays on its own line. Count stored records,
// including duplicates and explicit zeros, independently of their values.
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <zlib.h>

typedef struct {
    gzFile file;  // zlib also reads uncompressed input
    uint64_t rows, cols, expected, seen;
    const char *error;
    const char *count_text;  // validated value token, valid until the next read
    char line[8192];
} MexReader;

static inline const char *mex_skip_space(const char *p) {
    while (isspace((unsigned char)*p)) ++p;
    return p;
}

static inline int mex_uint(const char **p, uint64_t *out) {
    char *end;
    const char *start = mex_skip_space(*p);
    if (!isdigit((unsigned char)*start)) return 0;
    errno = 0;
    *out = strtoull(start, &end, 10);
    if (errno || (*end && !isspace((unsigned char)*end))) return 0;
    *p = end;
    return 1;
}

// Accept the integer and real general coordinate formats used by the suite.
// Keep support for older files starting directly with dimensions.
static inline int mex_word(const char **p, const char *word) {
    const char *start = mex_skip_space(*p);
    const size_t n = strlen(word);
    if (strncasecmp(start, word, n) || (start[n] && !isspace((unsigned char)start[n]))) return 0;
    *p = start + n;
    return 1;
}

// Exporters can preserve header metadata while replacing the format banner.
typedef int (*MexCommentFn)(const char *line, void *context);

static inline const char *mex_data_line(MexReader *m, int header, MexCommentFn comment, void *context) {
    while (gzgets(m->file, m->line, sizeof(m->line))) {
        const char *p = mex_skip_space(m->line);
        if (!strchr(m->line, '\n') && !gzeof(m->file)) {
            m->error = "overlong or incomplete line";
            return NULL;
        }
        if (!*p) continue;
        if (*p != '%') return p;
        if (!strncasecmp(p, "%%MatrixMarket", 14)) {
            if (!header || !mex_word(&p, "%%MatrixMarket") || !mex_word(&p, "matrix") ||
                !mex_word(&p, "coordinate") || !(mex_word(&p, "integer") || mex_word(&p, "real")) ||
                !mex_word(&p, "general") || *mex_skip_space(p)) {
                m->error = "invalid Matrix Market banner";
                return NULL;
            }
            header = 0;
        } else if (comment && comment(m->line, context)) {
            m->error = "cannot copy matrix comment";
            return NULL;
        }
    }
    int status;
    gzerror(m->file, &status);
    if (!gzeof(m->file) || (status != Z_OK && status != Z_STREAM_END))
        m->error = "incomplete or unreadable input";
    return NULL;
}

static inline void mex_open_with_comments(MexReader *m, const char *path,
                                          MexCommentFn comment, void *context) {
    memset(m, 0, sizeof(*m));
    m->file = gzopen(path, "rb");
    if (!m->file) {
        m->error = "cannot open input";
        return;
    }
    gzbuffer(m->file, 1 << 16);
    const char *p = mex_data_line(m, 1, comment, context);
    if (!m->error && (!p || !mex_uint(&p, &m->rows) || !mex_uint(&p, &m->cols) ||
        !mex_uint(&p, &m->expected) || *mex_skip_space(p) ||
        m->rows > UINT32_MAX || m->cols > UINT32_MAX))
        m->error = "invalid or missing dimensions";
}

static inline void mex_open(MexReader *m, const char *path) {
    mex_open_with_comments(m, path, NULL, NULL);
}

static inline const char *mex_axes_error(const MexReader *m, size_t features, size_t barcodes) {
    if (m->error) return m->error;
    if (m->rows != features || m->cols != barcodes)
        return "matrix dimensions disagree with feature or barcode count";
    return NULL;
}

// Returns one for a complete entry and zero on EOF or failure. Always check
// mex_close, including after reading the declared number of entries.
static inline int mex_next(MexReader *m, uint32_t *row, uint32_t *col, double *value) {
    if (m->error || !m->file) return 0;
    const char *p = mex_data_line(m, 0, NULL, NULL);
    if (!p) {
        if (!m->error && m->seen != m->expected) m->error = "fewer entries than declared";
        return 0;
    }
    if (m->seen == m->expected) {
        m->error = "more entries than declared";
        return 0;
    }
    uint64_t r, c;
    if (!mex_uint(&p, &r) || !mex_uint(&p, &c) || !r || !c || r > m->rows || c > m->cols) {
        m->error = "invalid or out-of-range coordinate";
        return 0;
    }
    p = mex_skip_space(p);
    char *end;
    errno = 0;
    *value = strtod(p, &end);
    if (errno || p == end || *mex_skip_space(end) || !isfinite(*value) || *value < 0 ||
        strchr(p, 'x') || strchr(p, 'X')) {
        m->error = "invalid count or extra fields";
        return 0;
    }
    m->count_text = p;
    *row = (uint32_t)r;
    *col = (uint32_t)c;
    ++m->seen;
    return 1;
}

// Only the integer-count adapters use this conversion. Solo and the merge
// reader keep their own rounding and truncation policies for real matrices.
static inline int mex_next_count(MexReader *m, uint32_t *row, uint32_t *col, uint32_t *count) {
    double value;
    if (!mex_next(m, row, col, &value)) return 0;
    if (value > UINT32_MAX || value != (uint32_t)value) {
        m->error = "expected unsigned integer count";
        return 0;
    }
    *count = (uint32_t)value;
    return 1;
}

static inline const char *mex_close(MexReader *m) {
    if (m->file) {
        if (gzclose(m->file) != Z_OK && !m->error) m->error = "failed closing input";
        if (!m->error && m->seen != m->expected) m->error = "incomplete matrix";
    }
    m->file = NULL;
    return m->error;
}

#ifdef __cplusplus
#include <string>
#include <stdexcept>

namespace mex {
class Reader {
    MexReader input_;
    std::string path_;
    void fail(const std::string& reason) const {
        throw std::runtime_error("Invalid MEX " + path_ + ": " + reason);
    }
public:
    explicit Reader(const std::string& path) : path_(path) {
        mex_open(&input_, path.c_str());
        if (input_.error) fail(mex_close(&input_));
    }
    Reader(const Reader&) = delete;
    Reader& operator=(const Reader&) = delete;
    ~Reader() { mex_close(&input_); }
    uint32_t rows() const { return input_.rows; }
    uint32_t cols() const { return input_.cols; }
    uint64_t entries() const { return input_.expected; }
    void checkAxes(size_t features, size_t barcodes) const {
        if (const char *error = mex_axes_error(&input_, features, barcodes)) fail(error);
    }
    bool nextCount(uint32_t& row, uint32_t& col, uint32_t& count) {
        if (mex_next_count(&input_, &row, &col, &count)) return true;
        if (const char *error = mex_close(&input_)) fail(error);
        return false;
    }
    bool next(uint32_t& row, uint32_t& col, double& value) {
        if (mex_next(&input_, &row, &col, &value)) return true;
        if (const char *error = mex_close(&input_)) fail(error);
        return false;
    }
};
}
#endif
#endif
