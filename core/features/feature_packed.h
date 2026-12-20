#ifndef STAR_SUITE_FEATURE_PACKED_H
#define STAR_SUITE_FEATURE_PACKED_H

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Also used for compile-time buffer sizes. */
#define FEATURE_PACKED_BYTES(bases) (((bases) + 3) / 4)
/* Full-byte barcode labels, including terminal A padding, are also the
 * external filter keys. Include space for their terminating NUL. */
#define FEATURE_LABEL_SIZE(bytes) (4 * (bytes) + 1)

extern unsigned char seq2code[256];
extern char code2seq[256][4];
extern unsigned char diff2Hamming[256];

void initseq2Code(void);
void initcode2seq(void);
void initdiff2hamming(unsigned char *difference);
int string2code(char *string, int sequence_length, unsigned char *code);
/* Keep the byte-count ABI for full-byte decoding. Logical strings require
 * exactly bases + 1 bytes, even if their last packed byte has padding. */
void code2string(unsigned char *code, char *string, int bytes);
void feature_decode_bases(const unsigned char *code, char *string, int bases);

/* A packed barcode can immediately precede another barcode or a UMI.
 * Zero-extend only the configured bytes, keeping the native 4-byte key. */
#define FEATURE_BARCODE_MAX_BASES (4 * (int)sizeof(uint32_t))

static inline int feature_packed_lengths_fit(int barcode, int umi) {
    return barcode > 0 && barcode <= FEATURE_BARCODE_MAX_BASES &&
           umi >= 0 && umi <= 4 * ((int)sizeof(uint64_t) - FEATURE_PACKED_BYTES(barcode));
}

static inline uint32_t feature_barcode_key(const void *packed, int bytes) {
    uint32_t key = 0;
    switch (bytes) {
        case 4: memcpy(&key, packed, 4); break;
        case 3: memcpy(&key, packed, 3); break;
        case 2: memcpy(&key, packed, 2); break;
        case 1: memcpy(&key, packed, 1); break;
        default: abort(); /* Length must be validated at whitelist load. */
    }
    return key;
}

static inline unsigned feature_base_shift(int base) {
    return 6 - 2 * (base % 4);
}

/* Substitute exactly one base in the UMI, leaving the CB and padding intact. */
static inline uint64_t feature_umi_substitution(uint64_t key, int barcode_bytes,
                                                int base, unsigned difference) {
    unsigned char *umi = (unsigned char *)&key + barcode_bytes;
    umi[base / 4] ^= difference << feature_base_shift(base);
    return key;
}

/* The caller owns the graph and updates counts/visited state on admission.
 * Visit in the original base and XOR order, leaving CB and padding intact. */
struct data_structures;
typedef char (*feature_visit_fn)(uint64_t, uint32_t *, struct data_structures *);

static inline int feature_umi_neighbors(uint64_t key, int barcode_bytes, int bases,
                                        uint64_t *neighbors, uint32_t *counts,
                                        struct data_structures *hashes, feature_visit_fn visit) {
    int n = 0;
    for (int base = 0; base < bases; ++base) {
        for (unsigned diff = 1; diff <= 3; ++diff) {
            uint64_t candidate = feature_umi_substitution(key, barcode_bytes, base, diff);
            if (visit(candidate, counts, hashes)) neighbors[n++] = candidate;
        }
    }
    return n;
}

static inline char *feature_barcode_start(char *read, int offset, int cb, int umi) {
    if (offset < 0 || strlen(read) < (size_t)offset + cb + umi) return NULL;
    return read + offset;
}

/* Candidate mismatch positions are relative to the barcode in R1. */
static inline int feature_rescue_qualities(const char *quality, int offset,
                                           const unsigned char *positions, int n,
                                           unsigned char *scores) {
    if (!quality || offset < 0) return 0;
    const size_t length = strlen(quality);
    for (int i = 0; i < n; ++i) {
        const size_t pos = (size_t)offset + positions[i];
        if (pos >= length) return 0;
        scores[i] = (unsigned char)quality[pos];
    }
    return 1;
}

#ifdef __cplusplus
}
#endif
#endif
