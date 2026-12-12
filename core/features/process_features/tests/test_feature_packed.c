#include "../../feature_packed.h"
#include <assert.h>
#include <stdio.h>

static uint64_t original, admitted[48];
static int prefix, calls, accepted;

/* Compare each candidate to an independently modified base string. Test
 * admission order and rejected neighbors, including a nonzero CB prefix. */
static char visit(uint64_t key, uint32_t *counts, struct data_structures *hashes) {
    assert(!hashes);
    assert(*counts == (uint32_t)calls);
    unsigned char *src = (unsigned char *)&original;
    unsigned char *dst = (unsigned char *)&key;
    assert(memcmp(src, dst, prefix) == 0);
    char before[33], after[33];
    code2string(src + prefix, before, 8 - prefix);
    code2string(dst + prefix, after, 8 - prefix);
    int position = calls / 3;
    const char *bases = "ACGT";
    int base = strchr(bases, before[position]) - bases;
    before[position] = bases[base ^ (1 + calls % 3)];
    assert(!strcmp(before, after));
    ++*counts;
    if (++calls % 3 == 2) return 0;
    admitted[accepted++] = key;
    return 1;
}

int main(void) {
    assert(feature_packed_lengths_fit(16, 16));
    assert(feature_packed_lengths_fit(12, 10));
    assert(!feature_packed_lengths_fit(17, 10));
    assert(!feature_packed_lengths_fit(16, 17));
    const unsigned char packed[] = {0xc1, 0x82, 0x43, 0xe4};
    for (int bytes = 1; bytes <= 4; ++bytes) {
        uint32_t key = feature_barcode_key(packed, bytes);
        assert(!memcmp(&key, packed, bytes));
        for (int i = bytes; i < 4; ++i) assert(((unsigned char *)&key)[i] == 0);
    }
    initseq2Code();
    initcode2seq();
    initdiff2hamming(diff2Hamming);
    for (int byte = 0; byte < 256; ++byte) {
        unsigned char code = byte;
        char decoded[FEATURE_LABEL_SIZE(1)];
        code2string(&code, decoded, 1);
        int distance = 0;
        for (int j = 0; j < 4; ++j) {
            assert(decoded[j] == "ACGT"[(byte >> (6 - 2*j)) & 3]);
            distance += decoded[j] != 'A';
        }
        assert(!decoded[4] && diff2Hamming[byte] == distance);
        for (int n = 0; n <= 4; ++n) {
            unsigned char packed[2] = {0xff, 0xff};
            assert(FEATURE_PACKED_BYTES(n) == (n != 0));
            assert(string2code(decoded, n, packed) == (n != 0));
            assert(packed[1] == 0xff);
            if (n) assert(packed[0] == (byte & (0xff << (8 - 2*n))));
            else assert(packed[0] == 0xff);
            char bounded[6] = "xxxxx";
            bounded[5] = 'x';
            feature_decode_bases(&code, bounded, n);
            assert(memcmp(bounded, decoded, n) == 0);
            assert(!bounded[n] && bounded[n + 1] == 'x');
        }
    }
    assert(FEATURE_LABEL_SIZE(FEATURE_PACKED_BYTES(13)) == 17);
    unsigned char other;
    assert(string2code("Nac?", 4, &other) == 1 && !other);
    for (prefix = 2; prefix <= 4; ++prefix) {
        for (int n = 1; n <= 16; ++n) {
            original = UINT64_C(0x49bfe15a1bb42e5c);
            uint32_t count = 0;
            uint64_t neighbors[48];
            accepted = calls = 0;
            int found = feature_umi_neighbors(original, prefix, n, neighbors, &count, NULL, visit);
            assert(calls == 3*n && found == accepted && found == 2*n);
            assert(!memcmp(admitted, neighbors, found * sizeof(*neighbors)));
        }
    }
    char read[] = "TTACGTGCT";
    assert(feature_barcode_start(read, 2, 4, 3) == read + 2);
    assert(!feature_barcode_start(read, -1, 4, 3));
    assert(!feature_barcode_start(read, 3, 4, 3));
    unsigned char positions[] = {3, 0, 2}, scores[3];
    assert(feature_rescue_qualities("xxABCDIII", 2, positions, 3, scores));
    assert(!memcmp(scores, "DAC", 3));
    assert(!feature_rescue_qualities("xxABC", 2, positions, 3, scores));
    puts("PASS feature packing, bounded decoding, ordered UMI neighbors and rescue offsets");
    return 0;
}
