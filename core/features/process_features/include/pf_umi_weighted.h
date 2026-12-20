#ifndef PF_UMI_WEIGHTED_H
#define PF_UMI_WEIGHTED_H

#include <stdint.h>

/* SplitMix64 finalizer. Keep a separate, deterministic stream for each
 * corrected barcode / raw UMI so other groups and worker order cannot
 * shift this group's draw. The unsigned arithmetic wraps modulo 2^64. */
static inline uint64_t pf_umi_mix(uint64_t x) {
    x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}

static inline uint64_t pf_umi_draw(const unsigned char packed[8], uint64_t seed, uint64_t total) {
    /* Interpret the zero-padded packed bytes in sequence order on every host. */
    uint64_t key = 0;
    for (int i = 0; i < 8; ++i) key = (key << 8) | packed[i];
    const uint64_t step = UINT64_C(0x9e3779b97f4a7c15);
    uint64_t state = key ^ pf_umi_mix(seed + step);
    /* Discard the short interval at the start of [0, 2^64) to avoid modulo bias.
     * The caller supplies a positive read total. */
    const uint64_t reject = -total % total;
    uint64_t draw;
    do {
        state += step;
        draw = pf_umi_mix(state);
    } while (draw < reject);
    return draw % total;
}

/* Traverse the reference in stable feature order, never hash bucket order.
 * Each read owns one integer in [0, total). The caller supplies the sum. */
static inline uint32_t pf_umi_pick(const uint32_t *counts, int n_features, uint64_t draw) {
    for (int i = 1; i <= n_features; ++i) {
        if (draw < counts[i]) return (uint32_t)i;
        draw -= counts[i];
    }
    return 0;
}

#endif
