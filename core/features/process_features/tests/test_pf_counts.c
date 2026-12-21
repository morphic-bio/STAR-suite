/**
 * @file test_pf_counts.c
 * @brief Unit tests for pf_counts module
 * 
 * Tests the pf_counts_result structure initialization, cleanup,
 * and basic functionality. Uses a minimal synthetic dataset.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include "../include/pf_counts.h"
#include "../include/pf_umi_weighted.h"
#include "../include/globals.h"
#include "../include/prototypes.h"

/* Test counters */
static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { \
    printf("  Testing %s...", #name); \
    tests_run++; \
    if (test_##name()) { \
        printf(" PASS\n"); \
        tests_passed++; \
    } else { \
        printf(" FAIL\n"); \
    } \
} while(0)

/* ============================================================================
 * Test: pf_counts_result_init
 * ============================================================================ */
static int test_pf_counts_result_init(void) {
    int n_features = 10;
    
    pf_counts_result *result = pf_counts_result_init(n_features);
    if (!result) return 0;
    
    /* Verify fields are initialized */
    if (result->n_features != n_features) {
        pf_counts_result_free(result);
        return 0;
    }
    
    if (!result->barcode_to_deduped_hash) {
        pf_counts_result_free(result);
        return 0;
    }
    
    if (!result->feature_hist) {
        pf_counts_result_free(result);
        return 0;
    }
    
    if (!result->total_deduped_counts || !result->total_barcoded_counts) {
        pf_counts_result_free(result);
        return 0;
    }
    
    /* Verify all histograms are NULL initially */
    for (int i = 0; i <= n_features; i++) {
        if (result->feature_hist[i] != NULL) {
            pf_counts_result_free(result);
            return 0;
        }
    }
    
    /* Verify counts arrays are zeroed */
    for (int i = 0; i <= n_features; i++) {
        if (result->total_deduped_counts[i] != 0 || 
            result->total_barcoded_counts[i] != 0) {
            pf_counts_result_free(result);
            return 0;
        }
    }
    
    pf_counts_result_free(result);
    return 1;
}

/* ============================================================================
 * Test: pf_counts_result_free_null
 * Verify that freeing NULL is safe
 * ============================================================================ */
static int test_pf_counts_result_free_null(void) {
    /* Should not crash */
    pf_counts_result_free(NULL);
    return 1;
}

/* ============================================================================
 * Test: pf_counts_result_reset_histograms
 * ============================================================================ */
static int test_pf_counts_result_reset_histograms(void) {
    int n_features = 5;
    
    pf_counts_result *result = pf_counts_result_init(n_features);
    if (!result) return 0;
    
    /* Manually add some histogram data */
    result->feature_hist[1] = vec_u32_init();
    vec_u32_set(result->feature_hist[1], 0, 10);
    vec_u32_set(result->feature_hist[1], 1, 20);
    
    result->feature_hist[2] = vec_u32_init();
    vec_u32_set(result->feature_hist[2], 0, 5);
    
    result->total_deduped_counts[1] = 100;
    result->total_barcoded_counts[1] = 200;
    
    /* Reset */
    pf_counts_result_reset_histograms(result);
    
    /* Verify histograms are cleared */
    for (int i = 0; i <= n_features; i++) {
        if (result->feature_hist[i] != NULL) {
            pf_counts_result_free(result);
            return 0;
        }
    }
    
    /* Verify counts are reset */
    if (result->total_deduped_counts[1] != 0 ||
        result->total_barcoded_counts[1] != 0) {
        pf_counts_result_free(result);
        return 0;
    }
    
    pf_counts_result_free(result);
    return 1;
}

/* ============================================================================
 * Test: pf_counts_result_with_hash
 * Verify manual insertion into the hash works
 * ============================================================================ */
static int test_pf_counts_result_with_hash(void) {
    int n_features = 3;
    
    pf_counts_result *result = pf_counts_result_init(n_features);
    if (!result) return 0;
    
    /* Manually insert a barcode with feature counts */
    uint32_t barcode_key = 0x12345678;
    khash_t(u32u32) *inner_hash = kh_init(u32u32);
    
    /* Add counts for feature 1 and 2 */
    int ret;
    khint_t k1 = kh_put(u32u32, inner_hash, 1, &ret);
    kh_val(inner_hash, k1) = 10;
    
    khint_t k2 = kh_put(u32u32, inner_hash, 2, &ret);
    kh_val(inner_hash, k2) = 20;
    
    /* Insert into barcode_to_deduped_hash */
    khint_t kb = kh_put(u32ptr, result->barcode_to_deduped_hash, barcode_key, &ret);
    kh_val(result->barcode_to_deduped_hash, kb) = inner_hash;
    
    /* Verify we can retrieve it */
    khint_t kget = kh_get(u32ptr, result->barcode_to_deduped_hash, barcode_key);
    if (kget == kh_end(result->barcode_to_deduped_hash)) {
        pf_counts_result_free(result);
        return 0;
    }
    
    khash_t(u32u32) *retrieved = (khash_t(u32u32)*)kh_val(result->barcode_to_deduped_hash, kget);
    if (kh_size(retrieved) != 2) {
        pf_counts_result_free(result);
        return 0;
    }
    
    /* Free should handle the nested hash */
    pf_counts_result_free(result);
    return 1;
}

/* The middle UMI both accepts a read and moves its own two reads.
 * Reusing a frozen hash must give one connected, two legacy or three raw UMI molecules. */
static int test_reuse_raw_hash(void) {
    data_structures hashes = {0};
    initialize_data_structures(&hashes);
    initseq2Code();
    initcode2seq();
    feature_counts cell = {0};
    feature_umi_counts nodes[3] = {0};
    char *seq[] = {"ACGTACGTACGT", "CCGTACGTACGT", "CGGTACGTACGT"};
    string2code("AAACCCAAGAAACCAT", barcode_length, cell.sequence_code);
    uint32_t cb = feature_barcode_key(cell.sequence_code, barcode_code_length);
    int ret;
    khint_t k = kh_put(u32ptr, hashes.filtered_hash, cb, &ret);
    assert(ret > 0);
    kh_val(hashes.filtered_hash, k) = &cell;
    for (int i = 0; i < 3; ++i) {
        feature_umi_counts *node = &nodes[i];
        memcpy(node->sequence_umi_code, cell.sequence_code, barcode_code_length);
        string2code(seq[i], umi_length, node->sequence_umi_code + barcode_code_length);
        node->inline_feature = 1;
        node->inline_count = 1u << i;
        node->visited = 1;  // Simulate a previous traversal on entry.
        uint64_t key;
        memcpy(&key, node->sequence_umi_code, sizeof(key));
        k = kh_put(u64ptr, hashes.sequence_umi_hash, key, &ret);
        assert(ret > 0);
        kh_val(hashes.sequence_umi_hash, k) = node;
    }
    int ok = 1;
    const pf_umi_mode modes[] = {PF_UMI_CONNECTED, PF_UMI_WEIGHTED, PF_UMI_LEGACY, PF_UMI_UNIQUE,
                                 PF_UMI_LEGACY, PF_UMI_WEIGHTED, PF_UMI_CONNECTED};
    for (size_t i = 0; i < sizeof(modes) / sizeof(modes[0]); ++i) {
        pf_umi_policy policy = {modes[i], 0};
        const unsigned expected = pf_umi_uses_raw(modes[i]) ? 3 : modes[i] == PF_UMI_LEGACY ? 2 : 1;
        pf_counts_result *result = pf_umi_uses_raw(modes[i]) ?
            pf_build_deduped_counts_policy(&hashes, number_of_features, 1, 0, policy) :
            pf_build_deduped_counts_mode(&hashes, number_of_features, 1, 0, modes[i] == PF_UMI_LEGACY);
        if (!result) { ok = 0; break; }
        khash_t(u32ptr) *by_cell = result->barcode_to_deduped_hash;
        k = kh_get(u32ptr, by_cell, cb);
        khash_t(u32u32) *counts = k == kh_end(by_cell) ? NULL : kh_val(by_cell, k);
        if (!counts || kh_size(counts) != 1) ok = 0;
        else {
            k = kh_get(u32u32, counts, 1);
            if (k == kh_end(counts) || kh_val(counts, k) != expected) ok = 0;
        }
        pf_counts_result_free(result);
    }
    destroy_data_structures(&hashes);
    return ok;
}

/* Map every integer in the draw range to a feature, then test the seeded distribution. */
static int test_weighted_vote(void) {
    const unsigned char packed[8] = {1, 2, 3, 4, 5, 6, 7, 0};
    const uint32_t counts[] = {0, 4, 0, 3, 2};
    const uint32_t expected[] = {1, 1, 1, 1, 3, 3, 3, 4, 4};
    for (int draw = 0; draw < 9; ++draw)
        if (pf_umi_pick(counts, 4, draw) != expected[draw]) return 0;
    const uint32_t large[] = {0, UINT32_MAX, UINT32_MAX};
    if (pf_umi_pick(large, 2, UINT64_C(2) * UINT32_MAX - 1) != 2) return 0;

    unsigned wins[5] = {0};
    for (uint64_t seed = 0; seed < 90000; ++seed) {
        uint64_t draw = pf_umi_draw(packed, seed, 9);
        if (draw >= 9 || draw != pf_umi_draw(packed, seed, 9)) return 0;
        ++wins[pf_umi_pick(counts, 4, draw)];
    }
    for (int i = 0; i <= 4; ++i)
        if (abs((int)wins[i] - (int)counts[i] * 10000) > 600) return 0;

    /* A production draw holds the seed constant and varies the sequence.
     * Check both halves of the packed key independently. */
    for (int offset = 0; offset <= 4; offset += 4) {
        unsigned char key[8] = {0x13, 0x42, 0x91, 0xff, 0x6c, 0x23, 0x01, 0};
        memset(wins, 0, sizeof(wins));
        for (unsigned group = 0; group < 90000; ++group) {
            key[offset] = (unsigned char)(group >> 16);
            key[offset + 1] = (unsigned char)(group >> 8);
            key[offset + 2] = (unsigned char)group;
            uint64_t draw = pf_umi_draw(key, 20261220, 9);
            ++wins[pf_umi_pick(counts, 4, draw)];
        }
        for (int i = 0; i <= 4; ++i)
            if (abs((int)wins[i] - (int)counts[i] * 10000) > 600) return 0;
    }
    return 1;
}

int main(int argc, char **argv) {
    (void)argc;
    (void)argv;
    
    printf("Running pf_counts unit tests...\n\n");
    
    /* Initialize globals that may be needed */
    barcode_length = 16;
    barcode_code_length = 4;
    number_of_features = 10;
    
    TEST(pf_counts_result_init);
    TEST(pf_counts_result_free_null);
    TEST(pf_counts_result_reset_histograms);
    TEST(pf_counts_result_with_hash);
    TEST(reuse_raw_hash);
    TEST(weighted_vote);
    
    printf("\n%d/%d tests passed\n", tests_passed, tests_run);
    
    return (tests_passed == tests_run) ? 0 : 1;
}
