#include "pf_umi_quality.h"
#include "pf_umi_weighted.h"
#include "globals.h"

/* Keep the normal UMI record and its memory pool unchanged. Only quality
 * modes allocate a sparse cell-UMI table for each observed guide. */
typedef struct {
    uint64_t umi, guide;
    uint32_t reads, length;
} quality_sum;

KHASH_INIT(qsum, uint64_t, quality_sum, 1, kh_int64_hash_func, kh_int64_hash_equal)

struct pf_quality_table {
    uint32_t n;
    khash_t(qsum) *features[];
};

static int sum_phred(const char *q, unsigned start, unsigned length, uint32_t *out) {
    if (!q || !length || length > LINE_LENGTH || start > LINE_LENGTH ||
        strcspn(q, "\r\n") < (size_t)start + length) return -1;
    uint32_t sum = 0;
    for (unsigned i = 0; i < length; ++i) {
        unsigned char ch = q[start + i];
        if (ch < 33 || ch > 126) return -1;
        sum += ch - 33;
    }
    *out = sum;
    return 0;
}

int pf_read_phred(pf_read_quality *out, const char *barcode_q, int umi_pos, int umi_len,
                  const char *feature_q, unsigned pos, unsigned length) {
    out->length = length;
    return sum_phred(barcode_q, umi_pos, umi_len, &out->umi) ||
           sum_phred(feature_q, pos, length, &out->guide);
}

static int add_sum(data_structures *hashes, uint64_t key, uint32_t feature, quality_sum add) {
    if (hashes->quality_failed || !feature || feature > (uint32_t)number_of_features) return -1;
    struct pf_quality_table *table = hashes->quality;
    if (!table) {
        table = calloc(1, sizeof(*table) + ((size_t)number_of_features + 1) * sizeof(*table->features));
        if (!table) return -1;
        table->n = number_of_features;
        hashes->quality = table;
    }
    if (feature > table->n) return -1;
    khash_t(qsum) *map = table->features[feature];
    if (!map) {
        map = kh_init(qsum);
        if (!map) return -1;
        table->features[feature] = map;
    }
    int inserted;
    khint_t k = kh_put(qsum, map, key, &inserted);
    if (inserted < 0) return -1;
    quality_sum *sum = &kh_val(map, k);
    if (inserted) *sum = add;
    else {
        if (sum->length != add.length || sum->reads > UINT32_MAX - add.reads) return -1;
        sum->reads += add.reads;
        sum->umi += add.umi;
        sum->guide += add.guide;
    }
    return 0;
}

void pf_quality_add(data_structures *hashes, uint64_t key, uint32_t feature,
                    const pf_read_quality *read) {
    quality_sum add = {read->umi, read->guide, 1, read->length};
    if (add_sum(hashes, key, feature, add)) hashes->quality_failed = 1;
}

void pf_quality_merge(data_structures *dst, const data_structures *src) {
    dst->quality_failed |= src->quality_failed;
    const struct pf_quality_table *table = src->quality;
    if (!table || dst->quality_failed) return;
    for (uint32_t i = 1; i <= table->n; ++i) {
        khash_t(qsum) *map = table->features[i];
        if (!map) continue;
        for (khint_t j = kh_begin(map); j != kh_end(map); ++j) {
            if (kh_exist(map, j) && add_sum(dst, kh_key(map, j), i, kh_val(map, j))) {
                dst->quality_failed = 1;
                return;
            }
        }
    }
}

void pf_quality_destroy(struct pf_quality_table *table) {
    if (!table) return;
    for (uint32_t i = 1; i <= table->n; ++i)
        if (table->features[i]) kh_destroy(qsum, table->features[i]);
    free(table);
}

/* Depth and UMI length are equal among candidates. Compare guide means
 * by exact cross multiplication. Even 2^32 reads at Q93 and two factors
 * of LINE_LENGTH (1024) fit in uint64_t. */
static int compare(const quality_sum *a, const quality_sum *b) {
    if (a->umi != b->umi) return a->umi > b->umi ? 1 : -1;
    uint64_t x = a->guide * b->length, y = b->guide * a->length;
    return (x > y) - (x < y);
}

int pf_quality_pick(const struct pf_quality_table *table, uint64_t key,
                    const uint32_t *counts, uint32_t max_reads, pf_umi_policy policy) {
    if (!table || table->n != (uint32_t)number_of_features) return -1;
    const quality_sum *best = NULL;
    int first = 0;
    uint32_t tied = 0;
    for (uint32_t i = 1; i <= table->n; ++i) {
        if (counts[i] != max_reads) continue;
        khash_t(qsum) *map = table->features[i];
        if (!map) return -1;
        khint_t k = kh_get(qsum, map, key);
        if (k == kh_end(map)) return -1;
        const quality_sum *q = &kh_val(map, k);
        if (q->reads != max_reads || !q->length) return -1;
        int rank = best ? compare(q, best) : 1;
        if (rank > 0) {
            best = q;
            first = (int)i;
            tied = 1;
        } else if (!rank) ++tied;
    }
    if (!tied) return -1;
    if (tied == 1) return first;
    if (policy.mode == PF_UMI_QUALITY_DROP) return 0;

    /* Draw only among the final leaders, in stable reference order. */
    uint64_t pick = pf_umi_draw((const unsigned char *)&key, policy.seed, tied);
    for (uint32_t i = first; i <= table->n; ++i) {
        if (counts[i] != max_reads) continue;
        khash_t(qsum) *map = table->features[i];
        const quality_sum *q = &kh_val(map, kh_get(qsum, map, key));
        if (!compare(q, best) && pick-- == 0) return (int)i;
    }
    return -1;
}
