#include "../include/pf_umi_legacy.h"
#include "../include/globals.h"

/* Both arrays use one-based indices, even across reallocations. */
static void *grow(void *ptr, size_t *capacity, size_t item_size) {
    if (*capacity > SIZE_MAX / 2) return NULL;
    size_t next = *capacity ? *capacity * 2 : 16;
    if (next > SIZE_MAX / item_size) return NULL;
    void *larger = realloc(ptr, next * item_size);
    if (larger) *capacity = next;
    return larger;
}

static int discover(pf_umi_groups *groups, khint_t bucket, feature_umi_counts *entry) {
    if (entry->visited) return 0;
    if (groups->size == UINT32_MAX) return -1;
    if (groups->size + 1 >= groups->node_capacity) {
        void *nodes = grow(groups->nodes, &groups->node_capacity, sizeof(*groups->nodes));
        if (!nodes) return -1;
        groups->nodes = nodes;
    }
    entry->visited = ++groups->size;
    groups->nodes[groups->size] = (pf_umi_destination){bucket, 0};
    return 0;
}

static uint32_t support(const feature_umi_counts *entry, uint32_t feature) {
    if (!entry->counts)
        return entry->inline_feature == feature ? entry->inline_count : 0;
    khint_t j = kh_get(u32u32, entry->counts, feature);
    return j == kh_end(entry->counts) ? 0 : kh_val(entry->counts, j);
}

static int route(pf_umi_groups *groups, const feature_umi_counts *source,
                 const feature_umi_counts *const *neighbors, int n,
                 uint32_t feature, uint32_t reads) {
    const feature_umi_counts *dest = source;
    uint32_t best = reads;
    for (int i = 0; i < n; ++i) {
        uint32_t other = support(neighbors[i], feature);
        // A/C/G/T occupy ascending two-bit codes, first base in the high
        // bits. Compare bytes in sequence order, never as native integers.
        // Ties between different features are handled later by the vote.
        if (other > best ||
            (other == best && other != 0 &&
             memcmp(neighbors[i]->sequence_umi_code + barcode_code_length,
                    dest->sequence_umi_code + barcode_code_length, umi_code_length) > 0)) {
            best = other;
            dest = neighbors[i];
        }
    }
    if (groups->used + 1 >= groups->vote_capacity) {
        void *votes = grow(groups->votes, &groups->vote_capacity, sizeof(*groups->votes));
        if (!votes) return -1;
        groups->votes = votes;
    }
    pf_umi_destination *target = &groups->nodes[dest->visited];
    groups->votes[++groups->used] = (pf_umi_vote){feature, reads, target->head};
    target->head = groups->used;
    return 0;
}

int pf_group_legacy_component(khash_t(u64ptr) *raw, khint_t start, pf_umi_groups *groups) {
    groups->size = groups->used = 0;
    if (discover(groups, start, kh_val(raw, start))) return -1;
    // Every possible destination is in this component. Use the growing node
    // array as a queue. Only the direct neighbors can receive a source vote.
    for (size_t i = 1; i <= groups->size; ++i) {
        khint_t k = groups->nodes[i].bucket;
        uint64_t key = kh_key(raw, k);
        const feature_umi_counts *entry = kh_val(raw, k);
        const feature_umi_counts *neighbors[3 * 4 * sizeof(uint64_t)];
        int n = 0;
        for (int base = 0; base < umi_length; ++base) {
            for (unsigned diff = 1; diff <= 3; ++diff) {
                uint64_t candidate = feature_umi_substitution(key, barcode_code_length, base, diff);
                khint_t j = kh_get(u64ptr, raw, candidate);
                if (j == kh_end(raw)) continue;
                feature_umi_counts *other = kh_val(raw, j);
                if (discover(groups, j, other)) return -1;
                neighbors[n++] = other;
            }
        }
        if (!entry->counts) {
            if (route(groups, entry, neighbors, n, entry->inline_feature, entry->inline_count))
                return -1;
        } else {
            for (khint_t j = kh_begin(entry->counts); j != kh_end(entry->counts); ++j) {
                if (!kh_exist(entry->counts, j)) continue;
                if (route(groups, entry, neighbors, n, kh_key(entry->counts, j),
                          kh_val(entry->counts, j))) return -1;
            }
        }
    }
    return 0;
}

void pf_free_umi_groups(pf_umi_groups *groups) {
    free(groups->nodes);
    free(groups->votes);
    *groups = (pf_umi_groups){0};
}
