#include "../include/pf_umi_legacy.h"
#include "../include/globals.h"

/* Source counts stay frozen until every (cell, UMI, feature) has chosen its
 * destination. Each destination is an existing raw key in the same cell.
 * Use the raw hash bucket as an index, without copying the hash or modifying
 * its visitation flags. Only the legacy path allocates this scratch space. */
static char present(uint64_t key, uint32_t *unused, data_structures *hashes) {
    (void)unused;
    khash_t(u64ptr) *raw = hashes->sequence_umi_hash;
    return kh_get(u64ptr, raw, key) != kh_end(raw);
}

static uint32_t support(const feature_umi_counts *entry, uint32_t feature) {
    if (!entry->counts)
        return entry->inline_feature == feature ? entry->inline_count : 0;
    khint_t j = kh_get(u32u32, entry->counts, feature);
    return j == kh_end(entry->counts) ? 0 : kh_val(entry->counts, j);
}

static void route(pf_umi_groups *groups, const khash_t(u64ptr) *raw, khint_t source,
                  const khint_t *neighbors, int n, uint32_t feature, uint32_t reads) {
    khint_t dest = source;
    uint32_t best = reads;
    for (int i = 0; i < n; ++i) {
        uint32_t other = support(kh_val(raw, neighbors[i]), feature);
        if (other > best) {
            best = other;
            dest = neighbors[i];
        } else if (other == best) {
            // No unique stronger neighbor. A later, stronger one can still win.
            dest = source;
        }
    }
    size_t i = ++groups->used; // zero terminates each list
    groups->votes[i] = (pf_umi_vote){feature, reads, groups->heads[dest]};
    groups->heads[dest] = i;
}

int pf_group_legacy_umis(data_structures *hashes, pf_umi_groups *groups) {
    khash_t(u64ptr) *raw = hashes->sequence_umi_hash;
    if (!kh_size(raw)) return 0;
    size_t n_votes = 1;
    for (khint_t k = kh_begin(raw); k != kh_end(raw); ++k) {
        if (!kh_exist(raw, k)) continue;
        const feature_umi_counts *entry = kh_val(raw, k);
        size_t n = entry->counts ? kh_size(entry->counts) : 1;
        if (n > SIZE_MAX - n_votes) return -1;
        n_votes += n;
    }
    groups->heads = calloc(kh_end(raw), sizeof(*groups->heads));
    groups->votes = calloc(n_votes, sizeof(*groups->votes));
    if (!groups->heads || !groups->votes) {
        pf_free_umi_groups(groups);
        return -1;
    }

    for (khint_t k = kh_begin(raw); k != kh_end(raw); ++k) {
        if (!kh_exist(raw, k)) continue;
        const feature_umi_counts *entry = kh_val(raw, k);
        // At most three substitutions per base of the packed key.
        uint64_t keys[3 * 4 * sizeof(uint64_t)];
        khint_t neighbors[3 * 4 * sizeof(uint64_t)];
        int n = feature_umi_neighbors(kh_key(raw, k), barcode_code_length, umi_length,
                                      keys, NULL, hashes, present);
        for (int i = 0; i < n; ++i)
            neighbors[i] = kh_get(u64ptr, raw, keys[i]);

        if (!entry->counts) {
            route(groups, raw, k, neighbors, n, entry->inline_feature, entry->inline_count);
        } else {
            for (khint_t j = kh_begin(entry->counts); j != kh_end(entry->counts); ++j) {
                if (kh_exist(entry->counts, j))
                    route(groups, raw, k, neighbors, n, kh_key(entry->counts, j), kh_val(entry->counts, j));
            }
        }
    }
    return 0;
}

void pf_free_umi_groups(pf_umi_groups *groups) {
    free(groups->votes);
    free(groups->heads);
}
