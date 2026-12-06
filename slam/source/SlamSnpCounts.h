#ifndef STAR_SLAM_SNP_COUNTS_H
#define STAR_SLAM_SNP_COUNTS_H

#include <algorithm>
#include <cstdint>
#include <unordered_map>

// One observation per callable genomic position after mate consensus.
struct SlamSnpCounts {
    uint32_t coverage;
    uint32_t mismatches;

    SlamSnpCounts(uint32_t coverage = 0, uint32_t mismatches = 0)
        : coverage(coverage), mismatches(mismatches) {}

    void add(const SlamSnpCounts& other) {
        coverage += std::min(other.coverage, UINT32_MAX - coverage);
        mismatches += std::min(other.mismatches, UINT32_MAX - mismatches);
    }

    bool atLimit() const { return coverage == UINT32_MAX; }

    bool operator==(const SlamSnpCounts& other) const {
        return coverage == other.coverage && mismatches == other.mismatches;
    }
};

using SlamSnpPileup = std::unordered_map<uint64_t, SlamSnpCounts>;

#endif
