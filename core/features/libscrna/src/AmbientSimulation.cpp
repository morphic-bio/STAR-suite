/**
 * @file AmbientSimulation.cpp
 * @brief Monte Carlo simulation of cells drawn from the ambient profile
 */

#include "AmbientSimulation.h"
#include "ParallelTasks.h"
#include "pcg_random.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <string>

namespace scrna {
namespace {

const uint32_t kBatch = 64;      // simulations per task
const unsigned kGuideBits = 16;  // the guide table splits [0,1) into 2^16 intervals

// Inverse-CDF sampler over the genes. guide[b] is the first gene whose
// cumulative probability is >= b/2^16, which limits each search to one interval.
struct GeneSampler {
    std::vector<double> cumulative;
    std::vector<uint32_t> guide;

    explicit GeneSampler(const std::vector<double>& ambient)
        : cumulative(ambient.size()), guide((1u << kGuideBits) + 1) {
        std::partial_sum(ambient.begin(), ambient.end(), cumulative.begin());
        const double sum = cumulative.back();
        if (sum > 0) {
            for (double& c : cumulative) c /= sum;
        }
        size_t gene = 0;
        for (size_t b = 0; b < guide.size(); ++b) {
            const double edge = std::ldexp((double)b, -(int)kGuideBits);
            while (gene < cumulative.size() && cumulative[gene] < edge) ++gene;
            guide[b] = (uint32_t)gene;
        }
    }

    // First gene whose cumulative probability is >= r/2^32, else the last gene.
    uint32_t operator()(uint32_t r) const {
        const double u = std::ldexp((double)r, -32);
        const uint32_t b = r >> (32 - kGuideBits);
        const double* first = cumulative.data();
        const size_t gene = std::lower_bound(first + guide[b], first + guide[b + 1], u) - first;
        return (uint32_t)std::min(gene, cumulative.size() - 1);
    }
};

// Candidates of equal total occupy [begin, end) of the arrays sorted by total.
struct TotalGroup {
    uint32_t total;
    size_t begin, end;
};

struct Worker {
    std::vector<uint32_t> counts;  // per gene, all zero between simulations
    std::vector<uint32_t> drawn;   // genes of the current simulation, in draw order
    std::vector<uint32_t> tally;   // per candidate, in sorted order
};

} // anon namespace

std::vector<uint32_t> countSimulationsAtOrBelow(
    const std::vector<AmbientCandidate>& candidates,
    const std::vector<double>& ambient,
    uint32_t simulations,
    uint64_t seed,
    uint32_t threads)
{
    const size_t n = candidates.size();
    std::vector<uint32_t> result(n, 0);
    if (!n || !simulations || ambient.empty()) return result;

    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), (size_t)0);
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return candidates[a].total < candidates[b].total;
    });
    std::vector<double> statistic(n);
    std::vector<TotalGroup> groups;
    for (size_t k = 0; k < n; ++k) {
        const AmbientCandidate& candidate = candidates[order[k]];
        statistic[k] = candidate.statistic;
        if (groups.empty() || groups.back().total != candidate.total)
            groups.push_back(TotalGroup{candidate.total, k, k});
        groups.back().end = k + 1;
    }
    const uint32_t maxTotal = groups.back().total;

    const GeneSampler sampler(ambient);
    std::vector<double> logProb(ambient.size());
    for (size_t g = 0; g < ambient.size(); ++g) logProb[g] = std::log(ambient[g]);
    std::vector<double> logCount((size_t)maxTotal + 1, 0.0);
    for (size_t c = 1; c < logCount.size(); ++c) logCount[c] = std::log((double)c);

    const uint32_t workers = std::min(std::max(threads, 1u), simulations);
    const size_t batches = ((size_t)simulations + kBatch - 1) / kBatch;
    std::vector<Worker> state(workers);
    size_t launched = 0;

    parallelFor(batches, workers, [&](size_t batch, size_t id) {
        Worker& worker = state[id];
        if (worker.tally.empty()) {
            worker.counts.assign(ambient.size(), 0);
            worker.drawn.resize(maxTotal);
            worker.tally.assign(n, 0);
        }
        uint32_t* const tally = worker.tally.data();
        const size_t first = batch * kBatch;
        const size_t last = std::min<size_t>(first + kBatch, simulations);
        for (size_t isim = first; isim < last; ++isim) {
            pcg32 rng(seed ^ (uint64_t)isim, (uint64_t)isim);
            double running = 0;
            uint32_t total = 0;
            for (const TotalGroup& group : groups) {
                for (; total < group.total; ++total) {
                    const uint32_t gene = sampler(rng());
                    worker.drawn[total] = gene;
                    running += logProb[gene];
                    running -= logCount[++worker.counts[gene]];
                }
                for (size_t k = group.begin; k < group.end; ++k)
                    tally[k] += running <= statistic[k];
            }
            for (uint32_t gene : worker.drawn) worker.counts[gene] = 0;
        }
    }, &launched);

    for (const Worker& worker : state) {
        for (size_t k = 0; k < worker.tally.size(); ++k) result[order[k]] += worker.tally[k];
    }
    if (currentThreadPermitPool()) {
        const std::string line = "[EmptyDrops MC permits] worker_limit=" + std::to_string(workers)
            + " workers_launched=" + std::to_string(launched)
            + " batch_iterations=" + std::to_string(kBatch) + "\n";
        std::cerr << line;
    }
    return result;
}

}
