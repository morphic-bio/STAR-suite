/**
 * @file CellNumberEstimate.cpp
 * @brief STARsolo's simple filter with a fitted expected cell number
 */

#include "CellNumberEstimate.h"
#include "OrdMagRank.h"
#include "ParallelTasks.h"
#include "pcg_random.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <thread>

namespace scrna {
namespace {

// The positive counts grouped by value. A set of counts drawn from them is then
// described by one tally per distinct value, so it never has to be sorted.
struct CountValues {
    vector<uint32> values;      // distinct positive counts, descending
    vector<uint32> valueOf;     // index into values for each barcode, counts descending
    vector<uint32> tally;       // barcodes per distinct value

    explicit CountValues(const vector<uint32>& counts) {
        vector<uint32> sorted;
        sorted.reserve(counts.size());
        for (uint32 count : counts)
            if (count > 0) sorted.push_back(count);
        std::sort(sorted.begin(), sorted.end(), std::greater<uint32>());
        valueOf.reserve(sorted.size());
        for (uint32 count : sorted) {
            if (values.empty() || values.back() != count) {
                values.push_back(count);
                tally.push_back(0);
            }
            valueOf.push_back(values.size() - 1);
            ++tally.back();
        }
    }
};

// Turn tallies into the number of barcodes at or above each distinct value.
void accumulate(const vector<uint32>& tally, vector<uint32>& atLeast) {
    uint32 total = 0;
    for (size_t k = 0; k < tally.size(); ++k) {
        total += tally[k];
        atLeast[k] = total;
    }
}

// 0-based descending rank of the robust maximum, limited to the last barcode.
uint32 robustRank(uint32 expectedCells, double maxPercentile, uint32 nBarcodes) {
    const double rank = std::round(expectedCells * (1.0 - maxPercentile));
    if (rank <= 0.0) return 0;
    return rank >= nBarcodes - 1 ? nBarcodes - 1 : static_cast<uint32>(rank);
}

// Barcodes kept when the robust maximum is values[top].
uint32 keptAtMaximum(const vector<uint32>& values, const vector<uint32>& atLeast,
                     size_t top, double maxMinRatio) {
    const double threshold = std::max(1.0, std::round(values[top] / maxMinRatio));
    // First distinct value below the threshold.
    const size_t below = std::upper_bound(values.begin(), values.end(), threshold,
        [](double limit, uint32 value) { return limit > value; }) - values.begin();
    return below == 0 ? 0 : atLeast[below - 1];
}

uint32 keptCount(const vector<uint32>& values, const vector<uint32>& atLeast,
                 uint32 expectedCells, double maxPercentile, double maxMinRatio) {
    if (values.empty() || atLeast.back() == 0) return 0;
    const uint32 rank = robustRank(expectedCells, maxPercentile, atLeast.back());
    const size_t top = std::upper_bound(atLeast.begin(), atLeast.end(), rank) - atLeast.begin();
    return keptAtMaximum(values, atLeast, top, maxMinRatio);
}

CellNumberFit fit(const vector<uint32>& values, const vector<uint32>& atLeast,
                  uint32 limit, double maxPercentile, double maxMinRatio) {
    limit = std::max<uint32>(limit, 2);
    const uint32 nBarcodes = values.empty() ? 0 : atLeast.back();
    CellNumberFit best = {2, 0.0};
    uint32 lastRank = 0, kept = 0;
    size_t top = 0;
    for (uint64_t n = 2; n <= limit; ++n) {
        if (nBarcodes > 0) {
            // Many N share a rank; F is evaluated once for each distinct rank.
            const uint32 rank = robustRank(n, maxPercentile, nBarcodes);
            if (n == 2 || rank != lastRank) {
                while (atLeast[top] <= rank) ++top;
                kept = keptAtMaximum(values, atLeast, top, maxMinRatio);
                lastRank = rank;
            }
        }
        const double difference = static_cast<double>(kept) - static_cast<double>(n);
        const double loss = difference * difference / n;
        if (n == 2 || loss < best.loss) {
            best.expectedCells = n;
            best.loss = loss;
        }
    }
    return best;
}

// Call evaluate(b, atLeast) for every resample b, with the cumulative numbers of
// that resample. Each call may only write to its own output slot.
template<class Function>
void forEachResample(const CountValues& data, const CellNumberResampling& resampling,
                     uint32 firstStream, const Function& evaluate) {
    const size_t samples = resampling.nResamples;
    if (!samples) return;
    const size_t tasks = std::max<size_t>(1, std::min<size_t>(resampling.threads, samples));
    size_t workers = tasks;
    if (resampling.maxWorkers > 0) workers = std::min<size_t>(workers, resampling.maxWorkers);

    struct Scratch { vector<uint32> tally, atLeast; };
    vector<Scratch> scratch(workers);
    const uint32 nBarcodes = data.valueOf.size();

    parallelFor(tasks, workers, [&](size_t task, size_t worker) {
        Scratch& memory = scratch[worker];
        memory.atLeast.resize(data.values.size());
        const size_t end = samples * (task + 1) / tasks;
        for (size_t b = samples * task / tasks; b < end; ++b) {
            memory.tally.assign(data.values.size(), 0);
            pcg32 rng(resampling.seed, static_cast<uint64_t>(b) + firstStream);
            for (uint32 j = 0; j < nBarcodes; ++j)
                ++memory.tally[data.valueOf[rng(nBarcodes)]];
            accumulate(memory.tally, memory.atLeast);
            evaluate(b, memory.atLeast);
        }
    });
}

} // namespace

uint32 simpleFilterCellCount(const vector<uint32>& counts, uint32 expectedCells,
                             double maxPercentile, double maxMinRatio) {
    const CountValues data(counts);
    vector<uint32> atLeast(data.values.size());
    accumulate(data.tally, atLeast);
    return keptCount(data.values, atLeast, expectedCells, maxPercentile, maxMinRatio);
}

CellNumberFit fitExpectedCells(const vector<uint32>& counts, uint32 limit,
                               double maxPercentile, double maxMinRatio) {
    const CountValues data(counts);
    vector<uint32> atLeast(data.values.size());
    accumulate(data.tally, atLeast);
    return fit(data.values, atLeast, limit, maxPercentile, maxMinRatio);
}

uint32 cellNumberThreads(uint32 maxThreads, uint32 nResamples) {
    uint32 threads = maxThreads;
    if (threads == 0) {
        threads = std::thread::hardware_concurrency();
        if (threads == 0) threads = 4;
        const char* omp = std::getenv("OMP_NUM_THREADS");
        if (omp && std::atoi(omp) > 0) threads = std::atoi(omp);
    }
    return std::min(threads, nResamples);
}

CellNumberFit resampledExpectedCells(const vector<uint32>& counts, uint32 limit, uint32 minCells,
                                     const CellNumberResampling& resampling,
                                     double maxPercentile, double maxMinRatio) {
    const CountValues data(counts);
    vector<CellNumberFit> fits(resampling.nResamples);
    forEachResample(data, resampling, 0, [&](size_t b, const vector<uint32>& atLeast) {
        fits[b] = fit(data.values, atLeast, limit, maxPercentile, maxMinRatio);
    });
    if (fits.empty()) {
        vector<uint32> atLeast(data.values.size());
        accumulate(data.tally, atLeast);
        fits.push_back(fit(data.values, atLeast, limit, maxPercentile, maxMinRatio));
    }

    double sumCells = 0.0, sumLoss = 0.0;
    for (const CellNumberFit& one : fits) {
        sumCells += one.expectedCells;
        sumLoss += one.loss;
    }
    const uint32 mean = static_cast<uint32>(std::round(sumCells / fits.size()));
    return {std::max(mean, minCells), sumLoss / fits.size()};
}

ResampledCellCount resampledCellCount(const vector<uint32>& counts, uint32 expectedCells,
                                      const CellNumberResampling& resampling,
                                      double maxPercentile, double maxMinRatio) {
    const CountValues data(counts);
    vector<uint32> kept(resampling.nResamples);
    forEachResample(data, resampling, 10000, [&](size_t b, const vector<uint32>& atLeast) {
        kept[b] = keptCount(data.values, atLeast, expectedCells, maxPercentile, maxMinRatio);
    });
    if (kept.empty()) {
        vector<uint32> atLeast(data.values.size());
        accumulate(data.tally, atLeast);
        kept.push_back(keptCount(data.values, atLeast, expectedCells, maxPercentile, maxMinRatio));
    }

    double sum = 0.0;
    for (uint32 one : kept) sum += one;
    const double mean = sum / kept.size();
    double squares = 0.0;
    for (uint32 one : kept) squares += (one - mean) * (one - mean);
    return {mean, std::sqrt(squares / kept.size()),
            ordMagRetainCount(data.valueOf.size(), mean)};
}

}
