// Checks the cell number estimate against references written directly from the
// rules: STARsolo's simple filter gives F(N), and the expected number minimises
// (F(N) - N)^2 / N.
#include "CellNumberEstimate.h"
#include "OrdMagRank.h"
#include "OrdMagStage.h"
#include "pcg_random.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <stdexcept>

static void require(bool value, const char* message) {
    if (!value) throw std::runtime_error(message);
}

// F(N) on counts sorted in descending order.
static uint32 sortedF(const vector<uint32>& sorted, uint32 n) {
    if (sorted.empty()) return 0;
    const size_t rank = std::min<size_t>(sorted.size() - 1, std::llround(n * (1.0 - 0.99)));
    const uint32 threshold = std::max<uint32>(1, std::llround(sorted[rank] / 10.0));
    uint32 kept = 0;
    while (kept < sorted.size() && sorted[kept] >= threshold) ++kept;
    return kept;
}

static scrna::CellNumberFit sortedFit(const vector<uint32>& sorted, uint32 limit) {
    scrna::CellNumberFit best = {2, 0.0};
    // F depends on N only through the rank, so reuse it while the rank is unchanged.
    long long lastRank = -1;
    uint32 kept = 0;
    for (uint32 n = 2; n <= std::max<uint32>(limit, 2); ++n) {
        const long long rank = std::llround(n * (1.0 - 0.99));
        if (rank != lastRank) kept = sortedF(sorted, n);
        lastRank = rank;
        const double loss = std::pow(static_cast<double>(kept) - n, 2) / n;
        if (n == 2 || loss < best.loss) best = {n, loss};
    }
    return best;
}

static vector<uint32> positiveDescending(const vector<uint32>& counts) {
    vector<uint32> sorted;
    for (uint32 c : counts)
        if (c) sorted.push_back(c);
    std::sort(sorted.begin(), sorted.end(), std::greater<uint32>());
    return sorted;
}

static void checkDirect(const vector<uint32>& counts) {
    const vector<uint32> original = counts;
    const vector<uint32> sorted = positiveDescending(counts);
    for (uint32 n : {0u, 1u, 2u, 49u, 50u, 150u, 3000u, 100000u})
        require(scrna::simpleFilterCellCount(counts, n) == sortedF(sorted, n), "F(N)");
    for (uint32 limit : {0u, 1u, 2u, 50u, 45000u}) {
        const auto expected = sortedFit(sorted, limit);
        const auto got = scrna::fitExpectedCells(counts, limit);
        require(got.expectedCells == expected.expectedCells && got.loss == expected.loss, "best N");
    }
    require(counts == original, "input unchanged");
}

// Draw and sort every resample.
static vector<uint32> drawSorted(const vector<uint32>& sorted, uint64_t seed, uint64_t stream) {
    pcg32 rng(seed, stream);
    const uint32 n = sorted.size();
    vector<uint32> drawn(n);
    for (uint32 j = 0; j < n; ++j) drawn[j] = sorted[rng(n)];
    std::sort(drawn.begin(), drawn.end(), std::greater<uint32>());
    return drawn;
}

static void checkResampled(const vector<uint32>& counts, uint32 samples, uint32 limit, uint32 seed) {
    const vector<uint32> original = counts;
    const vector<uint32> sorted = positiveDescending(counts);
    const uint64_t first = seed ? seed : 1, second = seed ? seed + 10000 : 100;

    double sumN = 0, sumLoss = 0;
    for (uint32 b = 0; b < samples; ++b) {
        const auto fit = sortedFit(drawSorted(sorted, first, b), limit);
        sumN += fit.expectedCells;
        sumLoss += fit.loss;
    }
    const uint32 expected = std::max<uint32>(50, std::llround(sumN / samples));
    vector<double> f(samples);
    double sum = 0, squares = 0;
    for (uint32 b = 0; b < samples; ++b) {
        f[b] = sortedF(drawSorted(sorted, second, b + 10000), expected);
        sum += f[b];
    }
    const double mean = sum / samples;
    for (double one : f) squares += (one - mean) * (one - mean);
    const double sd = std::sqrt(squares / samples);

    for (uint32 threads : {1u, 3u, 8u}) {
        scrna::CellNumberResampling resampling = {samples, first, threads, 0};
        const auto fit = scrna::resampledExpectedCells(counts, limit, 50, resampling);
        require(fit.expectedCells == expected && fit.loss == sumLoss / samples, "resampled N");
        resampling.seed = second;
        const auto kept = scrna::resampledCellCount(counts, expected, resampling);
        require(kept.meanCount == mean && kept.sdCount == sd, "resampled F");
        require(kept.keptCells == ordMagRetainCount(sorted.size(), mean), "number kept");
    }

    // The stage: thread settings and OMP_NUM_THREADS must not matter.
    const char* current = std::getenv("OMP_NUM_THREADS");
    const bool wasSet = current != nullptr;
    const string saved = current ? current : "";
    for (const char* omp : {static_cast<const char*>(nullptr), "2", "8"}) {
        if (omp) ::setenv("OMP_NUM_THREADS", omp, 1);
        else ::unsetenv("OMP_NUM_THREADS");
        for (uint32 threads : {0u, 1u, 3u, 8u}) {
            OrdMagParams params;
            params.nBootstrapSamples = samples;
            params.bootstrapSeed = seed;
            params.maxExpectedCells = limit;
            params.maxThreads = threads;
            params.maxConcurrentThreads = threads == 8 ? 2 : 0;
            params.indMin = 45000;
            params.indMax = 90000;
            OrdMagBootstrapTrace trace;
            const auto result = SimpleEmptyDropsStage::runCRSimpleFilterBootstrap(
                counts, counts.size(), params, {}, {}, {}, &trace);
            require(params.nExpectedCells == expected && trace.recoveredCells == expected, "stage N");
            require(trace.meanRetained == mean && trace.sdRetained == sd, "stage mean and sd");
            require(result.nCellsSimple == ordMagRetainCount(sorted.size(), mean), "stage kept");
            const uint32 asked = threads ? threads : omp ? std::atoi(omp) : trace.bootstrapThreads;
            require(trace.bootstrapThreads == std::min(asked, samples), "thread count");
        }
    }
    if (wasSet) ::setenv("OMP_NUM_THREADS", saved.c_str(), 1);
    else ::unsetenv("OMP_NUM_THREADS");
    require(counts == original, "input unchanged");
}

// Given and default expected numbers without resampling.
static void checkUnresampled(const vector<uint32>& counts) {
    const vector<uint32> sorted = positiveDescending(counts);
    for (uint32 given : {0u, 10u, 400u}) {
        OrdMagParams params;
        params.useBootstrap = false;
        params.nExpectedCells = given;
        OrdMagBootstrapTrace trace;
        const auto result = SimpleEmptyDropsStage::runCRSimpleFilterBootstrap(
            counts, counts.size(), params, {}, {}, {}, &trace);
        const uint32 expected = given ? std::max<uint32>(given, 50) : 3000;
        require(params.nExpectedCells == (given ? given : 3000u), "stored expected number");
        require(trace.recoveredCells == expected && result.nCellsSimple == sortedF(sorted, expected) &&
            trace.meanRetained == sortedF(sorted, expected) && trace.sdRetained == 0, "no resampling");
    }
}

int main() {
    checkDirect({});
    checkDirect({0, 0, 0});
    checkDirect({1});
    checkDirect({12345});
    checkDirect(vector<uint32>(700, 5));
    checkDirect({100, 100, 100, 10, 10, 10, 9, 9, 1, 0});
    pcg32 rng(7, 3);
    for (int trial = 0; trial < 20; ++trial) {
        vector<uint32> counts(1 + rng(3000u));
        const uint32 cells = rng(400u), depth = 20 + rng(50000u);
        const uint32 background = 1 + rng(trial % 2 ? 4u : 200u);
        for (size_t i = 0; i < counts.size(); ++i)
            counts[i] = i < cells ? depth / 4 + rng(depth) : rng(background);
        checkDirect(counts);
    }

    vector<uint32> library(2500);
    for (size_t i = 0; i < library.size(); ++i)
        library[i] = i % 10 == 0 ? 2000 + rng(8000u) : rng(120u);
    checkResampled(library, 25, 2000, 0);
    checkResampled(library, 7, 45000, 19);
    checkResampled(vector<uint32>(300, 4), 11, 50, 0);
    checkResampled({900, 0, 0}, 5, 2, 3);
    checkUnresampled(library);
    std::cout << "cell number estimate tests PASSED\n";
}
