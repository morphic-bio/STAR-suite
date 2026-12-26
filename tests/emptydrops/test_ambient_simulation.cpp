// Tests of the ambient simulation used by the EmptyDrops test
#include "AmbientSimulation.h"
#include "ThreadPermits.h"
#include "pcg_random.hpp"
#include <cmath>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using scrna::AmbientCandidate;
using scrna::countSimulationsAtOrBelow;

static void require(bool ok, const std::string& text) { if (!ok) throw std::runtime_error(text); }

// Statistic of simulation i after 'total' molecules, written directly from the definition
static double referenceStatistic(const std::vector<double>& ambient, uint32_t total, uint64_t seed, uint32_t i) {
    std::vector<double> cumulative;
    double sum = 0;
    for (double p : ambient) { sum += p; cumulative.push_back(sum); }
    if (sum > 0) for (double& c : cumulative) c /= sum;

    pcg32 rng(seed ^ (uint64_t)i, i);
    std::vector<uint32_t> counts(ambient.size(), 0);
    double running = 0;
    for (uint32_t m = 0; m < total; ++m) {
        const double u = std::ldexp((double)rng(), -32);
        size_t g = 0;
        while (g + 1 < ambient.size() && cumulative[g] < u) ++g;
        running += std::log(ambient[g]);
        running -= std::log((double)++counts[g]);
    }
    return running;
}

static std::vector<uint32_t> reference(const std::vector<AmbientCandidate>& candidates,
                                       const std::vector<double>& ambient,
                                       uint32_t simulations, uint64_t seed) {
    std::vector<uint32_t> result;
    for (const AmbientCandidate& c : candidates) {
        uint32_t n = 0;
        for (uint32_t i = 0; i < simulations; ++i)
            n += referenceStatistic(ambient, c.total, seed, i) <= c.statistic;
        result.push_back(n);
    }
    return result;
}

static void compare(const std::vector<AmbientCandidate>& candidates, const std::vector<double>& ambient,
                    uint32_t simulations, uint64_t seed, const std::string& name) {
    const std::vector<uint32_t> expected = reference(candidates, ambient, simulations, seed);
    bool intermediate = false;
    for (uint32_t v : expected) intermediate = intermediate || (v > 0 && v < simulations);
    require(intermediate, name + ": problem has no intermediate count");
    for (uint32_t threads : {0u, 1u, 2u, 7u, 12u})
        require(countSimulationsAtOrBelow(candidates, ambient, simulations, seed, threads) == expected,
                name + ": differs from the reference with " + std::to_string(threads) + " threads");
}

// Candidates in unsorted order; each statistic is the value of some other
// simulation, shifted by 'shift', so that counts are spread over the range
static std::vector<AmbientCandidate> problem(const std::vector<double>& ambient,
                                             const std::vector<uint32_t>& totals, double shift) {
    std::vector<AmbientCandidate> candidates;
    for (size_t k = 0; k < totals.size(); ++k)
        candidates.push_back({totals[k], referenceStatistic(ambient, totals[k], 77, (uint32_t)k) + shift});
    return candidates;
}

static void testAgainstReference() {
    const std::vector<double> small = {0.4, 0.25, 0.15, 0.1, 0.07, 0.03};
    compare(problem(small, {30, 5, 12, 30, 1, 18}, 0.01), small, 200, 1, "small");

    // equal totals and equal statistics; a statistic exactly equal to simulated values counts them
    std::vector<AmbientCandidate> equal = {
        {8, referenceStatistic(small, 8, 3, 0)}, {20, -30.0},
        {8, referenceStatistic(small, 8, 3, 0)}, {8, referenceStatistic(small, 8, 3, 5)},
        {0, 0.0}, {0, -1.0}};
    compare(equal, small, 130, 3, "equal totals and statistics");

    // zero-probability genes, including the first and the last; the sum is not 1
    const std::vector<double> zeros = {0.0, 3.0, 0.0, 2.0, 1.0, 0.0};
    compare(problem(zeros, {15, 4, 15, 40}, 0.0), zeros, 100, 9137, "zero-probability genes");

    compare(problem(small, {25}, 0.0), small, 65, 11, "one candidate");

    // many genes with small probabilities and long runs of zeros
    std::vector<double> large(3000);
    for (size_t g = 0; g < large.size(); ++g)
        large[g] = (g % 500 < 200) ? 0.0 : 1.0 / (1.0 + (g * 7919) % 3000);
    compare(problem(large, {100, 250, 100, 3}, 0.0), large, 70, 19760110, "large vocabulary");
}

static void testThreadIndependence() {
    std::vector<double> ambient(2000);
    for (size_t g = 0; g < ambient.size(); ++g) ambient[g] = 1.0 / (g + 1.0);
    std::mt19937 rng(4);
    std::vector<uint32_t> totals;
    for (int k = 0; k < 500; ++k) totals.push_back(1 + rng() % 200);
    std::vector<AmbientCandidate> candidates;
    for (size_t k = 0; k < totals.size(); ++k)
        candidates.push_back({totals[k], referenceStatistic(ambient, totals[k], 2, (uint32_t)k)});
    const std::vector<uint32_t> one = countSimulationsAtOrBelow(candidates, ambient, 1000, 42, 1);
    for (uint32_t threads : {2u, 7u, 12u})
        require(countSimulationsAtOrBelow(candidates, ambient, 1000, 42, threads) == one,
                "results depend on the thread count");

    // under a permit pool: same results and one report line
    scrna::ThreadPermitPool pool(3);
    std::ostringstream captured;
    std::vector<uint32_t> pooled;
    {
        scrna::ThreadPermit base(pool);
        scrna::ScopedThreadPermits context(&pool);
        std::streambuf* previous = std::cerr.rdbuf(captured.rdbuf());
        pooled = countSimulationsAtOrBelow(candidates, ambient, 1000, 42, 12);
        std::cerr.rdbuf(previous);
    }
    require(pooled == one, "results change under a permit pool");
    require(pool.available() == 3, "permits not returned");
    const std::string line = captured.str();
    require(line.find("[EmptyDrops MC permits] worker_limit=12 workers_launched=") == 0
            && line.find(" batch_iterations=64\n") != std::string::npos
            && line.find('\n') == line.size() - 1, "unexpected permit report: " + line);
}

static void testEdgeCases() {
    const std::vector<double> ambient = {0.5, 0.5};
    const std::vector<AmbientCandidate> candidates = {{3, 0.0}, {7, 0.0}};
    require(countSimulationsAtOrBelow({}, ambient, 10, 1, 4).empty(), "no candidates");
    require(countSimulationsAtOrBelow(candidates, ambient, 0, 1, 4) == std::vector<uint32_t>(2, 0),
            "zero simulations");
    require(countSimulationsAtOrBelow(candidates, std::vector<double>(), 10, 1, 4) == std::vector<uint32_t>(2, 0),
            "empty ambient");
    require(countSimulationsAtOrBelow(candidates, ambient, 3, 1, 12) == std::vector<uint32_t>(2, 3),
            "fewer simulations than threads");
}

int main() {
    try {
        testAgainstReference();
        testThreadIndependence();
        testEdgeCases();
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << std::endl;
        return 1;
    }
    std::cout << "PASS: ambient simulation matches the reference and is independent of thread count" << std::endl;
    return 0;
}
