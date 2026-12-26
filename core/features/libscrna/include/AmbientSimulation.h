/**
 * @file AmbientSimulation.h
 * @brief Monte Carlo simulation of cells drawn from the ambient profile, for the
 *        EmptyDrops test (Lun et al., Genome Biology 2019)
 *
 * The statistic of a cell or simulation with gene counts c_g and ambient
 * probabilities p_g is sum over molecules of log(p_g), minus sum of log(c_g!).
 * The total! term of the multinomial is left out: it is the same for every
 * simulation at a given total, so the caller removes it from the observed value.
 *
 * As in STARsolo's simulation, each run draws one molecule at a time, so a
 * single run gives a value at every total up to the largest candidate total.
 */

#ifndef H_AmbientSimulation
#define H_AmbientSimulation

#include <cstdint>
#include <vector>

namespace scrna {

struct AmbientCandidate {
    uint32_t total;    // number of molecules in the cell
    double statistic;  // observed statistic, without the total! term
};

// For each candidate, in the caller's order: the number of simulations whose
// statistic at the candidate's total is <= the candidate's own.
// ambient holds one probability per gene. Simulation i uses its own generator
// seeded from (seed, i), so results do not depend on the number of threads
// (0 means 1). Zero simulations or an empty ambient vector give zeros.
std::vector<uint32_t> countSimulationsAtOrBelow(
    const std::vector<AmbientCandidate>& candidates,
    const std::vector<double>& ambient,
    uint32_t simulations,
    uint64_t seed,
    uint32_t threads);

}

#endif // H_AmbientSimulation
