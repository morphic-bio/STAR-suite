/**
 * Basic unit checks for SlamSolver behavior.
 *
 * Compile (once SlamSolver exists):
 *   g++ -std=c++11 -I../source -o test_slam_solver \
 *     tests/slam/test_slam_solver.cpp ../source/SlamSolver.cpp
 *
 * Run:
 *   ./test_slam_solver
 *
 * Or use the helper script:
 *   tests/run_slam_solver_test.sh
 */

#include "SlamFit.h"
#include <random>

#include <cmath>
#include <iostream>

static bool isFinite(double v) {
    return std::isfinite(v);
}

static int check(bool ok, const std::string& label) {
    if (!ok) {
        std::cerr << "FAIL: " << label << "\n";
        return 1;
    }
    return 0;
}

int main() {
    int failed = 0;

    SlamSolver solver(0.001, 0.05);

    // Low-conversion signal
    MismatchHistogram low;
    low[slamPackMismatchKey(40, 0)] = 500;
    low[slamPackMismatchKey(40, 1)] = 5;

    SlamResult low_res = solver.solve(low);
    failed += check(low_res.converged, "low: converged");
    failed += check(low_res.ntr >= 0.0 && low_res.ntr <= 1.0, "low: ntr range");
    failed += check(isFinite(low_res.ntr) && isFinite(low_res.sigma) && isFinite(low_res.log_likelihood),
                    "low: finite outputs");

    // Higher-conversion signal
    MismatchHistogram high;
    high[slamPackMismatchKey(40, 0)] = 100;
    high[slamPackMismatchKey(40, 3)] = 100;

    SlamResult high_res = solver.solve(high);
    failed += check(high_res.converged, "high: converged");
    failed += check(high_res.ntr >= 0.0 && high_res.ntr <= 1.0, "high: ntr range");
    failed += check(high_res.ntr >= low_res.ntr, "ordering: high >= low");

    for (bool overdispersed : {false, true}) {
        const SlamFitParameters model{.001,.08,50,1,1,overdispersed};
        MismatchHistogram evidence{{slamPackMismatchKey(20,2),10}};
        const auto fit = fitSlamHistogram(evidence, model);
        evidence[slamPackMismatchKey(0,0)] = 1e7;
        const auto augmented = fitSlamHistogram(evidence, model);
        failed += check(fit.mean == augmented.mean && fit.sigma == augmented.sigma &&
                        fit.q05 == augmented.q05 && fit.q95 == augmented.q95, "zero trials add no evidence");
        const auto prior = fitSlamHistogram({{0,200}}, model);
        failed += check(prior.alpha == 1 && prior.beta == 1 && prior.mean == .5 &&
                        prior.q05 == .05 && prior.q95 == .95, "prior-only uniform");
        if (overdispersed) {
            const auto betaPrior = fitSlamHistogram({}, {.001,.08,50,2,3,true});
            failed += check(std::abs(betaPrior.mean-.4)<1e-4 && std::abs(betaPrior.sigma-.2)<1e-4 &&
                            std::abs(betaPrior.map-1.0/3)<1e-10, "nonuniform prior-only posterior");
        }
        std::mt19937 random(414);
        unsigned covered=0;
        for (unsigned replicate=0; replicate<250; ++replicate) {
            const double truth = std::uniform_real_distribution<double>(0,1)(random);
            MismatchHistogram h;
            for (unsigned read=0; read<100; ++read) {
                double rate = std::bernoulli_distribution(truth)(random) ? model.conversion : model.error;
                if (overdispersed) {
                    const double old = std::gamma_distribution<double>(model.phi*(1-rate))(random);
                    const double converted = std::gamma_distribution<double>(model.phi*rate)(random);
                    rate = converted/(old+converted);
                }
                const unsigned n=10+read%17;
                ++h[slamPackMismatchKey(n,std::binomial_distribution<int>(n,rate)(random))];
            }
            const auto posterior = fitSlamHistogram(h,model);
            covered += posterior.q05 <= truth && truth <= posterior.q95;
            failed += check(posterior.sigma > 0 && posterior.alpha > 0 && posterior.beta > 0,
                            "positive posterior uncertainty and shapes");
        }
        std::cout << "90% prior-predictive interval coverage " << covered << "/250 (overdispersed="
                  << overdispersed << ")\n";
        failed += check(covered >= 206 && covered <= 243, "90% interval coverage");
    }

    if (failed == 0) {
        std::cout << "PASS: SlamSolver basic checks\n";
        return 0;
    }
    return 1;
}
