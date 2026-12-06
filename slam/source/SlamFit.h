#ifndef STAR_SLAM_FIT_H
#define STAR_SLAM_FIT_H
#include "SlamSolver.h"
#include "libem/slam_vb_overdisp.h"
struct SlamFitParameters {
    double error, conversion, phi, alpha, beta;
    bool overdispersed;
    bool operator==(const SlamFitParameters& b) const {
        return error == b.error && conversion == b.conversion && phi == b.phi &&
            alpha == b.alpha && beta == b.beta && overdispersed == b.overdispersed;
    }
};
struct SlamFit {
    double mean = 0, map = 0, sigma = 0, likelihood = 0;
    double q05 = 0, q95 = 0, alpha = 0, beta = 0;
    bool converged = false;
};
SlamFit fitSlamHistogram(const MismatchHistogram& histogram, const SlamFitParameters& parameters);
#endif
