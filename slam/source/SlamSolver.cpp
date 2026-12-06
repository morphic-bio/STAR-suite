#include "SlamFit.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace {
struct Bin {
    double count, oldProb, newProb, oldLog, newLog;
};

double componentLog(double n, double k, double p, double phi) {
    const double coeff = std::lgamma(n+1) - std::lgamma(k+1) - std::lgamma(n-k+1);
    if (phi == 0) return coeff + k * std::log(p) + (n-k) * std::log1p(-p);
    const double a = p * phi, b = (1-p) * phi;
    return coeff + std::lgamma(k+a) - std::lgamma(a) + std::lgamma(n-k+b) -
           std::lgamma(b) + std::lgamma(phi) - std::lgamma(n+phi);
}

// The likelihood is a product of powers of linear functions of the new fraction.
// With nonnegative log-prior exponents its log is concave and the score is monotone.
double mode(const std::vector<Bin>& bins, double a, double b) {
    if (a < 0) return 0;
    if (b < 0) return 1;
    if (bins.empty() && a == 0 && b == 0) return 0.5;
    double left = 0, right = 1;
    for (int i=0; i<64; ++i) {
        const double x = (left+right)/2;
        if (x == left || x == right) break;
        double score = a/x - b/(1-x);
        for (const auto& bin : bins)
            score += bin.count * (bin.newProb-bin.oldProb) / ((1-x)*bin.oldProb + x*bin.newProb);
        if (score == 0) return x;
        if (score > 0) left = x;
        else right = x;
    }
    if (left == 0 || right == 1) return left == 0 ? 0 : 1;
    return (left+right)/2;
}

double softplus(double x) {
    return std::max(x, 0.0) + std::log1p(std::exp(-std::abs(x)));
}
}

SlamFit fitSlamHistogram(const MismatchHistogram& data, const SlamFitParameters& p) {
    if (!(p.error > 0 && p.error < 1 && p.conversion > 0 && p.conversion < 1) ||
        (p.overdispersed && !(p.phi > 0 && p.alpha > 0 && p.beta > 0))) {
        SlamFit unavailable;
        const double missing = std::numeric_limits<double>::quiet_NaN();
        unavailable.mean = unavailable.map = unavailable.sigma = unavailable.likelihood = missing;
        unavailable.q05 = unavailable.q95 = unavailable.alpha = unavailable.beta = missing;
        return unavailable;
    }
    const double a = p.overdispersed ? p.alpha : 1, b = p.overdispersed ? p.beta : 1;
    const double phi = p.overdispersed ? p.phi : 0;
    std::vector<Bin> bins;
    double constant = 0;
    for (const auto& entry : data) {
        const unsigned n = slamKeyNT(entry.first), k = slamKeyTC(entry.first);
        if (!n || entry.second <= 0) continue;
        const double oldLog = componentLog(n,k,p.error,phi), newLog = componentLog(n,k,p.conversion,phi);
        const double scale = std::max(oldLog,newLog);
        constant += entry.second * scale;
        if (oldLog != newLog)
            bins.push_back({entry.second, std::exp(oldLog-scale), std::exp(newLog-scale), oldLog-scale, newLog-scale});
    }
    auto logLikelihood = [&](double x, double oldFraction) {
        double ll = 0;
        for (const auto& bin : bins) {
            double term;
            if (x == 0) term = bin.oldLog;
            else if (oldFraction == 0) term = bin.newLog;
            else term = std::log(oldFraction*bin.oldProb + x*bin.newProb);
            ll += bin.count * term;
        }
        return ll;
    };

    SlamFit fit;
    fit.map = mode(bins, a-1, b-1);
    fit.likelihood = constant + logLikelihood(fit.map, 1-fit.map);
    if (bins.empty() && a == 1 && b == 1) {
        fit.mean = 0.5;
        fit.sigma = std::sqrt(1.0/12);
        fit.alpha = fit.beta = 1;
        fit.q05 = 0.05;
        fit.q95 = 0.95;
        fit.converged = true;
        return fit;
    }
    // In log-odds coordinates the Jacobian adds one to each prior exponent.
    // Locate both tails separately so a deep or boundary-peaked gene stays resolved.
    const double center = std::min(1-std::numeric_limits<double>::epsilon(),
                                   std::max(std::numeric_limits<double>::min(), mode(bins,a,b)));
    const double middle = std::log(center) - std::log1p(-center);
    auto logDensity = [&](double z) {
        const double logX = -softplus(-z), logOld = -softplus(z);
        return a*logX + b*logOld + logLikelihood(std::exp(logX),std::exp(logOld));
    };
    const double peak = logDensity(middle);
    auto tail = [&](int direction) {
        double lo = 0, hi = 1;
        while (logDensity(middle+direction*hi) > peak-36 && hi < 1e12) hi *= 2;
        for (int i=0; i<42; ++i) {
            const double mid = (lo+hi)/2;
            if (logDensity(middle+direction*mid) > peak-36) lo=mid;
            else hi=mid;
        }
        return middle + direction*hi;
    };
    const double lower = tail(-1), upper = tail(1);
    constexpr int half = 192;
    std::array<double,2*half+1> z, x, oldFraction, density, cumulative{};
    double sum = 0, moment = 0, oldMoment = 0;
    for (int i=0; i<=2*half; ++i) {
        // A sinh grid resolves both the mode and very long tails for small prior shapes.
        const double span = i <= half ? middle-lower : upper-middle;
        const double scale = std::min(1.0, span);
        const double offset = scale*std::sinh(std::asinh(span/scale)*std::abs(i-half)/half);
        z[i] = i <= half ? middle-offset : middle+offset;
        x[i] = std::exp(-softplus(-z[i]));
        oldFraction[i] = std::exp(-softplus(z[i]));
        density[i] = std::exp(logDensity(z[i])-peak);
        if (i) {
            const double width = (z[i]-z[i-1])/2;
            sum += width*(density[i-1]+density[i]);
            moment += width*(density[i-1]*x[i-1]+density[i]*x[i]);
            oldMoment += width*(density[i-1]*oldFraction[i-1]+density[i]*oldFraction[i]);
        }
        cumulative[i] = sum;
    }
    fit.mean = moment/sum;
    const double oldMean = oldMoment/sum;
    const auto& minorFraction = fit.mean < oldMean ? x : oldFraction;
    const double minorMean = std::min(fit.mean, oldMean);
    double variance = 0, within = 0;
    for (int i=1; i<=2*half; ++i) {
        const double l = minorFraction[i-1]-minorMean, r = minorFraction[i]-minorMean;
        within += (z[i]-z[i-1])/2*(density[i-1]*x[i-1]*oldFraction[i-1] +
                                    density[i]*x[i]*oldFraction[i]);
        variance += (z[i]-z[i-1])/2*(density[i-1]*l*l+density[i]*r*r);
    }
    variance /= sum;
    fit.sigma = std::sqrt(variance);
    // E[x(1-x)]/Var[x] avoids cancellation for very dispersed posteriors.
    const double concentration = within/(sum*variance);
    fit.alpha = fit.mean*concentration;
    fit.beta = oldMean*concentration;
    auto quantile = [&](double q) {
        const auto hi = std::lower_bound(cumulative.begin()+1, cumulative.end(), q*sum)-cumulative.begin();
        const double t = (q*sum-cumulative[hi-1])/(cumulative[hi]-cumulative[hi-1]);
        return std::exp(-softplus(-(z[hi-1] + t*(z[hi]-z[hi-1]))));
    };
    fit.q05 = quantile(.05);
    fit.q95 = quantile(.95);
    fit.converged = true;
    return fit;
}

SlamResult SlamSolver::solve(const MismatchHistogram& data) const {
    const auto fit = fitSlamHistogram(data, {p_error_rate_, p_conversion_rate_, 0, 1, 1, false});
    SlamResult result;
    result.ntr = fit.map;
    result.sigma = fit.sigma;
    result.log_likelihood = fit.likelihood;
    result.converged = fit.converged;
    return result;
}
