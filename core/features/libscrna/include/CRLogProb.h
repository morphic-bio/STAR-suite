/**
 * @file CRLogProb.h
 * @brief Multinomial log-probability of a barcode's counts under a dense gene profile
 */

#ifndef H_CRLogProb
#define H_CRLogProb

#include <vector>
#include <cmath>

/**
 * Multinomial log-probability from its definition:
 * logLik = logFac(total) + sum(count_i * log(p_i)) - sum(logFac(count_i))
 * 
 * @param counts Pointer to counts for this cell
 * @param geneIds Pointer to gene IDs for this cell (same length as counts)
 * @param ambientLogP Dense log probabilities for all genes (length = nFeatures)
 * @return log-likelihood as double
 */
inline double computeDenseMultinomialLogProb(
    const std::vector<uint32_t>& counts,
    const std::vector<uint32_t>& geneIds,
    const std::vector<double>& ambientLogP
) {
    uint32_t total = 0;
    double sumLogFac = 0.0;
    double sumCountLogP = 0.0;
    for (size_t i = 0; i < counts.size(); i++) {
        uint32_t c = counts[i];
        total += c;
        sumLogFac += lgamma(static_cast<double>(c) + 1.0);
        uint32_t gid = geneIds[i];
        if (gid < ambientLogP.size()) {
            sumCountLogP += static_cast<double>(c) * ambientLogP[gid];
        }
    }
    double logFacTotal = lgamma(static_cast<double>(total) + 1.0);
    return logFacTotal - sumLogFac + sumCountLogP;
}

#endif // H_CRLogProb
