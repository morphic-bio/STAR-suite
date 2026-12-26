/**
 * @file CellNumberEstimate.h
 * @brief Expected cell number for the first step of cell calling
 *
 * For an expected number of cells N, STARsolo's simple filter (part of STAR,
 * MIT licence) takes the UMI count at descending rank round(N * (1 - percentile))
 * as the robust maximum and keeps the barcodes with at least
 * max(1, round(robust maximum / ratio)) UMIs. Call the number kept F(N).
 * When N is not given, the rule in the published 10x Genomics documentation of
 * the gene expression algorithm chooses the N that minimises (F(N) - N)^2 / N.
 * Averaging over bootstrap resamples of the barcodes is added for stability.
 *
 * Barcodes with a zero count never pass and are not resampled. No function
 * modifies its input. The percentile is a fraction and the ratio is positive.
 */

#ifndef STAR_SUITE_SCRNA_CELL_NUMBER_ESTIMATE_H
#define STAR_SUITE_SCRNA_CELL_NUMBER_ESTIMATE_H

#include "scrna_types.h"

namespace scrna {

struct CellNumberFit {
    uint32 expectedCells;   // N
    double loss;            // (F(N) - N)^2 / N; the mean over resamples when resampled
};

struct CellNumberResampling {
    uint32 nResamples;      // 0: evaluate the counts themselves
    uint64_t seed;          // resample b draws from pcg32(seed, b + firstStream)
    uint32 threads;         // tasks, each a contiguous block of resamples
    uint32 maxWorkers;      // limit on concurrent workers; 0 = no extra limit
};

struct ResampledCellCount {
    double meanCount;       // mean of F(N) over the resamples
    double sdCount;         // population standard deviation of F(N)
    uint32 keptCells;       // ordMagRetainCount of the mean
};

// F(N) for these counts; 0 if no count is positive.
uint32 simpleFilterCellCount(const vector<uint32>& counts, uint32 expectedCells,
                             double maxPercentile = 0.99, double maxMinRatio = 10.0);

// The smallest N among 2..limit with the least loss. A limit below 2 is taken
// as 2. With no positive count F(N) is 0, which gives N = 2 and loss 2.
CellNumberFit fitExpectedCells(const vector<uint32>& counts, uint32 limit,
                               double maxPercentile = 0.99, double maxMinRatio = 10.0);

// Thread count asked for: maxThreads, or if 0 the hardware concurrency (4 if
// unknown), replaced by a positive OMP_NUM_THREADS; never above nResamples.
// The results of the two functions below do not depend on it.
uint32 cellNumberThreads(uint32 maxThreads, uint32 nResamples);

// fitExpectedCells on each resample (streams 0, 1, ...). expectedCells is the
// rounded mean of the per-resample N, and at least minCells.
CellNumberFit resampledExpectedCells(const vector<uint32>& counts, uint32 limit, uint32 minCells,
                                     const CellNumberResampling& resampling,
                                     double maxPercentile = 0.99, double maxMinRatio = 10.0);

// F(expectedCells) on a second set of resamples (streams 10000, 10001, ...).
ResampledCellCount resampledCellCount(const vector<uint32>& counts, uint32 expectedCells,
                                      const CellNumberResampling& resampling,
                                      double maxPercentile = 0.99, double maxMinRatio = 10.0);

}

#endif
