/**
 * @file OrdMagStage.cpp
 * @brief Implementation of Simple EmptyDrops (OrdMag) filtering
 */

#include "OrdMagStage.h"
#include "CellNumberEstimate.h"
#include "OrdMagRank.h"
#include "EmptyDropsMultinomial.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <numeric>
#include <iostream>
#include <vector>
#include <stdexcept>

using namespace std;

OrdMagResult SimpleEmptyDropsStage::runCRSimpleFilterBootstrap(
    const vector<uint32>& nUMIperCB,
    uint32 nCB,
    OrdMagParams& params
) {
    return runCRSimpleFilterBootstrap(nUMIperCB, nCB, params,
                                     vector<uint32>(), vector<string>());
}

OrdMagResult SimpleEmptyDropsStage::runCRSimpleFilterBootstrap(
    const vector<uint32>& nUMIperCB,
    uint32 nCB,
    OrdMagParams& params,
    const vector<uint32>& detectedGenes,
    const vector<string>& barcodeIds,
    const vector<uint64_t>& nonMitoUMIs,
    OrdMagBootstrapTrace* trace
) {
    OrdMagResult result = {};
    if (trace) *trace = OrdMagBootstrapTrace();

    if (nUMIperCB.size() != nCB ||
        (!nonMitoUMIs.empty() && nonMitoUMIs.size() != nCB) ||
        (!detectedGenes.empty() && detectedGenes.size() != nCB) ||
        (!barcodeIds.empty() && barcodeIds.size() != nCB)) {
        throw std::invalid_argument("OrdMag tie metadata must match the barcode count");
    }
    
    if (nCB == 0) {
        result.retainThreshold = 0;
        result.nCellsSimple = 0;
        result.minUMI = 0;
        result.medianVal = 0;
        result.candidateLastRank = 0;
        result.ambientRange = make_pair(0, 0);
        return result;
    }
    
    // Get non-zero counts
    vector<uint32> nonzeroCounts;
    for (uint32 i = 0; i < nCB; i++) {
        if (nUMIperCB[i] > 0) {
            nonzeroCounts.push_back(nUMIperCB[i]);
        }
    }
    
    if (nonzeroCounts.empty()) {
        cerr << "WARNING: All barcodes have zero counts for ordmag" << endl;
        result.retainThreshold = 0;
        result.nCellsSimple = 0;
        return result;
    }
    
    // The search stops well below the ambient window, so that a shallow library
    // whose barcodes nearly all pass is not called whole.
    uint32 searchLimit = params.maxExpectedCells;
    if (searchLimit == 0) {
        searchLimit = min(params.indMin / 2, (uint32)262144);
        if (searchLimit < 1000) searchLimit = 90000;
    }

    const double percentile = params.recoveredCellsQuantile;
    const double ratio = 10.0;

    scrna::CellNumberResampling resampling;
    resampling.nResamples = params.nBootstrapSamples;
    resampling.threads = scrna::cellNumberThreads(params.maxThreads, params.nBootstrapSamples);
    resampling.maxWorkers = params.maxConcurrentThreads;

    // Expected number of cells: given, fitted over resamples, or the default.
    uint32 expectedCells;
    ostringstream expectedSource;
    if (params.nExpectedCells > 0) {
        expectedCells = max(params.nExpectedCells, params.minRecoveredCells);
        expectedSource << "as configured";
    } else if (params.useBootstrap) {
        resampling.seed = params.bootstrapSeed > 0 ? params.bootstrapSeed : 1;
        const scrna::CellNumberFit fitted = scrna::resampledExpectedCells(
            nonzeroCounts, searchLimit, params.minRecoveredCells, resampling, percentile, ratio);
        expectedCells = params.nExpectedCells = fitted.expectedCells;
        expectedSource << "estimated over " << resampling.nResamples << " resamples, mean loss "
                       << fitted.loss;
    } else {
        expectedCells = params.nExpectedCells = 3000;
        expectedSource << "default";
    }

    // Number of barcodes kept by STARsolo's simple filter at that number.
    scrna::ResampledCellCount kept;
    if (params.useBootstrap) {
        resampling.seed = params.bootstrapSeed > 0 ? (uint64_t)params.bootstrapSeed + 10000 : 100;
        kept = scrna::resampledCellCount(nonzeroCounts, expectedCells, resampling, percentile, ratio);
    } else {
        kept.keptCells = scrna::simpleFilterCellCount(nonzeroCounts, expectedCells, percentile, ratio);
        kept.meanCount = kept.keptCells;
        kept.sdCount = 0.0;
    }
    uint32 nCellsSimple = kept.keptCells;

    if (trace) {
        trace->recoveredCells = expectedCells;
        trace->meanRetained = kept.meanCount;
        trace->sdRetained = kept.sdCount;
        trace->bootstrapThreads = resampling.threads;
    }
    cout << "[OrdMag] expected cells: " << expectedCells << " (" << expectedSource.str() << ")\n"
         << "[OrdMag] cells kept by the simple filter: mean " << kept.meanCount
         << ", sd " << kept.sdCount << ", number kept " << nCellsSimple << endl;

    // Rank the barcodes by UMI count
    // Create index array sorted by UMI count (descending)
    typedef struct {uint32 index; uint32 count;} IndCount;
    vector<IndCount> indCount(nCB);
    for (uint32 ii = 0; ii < nCB; ii++) {
        indCount[ii].index = ii;
        indCount[ii].count = nUMIperCB[ii];
    }
    
    sort(indCount.begin(), indCount.end(), [&](const IndCount& ic1, const IndCount& ic2) {
        return ordMagRankBefore(ic1.index, ic2.index, nUMIperCB,
                                detectedGenes.empty() ? nullptr : &detectedGenes,
                                barcodeIds.empty() ? nullptr : &barcodeIds,
                                nonMitoUMIs.empty() ? nullptr : &nonMitoUMIs);
    });
    
    // The rank target does not override the configured primary floor. Apply it
    // before constructing the primary prefix, median and tail candidates:
    // primary cells receive automatic p=0 in EmptyDrops. Previously only
    // the legacy Flex wrapper removed these low-UMI passers afterward.
    const uint32 primaryFloor = ordMagPrimaryFloor(params);
    const uint32 estimatedRetainCount = nCellsSimple;
    while (nCellsSimple > 0 && indCount[nCellsSimple - 1].count < primaryFloor)
        --nCellsSimple;
    if (nCellsSimple != estimatedRetainCount)
        cout << "[OrdMag floor] primary_umi_min=" << primaryFloor
             << " removed=" << estimatedRetainCount - nCellsSimple
             << " nCellsSimple=" << nCellsSimple << endl;

    // Within the floor, keep the exact target and deterministic quality/barcode
    // ordering without expanding or dropping an entire boundary count group.
    
    // Compute retain threshold (UMI of last passing cell)
    uint32 retainThreshold = (nCellsSimple > 0 && nCellsSimple <= nCB) 
        ? indCount[nCellsSimple - 1].count : 0;

    if (nCellsSimple > 0) {
        const uint32 cutoff = indCount[nCellsSimple - 1].index;
        uint32 umiTie = 0, qualityTie = 0, selectedTie = 0;
        for (uint32 rank = 0; rank < nCB; ++rank) {
            const uint32 idx = indCount[rank].index;
            if (nUMIperCB[idx] != retainThreshold) continue;
            ++umiTie;
            if (rank < nCellsSimple) ++selectedTie;
            if ((detectedGenes.empty() || detectedGenes[idx] == detectedGenes[cutoff]) &&
                (nonMitoUMIs.empty() || nonMitoUMIs[idx] == nonMitoUMIs[cutoff])) ++qualityTie;
        }
        cout << "[OrdMag rank] total_UMI=" << retainThreshold
             << " detected_genes=" << (detectedGenes.empty() ? 0 : detectedGenes[cutoff])
             << " non_MT_UMI=" << (nonMitoUMIs.empty() ? retainThreshold : nonMitoUMIs[cutoff])
             << " umi_tie=" << umiTie << " quality_tie=" << qualityTie
             << " selected_umi_tie=" << selectedTie << endl;
    }
    
    // Extract passing indices
    for (uint32 ii = 0; ii < nCellsSimple; ii++) {
        result.passingIndices.push_back(indCount[ii].index);
    }
    
    // Compute median value
    uint32 medianVal;
    if (nCellsSimple == 0) {
        medianVal = (nCB > 0) ? indCount[0].count : 0;
    } else {
        uint32 medianRank = max((uint32)floor((double)nCellsSimple / 2.0), (uint32)1);
        medianRank = min(medianRank, nCB);
        medianVal = indCount[medianRank - 1].count;
    }
    
    // Compute minUMI for candidates (matches EmptyDrops lower bound)
    uint32 minUMIFromFrac = (uint32)round(params.umiMinFracMedian * medianVal);
    uint32 minUMI = max(params.umiMin, minUMIFromFrac);
    
    // Compute candidate limit
    uint32 candLimit = 0;
    for (uint32 ii = 0; ii < nCB; ii++) {
        if (meetsEmptyDropsCandidateFloor(nUMIperCB[ii], minUMI)) {
            candLimit++;
        }
    }
    candLimit = max(candLimit, nCellsSimple);
    uint32 iCandLast = min(nCellsSimple + params.candMaxN, min(candLimit, nCB));
    
    // Extract candidate indices
    for (uint32 ii = 0; ii < iCandLast; ii++) {
        result.candidateIndices.push_back(indCount[ii].index);
    }
    
    // Ambient ranks use UMIs and barcode identity only: tie quality must not
    // preferentially put low-quality cells into the ambient profile.
    sort(indCount.begin(), indCount.end(), [&](const IndCount& a, const IndCount& b) {
        return ordMagRankBefore(a.index, b.index, nUMIperCB, nullptr,
                                barcodeIds.empty() ? nullptr : &barcodeIds);
    });
    // Extract ambient indices (same window logic as non-bootstrap version)
    uint32 scaledIndMin = min(params.indMin, nCB);
    // STAR EmptyDrops_CR treats indMax as exclusive
    uint32 scaledIndMax = min(params.indMax, nCB);
    uint32 minAmbientCells = 0;
    if (nCB >= 1000) {
        // Guarded minimum: at least 2% or 5000 cells, but never more than 10%.
        uint32 minFrac = nCB / 50;  // 2%
        uint32 minAbs = 5000;
        uint32 minCandidate = max(minAbs, minFrac);
        minAmbientCells = min(nCB / 10, minCandidate);  // cap at 10%
    } else {
        minAmbientCells = min((uint32)100, nCB);
    }
    uint32 ambientWindowSize = (scaledIndMax > scaledIndMin) ? (scaledIndMax - scaledIndMin) : 0;
    
    if (scaledIndMax <= scaledIndMin || ambientWindowSize < minAmbientCells) {
        uint32 fallbackSize = min(minAmbientCells, nCB);
        uint32 fallbackStart = (nCB >= fallbackSize) ? (nCB - fallbackSize) : 0;
        result.ambientIndices.clear();
        for (uint32 ii = fallbackStart; ii < nCB; ii++) {
            result.ambientIndices.push_back(indCount[ii].index);
        }
        result.ambientRange = make_pair(fallbackStart + 1, nCB);
    } else {
        uint32 ambientStart = scaledIndMin;
        uint32 ambientEnd = scaledIndMax;
        result.ambientIndices.clear();
        for (uint32 ii = ambientStart; ii < ambientEnd; ii++) {
            if (ii < nCB) {
                result.ambientIndices.push_back(indCount[ii].index);
            }
        }
        result.ambientRange = make_pair(ambientStart, ambientEnd);
    }
    
    // Store results
    result.retainThreshold = retainThreshold;
    result.nCellsSimple = nCellsSimple;
    result.minUMI = minUMI;
    result.medianVal = medianVal;
    result.candidateLastRank = iCandLast;
    
    cout << "Median UMIs of initial cell calls: " << medianVal << endl;
    cout << "Min UMIs: " << minUMI << endl;
    
    return result;
}

OrdMagResult SimpleEmptyDropsStage::runCRSimpleFilter(
    const vector<uint32>& nUMIperCB,
    uint32 nCB,
    const OrdMagParams& params
) {
    OrdMagResult result = {};
    
    if (nCB == 0) {
        result.retainThreshold = 0;
        result.nCellsSimple = 0;
        result.minUMI = 0;
        result.medianVal = 0;
        result.candidateLastRank = 0;
        result.ambientRange = make_pair(0, 0);
        return result;
    }
    
    // Create index array sorted by UMI count (descending)
    typedef struct {uint32 index; uint32 count;} IndCount;
    vector<IndCount> indCount(nCB);
    for (uint32 ii = 0; ii < nCB; ii++) {
        indCount[ii].index = ii;
        indCount[ii].count = nUMIperCB[ii];
    }
    
    sort(indCount.begin(), indCount.end(), [](const IndCount& ic1, const IndCount& ic2) {
        return (ic1.count > ic2.count) || (ic1.count == ic2.count && ic1.index < ic2.index);
    });
    
    // Extract sorted totals
    vector<uint32> totalsSorted(nCB);
    for (uint32 ii = 0; ii < nCB; ii++) {
        totalsSorted[ii] = indCount[ii].count;
    }
    
    // Compute robust max index
    uint32 nExpectedCells = max(params.nExpectedCells, (uint32)1);
    int maxInd = (int)llround(nExpectedCells * (1.0 - params.maxPercentile));
    if (maxInd < 0) maxInd = 0;
    if ((uint32)maxInd >= nCB) maxInd = (int)nCB - 1;
    
    // Compute retain threshold (match STAR EmptyDrops_CR indexing)
    uint32 nUMImax = totalsSorted[(uint32)maxInd];
    uint32 retain = max((uint32)round((double)nUMImax / params.maxMinRatio), (uint32)1);
    
    // Count cells passing simple filter
    uint32 ncellsSimple = 0;
    for (uint32 ii = 0; ii < nCB; ii++) {
        if (nUMIperCB[ii] >= retain) {
            ncellsSimple++;
        }
    }
    ncellsSimple = max(min(ncellsSimple, nCB), (uint32)0);
    
    // Fallback if no cells pass
    if (ncellsSimple == 0) {
        ncellsSimple = min(nExpectedCells, nCB);
        retain = totalsSorted[min(ncellsSimple, nCB) - 1];
        // Recompute ncellsSimple
        ncellsSimple = 0;
        for (uint32 ii = 0; ii < nCB; ii++) {
            if (nUMIperCB[ii] >= retain) {
                ncellsSimple++;
            }
        }
        ncellsSimple = max(min(ncellsSimple, nCB), (uint32)0);
    }
    
    // Apply the same primary floor as the bootstrap path, after the fallback
    // so that it cannot reintroduce low-count cells (including zero counts).
    retain = max(retain, max(ordMagPrimaryFloor(params), (uint32)1));
    while (ncellsSimple > 0 && totalsSorted[ncellsSimple - 1] < retain)
        --ncellsSimple;

    // Compute median value
    uint32 medianVal;
    if (ncellsSimple == 0) {
        medianVal = totalsSorted[0];
    } else {
        uint32 medianRank = max((uint32)floor((double)ncellsSimple / 2.0), (uint32)1);
        medianRank = min(medianRank, nCB);
        medianVal = totalsSorted[medianRank - 1];
    }
    
    // Compute minUMI for candidates
    uint32 minUMIFromFrac = (uint32)round(params.umiMinFracMedian * medianVal);
    uint32 minUMI = max(params.umiMin, minUMIFromFrac);
    
    // Compute candidate limit
    uint32 candLimit = 0;
    for (uint32 ii = 0; ii < nCB; ii++) {
        if (meetsEmptyDropsCandidateFloor(nUMIperCB[ii], minUMI)) {
            candLimit++;
        }
    }
    candLimit = max(candLimit, ncellsSimple);
    uint32 iCandLast = min(ncellsSimple + params.candMaxN, min(candLimit, nCB));
    
    // Extract candidate indices (simple cells + tail)
    for (uint32 ii = 0; ii < iCandLast; ii++) {
        result.candidateIndices.push_back(indCount[ii].index);
    }
    
    // Extract passing indices (simple filter)
    for (uint32 ii = 0; ii < ncellsSimple; ii++) {
        result.passingIndices.push_back(indCount[ii].index);
    }
    
    // Extract ambient indices
    uint32 scaledIndMin = min(params.indMin, nCB);
    uint32 scaledIndMax = min(params.indMax, nCB);
    uint32 minAmbientCells = 0;
    if (nCB >= 1000) {
        // Guarded minimum: at least 2% or 5000 cells, but never more than 10%.
        uint32 minFrac = nCB / 50;  // 2%
        uint32 minAbs = 5000;
        uint32 minCandidate = max(minAbs, minFrac);
        minAmbientCells = min(nCB / 10, minCandidate);  // cap at 10%
    } else {
        minAmbientCells = min((uint32)100, nCB);
    }
    uint32 ambientWindowSize = (scaledIndMax >= scaledIndMin) ? (scaledIndMax - scaledIndMin) : 0;
    
    if (scaledIndMax <= scaledIndMin || ambientWindowSize < minAmbientCells) {
        uint32 fallbackSize = min(minAmbientCells, nCB);
        uint32 fallbackStart = (nCB >= fallbackSize) ? (nCB - fallbackSize) : 0;
        result.ambientIndices.clear();
        for (uint32 ii = fallbackStart; ii < nCB; ii++) {
            result.ambientIndices.push_back(indCount[ii].index);
        }
        result.ambientRange = make_pair(fallbackStart + 1, nCB);
    } else {
        uint32 ambientStart = scaledIndMin;
        uint32 ambientEnd = scaledIndMax;
        if (ambientEnd > nCB) ambientEnd = nCB;
        result.ambientIndices.clear();
        for (uint32 ii = ambientStart; ii < ambientEnd; ii++) {
            if (ii < nCB) {
                result.ambientIndices.push_back(indCount[ii].index);
            }
        }
        result.ambientRange = make_pair(scaledIndMin, ambientEnd);
    }
    
    // Store results
    result.retainThreshold = retain;
    result.nCellsSimple = ncellsSimple;
    result.minUMI = minUMI;
    result.medianVal = medianVal;
    result.candidateLastRank = iCandLast;
    
    return result;
}

void SimpleEmptyDropsStage::writeOutputs(
    const OrdMagResult& result,
    const vector<string>& barcodes,
    const string& outputDir,
    const OrdMagParams& params,
    bool writeFilteredMatrix
) {
    // Create output directory
    string cmd = "mkdir -p " + outputDir;
    system(cmd.c_str());
    
    // Write passing_barcodes.txt
    string passingFile = outputDir + "/passing_barcodes.txt";
    ofstream passingOut(passingFile);
    if (!passingOut.is_open()) {
        return; // Error - should log
    }
    
    for (auto idx : result.passingIndices) {
        if (idx < barcodes.size()) {
            passingOut << barcodes[idx] << "\n";
        }
    }
    passingOut.close();
    
    // Write filter_summary.json
    string summaryFile = outputDir + "/filter_summary.json";
    ofstream summaryOut(summaryFile);
    if (!summaryOut.is_open()) {
        return;
    }
    
    summaryOut << "{\n";
    summaryOut << "  \"retain_threshold\": " << result.retainThreshold << ",\n";
    summaryOut << "  \"ncells_simple\": " << result.nCellsSimple << ",\n";
    summaryOut << "  \"n_candidates\": " << result.candidateIndices.size() << ",\n";
    summaryOut << "  \"n_ambient\": " << result.ambientIndices.size() << ",\n";
    summaryOut << "  \"min_umi\": " << result.minUMI << ",\n";
    summaryOut << "  \"median_val\": " << result.medianVal << ",\n";
    summaryOut << "  \"candidate_last_rank\": " << result.candidateLastRank << ",\n";
    summaryOut << "  \"ambient_range\": [" << result.ambientRange.first << ", " << result.ambientRange.second << "],\n";
    summaryOut << "  \"parameters\": {\n";
    summaryOut << "    \"n_expected_cells\": " << params.nExpectedCells << ",\n";
    summaryOut << "    \"max_percentile\": " << fixed << setprecision(6) << params.maxPercentile << ",\n";
    summaryOut << "    \"max_min_ratio\": " << params.maxMinRatio << ",\n";
    summaryOut << "    \"umi_min\": " << params.umiMin << ",\n";
    summaryOut << "    \"primary_umi_min\": " << ordMagPrimaryFloor(params) << ",\n";
    summaryOut << "    \"umi_min_frac_median\": " << params.umiMinFracMedian << ",\n";
    summaryOut << "    \"cand_max_n\": " << params.candMaxN << ",\n";
    summaryOut << "    \"ind_min\": " << params.indMin << ",\n";
    summaryOut << "    \"ind_max\": " << params.indMax << "\n";
    summaryOut << "  }\n";
    summaryOut << "}\n";
    summaryOut.close();
}
