/**
 * @file OrdMagStage.h
 * @brief Simple EmptyDrops (OrdMag) filtering stage
 * 
 * A fast knee-based filter that identifies high-confidence cells without
 * Monte Carlo simulation. Used as a fallback when EmptyDrops has insufficient
 * data (too few ambient cells, candidates, or rescues).
 */

#ifndef H_OrdMagStage
#define H_OrdMagStage

#include "scrna_types.h"
#include <string>
#include <utility>

// Structure to hold Simple EmptyDrops filtering results
struct SimpleEmptyDropsResult {
    vector<uint32> passingIndices;      // Cell indices that pass simple filter
    vector<uint32> candidateIndices;    // Candidate cell indices for EmptyDrops
    vector<uint32> ambientIndices;      // Ambient cell indices (for ambient profile)
    uint32 retainThreshold;             // Last retained UMI; passingIndices resolves boundary ties
    uint32 nCellsSimple;                // Number of cells passing simple filter
    uint32 minUMI;                      // Inclusive minimum UMI for candidates
    uint32 medianVal;                   // Median UMI value
    uint32 candidateLastRank;           // Last rank considered as candidate
    std::pair<uint32, uint32> ambientRange;  // Range of ambient indices (1-based)
};

// Type alias for backwards compatibility
using OrdMagResult = SimpleEmptyDropsResult;

// Structure for Simple EmptyDrops parameters
// Zero-initialization allows populateConfigWithDefaults() to detect unset values
struct SimpleEmptyDropsParams {
    uint32 nExpectedCells = 0;      // Expected number of cells (default: 3000)
    double maxPercentile = 0.0;      // Max percentile for robust max (default: 0.99)
    double maxMinRatio = 0.0;         // Max/min ratio (default: 10.0)
    uint32 umiMin = 0;              // Inclusive base candidate floor (default: 500)
    uint32 primaryUmiMin = 0;       // Inclusive primary floor; 0 = use umiMin (Flex)
    double umiMinFracMedian = 0.0;   // Min UMI as fraction of median (default: 0.01)
    uint32 candMaxN = 0;            // Maximum candidates (default: 20000)
    uint32 indMin = 0;              // Min index for ambient cells (default: 45000)
    uint32 indMax = 0;              // Max index for ambient cells (default: 90000)
    
    // Expected cell number: STARsolo's simple filter with the number chosen by
    // the published rule when not given, averaged over resamples
    uint32 nBootstrapSamples = 100;  // Number of bootstrap samples (default: 100)
    double recoveredCellsQuantile = 0.99;  // Quantile for baseline (default: 0.99, i.e., top 1%)
    bool useBootstrap = true;        // Whether to use bootstrap (default: true)
    uint32 maxExpectedCells = 0;     // Max expected cells for search (0 = auto from chemistry)
    uint32 minRecoveredCells = 50;   // Minimum recovered cells (default: 50)
    
    // Simple EmptyDrops is DISABLED by default (runs as fallback only)
    // Set to false via --use-simple-empty-drops to force enable
    bool disabled = true;            // If true, only runs as fallback when ED fails
    
    // Each resample has an independent PCG32 stream keyed by seed and its index.
    // Zero preserves the default stage seeds (1 for recovery, 100 for top-N).
    uint32 bootstrapSeed = 0;
    uint32 maxThreads = 0;           // Max threads for bootstrap (0 = auto: hardware_concurrency or OMP_NUM_THREADS)
    // Limit execution workers; neither this limit nor maxThreads changes draws.
    // Zero preserves the existing execution budget.
    uint32 maxConcurrentThreads = 0;

};

// Type alias for backwards compatibility
using OrdMagParams = SimpleEmptyDropsParams;

// Inclusive floor for OrdMag primary cells. Flex leaves primaryUmiMin unset,
// so primaries are trimmed at the candidate floor; non-Flex sets it apart.
inline uint32 ordMagPrimaryFloor(const SimpleEmptyDropsParams& params) {
    return params.primaryUmiMin > 0 ? params.primaryUmiMin : params.umiMin;
}

// Optional diagnostics; recording these values does not alter sampling.
struct OrdMagBootstrapTrace {
    uint32 recoveredCells = 0;
    uint32 bootstrapThreads = 0;
    double meanRetained = 0.0;
    double sdRetained = 0.0;
};

// Main class for Simple EmptyDrops (knee/rank) filtering
// Formerly known as OrdMag - renamed for clarity
class SimpleEmptyDropsStage {
public:
    // Run STARsolo's simple filter at the configured expected cell number
    // Input:
    //   - nUMIperCB: UMI counts per cell barcode
    //   - nCB: number of cell barcodes
    //   - params: Simple EmptyDrops parameters
    // Returns: SimpleEmptyDropsResult with filtered indices and thresholds
    static SimpleEmptyDropsResult runCRSimpleFilter(
        const vector<uint32>& nUMIperCB,
        uint32 nCB,
        const SimpleEmptyDropsParams& params
    );
    
    // Run STARsolo's simple filter; an unset expected cell number is chosen
    // by the published rule over resamples. Retain the rounded mean count.
    // The matrix-aware overload resolves ties by quality.
    static SimpleEmptyDropsResult runCRSimpleFilterBootstrap(
        const vector<uint32>& nUMIperCB,
        uint32 nCB,
        SimpleEmptyDropsParams& params  // Non-const: may update nExpectedCells if estimated
    );

    // Matrix-aware overload. Metadata must be empty or have nCB entries in
    // the same order as nUMIperCB. Full barcode identities make equal-quality
    // ties independent of input order. The count-only overload retains an
    // input-index fallback when these keys are unavailable. Ranking is total
    // UMIs, optional non-MT UMIs, detected genes, then full barcode identity.
    // With MT scores supplied, detectedGenes should also exclude MT features.
    static SimpleEmptyDropsResult runCRSimpleFilterBootstrap(
        const vector<uint32>& nUMIperCB,
        uint32 nCB,
        SimpleEmptyDropsParams& params,
        const vector<uint32>& detectedGenes,
        const vector<string>& barcodeIds,
        const vector<uint64_t>& nonMitoUMIs = vector<uint64_t>(),
        OrdMagBootstrapTrace* trace = nullptr
    );
    
    // Write simple emptydrops outputs to directory
    // Outputs:
    //   - passing_barcodes.txt: barcodes that pass simple filter
    //   - filter_summary.json: JSON with counts, thresholds, parameters
    //   - filtered matrix (if requested)
    static void writeOutputs(
        const SimpleEmptyDropsResult& result,
        const vector<string>& barcodes,
        const string& outputDir,
        const SimpleEmptyDropsParams& params,
        bool writeFilteredMatrix = false
    );
};

// Type alias for backwards compatibility
using OrdMagStage = SimpleEmptyDropsStage;

#endif // H_OrdMagStage
