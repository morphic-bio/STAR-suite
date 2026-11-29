#ifndef SLAM_QUANT_H
#define SLAM_QUANT_H

#include "SlamSolver.h"
#include "SlamSnpCounts.h"
#include "SlamFit.h"
#include "SlamVarianceAnalysis.h"
#include "SlamReadBuffer.h"
#include "SlamDump.h"
#include <atomic>

#include <cstdint>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <array>
#include <vector>
#include <memory>

class Genome;
class Transcriptome;
class SlamCompat;

struct SlamSnpMaskVcfOptions {
    bool conversionOnly = false;
    std::string sample;     // Sample name (optional; required in GT mode for multi-sample VCF)
    std::string mode;       // "gt" (use genotype) or "any" (ignore genotype)
    std::string filter;     // "pass" (PASS or .) or "all"
    std::string bedOut;     // Optional BED output path
    std::string summaryOut; // Optional summary TSV output path
};

struct SlamSnpMaskVcfStats {
    uint64_t recordsTotal = 0;
    uint64_t recordsFiltered = 0;
    uint64_t recordsNoSnpAlt = 0;
    uint64_t recordsNonSnpAlt = 0;
    uint64_t recordsMissingGt = 0;
    uint64_t recordsNoAltGt = 0;
    uint64_t recordsUnknownContig = 0;
    uint64_t sitesAdded = 0;
    uint64_t sitesDuplicate = 0;
};

class SlamSnpMask {
public:
    bool positionOnly = false;
    void addPosition(uint64_t pos) { positions_.insert(pos); }
    bool loadBed(const std::string& path, const Genome& genome, std::string* err);
    bool loadBedWithChrMap(const std::string& path,
                           const std::vector<std::string>& chrNames,
                           const std::vector<uint64_t>& chrStart,
                           std::string* err);
    bool loadVcf(const std::string& path,
                 const Genome& genome,
                 const SlamSnpMaskVcfOptions& opts,
                 SlamSnpMaskVcfStats* stats,
                 std::string* err);
    bool loadVcfWithChrMap(const std::string& path,
                           const std::vector<std::string>& chrNames,
                           const std::vector<uint64_t>& chrStart,
                           const SlamSnpMaskVcfOptions& opts,
                           SlamSnpMaskVcfStats* stats,
                           std::string* err);
    bool contains(uint64_t pos) const { return positions_.count(pos) > 0; }
    size_t size() const { return positions_.size(); }

private:
    std::unordered_set<uint64_t> positions_;
};

struct SlamGeneStats {
    MismatchHistogram histogram;
    double readCount = 0.0;
    double conversions = 0.0;
    double coverage = 0.0;
};

struct SlamDiagnostics {
    uint64_t readsDroppedSnpMask = 0;
    uint64_t readsDroppedStrandness = 0;
    uint64_t readsDroppedCallableLength = 0;
    uint64_t readsZeroGenes = 0;
    uint64_t readsProcessed = 0;
    uint64_t readsNAlignWithGeneZero = 0;  // reads where nAlignWithGene == 0
    uint64_t readsSumWeightLessThanOne = 0;  // reads where sumWeight < 1.0
    std::map<size_t, uint64_t> nTrDistribution;  // nTr -> count
    std::map<size_t, uint64_t> callableLengthDistribution;  // post-trim consensus callable positions -> count
    std::map<size_t, uint64_t> geneSetSizeDistribution;  // gene set size -> count
    std::map<size_t, uint64_t> nAlignWithGeneDistribution;  // nAlignWithGene -> count
    std::map<double, uint64_t> sumWeightDistribution;  // sumWeight bucket -> count (bucketed)
    
    // Compat mode counters (incremented by callers, not SlamCompat)
    // NOTE: Alignment-level counters (one per alignment, not per read)
    uint64_t compatAlignsReclassifiedIntronic = 0;  // Alignments reclassified as intronic
    uint64_t compatAlignsLenientAccepted = 0;       // Alignments accepted via lenient overlap
    uint64_t compatAlignsOverlapWeightApplied = 0;  // Alignments where weight was adjusted
    
    // Position-level counters (one per genomic position)
    uint64_t compatPositionsSkippedOverlap = 0;     // Positions skipped due to PE overlap
    uint64_t compatPositionsSkippedTrim = 0;        // Positions skipped due to trim guards
};

struct SlamSnpDetectionStats {
    uint64_t saturatedSites = 0;
    uint64_t maskEntries = 0;
    uint64_t blacklistEntries = 0;
    // SNP threshold estimation stats
    double mismatchFracUsed = 0.0;      // Threshold actually used
    double mismatchFracAuto = 0.0;      // Auto-estimated threshold (0 if not computed)
    std::string mismatchFracMode;       // "auto" or "explicit"
    uint32_t kneeBin = 0;               // Bin index of detected knee (0 if fallback)
    uint64_t eligibleSites = 0;         // Sites with coverage >= threshold
};

struct SlamTransitionStats {
    double coverage[4] = {0.0, 0.0, 0.0, 0.0};
    double mismatches[4][4] = {{0.0}};
};

struct SlamPositionStats {
    double coverage[2][2][4] = {};
    double mismatches[2][2][4][4] = {};
};

enum class SlamDebugDropReason : uint8_t {
    None = 0,
    NoGenes = 1,
    SnpMask = 2,
    Strandness = 3,
    ZeroWeight = 4
};

struct SlamDebugGeneStats {
    double exonicWeight = 0.0;
    double intronicWeight = 0.0;
    double senseWeight = 0.0;
    double antisenseWeight = 0.0;
    double conversions = 0.0;
    double coverage = 0.0;
    uint64_t readsAssigned = 0;
    uint64_t readsAssignedIntronic = 0;
    uint64_t dropsSnpMask = 0;
    uint64_t dropsStrandness = 0;
};

struct SlamDebugReadRecord {
    std::string readName;
    std::string readLoc;
    uint32_t geneId = 0;
    bool intronic = false;
    bool oppositeStrand = false;
    double weight = 0.0;
    uint16_t nT = 0;
    uint16_t k = 0;
    uint32_t readLength = 0;
    SlamDebugDropReason status = SlamDebugDropReason::None;
    bool snpBuffered = false;
    std::string convReadPos;
    std::string convGenPos;
};

enum class SlamMismatchCategory : uint8_t {
    Exonic = 0,
    ExonicSense = 1,
    Intronic = 2,
    IntronicSense = 3,
    Count
};

constexpr size_t kSlamMismatchCategoryCount = static_cast<size_t>(SlamMismatchCategory::Count);
const char* slamMismatchCategoryName(SlamMismatchCategory cat);

class SlamQuant {
public:
    explicit SlamQuant(uint32_t nGenes, bool snpDetect = false, double snpMismatchFrac = -1.0, bool snpObsAnyMismatch = false);
    SlamQuant(uint32_t nGenes, std::vector<uint8_t> allowedGenes, bool snpDetect = false, double snpMismatchFrac = -1.0, bool snpObsAnyMismatch = false);

    void addRead(uint32_t geneId, uint16_t nT, uint16_t tc, double weight);
    void addTransitionBase(SlamMismatchCategory category, uint32_t readPos, bool secondMate,
                           bool overlap, bool opposite, int genomicBase, int readBase, double weight,
                           bool geneMinus);
    bool snpDetectEnabled() const { return snpDetectEnabled_; }
    // Record an observation for SNP masking. Depending on configuration, "alt" can mean:
    // - conversion mismatch (T->C/A->G) or
    // - any mismatch
    size_t saturatedSnpSites() const;
    void recordSnpObservation(uint64_t pos, bool anyMismatch, bool convMismatch);
    SlamSnpMask detectSnpMask(SlamSnpDetectionStats& stats) const;

    // Get raw SNP mask data (for mask build pre-pass)
    // Returns copy of internal snpMask_ map before finalization
    SlamSnpPileup getSnpMaskData() const;
    
    // Variance analysis for auto-trim
    bool recordVarianceRead(uint32_t length0 = 0, uint32_t length1 = 0); // Returns false if max reads reached
    void recordVariancePosition(uint32_t mateLocalPos, uint8_t mateIndex,
                                uint8_t qual, bool isT, bool isTc);
    void recordVariancePosition(uint32_t readPos, uint8_t qual, bool isT, bool isTc);
    SlamVarianceTrimResult computeVarianceTrim(uint32_t concatenatedLen);
    SlamVarianceTrimResult computeVarianceTrim(uint32_t concatenatedLen, uint32_t mateLen0, uint32_t mateLen1);
    bool varianceSeparateMates() const { return varianceSeparateMates_; }
    bool varianceAnalysisEnabled() const { return varianceAnalyzer_ != nullptr; }
    const SlamVarianceAnalyzer* varianceAnalyzer() const { return varianceAnalyzer_.get(); }
    void enableVarianceAnalysis(uint32_t maxReads, uint32_t minReads,
                                uint32_t smoothWindow = 5, uint32_t minSegLen = 3, uint32_t maxTrim = 15,
                                bool separateMateHistograms = false);
    void resetVarianceAnalysis();
    uint32_t getVarianceMaxReads() const;
    uint32_t getVarianceMinReads() const;
    
    // Read buffering for auto-trim replay
    void enableReadBuffer(uint64_t maxReads);
    bool readBufferEnabled() const { return readBuffer_ != nullptr; }
    bool readBufferFull() const { return readBuffer_ && readBuffer_->isFull(); }
    uint64_t readBufferSize() const { return readBuffer_ ? readBuffer_->size() : 0; }
    uint64_t readBufferCapacity() const { return readBuffer_ ? readBuffer_->capacity() : 0; }
    bool bufferRead(SlamBufferedRead&& read);
    const SlamReadBuffer* readBuffer() const { return readBuffer_.get(); }
    void clearReadBuffer();
    uint64_t readBufferMemoryBytes() const { return readBuffer_ ? readBuffer_->memoryBytes() : 0; }
    
    static bool collectBufferedVariance(SlamVarianceAnalyzer& analyzer, const SlamBufferedRead& read,
                                        const SlamSnpMask* mask, int strandness);
    // Replay buffered reads with trim applied
    // Returns number of reads replayed
    uint64_t replayBufferedReads(SlamCompat* compat, const SlamSnpMask* snpMask, int strandness,
                                 uint32_t minCallableLength = 30);

    // Dump buffer/stream for external re-quantification
    void enableDumpBuffer(uint64_t maxReads);
    bool enableDumpWriter(const std::string& path,
                          uint64_t maxReads,
                          std::atomic<uint64_t>* globalCounter,
                          std::string* err);
    bool dumpEnabled() const { return dumpBuffer_ != nullptr || dumpWriter_ != nullptr; }
    bool dumpBufferFull() const;
    uint64_t dumpBufferSize() const { return dumpBuffer_ ? dumpBuffer_->size() : 0; }
    bool bufferDumpRead(SlamBufferedRead&& read);
    const SlamReadBuffer* dumpBuffer() const { return dumpBuffer_.get(); }
    const SlamDumpPartWriter* dumpWriter() const { return dumpWriter_.get(); }
    SlamDumpPartWriter* dumpWriter() { return dumpWriter_.get(); }
    void closeDumpWriter();
    void merge(const SlamQuant& other);
    void write(const Transcriptome& tr, const std::string& outFile,
               double errorRate, double convRate,
               bool vbOverdisp, double vbPhi,
               double vbPriorAlpha, double vbPriorBeta) const;
    void write(const std::vector<std::string>& geneIds, const std::vector<std::string>& geneNames,
               const std::string& outFile, const SlamFitParameters& parameters) const;
    void writeGrandSlam(const Transcriptome& tr, const std::string& outFile,
                        const std::string& outFileNamePrefix,
                        double errorRate, double convRate,
                        bool vbOverdisp, double vbPhi,
                        double vbPriorAlpha, double vbPriorBeta) const;
    bool writeCountBinomial(const Transcriptome& tr, const std::string& outFile,
                            const std::string& sampleLabel,
                            const std::string& format) const;
    bool writeCountBinomial(const std::vector<std::string>& geneIds,
                            const std::vector<std::string>& geneNames,
                            const std::string& outFile,
                            const std::string& sampleLabel,
                            const std::string& format) const;
    void writeDiagnostics(const std::string& diagFile) const;
    void writeTransitions(const std::string& outFile) const;
    void writeMismatches(const std::string& outFile, const std::string& condition) const;
    void writeMismatchDetails(const std::string& outFile) const;
    void writeTopMismatches(const Transcriptome& tr, const std::string& refFile,
                           const std::string& mismatchFile, size_t topN) const;
    
    // Get position transition data for QC (gene-oriented exonic observations)
    // Returns map: position -> {tc_cov, tc_mm, ta_cov, ta_mm}
    std::unordered_map<uint32_t, std::tuple<double, double, double, double>> getPositionTransitionData() const;
    void initDebug(const Transcriptome& tr,
                   const std::unordered_set<std::string>& debugGenes,
                   const std::unordered_set<std::string>& debugReads,
                   size_t maxReads,
                   const std::string& outPrefix);
    bool debugEnabled() const { return debugEnabled_; }
    bool debugGenesEnabled() const { return debugEnabled_ && !debugGeneMask_.empty(); }
    bool debugGeneEnabled(uint32_t geneId) const;
    bool debugReadMatch(const char* readName) const;
    void debugCountDrop(uint32_t geneId, SlamDebugDropReason reason);
    void debugAddAssignment(uint32_t geneId, double weight, bool intronic,
                            bool oppositeStrand, uint16_t nT, uint16_t tc);
    void debugLogRead(const SlamDebugReadRecord& record);
    void writeDebug(const Transcriptome& tr, double errorRate, double convRate,
                    bool vbOverdisp, double vbPhi,
                    double vbPriorAlpha, double vbPriorBeta) const;
    // Enable/collect SNP-site debug for investigating counting parity.
    // absPos is STAR's 0-based genome-wide coordinate (same coordinate space as snpMask_ keys).
    void enableSnpSiteDebug(uint64_t absPos, int window, const std::string& locString);
    bool snpSiteDebugEnabled() const { return debugSnpEnabled_; }
    void debugSnpSiteObserve(uint64_t absPos, bool anyMismatch, bool convMismatch,
                             double weight, bool primaryFlag, int mapq);

    const std::vector<SlamFit>& fits(const SlamFitParameters& parameters) const { return fitGenes(parameters); }
    void setFitWorkers(size_t workers) { fitWorkers_ = workers ? workers : 1; }
    size_t fitPasses() const { return fitPasses_; }
    size_t fitResultBytes() const { return fittedGenes_.capacity() * sizeof(SlamFit); }
    double selectConversionRate(double error, double fixed, bool automatic, double phi,
                                std::ostream& log) const;
    const std::vector<SlamGeneStats>& genes() const { return geneStats_; }
    const std::vector<uint8_t>& allowedGenes() const { return allowedGenes_; }
    SlamDiagnostics& diagnostics() { return diag_; }
    const SlamDiagnostics& diagnostics() const { return diag_; }

private:
    std::vector<SlamGeneStats> geneStats_;
    mutable bool fitsValid_ = false;
    mutable SlamFitParameters fitParameters_{};
    mutable std::vector<SlamFit> fittedGenes_;
    mutable size_t fitPasses_ = 0;
    size_t fitWorkers_ = 1;
    const std::vector<SlamFit>& fitGenes(const SlamFitParameters&) const;

    SlamDiagnostics diag_;
    std::array<SlamTransitionStats, kSlamMismatchCategoryCount> transitions_;
    std::array<SlamTransitionStats, kSlamMismatchCategoryCount> transitionsFirst_;
    std::array<SlamTransitionStats, kSlamMismatchCategoryCount> transitionsSecond_;
    std::vector<std::array<double, 3>> rnaTransitions_; // Trials, T>C and T>A by cycle
    std::array<std::vector<SlamPositionStats>, kSlamMismatchCategoryCount> positionTransitions_;
    bool snpDetectEnabled_ = false;
    bool snpObsAnyMismatch_ = false; // if true, count any mismatch as alt; otherwise count conversions only
    double snpMismatchFrac_ = -1.0;  // <=0 means auto-estimate
    SlamSnpPileup snpMask_;
    std::vector<uint8_t> allowedGenes_;
    bool debugEnabled_ = false;
    size_t debugMaxReads_ = 0;
    std::string debugOutPrefix_;
    std::vector<uint8_t> debugGeneMask_;
    std::vector<SlamDebugGeneStats> debugGeneStats_;
    std::unordered_set<std::string> debugReadSet_;
    std::vector<SlamDebugReadRecord> debugReadRecords_;

    // SNP-site debug (separate from gene/read debug; shares debugOutPrefix_)
    bool debugSnpEnabled_ = false;
    uint64_t debugSnpAbsPos_ = 0;
    int debugSnpWindow_ = 0;
    std::string debugSnpLoc_;
    // Per-offset arrays (index = offset + debugSnpWindow_)
    std::vector<uint64_t> debugSnpCov_;
    std::vector<uint64_t> debugSnpAnyMis_;
    std::vector<uint64_t> debugSnpConvMis_;
    std::vector<uint64_t> debugSnpCovPrimary_;
    std::vector<uint64_t> debugSnpAnyMisPrimary_;
    std::vector<uint64_t> debugSnpConvMisPrimary_;
    std::vector<uint64_t> debugSnpCovNh1_;
    std::vector<uint64_t> debugSnpAnyMisNh1_;
    std::vector<uint64_t> debugSnpConvMisNh1_;
    std::vector<uint64_t> debugSnpCovNhGt1_;
    std::vector<uint64_t> debugSnpAnyMisNhGt1_;
    std::vector<uint64_t> debugSnpConvMisNhGt1_;
    std::vector<uint64_t> debugSnpCovMapq20_;
    std::vector<uint64_t> debugSnpAnyMisMapq20_;
    std::vector<uint64_t> debugSnpConvMisMapq20_;
    
    // Variance analysis
    std::unique_ptr<SlamVarianceAnalyzer> varianceAnalyzer_;
    uint32_t varianceMaxReads_ = 0;
    uint32_t varianceMinReads_ = 0;
    bool varianceSeparateMates_ = false;
    
    // Read buffer for auto-trim replay
    std::unique_ptr<SlamReadBuffer> readBuffer_;
    std::unique_ptr<SlamReadBuffer> dumpBuffer_;
    std::unique_ptr<SlamDumpPartWriter> dumpWriter_;
};

#endif
