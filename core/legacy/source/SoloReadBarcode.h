#ifndef H_SoloReadBarcode
#define H_SoloReadBarcode
#include <set>
#include "IncludeDefine.h"
#include "Parameters.h"
#include "SoloReadBarcodeStats.h"
#include "PipSeq.h"
#include "SplitSeq.h"

class SoloReadBarcode {
private:
    Parameters &P;
    
public:
    ParametersSolo &pSolo;    

    
    uint32 homoPolymer[4];//homopolymer constants
    string cbSeq, umiSeq, cbQual, umiQual, bSeq, bQual;
    vector<string> bStrings; //barcode strings from SAM tags
    string cbSeqCorrected;
    uint64 umiB;
    pipseq::Decoded pipDecoded;
    // [0] total; then one category per read, [1]..[8] summing to the total:
    // accepted with exact CB, accepted with corrected CB, short, non-ACGT CB,
    // no match, ambiguous, non-ACGT UMI, homopolymer UMI.
    // [9]..[12]: accepted reads corrected in round 1-4 (a read can count in several).
    std::array<uint64_t, 13> splitStats{};
    splitseq::ExactCounts splitExactCounts, splitPrefixCounts;
    void finishSplitseqTies();
    void countSplitseqBarcode(const splitseq::Decoded& decoded, int umiStatus);
    // total, exact, corrected, invalid CB, nonmatch, phase tie, invalid BI
    // (also counted in exact or corrected), ambiguous tier
    std::array<uint64_t, 8> pipStats{};
    //int64  cbI;
    int32 cbMatch = -1;//-1: no match, 0: exact, 1: 1 match with 1MM, >1: # of matches with 1MM
    int32 umiCheck;//umi check status
    string cbMatchString;//CB matches and qualities
    vector<uint64> cbMatchInd;//matches
    // Raw mismatch-quality byte for each entry in cbMatchInd when cbMatch>1.
    // Keeping this structured avoids reparsing cbMatchString in direct-hash
    // paths; cbMatchString remains the legacy spool representation.
    vector<uint8_t> cbMatchQual;
    vector<uint32> cbReadCountExact;
    //map <uint32,uint32> cbReadCountMap;//count read per CB for no WL

    // UR tag (raw UMI) for clique correction
    string urSeq;        // Raw UMI string from UR:Z tag
    uint32_t urPacked;   // Packed UR (24 bits)
    bool urValid = false;        // True if UR tag was present and valid

    // Sample/tag detection token (5-bit, 0xFF = not detected)
    uint8_t detectedSampleToken; // Set by ReadAlign::outputAlignments before record()
    // Zero-based slot in the optional Flex decision sidecar. It is set by
    // the ordinary reader or fused alignment handoff before the resolver.
    uint64_t flexDecisionSidecarOrdinal = UINT64_MAX;

    // Legacy H1X2 residual-alignment field retained for decision-sidecar
    // compatibility. Probe seed-and-extend decisions are now terminal.
    uint16_t residualAnchorGeneIdx15;

    array<uint64,256> qualHist;
    SoloReadBarcodeStats stats;

    SoloReadBarcode(Parameters &Pin);
    void getCBandUMI(char **readSeq, char **readQual, uint64 *readLen,
                     const string &readNameExtraIn, const uint32 &readFilesIndex,
                     const char *readName, uint64 readNameLength=UINT64_MAX, uint64 oneBasedReadNumber=UINT64_MAX);
    // Handle the common exact/unique-H1 simple-barcode case directly from
    // LSB-first two-bit CB/UMI values. Returns false when the existing string
    // path is required (ambiguous/N/unsupported configuration).
    bool getCBandUMIPackedFast(uint64 cbPackedLsb, uint64 umiPackedLsb,
                               const char *barcodeQual, uint64 barcodeReadLength);
    void addCounts(const SoloReadBarcode &rfIn);
    void addStats(const SoloReadBarcode &rfIn);
    void statsOut(ofstream &streamOut);
    void matchCBtoWL(string &cbSeq1, string &cbQual1, vector<uint64> &cbWL,
                     int32 &cbMatch1, vector<uint64> &cbMatchInd1,
                     string &cbMatchString1,
                     vector<uint8_t> *cbMatchQual1 = nullptr);
    bool convertCheckUMI();
    void addStats(const int32 cbMatch1);
    // Segmented-barcode assays (SoloReadBarcode_segmentedAssays.cpp).
    void getCBandUMIpipseq(char **readSeq, uint64 *readLen);
    void getCBandUMIsplitseq(char **readSeq, char **readQual, uint64 *readLen,
                             const char *readName, uint64 readNameLength, uint32 fileIndex, uint64 oneBasedReadNumber);
    

protected:
    void readNameExtra();
};

// Inline CB correction counters (for debugging/validation)
uint64_t getInlineCbExactCount();
uint64_t getInlineCbCorrectedCount();
uint64_t getInlineCbNRescuedCount();
uint64_t getInlineCbRejectedCount();
uint64_t getInlineCbWithNCount();

#endif
