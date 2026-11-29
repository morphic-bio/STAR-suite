#include "ReadAlign.h"
#include "SlamQuant.h"
#include "SlamCompat.h"
#include "SlamReadBuffer.h"
#include <algorithm>
#include <cstring>
#include <sstream>

namespace {
struct GenomicInterval {
    uint64_t start;
    uint64_t end;
};

inline void addInterval(std::vector<GenomicInterval>& intervals, uint64_t start, uint64_t end) {
    if (start <= end) {
        intervals.push_back({start, end});
    }
}

inline bool containsPosAny(const std::vector<GenomicInterval>& intervals, uint64_t pos) {
    for (const GenomicInterval& interval : intervals) {
        if (pos >= interval.start && pos <= interval.end) {
            return true;
        }
    }
    return false;
}

struct SlamConsensusObservation {
    uint64_t genomicPos = 0;
    uint32_t readPos = 0;
    uint32_t mateLocalPos = 0;
    uint32_t mateLen = 0;
    uint8_t refBase = 0;
    uint8_t readBase = 0;
    uint8_t qual = 0;
    bool secondMate = false;
    bool overlap = false;
    bool trimPass = true;
    bool snpPass = true;
    bool isT = false;
    bool isTc = false;
    bool isSnpConv = false;
};

inline bool chooseConsensusObservation(const std::vector<SlamConsensusObservation>& observations,
                                       size_t begin, size_t end, bool requireTrimPass,
                                       SlamConsensusObservation& chosen, bool forPileup = false) {
    if (begin >= end) {
        return false;
    }

    int agreedBase = -1;
    for (size_t i = begin; i < end; ++i) {
        if (forPileup && !observations[i].snpPass) continue;
        int base = static_cast<int>(observations[i].readBase);
        if (agreedBase < 0) {
            agreedBase = base;
        } else if (agreedBase != base) {
            return false;
        }
    }

    const SlamConsensusObservation* best = nullptr;
    for (size_t i = begin; i < end; ++i) {
        const SlamConsensusObservation& obs = observations[i];
        if ((forPileup && !obs.snpPass) || (requireTrimPass && !obs.trimPass)) {
            continue;
        }
        if (best == nullptr || obs.qual > best->qual ||
            (obs.qual == best->qual && best->secondMate && !obs.secondMate)) {
            best = &obs;
        }
    }
    if (best == nullptr) {
        return false;
    }
    chosen = *best;
    return true;
}

inline std::string buildReadLoc(const Transcript& trOut, const Genome& genOut) {
    if (trOut.Chr >= genOut.chrName.size()) {
        return "";
    }
    std::ostringstream oss;
    oss << genOut.chrName[trOut.Chr];
    oss << (trOut.Str == 1 ? "-" : "+");
    oss << ":";
    uint64 chrStart = (trOut.Chr < genOut.chrStart.size()) ? genOut.chrStart[trOut.Chr] : 0;
    for (uint iex = 0; iex < trOut.nExons; ++iex) {
        uint64 gStart = trOut.exons[iex][EX_G];
        if (gStart >= chrStart) {
            gStart -= chrStart;
        }
        uint64 len = trOut.exons[iex][EX_L];
        uint64 gEnd = gStart + len;
        if (iex > 0) {
            oss << "|";
        }
        oss << gStart << "-" << gEnd;
    }
    return oss.str();
}

} // namespace

bool ReadAlign::slamCollect(const Transcript& trOut, const std::set<uint32_t>& geneIds, double weight, bool isIntronic) {
    if (slamQuant == nullptr || weight <= 0.0) {
        return false;
    }
    // The BySJout spool records the originating lane on every held fragment.
    // Mapping workers own their SlamCompat, so replay can restore its actual trims.
    if (P.outFilterBySJoutStage == 2 && !P.quant.slam.bySJoutLaneTrims.empty()) {
        const auto& trims = P.quant.slam.bySJoutLaneTrims.at(readFilesIndex);
        slamCompat->updateTrims(trims.trim5p[0], trims.trim3p[0], trims.trim5p[1], trims.trim3p[1]);
    }
    bool debugEnabled = slamQuant->debugEnabled();
    bool debugReadMatch = false;
    if (debugEnabled) {
        debugReadMatch = slamQuant->debugReadMatch(readName);
    }
    if (geneIds.empty()) {
        if (!isIntronic) {
            slamQuant->diagnostics().readsZeroGenes++;
        }
        if (debugEnabled && debugReadMatch) {
            std::string name(readName ? readName : "");
            size_t end = name.find_first_of(" \t");
            if (end != std::string::npos) {
                name = name.substr(0, end);
            }
            if (!name.empty() && name[0] == '@') {
                name.erase(0, 1);
            }
            SlamDebugReadRecord rec;
            rec.readName = name;
            rec.readLoc = buildReadLoc(trOut, genOut);
            rec.status = SlamDebugDropReason::NoGenes;
            rec.readLength = static_cast<uint32_t>(readLength[0] + readLength[1]);
            slamQuant->debugLogRead(rec);
        }
        return false;
    }

    std::set<uint32_t> groups[2];
    for (uint32_t id : geneIds) {
        if (id >= chunkTr->geStr.size()) continue;
        const unsigned strand = chunkTr->geStr[id];
        if (strand != 1 && strand != 2) continue;  // No annotated RNA direction.
        const bool opposite = (strand - 1 != trOut.Str);
        if ((P.quant.slam.strandness == 1 && opposite) ||
            (P.quant.slam.strandness == 2 && !opposite)) {
            // The strand filter acts per gene, so the debug tables record it per gene.
            if (debugEnabled && slamQuant->debugGeneEnabled(id)) {
                slamQuant->debugCountDrop(id, SlamDebugDropReason::Strandness);
            }
            if (debugEnabled && (debugReadMatch || slamQuant->debugGeneEnabled(id))) {
                std::string name(readName ? readName : "");
                name = name.substr(0, name.find_first_of(" \t"));
                if (!name.empty() && name[0] == '@') name.erase(0, 1);
                SlamDebugReadRecord rec;
                rec.readName = name;
                rec.readLoc = buildReadLoc(trOut, genOut);
                rec.geneId = id;
                rec.intronic = isIntronic;
                rec.oppositeStrand = opposite;
                rec.weight = weight;
                rec.readLength = static_cast<uint32_t>(readLength[0] + readLength[1]);
                rec.status = SlamDebugDropReason::Strandness;
                slamQuant->debugLogRead(rec);
            }
            continue;
        }
        groups[strand - 1].insert(id);
    }
    if (groups[0].empty() && groups[1].empty()) {
        ++slamQuant->diagnostics().readsDroppedStrandness;
        return false;
    }
    const bool mixed = !groups[0].empty() && !groups[1].empty();
    bool counted = false;
    for (unsigned strand = 0; strand < 2; ++strand) {
        if (groups[strand].empty()) continue;
        counted |= slamCollectGeneStrand(trOut, groups[strand], weight, isIntronic,
                                         strand == 1, mixed, !mixed || strand == 0);
    }
    return counted;
}

bool ReadAlign::slamCollectGeneStrand(const Transcript& trOut, const std::set<uint32_t>& geneIds,
                                      double weight, bool isIntronic, bool isMinus,
                                      bool mixed, bool firstGroup) {
    const bool debugEnabled = slamQuant->debugEnabled();
    const bool debugReadMatch = debugEnabled && slamQuant->debugReadMatch(readName);
    const bool varianceCollecting = !mixed && P.quant.slam.autoTrimDetectionPass &&
        slamQuant->varianceAnalysisEnabled() && slamQuant->recordVarianceRead(readLength[0], readLength[1]);
    char* R = Read1[trOut.roStr == 0 ? 0 : 2];
    const bool oppositeStrand = (isMinus != (trOut.Str == 1));

    bool debugGeneMatch = false;
    if (debugEnabled && slamQuant->debugGenesEnabled()) {
        for (uint32_t geneId : geneIds) {
            if (slamQuant->debugGeneEnabled(geneId)) {
                debugGeneMatch = true;
                break;
            }
        }
    }
    bool debugThisRead = debugReadMatch || debugGeneMatch;
    std::string readNameStr;
    std::string readLocStr;
    uint32_t readLen = static_cast<uint32_t>(readLength[0] + readLength[1]);
    if (debugEnabled && debugThisRead) {
        readNameStr = readName ? readName : "";
        size_t end = readNameStr.find_first_of(" \t");
        if (end != std::string::npos) {
            readNameStr = readNameStr.substr(0, end);
        }
        if (!readNameStr.empty() && readNameStr[0] == '@') {
            readNameStr.erase(0, 1);
        }
        readLocStr = buildReadLoc(trOut, genOut);
    }
    SlamMismatchCategory category = isIntronic ? SlamMismatchCategory::Intronic : SlamMismatchCategory::Exonic;
    SlamMismatchCategory senseCategory = isIntronic ? SlamMismatchCategory::IntronicSense : SlamMismatchCategory::ExonicSense;

    // Optional dump record for external re-quant
    SlamBufferedRead dumpRead;
    const bool dumpEnabled = slamQuant->dumpEnabled() && !slamQuant->dumpBufferFull();
    if (dumpEnabled) {
        std::string name(readName ? readName : "");
        size_t end = name.find_first_of(" \t");
        if (end != std::string::npos) {
            name = name.substr(0, end);
        }
        if (!name.empty() && name[0] == '@') {
            name.erase(0, 1);
        }
        dumpRead.readName = name;
        dumpRead.readLength0 = static_cast<uint32_t>(readLength[0]);
        dumpRead.readLength1 = static_cast<uint32_t>(readLength[1]);
        dumpRead.isMinus = (trOut.Str == 1);
        dumpRead.oppositeStrand = oppositeStrand;
        dumpRead.geneIds.assign(geneIds.begin(), geneIds.end());
        dumpRead.weight = weight;
        dumpRead.isIntronic = isIntronic;
        dumpRead.mixedStrands = mixed;
        dumpRead.fileIndex = readFilesIndex;
    }
    bool snpDetect = slamQuant->snpDetectEnabled() && !isIntronic;
    std::vector<uint32_t> debugConvReadPos;
    std::vector<uint64_t> debugConvGenPos;
    bool capturePositions = debugThisRead && !isIntronic;
    if (capturePositions) {
        debugConvReadPos.reserve(8);
        debugConvGenPos.reserve(8);
    }

    uint16_t nT = 0;
    uint16_t k = 0;

    if (slamSnpMask && !slamSnpMask->positionOnly) {
        for (uint iex = 0; iex < trOut.nExons; ++iex) {
            uint64 gStart = trOut.exons[iex][EX_G];
            uint64 len = trOut.exons[iex][EX_L];
            for (uint64 ii = 0; ii < len; ++ii) {
                uint64 gpos = gStart + ii;
                if (slamSnpMask->contains(gpos)) {
                    if (firstGroup) slamQuant->diagnostics().readsDroppedSnpMask++;
                    if (debugEnabled) {
                        for (uint32_t geneId : geneIds) {
                            if (slamQuant->debugGeneEnabled(geneId)) {
                                slamQuant->debugCountDrop(geneId, SlamDebugDropReason::SnpMask);
                            }
                            if (debugReadMatch || slamQuant->debugGeneEnabled(geneId)) {
                                SlamDebugReadRecord rec;
                                rec.readName = readNameStr;
                                rec.readLoc = readLocStr;
                                rec.geneId = geneId;
                                rec.intronic = isIntronic;
                                rec.oppositeStrand = oppositeStrand;
                                rec.weight = weight;
                                rec.readLength = readLen;
                                rec.status = SlamDebugDropReason::SnpMask;
                                slamQuant->debugLogRead(rec);
                            }
                        }
                    }
                    return false; // discard read if it overlaps SNP mask
                }
            }
        }
    }

    std::vector<GenomicInterval> mateIntervals[2];
    bool hasMate = (readLength[1] > 0);
    if (hasMate) {
        mateIntervals[0].reserve(trOut.nExons);
        mateIntervals[1].reserve(trOut.nExons);
        for (uint iex = 0; iex < trOut.nExons; ++iex) {
            uint mate = trOut.exons[iex][EX_iFrag];
            if (mate > 1) {
                continue;
            }
            uint64 gStart = trOut.exons[iex][EX_G];
            uint64 len = trOut.exons[iex][EX_L];
            addInterval(mateIntervals[mate], gStart, gStart + len - 1);
        }
        for (int mate = 0; mate < 2; ++mate) {
            std::sort(mateIntervals[mate].begin(), mateIntervals[mate].end(),
                      [](const GenomicInterval& a, const GenomicInterval& b) {
                          if (a.start != b.start) {
                              return a.start < b.start;
                          }
                          return a.end < b.end;
                      });
        }
    } else if (readLength[0] > 0) {
        mateIntervals[0].reserve(trOut.nExons);
        for (uint iex = 0; iex < trOut.nExons; ++iex) {
            uint64 gStart = trOut.exons[iex][EX_G];
            uint64 len = trOut.exons[iex][EX_L];
            addInterval(mateIntervals[0], gStart, gStart + len - 1);
        }
    }

    auto mateInfoForPosition = [&](uint exonIndex, uint64_t rposRaw,
                                   uint32_t& readPos, uint32_t& mateLocalPos,
                                   uint32_t& mateLen, bool& secondMate) -> bool {
        uint mate = hasMate ? trOut.exons[exonIndex][EX_iFrag] : 0;
        if (mate > 1) {
            return false;
        }
        const uint leftMate = hasMate ? trOut.Str : 0;
        const uint32_t leftMateLen = static_cast<uint32_t>(readLength[leftMate]);
        if (hasMate && rposRaw == leftMateLen) {
            return false;
        }
        uint64_t mateOffset = 0;
        if (hasMate && mate != leftMate) {
            mateOffset = static_cast<uint64_t>(leftMateLen) + 1;
        }
        if (rposRaw < mateOffset) {
            return false;
        }
        uint64_t orientedMatePos = rposRaw - mateOffset;
        mateLen = static_cast<uint32_t>(readLength[mate]);
        if (orientedMatePos >= mateLen || mateLen == 0) {
            return false;
        }

        bool mateReversed = false;
        if (hasMate) {
            mateReversed = (mate == 0) ? (trOut.Str == 1) : (trOut.Str == 0);
        } else {
            mateReversed = (trOut.Str == 1);
        }
        mateLocalPos = mateReversed ?
            (mateLen - 1 - static_cast<uint32_t>(orientedMatePos)) :
            static_cast<uint32_t>(orientedMatePos);
        secondMate = (mate == 1);
        readPos = secondMate ?
            static_cast<uint32_t>(readLength[0]) + mateLocalPos :
            mateLocalPos;
        return true;
    };

    auto qualityForPosition = [&](bool secondMate, uint32_t mateLocalPos,
                                  uint32_t mateLen) -> uint8_t {
        const unsigned mate = secondMate ? 1 : 0;
        const uint32_t cycle = mateLocalPos + clipMates[mate][0].clippedN;
        if (mateLocalPos >= mateLen || cycle >= readLengthOriginal[mate]) return 0;
        return std::max(0, static_cast<int>(Qual0[mate][cycle]) - 33);
    };

    auto overlapForPosition = [&](bool secondMate, uint64_t gpos) -> bool {
        if (!hasMate) {
            return false;
        }
        const int mate = secondMate ? 1 : 0;
        return containsPosAny(mateIntervals[1 - mate], gpos);
    };

    const auto& filters = P.quant.slamSnpMask;
    const uint mapq = alignmentMapQ(nTr);
    std::vector<GenomicInterval> excludedCycles[2];
    // Coordinates here follow the alignment, including the spacer between mates.
    // Spans cover both flanks even if a nearby aligned block is shorter than the flank.
    if (filters.collecting) {
        for (uint i = 0; i < trOut.nExons; ++i) {
            const uint mate = trOut.exons[i][EX_iFrag];
            const uint64_t start = trOut.exons[i][EX_R], end = start + trOut.exons[i][EX_L];
            const uint leftMate = hasMate ? trOut.Str : 0;
            const uint64_t offset = mate == leftMate ? 0 : readLength[leftMate] + 1;
            const bool reversed = hasMate ? mate != trOut.Str : trOut.Str != 0;
            uint before = 0, after = 0;
            if (i == 0 || trOut.exons[i-1][EX_iFrag] != mate) {
                if (start > offset || clipMates[mate][reversed].clippedN) before = filters.indelFlank;
            }
            if (i+1 == trOut.nExons || trOut.exons[i+1][EX_iFrag] != mate) {
                if (end < offset + readLength[mate] || clipMates[mate][!reversed].clippedN) after = filters.indelFlank;
            } else {
                const uint64_t next = trOut.exons[i+1][EX_R];
                const bool splice = trOut.canonSJ[i] >= 0 || trOut.sjAnnot[i] == 1;
                after = splice ? filters.junctionFlank : filters.indelFlank;
                if (next > end) after = std::max(after, static_cast<uint>(filters.indelFlank));
                if (after) addInterval(excludedCycles[mate], next, next + after - 1);
            }
            if (before) addInterval(excludedCycles[mate], start, start + before - 1);
            if (after && end) addInterval(excludedCycles[mate], end > after ? end-after : 0, end-1);
        }
    }
    std::vector<SlamConsensusObservation> observations;
    observations.reserve(static_cast<size_t>(readLength[0] + readLength[1]));

    for (uint iex = 0; iex < trOut.nExons; ++iex) {
        uint64 gStart = trOut.exons[iex][EX_G];
        uint64 rStart = trOut.exons[iex][EX_R];
        uint64 len = trOut.exons[iex][EX_L];

        for (uint64 ii = 0; ii < len; ++ii) {
            uint64 gpos = gStart + ii;
            if ((slamSnpMask && slamSnpMask->positionOnly && slamSnpMask->contains(gpos)) ||
                (P.quant.slam.detectedMask && P.quant.slam.detectedMask->contains(gpos))) continue;
            uint8_t r1 = static_cast<uint8_t>(R[rStart + ii]);
            uint8_t g1 = static_cast<uint8_t>(genOut.G[gpos]);
            if (r1 > 3 || g1 > 3) {
                continue;
            }
            uint64 rposRaw = rStart + ii;
            uint32_t readPos = 0;
            uint32_t mateLocalPos = 0;
            uint32_t mateLen = 0;
            bool secondMate = false;
            if (!mateInfoForPosition(iex, rposRaw, readPos, mateLocalPos, mateLen, secondMate)) {
                continue;
            }
            bool overlap = overlapForPosition(secondMate, gpos);
            
            // Get quality score for this position (needed for variance and buffering)
            uint8_t qual = qualityForPosition(secondMate, mateLocalPos, mateLen);

            bool isT = false;
            bool isTc = false;
            if (!isIntronic) {
                if (!isMinus) {
                    isT = (g1 == 3);
                    isTc = (g1 == 3 && r1 == 1);
                } else {
                    isT = (g1 == 0);
                    isTc = (g1 == 0 && r1 == 2);
                }
            }

            // Buffer for external re-quant dump (before trim filtering)
            if (dumpEnabled) {
                SlamBufferedPosition bp;
                bp.readPos = readPos;
                bp.genomicPos = gpos;
                bp.refBase = g1;
                bp.readBase = r1;
                bp.qual = qual;
                bp.secondMate = secondMate;
                bp.overlap = overlap;
                dumpRead.positions.push_back(bp);
            }

            bool trimPass = true;
            if (slamCompat) {
                if (slamCompat->cfg().ignoreOverlap && overlap) {
                    trimPass = false;
                } else if (!slamCompat->compatShouldCountPos(mateLocalPos, mateLen,
                                                            secondMate ? 1u : 0u)) {
                    trimPass = false;
                }
            }

            SlamConsensusObservation obs;
            obs.genomicPos = gpos;
            obs.readPos = readPos;
            obs.mateLocalPos = mateLocalPos;
            obs.mateLen = mateLen;
            obs.refBase = g1;
            obs.readBase = r1;
            obs.qual = qual;
            obs.secondMate = secondMate;
            obs.overlap = overlap;
            obs.trimPass = trimPass;
            obs.snpPass = !filters.collecting || (mapq >= static_cast<uint>(filters.minMapQ) &&
                qual >= filters.minBaseQ && !containsPosAny(excludedCycles[secondMate], rposRaw));
            obs.isT = isT;
            obs.isTc = isTc;
            obs.isSnpConv = (g1 == 3 && r1 == 1) || (g1 == 0 && r1 == 2);
            observations.push_back(obs);
        }
    }

    std::sort(observations.begin(), observations.end(),
              [](const SlamConsensusObservation& a, const SlamConsensusObservation& b) {
                  if (a.genomicPos != b.genomicPos) {
                      return a.genomicPos < b.genomicPos;
                  }
                  if (a.secondMate != b.secondMate) {
                      return !a.secondMate;
                  }
                  return a.qual > b.qual;
              });

    std::vector<SlamConsensusObservation> callableObservations;
    callableObservations.reserve(observations.size());

    for (size_t begin = 0; begin < observations.size();) {
        size_t end = begin + 1;
        while (end < observations.size() &&
               observations[end].genomicPos == observations[begin].genomicPos) {
            ++end;
        }

        SlamConsensusObservation untrimmedObs;
        if (varianceCollecting && chooseConsensusObservation(observations, begin, end, false, untrimmedObs)) {
            if (hasMate && readLength[1] > 0 && slamQuant->varianceSeparateMates()) {
                uint8_t mateVarIndex = untrimmedObs.secondMate ? 1 : 0;
                slamQuant->recordVariancePosition(untrimmedObs.mateLocalPos, mateVarIndex,
                                                  untrimmedObs.qual, untrimmedObs.isT,
                                                  untrimmedObs.isTc);
            } else {
                slamQuant->recordVariancePosition(untrimmedObs.readPos, untrimmedObs.qual,
                                                  untrimmedObs.isT, untrimmedObs.isTc);
            }
        }
        if ((snpDetect || (!isIntronic && slamQuant->snpSiteDebugEnabled())) && firstGroup &&
            chooseConsensusObservation(observations, begin, end, false, untrimmedObs, true)) {
            bool isAnyMis = (untrimmedObs.refBase != untrimmedObs.readBase);
            if (slamQuant->snpSiteDebugEnabled()) {
                slamQuant->debugSnpSiteObserve(untrimmedObs.genomicPos, isAnyMis,
                                               untrimmedObs.isSnpConv, weight,
                                               trOut.primaryFlag, mapq);
            }
            slamQuant->recordSnpObservation(untrimmedObs.genomicPos, isAnyMis,
                                            untrimmedObs.isSnpConv);
        }

        if (P.quant.slam.detectingSnps) {
            begin = end;
            continue;
        }
        SlamConsensusObservation obs;
        if (chooseConsensusObservation(observations, begin, end, true, obs)) {
            callableObservations.push_back(obs);
        } else if (firstGroup && slamCompat) {
            bool anyTrimmed = false;
            bool anyOverlapSkipped = false;
            for (size_t i = begin; i < end; ++i) {
                if (!observations[i].trimPass) {
                    anyTrimmed = true;
                    anyOverlapSkipped = anyOverlapSkipped ||
                        (slamCompat->cfg().ignoreOverlap && observations[i].overlap);
                }
            }
            if (anyOverlapSkipped) {
                slamQuant->diagnostics().compatPositionsSkippedOverlap++;
            } else if (anyTrimmed) {
                slamQuant->diagnostics().compatPositionsSkippedTrim++;
            }
        }

        begin = end;
    }

    if (P.quant.slam.detectingSnps) return true;

    // Commit dump record (after position buffering)
    if (dumpEnabled) {
        slamQuant->bufferDumpRead(std::move(dumpRead));
    }

    const size_t callableLength = callableObservations.size();
    if (firstGroup) slamQuant->diagnostics().callableLengthDistribution[callableLength]++;
    const int minCallableLength = P.quant.slam.minCallableLength;
    if (minCallableLength > 0 && callableLength < static_cast<size_t>(minCallableLength)) {
        if (firstGroup) slamQuant->diagnostics().readsDroppedCallableLength++;
        return false;
    }

    const double transitionWeight = mixed ? weight * 0.5 : weight;
    for (const SlamConsensusObservation& obs : callableObservations) {
        slamQuant->addTransitionBase(category, obs.readPos, obs.secondMate, obs.overlap,
                                     oppositeStrand, obs.refBase, obs.readBase, transitionWeight, isMinus);
        if (!oppositeStrand) {
            slamQuant->addTransitionBase(senseCategory, obs.readPos, obs.secondMate,
                                         obs.overlap, false, obs.refBase, obs.readBase, transitionWeight, isMinus);
        }

        if (!isIntronic && obs.isT) {
            ++nT;
            if (obs.isTc) {
                ++k;
                if (capturePositions) {
                    debugConvReadPos.push_back(obs.readPos);
                    debugConvGenPos.push_back(obs.genomicPos);
                }
            }
        }
    }

    if (debugEnabled && slamQuant->debugGenesEnabled()) {
        for (uint32_t geneId : geneIds) {
            slamQuant->debugAddAssignment(geneId, weight, isIntronic, oppositeStrand, nT, k);
        }
    }
    std::string convReadPosStr;
    std::string convGenPosStr;
    if (debugEnabled && debugThisRead && capturePositions) {
        auto joinU32 = [](const std::vector<uint32_t>& vec) -> std::string {
            std::ostringstream oss;
            for (size_t i = 0; i < vec.size(); ++i) {
                if (i > 0) {
                    oss << ",";
                }
                oss << vec[i];
            }
            return oss.str();
        };
        auto joinU64 = [](const std::vector<uint64_t>& vec) -> std::string {
            std::ostringstream oss;
            for (size_t i = 0; i < vec.size(); ++i) {
                if (i > 0) {
                    oss << ",";
                }
                oss << vec[i];
            }
            return oss.str();
        };
        convReadPosStr = joinU32(debugConvReadPos);
        convGenPosStr = joinU64(debugConvGenPos);
    }
    if (debugEnabled && debugThisRead) {
        for (uint32_t geneId : geneIds) {
            if (debugReadMatch || slamQuant->debugGeneEnabled(geneId)) {
                SlamDebugReadRecord rec;
                rec.readName = readNameStr;
                rec.readLoc = readLocStr;
                rec.geneId = geneId;
                rec.intronic = isIntronic;
                rec.oppositeStrand = oppositeStrand;
                rec.weight = weight;
                rec.nT = nT;
                rec.k = k;
                rec.readLength = readLen;
                rec.status = SlamDebugDropReason::None;
                rec.convReadPos = convReadPosStr;
                rec.convGenPos = convGenPosStr;
                slamQuant->debugLogRead(rec);
            }
        }
    }

    if (!isIntronic) {
        for (uint32_t geneId : geneIds) {
            slamQuant->addRead(geneId, nT, k, weight);
        }
    }
    if (firstGroup) slamQuant->diagnostics().readsProcessed++;
    return true;
}
