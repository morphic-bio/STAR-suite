#include <sys/types.h>
#include <sys/stat.h>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <cstdio>

#include "IncludeDefine.h"
#include "Parameters.h"
#include "SequenceFuns.h"
#include "Genome.h"
#include "Chain.h"
#include "ReadAlignChunk.h"
#include "ReadAlign.h"
#include "Stats.h"
#include "SlamQuant.h"
#include "genomeGenerate.h"
#include "outputSJ.h"
#include "ThreadControl.h"
#include "GlobalVariables.h"
#include "TimeFunctions.h"
#include "ErrorWarning.h"
#include "sysRemoveDir.h"
#include "BAMfunctions.h"
#include "bamSortByCoordinate.h"
#include "SamtoolsSorter.h"
#include "Transcriptome.h"
#include "SpatialFeatureSidecar.h"
#include "FlexDecisionSidecar.h"
#include "SpatialR1FastqTap.h"
#include "SpatialGex.h"
#include "CountingSinkStress.h"
#include "signalFromBAM.h"
#include "mapThreadsSpawn.h"
#include "input/CbqYNoYWriter.h"
#include "SjdbClass.h"
#include "sjdbInsertJunctions.h"
#include "Variation.h"
#include "Solo.h"
#include "samHeaders.h"
#include "systemFunctions.h"
#include "ProbeListIndex.h"
#include "FlexHashCacheGenerate.h"
#include "TranscriptQuantEC.h"
#include "TranscriptVBSidecar.h"
#include "LibFormatDetection.h"
#include "TrimQcOutput.h"
#include "TrimQcShard.h"
#include "vb_engine.h"
#include "em_engine.h"
#include "ec_loader.h"
#include "gc_bias.h"
#include "fld_accumulator.h"
#include "TranscriptQuantOutput.h"
#include "SlamQuant.h"
#include "SlamDump.h"
#include "SlamVarianceAnalysis.h"
#include "SlamQcOutput.h"
#include "SnpMaskBuild.h"
#include "PfMultiProcess.h"
#include "PfMultiConfig.h"
#include "VelocytoMexWriter.h"
#include "OcmMultiMaterialize.h"
#include "host/StarHost.h"
#include "host/StarHostInternal.h"
// Note: effective_length.h not included due to Transcriptome class name conflict
// Use wrapper function instead
#include "effective_length_wrapper.h"
#include "InlineCBCorrection.h"
#include "SoloFeature_bridgeHashSnapshot.h"
#include "alignment_model.h"  // For Transcriptome and AlignmentModel
#include <memory>
#include <unordered_map>
#include <set>
#include <cstdlib>
#include <cerrno>
#include <cstring>
#include <cctype>
#include <stdexcept>

#include "twoPassRunPass1.h"

#if defined(STAR_EXTERNAL_HTSLIB) && STAR_EXTERNAL_HTSLIB
#include <htslib/sam.h>
#else
#include "htslib/htslib/sam.h"
#endif

namespace {

// Keep the already-resolved main lanes (including a current batch sample) across
// a FASTQ control pass. Rebuild reader selection for each input's compression.
struct SlamMainInput {
    explicit SlamMainInput(const Parameters& p)
        : files(p.readFilesNames), type(p.readFilesType), groups(p.outSAMattrRG),
          groupLines(p.outSAMattrRGlineSplit), clips(p.pClip.in), mates(p.readNmates) {}

    void openControl(Parameters& p, const vector<pair<string, string>>& lanes) const {
        const bool paired = !lanes.at(0).second.empty();
        p.closeReadsFiles();
        p.readFilesNames.assign(paired ? 2 : 1, {});
        for (const auto& lane : lanes) {
            if (paired != !lane.second.empty())
                exitWithError("SLAM control contains mixed single-end and paired-end lanes.\n",
                              cerr, p.inOut->logMain, EXIT_CODE_INPUT_FILES, p);
            p.readFilesNames[0].push_back(lane.first);
            if (paired) p.readFilesNames[1].push_back(lane.second);
        }
        p.readFilesType = {"Fastx"};
        p.outSAMattrRG.clear();
        p.outSAMattrRGlineSplit.clear();
        p.readFilesInit(true);
        // The main sample can be single-ended while its mask control is paired.
        // Only mate-specific clipping settings configured by the caller apply.
        for (auto& end : p.pClip.in) {
            end.N.resize(p.readNmates, 0);
            end.NafterAd.resize(p.readNmates, 0);
            end.adSeq.resize(p.readNmates, "-");
            end.adMMp.resize(p.readNmates, 0);
        }
        p.readFilesIndex = 0;
        p.openReadsFiles();
    }

    void restore(Parameters& p) const {
        p.readFilesNames = files;
        p.readFilesType = type;
        p.outSAMattrRG = groups;
        p.outSAMattrRGlineSplit = groupLines;
        p.readFilesInit(true);
        p.readNmates = mates;
        p.pClip.in = clips;
        p.readFilesIndex = 0;
    }

    vector<vector<string>> files;
    vector<string> type, groups, groupLines;
    array<ReadClipInput, 2> clips;
    uint mates;
};


// Discover sites on this sample's resolved inputs before any trim or counting
// pass. Use separate mapping chunks, as in STAR's junction-discovery pass.
SlamSnpMask discoverSampleSnps(Parameters& p, Genome& genome, Transcriptome* transcriptome,
                               const libem::Transcriptome* libemTranscriptome) {
    Parameters pass = p;
    pass.disownParInfoRegistry();
    pass.quant.slam.detectingSnps = true;
    pass.quant.slam.debugEnabled = false;
    pass.outSAMbool = pass.outBAMunsorted = pass.outBAMcoord = false;
    pass.quant.trSAM.bamYes = false;
    pass.outReadsUnmapped = "None";
    pass.emitYNoYyes = pass.emitYNoYFastqyes = pass.emitYNoYCbqyes = false;
    pass.emitYReadNamesyes = false;
    // Keep chimeric alignment decisions (including WithinBAM exclusions).
    // Only the quantification pass emits chimeric records.
    pass.pCh.out.junctions = pass.pCh.out.samOld = false;
    pass.outFileTmp = p.outFileTmp + "/slamSnpDiscovery/";
    if (mkdir(pass.outFileTmp.c_str(), pass.runDirPerm) != 0 && errno != EEXIST)
        exitWithError("Cannot create SLAM discovery directory " + pass.outFileTmp,
                      cerr, p.inOut->logMain, EXIT_CODE_FILE_OPEN, p);

    vector<ReadAlignChunk*> chunks(pass.runThreadN);
    for (int i = 0; i < pass.runThreadN; ++i)
        chunks[i] = new ReadAlignChunk(pass, genome, transcriptome, i, libemTranscriptome);

    p.inOut->logMain << "SLAM SNP discovery: scanning sample before quantification\n" << flush;
    mapThreadsSpawn(pass, chunks.data());
    if (pass.outFilterBySJoutStage == 1) {
        outputSJ(chunks.data(), pass);
        pass.readFilesIndex = -1;
        pass.outFilterBySJoutStage = 2;
        mapThreadsSpawn(pass, chunks.data());
        delete[] pass.sjNovelStart;
        delete[] pass.sjNovelEnd;
    }

    SlamQuant& pileup = *chunks.front()->slamQuant;
    for (size_t i = 1; i < chunks.size(); ++i) {
        pileup.merge(*chunks[i]->slamQuant);
        delete chunks[i];
    }
    SlamSnpDetectionStats stats;
    SlamSnpMask mask = pileup.detectSnpMask(stats);
    delete chunks.front();
    p.inOut->logMain << "SLAM SNP detect: passes=2 snp_sites=" << stats.maskEntries
                     << " snp_blacklist=" << stats.blacklistEntries
                     << " saturated_sites=" << stats.saturatedSites
                     << " mismatch_frac=" << stats.mismatchFracUsed << " mode=" << stats.mismatchFracMode;
    if (stats.mismatchFracAuto > 0.0)
        p.inOut->logMain << " auto_frac=" << stats.mismatchFracAuto << " knee_bin=" << stats.kneeBin
                         << " eligible_sites=" << stats.eligibleSites;
    p.inOut->logMain << '\n';
    p.closeReadsFiles();
    p.readFilesIndex = 0;
    p.iReadAll = 0;
    g_threadChunks.chunkInN = g_threadChunks.chunkOutN = 0;
    g_bamRecordIndex.store(0);
    g_statsAll.resetN();
    p.openReadsFiles();
    return mask;
}

std::string joinStrings(const std::vector<std::string> &items, const std::string &delim) {
    if (items.empty()) return "";
    std::ostringstream out;
    for (size_t i = 0; i < items.size(); ++i) {
        if (i > 0) out << delim;
        out << items[i];
    }
    return out.str();
}

std::string trimCopy(const std::string& input) {
    size_t first = input.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) {
        return "";
    }
    size_t last = input.find_last_not_of(" \t\r\n");
    return input.substr(first, last - first + 1);
}

std::string lowerCopy(std::string input) {
    for (size_t i = 0; i < input.size(); ++i) {
        input[i] = static_cast<char>(std::tolower(static_cast<unsigned char>(input[i])));
    }
    return input;
}

bool isUnsetToken(const std::string& input) {
    std::string t = lowerCopy(trimCopy(input));
    return t.empty() || t == "-" || t == "none";
}

bool flexNoGenomeCountOnlyRequested(const Parameters& P) {
    return P.runMode == "alignReads" &&
           P.pSolo.flexMode &&
           P.pSolo.flexNoAlign != 0 &&
           P.pSolo.flexPipelineStr != "no" &&
           !P.outSAMtype.empty() &&
           P.outSAMtype[0] == "None";
}

std::string normalizePathNoTrailingSlash(const std::string& input) {
    std::string out = trimCopy(input);
    while (!out.empty() && out.back() == '/') {
        out.pop_back();
    }
    return out;
}

bool pathIsSameOrUnderDir(const std::string& path, const std::string& dir) {
    if (dir.empty()) {
        return false;
    }
    if (path == dir) {
        return true;
    }
    if (path.size() <= dir.size()) {
        return false;
    }
    if (path.compare(0, dir.size(), dir) != 0) {
        return false;
    }
    return path[dir.size()] == '/';
}

void writeTranscriptVBEqDump(const std::string& path, const ECTable& ecTable, const Transcriptome& tr) {
    std::ofstream out(path.c_str());
    if (!out.is_open()) {
        throw std::runtime_error("could not create TranscriptVB EC dump: " + path);
    }

    out << tr.nTr << "\n";
    out << ecTable.ecs.size() << "\n";
    for (uint i = 0; i < tr.nTr; ++i) {
        out << tr.trID[i] << "\n";
    }

    out << std::setprecision(10);
    for (const EC& ec : ecTable.ecs) {
        const size_t nTx = ec.transcript_ids.size();
        out << nTx;
        for (uint32_t tid : ec.transcript_ids) {
            out << "\t" << tid;
        }

        if (ec.weights.size() == nTx) {
            for (double weight : ec.weights) {
                out << "\t" << weight;
            }
        } else {
            const double uniformWeight = nTx > 0 ? 1.0 / static_cast<double>(nTx) : 0.0;
            for (size_t i = 0; i < nTx; ++i) {
                out << "\t" << uniformWeight;
            }
        }
        out << "\t" << ec.count << "\n";
    }
}

std::string transcriptVBDictionaryDigest(const Transcriptome& tr) {
    std::ostringstream serialized;
    serialized << "star-suite-transcript-dictionary-v1\n" << tr.nTr << '\n' << tr.nGe << '\n';
    for (uint32_t i = 0; i < tr.nTr; ++i) {
        const std::string& transcript = tr.trID[i];
        const uint32_t gene_index = tr.trGene == nullptr ? UINT32_MAX : tr.trGene[i];
        serialized << transcript.size() << ':' << transcript << '\t'
                   << tr.trLen[i] << '\t' << gene_index << '\n';
    }
    for (uint32_t i = 0; i < tr.nGe; ++i) {
        const std::string& gene = tr.geID[i];
        serialized << gene.size() << ':' << gene << '\n';
    }
    return transcript_vb_sidecar::sha256Hex(serialized.str());
}

std::string transcriptVBFileFingerprint(const std::string& path) {
    if (path.empty() || path == "-") return "unset";
    struct stat info;
    std::ostringstream identity;
    identity << path;
    if (::stat(path.c_str(), &info) == 0) {
        identity << "\nsize=" << static_cast<unsigned long long>(info.st_size)
                 << "\nmtime=" << static_cast<long long>(info.st_mtime);
    } else {
        identity << "\nstat=unavailable";
    }
    return transcript_vb_sidecar::sha256Hex(identity.str());
}

std::string transcriptVBQuantParameterDigest(const Parameters& P) {
    std::ostringstream values;
    values << std::setprecision(17)
           << "schema=star-suite-transcriptvb-quant-v1\n"
           << "vb=" << P.quant.transcriptVB.vb << '\n'
           << "prior=" << P.quant.transcriptVB.vbPrior << '\n'
           << "gc_bias=" << P.quant.transcriptVB.gcBias << '\n'
           << "gene_output=" << P.quant.transcriptVB.geneOutput << '\n'
           << "genes_tximport=" << P.quant.transcriptVB.genesTximport << '\n'
           << "lib_type=" << P.quant.transcriptVB.libType << '\n'
           << "error_model=" << P.quant.transcriptVB.errorModelMode << '\n'
           << "frag_length_dist=" << P.quant.transcriptVB.fragLengthDistInt << '\n'
           << "effective_length=" << P.quant.transcriptVB.effectiveLengthCorrectionInt << '\n';
    return transcript_vb_sidecar::sha256Hex(values.str());
}

std::string transcriptVBCalibrationDigest(const Parameters& P) {
    std::ostringstream values;
    values << "schema=star-suite-transcriptvb-calibration-v1\n"
           << "library_format_id="
           << static_cast<unsigned>(P.quant.transcriptVB.detectedLibFormatId) << '\n'
           << "detection_complete=" << P.quant.transcriptVB.detectionComplete << '\n'
           << "preburnin_fragments=" << P.quant.transcriptVB.preBurninFrags << '\n'
           << "mini_batch_size=" << P.quant.transcriptVB.miniBatchSize << '\n'
           << "error_model=" << P.quant.transcriptVB.errorModelMode << '\n';
    return transcript_vb_sidecar::sha256Hex(values.str());
}

std::string transcriptVBInputManifestDigest(const Parameters& P) {
    std::ostringstream values;
    values << "schema=star-suite-transcriptvb-input-manifest-v1\n";
    if (!isUnsetToken(P.quant.transcriptVB.sidecarInputId)) {
        values << "stable_input_id=" << P.quant.transcriptVB.sidecarInputId << '\n';
        return transcript_vb_sidecar::sha256Hex(values.str());
    }
    for (const std::string& path : P.readFilesIn) {
        values << "input=" << path << '\n';
        struct stat info;
        if (::stat(path.c_str(), &info) == 0) {
            values << "size=" << static_cast<unsigned long long>(info.st_size)
                   << "\nmtime=" << static_cast<long long>(info.st_mtime) << '\n';
        } else {
            values << "stat=unavailable\n";
        }
    }
    for (const std::string& command : P.readFilesCommand) values << "command=" << command << '\n';
    for (const std::string& manifest : P.readFilesManifest) values << "manifest=" << manifest << '\n';
    return transcript_vb_sidecar::sha256Hex(values.str());
}

void writeTranscriptVBDoubleVectorDump(const std::string& path,
                                       const std::string& valueName,
                                       const std::vector<double>& values) {
    std::ofstream out(path.c_str());
    if (!out.is_open()) {
        return;
    }

    out << "index\t" << valueName << "\n";
    out << std::setprecision(17);
    for (size_t i = 0; i < values.size(); ++i) {
        out << i << "\t" << values[i] << "\n";
    }
}

void writeTranscriptVBGCModelDump(const std::string& path,
                                  const GCFragModel& gcModel,
                                  double total) {
    std::ofstream out(path.c_str());
    if (!out.is_open()) {
        return;
    }

    const auto& counts = gcModel.getCounts();
    out << "bin\tvalue\tnormalized\n";
    out << std::setprecision(17);
    for (int i = 0; i < GCFragModel::GC_BINS; ++i) {
        const double norm = (total > 0.0) ? counts[i] / total : 0.0;
        out << i << "\t" << counts[i] << "\t" << norm << "\n";
    }
}

void writeTranscriptVBEffLenDump(const std::string& path,
                                 const Transcriptome& tr,
                                 const std::vector<double>& effLengths) {
    std::ofstream out(path.c_str());
    if (!out.is_open()) {
        return;
    }

    out << "Name\tLength\tEffectiveLength\n";
    out << std::setprecision(17);
    const uint n = std::min<uint>(tr.nTr, static_cast<uint>(effLengths.size()));
    for (uint i = 0; i < n; ++i) {
        out << tr.trID[i] << "\t" << tr.trLen[i] << "\t" << effLengths[i] << "\n";
    }
}

bool applyPfMultiGexInputFiltering(Parameters& P) {
    if (P.runMode != "alignReads") {
        return false;
    }
    if (isUnsetToken(P.pfMulti.pfMultiConfig)) {
        return false;
    }
    if (P.readFilesNames.empty() || P.readFilesNames[0].empty()) {
        return false;
    }

    PfMultiConfig::Config cfg;
    try {
        cfg = PfMultiConfig::parseConfig(P.pfMulti.pfMultiConfig);
    } catch (const std::exception& e) {
        P.inOut->logMain << "WARNING: pf-multi GEX input filtering skipped (config parse failed): "
                         << e.what() << "\n";
        return false;
    }

    std::vector<PfMultiConfig::LibraryEntry> gexLibs = cfg.getGexLibraries();
    if (gexLibs.empty()) {
        P.inOut->logMain << "NOTICE: pf-multi GEX input filtering skipped (no Gene Expression libraries in config)\n";
        return false;
    }

    std::map<std::string, std::string> fastqMap = PfMultiConfig::parseFastqMap(P.pfMulti.crFastqMap);
    std::set<std::string> gexDirs;
    for (size_t i = 0; i < gexLibs.size(); ++i) {
        std::string resolved = PfMultiConfig::resolveFastqDir(gexLibs[i].fastqs, P.pfMulti.crFastqRoot, fastqMap);
        resolved = normalizePathNoTrailingSlash(resolved);
        if (!resolved.empty()) {
            gexDirs.insert(resolved);
        }
    }
    if (gexDirs.empty()) {
        P.inOut->logMain << "WARNING: pf-multi GEX input filtering skipped (could not resolve any GEX FASTQ directories)\n";
        return false;
    }

    const size_t originalN = P.readFilesN;
    std::vector<size_t> keepIdx;
    keepIdx.reserve(originalN);

    for (size_t ifile = 0; ifile < originalN; ++ifile) {
        std::string probePath;
        for (size_t imate = 0; imate < P.readFilesNames.size(); ++imate) {
            if (ifile < P.readFilesNames[imate].size()) {
                probePath = normalizePathNoTrailingSlash(P.readFilesNames[imate][ifile]);
                if (!probePath.empty()) {
                    break;
                }
            }
        }
        if (probePath.empty()) {
            continue;
        }

        bool matched = false;
        for (std::set<std::string>::const_iterator it = gexDirs.begin(); it != gexDirs.end(); ++it) {
            if (pathIsSameOrUnderDir(probePath, *it)) {
                matched = true;
                break;
            }
        }
        if (matched) {
            keepIdx.push_back(ifile);
        }
    }

    if (keepIdx.empty()) {
        P.inOut->logMain << "WARNING: pf-multi GEX input filtering matched 0/" << originalN
                         << " FASTQ files; leaving input unchanged\n";
        return false;
    }
    if (keepIdx.size() == originalN) {
        P.inOut->logMain << "NOTICE: pf-multi GEX input filtering retained all " << originalN
                         << " FASTQ files\n";
        return false;
    }

    std::vector<std::vector<std::string> > filtered = P.readFilesNames;
    for (size_t imate = 0; imate < filtered.size(); ++imate) {
        std::vector<std::string> kept;
        kept.reserve(keepIdx.size());
        for (size_t k = 0; k < keepIdx.size(); ++k) {
            size_t idx = keepIdx[k];
            if (idx < P.readFilesNames[imate].size()) {
                kept.push_back(P.readFilesNames[imate][idx]);
            }
        }
        filtered[imate].swap(kept);
    }

    if (P.outSAMattrRG.size() > 1 && P.outSAMattrRG.size() == originalN) {
        std::vector<std::string> keptRG;
        keptRG.reserve(keepIdx.size());
        for (size_t k = 0; k < keepIdx.size(); ++k) {
            keptRG.push_back(P.outSAMattrRG[keepIdx[k]]);
        }
        P.outSAMattrRG.swap(keptRG);
    }
    if (P.outSAMattrRGlineSplit.size() > 1 && P.outSAMattrRGlineSplit.size() == originalN) {
        std::vector<std::string> keptRGLines;
        keptRGLines.reserve(keepIdx.size());
        for (size_t k = 0; k < keepIdx.size(); ++k) {
            keptRGLines.push_back(P.outSAMattrRGlineSplit[keepIdx[k]]);
        }
        P.outSAMattrRGlineSplit.swap(keptRGLines);
    }

    P.readFilesNames.swap(filtered);
    P.readFilesN = static_cast<uint32>(keepIdx.size());
    P.closeReadsFiles();
    P.openReadsFiles();

    P.inOut->logMain << "NOTICE: pf-multi GEX input filtering retained "
                     << P.readFilesN << "/" << originalN
                     << " FASTQ files for GEX mapping\n";
    return true;
}

bool ensureDirectoryTree(const std::string &path, mode_t mode, std::string &failedPath, int &failedErrno) {
    if (path.empty()) {
        return true;
    }
    std::string normalized = path;
    while (!normalized.empty() && normalized.back() == '/') {
        normalized.pop_back();
    }
    if (normalized.empty()) {
        return true;
    }

    size_t start = 0;
    std::string current;
    if (!normalized.empty() && normalized[0] == '/') {
        current = "/";
        start = 1;
    }

    while (start <= normalized.size()) {
        size_t slash = normalized.find('/', start);
        size_t len = (slash == std::string::npos) ? normalized.size() - start : slash - start;
        std::string token = normalized.substr(start, len);
        if (!token.empty()) {
            if (current.empty()) {
                current = token;
            } else if (current == "/") {
                current += token;
            } else {
                current += "/" + token;
            }
            if (mkdir(current.c_str(), mode) != 0 && errno != EEXIST) {
                failedPath = current;
                failedErrno = errno;
                return false;
            }
        }
        if (slash == std::string::npos) {
            break;
        }
        start = slash + 1;
    }
    return true;
}

bool buildVbGeneWeights(const std::vector<const SlamReadBuffer*>& buffers,
                        const std::vector<double>& genePosterior,
                        uint64_t maxReads,
                        std::vector<double>* out,
                        std::string* err) {
    if (out == nullptr) {
        if (err) *err = "Null output for VB gene weights";
        return false;
    }
    std::vector<const SlamBufferedRead*> reads;
    reads.reserve(maxReads > 0 ? static_cast<size_t>(maxReads) : 1024);
    for (const auto* buffer : buffers) {
        if (buffer == nullptr) continue;
        for (const auto& r : buffer->reads()) {
            if (maxReads > 0 && reads.size() >= maxReads) break;
            reads.push_back(&r);
        }
        if (maxReads > 0 && reads.size() >= maxReads) break;
    }
    out->assign(reads.size(), 0.0);
    if (reads.empty()) {
        return true;
    }
    std::vector<double> scores(reads.size(), 0.0);
    std::unordered_map<std::string, double> sumByRead;
    std::unordered_map<std::string, size_t> countByRead;
    sumByRead.reserve(reads.size());
    countByRead.reserve(reads.size());

    for (size_t i = 0; i < reads.size(); ++i) {
        const auto& r = *reads[i];
        double score = 0.0;
        for (uint32_t gid : r.geneIds) {
            if (gid < genePosterior.size()) {
                score += genePosterior[gid];
            }
        }
        scores[i] = score;
        std::string key = std::to_string(r.fileIndex) + "\t" + r.readName;
        sumByRead[key] += score;
        countByRead[key] += 1;
    }
    for (size_t i = 0; i < reads.size(); ++i) {
        const auto& r = *reads[i];
        std::string key = std::to_string(r.fileIndex) + "\t" + r.readName;
        double denom = sumByRead[key];
        size_t count = countByRead[key];
        if (denom > 0.0) {
            (*out)[i] = scores[i] / denom;
        } else if (count > 0) {
            (*out)[i] = 1.0 / static_cast<double>(count);
        }
    }
    return true;
}

} // namespace
#include "parametersDefault.xxd"

void usage(int usageType)
{
    cout << "Usage: STAR  [options]... --genomeDir /path/to/genome/index/   --readFilesIn R1.fq R2.fq\n";
    cout << "Spliced Transcripts Alignment to a Reference (c) Alexander Dobin, 2009-2022\n\n";
    cout << "STAR-suite version=" << STAR_SUITE_VERSION << "\n";
    cout << "STAR upstream version=" << STAR_UPSTREAM_VERSION << "\n";
    cout << "STAR genome compatibility version=" << STAR_GENOME_COMPAT_VERSION << "\n";
    cout << "STAR-suite source revision=" << STAR_SUITE_SOURCE_REVISION << "\n";
    cout << "STAR compilation time,server,dir=" << COMPILATION_TIME_PLACE << "\n";
    cout << "For more details see:\n";
    cout << "<https://github.com/alexdobin/STAR>\n";
    cout << "<https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf>\n";

    if (usageType == 0)
    { // brief
        cout << "\nTo list all parameters, run STAR --help\n";
    }
    else if (usageType == 1)
    { // full
        cout.write(reinterpret_cast<char *>(parametersDefault),
                   parametersDefault_len);
    };
    exit(0);
};

// STAR's run, in the global namespace as the former main() was, so that name
// lookup inside it is unchanged. star::host::runMain (below) is its public
// entry: the STAR executable's main() (STARmain.cpp) calls it with no hooks;
// a host program links libstar_suite.a and passes its own (host/StarHost.h).
static int starRunMain(int argInN, char *argIn[], const star::host::Hooks *hooks)
{
    if (!star::host::detail::enterRunMain()) {
        std::cerr << "EXITING because of fatal ERROR: star::host::runMain may be called only once per process\n";
        return EXIT_CODE_RUNTIME;
    }
    ThreadControl::setExternalDomainLabel(star::host::detail::externalLabel(hooks));

    // If no argument is given, or the first argument is either '-h' or '--help', run usage()
    if (argInN == 1)
    {
        usage(0);
    }
    else if (argInN == 2 && (strcmp("-h", argIn[1]) == 0 || strcmp("--help", argIn[1]) == 0))
    {
        usage(1);
    };

    time(&g_statsAll.timeStart);

    ///////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////// Parameters
    Parameters P; // all parameters
    P.hostHooks = hooks;
    P.inputParameters(argInN, argIn);
    star::host::detail::attachLog(&P.inOut->logMain);
    applyPfMultiGexInputFiltering(P);
    std::shared_ptr<PfMultiPreloadHandle> pfMultiPreload = startPfMultiConfigPreload(P);
    std::shared_ptr<PfFeatureAssignHandle> pfAssignHandle;
    if (pfMultiPreload) {
        P.inOut->logMain << "NOTICE: pf-preload async preparation started during STAR initialization\n";
    }
    {
        const char* asyncEnv = getenv("STAR_PF_ASYNC_ASSIGN");
        const bool asyncAssign = (asyncEnv == nullptr || strcmp(asyncEnv, "0") != 0);
        if (asyncAssign) {
            pfAssignHandle = startPfFeatureAssignment(P, pfMultiPreload);
        }
    }
    if (pfAssignHandle) {
        P.inOut->logMain << timeMonthDayTime()
                         << " ..... pf-feature-assign Phase A launched (async)\n"
                         << flush;
    }

    *(P.inOut->logStdOut) << "\t" << P.commandLine << '\n';
    *(P.inOut->logStdOut) << "\tSTAR-suite version: " << STAR_SUITE_VERSION
                          << "   STAR upstream: " << STAR_UPSTREAM_VERSION
                          << "   genome compatibility: " << P.versionGenome
                          << "   compiled: " << COMPILATION_TIME_PLACE << '\n';
    *(P.inOut->logStdOut) << timeMonthDayTime(g_statsAll.timeStart) << " ..... started STAR run\n"
                          << flush;

    // runMode
    if (P.runMode == "alignReads" || P.runMode == "soloCellFiltering" || P.runMode == "hashCacheGenerate"
        || P.runMode == "countingSinkStress")
    {
        // continue
    }
    else if (P.runMode == "genomeGenerate")
    {
        { // normal genome generation
            Genome genomeMain(P, P.pGe);
            genomeMain.genomeGenerate();
        };

        if (P.pGe.transform.type > 0)
        { // generate original genome, in addition to the transfomed generated above
            P.pGe.transform.type = 0;
            P.pGe.transform.typeString = "None";
            P.pGe.transform.vcfFile = "-";
            P.pGe.gDir += "/OriginalGenome/";
            Genome genomeOrig(P, P.pGe);
            genomeOrig.genomeGenerate();
        };

        sysRemoveDir(P.outFileTmp);
        P.inOut->logMain << "DONE: Genome generation, EXITING\n"
                         << flush;
        P.cleanupParInfoForExit();
        exit(0);
    }
    else if (P.runMode == "liftOver")
    {
        for (uint ii = 0; ii < P.pGe.gChainFiles.size(); ii++)
        {
            Chain chain(P, P.pGe.gChainFiles.at(ii));
            chain.liftOverGTF(P.pGe.sjdbGTFfile, P.outFileNamePrefix + "GTFliftOver_" + to_string(ii + 1) + ".gtf");
            P.inOut->logMain << "DONE: lift-over of GTF file, EXITING\n"
                             << flush;
            P.cleanupParInfoForExit();
            exit(0);
        };
    }
    else
    {
        P.inOut->logMain << "EXITING because of INPUT ERROR: unknown value of input parameter runMode=" << P.runMode << endl
                         << flush;
        P.cleanupParInfoForExit();
        exit(1);
    };

    // transcriptome placeholder (loaded only if P.quant.yes)
    Transcriptome *transcriptomeMain = nullptr;
    std::unique_ptr<spatial_feature_sidecar::Writer> spatialFeatureWriter;
    std::unique_ptr<flex_decision_sidecar::Writer> flexDecisionWriter;
    std::unique_ptr<spatial_r1_fastq_tap::Writer> spatialR1FastqTapWriter;
    std::unique_ptr<spatial_gex::Pipeline> spatialGexPipeline;
    std::vector<std::string> spatialFlexFeatureIds;
    std::vector<double> vbGenePosterior;
    bool vbGenePosteriorReady = false;

    if (P.pSolo.flexDecisionSidecarEnabled) {
        flex_decision_sidecar::WriterConfig decisionConfig;
        decisionConfig.path = P.pSolo.flexDecisionSidecarPath;
        decisionConfig.starSuiteVersion = STAR_SUITE_VERSION;
        decisionConfig.sourceRevision = STAR_SUITE_SOURCE_REVISION;
        decisionConfig.cachePath = P.pSolo.hashScreenFile;
        flexDecisionWriter.reset(new flex_decision_sidecar::Writer());
        std::string sidecarError;
        if (!flexDecisionWriter->open(decisionConfig, sidecarError)) {
            exitWithError(
                "EXITING because the Flex decision sidecar could not be opened: "
                    + sidecarError + "\n",
                std::cerr, P.inOut->logMain, EXIT_CODE_FILE_OPEN, P);
        }
        P.pSolo.flexDecisionSidecarWriter = flexDecisionWriter.get();
        P.inOut->logMain << "Flex decision sidecar output: "
                         << P.pSolo.flexDecisionSidecarPath << "\n" << flush;
    }

    const auto finalizeFlexDecisionSidecar = [&](std::uint64_t totalReads) {
        if (!flexDecisionWriter) return;
        std::string sidecarError;
        if (!flexDecisionWriter->finalize(totalReads, sidecarError)) {
            exitWithError(
                "EXITING because the Flex decision sidecar could not be finalized: "
                    + sidecarError + "\n",
                std::cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
        }
        P.pSolo.flexDecisionSidecarWriter = nullptr;
        P.inOut->logMain << timeMonthDayTime()
                         << " ..... finalized Flex decision sidecar (reads="
                         << totalReads << ")\n" << flush;
    };

    // --runMode soloCellFiltering executes and exits before genome/mapping
    if (P.runMode == "soloCellFiltering") {
        Transcriptome transcriptomeCellFilter(P);
        Solo soloCellFilter(P, transcriptomeCellFilter);
    }

    if (P.runMode == "countingSinkStress") {
        runCountingSinkStress(P);
        P.cleanupParInfoForExit();
        exit(0);
    }

    const auto initializeSpatialPipeline = [&]() {
        const bool spatialFlex = P.soloSpatialFlexIntegratedEnabled;
        if (spatialFlex) {
            ProbeListIndex featureAxis;
            uint32_t deprecatedCount = 0;
            if (!featureAxis.load(P.pSolo.probeListPath,
                                  P.pSolo.removeDeprecated,
                                  &deprecatedCount)
                || featureAxis.empty()) {
                exitWithError(
                    "EXITING because integrated spatial Flex could not load "
                    "the probe feature axis: " + P.pSolo.probeListPath + "\n",
                    std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            if (featureAxis.size() > 0x7FFFu) {
                exitWithError(
                    "EXITING because integrated spatial Flex probe feature "
                    "axis exceeds the 15-bit resolver limit\n",
                    std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            spatialFlexFeatureIds = featureAxis.orderedGeneIds();
        }
        spatial_gex::PipelineConfig spatialConfig;
        spatialConfig.barcodeContractDirectory = P.soloSpatialBarcodeContract;
        spatialConfig.bc1OligosPath = P.soloSpatialBc1Oligos;
        spatialConfig.bc2OligosPath = P.soloSpatialBc2Oligos;
        spatialConfig.outputDirectory = P.outFileNamePrefix
            + (spatialFlex ? "SpatialFlex.out" : "SpatialGex.out");
        spatialConfig.temporaryDirectory = P.outFileTmp;
        spatialConfig.starSuiteVersion = STAR_SUITE_VERSION;
        spatialConfig.sourceRevision = STAR_SUITE_SOURCE_REVISION;
        if (spatialFlex) {
            std::string digestError;
            spatialConfig.featureAxisPath = P.pSolo.probeListPath;
            spatialConfig.featureAxisSha256 =
                spatial_feature_sidecar::sha256File(
                    P.pSolo.probeListPath, digestError);
            if (spatialConfig.featureAxisSha256.empty()) {
                exitWithError(
                    "EXITING because integrated spatial Flex could not hash "
                    "the probe feature axis: " + digestError + "\n",
                    std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            spatialConfig.featureCachePath = P.pSolo.hashScreenFile;
            spatialConfig.featureCacheSha256 =
                spatial_feature_sidecar::sha256File(
                    P.pSolo.hashScreenFile, digestError);
            if (spatialConfig.featureCacheSha256.empty()) {
                exitWithError(
                    "EXITING because integrated spatial Flex could not hash "
                    "the half-probe cache: " + digestError + "\n",
                    std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            spatialConfig.featureCount =
                static_cast<std::uint32_t>(spatialFlexFeatureIds.size());
            P.inOut->logMain
                << "Integrated spatial Flex feature axis: "
                << spatialConfig.featureAxisPath << " sha256="
                << spatialConfig.featureAxisSha256 << " features="
                << spatialConfig.featureCount << "\n"
                << "Integrated spatial Flex half-probe cache: "
                << spatialConfig.featureCachePath << " sha256="
                << spatialConfig.featureCacheSha256 << "\n";
        }
        spatialConfig.expectedReads = P.soloSpatialExpectedReads;
        spatialConfig.expectedCandidates = P.soloSpatialExpectedCandidates;
        spatialConfig.threads = static_cast<std::uint32_t>(P.runThreadN);
        spatialConfig.products = P.soloSpatialAssignmentProductMask;
        spatialConfig.scales = P.soloSpatialBinSizeMask;
        spatialConfig.memoryFraction = P.soloSpatialMemoryFraction;
        spatialConfig.overflowPolicy = P.soloSpatialOverflowSpill
            ? spatial_gex::OverflowPolicy::Spill : spatial_gex::OverflowPolicy::Fail;
        spatialConfig.spillHighWaterCandidatesPerThread =
            P.soloSpatialSpillHighWaterCandidates;
        spatialConfig.requirePairedCompletion = spatialFlex;
        spatialConfig.flexFeatureMode = spatialFlex;
        std::string spatialError;
        spatialGexPipeline = spatial_gex::Pipeline::create(spatialConfig, spatialError);
        if (!spatialGexPipeline) {
            exitWithError("EXITING because integrated spatial "
                              + string(spatialFlex ? "Flex" : "GEX")
                              + " initialization failed: "
                              + spatialError + "\n",
                          std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
        }
        P.spatialGexPipeline = spatialGexPipeline.get();
        P.inOut->logMain << "Integrated spatial "
                         << (spatialFlex ? "Flex" : "GEX") << " output: "
                         << spatialConfig.outputDirectory << "\n"
                         << "Integrated spatial all-memory peak bytes: "
                         << spatialGexPipeline->memoryModel().peakBytes
                         << "; bounded downstream spool bytes: "
                         << spatialGexPipeline->memoryModel().downstreamSpoolBytes
                         << "; bounded spool disk bytes: "
                         << spatialGexPipeline->memoryModel()
                                .downstreamSpoolDiskBytes
                         << "; selected estimate bytes: "
                         << (spatialConfig.overflowPolicy
                                 == spatial_gex::OverflowPolicy::Spill
                                 ? spatialGexPipeline->memoryModel()
                                       .downstreamSpoolBytes
                                 : spatialGexPipeline->memoryModel().peakBytes)
                         << "; budget bytes: "
                         << spatialGexPipeline->memoryBudgetBytes() << "\n" << flush;
        };

    const auto finalizeSpatialPipeline = [&]() {
    if (spatialGexPipeline) {
        const std::vector<std::string> &geneIds =
            P.soloSpatialFlexIntegratedEnabled
                ? spatialFlexFeatureIds
                : (transcriptomeMain->geIDCanonical.empty()
                    ? transcriptomeMain->geID
                    : transcriptomeMain->geIDCanonical);
        std::string spatialError;
        if (!spatialGexPipeline->finalize(geneIds, spatialError)) {
            exitWithError("EXITING because integrated spatial "
                              + string(P.soloSpatialFlexIntegratedEnabled
                                           ? "Flex" : "GEX")
                              + " finalization failed: "
                              + spatialError + "\n",
                          std::cerr, P.inOut->logMain, EXIT_CODE_INCONSISTENT_DATA, P);
        }
        const spatial_gex::PipelineSummary &summary = spatialGexPipeline->summary();
        P.spatialGexPipeline = nullptr;
        P.inOut->logMain << timeMonthDayTime()
                         << " ..... finalized integrated spatial "
                         << (P.soloSpatialFlexIntegratedEnabled ? "Flex" : "GEX")
                         << " (joined_reads="
                         << summary.joinedReads << ", cliques=" << summary.readCliques
                         << ", hard_molecules=" << summary.hardMolecules << ")\n" << flush;
    }
    };

    std::string flexNoGenomeReason;
    if (flexNoGenomeCountOnlyActivationGuard(P, &flexNoGenomeReason)) {
        P.inOut->logMain << "Flex count-only no-genome: active\n" << flush;
        if (P.soloSpatialFlexIntegratedEnabled) initializeSpatialPipeline();
        runFlexNoGenomeCountOnly(P);
        finalizeSpatialPipeline();
        time(&g_statsAll.timeFinish);
        finalizeFlexDecisionSidecar(g_statsAll.readN);

        g_statsAll.progressReport(P.inOut->logProgress);
        P.inOut->logProgress << "ALL DONE!\n" << flush;
        P.inOut->logFinal.open((P.outFileNamePrefix + "Log.final.out").c_str());
        g_statsAll.reportFinal(P.inOut->logFinal);
        *P.inOut->logStdOut << timeMonthDayTime(g_statsAll.timeFinish) << " ..... finished successfully\n"
                            << flush;

        P.inOut->logMain << "ALL DONE!\n" << flush;
        if (P.outTmpKeep == "None") {
            sysRemoveDir(P.outFileTmp);
        }

        P.closeReadsFiles();
        P.cleanupParInfoForExit();
        delete P.inOut;
        return 0;
    }
    if (P.soloSpatialFlexIntegratedEnabled) {
        exitWithError("EXITING because spatial Flex requires the no-genome route: "
                          + flexNoGenomeReason + "\n",
                      std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
    }
    if (flexNoGenomeCountOnlyRequested(P)) {
        P.inOut->logMain << "Flex count-only no-genome: not active ("
                         << (flexNoGenomeReason.empty() ? "strict predicate rejected command" : flexNoGenomeReason)
                         << ")\n" << flush;
    }

    ////////////////////////////////////////////////////////////////////////
    ///////////////////////////////// Genome
    Genome genomeMain(P, P.pGe);
    genomeMain.genomeLoad();
    genomeMain.loadAlignExcludedRegions();

    if (P.pGe.transform.outYes) {
        genomeMain.Var = new Variation(P, genomeMain.chrStart, genomeMain.chrNameIndex, false);//no variation for mapGen, only for genOut
        genomeMain.genomeOut.g->Var = new Variation(P, genomeMain.genomeOut.g->chrStart, genomeMain.genomeOut.g->chrNameIndex, P.var.yes);
    } else {
        genomeMain.Var = new Variation(P, genomeMain.chrStart, genomeMain.chrNameIndex, P.var.yes);
    };

    SjdbClass sjdbLoci;

    if (P.sjdbInsert.pass1) {
        Genome genomeMain1 = genomeMain; // not sure if I need to create the copy - genomeMain1 below should not be changed
        sjdbInsertJunctions(P, genomeMain, genomeMain1, sjdbLoci);
    };

    /////////////////////////////////////////////////////////////////////////////////////////////////START
    if (P.runThreadN > 1)
    {
        g_threadChunks.threadArray = new pthread_t[P.runThreadN];
        pthread_mutex_init(&g_threadChunks.mutexInRead, NULL);
        pthread_mutex_init(&g_threadChunks.mutexOutSAM, NULL);
        pthread_mutex_init(&g_threadChunks.mutexOutBAM1, NULL);
        pthread_mutex_init(&g_threadChunks.mutexOutUnmappedFastx, NULL);
        pthread_mutex_init(&g_threadChunks.mutexOutFilterBySJout, NULL);
        pthread_mutex_init(&g_threadChunks.mutexStats, NULL);
        pthread_mutex_init(&g_threadChunks.mutexBAMsortBins, NULL);
        pthread_mutex_init(&g_threadChunks.mutexError, NULL);
        if (P.emitYNoYFastqyes) {
            const uint32 yFastqEmitCount = P.yFastqEmitReadCount();
            for (uint32 imate = 0; imate < yFastqEmitCount; imate++) {
                pthread_mutex_init(&g_threadChunks.mutexOutYFastq[imate], NULL);
                pthread_mutex_init(&g_threadChunks.mutexOutNoYFastq[imate], NULL);
            }
        }
    };

    g_statsAll.progressReportHeader(P.inOut->logProgress);

    /////////////////////////////////////////////////////////////////////////////
    //////////////////////////////////// 2-pass 1st pass
    twoPassRunPass1(P, genomeMain, transcriptomeMain, sjdbLoci);

    // Shared libem Transcriptome sequence cache for error model (read-only, shared across threads)
    std::unique_ptr<libem::Transcriptome> libem_transcriptome;
    
    if (P.quant.yes)
    { // load transcriptome
        transcriptomeMain = new Transcriptome(P);

        if (P.soloSpatialGexIntegratedEnabled) initializeSpatialPipeline();

        if (P.soloSpatialFeatureSidecarEnabled) {
            spatial_feature_sidecar::WriterConfig sidecarConfig;
            sidecarConfig.prefix = P.soloSpatialFeatureSidecar;
            sidecarConfig.starSuiteVersion = STAR_SUITE_VERSION;
            sidecarConfig.sourceRevision = STAR_SUITE_SOURCE_REVISION;
            sidecarConfig.featureType = "GeneFull";
            sidecarConfig.strand = P.pSolo.strand;
            sidecarConfig.crMultimapRescue = P.pSolo.crMultimapRescue;
            sidecarConfig.crIntronicFallback = P.pSolo.crMultimapRescueIntronic;
            sidecarConfig.policy = "GeneFull;MultiGeneUMI_CR;1MM_CR;Unique;Forward;CellFilter=None;SAM=None;CrRescueEvidence="
                + P.pSolo.crMultimapRescueEvidenceStr;
            std::ostringstream inputManifest;
            inputManifest << "schema\tstar_suite.spatial_feature_inputs.v1\n";
            for (std::size_t end = 0; end < P.readFilesNames.size(); ++end) {
                for (std::size_t lane = 0; lane < P.readFilesNames[end].size(); ++lane) {
                    const std::string &path = P.readFilesNames[end][lane];
                    struct stat info;
                    if (::stat(path.c_str(), &info) != 0) {
                        ostringstream errOut;
                        errOut << "EXITING because the spatial feature input manifest cannot stat "
                               << path << ": " << strerror(errno) << "\n";
                        exitWithError(errOut.str(), std::cerr, P.inOut->logMain,
                                      EXIT_CODE_INPUT_FILES, P);
                    }
                    inputManifest << "end=" << end << "\tlane=" << lane << "\tpath=" << path
                                  << "\tbytes=" << static_cast<unsigned long long>(info.st_size)
                                  << "\tmtime=" << static_cast<long long>(info.st_mtime) << '\n';
                }
            }
            sidecarConfig.inputManifest = inputManifest.str();
            spatialFeatureWriter.reset(new spatial_feature_sidecar::Writer());
            std::string sidecarError;
            const std::vector<std::string> &geneIds = transcriptomeMain->geIDCanonical.empty()
                ? transcriptomeMain->geID : transcriptomeMain->geIDCanonical;
            if (!spatialFeatureWriter->open(sidecarConfig, geneIds,
                                            transcriptomeMain->geName, sidecarError)) {
                exitWithError("EXITING because the spatial feature sidecar could not be opened: "
                                  + sidecarError + "\n",
                              std::cerr, P.inOut->logMain, EXIT_CODE_FILE_OPEN, P);
            }
            P.spatialFeatureSidecarWriter = spatialFeatureWriter.get();
            P.inOut->logMain << "Spatial GeneFull sidecar output prefix: "
                             << P.soloSpatialFeatureSidecar << "\n" << flush;

            if (P.soloSpatialR1FastqTapEnabled) {
                spatialR1FastqTapWriter.reset(new spatial_r1_fastq_tap::Writer());
                std::string tapError;
                if (!spatialR1FastqTapWriter->open(P.soloSpatialR1FastqTap, true, tapError)) {
                    exitWithError("EXITING because the fused raw-R1 FASTQ tap could not be opened: "
                                      + tapError + "\n",
                                  std::cerr, P.inOut->logMain, EXIT_CODE_FILE_OPEN, P);
                }
                P.spatialR1FastqTapWriter = spatialR1FastqTapWriter.get();
                P.inOut->logMain << "Fused raw-R1 FASTQ tap: "
                                 << P.soloSpatialR1FastqTap << "\n" << flush;
            }
        }

        // SNP mask build pre-pass (if requested)
        bool hasMaskIn = !P.quant.slamSnpMask.maskIn.empty() && P.quant.slamSnpMask.maskIn != "-" && P.quant.slamSnpMask.maskIn != "None";
        bool hasVcfIn = !P.quant.slamSnpMask.vcfIn.empty() && P.quant.slamSnpMask.vcfIn != "-" && P.quant.slamSnpMask.vcfIn != "None";
        bool hasBuildFastqs = !P.quant.slamSnpMask.buildFastqsFofn.empty() && P.quant.slamSnpMask.buildFastqsFofn != "-" && P.quant.slamSnpMask.buildFastqsFofn != "None";
        bool hasBuildBam = !P.quant.slamSnpMask.buildBam.empty() && P.quant.slamSnpMask.buildBam != "-" && P.quant.slamSnpMask.buildBam != "None";
        
        if (hasBuildBam && !hasMaskIn && !hasBuildFastqs) {
            // Build mask from existing BAM
            // Note: Full integration pending - for now, users should call the external pileup_snp tool directly
            // See tools/pileup_snp/README.md for usage
            ostringstream errOut;
            errOut << "EXITING: --slamSnpMaskBuildBam is not yet fully integrated into STAR.\n"
                   << "SOLUTION: Use the external pileup_snp tool directly:\n"
                   << "  tools/pileup_snp/pileup_snp --bam <bam> --bed <candidates.bed> --ref <ref.fa> --output <mask.bed.gz>\n"
                   << "Then load the mask with --slamSnpMaskIn <mask.bed.gz>\n"
                   << "Future versions will support direct BAM-based mask building from within STAR.\n";
            exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
        }
        
        if (hasVcfIn && !hasMaskIn) {
            P.inOut->logMain << timeMonthDayTime() << " ..... loading SNP mask from VCF\n" << flush;
            *P.inOut->logStdOut << timeMonthDayTime() << " ..... loading SNP mask from VCF\n" << flush;

            SlamSnpMask maskFromVcf;
            SlamSnpMaskVcfOptions opts;
            opts.conversionOnly = P.quant.slamSnpMask.alleles == "conversion";
            opts.sample = P.quant.slamSnpMask.vcfSample;
            opts.mode = P.quant.slamSnpMask.vcfMode;
            opts.filter = P.quant.slamSnpMask.vcfFilter;
            opts.bedOut = P.quant.slamSnpMask.bedOut;
            opts.summaryOut = P.quant.slamSnpMask.summaryOut;
            SlamSnpMaskVcfStats stats;
            std::string err;
            if (!maskFromVcf.loadVcf(P.quant.slamSnpMask.vcfIn, *genomeMain.genomeOut.g, opts, &stats, &err)) {
                ostringstream errOut;
                errOut << "EXITING because of fatal error loading VCF SNP mask: "
                       << P.quant.slamSnpMask.vcfIn << "\n";
                if (!err.empty()) {
                    errOut << "Details: " << err << "\n";
                }
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            P.inOut->logMain << timeMonthDayTime() << " ..... VCF mask loaded\n"
                            << "    records: " << stats.recordsTotal << "\n"
                            << "    filtered: " << stats.recordsFiltered << "\n"
                            << "    sites added: " << stats.sitesAdded << "\n";
            if (!P.quant.slamSnpMask.bedOut.empty()) {
                P.inOut->logMain << "    BED out: " << P.quant.slamSnpMask.bedOut << "\n";
            }
            if (!P.quant.slamSnpMask.summaryOut.empty()) {
                P.inOut->logMain << "    summary out: " << P.quant.slamSnpMask.summaryOut << "\n";
            }

            if (P.quant.slamSnpMask.buildOnly) {
                P.inOut->logMain << "Exiting after mask build (--slamSnpMaskOnly)\n" << flush;
                sysRemoveDir(P.outFileTmp);
                P.cleanupParInfoForExit();
                exit(0);
            }

            maskFromVcf.positionOnly = P.quant.slamSnpMask.maskMode == "position";
            P.quant.slam.snpMask = new SlamSnpMask(std::move(maskFromVcf));
        } else if (hasBuildFastqs && !hasMaskIn) {
            // Build mask from FASTQs
            P.inOut->logMain << timeMonthDayTime() << " ..... starting SNP mask build pre-pass\n" << flush;
            *P.inOut->logStdOut << timeMonthDayTime() << " ..... starting SNP mask build\n" << flush;
            
            SnpMaskBuild maskBuilder(P, *genomeMain.genomeOut.g);
            
            // Parse FOFN
            std::vector<std::pair<std::string, std::string>> fastqPairs;
            std::string err;
            if (!maskBuilder.parseFofn(P.quant.slamSnpMask.buildFastqsFofn, fastqPairs, &err)) {
                ostringstream errOut;
                errOut << "EXITING because of fatal INPUT error: failed to parse FOFN "
                       << P.quant.slamSnpMask.buildFastqsFofn << "\n";
                if (!err.empty()) {
                    errOut << "Details: " << err << "\n";
                }
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            
            P.inOut->logMain << "Parsed " << fastqPairs.size() << " FASTQ pair(s) from FOFN\n";
            
            SlamMainInput mainInput(P);
            mainInput.openControl(P, fastqPairs);
            // The mask prepass runs before the sample's chimeric output is initialized.
            const uint sampleChimSegmentMin = P.pCh.segmentMin;
            P.pCh.segmentMin = 0;
            P.pCh.out.bam = false;
            P.quant.slamSnpMask.collecting = true;

            // Create ReadAlignChunk for mask build
            // Force-enable SLAM + SNP observation collection for this pre-pass, but do NOT swap SlamQuant
            // (swapping risks dangling pointers and also bypasses debug configuration done in ReadAlignChunk).
            bool originalSlamYes = P.quant.slam.yes;
            P.quant.slam.yes = true;

            ReadAlignChunk* RAchunkMask = new ReadAlignChunk(P, genomeMain, transcriptomeMain, 0,
                                                            libem_transcriptome.get());
            
            // Run alignment to collect observations
            P.inOut->logMain << timeMonthDayTime() << " ..... aligning reads for mask build\n" << flush;
            RAchunkMask->processChunks();
            if (P.outFilterBySJoutStage == 1) {
                // Control reads held by the junction filter belong in the pileup too.
                // The pre-pass has one chunk; outputSJ scans one chunk per thread.
                const int sampleThreads = P.runThreadN;
                P.runThreadN = 1;
                outputSJ(&RAchunkMask, P);
                P.runThreadN = sampleThreads;
                P.readFilesIndex = -1;
                P.outFilterBySJoutStage = 2;
                RAchunkMask->processChunks();
                delete[] P.sjNovelStart;
                delete[] P.sjNovelEnd;
                P.sjNovelStart = P.sjNovelEnd = nullptr;
                P.sjNovelN = 0;
                P.outFilterBySJoutStage = 1;
            }
            
            // Extract data from SlamQuant and run EM/filtering
            if (!RAchunkMask->slamQuant)
                exitWithError("SLAM mask building requires a loaded gene annotation.\n",
                              cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            P.inOut->logMain << "SLAM SNP mask saturated_sites=" << RAchunkMask->slamQuant->saturatedSnpSites() << "\n";
            maskBuilder.extractFromSlamQuant(RAchunkMask->slamQuant);

            // If SNP-site debug was enabled, write debug outputs now (mask-only runs exit before SLAM quant writes).
            if (P.quant.slam.debugEnabled && RAchunkMask->slamQuant != nullptr) {
                RAchunkMask->slamQuant->writeDebug(*transcriptomeMain, P.quant.slam.errorRate, P.quant.slam.convRate,
                                                  P.quant.slam.vbOverdisp, P.quant.slam.vbOverdispPhi,
                                                  P.quant.slam.vbOverdispPriorAlpha, P.quant.slam.vbOverdispPriorBeta);
            }
            
            // Restore original settings
            P.quant.slam.yes = originalSlamYes;
            delete RAchunkMask;
            P.pCh.segmentMin = sampleChimSegmentMin;
            P.quant.slamSnpMask.collecting = false;
            P.closeReadsFiles();
            mainInput.restore(P);
            P.iReadAll = 0;
            g_threadChunks.chunkInN = g_threadChunks.chunkOutN = 0;
            g_bamRecordIndex.store(0);
            g_statsAll.resetN();
            if (P.runMode == "alignReads" && !P.quant.slamSnpMask.buildOnly) P.openReadsFiles();

            // Now run mask build processing (EM fit, filtering, etc.)
            // Log mask build parameters
            P.inOut->logMain << timeMonthDayTime() << " ..... building SNP mask using model: " 
                            << P.quant.slamSnpMask.model << "\n";
            P.inOut->logMain << "    mismatch counting mode (kMode): " << P.quant.slamSnpMask.kMode << "\n";
            if (P.quant.slamSnpMask.model == "binom") {
                double p_err = (P.quant.slamSnpMask.err >= 0.0) ? P.quant.slamSnpMask.err : P.quant.slam.snpErrUsed;
                if (p_err < P.quant.slam.snpErrMinThreshold) {
                    p_err = P.quant.slam.snpErrMinThreshold;
                }
                P.inOut->logMain << "    binomial model parameters:\n"
                                << "      p_err: " << std::fixed << std::setprecision(6) << p_err << "\n"
                                << "      pval threshold: " << std::fixed << std::setprecision(6) << P.quant.slamSnpMask.pval << "\n"
                                << "      minTcRatio: " << std::fixed << std::setprecision(3) << P.quant.slamSnpMask.minTcRatio << "\n"
                                << "      minCov: " << P.quant.slamSnpMask.minCov << "\n"
                                << "      minAlt: " << P.quant.slamSnpMask.minAlt << "\n";
            } else {
                P.inOut->logMain << "    EM model parameters:\n"
                                << "      posterior threshold: " << std::fixed << std::setprecision(3) << P.quant.slamSnpMask.posterior << "\n"
                                << "      minCov: " << P.quant.slamSnpMask.minCov << "\n"
                                << "      minAlt: " << P.quant.slamSnpMask.minAlt << "\n"
                                << "      maxIter: " << P.quant.slamSnpMask.maxIter << "\n";
            }
            
            SnpMaskBuildStats buildStats;
            if (!maskBuilder.buildMask(fastqPairs, transcriptomeMain, &buildStats, &err)) {
                ostringstream errOut;
                errOut << "EXITING because of fatal error during mask build\n";
                if (!err.empty()) {
                    errOut << "Details: " << err << "\n";
                }
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            
            // Log mask build results
            P.inOut->logMain << timeMonthDayTime() << " ..... SNP mask build completed\n"
                            << "    total sites: " << buildStats.totalSites << "\n"
                            << "    candidate sites: " << buildStats.candidateSites << "\n"
                            << "    masked sites: " << buildStats.maskedSites << "\n"
                            << "    global baseline before: " << std::fixed << std::setprecision(6) << buildStats.globalBaselineBefore << "\n"
                            << "    global baseline after: " << std::fixed << std::setprecision(6) << buildStats.globalBaselineAfter << "\n";
            if (P.quant.slamSnpMask.model == "em") {
                const auto& emResult = maskBuilder.getEMResult();
                P.inOut->logMain << "    EM iterations: " << emResult.iterations << "\n"
                                << "    EM converged: " << (emResult.converged ? "yes" : "no") << "\n"
                                << "    p_ERR: " << std::fixed << std::setprecision(6) << emResult.p_ERR << "\n";
            }
            
            // Write outputs
            if (!maskBuilder.writeBed(P.quant.slamSnpMask.bedOut, *genomeMain.genomeOut.g, &err)) {
                ostringstream errOut;
                errOut << "EXITING because of fatal error writing BED output\n";
                if (!err.empty()) {
                    errOut << "Details: " << err << "\n";
                }
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            
            if (!P.quant.slamSnpMask.summaryOut.empty()) {
                if (!maskBuilder.writeSummary(P.quant.slamSnpMask.summaryOut, buildStats, &err)) {
                    P.inOut->logMain << "WARNING: failed to write summary: " << err << "\n";
                }
            }
            
            P.inOut->logMain << timeMonthDayTime() << " ..... finished SNP mask build\n" << flush;
            *P.inOut->logStdOut << timeMonthDayTime() << " ..... finished SNP mask build\n" << flush;
            
            // If --slamSnpMaskOnly, exit here
            if (P.quant.slamSnpMask.buildOnly) {
                P.inOut->logMain << "Exiting after mask build (--slamSnpMaskOnly)\n" << flush;
                sysRemoveDir(P.outFileTmp);
                P.cleanupParInfoForExit();
                exit(0);
            }
            
            // Otherwise, load the newly built mask for use in main SLAM run
            P.quant.slam.snpBed = P.quant.slamSnpMask.bedOut;
        }
        
        // Load SNP mask (either from --slamSnpMaskIn or from newly built mask)
        if (hasMaskIn) {
            P.quant.slam.snpBed = P.quant.slamSnpMask.maskIn;
        }
        
        if (P.quant.slam.yes && !P.quant.slam.snpMask && !P.quant.slam.snpBed.empty()) {
            P.quant.slam.snpMask = new SlamSnpMask();
            P.quant.slam.snpMask->positionOnly = P.quant.slamSnpMask.maskMode == "position";
            std::string err;
            if (!P.quant.slam.snpMask->loadBed(P.quant.slam.snpBed, *genomeMain.genomeOut.g, &err)) {
                ostringstream errOut;
                errOut << "EXITING because of fatal INPUT error: failed to load slamSnpBed "
                       << P.quant.slam.snpBed << "\n";
                if (!err.empty()) {
                    errOut << "Details: " << err << "\n";
                }
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            P.inOut->logMain << "Loaded SLAM SNP BED (" << P.quant.slam.snpMask->size()
                             << " positions): " << P.quant.slam.snpBed << "\n";
        }
        
        // Validate --trimSource if provided
        if (P.quant.slam.yes && !P.quant.slam.trimSource.empty() && P.quant.slam.trimSource != "-") {
            // Check if trimSource file exists and is readable
            struct stat trimSourceStat;
            if (stat(P.quant.slam.trimSource.c_str(), &trimSourceStat) != 0) {
                ostringstream errOut;
                errOut << "EXITING because of fatal INPUT error: --trimSource file does not exist or is not accessible: "
                       << P.quant.slam.trimSource << "\n"
                       << "SOLUTION: check the file path and permissions.\n";
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            
            // Check if trimScope is per-file (trimSource is ignored in that case)
            if (P.quant.slam.trimScope == "per-file") {
                P.inOut->logMain << "WARNING: --trimSource is ignored when --trimScope per-file is set. "
                                 << "Per-file mode computes trims independently for each file.\n";
                P.quant.slam.trimSource = "";  // Clear to avoid confusion
            } else {
                P.inOut->logMain << "SLAM auto-trim: using --trimSource file for trim computation: " 
                                 << P.quant.slam.trimSource << "\n";
            }
        }

        if (P.quant.slam.yes && P.quant.slam.errorRateFromBlank && P.quant.slam.trimScope == "per-file") {
            P.inOut->logMain << "WARNING: --slamErrorRateFromBlank is ignored when --trimScope per-file is set. "
                             << "Use --trimScope first (and optionally --trimSource) to derive a shared error rate.\n";
            P.quant.slam.errorRateFromBlank = false;
        }
        
        // Load transcript sequences for TranscriptVB features that need sequence context.
        if (P.quant.transcriptVB.yes &&
            (P.quant.transcriptVB.errorModelMode != "off" || P.quant.transcriptVB.gcBias)) {
            // Determine FASTA path: P.pGe.transcriptomeFasta else transcriptome.fa
            std::string fasta_path;
            if (!P.pGe.transcriptomeFasta.empty() && P.pGe.transcriptomeFasta != "-") {
                fasta_path = P.pGe.transcriptomeFasta;
            } else {
                // Try transcriptome.fa in genome directory
                fasta_path = P.pGe.gDir + "/transcriptome.fa";
            }
            
            libem_transcriptome.reset(new libem::Transcriptome());
            if (!libem_transcriptome->loadFromFasta(fasta_path)) {
                P.inOut->logMain << "WARNING: Failed to load transcript sequences from " << fasta_path 
                                 << ". TranscriptVB sequence-context models will be disabled.\n";
                libem_transcriptome.reset();
            } else {
                // Reorder by STAR transcript names to match BAM header order
                std::vector<std::string> star_names(transcriptomeMain->nTr);
                for (uint i = 0; i < transcriptomeMain->nTr; ++i) {
                    star_names[i] = transcriptomeMain->trID[i];
                }
                if (!libem_transcriptome->reorderByNames(star_names)) {
                    P.inOut->logMain << "WARNING: Failed to reorder transcript sequences to match STAR order. "
                                     << "TranscriptVB sequence-context models will be disabled.\n";
                    libem_transcriptome.reset();
                } else {
                    P.inOut->logMain << "Loaded " << libem_transcriptome->size()
                                     << " transcript sequences for TranscriptVB sequence-context models\n";
                }
            }
        }
    }

    // =========================================================================
    // SLAM Batch Mode: Process multiple FASTQs with shared genome
    // =========================================================================
    // Save original file list and output prefix for batch processing
    std::vector<std::string> batchFastqsR1;
    std::vector<std::string> batchFastqsR2;
    bool batchPaired = (P.readNends > 1);
    bool batchSplitMateLists = false;
    bool batchModeActive = P.batchMode;
    bool batchErrorRateFromBlank = (batchModeActive && P.quant.slam.yes && P.quant.slam.errorRateFromBlank);
    std::vector<std::string> batchOutSAMattrRG;
    std::vector<std::string> batchOutSAMattrRGlineSplit;

    // Host lifecycle: the genome and run-time inputs are loaded and read
    // mapping is about to start.
    if (hooks != nullptr && hooks->preflight != nullptr) {
        std::string hostError;
        if (!hooks->preflight(hooks->ctx, star::host::detail::makeRunView(P), &hostError)) {
            exitWithError("EXITING because of fatal ERROR: "
                              + star::host::detail::hostErrorText(hostError, "host preflight failed"),
                          std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
        }
    }
    if (hooks != nullptr && hooks->start != nullptr) {
        std::string hostError;
        if (!hooks->start(hooks->ctx, star::host::detail::makeRunView(P), &hostError)) {
            exitWithError("EXITING because of fatal ERROR: "
                              + star::host::detail::hostErrorText(hostError, "host start failed"),
                          std::cerr, P.inOut->logMain, EXIT_CODE_RUNTIME, P);
        }
    }

    if (batchModeActive) {
        P.batchPaired = batchPaired;
        P.batchResumeHasList = false;
        batchSplitMateLists = batchPaired && P.readFilesNames.size() > 1;
        batchOutSAMattrRG = P.outSAMattrRG;
        batchOutSAMattrRGlineSplit = P.outSAMattrRGlineSplit;
        if (P.readFilesNames.size() > 0) {
            batchFastqsR1 = P.readFilesNames[0];
        }
        if (batchSplitMateLists) {
            batchFastqsR2 = P.readFilesNames[1];
        }
        
        // Save original output prefix for creating per-sample directories
        P.quant.slam.batchOriginalPrefix = P.outFileNamePrefix;
        
        P.inOut->logMain << "\n========================================\n";
        P.inOut->logMain << "BATCH MODE V1 - PER-SAMPLE PROCESSING";
        if (P.quant.slam.yes) {
            P.inOut->logMain << " (SLAM enabled)";
        }
        P.inOut->logMain << "\n";
        P.inOut->logMain << "  Total files: " << P.quant.slam.batchTotalCount << "\n";
        if (P.quant.slam.yes) {
            P.inOut->logMain << "  Error rate from blank: " << (batchErrorRateFromBlank ? "yes (first file)" : "no") << "\n";
        } else {
            P.inOut->logMain << "  Error rate from blank: n/a (SLAM disabled)\n";
        }
        for (size_t i = 0; i < batchFastqsR1.size(); ++i) {
            P.inOut->logMain << "  [" << i << "] " << extractSampleNameFromFastq(batchFastqsR1[i]) 
                             << (P.readFilesTypeN == 20 ? " (CBQ=" : " (R1=") << batchFastqsR1[i];
            if (batchSplitMateLists && i < batchFastqsR2.size()) {
                P.inOut->logMain << ", R2=" << batchFastqsR2[i];
            }
            P.inOut->logMain << ")\n";
        }
        P.inOut->logMain << "========================================\n\n";
    }
    
    // Pre-initialize inline CB correction whitelist (needed before mapping)
    if (P.pSolo.inlineCBCorrection && P.pSolo.cbWLyes && !P.pSolo.cbWLstr.empty()) {
        InlineCBCorrection::initializeWhitelist(P.pSolo);
        P.inOut->logMain << "[INLINE-CB-INIT] size=" << P.pSolo.cbWLstr.size()
                         << " exact_map=" << InlineCBCorrection::exactMapSize()
                         << " variant_map=" << InlineCBCorrection::variantMapSize()
                         << " variant_collisions=" << InlineCBCorrection::variantCollisionSize()
                         << " collision_max_fanout=" << InlineCBCorrection::variantCollisionMaxFanout()
                         << "\n";
    }

    // Initialize global gene→probe cache before mapping (needed by inline resolver)
    if (transcriptomeMain != nullptr && P.pSolo.type != 0) {
        if (!P.pSolo.probeListPath.empty() && P.pSolo.probeListPath != "-") {
            ProbeListIndex probeIdxInit;
            uint32_t deprecatedCount = 0;
            if (probeIdxInit.load(P.pSolo.probeListPath, P.pSolo.removeDeprecated, &deprecatedCount)) {
                SoloFeature::initGeneProbeIdx(*transcriptomeMain, &probeIdxInit);
                P.inOut->logMain << "[GENE-PROBE-INIT] Pre-mapping init done from " << P.pSolo.probeListPath << "\n";
                if (P.pSolo.removeDeprecated && deprecatedCount > 0) {
                    P.inOut->logMain << "[GENE-PROBE-INIT] Removed " << deprecatedCount << " deprecated entries from probe list\n";
                }
            } else {
                P.inOut->logMain << "[GENE-PROBE-INIT] WARNING: failed to load probe list at " << P.pSolo.probeListPath << "\n";
            }
        } else {
            P.inOut->logMain << "[GENE-PROBE-INIT] Skipped pre-mapping init (no probe list path)\n";
        }
    }

    if (P.runMode == "hashCacheGenerate") {
        if (transcriptomeMain == nullptr) {
            ostringstream errOut;
            errOut << "EXITING: --runMode hashCacheGenerate requires Solo transcriptome quantification.\n"
                   << "SOLUTION: use e.g. --soloFeatures Gene (and other required Flex/Solo parameters).\n";
            exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
        }
        // Synthetic reads are PE (R2=90bp, R1=CB+UMI); force readNmates=2 so ReadAlign accepts them.
        P.readNmates = 2;
        runFlexHashCacheGenerate(P, genomeMain, transcriptomeMain, libem_transcriptome.get());
        sysRemoveDir(P.outFileTmp);
        P.cleanupParInfoForExit();
        exit(0);
    }

    // Apply limitBAMsortRAM fallback before sample loop
    if (P.outBAMcoord && P.limitBAMsortRAM == 0) {
        P.limitBAMsortRAM = genomeMain.nGenome + genomeMain.SA.lengthByte + genomeMain.SAi.lengthByte;
    }

    // =========================================================================
    // BATCH LOOP START - iterate over each FASTQ in batch mode
    // =========================================================================
    int batchSampleCount = batchModeActive ? P.quant.slam.batchTotalCount : 1;
    
    int batchSampleIdx = 0;  // Loop variable declared outside for explicit control
    while (batchSampleIdx < batchSampleCount) {

        // --- Batch mode: configure for this sample ---
        std::string currentSampleName;
        if (batchModeActive) {
            P.batchCurrentIndex = batchSampleIdx;
            std::string samplePath = batchFastqsR1[batchSampleIdx];
            currentSampleName = extractSampleNameFromFastq(samplePath);
            
            // Set readFilesNames to single file for this sample (per mate)
            P.readFilesNames[0].clear();
            P.readFilesNames[0].push_back(samplePath);
            if (batchSplitMateLists) {
                P.readFilesNames[1].clear();
                P.readFilesNames[1].push_back(batchFastqsR2[batchSampleIdx]);
            } else if (batchPaired && P.readFilesTypeN == 20) {
                // Paired CBQ stores both mates in one external source, so batch
                // mode iterates one CBQ list rather than two split mate lists.
                P.readFilesNames.resize(1);
            }
            P.readFilesN = 1;

            if (batchOutSAMattrRG.size() == batchFastqsR1.size()) {
                P.outSAMattrRG.clear();
                P.outSAMattrRG.push_back(batchOutSAMattrRG[batchSampleIdx]);
            } else {
                P.outSAMattrRG = batchOutSAMattrRG;
            }
            if (batchOutSAMattrRGlineSplit.size() == batchFastqsR1.size()) {
                P.outSAMattrRGlineSplit.clear();
                P.outSAMattrRGlineSplit.push_back(batchOutSAMattrRGlineSplit[batchSampleIdx]);
            } else {
                P.outSAMattrRGlineSplit = batchOutSAMattrRGlineSplit;
            }
            
            // Close any open read files from previous sample
            P.closeReadsFiles();
            
            // Reset per-sample state
            P.resetForBatchSample(batchSampleIdx, currentSampleName);
            P.reconfigureOutputPathsForSample(currentSampleName);
            P.openReadsFiles();
            
            // Build resume list (blank + current/remaining)
            if (!batchFastqsR1.empty()) {
                std::vector<std::string> resumeR1;
                resumeR1.push_back(batchFastqsR1[0]);
                int startIdx = (batchSampleIdx == 0 ? 1 : batchSampleIdx);
                for (int i = startIdx; i < (int)batchFastqsR1.size(); ++i) {
                    resumeR1.push_back(batchFastqsR1[i]);
                }
                P.batchResumeFastqListR1 = joinStrings(resumeR1, ",");
                P.batchResumeHasList = true;
            }
            if (batchSplitMateLists && !batchFastqsR2.empty()) {
                std::vector<std::string> resumeR2;
                resumeR2.push_back(batchFastqsR2[0]);
                int startIdx = (batchSampleIdx == 0 ? 1 : batchSampleIdx);
                for (int i = startIdx; i < (int)batchFastqsR2.size(); ++i) {
                    resumeR2.push_back(batchFastqsR2[i]);
                }
                P.batchResumeFastqListR2 = joinStrings(resumeR2, ",");
            } else {
                P.batchResumeFastqListR2.clear();
            }
            
            // For samples after blank, propagate the blank's error rate
            if (batchSampleIdx > 0 && batchErrorRateFromBlank && P.quant.slam.batchBlankProcessed) {
                P.quant.slam.errorRate = P.quant.slam.batchBlankErrorRate;
                P.quant.slam.snpErrUsed = P.quant.slam.batchBlankErrorRate;
                // Disable error rate computation for subsequent samples
                P.quant.slam.errorRateFromBlank = false;
                P.inOut->logMain << "  Using blank error rate: " << P.quant.slam.batchBlankErrorRate << "\n";
            } else if (batchSampleIdx == 0 && batchErrorRateFromBlank) {
                // First sample (blank) - enable error rate computation
                P.quant.slam.errorRateFromBlank = true;
            }
        }

    // initialize Stats
    g_statsAll.resetN();
    time(&g_statsAll.timeStartMap);
    *P.inOut->logStdOut << timeMonthDayTime(g_statsAll.timeStartMap) << " ..... started mapping\n"
                        << flush;
    g_statsAll.timeLastReport = g_statsAll.timeStartMap;

    // SAM headers
    samHeaders(P, *genomeMain.genomeOut.g, transcriptomeMain);
    g_bamHeaderChrNames = &genomeMain.genomeOut.g->chrNameAll;
    g_bamHeaderChrLengths = &genomeMain.genomeOut.g->chrLengthAll;

    // initialize chimeric parameters here - note that chimeric parameters require samHeader
    P.pCh.initialize(&P);

    // Initialize samtools sorter if needed (per-sample for proper cleanup)
    if (P.outBAMsortMethod == "samtools" && P.outBAMcoord) {
        g_samtoolsSorter = new SamtoolsSorter(P.limitBAMsortRAM, 
                                               P.outBAMsortingThreadNactual,
                                               P.outBAMsortTmpDir,
                                               P);
    }
    
    // Initialize unsorted tag buffer for unsorted BAM CB/UB tag injection
    // Uses SamtoolsSorter in noSort mode - buffers records to disk, then streams with tag injection
    if (P.outBAMunsorted && P.pSolo.samAttrYes && !P.pSolo.skipProcessing) {
        uint64_t unsortedTagBufferRAM = P.limitBAMsortRAM;
        if (unsortedTagBufferRAM == 0) {
            unsortedTagBufferRAM = 4000000000ULL;
            P.inOut->logMain
                << "WARNING: --limitBAMsortRAM=0 with unsorted BAM CB/UB tag injection; "
                << "using 4000000000 bytes for the disk-spill buffer.\n";
        }

        string unsortedTagTmpDir = P.outBAMsortTmpDir;
        if (unsortedTagTmpDir.empty()) {
            unsortedTagTmpDir = P.outFileTmp + "/BAMunsorted";
            mkdir(unsortedTagTmpDir.c_str(), P.runDirPerm);
        }

        g_unsortedTagBuffer = new SamtoolsSorter(unsortedTagBufferRAM,
                                                  P.outBAMsortingThreadNactual,
                                                  unsortedTagTmpDir,
                                                  P,
                                                  true);  // noSort = true
        P.inOut->logMain << "NOTE: Using buffered mode for unsorted BAM CB/UB tag injection"
                          << " (spill RAM cap=" << unsortedTagBufferRAM
                          << ", tmpDir=" << unsortedTagTmpDir << ").\n";
    }

    // this does not seem to work at the moment
    // P.inOut->logMain << "mlock value="<<mlockall(MCL_CURRENT|MCL_FUTURE) <<"\n"<<flush;

    SlamSnpMask sampleSnps;
    if (P.quant.slam.yes && P.quant.slam.snpDetect && transcriptomeMain && transcriptomeMain->nGe) {
        sampleSnps = discoverSampleSnps(P, genomeMain, transcriptomeMain, libem_transcriptome.get());
        if (sampleSnps.size() != 0) P.quant.slam.detectedMask = &sampleSnps;
    }

    // === SLAM STATS COLLECTION: trimScope=first (single detection pass, then full mapping) ===
    // Always run detection pass when SLAM is enabled to collect variance stats and compute error rate
    // Trims are only computed/applied if --autoTrim variance is set
    volatile bool runSlamDetectionPass = true;  // keep main mapping flow independent of SLAM detection
    bool doSlamDetectionPass =
        (P.quant.slam.yes && P.quant.slam.trimScope == "first" && !P.quant.slam.autoTrimComputed[0]);
    
    if (runSlamDetectionPass) {
        if (doSlamDetectionPass) {
        
        // Determine trim source: use --trimSource if provided, otherwise first input file
        bool usingTrimSource = !P.quant.slam.trimSource.empty() && P.quant.slam.trimSource != "-";
        std::string trimSourcePath = usingTrimSource ? P.quant.slam.trimSource : 
            (P.readFilesNames[0].size() > 0 ? P.readFilesNames[0][0] : "");
        
        if (usingTrimSource) {
            P.inOut->logMain << timeMonthDayTime() << " ..... starting SLAM stats collection (single-threaded, --trimSource)\n" << flush;
            P.inOut->logMain << "    trim_source_file=" << trimSourcePath << "\n";
            *P.inOut->logStdOut << timeMonthDayTime() << " ..... starting SLAM stats collection (from --trimSource)\n" << flush;
        } else {
            P.inOut->logMain << timeMonthDayTime() << " ..... starting SLAM stats collection (single-threaded, trimScope=first)\n" << flush;
            P.inOut->logMain << "    trim_source_file=" << trimSourcePath << " (first input file)\n";
            *P.inOut->logStdOut << timeMonthDayTime() << " ..... starting SLAM stats collection\n" << flush;
        }
        
        // Save original settings
        uint64_t originalReadMapNumber = P.readMapNumber;
        int originalRunThreadN = P.runThreadN;
        std::unique_ptr<SlamMainInput> mainInput;
        if (usingTrimSource) {
            mainInput.reset(new SlamMainInput(P));
            const bool hasMate2 = P.quant.slam.trimSourceMate2 != "-";
            if ((P.readNmates == 2) != hasMate2)
                exitWithError("SLAM trim control must match the library layout. For PE supply --trimSource R1 --trimSourceMate2 R2.\n",
                              cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
            P.iReadAll = 0;
            g_threadChunks.chunkInN = g_threadChunks.chunkOutN = 0;
            g_bamRecordIndex.store(0);
            mainInput->openControl(P, {{P.quant.slam.trimSource, hasMate2 ? P.quant.slam.trimSourceMate2 : ""}});
        }

        // Set detection mode: single thread, limited reads
        P.quant.slam.autoTrimDetectionPass = true;
        P.runThreadN = 1;  // Single-threaded for detection
        P.readMapNumber = static_cast<uint64_t>(P.quant.slam.autoTrimDetectionReads);
        if (P.readMapNumber > originalReadMapNumber && originalReadMapNumber > 0) {
            P.readMapNumber = originalReadMapNumber;  // Don't exceed original limit
        }
        
        // Create detection-only RAchunk (single thread)
        ReadAlignChunk *RAdetect = new ReadAlignChunk(P, genomeMain, transcriptomeMain, 0, 
                                                       libem_transcriptome.get());
        
        // Run detection pass - only collecting variance stats (no outputs)
        RAdetect->processChunks();
        
        // Check how many reads were actually processed
        uint64_t detectionReadsProcessed = P.iReadAll;
        
        // Compute global error rate and trims from variance stats
        if (RAdetect->slamQuant != nullptr && RAdetect->slamQuant->varianceAnalysisEnabled()) {
            // Estimate read length from processed reads
            uint32_t mateLen0 = 100;
            uint32_t mateLen1 = 0;
            if (RAdetect->RA != nullptr && RAdetect->RA->hasProcessedRead && RAdetect->RA->maxMateLength[0] > 0) {
                mateLen0 = static_cast<uint32_t>(RAdetect->RA->maxMateLength[0]);
                mateLen1 = P.readNmates > 1 ? static_cast<uint32_t>(RAdetect->RA->maxMateLength[1]) : 0;
            }
            const uint32_t readLengthConcat = mateLen0 + mateLen1;

            const SlamVarianceAnalyzer* analyzer = RAdetect->slamQuant->varianceAnalyzer();

            // Compute global T→C error rate (always, even if trimming disabled)
            uint64_t t_total = 0, tc_total = 0;
            double p_est = 0.0;
            int trim5p_for_err[2] = {P.quant.slam.compatTrim5p[0], P.quant.slam.compatTrim5p[1]};
            int trim3p_for_err[2] = {P.quant.slam.compatTrim3p[0], P.quant.slam.compatTrim3p[1]};

            if (analyzer != nullptr) {
                // Compute trims only if auto-trim mode is explicitly enabled
                SlamVarianceTrimResult trimResult;
                bool trimComputed = false;

                if (P.quant.slam.autoTrimMode == "variance") {
                    trimResult = RAdetect->slamQuant->computeVarianceTrim(readLengthConcat, mateLen0, mateLen1);

                    if (!trimResult.success ||
                        trimResult.readsAnalyzed < static_cast<uint64_t>(P.quant.slam.autoTrimMinReads)) {
                        ostringstream errOut;
                        errOut << "EXITING because of FATAL ERROR: --autoTrim variance requested but insufficient stdev data to compute trims.\n"
                               << "DETAILS: reads_analyzed=" << trimResult.readsAnalyzed
                               << " detection_reads_processed=" << detectionReadsProcessed
                               << " min_reads=" << P.quant.slam.autoTrimMinReads << "\n"
                               << "SOLUTION: increase --autoTrimDetectionReads/--autoTrimMinReads, "
                               << "or ensure the detection pass collects T->C stdev data.\n";
                        exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_RUNTIME, P);
                    }

                    P.quant.slam.autoTrim5p[0] = trimResult.mates[0].trim5p;
                    P.quant.slam.autoTrim3p[0] = trimResult.mates[0].trim3p;
                    if (mateLen1 > 0 && P.quant.slam.autoTrimPerMate) {
                        P.quant.slam.autoTrim5p[1] = trimResult.mates[1].trim5p;
                        P.quant.slam.autoTrim3p[1] = trimResult.mates[1].trim3p;
                    } else {
                        P.quant.slam.autoTrim5p[1] = P.quant.slam.autoTrim5p[0];
                        P.quant.slam.autoTrim3p[1] = P.quant.slam.autoTrim3p[0];
                    }

                    P.quant.slam.compatTrim5p[0] = P.quant.slam.autoTrim5p[0];
                    P.quant.slam.compatTrim5p[1] = P.quant.slam.autoTrim5p[1];
                    P.quant.slam.compatTrim3p[0] = P.quant.slam.autoTrim3p[0];
                    P.quant.slam.compatTrim3p[1] = P.quant.slam.autoTrim3p[1];

                    P.quant.slam.autoTrimComputed[0] = true;
                    P.quant.slam.autoTrimComputed[1] = (mateLen1 > 0 && P.quant.slam.autoTrimPerMate);

                    trim5p_for_err[0] = P.quant.slam.compatTrim5p[0];
                    trim5p_for_err[1] = P.quant.slam.compatTrim5p[1];
                    trim3p_for_err[0] = P.quant.slam.compatTrim3p[0];
                    trim3p_for_err[1] = P.quant.slam.compatTrim3p[1];
                    trimComputed = true;
                    P.quant.slam.autoTrimFileIndex = 0;

                    P.inOut->logMain << "SLAM auto-trim (segmented regression) computed:\n"
                                     << "    trim5p_m1=" << trimResult.mates[0].trim5p
                                     << " trim3p_m1=" << trimResult.mates[0].trim3p
                                     << " trim5p_m2=" << trimResult.mates[1].trim5p
                                     << " trim3p_m2=" << trimResult.mates[1].trim3p << " mode=" << trimResult.mode
                                     << "\n"
                                     << "    breakpoints: b1=" << trimResult.kneeBin5p
                                     << " b2=" << trimResult.kneeBin3p
                                     << " total_sse=" << trimResult.totalSSE << "\n"
                                     << "    reads_analyzed=" << trimResult.readsAnalyzed
                                     << " detection_reads_processed=" << detectionReadsProcessed
                                     << " min_reads=" << P.quant.slam.autoTrimMinReads << "\n"
                                     << "    smooth_window=" << P.quant.slam.autoTrimSmoothWindow
                                     << " min_seg_len=" << P.quant.slam.autoTrimSegMinLen
                                     << " max_trim=" << P.quant.slam.autoTrimMaxTrim
                                     << " scope=" << P.quant.slam.trimScope << "\n"
                                     << "    trim_source=" << trimSourcePath
                                     << (usingTrimSource ? " (--trimSource)" : " (first input)") << "\n";
                }

                if (analyzer->separateMateHistograms() && mateLen1 > 0) {
                    std::tie(t_total, tc_total, p_est) = analyzer->computeGlobalTcErrorRatePerMate(
                        trim5p_for_err, trim3p_for_err, mateLen0, mateLen1);
                } else {
                    std::tie(t_total, tc_total, p_est) = analyzer->computeGlobalTcErrorRate(
                        trim5p_for_err[0], trim3p_for_err[0], readLengthConcat);
                }
                P.quant.slam.snpErrEst = p_est;
                
                // Apply fallback threshold
                if (p_est >= P.quant.slam.snpErrMinThreshold) {
                    P.quant.slam.snpErrUsed = p_est;
                    P.quant.slam.snpErrFallbackReason = "";
                } else {
                    P.quant.slam.snpErrUsed = P.quant.slam.snpErrMinThreshold;
                    P.quant.slam.snpErrFallbackReason = "p_est < threshold";
                }
                
                P.inOut->logMain << "SLAM global T→C error rate (from detection pass";
                if (trimComputed) {
                    P.inOut->logMain << ", trimmed window";
                }
                P.inOut->logMain << "):\n"
                                 << "    t_total=" << t_total << " tc_total=" << tc_total
                                 << " p_est=" << std::fixed << std::setprecision(6) << p_est
                                 << " p_used=" << std::fixed << std::setprecision(6) << P.quant.slam.snpErrUsed;
                if (!P.quant.slam.snpErrFallbackReason.empty()) {
                    P.inOut->logMain << " (fallback: " << P.quant.slam.snpErrFallbackReason << ")";
                }
                P.inOut->logMain << "\n";

                if (P.quant.slam.errorRateFromBlank) {
                    double errUsed = (p_est >= P.quant.slam.snpErrMinThreshold)
                                         ? p_est
                                         : P.quant.slam.snpErrMinThreshold;
                    P.quant.slam.errorRate = errUsed;
                    P.inOut->logMain << "SLAM errorRate set from blank detection pass:\n"
                                     << "    slamErrorRate=" << std::fixed << std::setprecision(6) << errUsed
                                     << " (source=" << trimSourcePath
                                     << (usingTrimSource ? ", --trimSource" : ", first input") << ")\n";
                    
                    // For batch mode: capture blank error rate for subsequent samples
                    if (P.batchMode && !P.quant.slam.batchBlankProcessed) {
                        P.quant.slam.batchBlankErrorRate = errUsed;
                        P.quant.slam.batchBlankProcessed = true;
                        P.inOut->logMain << "SLAM Batch Mode: blank error rate captured = " 
                                         << std::fixed << std::setprecision(6) << errUsed << "\n";
                    }
                }
                
                // Cache variance curve for comprehensive QC (detection pass)
                if (analyzer != nullptr) {
                    P.quant.slam.varianceStddevTcRateMate2.clear();
                    const auto& vstats =
                        analyzer->separateMateHistograms() ? analyzer->getStats(0) : analyzer->getStats();
                    uint32_t maxPos = 0;
                    for (const auto& kv : vstats) {
                        if (kv.first > maxPos) {
                            maxPos = kv.first;
                        }
                    }
                    P.quant.slam.varianceStddevTcRate.assign(maxPos + 1, std::numeric_limits<double>::quiet_NaN());
                    for (const auto& kv : vstats) {
                        P.quant.slam.varianceStddevTcRate[kv.first] = kv.second.stddevTcRate();
                    }
                    if (analyzer->separateMateHistograms()) {
                        const auto& v2 = analyzer->getStats(1);
                        uint32_t maxP2 = 0;
                        for (const auto& kv : v2) {
                            if (kv.first > maxP2) {
                                maxP2 = kv.first;
                            }
                        }
                        P.quant.slam.varianceStddevTcRateMate2.assign(maxP2 + 1,
                                                                      std::numeric_limits<double>::quiet_NaN());
                        for (const auto& kv : v2) {
                            P.quant.slam.varianceStddevTcRateMate2[kv.first] = kv.second.stddevTcRate();
                        }
                    }
                } else {
                    P.quant.slam.varianceStddevTcRate.clear();
                    P.quant.slam.varianceStddevTcRateMate2.clear();
                }

                // Write QC outputs (always write if analyzer exists, even when trim detection fails)
                if (analyzer != nullptr) {
                    std::string qcJsonPath = P.quant.slam.slamQcJson;
                    if (qcJsonPath.empty() || qcJsonPath == "-") {
                        qcJsonPath = P.outFileNamePrefix + "slam_qc.json";
                    }
                    // For stats-only mode or failed trim detection, pass null trimResult
                    const SlamVarianceTrimResult* trimResultPtr = trimComputed ? &trimResult : nullptr;
                    int trim5p_m1 = trimComputed ? trimResult.mates[0].trim5p : trim5p_for_err[0];
                    int trim3p_m1 = trimComputed ? trimResult.mates[0].trim3p : trim3p_for_err[0];
                    int trim5p_m2 = trimComputed ? trimResult.mates[1].trim5p : trim5p_for_err[1];
                    int trim3p_m2 = trimComputed ? trimResult.mates[1].trim3p : trim3p_for_err[1];
                    uint64_t readsAnalyzed_val = trimComputed ? trimResult.readsAnalyzed : analyzer->readsAnalyzed();
                    bool writeResult = writeSlamQcJson(*analyzer, qcJsonPath,
                                        P.quant.slam.autoTrimFileIndex, P.quant.slam.trimScope,
                                        trim5p_m1, trim3p_m1, trim5p_m2, trim3p_m2, readsAnalyzed_val, trimResultPtr,
                                        trimSourcePath,
                                        P.quant.slam.snpErrEst, P.quant.slam.snpErrUsed, P.quant.slam.snpErrFallbackReason);
                    if (writeResult) {
                        P.inOut->logMain << "SLAM QC JSON written to: " << qcJsonPath << "\n";
                        
                        std::string qcHtmlPath = P.quant.slam.slamQcHtml;
                        if (qcHtmlPath.empty() || qcHtmlPath == "-") {
                            qcHtmlPath = P.outFileNamePrefix + "slam_qc.html";
                        }
                        if (writeSlamQcHtml(qcJsonPath, qcHtmlPath, P.quant.slam.autoTrimFileIndex)) {
                            P.inOut->logMain << "SLAM QC HTML written to: " << qcHtmlPath << "\n";
                        }
                    }
                }
            }
        }

        // Clean up detection RAchunk
        delete RAdetect;
        
        // End detection mode
        P.quant.slam.autoTrimDetectionPass = false;
        
        // Restore settings
        P.runThreadN = originalRunThreadN;
        P.readMapNumber = originalReadMapNumber;
        
        // REWIND: Close and reopen input files to start from beginning
        P.closeReadsFiles();
        
        // If we used --trimSource, restore original input files
        if (usingTrimSource) {
            mainInput->restore(P);
            P.inOut->logMain << "SLAM auto-trim: restoring original input files for main mapping pass\n";
        } else {
            P.inOut->logMain << "SLAM auto-trim: rewinding input files for main mapping pass\n";
        }
        
        P.iReadAll = 0;  // Reset read counter
        g_threadChunks.chunkInN = 0;  // Reset chunk counter
        g_threadChunks.chunkOutN = 0;  // Reset output chunk counter
        P.readFilesIndex = 0;  // Reset file index
        g_bamRecordIndex.store(0);  // Reset BAM record index
        P.openReadsFiles();
        
        // Reset global stats after detection so final stats are clean
        g_statsAll.resetN();
        time(&g_statsAll.timeStartMap);
        g_statsAll.timeLastReport = g_statsAll.timeStartMap;
        
        const bool usingBlankForQuant = (P.batchMode && P.quant.slam.batchBlankProcessed && !P.quant.slam.errorRateFromBlank);
        if (P.quant.slam.autoTrimComputed[0]) {
            P.inOut->logMain << timeMonthDayTime() << " ..... finished SLAM stats collection (trims computed)\n" << flush;
            *P.inOut->logStdOut << timeMonthDayTime() << " ..... finished SLAM stats collection (QC), "
                               << "trim5p_m1=" << P.quant.slam.autoTrim5p[0] << " trim3p_m1=" << P.quant.slam.autoTrim3p[0]
                               << " trim5p_m2=" << P.quant.slam.autoTrim5p[1] << " trim3p_m2=" << P.quant.slam.autoTrim3p[1]
                               << " snp_err_used(QC-only)=" << std::fixed << std::setprecision(6) << P.quant.slam.snpErrUsed;
            if (usingBlankForQuant) {
                *P.inOut->logStdOut << " ; slamErrorRate(used)=" << std::fixed << std::setprecision(6)
                                   << P.quant.slam.batchBlankErrorRate;
            }
            *P.inOut->logStdOut << "\n" << flush;
        } else {
            P.inOut->logMain << timeMonthDayTime() << " ..... finished SLAM stats collection\n" << flush;
            *P.inOut->logStdOut << timeMonthDayTime() << " ..... finished SLAM stats collection (QC), "
                               << "snp_err_used(QC-only)=" << std::fixed << std::setprecision(6) << P.quant.slam.snpErrUsed;
            if (usingBlankForQuant) {
                *P.inOut->logStdOut << " ; slamErrorRate(used)=" << std::fixed << std::setprecision(6)
                                   << P.quant.slam.batchBlankErrorRate;
            }
            *P.inOut->logStdOut << "\n" << flush;
        }
        }
    }
    
    // Flag to track if per-file processing already ran mapping
    bool perFileMappingDone = false;
    
    // Declare RAchunk pointer; allocate per-sample to avoid cross-sample state bleed
    ReadAlignChunk **RAchunk = nullptr;
    
    // === SLAM STATS COLLECTION: trimScope=per-file (detection + mapping per file) ===
    // Always run detection pass when SLAM is enabled to collect variance stats and compute error rate
    // Trims are only computed/applied if --autoTrim variance is set
    if (P.quant.slam.yes && P.quant.slam.trimScope == "per-file") {
        P.inOut->logMain << timeMonthDayTime() << " ..... starting SLAM stats collection with trimScope=per-file\n" << flush;
        *P.inOut->logStdOut << timeMonthDayTime() << " ..... starting SLAM stats collection (per-file mode)\n" << flush;
        
        // Get total file count
        P.quant.slam.totalFileCount = static_cast<int>(P.readFilesNames[0].size());
        P.quant.slam.perFileProcessing = true;
        
        // Save original settings
        uint64_t originalReadMapNumber = P.readMapNumber;
        int originalRunThreadN = P.runThreadN;
        
        // Create RAchunks for mapping (per-sample)
        if (RAchunk == nullptr) {
            RAchunk = new ReadAlignChunk*[P.runThreadN];
            for (int ii = 0; ii < P.runThreadN; ii++) {
                RAchunk[ii] = nullptr;
            }
        }
        for (int ii = 0; ii < P.runThreadN; ii++) {
            RAchunk[ii] = new ReadAlignChunk(P, genomeMain, transcriptomeMain, ii, 
                                             libem_transcriptome.get());
        }
        
        // Stats accumulator for tracking across files (detection reads excluded)
        Stats accumulatedStats;
        
        // Preserve the overall mapping start time for accurate speed/time reporting
        time_t overallTimeStartMap;
        time(&overallTimeStartMap);
        
        // Track cumulative read index offset for global read IDs across files
        uint64 cumulativeReadOffset = 0;
        
        P.quant.slam.bySJoutLaneTrims.clear();

        // Process each file: detection + mapping
        for (int fileIdx = 0; fileIdx < P.quant.slam.totalFileCount; fileIdx++) {
            P.quant.slam.currentFileIndex = fileIdx;
            
            P.inOut->logMain << "\n=== SLAM per-file processing: file " << fileIdx 
                             << " of " << P.quant.slam.totalFileCount << " ===\n";
            
            // --- PHASE 1: Detection for this file ---
            P.inOut->logMain << timeMonthDayTime() << " ..... detection phase for file " << fileIdx << "\n";
            
            // Rewind and skip to the target file for detection
            P.closeReadsFiles();
            P.iReadAll = 0;
            g_threadChunks.chunkInN = 0;
            g_threadChunks.chunkOutN = 0;
            P.readFilesIndex = 0;
            P.openReadsFiles();
            
            P.quant.slam.skipToFileIndex = fileIdx;  // Skip to target file
            P.quant.slam.autoTrimDetectionPass = true;
            P.quant.slam.autoTrimComputed[0] = false;   // Reset for this file
            P.quant.slam.autoTrimComputed[1] = false;
            P.runThreadN = 1;  // Single-threaded for detection
            P.readMapNumber = static_cast<uint64_t>(P.quant.slam.autoTrimDetectionReads);
            
            // The mapping chunks already hold earlier files' output under the same thread-0
            // temporary names, so this detection chunk must use its own folder.
            const string mappingTmpDir = P.outFileTmp;
            const string mappingBamSortTmpDir = P.outBAMsortTmpDir;
            P.outFileTmp = mappingTmpDir + "slamPerFileDetection/";
            mkdir(P.outFileTmp.c_str(), P.runDirPerm);
            if (P.outBAMcoord) {
                P.outBAMsortTmpDir = P.outFileTmp + "BAMsort/";
                mkdir(P.outBAMsortTmpDir.c_str(), P.runDirPerm);
            }

            // Create detection-only RAchunk
            ReadAlignChunk *RAdetect = new ReadAlignChunk(P, genomeMain, transcriptomeMain, 0,
                                                           libem_transcriptome.get());

            // Run detection pass for this file only
            RAdetect->processChunks();
            
            uint64_t detectionReadsProcessed = P.iReadAll;
            
            // Compute trims and global error rate from variance stats
            if (RAdetect->slamQuant != nullptr && RAdetect->slamQuant->varianceAnalysisEnabled()) {
                uint32_t mateLen0 = 100;
                uint32_t mateLen1 = 0;
                if (RAdetect->RA != nullptr && RAdetect->RA->hasProcessedRead && RAdetect->RA->maxMateLength[0] > 0) {
                    mateLen0 = static_cast<uint32_t>(RAdetect->RA->maxMateLength[0]);
                    mateLen1 = P.readNmates > 1 ? static_cast<uint32_t>(RAdetect->RA->maxMateLength[1]) : 0;
                }
                const uint32_t readLengthConcat = mateLen0 + mateLen1;

                const SlamVarianceAnalyzer* analyzer = RAdetect->slamQuant->varianceAnalyzer();

                uint64_t t_total = 0, tc_total = 0;
                double p_est = 0.0;
                int trim5p_for_err[2] = {P.quant.slam.compatTrim5p[0], P.quant.slam.compatTrim5p[1]};
                int trim3p_for_err[2] = {P.quant.slam.compatTrim3p[0], P.quant.slam.compatTrim3p[1]};

                SlamVarianceTrimResult trimResult;
                bool trimComputed = false;

                if (analyzer != nullptr) {
                    if (P.quant.slam.autoTrimMode == "variance") {
                        trimResult = RAdetect->slamQuant->computeVarianceTrim(readLengthConcat, mateLen0, mateLen1);

                        if (!trimResult.success ||
                            trimResult.readsAnalyzed < static_cast<uint64_t>(P.quant.slam.autoTrimMinReads)) {
                            ostringstream errOut;
                            errOut << "EXITING because of FATAL ERROR: --autoTrim variance requested but insufficient stdev data to compute trims.\n"
                                   << "DETAILS: file_index=" << fileIdx
                                   << " reads_analyzed=" << trimResult.readsAnalyzed
                                   << " min_reads=" << P.quant.slam.autoTrimMinReads << "\n"
                                   << "SOLUTION: increase --autoTrimDetectionReads/--autoTrimMinReads, "
                                   << "or ensure the detection pass collects T->C stdev data.\n";
                            exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_RUNTIME, P);
                        }

                        P.quant.slam.autoTrim5p[0] = trimResult.mates[0].trim5p;
                        P.quant.slam.autoTrim3p[0] = trimResult.mates[0].trim3p;
                        if (mateLen1 > 0 && P.quant.slam.autoTrimPerMate) {
                            P.quant.slam.autoTrim5p[1] = trimResult.mates[1].trim5p;
                            P.quant.slam.autoTrim3p[1] = trimResult.mates[1].trim3p;
                        } else {
                            P.quant.slam.autoTrim5p[1] = P.quant.slam.autoTrim5p[0];
                            P.quant.slam.autoTrim3p[1] = P.quant.slam.autoTrim3p[0];
                        }

                        P.quant.slam.compatTrim5p[0] = P.quant.slam.autoTrim5p[0];
                        P.quant.slam.compatTrim5p[1] = P.quant.slam.autoTrim5p[1];
                        P.quant.slam.compatTrim3p[0] = P.quant.slam.autoTrim3p[0];
                        P.quant.slam.compatTrim3p[1] = P.quant.slam.autoTrim3p[1];

                        P.quant.slam.autoTrimComputed[0] = true;
                        P.quant.slam.autoTrimComputed[1] = (mateLen1 > 0 && P.quant.slam.autoTrimPerMate);

                        trim5p_for_err[0] = P.quant.slam.compatTrim5p[0];
                        trim5p_for_err[1] = P.quant.slam.compatTrim5p[1];
                        trim3p_for_err[0] = P.quant.slam.compatTrim3p[0];
                        trim3p_for_err[1] = P.quant.slam.compatTrim3p[1];
                        trimComputed = true;
                        P.quant.slam.autoTrimFileIndex = fileIdx;

                        P.inOut->logMain << "SLAM auto-trim (file " << fileIdx << ", segmented regression):\n"
                                         << "    trim5p_m1=" << trimResult.mates[0].trim5p
                                         << " trim3p_m1=" << trimResult.mates[0].trim3p
                                         << " trim5p_m2=" << trimResult.mates[1].trim5p
                                         << " trim3p_m2=" << trimResult.mates[1].trim3p
                                         << " mode=" << trimResult.mode << "\n"
                                         << "    breakpoints: b1=" << trimResult.kneeBin5p
                                         << " b2=" << trimResult.kneeBin3p
                                         << " total_sse=" << trimResult.totalSSE << "\n"
                                         << "    reads_analyzed=" << trimResult.readsAnalyzed
                                         << " detection_reads_processed=" << detectionReadsProcessed << "\n";
                    }

                    if (analyzer->separateMateHistograms() && mateLen1 > 0) {
                        std::tie(t_total, tc_total, p_est) = analyzer->computeGlobalTcErrorRatePerMate(
                            trim5p_for_err, trim3p_for_err, mateLen0, mateLen1);
                    } else {
                        std::tie(t_total, tc_total, p_est) = analyzer->computeGlobalTcErrorRate(
                            trim5p_for_err[0], trim3p_for_err[0], readLengthConcat);
                    }
                    P.quant.slam.snpErrEst = p_est;

                    // Apply fallback threshold
                    if (p_est >= P.quant.slam.snpErrMinThreshold) {
                        P.quant.slam.snpErrUsed = p_est;
                        P.quant.slam.snpErrFallbackReason = "";
                    } else {
                        P.quant.slam.snpErrUsed = P.quant.slam.snpErrMinThreshold;
                        P.quant.slam.snpErrFallbackReason = "p_est < threshold";
                    }

                    P.inOut->logMain << "SLAM global T→C error rate (file " << fileIdx;
                    if (trimComputed) {
                        P.inOut->logMain << ", trimmed window";
                    }
                    P.inOut->logMain << "):\n"
                                     << "    t_total=" << t_total << " tc_total=" << tc_total
                                     << " p_est=" << std::fixed << std::setprecision(6) << p_est
                                     << " p_used=" << std::fixed << std::setprecision(6) << P.quant.slam.snpErrUsed;
                    if (!P.quant.slam.snpErrFallbackReason.empty()) {
                        P.inOut->logMain << " (fallback: " << P.quant.slam.snpErrFallbackReason << ")";
                    }
                    P.inOut->logMain << "\n";

                    // Cache variance curve for comprehensive QC (per-file detection pass)
                    P.quant.slam.varianceStddevTcRateMate2.clear();
                    const auto& vstats =
                        analyzer->separateMateHistograms() ? analyzer->getStats(0) : analyzer->getStats();
                    uint32_t maxPos = 0;
                    for (const auto& kv : vstats) {
                        if (kv.first > maxPos) {
                            maxPos = kv.first;
                        }
                    }
                    P.quant.slam.varianceStddevTcRate.assign(maxPos + 1, std::numeric_limits<double>::quiet_NaN());
                    for (const auto& kv : vstats) {
                        P.quant.slam.varianceStddevTcRate[kv.first] = kv.second.stddevTcRate();
                    }
                    if (analyzer->separateMateHistograms()) {
                        const auto& v2 = analyzer->getStats(1);
                        uint32_t maxP2 = 0;
                        for (const auto& kv : v2) {
                            if (kv.first > maxP2) {
                                maxP2 = kv.first;
                            }
                        }
                        P.quant.slam.varianceStddevTcRateMate2.assign(maxP2 + 1,
                                                                      std::numeric_limits<double>::quiet_NaN());
                        for (const auto& kv : v2) {
                            P.quant.slam.varianceStddevTcRateMate2[kv.first] = kv.second.stddevTcRate();
                        }
                    }

                    // Write per-file QC outputs (always write if analyzer exists)
                    std::string qcJsonPath = P.quant.slam.slamQcJson;
                    if (qcJsonPath.empty() || qcJsonPath == "-") {
                        qcJsonPath = P.outFileNamePrefix + "slam_qc_file" + std::to_string(fileIdx) + ".json";
                    } else if (P.quant.slam.totalFileCount > 1) {
                        // Append file index to user-specified path
                        size_t dotPos = qcJsonPath.rfind('.');
                        if (dotPos != std::string::npos) {
                            qcJsonPath = qcJsonPath.substr(0, dotPos) + "_file" + std::to_string(fileIdx) + qcJsonPath.substr(dotPos);
                        }
                    }
                    // For per-file mode, each file is its own trim source
                    std::string perFileTrimSource = P.readFilesNames[0].size() > static_cast<size_t>(fileIdx)
                                                        ? P.readFilesNames[0][fileIdx]
                                                        : "";
                    const SlamVarianceTrimResult* trimResultPtr = trimComputed ? &trimResult : nullptr;
                    int trim5p_m1 = trimComputed ? trimResult.mates[0].trim5p : trim5p_for_err[0];
                    int trim3p_m1 = trimComputed ? trimResult.mates[0].trim3p : trim3p_for_err[0];
                    int trim5p_m2 = trimComputed ? trimResult.mates[1].trim5p : trim5p_for_err[1];
                    int trim3p_m2 = trimComputed ? trimResult.mates[1].trim3p : trim3p_for_err[1];
                    uint64_t readsAnalyzed_val = trimComputed ? trimResult.readsAnalyzed : analyzer->readsAnalyzed();
                    if (writeSlamQcJson(*analyzer, qcJsonPath, fileIdx, P.quant.slam.trimScope,
                                        trim5p_m1, trim3p_m1, trim5p_m2, trim3p_m2, readsAnalyzed_val, trimResultPtr,
                                        perFileTrimSource,
                                        P.quant.slam.snpErrEst, P.quant.slam.snpErrUsed,
                                        P.quant.slam.snpErrFallbackReason)) {
                        P.inOut->logMain << "SLAM QC JSON written to: " << qcJsonPath << "\n";
                    }
                }
            }
            delete RAdetect;
            P.outFileTmp = mappingTmpDir;
            P.outBAMsortTmpDir = mappingBamSortTmpDir;
            P.quant.slam.autoTrimDetectionPass = false;

            // Reset stats after each file's detection (detection reads should not show in final totals)
            // But preserve the overall timeStartMap for accurate speed/time reporting in Log.final.out
            g_statsAll.resetN();
            g_statsAll.timeStartMap = overallTimeStartMap;  // Use overall start time, not per-file
            time(&g_statsAll.timeLastReport);
            
            // Restore accumulated stats from previous files (saved at end of previous file's mapping)
            if (fileIdx > 0) {
                g_statsAll.addStats(accumulatedStats);
            }
            
            // --- PHASE 2: Rewind to start of this file and map ---
            P.inOut->logMain << timeMonthDayTime() << " ..... mapping phase for file " << fileIdx
                             << " with trim5p_m1=" << P.quant.slam.compatTrim5p[0]
                             << " trim3p_m1=" << P.quant.slam.compatTrim3p[0]
                             << " trim5p_m2=" << P.quant.slam.compatTrim5p[1]
                             << " trim3p_m2=" << P.quant.slam.compatTrim3p[1] << "\n";
            
            // Rewind to start of files and skip to target file
            P.closeReadsFiles();
            // Restore read indices from end of previous file (maintains global monotonic IDs)
            P.iReadAll = cumulativeReadOffset;
            // Note: g_bamRecordIndex is not reset - it continues monotonically
            g_threadChunks.chunkInN = 0;
            g_threadChunks.chunkOutN = 0;
            P.readFilesIndex = 0;
            P.openReadsFiles();
            
            P.quant.slam.skipToFileIndex = fileIdx;  // Skip to target file for mapping
            P.runThreadN = originalRunThreadN;
            P.readMapNumber = originalReadMapNumber;
            
            if (P.outFilterBySJoutStage == 1) {
                const auto& slam = P.quant.slam;
                P.quant.slam.bySJoutLaneTrims.push_back({
                    {slam.compatTrim5p[0], slam.compatTrim5p[1]},
                    {slam.compatTrim3p[0], slam.compatTrim3p[1]}
                });
            }
            // Reinitialize SlamCompat for all threads with new trims
            for (int ii = 0; ii < P.runThreadN; ii++) {
                if (RAchunk[ii] != nullptr) {
                    RAchunk[ii]->reinitSlamCompat(P.quant.slam.compatTrim5p[0], P.quant.slam.compatTrim3p[0],
                                                  P.quant.slam.compatTrim5p[1], P.quant.slam.compatTrim3p[1]);
                    // BySJout copies the accumulated streams only after stage two.
                    if (fileIdx > 0 && P.outFilterBySJoutStage != 1) {
                        RAchunk[ii]->resetCopiedOutputsForNextFile();
                    }
                }
            }

            // Run mapping for this file
            mapThreadsSpawn(P, RAchunk);
            
            P.inOut->logMain << timeMonthDayTime() << " ..... finished mapping file " << fileIdx << "\n";
            
            // Save accumulated stats at end of this file's mapping (for next file to restore)
            accumulatedStats = g_statsAll;
            
            // Save read indices for next file (to maintain global monotonic IDs)
            cumulativeReadOffset = P.iReadAll;
        }
        
        // DON'T delete RAchunk here - keep it for post-processing (SLAM quantification, etc.)
        // The RAchunk array will be deleted at the end along with the normal path
        
        P.quant.slam.perFileProcessing = false;
        P.runThreadN = originalRunThreadN;
        P.readMapNumber = originalReadMapNumber;
        
        P.inOut->logMain << timeMonthDayTime() << " ..... finished SLAM per-file processing\n" << flush;
        *P.inOut->logStdOut << timeMonthDayTime() << " ..... finished SLAM per-file processing\n" << flush;
        
        perFileMappingDone = true;
    }

    // === LIBRARY FORMAT DETECTION (single-threaded) ===
    if (!perFileMappingDone && P.quant.transcriptVB.yes && P.quant.transcriptVB.libType == "A") {
        P.inOut->logMain << "Starting library format auto-detection "
                         << "(first " << P.quant.transcriptVB.autoDetectWindow 
                         << " reads)...\n" << flush;
        
        // Create shared detector (will be accessed by TranscriptQuantEC during voting)
        P.quant.transcriptVB.libFormatDetector = new LibFormatDetector(
            P.quant.transcriptVB.autoDetectWindow);
        
        // Set detection mode BEFORE processing
        P.quant.transcriptVB.inDetectionMode = true;
        
        // Temporarily set read limit to detection window and suppress all
        // output side effects from the detector chunk. The detector pass only
        // votes on library format; the main pass below replays the reads from
        // the beginning with the detected format applied.
        uint64_t originalLimit = P.readMapNumber;
        int originalRunThreadN = P.runThreadN;
        bool originalOutSAMbool = P.outSAMbool;
        bool originalOutBAMunsorted = P.outBAMunsorted;
        bool originalOutBAMcoord = P.outBAMcoord;
        bool originalOutSJyes = P.outSJ.yes;
        bool originalTrSAMBamYes = P.quant.trSAM.bamYes;
        string originalOutReadsUnmapped = P.outReadsUnmapped;
        bool originalEmitYReadNames = P.emitYReadNamesyes;
        bool originalEmitYNoYFastq = P.emitYNoYFastqyes;

        P.runThreadN = 1;
        P.readMapNumber = P.quant.transcriptVB.autoDetectWindow;
        P.outSAMbool = false;
        P.outBAMunsorted = false;
        P.outBAMcoord = false;
        P.outSJ.yes = false;
        P.quant.trSAM.bamYes = false;
        P.outReadsUnmapped = "None";
        P.emitYReadNamesyes = false;
        P.emitYNoYFastqyes = false;

        ReadAlignChunk *RAdetect = new ReadAlignChunk(P, genomeMain, transcriptomeMain, 0,
                                                       libem_transcriptome.get());
        RAdetect->processChunks();
        delete RAdetect;
        
        uint64_t detectionReadsProcessed = P.iReadAll;

        // Restore original mapping/output settings before finalizing and
        // rewinding for the real mapping pass.
        P.readMapNumber = originalLimit;
        P.runThreadN = originalRunThreadN;
        P.outSAMbool = originalOutSAMbool;
        P.outBAMunsorted = originalOutBAMunsorted;
        P.outBAMcoord = originalOutBAMcoord;
        P.outSJ.yes = originalOutSJyes;
        P.quant.trSAM.bamYes = originalTrSAMBamYes;
        P.outReadsUnmapped = originalOutReadsUnmapped;
        P.emitYReadNamesyes = originalEmitYReadNames;
        P.emitYNoYFastqyes = originalEmitYNoYFastq;
        
        // Finalize detection - HARD FAILURE if ambiguous (exits before returning)
        LibraryFormat detected = P.quant.transcriptVB.libFormatDetector->finalizeOrFail(
            P.inOut->logMain);
        
        // Store detected format as uint8_t
        P.quant.transcriptVB.detectedLibFormatId = detected.typeId();
        P.quant.transcriptVB.detectionComplete = true;
        P.quant.transcriptVB.inDetectionMode = false;  // Detection done
        
        // formatName() is defined in LibFormatDetection.h (see Section 9)
        P.inOut->logMain << "Detected library format: " << formatName(detected)
                         << " (formatID=" << static_cast<int>(detected.typeId()) << ")"
                         << " from " << detectionReadsProcessed << " reads\n" << flush;
        
        // Clean up detector (no longer needed)
        delete P.quant.transcriptVB.libFormatDetector;
        P.quant.transcriptVB.libFormatDetector = nullptr;

        P.inOut->logMain << "TranscriptVB auto-detection: rewinding input files for main mapping pass\n"
                         << flush;
        P.closeReadsFiles();
        P.iReadAll = 0;
        g_threadChunks.chunkInN = 0;
        g_threadChunks.chunkOutN = 0;
        P.readFilesIndex = 0;
        g_bamRecordIndex.store(0);
        P.openReadsFiles();
        g_statsAll.resetN();
        time(&g_statsAll.timeStartMap);
        g_statsAll.timeLastReport = g_statsAll.timeStartMap;
        
        // Reset global counters after detection completes
        // This ensures pre-burn-in gating starts fresh for the main mapping pass (matches Salmon's behavior)
        extern std::atomic<uint64_t> global_processed_fragments;
        global_processed_fragments.store(0, std::memory_order_relaxed);
        Parameters::global_fld_obs_count.store(0, std::memory_order_relaxed);
    }

    // prepare chunks and spawn mapping threads (skip if per-file already handled mapping).
    // TranscriptVB chunks must be constructed after auto-detection so their
    // per-thread quantizers inherit the detected library format.
    if (!perFileMappingDone) {
        if (RAchunk == nullptr) {
            RAchunk = new ReadAlignChunk*[P.runThreadN];
            for (int ii = 0; ii < P.runThreadN; ii++) {
                RAchunk[ii] = nullptr;
            }
        }
        for (int ii = 0; ii < P.runThreadN; ii++) {
            RAchunk[ii] = new ReadAlignChunk(P, genomeMain, transcriptomeMain, ii,
                                             libem_transcriptome.get());  // Pass shared transcriptome
        }
    }

    const bool bridgeReplaySkipMapping = solo_bridge_hash_snapshot::replaySkipReadsEnabled(P);
    bool cbqYNoYWriterOpened = false;

    if (bridgeReplaySkipMapping) {
        P.inOut->logMain << timeMonthDayTime() << " ..... inline-hash snapshot replay: skipping entire mapping phase\n" << flush;
        *P.inOut->logStdOut << timeMonthDayTime() << " ..... inline-hash snapshot replay: skipping entire mapping phase\n" << flush;
        P.closeReadsFiles();
    } else if (P.runRestart.type != 1 && !perFileMappingDone) {
        if (P.emitYNoYCbqyes) {
            std::string cbqWriterError;
            if (!star::input::openGlobalCbqYNoYWriter(P, &cbqWriterError)) {
                ostringstream errOut;
                errOut << "EXITING because of fatal OUTPUT ERROR: could not create Y/noY CBQ output files\n";
                if (!cbqWriterError.empty()) {
                    errOut << cbqWriterError << "\n";
                }
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            cbqYNoYWriterOpened = true;
            P.inOut->logMain << "Y/noY CBQ output: Y=" << P.outYCbqFile
                             << " noY=" << P.outNoYCbqFile << "\n" << flush;
        }
        mapThreadsSpawn(P, RAchunk);
    }

    if (!bridgeReplaySkipMapping && P.outFilterBySJoutStage == 1)
    { // completed stage 1, go to stage 2
        P.inOut->logMain << "Completed stage 1 mapping of outFilterBySJout mapping\n"
                         << flush;
        outputSJ(RAchunk, P); // collapse novel junctions
        P.readFilesIndex = -1;

        P.outFilterBySJoutStage = 2;
        if (P.outBAMcoord)
        {
            for (int it = 0; it < P.runThreadN; it++)
            { // prepare the unmapped bin
                RAchunk[it]->chunkOutBAMcoord->coordUnmappedPrepareBySJout();
            };
        };

        mapThreadsSpawn(P, RAchunk);
    };

    if (cbqYNoYWriterOpened) {
        std::string cbqWriterError;
        if (!star::input::finishGlobalCbqYNoYWriter(&cbqWriterError)) {
            ostringstream errOut;
            errOut << "EXITING because of fatal OUTPUT ERROR: could not finalize Y/noY CBQ output files\n";
            if (!cbqWriterError.empty()) {
                errOut << cbqWriterError << "\n";
            }
            exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
        }
    }

    if (spatialR1FastqTapWriter) {
        const std::uint64_t tappedReads = spatialR1FastqTapWriter->recordsWritten();
        std::string tapError;
        if (!spatialR1FastqTapWriter->close(tapError)) {
            exitWithError("EXITING because the fused raw-R1 FASTQ tap could not be finalized: "
                              + tapError + "\n",
                          std::cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
        }
        P.spatialR1FastqTapWriter = nullptr;
        if (tappedReads != P.iReadAll) {
            exitWithError("EXITING because the fused raw-R1 FASTQ tap read count differs from STAR input\n",
                          std::cerr, P.inOut->logMain, EXIT_CODE_INCONSISTENT_DATA, P);
        }
        P.inOut->logMain << timeMonthDayTime()
                         << " ..... finalized fused raw-R1 FASTQ tap (reads="
                         << tappedReads << ")\n" << flush;
    }

    if (spatialFeatureWriter) {
        std::string sidecarError;
        if (!spatialFeatureWriter->finalize(P.iReadAll, sidecarError)) {
            exitWithError("EXITING because the spatial feature sidecar could not be finalized: "
                              + sidecarError + "\n",
                          std::cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
        }
        P.spatialFeatureSidecarWriter = nullptr;
        P.inOut->logMain << timeMonthDayTime()
                         << " ..... finalized spatial GeneFull sidecar (reads="
                         << P.iReadAll << ")\n" << flush;
    }

    finalizeFlexDecisionSidecar(g_statsAll.readN);

    finalizeSpatialPipeline();

    // close some BAM files
    if (P.inOut->outBAMfileUnsorted != NULL)
    {
        bgzf_flush(P.inOut->outBAMfileUnsorted);
        bgzf_close(P.inOut->outBAMfileUnsorted);
        P.inOut->outBAMfileUnsorted = nullptr;
        if (P.emitNoYBAMyes) {
            if (P.inOut->outBAMfileY != NULL) {
                bgzf_close(P.inOut->outBAMfileY);
                P.inOut->outBAMfileY = nullptr;
            }
            if (P.inOut->outBAMfileNoY != NULL) {
                bgzf_close(P.inOut->outBAMfileNoY);
                P.inOut->outBAMfileNoY = nullptr;
            }
        }
    };
    if (P.inOut->outQuantBAMfile != NULL)
    {
        bgzf_flush(P.inOut->outQuantBAMfile);
        bgzf_close(P.inOut->outQuantBAMfile);
        P.inOut->outQuantBAMfile = nullptr;
    };


    time(&g_statsAll.timeFinishMap);
    *P.inOut->logStdOut << timeMonthDayTime(g_statsAll.timeFinishMap) << " ..... finished mapping\n"
                        << flush;
    P.inOut->logMain << timeMonthDayTime(g_statsAll.timeFinishMap) << " ..... finished mapping\n"
                     << "RAM after mapping:\n"
                     << linuxProcMemory() << flush;

    // Free genome memory only if not in batch mode (batch mode needs it for subsequent samples)
    if (!batchModeActive) {
        genomeMain.freeMemory();
    }

    // aggregate output junctions
    // collapse splice junctions from different threads/chunks, and output them
    if (P.runRestart.type != 1 && P.outSJ.yes)
        outputSJ(RAchunk, P);

    // solo counts
    Solo soloMain(RAchunk, P, *RAchunk[0]->chunkTr);
    // Skip Solo processing if inline replayer already ran (it produces MEX directly)
    if (!P.pSolo.useInlineReplayer) {
        soloMain.processAndOutput();
    } else {
        P.inOut->logMain << timeMonthDayTime() << " ..... skipping Solo processing (inline replayer already produced MEX)" << endl;
    }

    // Package Velocyto layer outputs into the downstream outs/ MEX contract.
    if (VelocytoMexWriter::runVelocytoMexMaterialize(P) != 0) {
        return 1;
    }

    // OCM per-sample MEX materialization (pool-level GeneFull -> outs/multi + per_sample_outs).
    if (runOcmMultiMaterialize(P) != 0) {
        return 1;
    }

    // Finish pf-multi merge/filtering once Solo outputs are available.
    if (!isUnsetToken(P.pfMulti.pfMultiConfig)) {
        if (processPfMultiConfig(P, &soloMain, pfMultiPreload, pfAssignHandle) != 0) {
            return 1;
        }
    }

    // Note: Two-pass unsorted CB/UB tag injection removed - not used in inline flex path

    // Free RAchunk early only when no later stage still needs per-thread alignment state.
    // Regression note: commit 54f1108 freed RAchunk too aggressively and caused a PE
    // TranscriptVB segfault on PPARG because transcript quant merges chunk-local EC state
    // after mapping. Audit all downstream RAchunk consumers before broadening this guard.
    // TranscriptVB, SLAM, and trim QC all merge chunk-local state after mapping completes.
    if (RAchunk != nullptr && !P.outSAMbool && !P.outBAMcoord && !P.quant.geCount.yes
	        && !P.quant.transcriptVB.yes && !P.quant.slam.yes && !P.trimQcEnabled
	        && !P.emitYReadNamesyes && !P.emitYNoYFastqyes && !P.emitYNoYCbqyes && !batchModeActive) {
        for (int ichunk = 0; ichunk < P.runThreadN; ++ichunk) {
            delete RAchunk[ichunk];
            RAchunk[ichunk] = nullptr;
        }
        delete[] RAchunk;
        RAchunk = nullptr;
        P.inOut->logMain << "RAM after freeing RAchunk (no downstream BAM/quant needed):\n"
                         << linuxProcMemory() << flush;
    }

    if (P.quant.geCount.yes)
    { // output gene quantifications
        for (int ichunk = 1; ichunk < P.runThreadN; ichunk++)
        { // sum counts from all chunks into 0th chunk
            RAchunk[0]->chunkTr->quants->addQuants(*(RAchunk[ichunk]->chunkTr->quants));
        };
        RAchunk[0]->chunkTr->quantsOutput();
    };

    if (P.runThreadN > 1 && P.outSAMorder == "PairedKeepInputOrder")
    { // concatenate Aligned.* files
        RAchunk[0]->chunkFilesCat(P.inOut->outSAM, P.outFileTmp + "/Aligned.out.sam.chunk", g_threadChunks.chunkOutN);
    };

    if (P.emitYReadNamesyes) {
        for (int ichunk = 0; ichunk < P.runThreadN; ichunk++) {
            if (RAchunk[ichunk] != nullptr &&
                RAchunk[ichunk]->RA != nullptr &&
                RAchunk[ichunk]->RA->chunkOutYReadNames.is_open()) {
                RAchunk[ichunk]->RA->chunkOutYReadNames.flush();
                RAchunk[ichunk]->RA->chunkOutYReadNames.close();
            }
        }

        ofstream yNamesOut(P.outYReadNamesFile.c_str());
        if (yNamesOut.fail()) {
            ostringstream errOut;
            errOut << "EXITING because of fatal OUTPUT ERROR: could not create Y read names file: "
                   << P.outYReadNamesFile << "\n";
            exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
        }
        uint yNameChunk = 0;
        RAchunk[0]->chunkFilesCat(&yNamesOut, P.outFileTmp + "/YReadNames.out.thread", yNameChunk);
    }
    
    // Concatenate Y/noY FASTQ gzip files (if compression is enabled)
    if (P.emitYNoYFastqyes && P.emitYNoYFastqCompression == "gz") {
        const uint32 yFastqEmitCount = P.yFastqEmitReadCount();
        for (uint32 imate = 0; imate < yFastqEmitCount; imate++) {
            // Concatenate Y FASTQ gzip files
            ofstream yFastqOut(P.outYFastqFile[imate].c_str(), ios::binary);
            if (yFastqOut.fail()) {
                ostringstream errOut;
                errOut << "EXITING because of fatal OUTPUT ERROR: could not create Y FASTQ file: "
                       << P.outYFastqFile[imate] << "\n";
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            for (int ichunk = 0; ichunk < P.runThreadN; ichunk++) {
                ostringstream chunkName;
                chunkName << P.outFileTmp << "/YFastq.mate" << imate << ".thread" << ichunk << ".gz";
                ifstream chunkIn(chunkName.str().c_str(), ios::binary);
                if (chunkIn.good()) {
                    yFastqOut << chunkIn.rdbuf();
                    chunkIn.close();
                    remove(chunkName.str().c_str());
                }
            }
            yFastqOut.close();
            
            // Concatenate noY FASTQ gzip files
            ofstream noYFastqOut(P.outNoYFastqFile[imate].c_str(), ios::binary);
            if (noYFastqOut.fail()) {
                ostringstream errOut;
                errOut << "EXITING because of fatal OUTPUT ERROR: could not create noY FASTQ file: "
                       << P.outNoYFastqFile[imate] << "\n";
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            for (int ichunk = 0; ichunk < P.runThreadN; ichunk++) {
                ostringstream chunkName;
                chunkName << P.outFileTmp << "/noYFastq.mate" << imate << ".thread" << ichunk << ".gz";
                ifstream chunkIn(chunkName.str().c_str(), ios::binary);
                if (chunkIn.good()) {
                    noYFastqOut << chunkIn.rdbuf();
                    chunkIn.close();
                    remove(chunkName.str().c_str());
                }
            }
            noYFastqOut.close();
        }
    }

    bamSortByCoordinate(P, RAchunk, *genomeMain.genomeOut.g, soloMain);
    
    // Finalize unsorted BAM with CB/UB tag injection (if buffered mode was used)
    bamUnsortedWithTags(P, *genomeMain.genomeOut.g, soloMain);
    closeDirectOcmBamRouter(P);
    
    // Transcript quantification (TranscriptVB mode)
    // TODO: Debug - check if transcriptomeMain is valid
    if (P.quant.transcriptVB.yes && transcriptomeMain != nullptr && transcriptomeMain->nTr > 0) {
        *P.inOut->logStdOut << timeMonthDayTime() << " ..... started transcript quantification\n"
                          << flush;
        P.inOut->logMain << timeMonthDayTime() << " ..... started transcript quantification\n";
        
        // 1. Merge EC tables from all threads
        TranscriptQuantEC mergedEC(transcriptomeMain->nTr, 0, "", 0, P);
        for (int ichunk = 0; ichunk < P.runThreadN; ichunk++) {
            if (RAchunk[ichunk] != nullptr && 
                RAchunk[ichunk]->RA != nullptr && 
                RAchunk[ichunk]->RA->quantEC != nullptr) {
                mergedEC.merge(*RAchunk[ichunk]->RA->quantEC);
            }
        }

        if (!P.quant.transcriptVB.sidecarIn.empty()) {
            std::vector<transcript_vb_sidecar::Sidecar> shard_sidecars;
            shard_sidecars.reserve(P.quant.transcriptVB.sidecarIn.size());
            std::string sidecar_error;
            for (const std::string& sidecar_path : P.quant.transcriptVB.sidecarIn) {
                transcript_vb_sidecar::Sidecar shard;
                if (!transcript_vb_sidecar::read(sidecar_path, shard, sidecar_error)) {
                    ostringstream errOut;
                    errOut << "EXITING because TranscriptVB could not read shard sidecar "
                           << sidecar_path << ": " << sidecar_error << "\n";
                    exitWithError(errOut.str(), std::cerr, P.inOut->logMain,
                                  EXIT_CODE_PARAMETER, P);
                }
                shard_sidecars.push_back(std::move(shard));
            }

            transcript_vb_sidecar::Sidecar gathered;
            if (!transcript_vb_sidecar::merge(shard_sidecars, gathered,
                                              sidecar_error)) {
                ostringstream errOut;
                errOut << "EXITING because TranscriptVB could not gather shard sidecars: "
                       << sidecar_error << "\n";
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain,
                              EXIT_CODE_PARAMETER, P);
            }

            transcript_vb_sidecar::Metadata expected = gathered.metadata;
            expected.source_revision = STAR_SUITE_SOURCE_REVISION;
            expected.reference_id = P.pGe.gDir;
            expected.transcript_dictionary_sha256 =
                transcriptVBDictionaryDigest(*transcriptomeMain);
            std::string transcriptome_fasta = P.pGe.transcriptomeFasta;
            if (transcriptome_fasta.empty() || transcriptome_fasta == "-") {
                transcriptome_fasta = P.pGe.gDir + "/transcriptome.fa";
            }
            expected.transcriptome_fasta_fingerprint =
                transcriptVBFileFingerprint(transcriptome_fasta);
            expected.quant_parameters_sha256 = transcriptVBQuantParameterDigest(P);
            expected.calibration_sha256 = transcriptVBCalibrationDigest(P);
            expected.sample_id = P.quant.transcriptVB.sidecarSampleId;
            expected.input_manifest_sha256 = transcriptVBInputManifestDigest(P);
            expected.transcript_count = transcriptomeMain->nTr;
            expected.library_format_id = P.quant.transcriptVB.detectedLibFormatId;
            if (!transcript_vb_sidecar::compatible(
                    expected, gathered.metadata, sidecar_error) ||
                !mergedEC.importEvidence(gathered.evidence, sidecar_error)) {
                ostringstream errOut;
                errOut << "EXITING because TranscriptVB rejected gathered shard evidence: "
                       << sidecar_error << "\n";
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain,
                              EXIT_CODE_PARAMETER, P);
            }
            P.iReadAll = gathered.metadata.pair_count;
            P.inOut->logMain << "TranscriptVB gathered "
                             << shard_sidecars.size() << " complete shard sidecars (pairs="
                             << gathered.metadata.pair_count << ")\n";
        }

        if (!isUnsetToken(P.quant.transcriptVB.sidecarOut)) {
            transcript_vb_sidecar::Sidecar sidecar;
            sidecar.metadata.source_revision = STAR_SUITE_SOURCE_REVISION;
            sidecar.metadata.reference_id = P.pGe.gDir;
            sidecar.metadata.transcript_dictionary_sha256 =
                transcriptVBDictionaryDigest(*transcriptomeMain);
            std::string transcriptome_fasta = P.pGe.transcriptomeFasta;
            if (transcriptome_fasta.empty() || transcriptome_fasta == "-") {
                transcriptome_fasta = P.pGe.gDir + "/transcriptome.fa";
            }
            sidecar.metadata.transcriptome_fasta_fingerprint =
                transcriptVBFileFingerprint(transcriptome_fasta);
            sidecar.metadata.quant_parameters_sha256 =
                transcriptVBQuantParameterDigest(P);
            sidecar.metadata.calibration_sha256 =
                transcriptVBCalibrationDigest(P);
            sidecar.metadata.sample_id = P.quant.transcriptVB.sidecarSampleId;
            sidecar.metadata.input_manifest_sha256 =
                transcriptVBInputManifestDigest(P);
            sidecar.metadata.transcript_count = transcriptomeMain->nTr;
            sidecar.metadata.shard_ordinal =
                P.quant.transcriptVB.sidecarShardOrdinal;
            sidecar.metadata.shard_count =
                P.quant.transcriptVB.sidecarShardCount;
            sidecar.metadata.library_format_id =
                P.quant.transcriptVB.detectedLibFormatId;
            sidecar.metadata.first_pair =
                P.quant.transcriptVB.sidecarFirstPair;
            sidecar.metadata.pair_count = P.iReadAll;

            sidecar.evidence.ec_table = mergedEC.getECTable();
            sidecar.evidence.gc_counts = mergedEC.getObservedGC().getCounts();
            sidecar.evidence.fld_state = mergedEC.getObservedFLD().snapshot();
            sidecar.evidence.processed_fragments =
                mergedEC.getNumProcessedFragments();
            sidecar.evidence.dropped_incompat = mergedEC.getDroppedIncompat();
            sidecar.evidence.dropped_missing_mate_fields =
                mergedEC.getDroppedMissingMateFields();
            sidecar.evidence.dropped_unknown_obs_fmt =
                mergedEC.getDroppedUnknownObsFmt();

            std::string sidecar_error;
            if (!transcript_vb_sidecar::writeAtomic(
                    P.quant.transcriptVB.sidecarOut, sidecar, sidecar_error)) {
                ostringstream errOut;
                errOut << "EXITING because TranscriptVB could not write its binary evidence sidecar: "
                       << sidecar_error << "\n";
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain,
                              EXIT_CODE_PARAMETER, P);
            }
            P.inOut->logMain << "TranscriptVB binary evidence sidecar written to: "
                             << P.quant.transcriptVB.sidecarOut << "\n";

            if (P.quant.transcriptVB.sidecarRoundTrip) {
                transcript_vb_sidecar::Sidecar loaded;
                if (!transcript_vb_sidecar::read(
                        P.quant.transcriptVB.sidecarOut, loaded, sidecar_error) ||
                    !transcript_vb_sidecar::compatible(
                        sidecar.metadata, loaded.metadata, sidecar_error) ||
                    !mergedEC.importEvidence(loaded.evidence, sidecar_error)) {
                    ostringstream errOut;
                    errOut << "EXITING because TranscriptVB could not reload its binary evidence sidecar: "
                           << sidecar_error << "\n";
                    exitWithError(errOut.str(), std::cerr, P.inOut->logMain,
                                  EXIT_CODE_PARAMETER, P);
                }
                P.inOut->logMain
                    << "TranscriptVB binary evidence sidecar passed integrity, metadata, and reload checks\n";
            }
        }
        
        if (!P.quant.transcriptVB.sidecarOnly) {
        mergedEC.finalize();
        
        *P.inOut->logStdOut << "Merged " << mergedEC.getECTable().n_ecs << " equivalence classes from " << P.runThreadN << " threads\n"
                          << flush;
        P.inOut->logMain << "Merged " << mergedEC.getECTable().n_ecs << " equivalence classes from " << P.runThreadN << " threads\n";

        if (!isUnsetToken(P.quant.transcriptVB.dumpEqFile)) {
            try {
                writeTranscriptVBEqDump(P.quant.transcriptVB.dumpEqFile, mergedEC.getECTable(), *transcriptomeMain);
            } catch (const std::exception& e) {
                ostringstream errOut;
                errOut << "EXITING because of fatal OUTPUT ERROR: " << e.what() << "\n";
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
            }
            P.inOut->logMain << "TranscriptVB rich EC dump written to: "
                             << P.quant.transcriptVB.dumpEqFile << "\n";
        }
        
        // Log drop statistics (per trace plan Step 3)
        P.inOut->logMain << "EC building drop statistics:\n"
                         << "  dropped_incompat: " << mergedEC.getDroppedIncompat() << "\n"
                         << "  dropped_missing_mate_fields: " << mergedEC.getDroppedMissingMateFields() << "\n"
                         << "  dropped_unknown_obs_fmt: " << mergedEC.getDroppedUnknownObsFmt() << "\n";
        
        // Note: Transcript lengths are already set per-thread in ReadAlign.cpp constructor
        // and carried through merge(), so no need to set them again here.
        
        // 2. Initialize transcript state
        TranscriptState state;
        state.resize(transcriptomeMain->nTr);
        
        // Compute effective lengths using FLD (if available) or fallback to mean fragment length
        const FLDAccumulator& observedFLD = mergedEC.getObservedFLD();
        double meanFragLen = 200.0;  // Default fallback
        bool use_eff_len_correction = (P.quant.transcriptVB.effectiveLengthCorrectionInt != 0);
        bool use_fld = use_eff_len_correction && observedFLD.isValid();
        
        if (use_fld) {
            meanFragLen = observedFLD.getMean();
            double fragLenStdDev = observedFLD.getStdDev();
            *P.inOut->logStdOut << "Fragment length distribution: mean=" << meanFragLen 
                              << ", stddev=" << fragLenStdDev 
                              << ", fragments=" << observedFLD.getTotalFragments() << "\n"
                              << flush;
            P.inOut->logMain << "Fragment length distribution: mean=" << meanFragLen 
                           << ", stddev=" << fragLenStdDev 
                           << ", fragments=" << observedFLD.getTotalFragments() << "\n";
        }
        
        double observedGCTotal = 0.0;
        // Log GC observations if GC bias is enabled
        if (P.quant.transcriptVB.gcBias) {
            const GCFragModel& observedGC = mergedEC.getObservedGC();
            const auto& gcCounts = observedGC.getCounts();
            for (int i = 0; i < 101; i++) {
                observedGCTotal += gcCounts[i];
            }
            if (!P.quant.transcriptVB.traceFile.empty()) {
                writeTranscriptVBGCModelDump(P.quant.transcriptVB.traceFile + ".gc_observed.tsv",
                                             observedGC, observedGCTotal);
            }
            if (observedGCTotal > 100) {
                *P.inOut->logStdOut << "GC bias: collected " << static_cast<uint64_t>(observedGCTotal) << " fragment observations\n"
                                  << flush;
                P.inOut->logMain << "GC bias: collected " << static_cast<uint64_t>(observedGCTotal) << " fragment observations\n";
            }
        }
        
        // Compute effective lengths using FLD PMF (if available) or simple mean-based calculation
        std::vector<double> fld_pmf;
        if (use_fld) {
            fld_pmf = observedFLD.getPMF();
        }
        if (!P.quant.transcriptVB.traceFile.empty() && !fld_pmf.empty()) {
            writeTranscriptVBDoubleVectorDump(P.quant.transcriptVB.traceFile + ".fld_pmf.tsv",
                                             "probability", fld_pmf);
        }
        
        // Build raw_lengths_int vector
        std::vector<int32_t> raw_lengths_int(transcriptomeMain->nTr);
        for (uint i = 0; i < transcriptomeMain->nTr; ++i) {
            raw_lengths_int[i] = static_cast<int32_t>(transcriptomeMain->trLen[i]);
        }
        
        // Compute effective lengths
        std::vector<double> eff_lengths;
        if (!use_eff_len_correction) {
            eff_lengths.resize(transcriptomeMain->nTr);
            for (uint i = 0; i < transcriptomeMain->nTr; ++i) {
                eff_lengths[i] = static_cast<double>(transcriptomeMain->trLen[i]);
            }
        } else if (use_fld && !fld_pmf.empty()) {
            // Use EffectiveLengthCalculator via wrapper (avoids Transcriptome conflict)
            eff_lengths = computeEffectiveLengthsFromPMFWrapper(fld_pmf, raw_lengths_int);
        } else {
            // Fallback: simple mean-based calculation
            eff_lengths.resize(transcriptomeMain->nTr);
            for (uint i = 0; i < transcriptomeMain->nTr; ++i) {
                double rawLen = static_cast<double>(transcriptomeMain->trLen[i]);
                double effLen = rawLen - meanFragLen + 1.0;
                if (effLen < 1.0) effLen = 1.0;
                if (effLen > rawLen) effLen = rawLen;
                eff_lengths[i] = effLen;
            }
        }

        bool use_dynamic_gc_bias = false;
        std::vector<double> observed_gc_counts_101;
        if (P.quant.transcriptVB.gcBias) {
            if (observedGCTotal <= 100.0) {
                P.inOut->logMain << "WARNING: GC bias requested but too few observed GC fragments were collected; "
                                 << "using FLD-only effective lengths.\n";
            } else if (!use_fld || fld_pmf.empty()) {
                P.inOut->logMain << "WARNING: GC bias requested but no valid fragment length distribution is available; "
                                 << "using FLD-only effective lengths.\n";
            } else if (libem_transcriptome == nullptr ||
                       libem_transcriptome->size() < transcriptomeMain->nTr) {
                P.inOut->logMain << "WARNING: GC bias requested but transcript sequences are unavailable; "
                                 << "using FLD-only effective lengths.\n";
            } else {
                const GCFragModel& observedGC = mergedEC.getObservedGC();
                const auto& gcCounts = observedGC.getCounts();
                observed_gc_counts_101.assign(gcCounts.begin(), gcCounts.end());
                use_dynamic_gc_bias = true;
                *P.inOut->logStdOut << "GC bias: will update effective lengths dynamically during VB/EM\n"
                                  << flush;
                P.inOut->logMain << "GC bias: will update effective lengths dynamically during VB/EM\n";
            }
            if (!use_dynamic_gc_bias) {
                *P.inOut->logStdOut << "GC bias: not applied; using FLD-only effective lengths\n" << flush;
            }
        }
        if (!P.quant.transcriptVB.traceFile.empty()) {
            writeTranscriptVBEffLenDump(P.quant.transcriptVB.traceFile + ".effective_lengths.initial.tsv",
                                        *transcriptomeMain, eff_lengths);
        }

        // Populate transcript state
        for (uint i = 0; i < transcriptomeMain->nTr; ++i) {
            state.names[i] = transcriptomeMain->trID[i];
            double rawLen = static_cast<double>(transcriptomeMain->trLen[i]);
            state.lengths[i] = rawLen;
            state.eff_lengths[i] = eff_lengths[i];
        }
        
        // 4. Run VB/EM quantification
        EMParams params;
        params.use_vb = P.quant.transcriptVB.vb;
        params.component_partition = P.quant.transcriptVB.componentParallel != 0;
        params.per_component_convergence = false;
        P.inOut->logMain << "TranscriptVB component execution=" << params.component_partition
            << " global_convergence=1\n";
        params.vb_prior = P.quant.transcriptVB.vbPrior;
        // Use defaults from EMParams (max_iters=10000, min_iters=100, tolerance=0.01)
        // Do NOT override for VB - let VB use same defaults as EM for Salmon parity
        // Thread count: use OMP default unless explicitly set (we'll pass --runThreadN externally for parity tests)
        params.threads = 0;  // 0 = use OMP default (multi-thread capable)

        libem::Transcriptome* libem_txome_for_dynamic_gc = libem_transcriptome.get();
        if (use_dynamic_gc_bias) {
            params.effective_length_update =
                [&, libem_txome_for_dynamic_gc](uint32_t iter,
                                                TranscriptState& callback_state,
                                                const std::vector<double>& alpha_counts) -> bool {
                    DynamicGCEffectiveLengthResult gcResult =
                        computeDynamicGCBiasedEffectiveLengthsWrapper(
                            *libem_txome_for_dynamic_gc,
                            fld_pmf,
                            raw_lengths_int,
                            alpha_counts,
                            callback_state.eff_lengths,
                            observed_gc_counts_101);
                    if (!gcResult.applied) {
                        P.inOut->logMain << "WARNING: GC bias dynamic effective-length update at iteration "
                                         << iter << " could not be applied; keeping FLD-only lengths.\n";
                        return false;
                    }

                    callback_state.eff_lengths.swap(gcResult.effective_lengths);

                    if (!P.quant.transcriptVB.traceFile.empty()) {
                        writeTranscriptVBDoubleVectorDump(P.quant.transcriptVB.traceFile + ".gc_observed_25.tsv",
                                                         "probability", gcResult.observed_gc);
                        writeTranscriptVBDoubleVectorDump(P.quant.transcriptVB.traceFile + ".gc_expected.tsv",
                                                         "probability", gcResult.expected_gc);
                        writeTranscriptVBDoubleVectorDump(P.quant.transcriptVB.traceFile + ".gc_bias.tsv",
                                                         "bias", gcResult.gc_bias);
                        writeTranscriptVBEffLenDump(P.quant.transcriptVB.traceFile + ".effective_lengths.tsv",
                                                    *transcriptomeMain, callback_state.eff_lengths);
                    }

                    double gcBiasMin = gcResult.gc_bias.empty() ? 1.0 : gcResult.gc_bias[0];
                    double gcBiasMax = gcResult.gc_bias.empty() ? 1.0 : gcResult.gc_bias[0];
                    int gcBiasMinBin = 0;
                    int gcBiasMaxBin = 0;
                    for (size_t ib = 1; ib < gcResult.gc_bias.size(); ++ib) {
                        if (gcResult.gc_bias[ib] < gcBiasMin) {
                            gcBiasMin = gcResult.gc_bias[ib];
                            gcBiasMinBin = static_cast<int>(ib);
                        }
                        if (gcResult.gc_bias[ib] > gcBiasMax) {
                            gcBiasMax = gcResult.gc_bias[ib];
                            gcBiasMaxBin = static_cast<int>(ib);
                        }
                    }
                    *P.inOut->logStdOut << "GC bias: dynamic update at iteration " << iter
                                      << " using " << gcResult.background_transcripts
                                      << " background transcripts; ratio range "
                                      << gcBiasMin << " (bin " << gcBiasMinBin << ") to "
                                      << gcBiasMax << " (bin " << gcBiasMaxBin << ")\n"
                                      << flush;
                    P.inOut->logMain << "GC bias: dynamic update at iteration " << iter
                                     << " using " << gcResult.background_transcripts
                                     << " background transcripts; ratio range "
                                     << gcBiasMin << " (bin " << gcBiasMinBin << ") to "
                                     << gcBiasMax << " (bin " << gcBiasMaxBin << ")\n";
                    return true;
                };
        } else if (!P.quant.transcriptVB.traceFile.empty()) {
            writeTranscriptVBEffLenDump(P.quant.transcriptVB.traceFile + ".effective_lengths.tsv",
                                        *transcriptomeMain, eff_lengths);
        }
        
        EMResult result;
        if (params.use_vb) {
            result = run_vb(mergedEC.getECTable(), state, params);
        } else {
            result = run_em(mergedEC.getECTable(), state, params);
        }

        if (P.quant.slam.dumpWeightsMode == 1 && transcriptomeMain->nGe > 0) {
            vbGenePosterior.assign(transcriptomeMain->nGe, 0.0);
            for (uint32_t tr = 0; tr < transcriptomeMain->nTr; ++tr) {
                uint32_t gene = transcriptomeMain->trGene[tr];
                if (gene < transcriptomeMain->nGe && tr < result.counts.size()) {
                    vbGenePosterior[gene] += result.counts[tr];
                }
            }
            vbGenePosteriorReady = true;
        }
        
        *P.inOut->logStdOut << "Quantification converged: " << (result.converged ? "yes" : "no")
                          << ", iterations: " << result.iterations << "\n"
                          << flush;
        P.inOut->logMain << "Quantification converged: " << (result.converged ? "yes" : "no")
                         << ", iterations: " << result.iterations << "\n";
        
        // 5. Write quant.sf
        writeQuantSF(result, state, P.quant.transcriptVB.outFile);
        
        // 6. Write quant.genes.sf (gene-level aggregation, Legacy mode)
        if (P.quant.transcriptVB.geneOutput) {
            int geneResult = writeQuantGeneSF(result, state, *transcriptomeMain, 
                                               P.quant.transcriptVB.outFileGene);
            
            if (geneResult == 1) {
                // File open error
                P.inOut->logMain << "ERROR: Failed to open gene output file: " 
                                 << P.quant.transcriptVB.outFileGene << "\n";
            } else {
                P.inOut->logMain << "Gene quantification written to: " 
                                 << P.quant.transcriptVB.outFileGene << "\n";
                
                if (geneResult == 2) {
                    // MissingGeneID warning
                    P.inOut->logMain << "WARNING: transcripts with MissingGeneID were aggregated "
                                     << "to a single gene entry in quant.genes.sf\n";
                }
            }
            
            // 6b. Write tximport-style gene output if enabled
            if (P.quant.transcriptVB.genesTximport) {
                int tximportResult = writeQuantGeneSFTximport(result, state, *transcriptomeMain,
                                                              P.quant.transcriptVB.outFileGeneTximport);
                
                if (tximportResult == 1) {
                    P.inOut->logMain << "ERROR: Failed to open tximport gene output file: "
                                     << P.quant.transcriptVB.outFileGeneTximport << "\n";
                } else {
                    P.inOut->logMain << "Gene quantification (tximport mode) written to: "
                                     << P.quant.transcriptVB.outFileGeneTximport << "\n";
                }
            }
        }
        
        } else {
            P.inOut->logMain << "TranscriptVB sidecar-only worker completed; "
                             << "per-shard VB/EM was intentionally skipped\n";
        }

        *P.inOut->logStdOut << timeMonthDayTime() << " ..... finished transcript quantification\n"
                          << flush;
        P.inOut->logMain << timeMonthDayTime() << " ..... finished transcript quantification\n";
    }

    // SLAM quantification (gene-level)
    if (P.quant.slam.yes && transcriptomeMain != nullptr && transcriptomeMain->nGe > 0) {
        *P.inOut->logStdOut << timeMonthDayTime() << " ..... started SLAM quantification\n"
                            << flush;
        P.inOut->logMain << timeMonthDayTime() << " ..... started SLAM quantification\n";

        // Merge counts from all threads
        // Note: With rewind-based auto-trim, trims are already applied during main mapping pass
        SlamQuant mergedSlam(transcriptomeMain->nGe);
        if (P.quant.slam.debugEnabled) {
            mergedSlam.initDebug(*transcriptomeMain, P.quant.slam.debugGenes, P.quant.slam.debugReads,
                                 static_cast<size_t>(P.quant.slam.debugMaxReads),
                                 P.quant.slam.debugOutPrefix);
        }
        
        for (int ichunk = 0; ichunk < P.runThreadN; ++ichunk) {
            if (RAchunk[ichunk] != nullptr && RAchunk[ichunk]->slamQuant != nullptr) {
                mergedSlam.merge(*RAchunk[ichunk]->slamQuant);
            }
        }
        
        const double conversionRate = mergedSlam.selectConversionRate(P.quant.slam.errorRate,
            P.quant.slam.convRate, P.quant.slam.convRateMode == "auto",
            P.quant.slam.vbOverdisp ? P.quant.slam.vbOverdispPhi : 0, P.inOut->logMain);
        mergedSlam.setFitWorkers(std::max(1, P.runThreadN));
        mergedSlam.write(*transcriptomeMain, P.quant.slam.outFile,
                         P.quant.slam.errorRate, conversionRate,
                         P.quant.slam.vbOverdisp, P.quant.slam.vbOverdispPhi,
                         P.quant.slam.vbOverdispPriorAlpha, P.quant.slam.vbOverdispPriorBeta);
        if (P.quant.slam.grandSlamOut != 0) {
            std::string gsOut = P.quant.slam.grandSlamOutFile.empty()
                                ? (P.outFileNamePrefix + "SlamQuant.grandslam.tsv")
                                : P.quant.slam.grandSlamOutFile;
            mergedSlam.writeGrandSlam(*transcriptomeMain, gsOut, P.outFileNamePrefix,
                                      P.quant.slam.errorRate, conversionRate,
                                      P.quant.slam.vbOverdisp, P.quant.slam.vbOverdispPhi,
                                      P.quant.slam.vbOverdispPriorAlpha, P.quant.slam.vbOverdispPriorBeta);
        }
        P.inOut->logMain << "SLAM fits: workers=" << std::max(1, P.runThreadN)
            << " passes=" << mergedSlam.fitPasses() << " result_bytes=" << mergedSlam.fitResultBytes() << "\n";
        if (P.quant.slam.cbOut != 0) {
            std::string cbOut = P.quant.slam.cbOutFile.empty()
                                ? (P.outFileNamePrefix + "SlamQuant.cB.tsv")
                                : P.quant.slam.cbOutFile;
            std::string sampleLabel = P.outFileNamePrefixAutoSample.empty()
                                      ? P.outFileNamePrefix
                                      : P.outFileNamePrefixAutoSample;
            if (!mergedSlam.writeCountBinomial(*transcriptomeMain, cbOut, sampleLabel,
                                               P.quant.slam.cbFormat)) {
                P.inOut->logMain << "ERROR: Failed to write SLAM count-binomial output: "
                                 << cbOut << "\n";
            } else {
                P.inOut->logMain << "SLAM count-binomial output written to: "
                                 << cbOut << "\n";
            }
        }

        const bool wantDump = !P.quant.slam.dumpBinary.empty() && P.quant.slam.dumpBinary != "-" &&
                              P.quant.slam.dumpBinary != "None";
        const bool wantWeights = !P.quant.slam.dumpWeights.empty() && P.quant.slam.dumpWeights != "-" &&
                                 P.quant.slam.dumpWeights != "None";
        if (wantDump || wantWeights) {
            SlamDumpMetadata meta;
            meta.errorRate = P.quant.slam.errorRate;
            meta.convRate = conversionRate;
            meta.phi = P.quant.slam.vbOverdisp ? P.quant.slam.vbOverdispPhi : 0;
            meta.priorAlpha = P.quant.slam.vbOverdispPriorAlpha;
            meta.priorBeta = P.quant.slam.vbOverdispPriorBeta;
            meta.weightMode = P.quant.slam.weightMode;
            meta.geneIds = transcriptomeMain->geID;
            meta.geneNames = transcriptomeMain->geName;
            for (int ichunk = 0; ichunk < P.runThreadN; ++ichunk) {
                if (RAchunk[ichunk] != nullptr && RAchunk[ichunk]->slamQuant != nullptr &&
                    !RAchunk[ichunk]->slamQuant->allowedGenes().empty()) {
                    meta.allowedGenes = RAchunk[ichunk]->slamQuant->allowedGenes();
                    break;
                }
            }
            if (genomeMain.genomeOut.g != nullptr) {
                meta.chrNames = genomeMain.genomeOut.g->chrName;
                meta.chrStart.clear();
                meta.chrStart.reserve(genomeMain.genomeOut.g->chrStart.size());
                for (auto v : genomeMain.genomeOut.g->chrStart) {
                    meta.chrStart.push_back(static_cast<uint64_t>(v));
                }
            }

            if (P.quant.slam.dumpStream) {
                std::string dumpPath = wantDump ? P.quant.slam.dumpBinary : (P.quant.slam.dumpWeights + ".dump.bin");
                bool dumpTemp = (!wantDump && wantWeights);
                std::vector<SlamDumpPartInfo> parts;
                parts.reserve(P.runThreadN);
                std::vector<std::string> partPaths;
                partPaths.reserve(P.runThreadN);
                for (int ichunk = 0; ichunk < P.runThreadN; ++ichunk) {
                    if (RAchunk[ichunk] != nullptr && RAchunk[ichunk]->slamQuant != nullptr) {
                        RAchunk[ichunk]->slamQuant->closeDumpWriter();
                        const SlamDumpPartWriter* writer = RAchunk[ichunk]->slamQuant->dumpWriter();
                        if (writer != nullptr) {
                            if (!writer->path().empty()) {
                                partPaths.push_back(writer->path());
                            }
                            if (writer->written() > 0) {
                                SlamDumpPartInfo info;
                                info.path = writer->path();
                                info.nReads = writer->written();
                                parts.push_back(info);
                            }
                        }
                    }
                }
                std::string dumpErr;
                bool mergedOk = false;
                if (!dumpPath.empty()) {
                    if (mergeSlamDumpParts(dumpPath, meta, parts, &dumpErr)) {
                        mergedOk = true;
                        if (wantDump) {
                            P.inOut->logMain << "SLAM dump written to: " << dumpPath << "\n";
                        }
                    } else {
                        P.inOut->logMain << "WARNING: failed to write SLAM dump: " << dumpErr << "\n";
                    }
                }

                if (wantWeights) {
                    std::string wErr;
                    const std::vector<double>* vbPtr = nullptr;
                    if (P.quant.slam.dumpWeightsMode == 1) {
                        if (!vbGenePosteriorReady) {
                            P.inOut->logMain << "WARNING: vbGene weights requested but TranscriptVB not available; "
                                             << "falling back to dump weights\n";
                        } else {
                            vbPtr = &vbGenePosterior;
                        }
                    }
                    if (writeSlamWeightsFromDump(dumpPath, P.quant.slam.dumpWeights, vbPtr, &wErr)) {
                        P.inOut->logMain << "SLAM weights written to: " << P.quant.slam.dumpWeights << "\n";
                    } else {
                        P.inOut->logMain << "WARNING: failed to write SLAM weights: " << wErr << "\n";
                    }
                }

                if (dumpTemp && mergedOk && !dumpPath.empty()) {
                    std::remove(dumpPath.c_str());
                }
                if (mergedOk) {
                    for (const auto& path : partPaths) {
                        if (!path.empty()) {
                            std::remove(path.c_str());
                        }
                    }
                }
            } else {
                // Legacy in-memory dump path
                if (wantDump) {
                    std::vector<const SlamReadBuffer*> buffers;
                    buffers.reserve(P.runThreadN);
                    for (int ichunk = 0; ichunk < P.runThreadN; ++ichunk) {
                        if (RAchunk[ichunk] != nullptr && RAchunk[ichunk]->slamQuant != nullptr) {
                            buffers.push_back(RAchunk[ichunk]->slamQuant->dumpBuffer());
                        }
                    }
                    std::string dumpErr;
                    if (writeSlamDump(P.quant.slam.dumpBinary, meta, buffers, P.quant.slam.dumpMaxReads, &dumpErr)) {
                        P.inOut->logMain << "SLAM dump written to: " << P.quant.slam.dumpBinary << "\n";
                    } else {
                        P.inOut->logMain << "WARNING: failed to write SLAM dump: " << dumpErr << "\n";
                    }
                }
                if (wantWeights) {
                    std::vector<const SlamReadBuffer*> buffers;
                    buffers.reserve(P.runThreadN);
                    for (int ichunk = 0; ichunk < P.runThreadN; ++ichunk) {
                        if (RAchunk[ichunk] != nullptr && RAchunk[ichunk]->slamQuant != nullptr) {
                            buffers.push_back(RAchunk[ichunk]->slamQuant->dumpBuffer());
                        }
                    }
                    std::string wErr;
                    std::vector<double> overrideWeights;
                    const std::vector<double>* overridePtr = nullptr;
                    if (P.quant.slam.dumpWeightsMode == 1) {
                        if (!vbGenePosteriorReady) {
                            P.inOut->logMain << "WARNING: vbGene weights requested but TranscriptVB not available; "
                                             << "falling back to dump weights\n";
                        } else {
                            if (!buildVbGeneWeights(buffers, vbGenePosterior, P.quant.slam.dumpMaxReads,
                                                    &overrideWeights, &wErr)) {
                                P.inOut->logMain << "WARNING: failed to build vbGene weights: " << wErr
                                                 << "; falling back to dump weights\n";
                            } else {
                                overridePtr = &overrideWeights;
                            }
                        }
                    }
                    if (writeSlamWeights(P.quant.slam.dumpWeights, meta, buffers, P.quant.slam.dumpMaxReads,
                                         overridePtr, &wErr)) {
                        P.inOut->logMain << "SLAM weights written to: " << P.quant.slam.dumpWeights << "\n";
                    } else {
                        P.inOut->logMain << "WARNING: failed to write SLAM weights: " << wErr << "\n";
                    }
                }
            }
        }

        // Write diagnostics
        std::string diagFile = P.quant.slam.outFile + ".diagnostics";
        mergedSlam.writeDiagnostics(diagFile);

        // Write transition summaries (GEDI-style and compact)
        std::string transitionsFile = P.quant.slam.outFile + ".transitions.tsv";
        mergedSlam.writeTransitions(transitionsFile);
        std::string mismatchFile = P.quant.slam.outFile + ".mismatches.tsv";
        mergedSlam.writeMismatches(mismatchFile, P.outFileNamePrefix);
        std::string mismatchDetailsFile = P.quant.slam.outFile + ".mismatchdetails.tsv";
        mergedSlam.writeMismatchDetails(mismatchDetailsFile);
        if (P.quant.slam.debugEnabled) {
            mergedSlam.writeDebug(*transcriptomeMain, P.quant.slam.errorRate, conversionRate,
                                  P.quant.slam.vbOverdisp, P.quant.slam.vbOverdispPhi,
                                  P.quant.slam.vbOverdispPriorAlpha, P.quant.slam.vbOverdispPriorBeta);
        }
        
        // Write top mismatches if reference file exists
        std::string refFile = P.pGe.gDir + "/../expected/fixture_ref_human.tsv.gz";
        std::ifstream refCheck(refFile.c_str());
        if (!refCheck.good()) {
            refFile = "test/fixtures/slam/expected/fixture_ref_human.tsv.gz";
            refCheck.open(refFile.c_str());
        }
        if (refCheck.good()) {
            refCheck.close();
            std::string mismatchFile = P.quant.slam.outFile + ".top_mismatches";
            mergedSlam.writeTopMismatches(*transcriptomeMain, refFile, mismatchFile, 20);
        }

        P.inOut->logMain << "SLAM quantification written to: "
                         << P.quant.slam.outFile << "\n";
        P.inOut->logMain << "SLAM diagnostics written to: "
                         << diagFile << "\n";
        
        // Log auto-trim summary
        if (P.quant.slam.autoTrimComputed[0]) {
            P.inOut->logMain << "SLAM auto-trim applied: trim5p_m1=" << P.quant.slam.autoTrim5p[0]
                             << " trim3p_m1=" << P.quant.slam.autoTrim3p[0]
                             << " trim5p_m2=" << P.quant.slam.autoTrim5p[1]
                             << " trim3p_m2=" << P.quant.slam.autoTrim3p[1]
                             << " scope=" << P.quant.slam.trimScope
                             << " file_index=" << P.quant.slam.autoTrimFileIndex
                             << " mode=rewind\n";
        }

        // Log compat mode summary if enabled
        if (P.quant.slam.compatIntronic || P.quant.slam.compatLenientOverlap ||
            P.quant.slam.compatOverlapWeight || P.quant.slam.compatIgnoreOverlap ||
            P.quant.slam.compatTrim5p[0] != 0 || P.quant.slam.compatTrim5p[1] != 0 ||
            P.quant.slam.compatTrim3p[0] != 0 || P.quant.slam.compatTrim3p[1] != 0 ||
            P.quant.slam.autoTrimComputed[0] || P.quant.slam.autoTrimComputed[1]) {
            P.inOut->logMain << "SLAM compat(" << P.quant.slam.compatModeStr << "): "
                             << "alignsIntronic=" << mergedSlam.diagnostics().compatAlignsReclassifiedIntronic
                             << " alignsLenient=" << mergedSlam.diagnostics().compatAlignsLenientAccepted
                             << " alignsWeightAdj=" << mergedSlam.diagnostics().compatAlignsOverlapWeightApplied
                             << " posSkipOvlp=" << mergedSlam.diagnostics().compatPositionsSkippedOverlap
                             << " posSkipTrim=" << mergedSlam.diagnostics().compatPositionsSkippedTrim << "\n";
        }
        P.inOut->logMain << "SLAM transition summary written to: "
                         << transitionsFile << "\n";
        P.inOut->logMain << "SLAM mismatch summary written to: "
                         << mismatchFile << "\n";
        P.inOut->logMain << "SLAM mismatch details written to: "
                         << mismatchDetailsFile << "\n";
        if (P.quant.slam.debugEnabled) {
            P.inOut->logMain << "SLAM debug outputs written to: "
                             << P.quant.slam.debugOutPrefix << ".gene.tsv and "
                             << P.quant.slam.debugOutPrefix << ".reads.tsv\n";
        }
        
        // Generate comprehensive QC report if requested
        if (!P.quant.slam.slamQcReport.empty() && P.quant.slam.slamQcReport != "-") {
            std::string qcJsonPath = P.quant.slam.slamQcReport + ".slam_qc.json";
            std::string qcHtmlPath = P.quant.slam.slamQcReport + ".slam_qc.html";
            uint32_t mateLen0_qc = 0, mateLen1_qc = 0;
            for (int ichunk = 0; ichunk < P.runThreadN; ++ichunk) {
                if (!RAchunk[ichunk] || !RAchunk[ichunk]->RA) continue;
                const auto lengths = RAchunk[ichunk]->RA->maxMateLength;
                mateLen0_qc = std::max(mateLen0_qc, lengths[0]);
                mateLen1_qc = std::max(mateLen1_qc, lengths[1]);
            }
            if (!mateLen0_qc) mateLen0_qc = 100;
            const uint32_t readLengthConcat_qc = mateLen0_qc + mateLen1_qc;

            // Get trim result if available (recompute from merged SlamQuant if variance analysis enabled)
            SlamVarianceTrimResult* trimResultPtr = nullptr;
            SlamVarianceTrimResult trimResult;
            if (mergedSlam.varianceAnalysisEnabled() && P.quant.slam.autoTrimComputed[0]) {
                trimResult = mergedSlam.computeVarianceTrim(readLengthConcat_qc, mateLen0_qc, mateLen1_qc);
                if (trimResult.success) {
                    trimResultPtr = &trimResult;
                }
            }

            int trim5p_m1 = P.quant.slam.autoTrimComputed[0] ? P.quant.slam.autoTrim5p[0] : P.quant.slam.compatTrim5p[0];
            int trim3p_m1 = P.quant.slam.autoTrimComputed[0] ? P.quant.slam.autoTrim3p[0] : P.quant.slam.compatTrim3p[0];
            int trim5p_m2 = P.quant.slam.autoTrimComputed[1] ? P.quant.slam.autoTrim5p[1] : P.quant.slam.compatTrim5p[1];
            int trim3p_m2 = P.quant.slam.autoTrimComputed[1] ? P.quant.slam.autoTrim3p[1] : P.quant.slam.compatTrim3p[1];

            const std::vector<double>* varianceCurve0 = nullptr;
            const std::vector<double>* varianceCurve1 = nullptr;
            if (!P.quant.slam.varianceStddevTcRate.empty()) {
                varianceCurve0 = &P.quant.slam.varianceStddevTcRate;
            }
            if (!P.quant.slam.varianceStddevTcRateMate2.empty()) {
                varianceCurve1 = &P.quant.slam.varianceStddevTcRateMate2;
            }
            if (writeSlamQcComprehensiveJson(mergedSlam, qcJsonPath, trim5p_m1, trim3p_m1, trim5p_m2, trim3p_m2,
                                            trimResultPtr, varianceCurve0, varianceCurve1, mateLen0_qc,
                                            mateLen1_qc)) {
                P.inOut->logMain << "SLAM comprehensive QC JSON written to: " << qcJsonPath << "\n";
                
                if (writeSlamQcComprehensiveHtml(qcJsonPath, qcHtmlPath)) {
                    P.inOut->logMain << "SLAM comprehensive QC HTML written to: " << qcHtmlPath << "\n";
                } else {
                    P.inOut->logMain << "WARNING: Failed to write SLAM comprehensive QC HTML\n";
                }
            } else {
                P.inOut->logMain << "WARNING: Failed to write SLAM comprehensive QC JSON\n";
            }
        }
        
        *P.inOut->logStdOut << timeMonthDayTime() << " ..... finished SLAM quantification\n"
                            << flush;
        P.inOut->logMain << timeMonthDayTime() << " ..... finished SLAM quantification\n";
    }

    // Trim QC report (FastQC-like), optional and independent of trimming
    if (P.trimQcEnabled) {
        TrimQcCollector mergedTrimQc;
        bool hasTrimQc = false;
        for (int ichunk = 0; ichunk < P.runThreadN; ++ichunk) {
            if (RAchunk[ichunk] != nullptr && RAchunk[ichunk]->RA != nullptr &&
                RAchunk[ichunk]->RA->trimQc.enabled()) {
                if (!hasTrimQc) {
                    mergedTrimQc = RAchunk[ichunk]->RA->trimQc;
                    hasTrimQc = true;
                } else {
                    mergedTrimQc.merge(RAchunk[ichunk]->RA->trimQc);
                }
            }
        }
        if (hasTrimQc) {
            bool wantHtml = (!P.trimQcReport.empty() && P.trimQcReport != "-") ||
                            (!P.trimQcHtml.empty() && P.trimQcHtml != "-");
            bool wantJson = (!P.trimQcReport.empty() && P.trimQcReport != "-") ||
                            (!P.trimQcJson.empty() && P.trimQcJson != "-") || wantHtml;

            std::string qcJsonPath = P.trimQcJson;
            std::string qcHtmlPath = P.trimQcHtml;
            if (!P.trimQcReport.empty() && P.trimQcReport != "-") {
                qcJsonPath = P.trimQcReport + ".trim_qc.json";
                qcHtmlPath = P.trimQcReport + ".trim_qc.html";
            }
            if (qcJsonPath.empty() || qcJsonPath == "-") {
                qcJsonPath = P.outFileNamePrefix + "trim_qc.json";
            }
            if (qcHtmlPath.empty() || qcHtmlPath == "-") {
                qcHtmlPath = P.outFileNamePrefix + "trim_qc.html";
            }

            // Split-pool read-through trimming shortens R1 before the report sees it.
            std::string stageLabel = (P.trimCutadapt == "Yes" || P.pSolo.splitseqTrimLength != 0) ? "trimmed" : "raw";
            // A sharded run wants the accumulator itself, not a rendered
            // report: the reads are in memory exactly once, here, and the
            // gather can merge these dumps without revisiting a read or a BAM.
            if (!P.trimQcShardOut.empty() && P.trimQcShardOut != "-") {
                TrimQcShardCounters shardCounters;
                shardCounters.reads_processed       = g_statsAll.trimReadsProcessed;
                shardCounters.reads_trimmed         = g_statsAll.trimReadsTrimmed;
                shardCounters.reads_too_short       = g_statsAll.trimReadsTooShort;
                shardCounters.bases_quality_trimmed = g_statsAll.trimBasesQualityTrimmed;
                shardCounters.bases_adapter_trimmed = g_statsAll.trimBasesAdapterTrimmed;
                shardCounters.pairs_processed       = g_statsAll.trimPairsProcessed;
                shardCounters.pairs_dropped         = g_statsAll.trimPairsDropped;
                shardCounters.pairs_kept            = g_statsAll.trimPairsKept;
                std::string shardErr;
                if (writeTrimQcShard(mergedTrimQc, shardCounters, P.trimQcShardOut, &shardErr)) {
                    P.inOut->logMain << "Trim QC shard dump written to: " << P.trimQcShardOut << "\n";
                } else {
                    P.inOut->logMain << "WARNING: Failed to write trim QC shard dump: "
                                     << shardErr << "\n";
                }
            }
            if (wantJson) {
                if (writeTrimQcJson(mergedTrimQc, g_statsAll, qcJsonPath, stageLabel)) {
                    P.inOut->logMain << "Trim QC JSON written to: " << qcJsonPath << "\n";
                } else {
                    P.inOut->logMain << "WARNING: Failed to write trim QC JSON\n";
                }
            }
            if (wantHtml) {
                if (writeTrimQcHtml(qcJsonPath, qcHtmlPath)) {
                    P.inOut->logMain << "Trim QC HTML written to: " << qcHtmlPath << "\n";
                } else {
                    P.inOut->logMain << "WARNING: Failed to write trim QC HTML\n";
                }
            }
        }
    }

    if (RAchunk != nullptr) {
        for (int ichunk = 0; ichunk < P.runThreadN; ++ichunk) {
            delete RAchunk[ichunk];
            RAchunk[ichunk] = nullptr;
        }
        delete[] RAchunk;
        RAchunk = nullptr;
    }

    if (batchModeActive) {
        g_statsAll.writeLines(P.inOut->outChimJunction, P.pCh.outJunctionFormat, "#", STAR_VERSION + string("   ") + P.commandLine);
        g_statsAll.progressReport(P.inOut->logProgress);
        P.inOut->logProgress << "ALL DONE!\n" << flush;
        if (P.inOut->logFinal.is_open()) {
            P.inOut->logFinal.flush();
            P.inOut->logFinal.close();
        }
        P.inOut->logFinal.open((P.outFileNamePrefix + "Log.final.out").c_str());
        g_statsAll.reportFinal(P.inOut->logFinal);
        P.inOut->logFinal.flush();
        P.inOut->logFinal.close();
        *P.inOut->logStdOut << timeMonthDayTime(g_statsAll.timeFinish) << " ..... finished successfully\n" << flush;
        P.inOut->logMain << "ALL DONE!\n" << flush;
    }

    P.quant.slam.detectedMask = nullptr;

    // --- Batch mode: cleanup per-sample resources ---
    if (batchModeActive) {
        // Cleanup samtools sorter for this sample
        if (g_samtoolsSorter != nullptr) {
            delete g_samtoolsSorter;
            g_samtoolsSorter = nullptr;
        }
        // Cleanup unsorted tag buffer for this sample
        if (g_unsortedTagBuffer != nullptr) {
            delete g_unsortedTagBuffer;
            g_unsortedTagBuffer = nullptr;
        }
        
        // Reset global thread state for next sample
        g_threadChunks.chunkInN = 0;
        g_threadChunks.chunkOutN = 0;
        g_bamRecordIndex.store(0);
        
        // Close read files for this sample
        P.closeReadsFiles();
        
        // Clean up temp directory for this sample (unless keeping)
        if (P.outTmpKeep == "None" && !P.outFileTmp.empty()) {
            sysRemoveDir(P.outFileTmp);
        }
        
        // For blank sample (first), capture error rate
        if (batchSampleIdx == 0 && batchErrorRateFromBlank && P.quant.slam.snpErrUsed > 0) {
            P.quant.slam.batchBlankErrorRate = P.quant.slam.snpErrUsed;
            P.quant.slam.batchBlankProcessed = true;
            P.inOut->logMain << "SLAM Batch: Captured blank error rate = " 
                             << P.quant.slam.batchBlankErrorRate << "\n";
        }
        
        P.inOut->logMain << "\n===== Completed sample " << (batchSampleIdx + 1) 
                         << "/" << batchSampleCount << " (" << currentSampleName << ") =====\n\n";
    }

    ++batchSampleIdx;  // Explicit increment

    } // =========================================================================
      // END OF WHILE LOOP - closes the batch loop 
      // =========================================================================

    // Restore original file list if batch mode was active
    if (batchModeActive && !batchFastqsR1.empty()) {
        P.readFilesNames[0] = batchFastqsR1;
        if (batchSplitMateLists && !batchFastqsR2.empty()) {
            P.readFilesNames[1] = batchFastqsR2;
        }
        P.readFilesN = batchFastqsR1.size();
        P.outSAMattrRG = batchOutSAMattrRG;
        P.outSAMattrRGlineSplit = batchOutSAMattrRGlineSplit;
    }

    // Free genome memory after batch loop completes (was deferred during batch processing)
    if (batchModeActive) {
        genomeMain.freeMemory();
        P.inOut->logMain << "RAM after freeing genome memory (post-batch):\n" 
                         << linuxProcMemory() << std::flush;
    }

    if (transcriptomeMain != nullptr) {
        delete transcriptomeMain;
        transcriptomeMain = nullptr;
    }

    // Variation objects are heap-allocated and stored as raw pointers in Genome.
    // Genome is copied in several places (e.g., 2-pass), so we avoid a Genome
    // destructor and instead explicitly delete the Variation objects at shutdown.
    if (genomeMain.Var != nullptr) {
        delete genomeMain.Var;
        genomeMain.Var = nullptr;
    }
    if (genomeMain.genomeOut.g != nullptr && genomeMain.genomeOut.g != &genomeMain) {
        if (genomeMain.genomeOut.g->Var != nullptr) {
            delete genomeMain.genomeOut.g->Var;
            genomeMain.genomeOut.g->Var = nullptr;
        }
    }

    // Free auxiliary genome index buffers after all outputs that require them (e.g., SJ).
    delete[] genomeMain.chrBin;
    genomeMain.chrBin = nullptr;
    delete[] genomeMain.genomeSAindexStart;
    genomeMain.genomeSAindexStart = nullptr;

    // wiggle output
    if (P.outWigFlags.yes)
    {
        *(P.inOut->logStdOut) << timeMonthDayTime() << " ..... started wiggle output\n"
                              << flush;
        P.inOut->logMain << timeMonthDayTime() << " ..... started wiggle output\n"
                         << flush;
        string wigOutFileNamePrefix = P.outFileNamePrefix + "Signal";
        signalFromBAM(P.outBAMfileCoordName, wigOutFileNamePrefix, P);
    }

    // Host lifecycle: all of STAR's own work is done. The host joins its
    // external work here, before the permit exit invariant and final logs.
    if (hooks != nullptr && hooks->finish != nullptr) {
        std::string hostError;
        if (!hooks->finish(hooks->ctx, star::host::detail::makeRunView(P), &hostError)) {
            exitWithError("EXITING because of fatal ERROR: "
                              + star::host::detail::hostErrorText(hostError, "host finish failed"),
                          std::cerr, P.inOut->logMain, EXIT_CODE_RUNTIME, P);
        }
    }

    // This is the first point at which mapping, asynchronous feature
    // assignment, and any host external work have all joined.  Earlier
    // summaries are useful interval diagnostics but cannot establish the
    // permit exit invariant for a multi-arm worker.
    g_threadChunks.mapPermitStopHierarchy();
    if (P.dynamicThreadInterface == 1) {
        const std::string externalLabel = ThreadControl::externalDomainLabel();
        const ThreadControl::MapPermitSnapshot permitFinal =
            g_threadChunks.mapPermitSnapshot();
        P.inOut->logMain
            << "Dynamic thread final invariant: available="
            << permitFinal.availablePermits
            << " configured=" << permitFinal.configuredPermits
            << " target=" << permitFinal.targetPermits
            << " inUse=" << permitFinal.inUsePermits
            << " waiters=" << permitFinal.currentWaiters
            << " mapInUse=" << permitFinal.mapDomain.inUse
            << " featureInUse=" << permitFinal.featureDomain.inUse
            << " " << externalLabel << "InUse=" << permitFinal.externalDomain.inUse
            << " " << externalLabel << "RetainedLease=" << permitFinal.externalDomain.inUse
            << "\n" << flush;
        const bool fixedPoolIncomplete =
            hooks != nullptr && hooks->requiresFullPoolAtExit != nullptr &&
            hooks->requiresFullPoolAtExit(hooks->ctx) &&
            permitFinal.availablePermits != permitFinal.configuredPermits;
        if (permitFinal.inUsePermits != 0 ||
            permitFinal.currentWaiters != 0 ||
            permitFinal.mapDomain.inUse != 0 ||
            permitFinal.featureDomain.inUse != 0 ||
            permitFinal.externalDomain.inUse != 0 ||
            fixedPoolIncomplete) {
            ostringstream errOut;
            errOut << "EXITING because of fatal ERROR: dynamic permit exit "
                   << "invariant failed after all application arms joined\n"
                   << "SOLUTION: identify the MAP, FEATURE, or "
                   << star::host::detail::upperCopy(externalLabel) << " lease that "
                   << "was not released; do not accept this worker output.\n";
            exitWithError(errOut.str(), std::cerr, P.inOut->logMain,
                          EXIT_CODE_RUNTIME, P);
        }
    }

    if (!batchModeActive) {
        g_statsAll.writeLines(P.inOut->outChimJunction, P.pCh.outJunctionFormat, "#", STAR_VERSION + string("   ") + P.commandLine);

        g_statsAll.progressReport(P.inOut->logProgress);
        P.inOut->logProgress << "ALL DONE!\n"
                             << flush;
        P.inOut->logFinal.open((P.outFileNamePrefix + "Log.final.out").c_str());
        g_statsAll.reportFinal(P.inOut->logFinal);
        *P.inOut->logStdOut << timeMonthDayTime(g_statsAll.timeFinish) << " ..... finished successfully\n"
                            << flush;

        P.inOut->logMain << "ALL DONE!\n"
                         << flush;
        if (P.outTmpKeep == "None")
        {
            sysRemoveDir(P.outFileTmp);
        };
    }

    P.closeReadsFiles(); // this will kill the readFilesCommand processes if necessary
    // genomeMain.~Genome(); //need explicit call because of the 'delete P.inOut' below, which will destroy P.inOut->logStdOut
    if (genomeMain.sharedMemory != NULL)
    { // need explicit call because this destructor will write to files which are deleted by 'delete P.inOut' below
        delete genomeMain.sharedMemory;
        genomeMain.sharedMemory = NULL;
    };

    // Cleanup samtools sorter if it exists (for non-batch mode)
    if (!batchModeActive && g_samtoolsSorter != nullptr) {
        delete g_samtoolsSorter;
        g_samtoolsSorter = nullptr;
    }
    // Cleanup unsorted tag buffer if it exists (for non-batch mode)
    if (!batchModeActive && g_unsortedTagBuffer != nullptr) {
        delete g_unsortedTagBuffer;
        g_unsortedTagBuffer = nullptr;
    }

    // Cleanup parameter registry (only primary instance owns it)
    P.cleanupParInfoForExit();

    star::host::detail::attachLog(nullptr);
    delete P.inOut; // to close files

    return 0;
}  // closes starRunMain()

int star::host::runMain(int argc, char **argv, const star::host::Hooks *hooks)
{
    return starRunMain(argc, argv, hooks);
}
