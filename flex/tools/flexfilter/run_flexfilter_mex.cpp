/**
 * run_flexfilter_mex: Standalone wrapper for FlexFilter from composite MEX
 * 
 * Reads a composite MEX directory (matrix.mtx, barcodes.tsv with CB+TAG, features.tsv)
 * and invokes the libflexfilter pipeline to produce per-sample split MEX outputs.
 * 
 * Usage:
 *   run_flexfilter_mex \
 *     --mex-dir /path/to/composite_mex \
 *     --allowed-tags allowed_tags.tsv \
 *     --total-expected 12000 \
 *     --output-prefix /path/to/output \
 *     [--cells-per-tag-json cells_per_tag.json] \
 *     [--emptydrops-params ...]
 */

#include "libflex/FlexFilter.h"
#include "libflex/FlexFilterIO.h"
#include "OutputBatch.h"
#include <cerrno>
#include <set>
#include "libflex/FlexFilterAdapters.h"
#include "MexWriter.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <map>
#include <cstring>
#include <cstdlib>
#include <chrono>
#include <iomanip>
#include <sys/stat.h>
#include <sys/types.h>
// Command-line arguments
struct Arguments {
    std::string mexDir;
    std::string allowedTagsPath;
    std::string sampleWhitelistPath;
    std::string cellsPerTagJson;
    std::string outputPrefix;
    uint32_t totalExpected = 0;
    
    // FlexFilter config
    FlexFilter::Config config;
    
    // Output barcode handling
    bool keepCBTag = false;  // If true, keep full CB+TAG barcodes; if false (default), strip to 16bp
    
    bool valid = false;
};

// Helper: Print usage
void printUsage(const char* progName) {
    std::cerr << "Usage: " << progName << " [OPTIONS]\n\n";
    std::cerr << "Required:\n";
    std::cerr << "  --mex-dir <path>           Path to composite MEX directory\n";
    std::cerr << "  --output-prefix <path>     Output directory prefix\n";
    std::cerr << "  --total-expected <N>       Total expected cells across all tags\n";
    std::cerr << "\nOptional:\n";
    std::cerr << "  --allowed-tags <path>      TSV file with allowed tags (tag sequences)\n";
    std::cerr << "  --sample-whitelist <path>  TSV file: sample_name<TAB>tag_sequence\n";
    std::cerr << "  --cells-per-tag-json <path> JSON file with per-tag cell counts\n";
    std::cerr << "\nTag allocation:\n";
    std::cerr << "  --simple-ed-expected-cells <N> Expected cells for allocation (default: 3000)\n";
    std::cerr << "  --no-tag-weights-umi        Disable UMI weighting, use equal allocation (default: UMI-weighted)\n";
    std::cerr << "\nEmptyDrops parameters:\n";
    std::cerr << "  --ed-sim-n <N>              Monte Carlo sims (default: 10000)\n";
    std::cerr << "  --ed-fdr <F>                FDR threshold (default: 0.01)\n";
    std::cerr << "  --ed-use-fdr                Use FDR gate\n";
    std::cerr << "  --ed-use-rawp               Use raw p-value gate (default)\n";
    std::cerr << "  --ed-rawp-threshold <F>     Raw p-value threshold (default: 0.01)\n";
    std::cerr << "  --ed-lower-bound <N>        Inclusive UMI floor (cells < N excluded; default: 500)\n";
    std::cerr << "  --ed-ambient-umi-max <N>    Max UMI for ambient (default: 100)\n";
    std::cerr << "  --ed-retain-count <N>       Retain window size (default: 120000)\n";
    std::cerr << "\nSimple EmptyDrops (fallback filter):\n";
    std::cerr << "  --use-simple-empty-drops   Force enable Simple EmptyDrops (by default only runs as fallback)\n";
    std::cerr << "  --simple-ed-min-rescues <N> Min ED rescues before fallback triggers (default: 50)\n";
    std::cerr << "  --simple-ed-min-ambient <N> Min ambient cells before fallback triggers (default: 100)\n";
    std::cerr << "  --simple-ed-min-candidates <N> Min candidates before fallback triggers (default: 100)\n";
    std::cerr << "  --bootstrap-seed <N>       Seed for bootstrap RNG (default: 0 = deterministic)\n";
    std::cerr << "\nOccupancy post-filter parameters:\n";
    std::cerr << "  --total-partitions <N>     Total partitions (default: 115000)\n";
    std::cerr << "  --recovery-factor <F>      Recovery factor (default: 0.606)\n";
    std::cerr << "  --occupancy-percentile <F> Percentile (default: 0.999)\n";
    std::cerr << "  --occupancy-sim-gems <N>   Monte Carlo GEMs (default: 1000000)\n";
    std::cerr << "\nOutput options:\n";
    std::cerr << "  --keep-cb-tag              Keep full CB+TAG barcodes in output (default: strip to 16bp)\n";
    std::cerr << "\nFlags:\n";
    std::cerr << "  --disable-occupancy        Disable occupancy filter (for testing)\n";
    std::cerr << "  --debug-tag-log            Enable detailed logging\n";
    std::cerr << "  --debug-output-dir <path>  Debug output directory\n";
    std::cerr << "  --help                     Show this help\n";
}

// Helper: Parse command-line arguments
Arguments parseArguments(int argc, char** argv) {
    Arguments args;
    
    for (int i = 1; i < argc; i++) {
        std::string arg = argv[i];
        
        if (arg == "--help" || arg == "-h") {
            printUsage(argv[0]);
            exit(0);
        } else if (arg == "--mex-dir" && i + 1 < argc) {
            args.mexDir = argv[++i];
        } else if (arg == "--allowed-tags" || arg == "--sample-whitelist") {
            if (i + 1 == argc || !argv[i + 1][0]) {
                std::cerr << "ERROR: Missing path for " << arg << "\n";
                return args;
            }
            if (!args.allowedTagsPath.empty() || !args.sampleWhitelistPath.empty()) {
                std::cerr << "ERROR: Provide one --sample-whitelist or --allowed-tags file\n";
                return args;
            }
            (arg == "--allowed-tags" ? args.allowedTagsPath : args.sampleWhitelistPath) = argv[++i];
        } else if (arg == "--cells-per-tag-json" && i + 1 < argc) {
            args.cellsPerTagJson = argv[++i];
        } else if (arg == "--output-prefix" && i + 1 < argc) {
            args.outputPrefix = argv[++i];
        } else if (arg == "--total-expected" && i + 1 < argc) {
            args.totalExpected = std::atoi(argv[++i]);
        } else if ((arg == "--simple-ed-expected-cells" || arg == "--ordmag-expected-cells") && i + 1 < argc) {
            args.config.simpleEmptyDropsParams.nExpectedCells = std::atoi(argv[++i]);
        } else if (arg == "--no-tag-weights-umi") {
            args.config.useUMIWeights = false;
        } else if (arg == "--ed-sim-n" && i + 1 < argc) {
            args.config.emptydropsParams.simN = std::atoi(argv[++i]);
        } else if (arg == "--ed-fdr" && i + 1 < argc) {
            args.config.emptydropsParams.FDR = std::atof(argv[++i]);
        } else if (arg == "--ed-use-fdr") {
            args.config.emptydropsParams.useFDRGate = true;
        } else if (arg == "--ed-use-rawp") {
            args.config.emptydropsParams.useFDRGate = false;
        } else if (arg == "--ed-rawp-threshold" && i + 1 < argc) {
            args.config.emptydropsParams.rawPvalueThreshold = std::atof(argv[++i]);
        } else if (arg == "--ed-lower-bound" && i + 1 < argc) {
            args.config.emptydropsParams.lowerTestingBound = static_cast<uint32_t>(std::strtoul(argv[++i], nullptr, 10));
        } else if (arg == "--ed-ambient-umi-max" && i + 1 < argc) {
            args.config.emptydropsParams.ambientUmiMax = static_cast<uint32_t>(std::strtoul(argv[++i], nullptr, 10));
        } else if (arg == "--ed-retain-count" && i + 1 < argc) {
            args.config.edRetainCount = static_cast<uint32_t>(std::strtoul(argv[++i], nullptr, 10));
        } else if (arg == "--total-partitions" && i + 1 < argc) {
            args.config.totalPartitions = std::atoi(argv[++i]);
        } else if (arg == "--recovery-factor" && i + 1 < argc) {
            args.config.recoveryFactor = std::atof(argv[++i]);
        } else if (arg == "--occupancy-percentile" && i + 1 < argc) {
            args.config.occupancyPercentile = std::atof(argv[++i]);
        } else if (arg == "--occupancy-sim-gems" && i + 1 < argc) {
            args.config.occupancySimulatedGems = static_cast<uint32_t>(std::strtoul(argv[++i], nullptr, 10));
        } else if (arg == "--disable-occupancy") {
            args.config.disableOccupancyFilter = true;
        } else if (arg == "--keep-cb-tag") {
            args.keepCBTag = true;
        } else if (arg == "--use-simple-empty-drops") {
            args.config.useSimpleEmptyDrops = true;
            args.config.simpleEmptyDropsParams.disabled = false;
        } else if (arg == "--simple-ed-min-rescues" && i + 1 < argc) {
            args.config.simpleEDMinRescues = static_cast<uint32_t>(std::strtoul(argv[++i], nullptr, 10));
        } else if (arg == "--simple-ed-min-ambient" && i + 1 < argc) {
            args.config.simpleEDMinAmbient = static_cast<uint32_t>(std::strtoul(argv[++i], nullptr, 10));
        } else if (arg == "--simple-ed-min-candidates" && i + 1 < argc) {
            args.config.simpleEDMinCandidates = static_cast<uint32_t>(std::strtoul(argv[++i], nullptr, 10));
        } else if (arg == "--bootstrap-seed" && i + 1 < argc) {
            args.config.simpleEmptyDropsParams.bootstrapSeed = static_cast<uint32_t>(std::strtoul(argv[++i], nullptr, 10));
        } else if (arg == "--debug-tag-log") {
            args.config.debugTagLog = true;
        } else if (arg == "--debug-output-dir" && i + 1 < argc) {
            args.config.debugOutputDir = argv[++i];
        } else {
            std::cerr << "ERROR: Unknown argument: " << arg << "\n";
            printUsage(argv[0]);
            return args;
        }
    }
    
    // Validate required arguments
    if (args.mexDir.empty()) {
        std::cerr << "ERROR: --mex-dir is required\n";
        printUsage(argv[0]);
        return args;
    }
    
    if (args.outputPrefix.empty()) {
        std::cerr << "ERROR: --output-prefix is required\n";
        printUsage(argv[0]);
        return args;
    }
    
    if (args.totalExpected == 0) {
        std::cerr << "ERROR: --total-expected is required\n";
        printUsage(argv[0]);
        return args;
    }
    
    // Populate defaults for any unset parameters
    FlexFilter::populateConfigWithDefaults(args.config);
    
    args.valid = true;
    return args;
}

// An omitted file requests automatic sample discovery. File and parse
// errors must never be interpreted as permission to process all samples.
static bool loadSamples(const Arguments& args, FlexFilter::FileInputs& inputs) {
    const bool labeled = !args.sampleWhitelistPath.empty();
    const auto& path = labeled ? args.sampleWhitelistPath : args.allowedTagsPath;
    if (path.empty()) return true;

    std::ifstream file(path);
    if (!file) {
        std::cerr << "ERROR: Could not open sample file: " << path << "\n";
        return false;
    }
    auto trim = [](std::string& value) {
        value.erase(0, value.find_first_not_of(" \t\r\n"));
        value.erase(value.find_last_not_of(" \t\r\n") + 1);
    };
    std::set<std::string> labels;
    std::string line;
    size_t row = 0;
    while (std::getline(file, line)) {
        ++row;
        trim(line);
        if (line.empty() || line[0] == '#') continue;
        if (!labeled && line.size() >= 8) {
            inputs.allowedTags.push_back(line.substr(0, 8));
            continue;
        }
        const auto tab = line.find('\t');
        if (labeled && tab != std::string::npos) {
            auto label = line.substr(0, tab);
            auto tag = line.substr(tab + 1);
            trim(label);
            trim(tag);
            if (!label.empty() && !tag.empty()) {
                if (!labels.insert(label).second) {
                    std::cerr << "ERROR: Duplicate sample output name: " << label << "\n";
                    return false;
                }
                inputs.sampleLabels.push_back(label);
                inputs.sampleTags.push_back(tag);
                continue;
            }
        }
        std::cerr << "ERROR: Invalid sample file row " << row << " in " << path << "\n";
        return false;
    }
    if (file.bad() || !file.eof()) {
        std::cerr << "ERROR: Failed to read sample file: " << path << "\n";
        return false;
    }
    if (inputs.sampleTags.empty() && inputs.allowedTags.empty()) {
        std::cerr << "ERROR: No samples to process in " << path << "\n";
        return false;
    }
    return true;
}

// Helper: Load per-tag cell counts from JSON
std::map<std::string, uint32_t> loadCellsPerTagJson(const std::string& path) {
    std::map<std::string, uint32_t> tagCounts;
    
    if (path.empty()) {
        return tagCounts;  // No override
    }
    
    // TODO: Implement JSON parsing
    // For now, just warn
    std::cerr << "WARNING: --cells-per-tag-json not yet implemented\n";
    
    return tagCounts;
}

static bool makeDirectory(const std::string& path) {
    struct stat info;
    if (stat(path.c_str(), &info) == 0) return S_ISDIR(info.st_mode);
    if (errno != ENOENT) return false;
    size_t slash = path.rfind('/');
    if (slash != std::string::npos && slash && !makeDirectory(path.substr(0, slash))) return false;
    return mkdir(path.c_str(), 0775) == 0;
}

static std::string filteredDir(const Arguments& args, const std::string& label) {
    return args.outputPrefix + "/" + label + "/Gene/filtered";
}

// Reserve every output before the first sample is written. Distinct spellings
// can identify the same directory or an existing hard link to an input.
static bool checkOutputs(const Arguments& args, const FlexFilter::Outputs& outputs) {
    using Identity = std::pair<dev_t, ino_t>;
    std::set<Identity> files, directories;
    struct stat st;
    if (stat(args.mexDir.c_str(), &st)) return false;
    directories.emplace(st.st_dev, st.st_ino);
    std::string base;
    if (!FlexFilterIO::resolveMexPrefix(args.mexDir, base)) return false;
    for (const auto& file : {base + "barcodes.tsv", base + "features.tsv", base + "matrix.mtx",
                             args.sampleWhitelistPath, args.allowedTagsPath}) {
        if (file.empty()) continue;
        if (stat(file.c_str(), &st)) return false;
        files.emplace(st.st_dev, st.st_ino);
    }
    auto reserve = [&](const std::string& file, bool stale) {
        if (lstat(file.c_str(), &st)) return errno == ENOENT;
        if (stale || !S_ISREG(st.st_mode) || !files.emplace(st.st_dev, st.st_ino).second) {
            std::cerr << "ERROR: " << (stale ? "Stale MEX for empty sample: " :
                                      "Overlapping or invalid Flex output: ") << file << "\n";
            return false;
        }
        return true;
    };
    if (!makeDirectory(args.outputPrefix) ||
        !reserve(args.outputPrefix + "/flexfilter_summary.tsv", false)) return false;
    for (const auto& tag : outputs.tagResults) {
        const auto dir = filteredDir(args, tag.sampleLabel);
        if (!makeDirectory(dir) || stat(dir.c_str(), &st) ||
            !directories.emplace(st.st_dev, st.st_ino).second) {
            std::cerr << "ERROR: Duplicate or invalid sample destination: " << dir << "\n";
            return false;
        }
        for (const char* leaf : {"matrix.mtx", "features.tsv", "barcodes.tsv"}) {
            if (!reserve(dir + "/" + leaf, tag.passingBarcodes.empty())) return false;
        }
        const auto diagnostics = dir + "/EmptyDrops";
        if (!makeDirectory(diagnostics) || stat(diagnostics.c_str(), &st) ||
            !directories.emplace(st.st_dev, st.st_ino).second ||
            !reserve(diagnostics + "/emptydrops_results.tsv", false)) return false;
    }
    return true;
}

int main(int argc, char** argv) {
    // Parse arguments
    Arguments args = parseArguments(argc, argv);
    if (!args.valid) {
        return 1;
    }

    // Emit a run timestamp to confirm binary/params used
    auto now = std::chrono::system_clock::now();
    std::time_t now_c = std::chrono::system_clock::to_time_t(now);
    std::cout << "run_flexfilter_mex run timestamp: "
              << std::put_time(std::localtime(&now_c), "%Y-%m-%d %H:%M:%S") << "\n";
    
    std::cout << "run_flexfilter_mex: Starting\n";
    std::cout << "  MEX directory: " << args.mexDir << "\n";
    std::cout << "  Output prefix: " << args.outputPrefix << "\n";
    std::cout << "  Total expected cells: " << args.totalExpected << "\n";
    
    FlexFilter::FileInputs inputs;
    inputs.matrixDir = args.mexDir;
    if (!loadSamples(args, inputs)) return 1;
    inputs.tagExpectedCells = loadCellsPerTagJson(args.cellsPerTagJson);

    // Run FlexFilter
    FlexFilter filter;
    FlexFilter::Outputs outputs;

    // Set totalExpectedCells in config
    args.config.totalExpectedCells = args.totalExpected;
    // If debug tag log is requested but no debug dir provided, default under output prefix
    if (args.config.debugTagLog && args.config.debugOutputDir.empty()) {
        args.config.debugOutputDir = args.outputPrefix + "/debug";
    }
    
    SampleMatrixData matrixData;
    int result = filter.runFromFiles(inputs, &outputs, args.config, matrixData);
    if (result != 0) {
        std::cerr << "ERROR: FlexFilter pipeline failed with code: " << result << "\n";
        std::cerr << "Check that MEX files are valid and composite barcodes are 24 characters.\n";
        return result;
    }
    
    std::cout << "  Processed " << outputs.tagResults.size() << " tags\n";
    
    const auto& barcodes = matrixData.barcodes;
    const auto& features = matrixData.features;

    if (!checkOutputs(args, outputs)) {
        std::cerr << "ERROR: Cannot prepare Flex outputs under " << args.outputPrefix << "\n";
        return 1;
    }
    const auto summaryPath = args.outputPrefix + "/flexfilter_summary.tsv";
    star::OutputBatch batch;
    const char *summaryStage = batch.stage(args.outputPrefix.c_str());
    if (!summaryStage) return 1;
    std::map<std::string, uint64_t> sampleTotals;
    std::map<std::string, uint32_t> barcodeToIdx;
    for (uint32_t i = 0; i < barcodes.size(); ++i) barcodeToIdx[barcodes[i]] = i;
    for (const auto& tagResult : outputs.tagResults) {
        const auto sampleDir = filteredDir(args, tagResult.sampleLabel);
        auto& total = sampleTotals[tagResult.sampleLabel];
        // Build filtered barcode list and index mapping
        std::vector<std::string> filteredBarcodes;
        std::map<uint32_t, uint32_t> oldToNewIdx;  // old idx -> new idx
        
        for (const auto& bc : tagResult.passingBarcodes) {
            auto it = barcodeToIdx.find(bc);
            if (it != barcodeToIdx.end()) {
                uint32_t oldIdx = it->second;
                uint32_t newIdx = filteredBarcodes.size();
                oldToNewIdx[oldIdx] = newIdx;
                filteredBarcodes.push_back(bc);
            }
        }
        
        // Build filtered triplets
        std::vector<MexWriter::Triplet> filteredTriplets;
        
        // Iterate through original matrix and filter to passing barcodes
        for (uint32_t cellIdx = 0; cellIdx < matrixData.nCells; cellIdx++) {
            // Check if this cell is in passing set
            if (oldToNewIdx.find(cellIdx) == oldToNewIdx.end()) {
                continue;  // Skip non-passing cells
            }
            
            uint32_t newCellIdx = oldToNewIdx[cellIdx];
            uint32_t start = matrixData.countCellGeneUMIindex[cellIdx];
            uint32_t end = matrixData.countCellGeneUMIindex[cellIdx + 1];
            
            for (uint32_t i = start; i < end; i += matrixData.countMatStride) {
                uint32_t geneIdx = matrixData.countCellGeneUMI[i];
                uint32_t count = matrixData.countCellGeneUMI[i + 1];
                
                if (count > 0 && geneIdx < matrixData.nGenes) {
                    filteredTriplets.push_back({newCellIdx, geneIdx, count});
                    total += count;
                }
            }
        }
        
        // Convert features to Feature format
        std::vector<MexWriter::Feature> featureList;
        featureList.reserve(features.size());
        for (const auto& geneId : features) {
            featureList.emplace_back(geneId, geneId, "Gene Expression");
        }
        
        if (filteredBarcodes.empty()) {
            std::cout << "    Skipping " << tagResult.sampleLabel << " (no passing barcodes)\n";
            continue;
        }
        
        // Per-sample MEX: strip sample tag from barcodes (16bp output) unless --keep-cb-tag
        int cb_len = args.keepCBTag ? -1 : 16;
        const char *stage = batch.stage(sampleDir.c_str());
        if (!stage) return 1;
        std::cout << "    Writing MEX to: " << sampleDir << "/\n";
        int writeResult = MexWriter::writeMex(
            std::string(stage) + "/",
            filteredBarcodes,
            featureList,
            filteredTriplets,
            cb_len
        );
        
        if (writeResult != 0) {
            std::cerr << "  ERROR: MexWriter failed for " << tagResult.sampleLabel
                      << " (barcodes=" << filteredBarcodes.size()
                      << ", features=" << featureList.size()
                      << ", entries=" << filteredTriplets.size() << ")\n";
            return 1;
        }
        std::cout << "  " << tagResult.sampleLabel << " (" << tagResult.tag << "): "
                  << filteredBarcodes.size() << " cells, "
                  << filteredTriplets.size() << " entries\n";
    }
    
    std::ofstream summaryFile(std::string(summaryStage) + "/flexfilter_summary.tsv");
    if (!summaryFile) {
        std::cerr << "ERROR: Cannot write " << summaryPath << "\n";
        return 1;
    }
    summaryFile << "Sample\tExpected\tRetain\tSimple\tTail_Tested\tSimple_Pass\tTail_Pass\tOcc_Removed\tFinal\tTotal_UMIs\n";

    std::cout << "\nSummary (saved to " << summaryPath << "):\n";
    printf("%-12s %8s %8s %8s %10s %10s %10s %10s %8s %14s\n",
           "Sample", "Expected", "Retain", "Simple", "Tail_Test",
           "Simp_Pass", "Tail_Pass", "Occ_Rem", "Final", "Total_UMIs");

    uint32_t totalExpected = 0;
    uint32_t totalRetain = 0;
    uint32_t totalSimple = 0;
    uint32_t totalTailTested = 0;
    uint32_t totalSimplePass = 0;
    uint32_t totalTailPass = 0;
    uint32_t totalOccRemoved = 0;
    uint32_t totalFinal = 0;
    uint64_t totalUMIs = 0;

    for (const auto& tagResult : outputs.tagResults) {
        // Write EmptyDrops per-candidate diagnostics
        {
            const auto edDir = filteredDir(args, tagResult.sampleLabel) + "/EmptyDrops";
            const char *stage = batch.stage(edDir.c_str());
            if (!stage) return 1;
            const auto edPath = edDir + "/emptydrops_results.tsv";
            std::ofstream edFile(std::string(stage) + "/emptydrops_results.tsv");
            edFile << "barcode\traw_p\tadj_p\tpasses_rawp\tpasses_fdr\n";
            for (const auto& res : tagResult.emptydropsResults) {
                uint32_t idx = res.cellIndex;
                // Use retainBarcodes (retain window) for cellIndex mapping, not tagBarcodes (all)
                if (idx < tagResult.retainBarcodes.size()) {
                    std::string bc = tagResult.retainBarcodes[idx];
                    edFile << bc << '\t'
                           << res.pValue << '\t'
                           << res.pAdjusted << '\t'
                           << (res.passesRawP ? 1 : 0) << '\t'
                           << (res.passesFDR ? 1 : 0) << '\n';
                }
            }
            edFile.close();
            if (!edFile) {
                std::cerr << "ERROR: Failed to write " << edPath << "\n";
                return 1;
            }
        }

        const uint64_t totalUMI = sampleTotals.at(tagResult.sampleLabel);
        uint32_t finalCells = static_cast<uint32_t>(tagResult.passingBarcodes.size());

        printf("%-12s %8u %8u %8u %10u %10u %10u %10u %8u %14lu\n",
               tagResult.sampleLabel.c_str(),
               tagResult.expectedCells,
               tagResult.nRetainWindow,
               tagResult.nSimpleCells,
               tagResult.nTailTested,
               tagResult.nSimplePassers,
               tagResult.nTailPassers,
               tagResult.occupancyRemoved,
               finalCells,
               totalUMI);

        summaryFile << tagResult.sampleLabel << '\t'
                    << tagResult.expectedCells << '\t'
                    << tagResult.nRetainWindow << '\t'
                    << tagResult.nSimpleCells << '\t'
                    << tagResult.nTailTested << '\t'
                    << tagResult.nSimplePassers << '\t'
                    << tagResult.nTailPassers << '\t'
                    << tagResult.occupancyRemoved << '\t'
                    << finalCells << '\t'
                    << totalUMI << '\n';

        totalExpected += tagResult.expectedCells;
        totalRetain += tagResult.nRetainWindow;
        totalSimple += tagResult.nSimpleCells;
        totalTailTested += tagResult.nTailTested;
        totalSimplePass += tagResult.nSimplePassers;
        totalTailPass += tagResult.nTailPassers;
        totalOccRemoved += tagResult.occupancyRemoved;
        totalFinal += finalCells;
        totalUMIs += totalUMI;
    }

    // Totals row
    printf("%-12s %8u %8u %8u %10u %10u %10u %10u %8u %14lu\n",
           "TOTAL",
           totalExpected,
           totalRetain,
           totalSimple,
           totalTailTested,
           totalSimplePass,
           totalTailPass,
           totalOccRemoved,
           totalFinal,
           totalUMIs);

    summaryFile << "TOTAL\t"
                << totalExpected << '\t'
                << totalRetain << '\t'
                << totalSimple << '\t'
                << totalTailTested << '\t'
                << totalSimplePass << '\t'
                << totalTailPass << '\t'
                << totalOccRemoved << '\t'
                << totalFinal << '\t'
                << totalUMIs << '\n';
    summaryFile.close();
    if (!summaryFile || !batch.publish()) {
        std::cerr << "ERROR: Failed to write " << summaryPath << "\n";
        return 1;
    }
    std::cout << "Done! Outputs written to: " << args.outputPrefix << "\n";
    
    return 0;
}
