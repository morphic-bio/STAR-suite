/**
 * @file star_feature_call.cpp
 * @brief STAR-suite pipeline entry point for feature barcode extraction and calling
 * 
 * This tool provides end-to-end perturb-seq processing:
 *   1. Feature extraction: FASTQ → MEX (via pf_api)
 *   2. Feature calling: MEX → calls (via call_features)
 * 
 * Supports CR9-compatible output layout with --compat-perturb mode.
 */

#include <cstdio>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <vector>
#include <sys/stat.h>
#include <sys/types.h>
#include <getopt.h>

// C APIs from process_features
extern "C" {
#include "../../features/process_features/include/pf_api.h"
#include "../../features/process_features/include/call_features.h"
#include "../../features/process_features/include/mex_10x.h"
}

// ============================================================================
// Configuration
// ============================================================================

struct Config {
    // Mode flags
    bool extract_mode = true;        // Run FASTQ → MEX extraction
    bool call_mode = true;           // Run MEX → calls
    bool compat_perturb = false;     // CR9-compatible output layout
    bool gmm_mode = true;            // Use GMM calling (vs ratio test)
    std::string guide_caller = "auto"; // auto|dominant|gmm|ambient-fdr|both
    
    // Input paths
    std::string feature_ref;         // Feature reference CSV
    std::string whitelist;           // Barcode whitelist
    std::string filtered_barcodes;   // Filtered barcodes (cells)
    std::string fastq_dir;           // FASTQ input directory
    std::string mex_dir;             // MEX input (for call-only mode)
    std::string raw_mex_dir;         // Raw MEX input for ambient-FDR
    
    // Output
    std::string output_dir;          // Output directory
    
    // Feature extraction params
    int barcode_length = 16;
    int umi_length = 12;
    pf_umi_policy umi_policy = {PF_UMI_CONNECTED, 0};
    bool exact_guide_anchor = false;
    pf_namespace_t source_namespace = PF_NS_UNKNOWN;
    pf_namespace_t target_namespace = PF_NS_UNKNOWN;
    bool soft_guide_matrix = false, fit_options = false;
    uint64_t fit_seed = 1;
    int fit_iterations = PF_GUIDE_ITERATIONS;
    std::string barcode_prior = "matched";
    double barcode_pseudocount = 1.0;
    int barcode_candidates = 3;
    bool barcode_options = false;
    int max_hamming = 2;
    int threads = 8;
    int consumer_threads = 1;
    int search_threads = 4;
    
    // GMM calling params
    int min_umi = 3;
    double guide_fdr = 0.01;
    int guide_fdr_min_umi = 1;
    bool guide_fdr_emit_qvalues = true;
    
    // Ratio test params (for non-GMM mode)
    int min_counts = 2;
    double dominance_fraction = 0.8;
    int dominance_margin = 1;
    
    // EmptyDrops control
    bool skip_emptydrops = false;
    int emptydrops_expected_cells = 0;
    bool emptydrops_use_fdr = false;
};

// ============================================================================
// Utility Functions
// ============================================================================

static int mkdir_p(const char *path) {
    char tmp[4096];
    char *p = nullptr;
    size_t len;
    
    snprintf(tmp, sizeof(tmp), "%s", path);
    len = strlen(tmp);
    if (tmp[len - 1] == '/') {
        tmp[len - 1] = 0;
    }
    
    for (p = tmp + 1; *p; p++) {
        if (*p == '/') {
            *p = 0;
            mkdir(tmp, 0755);
            *p = '/';
        }
    }
    return mkdir(tmp, 0755);
}

static void print_usage(const char *prog) {
    fprintf(stderr, "Usage: %s [options]\n\n", prog);
    fprintf(stderr, "STAR-suite Feature Barcode Processing Tool\n\n");
    fprintf(stderr, "Modes:\n");
    fprintf(stderr, "  Full pipeline (FASTQ → MEX → Calls):\n");
    fprintf(stderr, "    %s --feature-ref REF --whitelist WL --fastq-dir DIR --output-dir OUT\n\n", prog);
    fprintf(stderr, "  Call-only (MEX → Calls):\n");
    fprintf(stderr, "    %s --call-only --mex-dir DIR --output-dir OUT\n\n", prog);
    fprintf(stderr, "Options:\n");
    fprintf(stderr, "  Input:\n");
    fprintf(stderr, "    --feature-ref FILE      Feature reference CSV (required for extraction)\n");
    fprintf(stderr, "    --whitelist FILE        Barcode whitelist (required for extraction)\n");
    fprintf(stderr, "    --filtered-barcodes FILE  Filtered barcodes/cells (recommended)\n");
    fprintf(stderr, "    --fastq-dir DIR         FASTQ input directory\n");
    fprintf(stderr, "    --mex-dir DIR           MEX input directory (for --call-only)\n");
    fprintf(stderr, "    --raw-mex-dir DIR       Raw MEX for ambient-FDR guide calling\n");
    fprintf(stderr, "    --output-dir DIR        Output directory (required)\n");
    fprintf(stderr, "\n");
    fprintf(stderr, "  Mode:\n");
    fprintf(stderr, "    --call-only             Skip extraction, only run calling on MEX\n");
    fprintf(stderr, "    --extract-only          Skip calling, only run FASTQ → MEX extraction\n");
    fprintf(stderr, "    --compat-perturb        CR9-compatible output layout (crispr_analysis/)\n");
    fprintf(stderr, "    --ratio-test            Use ratio test instead of GMM for calling\n");
    fprintf(stderr, "    --guide-caller MODE     Guide caller: auto|gmm|ambient-fdr|both|dominant (default: auto)\n");
    fprintf(stderr, "\n");
    fprintf(stderr, "  Extraction parameters:\n");
    fprintf(stderr, "    --barcode-length N      Barcode length (default: 16)\n");
    fprintf(stderr, "    --umi-dedup MODE       Feature UMI correction, connected (default), legacy, unique, corroborated, quality, quality-drop or weighted\n");
    fprintf(stderr, "                           Minimum reads per group: 2 for connected/legacy, 1 for unique/corroborated/quality/quality-drop/weighted\n");
    fprintf(stderr, "                           --compat-perturb includes single reads in every mode\n");
    fprintf(stderr, "    --umi-seed N           Seed for quality or weighted draws (default 0)\n");
    fprintf(stderr, "    --guide-anchor MODE    Scan flanks before guide Hamming matching with exact (default auto)\n");
    fprintf(stderr, "      --source-namespace TRU|NXT   Namespace of the filtered barcodes\n");
    fprintf(stderr, "      --target-namespace TRU|NXT   Namespace of the assignment output\n");
    fprintf(stderr, "      --soft-guide-matrix          Fit called guide cells in filtered/soft (off by default)\n");
    fprintf(stderr, "      --guide-fit-seed N           Unsigned fit seed (default 1)\n");
    fprintf(stderr, "      --guide-fit-iterations N     Fit iterations (default 50)\n");
    fprintf(stderr, "    --barcode-prior MODE   matched (default) or exact, before feature matching\n");
    fprintf(stderr, "    --barcode-pseudocount N  Nonnegative support per candidate (default 1)\n");
    fprintf(stderr, "    --max-barcode-mismatches N  Candidate limit at one substitution (default 3)\n");
    fprintf(stderr, "    --umi-length N          UMI length (default: 12)\n");
    fprintf(stderr, "    --max-hamming N         Max Hamming distance for matching (default: 2)\n");
    fprintf(stderr, "    --threads N             Number of threads (default: 8)\n");
    fprintf(stderr, "    --consumer-threads N    Consumer threads per sample (default: 1)\n");
    fprintf(stderr, "    --search-threads N      Search threads per consumer (default: 4)\n");
    fprintf(stderr, "\n");
    fprintf(stderr, "  EmptyDrops options:\n");
    fprintf(stderr, "    --skip-empty-drops      Skip EmptyDrops cell calling\n");
    fprintf(stderr, "    --emptydrops-expected-cells N  Expected number of cells (default: auto)\n");
    fprintf(stderr, "    --emptydrops-use-fdr    Use FDR gate for tail rescue (default: raw p-value)\n");
    fprintf(stderr, "\n");
    fprintf(stderr, "\n");
    fprintf(stderr, "  GMM calling parameters:\n");
    fprintf(stderr, "    --min-umi N             Minimum UMI threshold (default: 3)\n");
    fprintf(stderr, "    --guide-fdr F           Ambient-FDR default threshold (default: 0.01)\n");
    fprintf(stderr, "    --guide-fdr-min-umi N   Ambient-FDR minimum UMI count for calls (default: 1)\n");
    fprintf(stderr, "    --guide-fdr-emit-qvalues MODE  sparse|none (default: sparse)\n");
    fprintf(stderr, "\n");
    fprintf(stderr, "  Ratio test parameters:\n");
    fprintf(stderr, "    --min-counts N          Minimum counts threshold (default: 2)\n");
    fprintf(stderr, "    --dominance-fraction F  Required fraction for dominant (default: 0.8)\n");
    fprintf(stderr, "    --dominance-margin N    Required margin over second-best (default: 1)\n");
    fprintf(stderr, "\n");
    fprintf(stderr, "  Other:\n");
    fprintf(stderr, "    --help                  Show this help message\n");
    fprintf(stderr, "    --version               Show version\n");
}

// ============================================================================
// Feature Extraction (FASTQ → MEX)
// ============================================================================

static int run_extraction(const Config &cfg) {
    fprintf(stderr, "\n=== Feature Extraction (FASTQ → MEX) ===\n");
    
    // Create config
    pf_config *pf_cfg = pf_config_create();
    if (!pf_cfg) {
        fprintf(stderr, "Error: Failed to create pf_config\n");
        return -1;
    }
    
    if (pf_config_set_barcode_prior(pf_cfg, cfg.barcode_prior.c_str(), cfg.barcode_pseudocount)) {
        pf_config_destroy(pf_cfg);
        return -1;
    }
    pf_config_set_max_barcode_mismatches(pf_cfg, cfg.barcode_candidates);
    pf_config_set_barcode_length(pf_cfg, cfg.barcode_length);
    pf_config_set_umi_length(pf_cfg, cfg.umi_length);
    if (pf_config_set_umi_dedup(pf_cfg, cfg.umi_policy.mode, cfg.umi_policy.seed)) {
        pf_config_destroy(pf_cfg);
        return -1;
    }
    pf_config_set_exact_guide_anchor(pf_cfg, cfg.exact_guide_anchor);
    pf_config_set_source_namespace(pf_cfg, cfg.source_namespace);
    pf_config_set_target_namespace(pf_cfg, cfg.target_namespace);
    pf_config_set_soft_guide_matrix(pf_cfg, cfg.soft_guide_matrix);
    if (pf_config_set_guide_fit(pf_cfg, cfg.fit_seed, cfg.fit_iterations)) {
        pf_config_destroy(pf_cfg);
        return -1;
    }
    if (cfg.exact_guide_anchor) fprintf(stderr, "guideAnchor=exact guideAnchorRule=anchor_first_hamming_v1\n");
    pf_config_set_max_hamming_distance(pf_cfg, cfg.max_hamming);
    pf_config_set_threads(pf_cfg, cfg.threads);
    pf_config_set_consumer_threads(pf_cfg, cfg.consumer_threads);
    pf_config_set_search_threads(pf_cfg, cfg.search_threads);
    
    // EmptyDrops control
    pf_config_set_skip_emptydrops(pf_cfg, cfg.skip_emptydrops ? 1 : 0);
    pf_config_set_expected_cells(pf_cfg, cfg.emptydrops_expected_cells);
    pf_config_set_emptydrops_use_fdr(pf_cfg, cfg.emptydrops_use_fdr ? 1 : 0);
    
    // In compat mode, EmptyDrops failure is fatal by default (unless skipped)
    if (cfg.compat_perturb && !cfg.skip_emptydrops) {
        pf_config_set_emptydrops_failure_fatal(pf_cfg, 1);
    }
    if (cfg.compat_perturb) {
        pf_config_set_use_feature_anchor_search(pf_cfg, 1);
        pf_config_set_require_feature_anchor_match(pf_cfg, 1);
        pf_config_set_feature_mode_bootstrap_reads(pf_cfg, 100000);
        /* Inclusive counting in compat mode: allow single-read UMIs. */
        pf_config_set_min_counts(pf_cfg, 0);
    }
    
    // Initialize context
    pf_context *ctx = pf_init(pf_cfg);
    pf_config_destroy(pf_cfg);
    
    if (!ctx) {
        fprintf(stderr, "Error: Failed to initialize pf_context\n");
        return -1;
    }
    
    // Load references
    fprintf(stderr, "Loading feature reference: %s\n", cfg.feature_ref.c_str());
    if (pf_load_feature_ref(ctx, cfg.feature_ref.c_str()) != PF_OK) {
        fprintf(stderr, "Error: Failed to load feature reference: %s\n", pf_get_error(ctx));
        pf_destroy(ctx);
        return -1;
    }
    fprintf(stderr, "  Loaded %d features\n", pf_get_num_features(ctx));
    
    fprintf(stderr, "Loading whitelist: %s\n", cfg.whitelist.c_str());
    if (pf_load_whitelist(ctx, cfg.whitelist.c_str()) != PF_OK) {
        fprintf(stderr, "Error: Failed to load whitelist: %s\n", pf_get_error(ctx));
        pf_destroy(ctx);
        return -1;
    }
    
    if (!cfg.filtered_barcodes.empty()) {
        fprintf(stderr, "Loading filtered barcodes: %s\n", cfg.filtered_barcodes.c_str());
        if (pf_load_filtered_barcodes(ctx, cfg.filtered_barcodes.c_str()) != PF_OK) {
            fprintf(stderr, "%s: Failed to load filtered barcodes: %s\n",
                    cfg.soft_guide_matrix ? "Error" : "Warning", pf_get_error(ctx));
            if (cfg.soft_guide_matrix) { pf_destroy(ctx); return -1; }
        }
    }
    
    // Process FASTQs
    fprintf(stderr, "Processing FASTQs from: %s\n", cfg.fastq_dir.c_str());
    fprintf(stderr, "Output directory: %s\n", cfg.output_dir.c_str());
    
    pf_stats stats = {};
    pf_error err = pf_process_fastq_dir(ctx, cfg.fastq_dir.c_str(), cfg.output_dir.c_str(), &stats);
    
    if (err != PF_OK) {
        fprintf(stderr, "Error: Failed to process FASTQs: %s\n", pf_get_error(ctx));
        pf_destroy(ctx);
        return -1;
    }
    
    // Print stats
    fprintf(stderr, "\nExtraction Statistics:\n");
    fprintf(stderr, "  Total reads:        %zu\n", stats.total_reads);
    fprintf(stderr, "  Matched reads:      %zu (%.1f%%)\n", 
            stats.matched_reads, 100.0 * stats.matched_reads / (stats.total_reads > 0 ? stats.total_reads : 1));
    fprintf(stderr, "  Total barcodes:     %zu\n", stats.total_barcodes);
    fprintf(stderr, "  Whitelisted:        %zu\n", stats.whitelisted_barcodes);
    fprintf(stderr, "  Deduped counts:     %zu\n", stats.total_deduped_counts);
    fprintf(stderr, "  Processing time:    %.2f sec\n", stats.processing_time_sec);
    
    pf_destroy(ctx);
    return 0;
}

// ============================================================================
// Feature Calling (MEX → Calls)
// ============================================================================

#include <dirent.h>

// Check if a directory contains MEX files (matrix.mtx or matrix.mtx.gz)
static bool has_mex_files(const std::string &dir) {
    std::string mtx_path = dir + "/matrix.mtx";
    std::string mtx_gz_path = dir + "/matrix.mtx.gz";
    struct stat st;
    return (stat(mtx_path.c_str(), &st) == 0) || (stat(mtx_gz_path.c_str(), &st) == 0);
}

// Check if a directory contains 10x-style MEX files (barcodes/features + matrix)
static bool has_tenx_mex_files(const std::string &dir) {
    struct stat st;
    std::string bc = dir + "/barcodes.tsv";
    std::string bc_gz = dir + "/barcodes.tsv.gz";
    std::string feat = dir + "/features.tsv";
    std::string feat_gz = dir + "/features.tsv.gz";
    std::string mtx = dir + "/matrix.mtx";
    std::string mtx_gz = dir + "/matrix.mtx.gz";

    bool has_bc = (stat(bc.c_str(), &st) == 0) || (stat(bc_gz.c_str(), &st) == 0);
    bool has_feat = (stat(feat.c_str(), &st) == 0) || (stat(feat_gz.c_str(), &st) == 0);
    bool has_mtx = (stat(mtx.c_str(), &st) == 0) || (stat(mtx_gz.c_str(), &st) == 0);

    return has_bc && has_feat && has_mtx;
}

// Find sample subdirectories that contain MEX files
// When prefer_filtered=true (for CR9 compat), prefer <sample>/filtered/ over <sample>/
static std::vector<std::string> find_sample_dirs(const std::string &base_dir, bool prefer_filtered) {
    std::vector<std::string> sample_dirs;
    
    // First check if base_dir itself has MEX files (direct MEX input)
    if (has_mex_files(base_dir)) {
        sample_dirs.push_back(base_dir);
        return sample_dirs;
    }
    
    // Otherwise, scan for subdirectories with MEX files
    DIR *dir = opendir(base_dir.c_str());
    if (!dir) {
        return sample_dirs;
    }
    
    struct dirent *entry;
    while ((entry = readdir(dir)) != NULL) {
        if (entry->d_name[0] == '.') continue;  // Skip hidden and . / ..
        if (strcmp(entry->d_name, "filtered") == 0) continue;  // Skip 'filtered' at top level
        
        std::string subdir = base_dir + "/" + entry->d_name;
        struct stat st;
        if (stat(subdir.c_str(), &st) == 0 && S_ISDIR(st.st_mode)) {
            // For CR9 compat mode, prefer filtered/ subdirectory if it exists
            std::string filtered_subdir = subdir + "/filtered";
            if (prefer_filtered && has_mex_files(filtered_subdir)) {
                sample_dirs.push_back(filtered_subdir);
            } else if (has_mex_files(subdir)) {
                sample_dirs.push_back(subdir);
            }
        }
    }
    closedir(dir);
    
    return sample_dirs;
}

static bool guide_runs_gmm(const Config &cfg) {
    return cfg.guide_caller == "auto" || cfg.guide_caller == "gmm" || cfg.guide_caller == "both";
}

static bool guide_runs_ambient_fdr(const Config &cfg, bool raw_available) {
    return cfg.guide_caller == "ambient-fdr" || cfg.guide_caller == "both" ||
           (cfg.guide_caller == "auto" && raw_available);
}

static bool guide_runs_dominant(const Config &cfg) {
    return cfg.guide_caller == "dominant";
}

// Run calling on a single MEX directory
static int run_calling_on_mex(const std::string &mex_dir, const std::string &call_output_dir,
                               const std::string &raw_mex_dir, const Config &cfg) {
    fprintf(stderr, "  MEX directory: %s\n", mex_dir.c_str());
    fprintf(stderr, "  Output directory: %s\n", call_output_dir.c_str());
    
    mkdir_p(call_output_dir.c_str());
    
    int ret = 0;
    const bool ambient = guide_runs_ambient_fdr(cfg, !raw_mex_dir.empty());
    std::unique_ptr<cf_gmm_config, decltype(&cf_gmm_config_destroy)> gmm(
        guide_runs_gmm(cfg) ? cf_gmm_config_create() : nullptr, cf_gmm_config_destroy);
    if (guide_runs_gmm(cfg)) {
        if (!gmm) {
            fprintf(stderr, "Error: Failed to create GMM config\n");
            return -1;
        }
        gmm->min_umi_threshold = cfg.min_umi;
        if (!ambient) return cf_process_mex_dir_gmm(mex_dir.c_str(), call_output_dir.c_str(), gmm.get());
    }

    if (guide_runs_dominant(cfg)) {
        cf_config *ratio_cfg = cf_config_create();
        if (!ratio_cfg) {
            fprintf(stderr, "Error: Failed to create ratio config\n");
            return -1;
        }
        ratio_cfg->min_deduped_counts = cfg.min_counts;
        ratio_cfg->dominance_fraction = cfg.dominance_fraction;
        ratio_cfg->dominance_margin = cfg.dominance_margin;
        
        ret = cf_process_mex_dir(mex_dir.c_str(), call_output_dir.c_str(), ratio_cfg);
        cf_config_destroy(ratio_cfg);
        if (ret != 0) return ret;
    }

    if (ambient) {
        if (raw_mex_dir.empty()) {
            fprintf(stderr, "Error: raw MEX directory is required for ambient-FDR guide calling\n");
            return -1;
        }
        cf_ambient_fdr_config *ambient_cfg = cf_ambient_fdr_config_create();
        if (!ambient_cfg) {
            fprintf(stderr, "Error: Failed to create ambient-FDR config\n");
            return -1;
        }
        ambient_cfg->fdr_threshold = cfg.guide_fdr;
        ambient_cfg->min_umi = cfg.guide_fdr_min_umi;
        ambient_cfg->emit_sparse_qvalues = cfg.guide_fdr_emit_qvalues ? 1 : 0;

        std::string ambient_output_dir = call_output_dir;
        if (cfg.compat_perturb || guide_runs_gmm(cfg)) {
            ambient_output_dir = call_output_dir + "/ambient_fdr";
        }
        fprintf(stderr, "  Raw MEX directory: %s\n", raw_mex_dir.c_str());
        fprintf(stderr, "  Ambient-FDR output: %s\n", ambient_output_dir.c_str());
        if (gmm) {
            ret = cf_process_mex_dir_both(raw_mex_dir.c_str(), mex_dir.c_str(), call_output_dir.c_str(),
                                          gmm.get(), ambient_cfg);
        } else {
            ret = cf_process_mex_dir_ambient_fdr(raw_mex_dir.c_str(), mex_dir.c_str(),
                                                 ambient_output_dir.c_str(), ambient_cfg);
        }
        cf_ambient_fdr_config_destroy(ambient_cfg);
    }
    
    return ret;
}

static int run_calling(const Config &cfg) {
    fprintf(stderr, "\n=== Feature Calling (MEX → Calls) ===\n");
    
    // Determine base MEX directory
    std::string base_mex_dir = cfg.mex_dir;
    if (base_mex_dir.empty()) {
        // Use output from extraction - MEX files are in output_dir/<sample>/
        base_mex_dir = cfg.output_dir;
    }
    
    fprintf(stderr, "Calling mode: %s\n", cfg.guide_caller.c_str());
    if (guide_runs_gmm(cfg)) {
        fprintf(stderr, "  min_umi: %d\n", cfg.min_umi);
    }
    if (guide_runs_dominant(cfg)) {
        fprintf(stderr, "  min_counts: %d\n", cfg.min_counts);
        fprintf(stderr, "  dominance_fraction: %.2f\n", cfg.dominance_fraction);
        fprintf(stderr, "  dominance_margin: %d\n", cfg.dominance_margin);
    }
    if (guide_runs_ambient_fdr(cfg, true)) {
        fprintf(stderr, "  guide_fdr: %.6g\n", cfg.guide_fdr);
        fprintf(stderr, "  guide_fdr_min_umi: %d\n", cfg.guide_fdr_min_umi);
        fprintf(stderr, "  guide_fdr_emit_qvalues: %s\n", cfg.guide_fdr_emit_qvalues ? "sparse" : "none");
    }
    
    // Find sample directories containing MEX files
    // In compat-perturb mode, prefer filtered/ subdirectories (extraction writes filtered MEX there)
    std::vector<std::string> sample_dirs = find_sample_dirs(base_mex_dir, cfg.compat_perturb);
    
    if (sample_dirs.empty()) {
        fprintf(stderr, "Error: No MEX files found in %s or its subdirectories\n", base_mex_dir.c_str());
        fprintf(stderr, "  Expected matrix.mtx (or matrix.mtx.gz) in the directory or sample subdirectories.\n");
        return -1;
    }
    
    fprintf(stderr, "Found %zu sample(s) with MEX files\n", sample_dirs.size());
    
    int total_failures = 0;
    for (const auto &mex_dir : sample_dirs) {
        // Derive sample directory (strip trailing /filtered for compat runs)
        std::string sample_dir = mex_dir;
        if (cfg.compat_perturb) {
            const std::string filtered_suffix = "/filtered";
            if (sample_dir.size() > filtered_suffix.size() &&
                sample_dir.compare(sample_dir.size() - filtered_suffix.size(),
                                   filtered_suffix.size(), filtered_suffix) == 0) {
                sample_dir.erase(sample_dir.size() - filtered_suffix.size());
            }
        }

        // Extract sample name from sample directory path
        std::string sample_name;
        size_t last_slash = sample_dir.rfind('/');
        if (last_slash != std::string::npos && last_slash < sample_dir.length() - 1) {
            sample_name = sample_dir.substr(last_slash + 1);
        } else {
            sample_name = "sample";
        }
        
        fprintf(stderr, "\nProcessing sample: %s\n", sample_name.c_str());
        
        // Determine output directory for this sample's calls
        std::string call_output_dir;
        if (cfg.compat_perturb) {
            // CR9 layout: output_dir/<sample>/crispr_analysis/
            // If mex_dir == base_mex_dir (direct MEX input), use output_dir/crispr_analysis/
            if (sample_dirs.size() == 1 && mex_dir == base_mex_dir) {
                call_output_dir = cfg.output_dir + "/crispr_analysis";
            } else {
                // For multi-sample or extracted output, put crispr_analysis under the sample dir
                call_output_dir = sample_dir + "/crispr_analysis";
            }
        } else {
            // Non-compat mode: output_dir/<sample>/
            if (sample_dirs.size() == 1 && mex_dir == base_mex_dir) {
                call_output_dir = cfg.output_dir;
            } else {
                call_output_dir = mex_dir;
            }
        }

        std::string mex_dir_for_call = mex_dir;
        if (cfg.compat_perturb) {
            if (has_tenx_mex_files(mex_dir)) {
                mex_dir_for_call = mex_dir;
            } else {
                std::string tenx_dir = sample_dir + "/sample_filtered_feature_bc_matrix";
                if (pf_write_mex_10x(mex_dir.c_str(),
                                     tenx_dir.c_str(),
                                     "CRISPR Guide Capture",
                                     1) != 0) {
                    fprintf(stderr, "Warning: Failed to write 10x MEX in %s; using raw MEX\n", tenx_dir.c_str());
                } else {
                    mex_dir_for_call = tenx_dir;
                }
            }
        }

        std::string raw_mex_dir_for_call = cfg.raw_mex_dir;
        if (raw_mex_dir_for_call.empty()) {
            if (cfg.guide_caller == "auto" && cfg.compat_perturb && sample_dir != mex_dir) {
                raw_mex_dir_for_call = sample_dir;
            } else if (cfg.guide_caller != "auto" && guide_runs_ambient_fdr(cfg, true)) {
                if (cfg.compat_perturb && sample_dir != mex_dir) {
                    raw_mex_dir_for_call = sample_dir;
                } else {
                    raw_mex_dir_for_call = base_mex_dir;
                }
            }
        }
        int ret = run_calling_on_mex(mex_dir_for_call, call_output_dir, raw_mex_dir_for_call, cfg);
        if (ret != 0) {
            fprintf(stderr, "Warning: Feature calling failed for sample %s\n", sample_name.c_str());
            total_failures++;
        }
    }
    
    if (total_failures > 0) {
        fprintf(stderr, "\nFeature calling completed with %d failure(s)\n", total_failures);
        return -1;
    }
    
    fprintf(stderr, "\nFeature calling complete for all %zu sample(s).\n", sample_dirs.size());
    return 0;
}

// ============================================================================
// Main
// ============================================================================

int main(int argc, char *argv[]) {
    Config cfg;
    
    static struct option long_options[] = {
        {"feature-ref",         required_argument, 0, 'f'},
        {"whitelist",           required_argument, 0, 'w'},
        {"filtered-barcodes",   required_argument, 0, 'b'},
        {"fastq-dir",           required_argument, 0, 'q'},
        {"mex-dir",             required_argument, 0, 'm'},
        {"raw-mex-dir",         required_argument, 0, 1013},
        {"output-dir",          required_argument, 0, 'o'},
        {"call-only",           no_argument,       0, 'C'},
        {"extract-only",        no_argument,       0, 'E'},
        {"compat-perturb",      no_argument,       0, 'P'},
        {"ratio-test",          no_argument,       0, 'R'},
        {"guide-caller",        required_argument, 0, 1014},
        {"barcode-length",      required_argument, 0, 1001},
        {"umi-dedup",           required_argument, 0, 1018},
        {"umi-seed",            required_argument, 0, 1023},
        {"guide-anchor",        required_argument, 0, 1019},
        {"soft-guide-matrix",   no_argument,       0, 1024},
        {"source-namespace", required_argument, 0, 1103},
        {"target-namespace", required_argument, 0, 1104},
        {"guide-fit-seed", required_argument, 0, 1101},
        {"guide-fit-iterations", required_argument, 0, 1102},
        {"barcode-prior",       required_argument, 0, 1020},
        {"barcode-pseudocount", required_argument, 0, 1021},
        {"max-barcode-mismatches", required_argument, 0, 1022},
        {"umi-length",          required_argument, 0, 1002},
        {"max-hamming",         required_argument, 0, 1003},
        {"threads",             required_argument, 0, 't'},
        {"consumer-threads",    required_argument, 0, 1011},
        {"search-threads",      required_argument, 0, 1012},
        {"min-umi",             required_argument, 0, 1004},
        {"guide-fdr",           required_argument, 0, 1015},
        {"guide-fdr-min-umi",   required_argument, 0, 1016},
        {"guide-fdr-emit-qvalues", required_argument, 0, 1017},
        {"min-counts",          required_argument, 0, 1005},
        {"dominance-fraction",  required_argument, 0, 1006},
        {"dominance-margin",    required_argument, 0, 1007},
        {"skip-empty-drops",    no_argument,       0, 1008},
        {"emptydrops-expected-cells", required_argument, 0, 1009},
        {"emptydrops-use-fdr",  no_argument,       0, 1010},
        {"help",                no_argument,       0, 'h'},
        {"version",             no_argument,       0, 'v'},
        {0, 0, 0, 0}
    };
    
    int opt;
    int option_index = 0;
    while ((opt = getopt_long(argc, argv, "f:w:b:q:m:o:t:CEPRhv", long_options, &option_index)) != -1) {
        switch (opt) {
            case 'f': cfg.feature_ref = optarg; break;
            case 'w': cfg.whitelist = optarg; break;
            case 'b': cfg.filtered_barcodes = optarg; break;
            case 'q': cfg.fastq_dir = optarg; break;
            case 'm': cfg.mex_dir = optarg; break;
            case 1013: cfg.raw_mex_dir = optarg; break;
            case 'o': cfg.output_dir = optarg; break;
            case 'C': cfg.extract_mode = false; cfg.call_mode = true; break;
            case 'E': cfg.extract_mode = true; cfg.call_mode = false; break;
            case 'P': cfg.compat_perturb = true; break;
            case 'R': cfg.gmm_mode = false; cfg.guide_caller = "dominant"; break;
            case 't': cfg.threads = atoi(optarg); break;
            case 1011: cfg.consumer_threads = atoi(optarg); break;
            case 1012: cfg.search_threads = atoi(optarg); break;
            case 1014:
                if (strcmp(optarg, "auto") == 0 ||
                    strcmp(optarg, "gmm") == 0 ||
                    strcmp(optarg, "ambient-fdr") == 0 ||
                    strcmp(optarg, "both") == 0 ||
                    strcmp(optarg, "dominant") == 0) {
                    cfg.guide_caller = optarg;
                    cfg.gmm_mode = (cfg.guide_caller == "auto" ||
                                    cfg.guide_caller == "gmm" ||
                                    cfg.guide_caller == "both");
                } else {
                    fprintf(stderr, "Error: --guide-caller must be auto, gmm, ambient-fdr, both, or dominant\n");
                    return 1;
                }
                break;
            case 1001: cfg.barcode_length = atoi(optarg); break;
            case 1020:
                cfg.barcode_options = true;
                cfg.barcode_prior = optarg;
                if (cfg.barcode_prior != "matched" && cfg.barcode_prior != "exact") {
                    fprintf(stderr, "--barcode-prior must be matched or exact\n");
                    return 1;
                }
                break;
            case 1021: {
                cfg.barcode_options = true;
                char *end;
                errno = 0;
                cfg.barcode_pseudocount = strtod(optarg, &end);
                if (end == optarg || *end || errno || !std::isfinite(cfg.barcode_pseudocount) || cfg.barcode_pseudocount < 0) {
                    fprintf(stderr, "--barcode-pseudocount must be finite and nonnegative\n");
                    return 1;
                }
                break;
            }
            case 1022: {
                cfg.barcode_options = true;
                char *end;
                long value = strtol(optarg, &end, 10);
                if (end == optarg || *end || value < 0 || value > 48) {
                    fprintf(stderr, "--max-barcode-mismatches must be between 0 and 48\n");
                    return 1;
                }
                cfg.barcode_candidates = (int)value;
                break;
            }
            case 1019:
                if (!strcmp(optarg, "exact")) cfg.exact_guide_anchor = true;
                else if (!strcmp(optarg, "auto")) cfg.exact_guide_anchor = false;
                else { fprintf(stderr, "--guide-anchor must be auto or exact\n"); return 1; }
                break;
            case 1103:
            case 1104: {
                pf_namespace_t ns = pf_namespace_from_string(optarg);
                if (ns != PF_NS_NXT && ns != PF_NS_TRU) {
                    fprintf(stderr, "Barcode namespace must be TRU or NXT\n");
                    return 1;
                }
                if (opt == 1103) cfg.source_namespace = ns;
                else cfg.target_namespace = ns;
                break;
            }
            case 1101:
                cfg.fit_options = true;
                if (pf_parse_umi_seed(optarg, &cfg.fit_seed)) {
                    fprintf(stderr, "Invalid guide fit seed\n"); return 1;
                }
                break;
            case 1102: {
                cfg.fit_options = true;
                uint64_t n;
                if (pf_parse_umi_seed(optarg, &n) || !n || n > 100000) {
                    fprintf(stderr, "Guide fit iterations must be in [1, 100000]\n"); return 1;
                }
                cfg.fit_iterations = (int)n;
                break;
            }
            case 1024:
                cfg.soft_guide_matrix = true;
                break;
            case 1018:
                if (pf_parse_umi_mode(optarg, &cfg.umi_policy.mode)) {
                    fprintf(stderr, "--umi-dedup must be connected, legacy, unique, corroborated, quality, quality-drop or weighted\n");
                    return 1;
                }
                break;
            case 1023:
                if (pf_parse_umi_seed(optarg, &cfg.umi_policy.seed)) {
                    fprintf(stderr, "--umi-seed requires an unsigned 64-bit decimal integer\n");
                    return 1;
                }
                break;
            case 1002: cfg.umi_length = atoi(optarg); break;
            case 1003: cfg.max_hamming = atoi(optarg); break;
            case 1004: cfg.min_umi = atoi(optarg); break;
            case 1015: cfg.guide_fdr = atof(optarg); break;
            case 1016: cfg.guide_fdr_min_umi = atoi(optarg); break;
            case 1017:
                if (strcmp(optarg, "sparse") == 0) {
                    cfg.guide_fdr_emit_qvalues = true;
                } else if (strcmp(optarg, "none") == 0) {
                    cfg.guide_fdr_emit_qvalues = false;
                } else {
                    fprintf(stderr, "Error: --guide-fdr-emit-qvalues must be sparse or none\n");
                    return 1;
                }
                break;
            case 1005: cfg.min_counts = atoi(optarg); break;
            case 1006: cfg.dominance_fraction = atof(optarg); break;
            case 1007: cfg.dominance_margin = atoi(optarg); break;
            case 1008: cfg.skip_emptydrops = true; break;
            case 1009: cfg.emptydrops_expected_cells = atoi(optarg); break;
            case 1010: cfg.emptydrops_use_fdr = true; break;
            case 'v':
                printf("star_feature_call version 1.0.3\n");
                printf("Part of STAR-suite\n");
                return 0;
            case 'h':
            default:
                print_usage(argv[0]);
                return (opt == 'h') ? 0 : 1;
        }
    }
    
    // Validate required arguments
    if (!pf_umi_uses_seed(cfg.umi_policy.mode) && cfg.umi_policy.seed) {
        fprintf(stderr, "--umi-seed requires --umi-dedup weighted or quality\n");
        return 1;
    }
    if (!cfg.extract_mode && pf_umi_uses_raw(cfg.umi_policy.mode)) {
        fprintf(stderr, "--umi-dedup %s requires extraction\n", pf_umi_name(cfg.umi_policy.mode));
        return 1;
    }
    if (!cfg.extract_mode && cfg.barcode_options) {
        fprintf(stderr, "Barcode rescue options require read extraction\n");
        return 1;
    }
    if (cfg.fit_options && !cfg.soft_guide_matrix) {
        fprintf(stderr, "Guide fit options require --soft-guide-matrix\n");
        return 1;
    }
    if (!cfg.extract_mode && cfg.soft_guide_matrix) {
        fprintf(stderr, "--soft-guide-matrix requires read extraction\n");
        return 1;
    }
    if (cfg.source_namespace != PF_NS_UNKNOWN || cfg.target_namespace != PF_NS_UNKNOWN ||
        cfg.soft_guide_matrix) {
        if (!cfg.extract_mode || cfg.filtered_barcodes.empty() ||
            cfg.source_namespace == PF_NS_UNKNOWN || cfg.target_namespace == PF_NS_UNKNOWN) {
            fprintf(stderr, "For filtered guide extraction specify --filtered-barcodes, "
                            "--source-namespace and --target-namespace together\n");
            return 1;
        }
    }
    if (!cfg.extract_mode && cfg.exact_guide_anchor) {
        fprintf(stderr, "--guide-anchor exact requires read extraction\n");
        return 1;
    }
    if (cfg.output_dir.empty()) {
        fprintf(stderr, "Error: --output-dir is required\n");
        print_usage(argv[0]);
        return 1;
    }
    
    if (cfg.extract_mode) {
        if (cfg.feature_ref.empty()) {
            fprintf(stderr, "Error: --feature-ref is required for extraction\n");
            print_usage(argv[0]);
            return 1;
        }
        if (cfg.whitelist.empty()) {
            fprintf(stderr, "Error: --whitelist is required for extraction\n");
            print_usage(argv[0]);
            return 1;
        }
        if (cfg.fastq_dir.empty()) {
            fprintf(stderr, "Error: --fastq-dir is required for extraction\n");
            print_usage(argv[0]);
            return 1;
        }
    }
    
    if (cfg.call_mode && !cfg.extract_mode && cfg.mex_dir.empty()) {
        fprintf(stderr, "Error: --mex-dir is required for --call-only mode\n");
        print_usage(argv[0]);
        return 1;
    }

    bool ambient_validation_raw_available = cfg.extract_mode || !cfg.raw_mex_dir.empty();
    if (cfg.call_mode && guide_runs_ambient_fdr(cfg, ambient_validation_raw_available)) {
        if (!(cfg.guide_fdr > 0.0 && cfg.guide_fdr <= 1.0)) {
            fprintf(stderr, "Error: --guide-fdr must satisfy 0 < FDR <= 1\n");
            return 1;
        }
        if (cfg.guide_fdr_min_umi < 1) {
            fprintf(stderr, "Error: --guide-fdr-min-umi must be >= 1\n");
            return 1;
        }
        if (!cfg.extract_mode && cfg.raw_mex_dir.empty()) {
            fprintf(stderr, "Error: --raw-mex-dir is required for ambient-FDR in --call-only mode\n");
            return 1;
        }
    }
    
    // Validate compat-perturb constraints
    if (cfg.compat_perturb) {
        // CR9 compat prefers GMM mode - ratio test outputs non-CR9 files
        if (guide_runs_dominant(cfg)) {
            fprintf(stderr, "Warning: --compat-perturb with --ratio-test\n");
            fprintf(stderr, "  CR9-compatible output normally uses GMM calling; results may diverge.\n");
        }

        // Require filtered barcodes for compat extraction unless explicitly skipping EmptyDrops
        if (cfg.extract_mode && cfg.filtered_barcodes.empty()) {
            if (cfg.skip_emptydrops) {
                fprintf(stderr, "Warning: --compat-perturb without --filtered-barcodes\n");
                fprintf(stderr, "  EmptyDrops is skipped; filtered outputs will be missing.\n");
                fprintf(stderr, "  Provide GEX-filtered barcodes to generate CR9-compatible filtered MEX.\n");
            } else {
                fprintf(stderr, "Error: --compat-perturb requires --filtered-barcodes for feature-only runs\n");
                fprintf(stderr, "  EmptyDrops should not be run on feature counts.\n");
                fprintf(stderr, "  Provide GEX-filtered barcodes (or use --skip-empty-drops to proceed without filtered output).\n");
                return 1;
            }
        }
    }
    
    // Create output directory
    mkdir_p(cfg.output_dir.c_str());
    
    // Print configuration
    fprintf(stderr, "=== star_feature_call ===\n");
    fprintf(stderr, "Mode: %s%s%s\n", 
            cfg.extract_mode ? "extract" : "",
            (cfg.extract_mode && cfg.call_mode) ? " + " : "",
            cfg.call_mode ? "call" : "");
    if (cfg.compat_perturb) {
        fprintf(stderr, "Output layout: CR9-compatible (crispr_analysis/)\n");
    }
    if (cfg.call_mode) {
        fprintf(stderr, "Calling mode: %s\n", cfg.guide_caller.c_str());
    }
    
    // Run extraction if requested
    if (cfg.extract_mode) {
        int ret = run_extraction(cfg);
        if (ret != 0) {
            return ret;
        }
    }
    
    // Run calling if requested
    if (cfg.call_mode) {
        int ret = run_calling(cfg);
        if (ret != 0) {
            return ret;
        }
    }
    
    fprintf(stderr, "\n=== Done ===\n");
    return 0;
}
