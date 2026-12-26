#include <errno.h>
#include <time.h>
#include "pf_bgzf_input.h"
#include "../include/common.h"
#include "../include/barcode_match.h"
#include "../include/globals.h"
#include "../include/prototypes.h"
#include "../include/utils.h"
#include "../include/memory.h"
#include "../include/io.h"
#include "../include/plot_histogram.h"
// EMfit.h removed - EM functionality no longer needed
#include "../include/heatmap.h"
#include "../include/pf_counts.h"
#include "../include/pf_umi_legacy.h"
#include "../include/pf_umi_rule.h"
#include "../include/pf_umi_weighted.h"
#include "../include/pf_umi_quality.h"
#include "../include/pf_soft_guides.h"
#include "../include/mex_writer.h"
#include "../include/barcode_filter.h"
#include "adt_mex.h"
#include "hash_demux.h"

//will  print if DEBUG is set or debug=1
//code for feature sequences stats

#ifndef PF_FASTQ_GZBUFFER_SIZE
#define PF_FASTQ_GZBUFFER_SIZE (1U << 20)
#endif

typedef struct {
    double wall;
    double coordinator_cpu;
} pf_phase_clock;

static pf_phase_clock pf_phase_now(void) {
    struct timespec wall, cpu;
    clock_gettime(CLOCK_MONOTONIC, &wall);
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &cpu);
    pf_phase_clock value = {wall.tv_sec + wall.tv_nsec * 1e-9,
                           cpu.tv_sec + cpu.tv_nsec * 1e-9};
    return value;
}

static pf_phase_clock pf_phase_report(const char *phase, const char *directory,
                                       pf_phase_clock start) {
    const pf_phase_clock end = pf_phase_now();
    // Coordinator CPU excludes MAP and worker threads, even inside STAR.
    // It is useful for serial merge/finalization; it is NOT read-worker CPU.
    fprintf(stderr, "[pf-phase] phase=%s wall_seconds=%.6f coordinator_cpu_seconds=%.6f monotonic_end=%.6f directory=%s\n",
            phase, end.wall - start.wall, end.coordinator_cpu - start.coordinator_cpu,
            end.wall, directory ? directory : "-");
    return end;
}

static gzFile open_fastq_gz_reader(const char *path, const char *role) {
    gzFile file = gzopen(path, "rb");
    if (file == NULL) {
        fprintf(stderr, "Error: Unable to open %s FASTQ file %s\n", role, path);
        exit(EXIT_FAILURE);
    }
#if defined(ZLIB_VERNUM) && ZLIB_VERNUM >= 0x1240
    (void)gzbuffer(file, PF_FASTQ_GZBUFFER_SIZE);
#endif
    return file;
}

static int pf_trace_rescue_inited = 0;
static int pf_trace_rescue_enabled = 0;
static const char *pf_trace_rescue_list = NULL;
static FILE *pf_trace_rescue_fp = NULL;

static int pf_trace_tiered_enabled(void) {
    static int initialized = 0;
    static int enabled = 0;
    if (!initialized) {
        const char *env = getenv("PF_TRACE_TIERED");
        enabled = (env && env[0] != '\0' && env[0] != '0');
        initialized = 1;
    }
    return enabled;
}
static int pf_trace_counts_inited = 0;
static int pf_trace_counts_enabled = 0;
static const char *pf_trace_counts_list = NULL;
static FILE *pf_trace_counts_fp = NULL;
static int pf_trace_dedup_inited = 0;
static int pf_trace_dedup_enabled = 0;
static const char *pf_trace_dedup_list = NULL;
static FILE *pf_trace_dedup_fp = NULL;
static int pf_trace_dedup_active = 0;
static const char *pf_trace_dedup_barcode = NULL;
static const char *pf_trace_dedup_umi = NULL;
static uint32_t pf_current_dedup_barcode_key = 0;
static int pf_trace_dedup_count_inited = 0;
static int pf_trace_dedup_count_enabled = 0;
static char pf_trace_dedup_count_bc1[64];
static char pf_trace_dedup_count_bc2[64];
static unsigned long long pf_trace_dedup_count1 = 0;
static unsigned long long pf_trace_dedup_count2 = 0;
static int pf_trace_reads_inited = 0;
static int pf_trace_reads_enabled = 0;
static const char *pf_trace_reads_list = NULL;
static FILE *pf_trace_reads_fp = NULL;
static int pf_trace_namespace_inited = 0;
static int pf_trace_namespace_enabled = 0;
static const char *pf_trace_namespace_list = NULL;
static FILE *pf_trace_namespace_fp = NULL;
static int pf_trace_anchor_inited = 0;
static int pf_trace_anchor_enabled = 0;
static const char *pf_trace_anchor_list = NULL;
static FILE *pf_trace_anchor_fp = NULL;
static int pf_trace_anchor_all = 0;
static unsigned long long pf_trace_anchor_max = 0;
static unsigned long long pf_trace_anchor_emitted = 0;

static int pf_lookup_strategy_inited = 0;
static pf_lookup_strategy_t pf_lookup_strategy = PF_STRATEGY_DEFAULT;

static pf_lookup_strategy_t pf_get_lookup_strategy(void) {
    if (!pf_lookup_strategy_inited) {
        const char *env = getenv("PF_LOOKUP_STRATEGY");
        if (env) {
            pf_lookup_strategy = (pf_lookup_strategy_t)atoi(env);
        }
        pf_lookup_strategy_inited = 1;
        if (pf_lookup_strategy != PF_STRATEGY_DEFAULT) {
            fprintf(stderr, "PF_LOOKUP_STRATEGY=%d\n", (int)pf_lookup_strategy);
        }
    }
    return pf_lookup_strategy;
}

static void process_feature_sequence_internal(char *sequence, feature_arrays *features,
                                              int maxHammingDistance, int nThreads,
                                              int feature_constant_offset,
                                              int max_feature_n,
                                              uint32_t *feature_index,
                                              int *hamming_distance,
                                              char *matching_sequence,
                                              uint16_t *match_position,
                                              statistics *stats,
                                              seq_hash_t *hot_d0);

static int accept_feature(char **lines, int maxN, uint32_t feature_index, uint16_t match_position,
                          data_structures *hashes, memory_pool_collection *pools, statistics *stats,
                          int barcode_constant_offset, const char *guide_q, unsigned guide_len);

#define BOOTSTRAP_REPLAY_INIT_CAP 4096

typedef struct {
    char *barcode_line;
    char *barcode_qual;
    char *feature_line;
    char *feature_line2;
    char *feature_qual[2];
} bootstrap_replay_entry_t;

typedef struct {
    bootstrap_replay_entry_t *entries;
    int count;
    int capacity;
} bootstrap_replay_buf_t;

static inline void bootstrap_replay_init(bootstrap_replay_buf_t *buf) {
    buf->entries = NULL;
    buf->count = 0;
    buf->capacity = 0;
}

static inline int bootstrap_replay_push(bootstrap_replay_buf_t *buf,
                                        const char *barcode_line,
                                        const char *barcode_qual,
                                        const char *feature_line,
                                        const char *feature_line2,
                                        const char *feature_q, const char *feature_q2) {
    if (buf->count >= buf->capacity) {
        int new_cap = buf->capacity == 0 ? BOOTSTRAP_REPLAY_INIT_CAP
                                         : buf->capacity * 2;
        bootstrap_replay_entry_t *tmp = realloc(
            buf->entries, (size_t)new_cap * sizeof(bootstrap_replay_entry_t));
        if (!tmp) {
            return -1;
        }
        buf->entries = tmp;
        buf->capacity = new_cap;
    }
    bootstrap_replay_entry_t *e = &buf->entries[buf->count++];
    e->barcode_line = strdup(barcode_line);
    e->barcode_qual = barcode_qual ? strdup(barcode_qual) : NULL;
    e->feature_line = strdup(feature_line);
    e->feature_line2 = feature_line2 ? strdup(feature_line2) : NULL;
    e->feature_qual[0] = feature_q ? strdup(feature_q) : NULL;
    e->feature_qual[1] = feature_q2 ? strdup(feature_q2) : NULL;
    if (!e->barcode_line || !e->feature_line ||
        (feature_q && !e->feature_qual[0]) || (feature_q2 && !e->feature_qual[1]) ||
        (barcode_qual && !e->barcode_qual) ||
        (feature_line2 && !e->feature_line2)) {
        free(e->feature_qual[0]);
        free(e->feature_qual[1]);
        free(e->barcode_line);
        free(e->barcode_qual);
        free(e->feature_line);
        free(e->feature_line2);
        e->barcode_line = NULL;
        e->barcode_qual = NULL;
        e->feature_line = NULL;
        e->feature_line2 = NULL;
        buf->count--;
        return -1;
    }
    return 0;
}

static inline void bootstrap_replay_free(bootstrap_replay_buf_t *buf) {
    for (int i = 0; i < buf->count; i++) {
        free(buf->entries[i].barcode_line);
        free(buf->entries[i].barcode_qual);
        free(buf->entries[i].feature_line);
        free(buf->entries[i].feature_line2);
        free(buf->entries[i].feature_qual[0]);
        free(buf->entries[i].feature_qual[1]);
    }
    free(buf->entries);
    buf->entries = NULL;
    buf->count = 0;
    buf->capacity = 0;
}

static inline void hot_d0_insert(seq_hash_t *hot, seq_key_mode_t mode,
                                 const char *seq, int slen, uint32_t feat1) {
    if (mode == SEQ_KEY_64) {
        if (!hot->h64) return;
        uint64_t ikey = seq_encode_64_fixed(seq, slen);
        int ret;
        khint_t k = kh_put(u64u32, hot->h64, ikey, &ret);
        if (ret > 0) kh_val(hot->h64, k) = feat1;
    } else {
        if (!hot->h128) return;
        seq128_t ikey = seq_encode_128_fixed(seq, slen);
        int ret;
        khint_t k = kh_put(seq128u32, hot->h128, ikey, &ret);
        if (ret > 0) kh_val(hot->h128, k) = feat1;
    }
}

static void feature_mode_record(int feature_index, int offset) {
    if (!feature_mode_hist || !feature_mode_offsets) {
        return;
    }
    if (__atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE) != 0) {
        return;
    }
    if (offset < 0 || offset >= feature_mode_max_offset) {
        return;
    }
    const int idx = (feature_index - 1) * feature_mode_max_offset + offset;
    __sync_fetch_and_add(&feature_mode_hist[idx], 1);
}

static int *feature_mode_search_offsets = NULL;
static int  feature_mode_n_search_offsets = 0;

static int pf_trace_bootstrap_enabled(void) {
    static int initialized = 0;
    static int enabled = 0;
    if (!initialized) {
        const char *env = getenv("PF_TRACE_BOOTSTRAP");
        enabled = (env && env[0] != '\0');
        initialized = 1;
    }
    return enabled;
}

static void feature_mode_wait_for_finalize(void) {
    while (__atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE) == 2) {
        usleep(100);
    }
}

static int feature_mode_reader_sets_drained(fastq_reader_set **reader_sets, int nsets) {
    int drained = 1;
    for (int i = 0; i < nsets; i++) {
        fastq_reader_set *set = reader_sets[i];
        pthread_mutex_lock(&set->mutex);
        if (!set->done || set->filled > 0) {
            drained = 0;
        }
        pthread_mutex_unlock(&set->mutex);
        if (!drained) {
            break;
        }
    }
    return drained;
}

void feature_mode_search_offsets_reset(void) {
    free(feature_mode_search_offsets);
    feature_mode_search_offsets = NULL;
    feature_mode_n_search_offsets = 0;
}

static void feature_mode_finalize(const feature_arrays *features) {
    if (!features || !feature_mode_hist || !feature_mode_offsets) {
        return;
    }
    if (pf_trace_bootstrap_enabled()) {
        fprintf(stderr,
                "[bootstrap] finalize-start features=%d reads_seen=%llu max_offset=%d\n",
                features->number_of_features,
                (unsigned long long)__atomic_load_n(&feature_mode_reads_seen, __ATOMIC_ACQUIRE),
                feature_mode_max_offset);
    }
    const int n = features->number_of_features;
    __sync_synchronize();
    for (int j = 0; j < n; j++) {
        unsigned int best_count = 0;
        int best_offset = -1;
        const int base = j * feature_mode_max_offset;
        for (int off = 0; off < feature_mode_max_offset; off++) {
            unsigned int c = feature_mode_hist[base + off];
            if (c > best_count) {
                best_count = c;
                best_offset = off;
            }
        }
        feature_mode_offsets[j] = (best_count > 0) ? best_offset : -1;
    }

    /* CRITICAL_PATH: build deduplicated search offsets for tiered hash lookup.
     * For each unique bootstrap offset D, search {D, D-1, D+1}. */
    int *unique = malloc(n * sizeof(int));
    int n_unique = 0;
    if (!unique) return;
    for (int j = 0; j < n; j++) {
        int off = feature_mode_offsets[j];
        if (off < 0) continue;
        int found = 0;
        for (int u = 0; u < n_unique; u++) {
            if (unique[u] == off) { found = 1; break; }
        }
        if (!found) unique[n_unique++] = off;
    }

    if (n_unique == 0) {
        free(unique);
        feature_mode_search_offsets_reset();
        return;
    }

    int *search = malloc(n_unique * 3 * sizeof(int));
    int ns = 0;
    if (!search) { free(unique); return; }
    for (int u = 0; u < n_unique; u++) {
        search[ns++] = unique[u];
        search[ns++] = unique[u] - 1;
        search[ns++] = unique[u] + 1;
    }
    free(unique);

    int *deduped = malloc(ns * sizeof(int));
    int nd = 0;
    if (!deduped) { free(search); return; }
    for (int i = 0; i < ns; i++) {
        int dup = 0;
        for (int j = 0; j < nd; j++) {
            if (deduped[j] == search[i]) { dup = 1; break; }
        }
        if (!dup) deduped[nd++] = search[i];
    }
    free(search);

    feature_mode_search_offsets_reset();
    feature_mode_search_offsets = deduped;
    feature_mode_n_search_offsets = nd;

    fprintf(stderr, "[bootstrap] Finalized: %d unique base offsets -> %d search positions\n",
            n_unique, nd);
    if (pf_trace_bootstrap_enabled()) {
        fprintf(stderr,
                "[bootstrap] finalize-end features=%d search_offsets=%d reads_seen=%llu\n",
                features->number_of_features,
                feature_mode_n_search_offsets,
                (unsigned long long)__atomic_load_n(&feature_mode_reads_seen, __ATOMIC_ACQUIRE));
    }
}

static void bootstrap_replay_drain(bootstrap_replay_buf_t *replay_buf,
                                   feature_arrays *features,
                                   int maxHammingDistance,
                                   int nThreads,
                                   int feature_constant_offset,
                                   statistics *stats,
                                   data_structures *hashes,
                                   memory_pool_collection *pools,
                                   int barcode_constant_offset,
                                   seq_hash_t *thread_hot_d0,
                                   int *thread_hot_d0_active,
                                   int thread_id,
                                   const char *phase_label) {
    if (!replay_buf || replay_buf->count == 0) {
        return;
    }

    if (*thread_hot_d0_active && features) {
        khint_t hot_sz = seq_hash_size(thread_hot_d0, features->code_hash_mode);
        khint_t full_sz = seq_hash_size(&features->feature_code_hash,
                                       features->code_hash_mode);
        if (full_sz > 0 && hot_sz >= full_sz / 10) {
            seq_hash_destroy(thread_hot_d0, features->code_hash_mode);
            memset(thread_hot_d0, 0, sizeof(*thread_hot_d0));
            *thread_hot_d0_active = 0;
        }
    }

    fprintf(stderr, "[bootstrap-replay] thread %d %s: %d buffered reads\n",
            thread_id, phase_label, replay_buf->count);
    int replay_matched = 0;
    for (int r = 0; r < replay_buf->count; r++) {
        bootstrap_replay_entry_t *re = &replay_buf->entries[r];
        char rp_match_seq[LINE_LENGTH];
        int rp_hd = 0;
        uint32_t rp_fi = 0;
        uint16_t rp_mp = 0;
        char *rp_barcode_lines[2];
        rp_barcode_lines[0] = re->barcode_line;
        rp_barcode_lines[1] = re->barcode_qual;

        int mate = 0;
        if (re->feature_line2) {
            char *seqs[2] = { re->feature_line, re->feature_line2 };
            int oris[2] = { 1, 0 };
            mate = process_multiple_feature_sequences(2, seqs, oris, features,
                                               maxHammingDistance, nThreads,
                                               feature_constant_offset,
                                               max_feature_n, &rp_fi, &rp_hd,
                                               rp_match_seq, &rp_mp, stats);
        } else {
            process_feature_sequence_internal(
                re->feature_line, features, maxHammingDistance, nThreads,
                feature_constant_offset, max_feature_n, &rp_fi, &rp_hd,
                rp_match_seq, &rp_mp, stats,
                *thread_hot_d0_active ? thread_hot_d0 : NULL);
        }

        if (rp_fi > 0) {
            rp_match_seq[features->feature_lengths[rp_fi - 1]] = '\0';
            insert_feature_sequence(rp_match_seq, rp_fi, rp_hd, rp_mp, hashes, pools);
            accept_feature(rp_barcode_lines, max_barcode_n, rp_fi, rp_mp,
                           hashes, pools, stats, barcode_constant_offset, re->feature_qual[mate],
                           re->feature_qual[mate] ? features->feature_lengths[rp_fi - 1] : 0);
            replay_matched++;
        } else {
            stats->nMismatches++;
            stats->total_unmatched_features++;
        }
    }
    fprintf(stderr, "[bootstrap-replay] thread %d %s: %d/%d replayed reads matched\n",
            thread_id, phase_label, replay_matched, replay_buf->count);
}

static void chem_detect_decide(struct chem_detect_state *cd) {
    if (!cd) return;
    if (!__sync_bool_compare_and_swap(&cd->done, 0, 1)) {
        return;
    }

    unsigned long long raw = cd->raw_hits;
    unsigned long long nxt = cd->nxt_hits;
    unsigned long long total = raw + nxt;
    int n_reads = (int)cd->ticket;

    fprintf(stderr, "NOTICE: chemistry auto-detect: raw_hits=%llu "
            "nxt_hits=%llu total=%llu reads_sampled=%d\n",
            raw, nxt, total, n_reads);

    if (total < (unsigned long long)cd->min_hits) {
        cd->match_mode = 3;
        fprintf(stderr, "WARNING: chemistry auto-detect: total hits %llu "
                "below minimum %d, result AMBIGUOUS\n", total, cd->min_hits);
        __sync_synchronize();
        return;
    }

    double raw_frac = (double)raw / (double)total;
    fprintf(stderr, "NOTICE: chemistry auto-detect: raw_frac=%.3f\n", raw_frac);

    if (raw_frac >= 0.8) {
        cd->match_mode = 1;
    } else if (raw_frac <= 0.2) {
        cd->match_mode = 2;
    } else {
        cd->match_mode = 3;
        fprintf(stderr, "WARNING: chemistry auto-detect: ambiguous "
                "(raw_frac=%.3f), result AMBIGUOUS\n", raw_frac);
    }
    __sync_synchronize();
}

static int pf_trace_keys_inited = 0;
static int pf_trace_keys_enabled = 0;
static const char *pf_trace_keys_list = NULL;
static FILE *pf_trace_keys_fp = NULL;
static int pf_trace_keys_feature = 0;
static int pf_trace_feature_offsets_inited = 0;
static int pf_trace_feature_offsets_enabled = 0;
static FILE *pf_trace_feature_offsets_fp = NULL;
static int pf_trace_feature_offsets_done = 0;

static void pf_trace_rescue_init_once(void) {
    if (pf_trace_rescue_inited) {
        return;
    }
    pf_trace_rescue_inited = 1;
    const char *trace_env = getenv("PF_TRACE_RESCUE");
    const char *list_env = getenv("PF_TRACE_RESCUE_BARCODES");
    if ((trace_env && trace_env[0] && strcmp(trace_env, "0") != 0) ||
        (list_env && list_env[0])) {
        pf_trace_rescue_enabled = 1;
        pf_trace_rescue_list = list_env;
    }
    if (pf_trace_rescue_enabled) {
        const char *log_path = getenv("PF_TRACE_RESCUE_LOG");
        if (log_path && log_path[0]) {
            pf_trace_rescue_fp = fopen(log_path, "a");
        }
        if (!pf_trace_rescue_fp) {
            pf_trace_rescue_fp = stderr;
        }
    }
}

static int pf_trace_list_contains(const char *list, const char *barcode) {
    if (!list || !barcode || !barcode[0]) {
        return 0;
    }
    size_t blen = strlen(barcode);
    const char *p = list;
    while (*p) {
        while (*p == ',' || *p == ' ' || *p == '\t') {
            ++p;
        }
        if (!*p) {
            break;
        }
        const char *start = p;
        while (*p && *p != ',' && *p != ' ' && *p != '\t') {
            ++p;
        }
        size_t n = (size_t)(p - start);
        if (n == blen && strncmp(start, barcode, blen) == 0) {
            return 1;
        }
        if (*p) {
            ++p;
        }
    }
    return 0;
}

static void pf_trace_namespace_init_once(void) {
    if (pf_trace_namespace_inited) {
        return;
    }
    pf_trace_namespace_inited = 1;
    const char *trace_env = getenv("PF_TRACE_NAMESPACE");
    const char *list_env = getenv("PF_TRACE_NAMESPACE_BARCODES");
    if ((trace_env && trace_env[0] && strcmp(trace_env, "0") != 0) ||
        (list_env && list_env[0])) {
        pf_trace_namespace_enabled = 1;
        pf_trace_namespace_list = list_env;
    }
    if (pf_trace_namespace_enabled) {
        const char *log_path = getenv("PF_TRACE_NAMESPACE_LOG");
        if (log_path && log_path[0]) {
            pf_trace_namespace_fp = fopen(log_path, "a");
        }
        if (!pf_trace_namespace_fp) {
            pf_trace_namespace_fp = stderr;
        }
    }
}

static int pf_trace_namespace_list_matches_barcode(const char *barcode) {
    if (!pf_trace_namespace_list || !barcode || !barcode[0]) {
        return 0;
    }
    if (pf_trace_list_contains(pf_trace_namespace_list, barcode)) {
        return 1;
    }
    size_t len = strlen(barcode);
    if (len == 0 || len >= LINE_LENGTH) {
        return 0;
    }
    char translated[LINE_LENGTH];
    memcpy(translated, barcode, len + 1);
    translate_nxt_inplace(translated, (int)len);
    return pf_trace_list_contains(pf_trace_namespace_list, translated);
}

static int pf_trace_whitelist_contains_barcode(const char *barcode) {
    if (!barcode || !barcode[0] || !whitelist_hash) {
        return 0;
    }
    unsigned char code[barcode_code_length];
    string2code((char *)barcode, barcode_length, code);
    return kh_get(u32ptr, whitelist_hash, feature_barcode_key(code, barcode_code_length)) != kh_end(whitelist_hash);
}

static void pf_trace_counts_init_once(void) {
    if (pf_trace_counts_inited) {
        return;
    }
    pf_trace_counts_inited = 1;
    const char *trace_env = getenv("PF_TRACE_COUNTS");
    const char *list_env = getenv("PF_TRACE_COUNTS_BARCODES");
    if ((trace_env && trace_env[0] && strcmp(trace_env, "0") != 0) ||
        (list_env && list_env[0])) {
        pf_trace_counts_enabled = 1;
        pf_trace_counts_list = list_env;
    }
    if (pf_trace_counts_enabled) {
        const char *log_path = getenv("PF_TRACE_COUNTS_LOG");
        if (log_path && log_path[0]) {
            pf_trace_counts_fp = fopen(log_path, "a");
        }
        if (!pf_trace_counts_fp) {
            pf_trace_counts_fp = stderr;
        }
    }
}

static void pf_trace_copy_token(const char **pp, char *dst, size_t dst_len) {
    const char *p = *pp;
    while (*p == ',' || *p == ' ' || *p == '\t') {
        ++p;
    }
    size_t n = 0;
    while (*p && *p != ',' && *p != ' ' && *p != '\t') {
        if (n + 1 < dst_len) {
            dst[n++] = *p;
        }
        ++p;
    }
    dst[n] = '\0';
    *pp = p;
}

static void pf_trace_dedup_init_once(void) {
    if (pf_trace_dedup_inited) {
        return;
    }
    pf_trace_dedup_inited = 1;
    const char *trace_env = getenv("PF_TRACE_DEDUP");
    const char *list_env = getenv("PF_TRACE_DEDUP_BARCODES");
    if ((trace_env && trace_env[0] && strcmp(trace_env, "0") != 0) ||
        (list_env && list_env[0])) {
        pf_trace_dedup_enabled = 1;
        pf_trace_dedup_list = list_env;
    }
    if (pf_trace_dedup_enabled) {
        const char *log_path = getenv("PF_TRACE_DEDUP_LOG");
        if (log_path && log_path[0]) {
            pf_trace_dedup_fp = fopen(log_path, "a");
        }
        if (!pf_trace_dedup_fp) {
            pf_trace_dedup_fp = stderr;
        }
    }
}

static void pf_trace_dedup_count_init_once(void) {
    if (pf_trace_dedup_count_inited) {
        return;
    }
    pf_trace_dedup_count_inited = 1;
    pf_trace_dedup_init_once();
    if (!pf_trace_dedup_enabled || !pf_trace_dedup_list) {
        return;
    }
    const char *p = pf_trace_dedup_list;
    pf_trace_copy_token(&p, pf_trace_dedup_count_bc1, sizeof(pf_trace_dedup_count_bc1));
    pf_trace_copy_token(&p, pf_trace_dedup_count_bc2, sizeof(pf_trace_dedup_count_bc2));
    if (pf_trace_dedup_count_bc1[0]) {
        pf_trace_dedup_count_enabled = 1;
    }
}

static void pf_trace_reads_init_once(void) {
    if (pf_trace_reads_inited) {
        return;
    }
    pf_trace_reads_inited = 1;
    const char *trace_env = getenv("PF_TRACE_READS");
    const char *list_env = getenv("PF_TRACE_READS_BARCODES");
    if ((trace_env && trace_env[0] && strcmp(trace_env, "0") != 0) ||
        (list_env && list_env[0])) {
        pf_trace_reads_enabled = 1;
        pf_trace_reads_list = list_env;
    }
    if (pf_trace_reads_enabled) {
        const char *log_path = getenv("PF_TRACE_READS_LOG");
        if (log_path && log_path[0]) {
            pf_trace_reads_fp = fopen(log_path, "a");
        }
        if (!pf_trace_reads_fp) {
            pf_trace_reads_fp = stderr;
        }
    }
}

static void pf_trace_anchor_init_once(void) {
    if (pf_trace_anchor_inited) {
        return;
    }
    pf_trace_anchor_inited = 1;
    const char *trace_env = getenv("PF_TRACE_ANCHOR");
    const char *list_env = getenv("PF_TRACE_ANCHOR_BARCODES");
    const char *all_env = getenv("PF_TRACE_ANCHOR_ALL");
    const char *max_env = getenv("PF_TRACE_ANCHOR_MAX");
    if ((trace_env && trace_env[0] && strcmp(trace_env, "0") != 0) ||
        (list_env && list_env[0])) {
        pf_trace_anchor_enabled = 1;
        pf_trace_anchor_list = list_env;
        if (all_env && all_env[0] && strcmp(all_env, "0") != 0) {
            pf_trace_anchor_all = 1;
        }
        if (max_env && max_env[0]) {
            pf_trace_anchor_max = strtoull(max_env, NULL, 10);
        }
    }
    if (pf_trace_anchor_enabled) {
        const char *log_path = getenv("PF_TRACE_ANCHOR_LOG");
        if (log_path && log_path[0]) {
            pf_trace_anchor_fp = fopen(log_path, "a");
        }
        if (!pf_trace_anchor_fp) {
            pf_trace_anchor_fp = stderr;
        }
    }
}

static void pf_trace_keys_init_once(void) {
    if (pf_trace_keys_inited) {
        return;
    }
    pf_trace_keys_inited = 1;
    const char *trace_env = getenv("PF_TRACE_KEYS");
    const char *list_env = getenv("PF_TRACE_KEYS_BARCODES");
    const char *feature_env = getenv("PF_TRACE_KEYS_FEATURE");
    if ((trace_env && trace_env[0] && strcmp(trace_env, "0") != 0) ||
        (list_env && list_env[0]) || (feature_env && feature_env[0])) {
        pf_trace_keys_enabled = 1;
        pf_trace_keys_list = list_env;
        if (feature_env && feature_env[0]) {
            pf_trace_keys_feature = atoi(feature_env);
        }
    }
    if (pf_trace_keys_enabled) {
        const char *log_path = getenv("PF_TRACE_KEYS_LOG");
        if (log_path && log_path[0]) {
            pf_trace_keys_fp = fopen(log_path, "a");
        }
        if (!pf_trace_keys_fp) {
            pf_trace_keys_fp = stderr;
        }
    }
}

static void pf_trace_feature_offsets_init_once(void) {
    if (pf_trace_feature_offsets_inited) {
        return;
    }
    pf_trace_feature_offsets_inited = 1;
    const char *env = getenv("PF_TRACE_FEATURE_OFFSETS");
    if (!env || !env[0]) {
        return;
    }
    pf_trace_feature_offsets_enabled = 1;
    if (strcmp(env, "1") == 0 || strcmp(env, "stderr") == 0) {
        pf_trace_feature_offsets_fp = stderr;
    } else {
        pf_trace_feature_offsets_fp = fopen(env, "w");
        if (!pf_trace_feature_offsets_fp) {
            pf_trace_feature_offsets_fp = stderr;
        }
    }
}

static void pf_trace_feature_offsets_emit(const feature_arrays *features) {
    pf_trace_feature_offsets_init_once();
    if (!pf_trace_feature_offsets_enabled || pf_trace_feature_offsets_done) {
        return;
    }
    pf_trace_feature_offsets_done = 1;
    FILE *fp = pf_trace_feature_offsets_fp ? pf_trace_feature_offsets_fp : stderr;
    fprintf(fp, "feature_index\tfeature_name\texpected_offset\tvalid_frames(code_offset)\n");
    if (!features || !features->feature_offsets) {
        fprintf(fp, "feature_offsets: (none)\n");
        return;
    }
    for (int j = 0; j < features->number_of_features; j++) {
        int expected_offset = features->feature_offsets[j];
        fprintf(fp, "%d\t%s\t%d\t", j + 1, features->feature_names[j], expected_offset);
        if (expected_offset < 0) {
            fprintf(fp, "none\n");
            continue;
        }
        int first = 1;
        for (int i = 0; i < 4; i++) {
            int delta = expected_offset - i;
            if (delta < 0 || (delta % 4) != 0) {
                continue;
            }
            int code_offset = delta / 4;
            if (!first) fprintf(fp, ",");
            fprintf(fp, "%d:%d", i, code_offset);
            first = 0;
        }
        if (first) {
            fprintf(fp, "none");
        }
        fprintf(fp, "\n");
    }
}

static void pf_trace_trim_newline(char *s) {
    if (!s) {
        return;
    }
    char *p = strchr(s, '\n');
    if (p) {
        *p = '\0';
    }
}

#define PF_ANCHOR_PREFIX 0
#define PF_ANCHOR_SUFFIX 1
#define PF_ANCHOR_KINDS 2

static int pf_has_anchor_arrays(const feature_arrays *features) {
    if (!features) {
        return 0;
    }
    if (features->feature_anchors && features->feature_anchor_lengths) {
        return 1;
    }
    if (features->feature_suffix_anchors && features->feature_suffix_anchor_lengths) {
        return 1;
    }
    return 0;
}

static int pf_get_feature_anchor(const feature_arrays *features, int feature_idx, int expected_offset, int anchor_kind, const char **anchor, int *anchor_len) {
    if (anchor) {
        *anchor = NULL;
    }
    if (anchor_len) {
        *anchor_len = 0;
    }
    if (!features || feature_idx < 0 || feature_idx >= features->number_of_features) {
        return 0;
    }
    if (anchor_kind == PF_ANCHOR_PREFIX) {
        if (!features->feature_anchors || !features->feature_anchor_lengths || expected_offset < 0) {
            return 0;
        }
        if ((int)features->feature_anchor_lengths[feature_idx] <= 0) {
            return 0;
        }
        if (anchor) {
            *anchor = features->feature_anchors[feature_idx];
        }
        if (anchor_len) {
            *anchor_len = (int)features->feature_anchor_lengths[feature_idx];
        }
        return 1;
    }
    if (anchor_kind == PF_ANCHOR_SUFFIX) {
        if (!features->feature_suffix_anchors || !features->feature_suffix_anchor_lengths) {
            return 0;
        }
        if ((int)features->feature_suffix_anchor_lengths[feature_idx] <= 0) {
            return 0;
        }
        if (anchor) {
            *anchor = features->feature_suffix_anchors[feature_idx];
        }
        if (anchor_len) {
            *anchor_len = (int)features->feature_suffix_anchor_lengths[feature_idx];
        }
        return 1;
    }
    return 0;
}

static int pf_anchor_mode_position(int anchor_kind, int mode_offset, int expected_offset, int feature_length) {
    if (anchor_kind == PF_ANCHOR_PREFIX) {
        if (expected_offset < 0) {
            return -1;
        }
        return mode_offset - expected_offset;
    }
    if (anchor_kind == PF_ANCHOR_SUFFIX) {
        return mode_offset + feature_length;
    }
    return -1;
}

static int pf_anchor_bc_position(int anchor_kind, int anchor_pos, int expected_offset, int feature_length) {
    if (anchor_kind == PF_ANCHOR_PREFIX) {
        if (expected_offset < 0) {
            return -1;
        }
        return anchor_pos + expected_offset;
    }
    if (anchor_kind == PF_ANCHOR_SUFFIX) {
        return anchor_pos - feature_length;
    }
    return -1;
}

static int pf_anchor_base_matches(char read_base, char anchor_base) {
    const char read_nt = (char)toupper((unsigned char)read_base);
    const char anchor_nt = (char)toupper((unsigned char)anchor_base);
    if (anchor_nt == 'N') {
        return read_nt == 'A' || read_nt == 'C' || read_nt == 'G' || read_nt == 'T' || read_nt == 'N';
    }
    return read_nt == anchor_nt;
}

static int pf_anchor_matches_at(const char *sequence, size_t read_len, int anchor_pos, const char *anchor, int anchor_len) {
    if (!sequence || !anchor || anchor_len <= 0 || anchor_pos < 0) {
        return 0;
    }
    if ((size_t)anchor_pos + (size_t)anchor_len > read_len) {
        return 0;
    }
    for (int i = 0; i < anchor_len; i++) {
        if (!pf_anchor_base_matches(sequence[anchor_pos + i], anchor[i])) {
            return 0;
        }
    }
    return 1;
}

static int pf_find_anchor_position(const char *sequence, size_t read_len, const char *anchor, int anchor_len, int start_pos) {
    if (!sequence || !anchor || anchor_len <= 0) {
        return -1;
    }
    if (start_pos < 0) {
        start_pos = 0;
    }
    if ((size_t)anchor_len > read_len) {
        return -1;
    }
    const int max_pos = (int)read_len - anchor_len;
    for (int pos = start_pos; pos <= max_pos; pos++) {
        if (pf_anchor_matches_at(sequence, read_len, pos, anchor, anchor_len)) {
            return pos;
        }
    }
    return -1;
}

typedef enum {
    PF_RESOLVE_REASON_RESOLVED = 1,
    PF_RESOLVE_REASON_NO_HIT = 2,
    PF_RESOLVE_REASON_TOO_MANY_N = 3,
    PF_RESOLVE_REASON_AMBIGUOUS_TIE = 4,
    PF_RESOLVE_REASON_AMBIGUOUS_NO_FEATURE = 5
} pf_resolve_reason_t;

static inline void pf_stats_record_resolve(statistics *stats, int multi_alt, pf_resolve_reason_t reason) {
    if (!stats) {
        return;
    }
    stats->resolve_calls_total++;
    if (multi_alt) {
        stats->resolve_calls_multi_alt++;
    }

    switch (reason) {
        case PF_RESOLVE_REASON_RESOLVED:
            stats->resolve_resolved++;
            if (multi_alt) {
                stats->resolve_multi_alt_resolved++;
            }
            break;
        case PF_RESOLVE_REASON_NO_HIT:
            stats->resolve_no_hit++;
            if (multi_alt) {
                stats->resolve_multi_alt_no_hit++;
            }
            break;
        case PF_RESOLVE_REASON_TOO_MANY_N:
            stats->resolve_too_many_n++;
            if (multi_alt) {
                stats->resolve_multi_alt_too_many_n++;
            }
            break;
        case PF_RESOLVE_REASON_AMBIGUOUS_TIE:
            stats->resolve_ambiguous_tie++;
            if (multi_alt) {
                stats->resolve_multi_alt_ambiguous_tie++;
            }
            break;
        case PF_RESOLVE_REASON_AMBIGUOUS_NO_FEATURE:
            stats->resolve_ambiguous_no_feature++;
            if (multi_alt) {
                stats->resolve_multi_alt_ambiguous_no_feature++;
            }
            break;
        default:
            break;
    }
}

typedef struct {
    int kind;
    char *anchor;
    int anchor_len;
    int *feature_indices;
    int feature_count;
    int feature_capacity;
} pf_anchor_group_entry;

static pthread_mutex_t pf_anchor_group_cache_mutex = PTHREAD_MUTEX_INITIALIZER;
static const feature_arrays *pf_anchor_group_features = NULL;
static pf_anchor_group_entry *pf_anchor_groups = NULL;
static int pf_anchor_group_count = 0;
static int pf_anchor_group_capacity = 0;
static int pf_uniform_bootstrap_anchor = 0;
static int *pf_feature_prefix_group_ids = NULL;
static int *pf_feature_suffix_group_ids = NULL;

static void pf_anchor_group_cache_reset_locked(void) {
    if (pf_anchor_groups) {
        for (int i = 0; i < pf_anchor_group_count; i++) {
            free(pf_anchor_groups[i].anchor);
            free(pf_anchor_groups[i].feature_indices);
        }
        free(pf_anchor_groups);
    }
    free(pf_feature_prefix_group_ids);
    free(pf_feature_suffix_group_ids);
    pf_anchor_groups = NULL;
    pf_anchor_group_count = 0;
    pf_anchor_group_capacity = 0;
    pf_uniform_bootstrap_anchor = 0;
    pf_feature_prefix_group_ids = NULL;
    pf_feature_suffix_group_ids = NULL;
    pf_anchor_group_features = NULL;
}

static int pf_anchor_group_find_locked(int kind, const char *anchor, int anchor_len) {
    for (int i = 0; i < pf_anchor_group_count; i++) {
        if (pf_anchor_groups[i].kind != kind || pf_anchor_groups[i].anchor_len != anchor_len) {
            continue;
        }
        if (memcmp(pf_anchor_groups[i].anchor, anchor, (size_t)anchor_len) == 0) {
            return i;
        }
    }
    return -1;
}

static int pf_anchor_group_add_locked(int kind, const char *anchor, int anchor_len) {
    if (pf_anchor_group_count == pf_anchor_group_capacity) {
        int new_cap = pf_anchor_group_capacity > 0 ? pf_anchor_group_capacity * 2 : 8;
        pf_anchor_group_entry *new_groups = realloc(pf_anchor_groups, (size_t)new_cap * sizeof(pf_anchor_group_entry));
        if (!new_groups) {
            return -1;
        }
        pf_anchor_groups = new_groups;
        pf_anchor_group_capacity = new_cap;
    }
    const int gid = pf_anchor_group_count++;
    pf_anchor_groups[gid].kind = kind;
    pf_anchor_groups[gid].anchor_len = anchor_len;
    pf_anchor_groups[gid].feature_indices = NULL;
    pf_anchor_groups[gid].feature_count = 0;
    pf_anchor_groups[gid].feature_capacity = 0;
    pf_anchor_groups[gid].anchor = malloc((size_t)anchor_len + 1);
    if (!pf_anchor_groups[gid].anchor) {
        pf_anchor_group_count--;
        return -1;
    }
    memcpy(pf_anchor_groups[gid].anchor, anchor, (size_t)anchor_len);
    pf_anchor_groups[gid].anchor[anchor_len] = '\0';
    return gid;
}

static int pf_anchor_group_append_feature_locked(int gid, int feature_idx) {
    if (gid < 0 || gid >= pf_anchor_group_count) {
        return 0;
    }
    pf_anchor_group_entry *group = &pf_anchor_groups[gid];
    if (group->feature_count == group->feature_capacity) {
        int new_cap = group->feature_capacity > 0 ? group->feature_capacity * 2 : 8;
        int *new_indices = realloc(group->feature_indices, (size_t)new_cap * sizeof(int));
        if (!new_indices) {
            return 0;
        }
        group->feature_indices = new_indices;
        group->feature_capacity = new_cap;
    }
    group->feature_indices[group->feature_count++] = feature_idx;
    return 1;
}

static int pf_anchor_group_get_or_create_locked(int kind, const char *anchor, int anchor_len) {
    int gid = pf_anchor_group_find_locked(kind, anchor, anchor_len);
    if (gid >= 0) {
        return gid;
    }
    return pf_anchor_group_add_locked(kind, anchor, anchor_len);
}

static int pf_ensure_anchor_group_cache(const feature_arrays *features) {
    if (!features || !features->feature_offsets || !pf_has_anchor_arrays(features) || features->number_of_features <= 0) {
        return 0;
    }
    pthread_mutex_lock(&pf_anchor_group_cache_mutex);
    if (pf_anchor_group_features == features && pf_anchor_groups && pf_anchor_group_count > 0) {
        pthread_mutex_unlock(&pf_anchor_group_cache_mutex);
        return 1;
    }

    pf_anchor_group_cache_reset_locked();
    const int n_features = features->number_of_features;
    pf_feature_prefix_group_ids = malloc((size_t)n_features * sizeof(int));
    pf_feature_suffix_group_ids = malloc((size_t)n_features * sizeof(int));
    if (!pf_feature_prefix_group_ids || !pf_feature_suffix_group_ids) {
        pf_anchor_group_cache_reset_locked();
        pthread_mutex_unlock(&pf_anchor_group_cache_mutex);
        return 0;
    }
    for (int i = 0; i < n_features; i++) {
        pf_feature_prefix_group_ids[i] = -1;
        pf_feature_suffix_group_ids[i] = -1;
    }

    for (int j = 0; j < n_features; j++) {
        int expected_offset = features->feature_offsets[j];
        for (int anchor_kind = 0; anchor_kind < PF_ANCHOR_KINDS; anchor_kind++) {
            const char *anchor = NULL;
            int anchor_len = 0;
            if (!pf_get_feature_anchor(features, j, expected_offset, anchor_kind, &anchor, &anchor_len)) {
                continue;
            }
            int gid = pf_anchor_group_get_or_create_locked(anchor_kind, anchor, anchor_len);
            if (gid < 0 || !pf_anchor_group_append_feature_locked(gid, j)) {
                pf_anchor_group_cache_reset_locked();
                pthread_mutex_unlock(&pf_anchor_group_cache_mutex);
                return 0;
            }
            if (anchor_kind == PF_ANCHOR_PREFIX) {
                pf_feature_prefix_group_ids[j] = gid;
            } else {
                pf_feature_suffix_group_ids[j] = gid;
            }
        }
    }

    /* One shared anchor and barcode layout permits direct use of a resolved
     * feature index. During learning, modes remain unset until finalize(). */
    pf_uniform_bootstrap_anchor =
        pf_anchor_group_count == 1 &&
        pf_anchor_groups[0].feature_count == n_features &&
        features->number_of_mismatched_features == 0 &&
        features->common_length > 0 && feature_mode_offsets != NULL;
    for (int j = 0; pf_uniform_bootstrap_anchor && j < n_features; ++j) {
        if (features->feature_offsets[j] != features->feature_offsets[0] ||
            feature_mode_offsets[j] >= 0)
            pf_uniform_bootstrap_anchor = 0;
    }
    pf_anchor_group_features = features;
    const int ok = pf_anchor_group_count > 0;
    pthread_mutex_unlock(&pf_anchor_group_cache_mutex);
    return ok;
}

void destroy_feature_counts(void *data) {
    feature_counts *fc = (feature_counts*)data;
    if (fc && fc->counts) {
        kh_destroy(u32u32, fc->counts);
    }
    // fc itself is pool-allocated, so we don't free it here.
}

void destroy_feature_umi_counts(void *data) {
    feature_umi_counts *umi_counts = (feature_umi_counts*)data;
    if (umi_counts && umi_counts->counts) {
        kh_destroy(u32u32, umi_counts->counts);
    }
    // We do NOT free(umi_counts) itself, because it was allocated
    // from our custom memory pool, which is freed all at once later.
}

/* moved to prototypes/common; provide non-static definition here for linkage */
/* moved to barcode_match.c */
void initialize_statistics(statistics *stats) {
    stats->start_time = get_time_in_seconds();
    stats->nMismatches = 0;
    stats->recovered = 0;
    stats->pending = 0;
    stats->valid = 0;
    stats->pending_recovered = 0;
    stats->total_unmatched_features = 0;
    stats->number_of_reads = 0;
    stats->limited_exact_checks = 0;
    stats->limited_exact_hits = 0;
    stats->limited_simple_fallback_calls = 0;
    stats->limited_simple_fallback_hits = 0;
    stats->limited_full_fallback_calls = 0;
    stats->limited_full_fallback_hits = 0;
    stats->resolve_calls_total = 0;
    stats->resolve_calls_multi_alt = 0;
    stats->resolve_too_many_n = 0;
    stats->resolve_no_hit = 0;
    stats->resolve_ambiguous_tie = 0;
    stats->resolve_ambiguous_no_feature = 0;
    stats->resolve_resolved = 0;
    stats->resolve_multi_alt_too_many_n = 0;
    stats->resolve_multi_alt_no_hit = 0;
    stats->resolve_multi_alt_ambiguous_tie = 0;
    stats->resolve_multi_alt_ambiguous_no_feature = 0;
    stats->resolve_multi_alt_resolved = 0;
    stats->unmatched_list.first_entry = NULL;
    stats->unmatched_list.last_entry = NULL;
}

void free_unmatched_barcodes_features_list(unmatched_barcodes_features_block_list *list) {
    // The blocks are allocated from a memory pool, which is freed all at once.
    // We don't need to free each block individually. Just reset the list pointers.
    list->first_entry = NULL;
    list->last_entry = NULL;
}
double get_time_in_seconds() {
    struct timeval time;
    gettimeofday(&time, NULL);
    return time.tv_sec + (time.tv_usec / 1000000.0);
}


void lowerCaseDifferences(char *ref, char *query, int length){
    for (int i=0; i<length; i++){
        if (ref[i] != query[i]){
            if (query[i] == '\n'){
               //put x until the length of the query and then add a \0
               for (int j=i; j<length; j++){
                   query[j]='x';
               }
               query[length]='\0';
               return;
            }
            query[i]=tolower(query[i]);
        }
    } 
}   
int compare_feature_sequences(const void *a, const void *b) {
    const feature_sequences *fa = *(const feature_sequences **)a;
    const feature_sequences *fb = *(const feature_sequences **)b;

    // First sort by feature_index
    if (fa->feature_index != fb->feature_index)
        return (fa->feature_index > fb->feature_index) - (fa->feature_index < fb->feature_index);

    // Then sort by hamming_distance
    if (fa->hamming_distance != fb->hamming_distance)
        return fa->hamming_distance - fb->hamming_distance;

    // Lastly sort by counts
    return fb->counts - fa->counts;
}

/* moved to barcode_match.c */


/* moved to barcode_match.c */

void initialize_unit_sizes(void) {
    initialize_unit_sizes_for_mode(PF_UMI_CONNECTED);
}

void initialize_unit_sizes_for_mode(pf_umi_mode mode) {
    // Size of feature_counts (rounded up to alignment of uint16_t)
    size_t feature_counts_size = sizeof(feature_counts);
    size_t feature_counts_alignment = __alignof__(feature_counts);
    dynamic_struct_sizes.feature_counts = (feature_counts_size + feature_counts_alignment - 1) & ~(feature_counts_alignment - 1);


    // Size of feature_umi_counts (rounded up to alignment of uint16_t)
    size_t feature_umi_counts_size = sizeof(feature_umi_counts);
    size_t feature_umi_counts_alignment = __alignof__(feature_umi_counts);
    dynamic_struct_sizes.feature_umi_counts = (feature_umi_counts_size + feature_umi_counts_alignment - 1) & ~(feature_umi_counts_alignment - 1);


    // Size of feature_sequences (rounded up to alignment of char)
    size_t feature_sequences_size = sizeof(feature_sequences) + maximum_feature_length + 1;
    DEBUG_PRINT( "Feature sequences size %ld\n", feature_sequences_size);
    size_t feature_sequences_alignment = __alignof__(char);  // Use __alignof__ instead of alignof
    dynamic_struct_sizes.feature_sequences = (feature_sequences_size + feature_sequences_alignment - 1) & ~(feature_sequences_alignment - 1);
    DEBUG_PRINT( "Adjusted feature sequences size %ld\n", dynamic_struct_sizes.feature_sequences);

    // Size of unmatched_barcodes_features_block (rounded up to alignment of unsigned char)
    size_t unmatched_barcodes_features_block_size = sizeof(unmatched_barcodes_features_block)
            + sizeof(uint32_t) // For feature_index
            + sizeof(uint16_t) // For match_position
            + barcode_code_length 
            + umi_code_length
            + 1 // For number_of_closest_barcodes
            + (max_barcode_mismatches + 1) * barcode_code_length
            + (max_barcode_mismatches + 1);
    if (pf_umi_uses_quality(mode)) unmatched_barcodes_features_block_size += sizeof(pf_read_quality);
    size_t unmatched_barcodes_features_block_alignment = __alignof__(unmatched_barcodes_features_block);
    dynamic_struct_sizes.unmatched_barcodes_features_block = (unmatched_barcodes_features_block_size + unmatched_barcodes_features_block_alignment - 1) & ~(unmatched_barcodes_features_block_alignment - 1);
}
int pf_is_directory(const char *path) {
    struct stat path_stat;
    
    // Check if stat call is successful
    if (stat(path, &path_stat) != 0) {
        // Error: path not found or other issue
        perror("Error accessing path");
        return -1;
    }
    
    // Check if it is a directory
    if (S_ISDIR(path_stat.st_mode)) {
        return 1;
    }

    // Check if it is a file
    if (S_ISREG(path_stat.st_mode)) {
        return 0;
    }

    // In case it's neither a file nor a directory
    return -1;
}
void read_unmatched_barcodes_features_block(unmatched_barcodes_features_block *entry_block, unmatched_barcodes_features *entry){
    entry->next=entry_block->next;
    unsigned char *storage = entry_block->storage;
    memcpy(&entry->feature_index, storage, sizeof(uint32_t));
    storage += sizeof(uint32_t);
    memcpy(&entry->match_position, storage, sizeof(uint16_t));
    storage += sizeof(uint16_t);
    entry->barcode=storage;
    entry->umi=entry->barcode+barcode_code_length;
    entry->number_of_closest_barcodes=entry->umi[umi_code_length];
    entry->closest_barcodes=entry->umi+umi_code_length+1;
    entry->Qscores=entry->closest_barcodes+(barcode_code_length)*(max_barcode_mismatches+1);
}
int insert_feature_sequence(char *sequence, uint32_t feature_index, unsigned char hamming_distance, uint16_t match_position, data_structures *hashes, memory_pool_collection *pools){
    khint_t k = kh_get(strptr, hashes->unique_features_match, sequence);
    if (k != kh_end(hashes->unique_features_match)){
        feature_sequences *entry = (feature_sequences*)kh_val(hashes->unique_features_match, k);
        entry->counts++;
        return 0;
    }
    else{
        feature_sequences *new_entry = (feature_sequences*) allocate_memory_from_pool(pools->feature_sequences_pool);
        size_t seq_len = strlen(sequence);
        if (seq_len > (size_t)maximum_feature_length) {
            fprintf(stderr,
                    "Warning: feature sequence length %zu exceeds max %d, truncating\n",
                    seq_len, maximum_feature_length);
            seq_len = (size_t)maximum_feature_length;
        }
        memcpy(new_entry->sequence, sequence, seq_len);
        new_entry->sequence[seq_len] = '\0';
        new_entry->feature_index=feature_index;
        new_entry->hamming_distance=hamming_distance;
        new_entry->match_position=match_position;
        new_entry->counts=1;
        int ret;
        khint_t kh = kh_put(strptr, hashes->unique_features_match, new_entry->sequence, &ret);
        kh_val(hashes->unique_features_match, kh) = new_entry;
        return 1;
    }   
}
int print_feature_sequences(feature_arrays *features, int *total_counts, char *directory, data_structures *hashes){
    //remember that 1 is the first feature
    memset(total_counts, 0, features->number_of_features * sizeof(int));
    char feature_sequences_filename[FILENAME_LENGTH];
    sprintf(feature_sequences_filename, "%s/feature_sequences.txt", directory);
    FILE *feature_sequencesfp = fopen(feature_sequences_filename, "w");
    if (feature_sequencesfp == NULL) {
        fprintf(stderr, "Failed to open feature sequences file\n");
        exit(EXIT_FAILURE);
    }   
    int i=0;
    int count = kh_size(hashes->unique_features_match);
    void **array = malloc(count * sizeof(void*));
    if(!array){
        fprintf(stderr, "Failed to allocate memory for array\n");
        exit(EXIT_FAILURE);
    }   
    khint_t k;
    for (k = kh_begin(hashes->unique_features_match); k != kh_end(hashes->unique_features_match); ++k) {
        if (kh_exist(hashes->unique_features_match, k)) {
            array[i++] = kh_val(hashes->unique_features_match, k);
        }
    }
    qsort(array, count, sizeof(void*), compare_feature_sequences);
    fprintf(feature_sequencesfp, "Feature Index Sequence Hamming Distance Counts Match Position Feature Name\n");   
    for (i = 0; i < count; i++) {
        char annotated_sequence[LINE_LENGTH];
        const int mapped_index=((feature_sequences*)array[i])->feature_index-1;
        feature_sequences *entry = (feature_sequences*)array[i];
        total_counts[mapped_index]+=entry->counts;
        strcpy(annotated_sequence, entry->sequence);
        int feature_length=features->feature_lengths[entry->feature_index-1];
        lowerCaseDifferences(features->feature_sequences[entry->feature_index-1],annotated_sequence,feature_length);
        fprintf(feature_sequencesfp, "%7u %s %2d %7d %5u %s\n", entry->feature_index,annotated_sequence, entry->hamming_distance,entry->counts, entry->match_position, features->feature_names[entry->feature_index-1]);
    }
    free(array);
    return 0;
}



unmatched_barcodes_features_block* add_unmatched_barcode_store_feature(unsigned char *barcodes, unsigned char* corrected_barcodes, char *umi, unsigned char *qscores, uint32_t feature_index, int number_of_variants, uint16_t match_position, memory_pool_collection *pools, statistics *stats){
    unmatched_barcodes_features_block *new_entry = (unmatched_barcodes_features_block*)allocate_memory_from_pool(pools->unmatched_barcodes_features_block_pool); 

    if (stats->unmatched_list.first_entry== NULL){
        stats->unmatched_list.first_entry=new_entry;
        stats->unmatched_list.last_entry=new_entry;
    }
    else{
        stats->unmatched_list.last_entry->next=new_entry;
        stats->unmatched_list.last_entry=new_entry;
    }
    unsigned char *storage = new_entry->storage; 
    memcpy(storage, &feature_index, sizeof(uint32_t));
    storage += sizeof(uint32_t);
    memcpy(storage, &match_position, sizeof(uint16_t));
    storage += sizeof(uint16_t);
    memcpy(storage, barcodes, barcode_code_length);
    storage+=barcode_code_length;
    string2code(umi, umi_length, storage);
    storage+=umi_code_length;    
    storage[0]=number_of_variants;
    storage++;
    //leave empty space for the closest barcodes    
    unsigned char* qscores_storage = storage + (barcode_code_length)*(max_barcode_mismatches+1);
    memcpy(storage, corrected_barcodes, number_of_variants * barcode_code_length);
    memcpy(qscores_storage, qscores, number_of_variants);
    new_entry->next=NULL;
    return new_entry;
}


static int parse_whitelist_first_token(const char *line, char *token_out, size_t token_cap) {
    if (!line || !token_out || token_cap == 0) {
        return 0;
    }
    size_t i = 0;
    while (line[i] != '\0' && isspace((unsigned char)line[i])) {
        i++;
    }
    if (line[i] == '\0' || line[i] == '#') {
        return 0;
    }

    size_t j = 0;
    while (line[i] != '\0' && !isspace((unsigned char)line[i]) && line[i] != ',') {
        char c = (char)toupper((unsigned char)line[i]);
        if (!(c == 'A' || c == 'C' || c == 'G' || c == 'T' || c == 'N')) {
            return -1;
        }
        if (j + 1 >= token_cap) {
            return -1;
        }
        token_out[j++] = c;
        i++;
    }
    token_out[j] = '\0';
    return j > 0 ? 1 : 0;
}

unsigned char* read_whiteList(char *whitelist_filename, khash_t(u32ptr) *hash, int reverse_complement_flag){
    FILE *whitelist_file = fopen(whitelist_filename, "r");
    if (whitelist_file == NULL) {
        fprintf(stderr, "Failed to open whitelist file %s\n", whitelist_filename);
        exit(EXIT_FAILURE);
    }

    char line[LINE_LENGTH];
    char token[LINE_LENGTH];
    char **tokens = NULL;
    size_t tokens_n = 0;
    size_t tokens_cap = 0;

    while (fgets(line, LINE_LENGTH, whitelist_file) != NULL) {
        int parse_status = parse_whitelist_first_token(line, token, sizeof(token));
        if (parse_status == 0) {
            continue;
        }
        if (parse_status < 0) {
            fprintf(stderr,
                    "Error: Invalid whitelist row (expected barcode token in column 1): %s",
                    line);
            exit(EXIT_FAILURE);
        }

        int seq_len = (int)strlen(token);
        if (!feature_packed_lengths_fit(seq_len, umi_length)) {
            fprintf(stderr, "Unsupported packed barcode/UMI lengths: %d/%d\n", seq_len, umi_length);
            exit(EXIT_FAILURE);
        }
        if (barcode_length == 0) {
            barcode_length = seq_len;
            barcode_code_length = FEATURE_PACKED_BYTES(barcode_length);
        } else if (seq_len != barcode_length) {
            fprintf(stderr,
                    "Error: Invalid barcode length %d in whitelist row (expected %d): %s",
                    seq_len, barcode_length, line);
            exit(EXIT_FAILURE);
        }

        if (tokens_n == tokens_cap) {
            size_t new_cap = (tokens_cap == 0) ? 4096 : (tokens_cap * 2);
            char **new_tokens = realloc(tokens, new_cap * sizeof(char *));
            if (!new_tokens) {
                fprintf(stderr, "Failed to allocate memory for whitelist rows\n");
                exit(EXIT_FAILURE);
            }
            tokens = new_tokens;
            tokens_cap = new_cap;
        }
        tokens[tokens_n] = strdup(token);
        if (!tokens[tokens_n]) {
            fprintf(stderr, "Failed to allocate memory for whitelist token\n");
            exit(EXIT_FAILURE);
        }
        tokens_n++;
    }
    fclose(whitelist_file);

    if (tokens_n == 0) {
        fprintf(stderr, "Error: No valid whitelist barcode rows found in %s\n", whitelist_filename);
        exit(EXIT_FAILURE);
    }

    whitelist = malloc(tokens_n * barcode_code_length);
    if (whitelist == NULL) {
        fprintf(stderr, "Failed to allocate memory for whitelist storage\n");
        exit(EXIT_FAILURE);
    }
    memset(whitelist, 0, tokens_n * barcode_code_length);

    size_t nBarcodes = 0;
    char barcode_sequence[LINE_LENGTH];
    for (size_t row = 0; row < tokens_n; row++) {
        if (reverse_complement_flag) {
            reverse_complement_sequence(tokens[row], barcode_sequence, barcode_length);
        } else {
            memcpy(barcode_sequence, tokens[row], (size_t)barcode_length + 1);
        }

        const size_t offset = nBarcodes * barcode_code_length;
        /* Pad the final byte exactly as for read keys, even for partial bytes. */
        string2code(barcode_sequence, barcode_length, whitelist + offset);
        uint32_t key = feature_barcode_key(whitelist + offset, barcode_code_length);
        int ret;
        khint_t kh = kh_put(u32ptr, hash, key, &ret);
        if (ret < 0) {
            fprintf(stderr, "Error: Failed to insert barcode into whitelist hash at row %zu\n", nBarcodes);
            exit(EXIT_FAILURE);
        }
        kh_val(hash, kh) = whitelist + offset;
        nBarcodes++;
        free(tokens[row]);
    }
    free(tokens);

    fprintf(stderr, "Read %ld barcodes\n", nBarcodes);
    return whitelist;
}
/* moved to barcode_match.c */


/* moved to barcode_match.c */
/* moved to barcode_match.c */
void string2all_codes(char *string, unsigned char codes[][LINE_LENGTH/2+1], int *lengths){
    //4 codes are returned for the string to capture all the possible frames
    char offset[3][LINE_LENGTH];
    const int seqlength = strlen(string);

    strcpy(offset[0], string+1);
    strcpy(offset[1], string+2);
    strcpy(offset[2], string+3);
    lengths[0]=string2code(string, seqlength, codes[0]);

    for (int i=0; i<3; i++){
        lengths[i+1]=string2code(offset[i], seqlength-1-i, codes[i+1]);
    }   
}

int check_barcode(char *barcode, unsigned char *code){
    for (int i=0; i<barcode_code_length; i++){
        string2code(barcode, barcode_length, code);
    }
    uint32_t key = feature_barcode_key(code, barcode_code_length);
    khint_t k = kh_get(u32ptr, whitelist_hash, key);
    if (k == kh_end(whitelist_hash)){
        return 1;
    }
    return 0;
}
int find_matching_codes(unsigned char *sequence_code, unsigned char *feature_code, size_t feature_code_length, size_t feature_length){
    unsigned char a1[feature_code_length];
    unsigned char *b=feature_code;
    memcpy(a1, sequence_code, feature_code_length);
    unsigned char right_overhang=feature_length % 4;

    if (right_overhang){
        a1[feature_code_length-1] = a1[feature_code_length-1] & (0xff << (8-2*right_overhang));        
    }
    int length=feature_code_length;
    unsigned char *a=a1;
    if(length >= 8){
        uint64_t *a64=(uint64_t*) a;
        uint64_t *b64=(uint64_t*) b;
        for (int i=0; i<length/8; i++){
            if (a64[i] != b64[i]){
                return feature_code_length+1;
            }
        }
        if (length % 8 == 0){
            return 0;
        }
        a+=8*(length/8);
        b+=8*(length/8);
        length=length%8;
    }
    if(length >= 4){
        const uint32_t *a32=(uint32_t*) a;
        const uint32_t *b32=(uint32_t*) b;
        for (int i=0; i<length/4; i++){
            if (a32[i] != b32[i]){
                return feature_code_length+1;
            }
        }
        if (length % 4 == 0){
            return 0;
        }
        a+=4*(length/4);
        b+=4*(length/4);
        length=length%4;
    }
    if (length >= 2){
        const uint16_t *a16=(uint16_t*) a;
        const uint16_t *b16=(uint16_t*) b;
        for (int i=0;i<length/2; i++){
            if (a16[i] != b16[i]){
                return feature_code_length+1;
            }
        }
        if (length % 2 == 0){
            return 0;
        }
        a+=2*(length/2);
        b+=2*(length/2);
        length=length%2;
    }
    for (int i=0;i<length; i++){
        if (a[i] != b[i]){
            return length+1;
        }
    }
    return 0;
}
int fuzzy_matching_codes(unsigned char *sequence_code, unsigned char *feature_code, size_t feature_code_length, size_t feature_length, int maxHammingDistance){
    int mismatches=0;
    unsigned char a1[feature_code_length];
    unsigned char *b=feature_code;
    memcpy(a1, sequence_code, feature_code_length);
    unsigned char right_overhang=feature_length % 4;
    if (right_overhang){
        a1[feature_code_length-1] = a1[feature_code_length-1] & (0xff << (8-2*right_overhang));        
    }
    unsigned char *a=a1;
    int length=feature_code_length;
    if(length >= 8){
        const uint64_t *a64=(uint64_t*) a;
        const uint64_t *b64=(uint64_t*) b;
        for (int i=0; i<length/8; i++){
            if (a64[i] != b64[i]){
                if(mismatches==maxHammingDistance){
                    return feature_code_length+1;
                }
                uint64_t diff=a64[i]^b64[i];
                unsigned char *diff8=(unsigned char*)&diff;
                mismatches+=diff2Hamming[diff8[0]]+diff2Hamming[diff8[1]]+diff2Hamming[diff8[2]]+diff2Hamming[diff8[3]] + diff2Hamming[diff8[4]]+diff2Hamming[diff8[5]]+diff2Hamming[diff8[6]]+diff2Hamming[diff8[7]];
                if (mismatches > maxHammingDistance){
                    return feature_code_length+1;
                }
            }
        }
        if (length % 8 == 0){
            return mismatches;
        }
        a+=8*(length/8);
        b+=8*(length/8);
        length=length%8;
    }
    if (length >= 4 ){
        const int last=8*(length/8);
        const uint32_t *a32=(uint32_t*) a;
        const uint32_t *b32=(uint32_t*) b;
        for (int i=last/4; i<length/4; i++){
            if (a32[i] != b32[i]){
                if(mismatches==maxHammingDistance){
                    return feature_code_length+1;
                }
                uint32_t diff=a32[i]^b32[i];
                unsigned char *diff8=(unsigned char*)&diff;
                mismatches+=diff2Hamming[diff8[0]]+diff2Hamming[diff8[1]]+diff2Hamming[diff8[2]]+diff2Hamming[diff8[3]];
                if (mismatches > maxHammingDistance){
                    return feature_code_length+1;
                }
            }
        }
        if (length % 4 == 0){
            return mismatches;
        }
        a+=4*(length/4);
        b+=4*(length/4);
        length=length%4;
        
    }
    if (length >= 2){
        const uint16_t *a16=(uint16_t*) a;
        const uint16_t *b16=(uint16_t*) b;
        const int last=4*(length/4);
        for (int i=last/2;i<length/2; i++){
            if (a16[i] != b16[i]){
                if(mismatches==maxHammingDistance){
                    return feature_code_length+1;
                }
                uint16_t diff=a16[i]^b16[i];
                unsigned char *diff8=(unsigned char*)&diff;
                mismatches+=diff2Hamming[diff8[0]]+diff2Hamming[diff8[1]];  
                if (mismatches > maxHammingDistance){
                    return feature_code_length+1;
                }   
            }
        }
        if (length % 2 == 0){
            return mismatches;
        }
        a+=2*(length/2);
        b+=2*(length/2);
        length=length%2;
    }
    const int last=2*(length/2);
    for (int i=last;i<length; i++){
        if (a[i] != b[i]){
            if(mismatches==maxHammingDistance){
                return feature_code_length+1;
            }
            mismatches+=diff2Hamming[a[i]^b[i]];
            if (mismatches > maxHammingDistance){
                return feature_code_length+1;
            }
        }
    }   
    return mismatches;
}

int find_matches_in_sub_arrays(unsigned char *sequence_code, unsigned char *feature_code, size_t sequence_code_length, size_t feature_code_length, size_t feature_length, int maxHammingDistance, int *best_offset){
    int offset=0;
    int length= (sequence_code_length > feature_code_length) ? sequence_code_length : feature_code_length;
    int minHammingDistance=length+1;
    *best_offset=0;
    while (sequence_code_length - offset >= feature_code_length){
        if (!maxHammingDistance){
            if (!find_matching_codes(sequence_code+offset, feature_code, feature_code_length, feature_length)){
                *best_offset=offset;
                return 0;
            }
        }
        else{
            int hammingDistance=fuzzy_matching_codes(sequence_code+offset, feature_code, feature_code_length, feature_length, maxHammingDistance);
            if (hammingDistance < minHammingDistance){
                minHammingDistance=hammingDistance;
                *best_offset=offset;
            }
            //if we have found a perfect match return immediately
            if  (!minHammingDistance){
                *best_offset=offset;
                return 0;
            }   
        }
        offset++;
    }
    return minHammingDistance;
}

static int find_matches_at_code_offset(unsigned char *sequence_code,
                                       unsigned char *feature_code,
                                       size_t sequence_code_length,
                                       size_t feature_code_length,
                                       size_t feature_length,
                                       int maxHammingDistance,
                                       int code_offset){
    if (code_offset < 0) return maxHammingDistance + 1;
    if ((size_t)code_offset + feature_code_length > sequence_code_length){
        return maxHammingDistance + 1;
    }
    if (!find_matching_codes(sequence_code + code_offset, feature_code, feature_code_length, feature_length)){
        return 0;
    }
    return fuzzy_matching_codes(sequence_code + code_offset, feature_code, feature_code_length, feature_length, maxHammingDistance);
}

int checkSequenceAndCorrectForN(char *line, char *corrected_lines[], char *buffer,int sequence_length, int maxN){
    int nCount=0;
    int indices[maxN > 0 ? maxN : 1];
    corrected_lines[0]=line;
    for (int i=0; i<sequence_length; i++){
        if (line[i] == 'N'){
            if (nCount >= maxN) return 0;
            indices[nCount++]=i;
            
        }
        else if (line[i] != 'A' && line[i] != 'C' && line[i] != 'G' && line[i] != 'T'){
            return 0;
        }
    }
    if (!nCount){
        return 1;
    }
    char line_copy[LINE_LENGTH];
    strcpy(line_copy, line);
    return generate_sequences(line_copy, sequence_length, indices, &buffer, 0, nCount, corrected_lines, 0);
}

char* printToBuffer(char *string, int sequence_length, char *buffer){
    for (int i=0; i<sequence_length; i++){
        buffer[i]=string[i];
    }
    buffer[sequence_length]='\0';
    return buffer + sequence_length+1;
}

int generate_sequences(char* string, int string_length, int *indices, char **output, int index, int number_of_indices, char *output_indices[], 
int number_of_outputs) {
    static char bases[] = "ACGT";
    //base case when index is equal to number of indices
    if (index == number_of_indices) {
        printToBuffer(string, string_length, *output);
        output_indices[number_of_outputs++]=*output;
        *output += string_length + 1;
        return number_of_outputs;
    }
    //when the index is less than the number of indices
    for (int i = 0; i < 4; i++) {
        string[indices[index]] = bases[i];  
        number_of_outputs=generate_sequences(string, string_length, indices, output, index+1, number_of_indices, output_indices, number_of_outputs);
    }
    return number_of_outputs;
}
int simple_code_search(feature_arrays *features, char *sequence){
    const int string_length=strlen(sequence);
    unsigned char code[string_length/2+1];
    memset(code, 0, string_length/2+1);
    const int sequence_code_length=string2code(sequence,string_length, code);
    for (int i=0; i<features->number_of_features; i++){
        const int feature_code_length=features->feature_code_lengths[i];
        if (sequence_code_length != feature_code_length){
            continue;
        }
        if (find_matching_codes(code, features->feature_codes[i], sequence_code_length, features->feature_lengths[i])== 0){
            return i+1;
        }
    }
    return 0;
}
int simple_hash_search(feature_arrays *features, char *sequence){
    const int string_length=strlen(sequence);
    const int feature_sequence_length=features->feature_lengths[0];
    if (string_length < feature_sequence_length) return 0;

    int result = feature_lookup_seq(sequence, feature_sequence_length);
    if (result) return result;

    for (int i=0; i<features->number_of_mismatched_features; i++){
        char *query=sequence;
        char *feature=features->feature_sequences[features->mismatched_feature_indices[i]];
        while (*query == *feature){
            query++;
            feature++;
        }
        if (!*feature){
            return features->mismatched_feature_indices[i]+1;
        }
    }
    return 0;
}

int simple_search(feature_arrays *features, char *line){
    if (features->number_of_features < 150){
        for (int i=0; i<features->number_of_features; i++){
            char *query=line;
            char *feature=features->feature_sequences[i];
            //DEBUG_PRINT( "Comparing %s %s\n", query, feature);
            while (*query == *feature){
                query++;
                feature++;
            }
            if (!*feature){
                return i+1;
            }
        }
        return 0;
    }
    return simple_hash_search(features, line);    
}

static int exactCorrectFeature(char *line, feature_arrays *features, int maxN){
    int exact_feature = simple_search(features, line);
    if (exact_feature){
        return exact_feature;
    }

    const size_t length=strlen(line)-1;
    // Even with N expansion disabled, the original sequence needs one slot.
    const int max_alts = maxN > 0 ? (4 << ((maxN-1)*2)) : 1;
    char buffer[(length+1) * max_alts];
    char *corrected_seqs[max_alts];
    int nAlts=checkSequenceAndCorrectForN(line, corrected_seqs, buffer, length, maxN);
    if (nAlts <= 0){
        return 0;
    }

    int found_feature = 0;
    for (int i = 0; i < nAlts; i++){
        int feature_index = simple_search(features, corrected_seqs[i]);
        if (!feature_index){
            continue;
        }
        if (!found_feature){
            found_feature = feature_index;
        } else if (found_feature != feature_index){
            // Multiple equally exact alternatives after N-expansion: ambiguous.
            return 0;
        }
    }

    return found_feature;
}

static inline int adaptive_query_max_hamming(const feature_arrays *features,
                                             int max_hamming_distance,
                                             int best_hamming_distance,
                                             uint32_t best_feature) {
    int q = (best_hamming_distance <= max_hamming_distance) ? best_hamming_distance : max_hamming_distance;
    if (q < 0) q = 0;
    if (best_feature == 0 || !features) {
        return q;
    }
    if (q == 1 &&
        features->feature_no_ambiguity_le1 &&
        features->feature_no_ambiguity_le1[best_feature - 1]) {
        return 0;
    }
    if (q == 2 &&
        features->feature_no_ambiguity_le2 &&
        features->feature_no_ambiguity_le2[best_feature - 1]) {
        return 1;
    }
    return q;
}

int simple_hamming_search(feature_arrays *features, char *line, int maxHammingDistance, int *hamming_distance){  
    if (features->number_of_mismatched_features == 0 &&
        features->common_length > 0 &&
        (int)strlen(line) >= features->common_length) {
        /* Policy: exact hash first, then <=1 cumulative hash, then <=2. */
        int exact_feature = simple_hash_search(features, line);
        if (exact_feature) {
            *hamming_distance = 0;
            return exact_feature;
        }
        if (maxHammingDistance <= 0) {
            *hamming_distance = maxHammingDistance + 1;
            return 0;
        }

        const int have_le1 = features->feature_hamming_le1_enabled;
        const int have_le2 = features->feature_hamming_le2_enabled;
        const seq_key_mode_t mode = features->code_hash_mode;
        uint32_t payload = 0;
        if (mode == SEQ_KEY_64) {
            uint64_t key = seq_encode_64_fixed(line, features->common_length);
            if (have_le1) {
                payload = seq_hash_get_64(&features->feature_hamming_le1_hash, key);
            }
            if (payload == 0 && have_le2 && maxHammingDistance >= 2) {
                payload = seq_hash_get_64(&features->feature_hamming_le2_hash, key);
            }
        } else {
            seq128_t key = seq_encode_128_fixed(line, features->common_length);
            if (have_le1) {
                payload = seq_hash_get_128(&features->feature_hamming_le1_hash, key);
            }
            if (payload == 0 && have_le2 && maxHammingDistance >= 2) {
                payload = seq_hash_get_128(&features->feature_hamming_le2_hash, key);
            }
        }

        if (maxHammingDistance >= 1 && have_le1) {
            if (payload && (((payload >> 29u) & 0x3u) <= 1u)) {
                const int payload_hamming = (int)((payload >> 29u) & 0x3u);
                const int payload_ambiguous = ((payload & 0x80000000u) != 0u);
                const int payload_feature = (int)(payload & 0x1FFFFFFFu);
                *hamming_distance = payload_hamming;
                if (!payload_ambiguous && payload_feature > 0 && payload_hamming <= maxHammingDistance) {
                    return payload_feature;
                }
                /* Ambiguous payload at best distance is terminal. */
                return 0;
            }
            if (maxHammingDistance == 1) {
                /* <=1 table is complete for this ceiling. */
                *hamming_distance = maxHammingDistance + 1;
                return 0;
            }
        }

        if (maxHammingDistance >= 2 && have_le2) {
            if (payload && (((payload >> 29u) & 0x3u) <= 2u)) {
                const int payload_hamming = (int)((payload >> 29u) & 0x3u);
                const int payload_ambiguous = ((payload & 0x80000000u) != 0u);
                const int payload_feature = (int)(payload & 0x1FFFFFFFu);
                *hamming_distance = payload_hamming;
                if (!payload_ambiguous && payload_feature > 0 && payload_hamming <= maxHammingDistance) {
                    return payload_feature;
                }
                return 0;
            }
            /* <=2 table is complete for this ceiling. */
            *hamming_distance = maxHammingDistance + 1;
            return 0;
        }
    }

    int exact_feature = simple_search(features, line);
    if (exact_feature) {
        *hamming_distance = 0;
        return exact_feature;
    }

    int ambiguous=0;
    int bestFeature=0;
    /* Keep >max as the no-match sentinel so callers can distinguish
     * no hit from true ambiguity. */
    int bestHammingDistance=maxHammingDistance+1;
    for (int i=0; i<features->number_of_features; i++){
        char *query=line;
        char *feature=features->feature_sequences[i];
        int hammingDistance=0;
        
        //DEBUG_PRINT( "Comparing %s %s\n", query, feature);
        while (*query && *feature){
            if (*query != *feature){
                hammingDistance++;
                if (hammingDistance > maxHammingDistance){
                    break;
                }
            }
            query++;
            feature++;
        }
        if (!*feature){
        if (hammingDistance == bestHammingDistance){
            if(bestFeature){
                ambiguous=1;
            }
            else{
                bestFeature=i+1;
                bestHammingDistance=hammingDistance;
                ambiguous=0;
            }
        }
        else if (hammingDistance < bestHammingDistance){
           bestFeature=i+1;
           bestHammingDistance=hammingDistance;
           ambiguous=0;
        }
        }
    }
    *hamming_distance=bestHammingDistance;
    if (bestHammingDistance <= maxHammingDistance && !ambiguous){
        return bestFeature;
    }
    return 0;
}
/* A missing entry in a complete cumulative prehash rules out a match. Use
 * this only as a negative filter: possible hits still take the original
 * search, preserving its frame/feature order and ambiguity decisions. */
static int pf_broad_search_may_match(
    const feature_arrays *features,
    unsigned char codes[][LINE_LENGTH / 2 + 1], const int *code_lengths,
    int max_hamming)
{
    const int length = features->common_length;
    if (features->number_of_features < 150 ||
        features->number_of_mismatched_features != 0 ||
        length <= 0 || length > MAX_FEATURE_SEQUENCE_LENGTH || length % 4 != 0)
        return 1;
    const seq_hash_t *table = NULL;
    if (max_hamming == 0) table = &features->feature_code_hash;
    else if (max_hamming == 1 && features->feature_hamming_le1_enabled)
        table = &features->feature_hamming_le1_hash;
    else if (max_hamming == 2 && features->feature_hamming_le2_enabled)
        table = &features->feature_hamming_le2_hash;
    else return 1;
    const seq_key_mode_t mode = features->code_hash_mode;
    if ((mode == SEQ_KEY_64 && !table->h64) ||
        (mode != SEQ_KEY_64 && !table->h128)) return 1;

    const int bytes = length / 4;
    char query[MAX_FEATURE_SEQUENCE_LENGTH + 1];
    for (int frame = 0; frame < 4; ++frame) {
        for (int offset = 0; offset + bytes <= code_lengths[frame]; ++offset) {
            /* Decode the same packed windows as the old scan, including its
             * zero-padded final byte. Do not silently change short-tail rules. */
            code2string(codes[frame] + offset, query, bytes);
            const uint32_t hit = mode == SEQ_KEY_64
                ? seq_hash_get_64(table, seq_encode_64_fixed(query, length))
                : seq_hash_get_128(table, seq_encode_128_fixed(query, length));
            if (hit) return 1; // Ambiguous payloads also require the old search.
        }
    }
    return 0;
}

int find_feature_match_single(feature_arrays *features, char *lineR2, int maxHammingDistance,int *bestScore, char **matching_sequence, uint16_t *match_position){
    // convert lineR2 to 4 codes
    // do a quick check to see if there is a perfect match the constant feature
    //int best_feature=simple_search_code(features, lineR2, constant_offset);
    unsigned char codes[4][LINE_LENGTH/2+1];
    int code_lengths[4];
    string2all_codes(lineR2, codes, code_lengths);
    if (!pf_broad_search_may_match(features, codes, code_lengths, maxHammingDistance))
        return 0;
    int best_feature=0;
    /* Keep >max as the no-match sentinel so callers can distinguish
     * true ambiguity (<=max with feature_index=0) from no hit. */
    int bestHammingDistance=maxHammingDistance+1; 
    int best_sequence_offset=0;
    int ambiguous=0;
    const int use_offsets = (use_feature_offset_array && feature_offsets && feature_offsets_count >= features->number_of_features);
    if (use_offsets) {
        pf_trace_feature_offsets_emit(features);
    }
    for (int i=0; i<4; i++){
        for (int j=0; j<features->number_of_features; j++){
            int code_offset=0;
            int hammingDistance;
            if (use_offsets) {
                /* feature_offsets is 0-based; index j corresponds to feature index (j+1) */
                int expected_offset = feature_offsets[j];
                if (expected_offset < 0 || expected_offset < i) {
                    continue;
                }
                int delta = expected_offset - i;
                if (delta % 4 != 0) {
                    continue;
                }
                code_offset = delta / 4;
                hammingDistance = find_matches_at_code_offset(codes[i], features->feature_codes[j], code_lengths[i], features->feature_code_lengths[j], features->feature_lengths[j], maxHammingDistance, code_offset);
            } else {
                hammingDistance = find_matches_in_sub_arrays(codes[i], features->feature_codes[j], code_lengths[i], features->feature_code_lengths[j],features->feature_lengths[j], maxHammingDistance, &code_offset);
            }
            if (!hammingDistance){
                *bestScore=0;
                best_feature=j+1;
                *matching_sequence=lineR2+i+code_offset*4;
                *match_position = i+code_offset*4;
                return best_feature;
            }
            if (hammingDistance < bestHammingDistance){
                best_feature=j+1;
                bestHammingDistance=hammingDistance;
                best_sequence_offset=i+4*code_offset;
                ambiguous=0;
            }
            else if (hammingDistance == bestHammingDistance){
                if (best_feature){
                    ambiguous=1;
                }
                else{
                    best_feature=j+1;
                    best_sequence_offset=i+4*code_offset;
                    ambiguous=0;
                }
            }
        }
    }
    if (bestHammingDistance <= maxHammingDistance){
        *bestScore=bestHammingDistance;
        *matching_sequence=lineR2+best_sequence_offset;
        *match_position=best_sequence_offset;
        if (!ambiguous){
            return best_feature;
        }
        return 0;
    }
    return 0;
}
int find_feature_match_parallel(feature_arrays *features, char *lineR2, int maxHammingDistance, int nThreads, int *bestScore, char **matching_sequence, uint16_t *match_position){
    // convert lineR2 to 4 codes
    // do a quick check to see if there is a perfect match the constant feature
    //int best_feature=simple_search_code(features, lineR2, constant_offset);
    nThreads=(nThreads > 4) ? 4 : nThreads;
    nThreads=(nThreads < 1) ? 1 : nThreads;
    if (nThreads==1){
        return find_feature_match_single(features, lineR2, maxHammingDistance, bestScore, matching_sequence, match_position);
    }
    unsigned char codes[4][LINE_LENGTH/2+1];
    int code_lengths[4];
    string2all_codes(lineR2, codes, code_lengths);

    int best_feature=0;
    /* Keep >max as the no-match sentinel so callers can distinguish
     * true ambiguity (<=max with feature_index=0) from no hit. */
    int bestFeatureDistance=maxHammingDistance+1;
    int bestHammingDistances[4]={maxHammingDistance+1,maxHammingDistance+1,maxHammingDistance+1,maxHammingDistance+1};
    int best_code_offsets[4]={0,0,0,0};
    int ambiguous[4]={0,0,0,0};
    int best_match[4]={0,0,0,0};
    int exact_match[4]={0,0,0,0};
    int exact_feature[4]={0,0,0,0};
    int exact_code_offset[4]={0,0,0,0};
    const int use_offsets = (use_feature_offset_array && feature_offsets && feature_offsets_count >= features->number_of_features);
    if (use_offsets) {
        pf_trace_feature_offsets_emit(features);
    }
    #pragma omp parallel for num_threads(nThreads) schedule(static)
    for (int i=0; i<4; i++){
        int local_best_match=0;
        int local_best_hamming=maxHammingDistance+1;
        int local_best_code_offset=0;
        int local_ambiguous=0;
        int local_exact_match=0;
        int local_exact_feature=0;
        int local_exact_code_offset=0;

        for (int j=0; j<features->number_of_features; j++){
            int code_offset=0;
            int hammingDistance;
            if (use_offsets) {
                /* feature_offsets is 0-based; index j corresponds to feature index (j+1) */
                int expected_offset = feature_offsets[j];
                if (expected_offset < 0 || expected_offset < i) {
                    continue;
                }
                int delta = expected_offset - i;
                if (delta % 4 != 0) {
                    continue;
                }
                code_offset = delta / 4;
                hammingDistance = find_matches_at_code_offset(codes[i], features->feature_codes[j], code_lengths[i], features->feature_code_lengths[j], features->feature_lengths[j], maxHammingDistance, code_offset);
            } else {
                hammingDistance = find_matches_in_sub_arrays(codes[i], features->feature_codes[j], code_lengths[i], features->feature_code_lengths[j],features->feature_lengths[j], maxHammingDistance, &code_offset);
            }
            if (!hammingDistance){
                local_exact_match=1;
                local_exact_feature=j+1;
                local_exact_code_offset=code_offset;
                break;
            }
            if (hammingDistance < local_best_hamming){
                local_best_match=j+1;
                local_best_hamming=hammingDistance;
                local_best_code_offset=code_offset;
                local_ambiguous=0;
            }
            else if (hammingDistance == local_best_hamming){
                if (local_best_match){
                    local_ambiguous=1;
                }
                else{
                    local_ambiguous=0;
                    local_best_match=j+1;
                    local_best_code_offset=code_offset;
                    local_best_hamming=hammingDistance;
                }
            }
        }
        exact_match[i]=local_exact_match;
        exact_feature[i]=local_exact_feature;
        exact_code_offset[i]=local_exact_code_offset;
        best_match[i]=local_best_match;
        bestHammingDistances[i]=local_best_hamming;
        best_code_offsets[i]=local_best_code_offset;
        ambiguous[i]=local_ambiguous;
    }
    for (int i=0; i<4; i++){
        if (exact_match[i]){
            *bestScore=0;
            best_feature=exact_feature[i];
            *matching_sequence=lineR2+i+exact_code_offset[i]*4;
            *match_position=i+exact_code_offset[i]*4;
            return best_feature;
        }
    }
    //find the best hamming distance - if there is a perfect match return immediately
    char multiAmbiguous=0;
    int best_code_offset=0;
    int best_i=0;
    for (int i=0; i<4; i++){
        if (!best_match[i]){
            continue;
        }
        if (bestHammingDistances[i] < bestFeatureDistance){
            bestFeatureDistance=bestHammingDistances[i];
            best_feature=best_match[i];
            best_code_offset=best_code_offsets[i];
            multiAmbiguous=ambiguous[i]; //reset ambiguous flag
            best_i=i;
        }
        else if (bestHammingDistances[i] == bestFeatureDistance){
            if (best_feature ){
                multiAmbiguous=1;
            }
            else{
                best_feature=best_match[i];
                bestFeatureDistance=bestHammingDistances[i];
                best_code_offset=best_code_offsets[i];
                best_i=i;
                multiAmbiguous=ambiguous[i];
            }
        }
    }
    if (bestFeatureDistance <= maxHammingDistance){
        *bestScore=bestFeatureDistance;
        *matching_sequence=lineR2+best_i+best_code_offset*4;
        *match_position=best_i+best_code_offset*4;
        if (!multiAmbiguous){
            return best_feature;
        }
        return 0;
    }
    return 0;
}
void update_feature_counts(char *barcodeString, char *umi, uint32_t feature_index, data_structures *hashes,  memory_pool_collection *pools){ 
    unsigned char code[barcode_code_length];
    string2code(barcodeString, barcode_length, code);
    update_feature_counts_from_code(code, umi, feature_index, hashes, pools);
}
static void update_umi_evidence(unsigned char *code, char *umi, uint32_t feature_index,
                                data_structures *hashes, memory_pool_collection *pools,
                                const pf_read_quality *quality);

static void count_read(unsigned char *code, char *umi, uint32_t feature_index,
                       data_structures *hashes, memory_pool_collection *pools,
                       const pf_read_quality *quality) {
    pf_trace_counts_init_once();
    if (pf_trace_counts_enabled) {
        char bcode_str[FEATURE_LABEL_SIZE(barcode_code_length)];
        char umi_str[umi_length + 1];
        int trace = 0;
        code2string(code, bcode_str, barcode_code_length);
        if (!pf_trace_counts_list) {
            trace = 1;
        } else if (pf_trace_list_contains(pf_trace_counts_list, bcode_str)) {
            trace = 1;
        }
        if (trace) {
            strncpy(umi_str, umi, (size_t)umi_length);
            umi_str[umi_length] = '\0';
            fprintf(pf_trace_counts_fp,
                    "COUNT bc=%s umi=%s feat=%u\n",
                    bcode_str, umi_str, feature_index);
        }
    }
    update_umi_evidence(code, umi, feature_index, hashes, pools, quality);
    uint32_t key = feature_barcode_key(code, barcode_code_length);
    khint_t k = kh_get(u32ptr, hashes->filtered_hash, key);
    feature_counts *s;

    if (k == kh_end(hashes->filtered_hash)) {
        // Logic for a NEW barcode
        s = (feature_counts*) allocate_memory_from_pool(pools->feature_counts_pool);
        if (s == NULL) return; // Error check

        memcpy(s->sequence_code, code, barcode_code_length);

        // NEW: Initialize the inner hash table for this barcode's counts.
        s->counts = kh_init(u32u32);
        if (s->counts == NULL) {
            fprintf(stderr, "Fatal: khash creation for counts failed.\n");
            exit(EXIT_FAILURE);
        }

        int ret;
        khint_t kh = kh_put(u32ptr, hashes->filtered_hash, key, &ret);
        kh_val(hashes->filtered_hash, kh) = s;

        // For a new entry, the count for this feature is 1.
        int ret2;
        khint_t kh2 = kh_put(u32u32, s->counts, feature_index, &ret2);
        kh_val(s->counts, kh2) = 1;
        // The total count (at index 0) is also 1.
        khint_t kh3 = kh_put(u32u32, s->counts, 0, &ret2);
        kh_val(s->counts, kh3) = 1;

    } else {
        s = (feature_counts*)kh_val(hashes->filtered_hash, k);
        // Logic for an EXISTING barcode
        // 1. Increment the specific feature's count
        khint_t k2 = kh_get(u32u32, s->counts, feature_index);
        uint32_t current_count = 1;
        if (k2 != kh_end(s->counts)) {
            current_count = kh_val(s->counts, k2) + 1;
            kh_val(s->counts, k2) = current_count;
        } else {
            int ret;
            khint_t kh2 = kh_put(u32u32, s->counts, feature_index, &ret);
            kh_val(s->counts, kh2) = current_count;
        }

        // 2. Increment the total count stored at key '0'
        khint_t k3 = kh_get(u32u32, s->counts, 0);
        uint32_t total = 1;
        if (k3 != kh_end(s->counts)) {
            total = kh_val(s->counts, k3) + 1;
            kh_val(s->counts, k3) = total;
        } else {
            int ret;
            khint_t kh3 = kh_put(u32u32, s->counts, 0, &ret);
            kh_val(s->counts, kh3) = total;
        }
    }
}
void update_feature_counts_from_code(unsigned char *code, char *umi, uint32_t feature_index,
                                     data_structures *hashes, memory_pool_collection *pools) {
    count_read(code, umi, feature_index, hashes, pools, NULL);
}

static void pf_umi_add_count(feature_umi_counts *entry, uint32_t feature, uint32_t count) {
    if (!entry->counts && (entry->inline_feature == 0 || entry->inline_feature == feature)) {
        entry->inline_feature = feature;
        entry->inline_count += count;
        return;
    }
    if (!entry->counts) {
        entry->counts = kh_init(u32u32);
        if (!entry->counts) { perror("UMI feature counter allocation"); exit(EXIT_FAILURE); }
        int absent;
        khint_t k = kh_put(u32u32, entry->counts, entry->inline_feature, &absent);
        if (absent < 0) { perror("UMI feature counter insertion"); exit(EXIT_FAILURE); }
        kh_val(entry->counts, k) = entry->inline_count;
    }
    int absent;
    khint_t k = kh_put(u32u32, entry->counts, feature, &absent);
    if (absent < 0) { perror("UMI feature counter insertion"); exit(EXIT_FAILURE); }
    if (absent) kh_val(entry->counts, k) = count;
    else kh_val(entry->counts, k) += count;
}

void update_umi_counts(unsigned char *code, char *umi, uint32_t feature_index,
                       data_structures *hashes, memory_pool_collection *pools) {
    update_umi_evidence(code, umi, feature_index, hashes, pools, NULL);
}

static void update_umi_evidence(unsigned char *code, char *umi, uint32_t feature_index,
                                data_structures *hashes, memory_pool_collection *pools,
                                const pf_read_quality *quality) {
    unsigned char code8[8] = {0};
    memcpy(code8, code, barcode_code_length);
    string2code(umi, umi_length, code8 + barcode_code_length);
    uint64_t key;
    memcpy(&key, code8, sizeof(key));
    khint_t k = kh_get(u64ptr, hashes->sequence_umi_hash, key);
    feature_umi_counts *entry;
    if (k == kh_end(hashes->sequence_umi_hash)) {
        entry = allocate_memory_from_pool(pools->feature_umi_counts_pool);
        if (!entry) return;
        memset(entry, 0, sizeof(*entry));
        memcpy(entry->sequence_umi_code, code8, sizeof(code8));
        int absent;
        k = kh_put(u64ptr, hashes->sequence_umi_hash, key, &absent);
        kh_val(hashes->sequence_umi_hash, k) = entry;
    } else entry = kh_val(hashes->sequence_umi_hash, k);
    pf_umi_add_count(entry, feature_index, 1);
    if (quality) pf_quality_add(hashes, key, feature_index, quality);
}

/* Traversal may reach a feature through several raw UMIs. Keep membership
 * separate from the uint32_t sum, so even wraparound cannot append twice. */
typedef struct pf_touched_features {
    size_t size;
    uint32_t *ids;
    unsigned char *seen;
} pf_touched_features;

static inline void add_support(uint32_t *counts, pf_touched_features *active,
                               uint32_t feature, uint32_t reads) {
    if (active && !active->seen[feature] && reads) {
        active->seen[feature] = 1;
        active->ids[active->size++] = feature;
    }
    counts[feature] += reads;
}

static int compare_feature_ids(const void *a, const void *b) {
    uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b;
    return (x > y) - (x < y);
}

static char accumulate_umi(feature_umi_counts *entry, uint32_t *counts, data_structures *hashes) {
    if (!entry || entry->visited) return 0;
    if (entry->counts) {
        for (khint_t j = kh_begin(entry->counts); j != kh_end(entry->counts); ++j) {
            if (kh_exist(entry->counts, j) && kh_key(entry->counts, j) > 0)
                add_support(counts, hashes->touched, kh_key(entry->counts, j), kh_val(entry->counts, j));
        }
    } else if (entry->inline_feature > 0) {
        add_support(counts, hashes->touched, entry->inline_feature, entry->inline_count);
    }
    entry->visited = 1;
    return 1;
}

char check_neighbor(uint64_t code64, uint32_t *counts, data_structures *hashes) {
    khint_t k = kh_get(u64ptr, hashes->sequence_umi_hash, code64);
    if (k == kh_end(hashes->sequence_umi_hash)) return 0;
    return accumulate_umi(kh_val(hashes->sequence_umi_hash, k), counts, hashes);
}

int find_neighbors(uint64_t key64, uint64_t *neighbors, uint32_t *counts, data_structures *hashes){
    return feature_umi_neighbors(key64, barcode_code_length, umi_length,
                                 neighbors, counts, hashes, check_neighbor);
}

/* Freeze outright victories before awarding any tied UMI. Include only
 * groups that pass the same total read floor as the identical-UMI vote. */
static khash_t(u64u32) *outright_wins(const khash_t(u64ptr) *raw, uint16_t minimum) {
    khash_t(u64u32) *wins = kh_init(u64u32);
    if (!wins) return NULL;
    for (khint_t k = kh_begin(raw); k != kh_end(raw); ++k) {
        if (!kh_exist(raw, k)) continue;
        const feature_umi_counts *u = kh_val(raw, k);
        uint32_t winner = u->inline_feature;
        uint64_t total = u->inline_count;
        if (u->counts) {
            uint32_t best = 0;
            total = winner = 0;
            for (khint_t i = kh_begin(u->counts); i != kh_end(u->counts); ++i) {
                if (!kh_exist(u->counts, i) || !kh_key(u->counts, i)) continue;
                const uint32_t reads = kh_val(u->counts, i);
                total += reads;
                if (reads > best) {
                    best = reads;
                    winner = kh_key(u->counts, i);
                } else if (reads == best) {
                    winner = 0;
                }
            }
        }
        if (!winner || total <= minimum) continue;
        const uint64_t cell = feature_barcode_key(u->sequence_umi_code, barcode_code_length);
        int ret;
        khint_t pos = kh_put(u64u32, wins, (cell << 32) | winner, &ret);
        if (ret < 0 || (!ret && kh_val(wins, pos) == UINT32_MAX)) {
            kh_destroy(u64u32, wins);
            return NULL;
        }
        if (ret) kh_val(wins, pos) = 0;
        ++kh_val(wins, pos);
    }
    return wins;
}

static int add_deduped_count(khash_t(u32u32)* temp_deduped_hash, uint32_t *clique_counts,
                              const pf_touched_features *active,
                              uint16_t stringency, uint16_t min_counts, pf_umi_policy policy,
                              uint64_t key, const struct pf_quality_table *quality,
                              const khash_t(u64u32) *wins);

static void reset_umi_visits(khash_t(u64ptr) *raw) {
    for (khint_t k = kh_begin(raw); k != kh_end(raw); ++k) {
        if (kh_exist(raw, k)) ((feature_umi_counts *)kh_val(raw, k))->visited = 0;
    }
}

int find_deduped_counts(data_structures *hashes, khash_t(u32ptr)* barcode_to_deduped_counts,
                        uint16_t stringency, uint16_t min_counts, pf_umi_policy policy) {
    const int legacy = policy.mode == PF_UMI_LEGACY;
    if (pf_umi_uses_raw(policy.mode) && stringency != 1) return -1;
    if (!pf_umi_uses_seed(policy.mode) && policy.seed) return -1;
    if (pf_umi_uses_quality(policy.mode) && hashes->quality_failed) return -1;
    // A previous pass over the same raw counts may have used a different mode.
    reset_umi_visits(hashes->sequence_umi_hash);
    khash_t(u64u32) *wins = NULL;
    if (policy.mode == PF_UMI_CORROBORATED) {
        wins = outright_wins(hashes->sequence_umi_hash, min_counts);
        if (!wins) return -1;
    }
    pf_umi_groups groups = {0};
    int status = 0;
    const size_t slots = (size_t)number_of_features + 1;
    uint32_t *clique_counts = calloc(slots, sizeof(*clique_counts));
    pf_touched_features active = {0, calloc(slots, sizeof(uint32_t)), calloc(slots, 1)};
    uint64_t multi_feature_umis = 0;
    
    // Create tracking set for barcodes that might need cleanup (empty after deduping)
    khash_t(u32ptr) *empty_candidates = kh_init(u32ptr);
    if (!clique_counts || !active.ids || !active.seen || !empty_candidates) {
        kh_destroy(u64u32, wins);
        free(clique_counts);
        free(active.ids);
        free(active.seen);
        kh_destroy(u32ptr, empty_candidates);
        return -1;
    }
    hashes->touched = &active;
    pf_trace_dedup_init_once();
    pf_trace_dedup_count_init_once();
    if (pf_trace_dedup_count_enabled) {
        pf_trace_dedup_count1 = 0;
        pf_trace_dedup_count2 = 0;
    }
    const uint32_t trace_key1 = 0xbc43274bU; /* CAGTAGCTCAATGTTA */
    const uint32_t trace_key2 = 0xcb4b2fb9U; /* GTGCAGTTCAGTTAGT */

    khint_t k;
    for (k = kh_begin(hashes->sequence_umi_hash); k != kh_end(hashes->sequence_umi_hash); ++k) {
        if (!kh_exist(hashes->sequence_umi_hash, k)) continue;
        uint64_t lookup_key = kh_key(hashes->sequence_umi_hash, k);
        feature_umi_counts *umi_counts = (feature_umi_counts*)kh_val(hashes->sequence_umi_hash, k);
        
        if (umi_counts->counts) ++multi_feature_umis;
        if (umi_counts->visited) continue;
        if (legacy && pf_group_legacy_component(hashes->sequence_umi_hash, k, &groups)) {
            status = -1;
            break;
        }

        uint32_t bcode_key = feature_barcode_key(umi_counts->sequence_umi_code, barcode_code_length);
        khint_t k3 = kh_get(u32ptr, hashes->filtered_hash, bcode_key);
        if (k3 != kh_end(hashes->filtered_hash)) {
            feature_counts *s = (feature_counts*)kh_val(hashes->filtered_hash, k3);
            // Get or create the inner hash table for this barcode's deduped counts
            uint32_t s_key = feature_barcode_key(s->sequence_code, barcode_code_length);
            khint_t k4 = kh_get(u32ptr, barcode_to_deduped_counts, s_key);
            khash_t(u32u32)* temp_deduped_hash;
            if (k4 == kh_end(barcode_to_deduped_counts)) {
                temp_deduped_hash = kh_init(u32u32);
                int ret;
                khint_t kh = kh_put(u32ptr, barcode_to_deduped_counts, s_key, &ret);
                kh_val(barcode_to_deduped_counts, kh) = temp_deduped_hash;
                if (pf_trace_dedup_count_enabled) {
                    if (s_key == trace_key1) {
                        pf_trace_dedup_count1++;
                    } else if (s_key == trace_key2) {
                        pf_trace_dedup_count2++;
                    }
                }
            } else {
                temp_deduped_hash = (khash_t(u32u32)*)kh_val(barcode_to_deduped_counts, k4);
            }
            // All destinations in this component have the same cell barcode.
            // Connected casts one pooled vote. Legacy votes once per occupied UMI.
            for (size_t i = 1; i <= (legacy ? groups.size : 1); ++i) {
                if (legacy) {
                    const pf_umi_destination *dest = &groups.nodes[i];
                    if (!dest->head) continue;
                    lookup_key = kh_key(hashes->sequence_umi_hash, dest->bucket);
                    for (size_t j = dest->head; j; j = groups.votes[j].next) {
                        const pf_umi_vote *vote = &groups.votes[j];
                        add_support(clique_counts, &active, vote->feature, vote->reads);
                    }
                } else if (pf_umi_uses_raw(policy.mode)) {
                    // Only the current raw UMI contributes, including all its guides.
                    accumulate_umi(umi_counts, clique_counts, hashes);
                } else {
                    find_connected_component(lookup_key, clique_counts, hashes);
                }
                // Match the dense scan's insertion and trace order.
                if (active.size > 1 && (!stringency || pf_trace_dedup_enabled))
                    qsort(active.ids, active.size, sizeof(*active.ids), compare_feature_ids);
                int trace = 0;
                char bcode_str[FEATURE_LABEL_SIZE(barcode_code_length)];
                char umi_str[4 * umi_code_length + 1];
                if (pf_trace_dedup_enabled) {
                    unsigned char *code8 = (unsigned char *)&lookup_key;
                    code2string(code8, bcode_str, barcode_code_length);
                    code2string(code8 + barcode_code_length, umi_str, umi_code_length);
                    if (pf_trace_dedup_count_enabled) {
                        if (pf_trace_dedup_count_bc1[0] &&
                            strcmp(bcode_str, pf_trace_dedup_count_bc1) == 0) {
                            pf_trace_dedup_count1++;
                        } else if (pf_trace_dedup_count_bc2[0] &&
                                   strcmp(bcode_str, pf_trace_dedup_count_bc2) == 0) {
                            pf_trace_dedup_count2++;
                        }
                    }
                    if (!pf_trace_dedup_list ||
                        pf_trace_list_contains(pf_trace_dedup_list, bcode_str)) {
                        trace = 1;
                        fprintf(pf_trace_dedup_fp,
                                "DEDUP clique bc=%s umi=%s\n",
                                bcode_str, umi_str);
                        fprintf(pf_trace_dedup_fp, "  counts:");
                        for (size_t j = 0; j < active.size; ++j) {
                            int i = (int)active.ids[j];
                            if (clique_counts[i]) {
                                fprintf(pf_trace_dedup_fp, " %d:%u", i, clique_counts[i]);
                            }
                        }
                        fprintf(pf_trace_dedup_fp, "\n");
                    }
                }
                if (trace) {
                    pf_trace_dedup_active = 1;
                    pf_trace_dedup_barcode = bcode_str;
                    pf_trace_dedup_umi = umi_str;
                } else {
                    pf_trace_dedup_active = 0;
                    pf_trace_dedup_barcode = NULL;
                    pf_trace_dedup_umi = NULL;
                }
                pf_current_dedup_barcode_key = s_key;
                status = add_deduped_count(temp_deduped_hash, clique_counts, &active, stringency, min_counts,
                                           policy, lookup_key, hashes->quality, wins);
                for (size_t j = 0; j < active.size; ++j) {
                    const uint32_t id = active.ids[j];
                    clique_counts[id] = 0;
                    active.seen[id] = 0;
                }
                active.size = 0;
                pf_current_dedup_barcode_key = 0;
                if (trace) {
                    pf_trace_dedup_active = 0;
                    pf_trace_dedup_barcode = NULL;
                    pf_trace_dedup_umi = NULL;
                }
                if (status) break;
            }
            if (status) break;

            // If still empty after deduping, remember this barcode for cleanup
            if (kh_size(temp_deduped_hash) == 0) {
                int ret;
                khint_t kh2 = kh_put(u32ptr, empty_candidates, s_key, &ret);
                kh_val(empty_candidates, kh2) = NULL;
            }
        }
    }
    
    kh_destroy(u64u32, wins);
    hashes->touched = NULL;
    free(active.ids);
    free(active.seen);
    free(clique_counts);
    if (legacy) pf_free_umi_groups(&groups);
    if (status) {
        reset_umi_visits(hashes->sequence_umi_hash);
        kh_destroy(u32ptr, empty_candidates);
        return status;
    }
    // --- FINAL CLEAN-UP SWEEP ---
    // Remove barcodes that are truly empty after all deduping is complete
    if (pf_trace_dedup_count_enabled) {
        fprintf(pf_trace_dedup_fp,
                "DEDUP_KEY_COUNTS bc1=%s count=%llu bc2=%s count=%llu\n",
                pf_trace_dedup_count_bc1[0] ? pf_trace_dedup_count_bc1 : "-",
                pf_trace_dedup_count1,
                pf_trace_dedup_count_bc2[0] ? pf_trace_dedup_count_bc2 : "-",
                pf_trace_dedup_count2);
    }
    for (k = kh_begin(empty_candidates); k != kh_end(empty_candidates); ++k) {
        if (!kh_exist(empty_candidates, k)) continue;
        uint32_t bcode_key = kh_key(empty_candidates, k);
        khint_t k5 = kh_get(u32ptr, barcode_to_deduped_counts, bcode_key);
        if (k5 != kh_end(barcode_to_deduped_counts)) {
            khash_t(u32u32)* dedup_hash = (khash_t(u32u32)*)kh_val(barcode_to_deduped_counts, k5);
            if (dedup_hash && kh_size(dedup_hash) == 0) {
                /* Remove from main table and free inner hash */
                kh_del(u32ptr, barcode_to_deduped_counts, k5);
                kh_destroy(u32u32, dedup_hash);
            }
        }
    }
    kh_destroy(u32ptr, empty_candidates);
    fprintf(stderr, "[pf-umi-storage] entries=%llu inline=%llu multi_feature=%llu\n",
            (unsigned long long)kh_size(hashes->sequence_umi_hash),
            (unsigned long long)(kh_size(hashes->sequence_umi_hash) - multi_feature_umis),
            (unsigned long long)multi_feature_umis);
    return 0;
}

void find_connected_component(uint64_t start_key, uint32_t *counts, data_structures *hashes){
    uint64_t neighbors[umi_length*3];
    clear_queue(hashes->neighbors_queue);
    enqueue(hashes->neighbors_queue, start_key);
    while (!is_empty(hashes->neighbors_queue)) {
        uint64_t code = dequeue(hashes->neighbors_queue);
        check_neighbor(code,counts,hashes);
        int neighbor_count=find_neighbors(code,neighbors, counts, hashes);
        //if (neighbor_count) DEBUG_PRINT( "Found %d neighbors\n",neighbor_count);
        for (int i = 0; i < neighbor_count; i++) {
            enqueue(hashes->neighbors_queue,neighbors[i]);
        }
    }
}
/**
 * @brief Calculates the winning feature based on UMI clique counts and stringency,
 * and updates a temporary hash table with the deduplicated count.
 *
 * @param temp_deduped_hash A temporary hash table mapping a feature_index to its deduped count.
 * @param clique_counts Read support by feature in the current UMI group.
 * @param policy Grouping and voting mode, with a seed for weighted draws.
 * @param key Packed cell barcode and raw UMI.
 * @param quality Optional evidence for tied leaders.
 * @param stringency The user-defined stringency for deduplication.
 * @param min_counts The minimum count threshold.
 */
static int add_deduped_count(khash_t(u32u32)* temp_deduped_hash, uint32_t *clique_counts,
                              const pf_touched_features *active,
                              uint16_t stringency, uint16_t min_counts, pf_umi_policy policy,
                              uint64_t key, const struct pf_quality_table *quality,
                              const khash_t(u64u32) *wins) {
    uint32_t winning_feature_index = 0;
    if (!stringency) {
        // RNA-seq strategy: any feature with enough counts gets a single deduped count.
        // This is a special case as it can increment multiple features.
        for (size_t j = 0; j < active->size; ++j) {
            const uint32_t i = active->ids[j];
            if (clique_counts[i] > min_counts) {
                khint_t k = kh_get(u32u32, temp_deduped_hash, i);
                uint32_t count = 1;
                if (k != kh_end(temp_deduped_hash)) {
                    count = kh_val(temp_deduped_hash, k) + 1;
                    kh_val(temp_deduped_hash, k) = count;
                } else {
                    int ret;
                    khint_t kh = kh_put(u32u32, temp_deduped_hash, i, &ret);
                    kh_val(temp_deduped_hash, kh) = count;
                }
            }
        }
        if (pf_trace_dedup_active) {
            uint32_t total_counts = 0;
            for (size_t j = 0; j < active->size; ++j) {
                const uint32_t i = active->ids[j];
                total_counts += clique_counts[i];
            }
            fprintf(pf_trace_dedup_fp,
                    "DEDUP winner bc=%s umi=%s winner=multi total=%u stringency=%u min_counts=%u\n",
                    pf_trace_dedup_barcode ? pf_trace_dedup_barcode : "-",
                    pf_trace_dedup_umi ? pf_trace_dedup_umi : "-",
                    total_counts, stringency, min_counts);
        }
        return 0; // Return early as the logic is different
    }

    uint32_t max_counts = 0, feature_index = 0;
    uint64_t total_counts = 0;
    int unique = 0;
    for (size_t j = 0; j < active->size; ++j) {
        const uint32_t i = active->ids[j];
        uint32_t reads = clique_counts[i];
        if (!reads) continue;
        total_counts += reads;
        if (reads > max_counts) {
            max_counts = reads;
            feature_index = i;
            unique = 1;
        } else if (reads == max_counts) {
            unique = 0;
        }
    }

    // Exclusive groups have no support outside the winning feature. Legacy
    // and unique require a sole leader at stringency 1, even for large panels.
    int passes;
    if (stringency >= 1000)
        passes = total_counts == max_counts;
    else if ((policy.mode == PF_UMI_LEGACY || policy.mode == PF_UMI_UNIQUE || wins) && stringency == 1)
        passes = 1;
    else
        passes = (uint64_t)max_counts * 1000 > total_counts * stringency;
    if (total_counts > min_counts) {
        if (policy.mode == PF_UMI_WEIGHTED) {
            winning_feature_index = total_counts == max_counts ? feature_index :
                pf_umi_pick(clique_counts, number_of_features, pf_umi_draw((const unsigned char *)&key, policy.seed, total_counts));
        } else if (pf_umi_uses_quality(policy.mode)) {
            int winner = unique ? (int)feature_index :
                pf_quality_pick(quality, key, clique_counts, max_counts, policy);
            if (winner < 0) return -1;
            winning_feature_index = (uint32_t)winner;
        } else if (wins && !unique) {
            const uint64_t cell = pf_current_dedup_barcode_key;
            uint32_t best = 0;
            for (size_t j = 0; j < active->size; ++j) {
                const uint32_t i = active->ids[j];
                if (clique_counts[i] != max_counts) continue;
                khint_t k = kh_get(u64u32, wins, (cell << 32) | (uint32_t)i);
                if (k == kh_end(wins)) continue;
                uint32_t n = kh_val(wins, k);
                if (n > best) {
                    best = n;
                    winning_feature_index = i;
                } else if (n == best) {
                    winning_feature_index = 0;
                }
            }
        } else if (unique && passes) {
            winning_feature_index = feature_index;
        }
    }

    // --- If a single winner was found, increment its count in the temporary hash table ---
    if (pf_trace_dedup_active) {
        fprintf(pf_trace_dedup_fp,
                "DEDUP winner bc=%s umi=%s winner=%u total=%llu max=%u unique=%d stringency=%u min_counts=%u\n",
                pf_trace_dedup_barcode ? pf_trace_dedup_barcode : "-",
                pf_trace_dedup_umi ? pf_trace_dedup_umi : "-",
                winning_feature_index,
                (unsigned long long)total_counts, max_counts, unique,
                stringency, min_counts);
    }
    if (winning_feature_index > 0) {
        khint_t k = kh_get(u32u32, temp_deduped_hash, winning_feature_index);
        uint32_t current_deduped_count = 1;
        if (k != kh_end(temp_deduped_hash)) {
            current_deduped_count = kh_val(temp_deduped_hash, k) + 1;
            kh_val(temp_deduped_hash, k) = current_deduped_count;
        } else {
            int ret;
            khint_t kh = kh_put(u32u32, temp_deduped_hash, winning_feature_index, &ret);
            kh_val(temp_deduped_hash, kh) = current_deduped_count;
        }
    }
    return 0;
}

static void pf_trace_validate_keys(data_structures *hashes, khash_t(u32ptr)* barcode_to_deduped_hash) {
    pf_trace_keys_init_once();
    if (!pf_trace_keys_enabled || !hashes || !hashes->filtered_hash || !barcode_to_deduped_hash) {
        return;
    }

    size_t filtered_total = 0;
    size_t filtered_mismatch = 0;
    khint_t k;
    for (k = kh_begin(hashes->filtered_hash); k != kh_end(hashes->filtered_hash); ++k) {
        if (!kh_exist(hashes->filtered_hash, k)) continue;
        filtered_total++;
        uint32_t key = kh_key(hashes->filtered_hash, k);
        feature_counts *entry = (feature_counts*)kh_val(hashes->filtered_hash, k);
        uint32_t derived = feature_barcode_key(entry->sequence_code, barcode_code_length);
        if (key != derived) {
            filtered_mismatch++;
            if (barcode_code_length <= (int)sizeof(uint32_t)) {
                unsigned char key_code[sizeof(uint32_t)];
                char key_barcode[FEATURE_LABEL_SIZE(barcode_code_length)];
                memcpy(key_code, &key, sizeof(uint32_t));
                code2string(key_code, key_barcode, barcode_code_length);
                fprintf(pf_trace_keys_fp,
                        "KEY_MISMATCH filtered key=0x%08x derived=0x%08x bc=%s\n",
                        key, derived, key_barcode);
            } else {
                fprintf(pf_trace_keys_fp,
                        "KEY_MISMATCH filtered key=0x%08x derived=0x%08x\n",
                        key, derived);
            }
        }
        if (pf_trace_keys_list) {
            char barcode[FEATURE_LABEL_SIZE(barcode_code_length)];
            code2string(entry->sequence_code, barcode, barcode_code_length);
            if (translate_NXT) translate_nxt_inplace(barcode, barcode_length);
            if (pf_trace_list_contains(pf_trace_keys_list, barcode)) {
                fprintf(pf_trace_keys_fp,
                        "KEY_OK filtered bc=%s key=0x%08x derived=0x%08x\n",
                        barcode, key, derived);
            }
        }
    }

    size_t dedup_total = 0;
    size_t dedup_missing = 0;
    size_t dedup_mismatch = 0;
    for (k = kh_begin(barcode_to_deduped_hash); k != kh_end(barcode_to_deduped_hash); ++k) {
        if (!kh_exist(barcode_to_deduped_hash, k)) continue;
        dedup_total++;
        uint32_t key = kh_key(barcode_to_deduped_hash, k);
        khint_t kf = kh_get(u32ptr, hashes->filtered_hash, key);
        if (kf == kh_end(hashes->filtered_hash)) {
            dedup_missing++;
            fprintf(pf_trace_keys_fp, "KEY_MISSING dedup key=0x%08x\n", key);
            continue;
        }
        feature_counts *entry = (feature_counts*)kh_val(hashes->filtered_hash, kf);
        uint32_t derived = feature_barcode_key(entry->sequence_code, barcode_code_length);
        if (derived != key) {
            dedup_mismatch++;
            fprintf(pf_trace_keys_fp,
                    "KEY_MISMATCH dedup key=0x%08x derived=0x%08x\n",
                    key, derived);
        }
        if (pf_trace_keys_list || pf_trace_keys_feature > 0) {
            char barcode[FEATURE_LABEL_SIZE(barcode_code_length)];
            code2string(entry->sequence_code, barcode, barcode_code_length);
            if (translate_NXT) translate_nxt_inplace(barcode, barcode_length);
            if (pf_trace_keys_list &&
                pf_trace_list_contains(pf_trace_keys_list, barcode)) {
                fprintf(pf_trace_keys_fp,
                        "KEY_DEDUP bc=%s key=0x%08x derived=0x%08x\n",
                        barcode, key, derived);
            }
            if (pf_trace_keys_feature > 0) {
                khash_t(u32u32) *deduped_hash =
                    (khash_t(u32u32)*)kh_val(barcode_to_deduped_hash, k);
                khint_t kfeat = kh_get(u32u32, deduped_hash,
                                       (uint32_t)pf_trace_keys_feature);
                if (kfeat != kh_end(deduped_hash)) {
                    fprintf(pf_trace_keys_fp,
                            "KEY_FEATURE bc=%s key=0x%08x feature=%d count=%u\n",
                            barcode, key, pf_trace_keys_feature,
                            kh_val(deduped_hash, kfeat));
                }
            }
        }
    }

    fprintf(pf_trace_keys_fp,
            "KEY_SUMMARY filtered_total=%zu filtered_mismatch=%zu dedup_total=%zu dedup_missing=%zu dedup_mismatch=%zu\n",
            filtered_total, filtered_mismatch, dedup_total, dedup_missing, dedup_mismatch);
}

/* moved to barcode_match.c */

/* Increment (and lazily allocate/resize) the histogram for one feature. */
static void update_feature_hist(vec_u32_t **feature_hist,
                                int feature_idx, int count)
{
    vec_u32_t *h = feature_hist[feature_idx];
    if (!h)
        h = feature_hist[feature_idx] = vec_u32_init();

    if (vec_u32_size(h) <= (size_t)count)
        vec_u32_set_size(h, count + 1);

    vec_u32_inc(h, count);
}

/* Build the cumulative histogram in slot 0 once all features are done. */
static void build_cumulative_feature_hist(feature_arrays *features,
                                          vec_u32_t **feature_hist)
{
    feature_hist[0] = vec_u32_init();
    if (!feature_hist[0])
        return;

    /* find maximum length */
    size_t max_len = 0;
    for (int i = 1; i <= features->number_of_features; ++i)
        if (feature_hist[i] && vec_u32_size(feature_hist[i]) > max_len)
            max_len = vec_u32_size(feature_hist[i]);

    vec_u32_set_size(feature_hist[0], max_len);
    for (size_t j = 0; j < max_len; ++j)
        vec_u32_set(feature_hist[0], j, 0);

    /* accumulate */
    for (int i = 1; i <= features->number_of_features; ++i) {
        vec_u32_t *h = feature_hist[i];
        if (!h) continue;
        for (size_t j = 0; j < vec_u32_size(h); ++j)
            vec_u32_set(feature_hist[0], j, vec_u32_get(feature_hist[0], j) + vec_u32_get(h, j));
    }
}

void printFeatureCounts(feature_arrays *features, int *deduped_counts, int *barcoded_counts, vec_u32_t **feature_hist, char *directory, data_structures *hashes, statistics *stats, khash_t(u32ptr)* barcode_to_deduped_hash, khash_t(strptr)* filtered_barcodes_hash){
    int total_deduped_counts = 0;
    int total_raw_counts = 0;
    char barcodes_file[FILENAME_LENGTH];
    char stats_file[FILENAME_LENGTH];

    memset(deduped_counts, 0, (features->number_of_features + 1) * sizeof(int));
    memset(barcoded_counts, 0, (features->number_of_features + 1) * sizeof(int));


    char output_directory[FILENAME_LENGTH];
    strcpy(output_directory, directory);
    if (filtered_barcodes_hash) {
        sprintf(output_directory, "%s/filtered", directory);
    }

    mkdir_p(output_directory);
    sprintf(barcodes_file, "%s/barcodes.txt", output_directory);
    sprintf(stats_file, "%s/stats.txt", output_directory);
    FILE *barcodesfp = fopen(barcodes_file, "w");
    if (barcodesfp == NULL) {
        fprintf(stderr, "Error opening barcodes file %s\n", barcodes_file);
        exit(1);
    }

    char matrix_file[LINE_LENGTH];
    sprintf(matrix_file, "%s/matrix.mtx", output_directory);
    FILE *matrixfp = fopen(matrix_file, "w");
    if (matrixfp == NULL) {
        fprintf(stderr, "Error opening matrix file %s\n", matrix_file);
        exit(1);
    }
    
    // --- Step 2: Calculate stats and write the Matrix Market header ---
    size_t number_of_features_seen = 0;
    size_t number_of_barcode_entries = 0;

    vec_u32_t *feature_richness_hist = vec_u32_init();

    khint_t k;
    for (k = kh_begin(barcode_to_deduped_hash); k != kh_end(barcode_to_deduped_hash); ++k) {
        if (!kh_exist(barcode_to_deduped_hash, k)) continue;
        uint32_t bcode_key = kh_key(barcode_to_deduped_hash, k);
        void *value = kh_val(barcode_to_deduped_hash, k);
        
        if (filtered_barcodes_hash) {
            char barcode[FEATURE_LABEL_SIZE(barcode_code_length)];
            code2string((unsigned char *)&bcode_key, barcode, barcode_code_length);
            if (translate_NXT) translate_nxt_inplace(barcode, barcode_length);
            if (!filtered_barcode_hash_contains(filtered_barcodes_hash, barcode)) {
                continue;
            }
        }
        number_of_barcode_entries++;
        khash_t(u32u32) *deduped_hash = (khash_t(u32u32)*)value;
        size_t n_features_in_barcode = kh_size(deduped_hash);
        number_of_features_seen += n_features_in_barcode;

        if (feature_richness_hist && n_features_in_barcode > 0) {
            if (vec_u32_size(feature_richness_hist) <= n_features_in_barcode) {
                vec_u32_set_size(feature_richness_hist, n_features_in_barcode + 1);
            }
            vec_u32_inc(feature_richness_hist, n_features_in_barcode);
        }
    }
    
    fprintf(matrixfp, "%%%%MatrixMarket matrix coordinate real general\n");
    fprintf(matrixfp, "%%metadata_json: {\"software_version\": \"assignBarcodes-0.1\", \"format_version\": 1}\n");
    fprintf(matrixfp, "%d %ld %ld\n", features->number_of_features, number_of_barcode_entries, number_of_features_seen);
    
    
    // --- Step 2.5: Calculate co-expression histograms for richness heat-map ---
    // A more direct approach to building the histograms.

    // Step 1: Find max co-occurrence and build an inverted index (feature -> barcodes).
    khash_t(u32ptr) *feature_to_barcodes_hash = kh_init(u32ptr);
    int global_max_cooccur = 0;

    int skipped_barcodes = 0;
    int processed_barcodes = 0;
    for (k = kh_begin(barcode_to_deduped_hash); k != kh_end(barcode_to_deduped_hash); ++k) {
        if (!kh_exist(barcode_to_deduped_hash, k)) continue;
        uint32_t barcode_key = kh_key(barcode_to_deduped_hash, k);
        void *deduped_hash_value = kh_val(barcode_to_deduped_hash, k);
        
        char barcode[FEATURE_LABEL_SIZE(barcode_code_length)];
        code2string((unsigned char *)&barcode_key, barcode, barcode_code_length);
        if (translate_NXT) translate_nxt_inplace(barcode, barcode_length);
        if (filtered_barcodes_hash) {
            if (!filtered_barcode_hash_contains(filtered_barcodes_hash, barcode)) {
                skipped_barcodes++;
                continue;
            }
        }
        processed_barcodes++;
        khash_t(u32u32) *features_in_barcode = (khash_t(u32u32)*)deduped_hash_value;
        size_t n_feats_in_bc = kh_size(features_in_barcode);
        if (n_feats_in_bc == 0) continue;
        if (n_feats_in_bc > global_max_cooccur) {
            global_max_cooccur = n_feats_in_bc;
        }

        khint_t kf;
        for (kf = kh_begin(features_in_barcode); kf != kh_end(features_in_barcode); ++kf) {
            if (!kh_exist(features_in_barcode, kf)) continue;
            uint32_t f_idx = kh_key(features_in_barcode, kf);
            if (f_idx <= 0) continue;

            khint_t kfb = kh_get(u32ptr, feature_to_barcodes_hash, f_idx);
            barcode_list_t *barcodes_for_feature;
            if (kfb == kh_end(feature_to_barcodes_hash)) {
                barcodes_for_feature = barcode_list_init();
                int ret;
                khint_t kh = kh_put(u32ptr, feature_to_barcodes_hash, f_idx, &ret);
                kh_val(feature_to_barcodes_hash, kh) = barcodes_for_feature;
            } else {
                barcodes_for_feature = (barcode_list_t*)kh_val(feature_to_barcodes_hash, kfb);
            }
            barcode_list_add(barcodes_for_feature, barcode_key);
        }
    }
    fprintf(stderr, "Skipped barcodes: %d\n", skipped_barcodes);
    fprintf(stderr, "Processed barcodes: %d\n", processed_barcodes);
    // Step 2: Allocate and zero the dense histogram matrix.
    int **coexpression_histograms =
        malloc((features->number_of_features + 1) * sizeof(int *));
    for (int i = 0; i <= features->number_of_features; ++i) {
        coexpression_histograms[i] =
                calloc(global_max_cooccur + 1, sizeof(int));
    }

    // Step 3: Populate the histogram matrix using the inverted index.
    for (k = kh_begin(feature_to_barcodes_hash); k != kh_end(feature_to_barcodes_hash); ++k) {
        if (!kh_exist(feature_to_barcodes_hash, k)) continue;
        uint32_t f_idx = kh_key(feature_to_barcodes_hash, k);
        barcode_list_t *barcodes = (barcode_list_t*)kh_val(feature_to_barcodes_hash, k);

        for (size_t i = 0; i < barcodes->n; ++i) {
            uint32_t bcode_key = barcodes->keys[i];
            khint_t kb = kh_get(u32ptr, barcode_to_deduped_hash, bcode_key);
            if (kb == kh_end(barcode_to_deduped_hash)) continue;
            khash_t(u32u32) *deduped_hash = (khash_t(u32u32)*)kh_val(barcode_to_deduped_hash, kb);
            int num_feats = kh_size(deduped_hash);

            if (num_feats > 0) {
                coexpression_histograms[f_idx][num_feats]++;
            }
        }
    }

    // Step 4: Set column 0 to the max co-occurrence for each feature.
    for (int i = 1; i <= features->number_of_features; ++i) {
        int row_max = 0;
        for (int j = global_max_cooccur; j >= 1; --j) {
            if (coexpression_histograms[i][j] > 0) {
                row_max = j;
                break;
            }
        }
        coexpression_histograms[i][0] = row_max;
    }

    // --- Clean up ---
    for (k = kh_begin(feature_to_barcodes_hash); k != kh_end(feature_to_barcodes_hash); ++k) {
        if (kh_exist(feature_to_barcodes_hash, k)) {
            barcode_list_destroy((barcode_list_t*)kh_val(feature_to_barcodes_hash, k));
        }
    }
    kh_destroy(u32ptr, feature_to_barcodes_hash);

    generate_heatmap(output_directory, features, coexpression_histograms);

    for (int i = 0; i <= features->number_of_features; ++i)
        free(coexpression_histograms[i]);
    free(coexpression_histograms);
    
    // --- Step 3: Iterate through all barcodes to write files and calculate final stats ---
    int total_barcodes=0;
    int total_excluded_barcodes=0;
    for (k = kh_begin(hashes->filtered_hash); k != kh_end(hashes->filtered_hash); ++k) {
        if (!kh_exist(hashes->filtered_hash, k)) continue;
        feature_counts *entry = (feature_counts*)kh_val(hashes->filtered_hash, k);
        
        khint_t k0 = kh_get(u32u32, entry->counts, 0);
        uint32_t total = (k0 != kh_end(entry->counts)) ? kh_val(entry->counts, k0) : 0;
        total_raw_counts += total;
        
        // --- Populate total_barcoded_counts (raw counts) ---
        khint_t kraw;
        for (kraw = kh_begin(entry->counts); kraw != kh_end(entry->counts); ++kraw) {
            if (!kh_exist(entry->counts, kraw)) continue;
            uint32_t feature_index = kh_key(entry->counts, kraw);
            if (feature_index > 0) { // Skip the total stored at index 0
                barcoded_counts[feature_index - 1] += kh_val(entry->counts, kraw);
            }
        }

        // Check if this barcode has any deduplicated counts
        uint32_t bcode_key = feature_barcode_key(entry->sequence_code, barcode_code_length);
        khint_t kdedup = kh_get(u32ptr, barcode_to_deduped_hash, bcode_key);
        if (kdedup != kh_end(barcode_to_deduped_hash)) {
            khash_t(u32u32)* deduped_hash = (khash_t(u32u32)*)kh_val(barcode_to_deduped_hash, kdedup);
            if (deduped_hash && kh_size(deduped_hash) > 0) {
                char barcode[FEATURE_LABEL_SIZE(barcode_code_length)];
                code2string(entry->sequence_code, barcode, barcode_code_length);
                if (translate_NXT) translate_nxt_inplace(barcode, barcode_length);
                if (filtered_barcodes_hash) {
                    if (!filtered_barcode_hash_contains(filtered_barcodes_hash, barcode)) {
                        total_excluded_barcodes++;
                        continue;
                    }
                }
                
                fprintf(barcodesfp, "%s\n", barcode);
                // Write its matrix entries
                khint_t kdedup_iter;
                for (kdedup_iter = kh_begin(deduped_hash); kdedup_iter != kh_end(deduped_hash); ++kdedup_iter) {
                    if (!kh_exist(deduped_hash, kdedup_iter)) continue;
                    uint32_t f_idx = kh_key(deduped_hash, kdedup_iter);
                    uint32_t deduped_count = kh_val(deduped_hash, kdedup_iter);

                    deduped_counts[f_idx - 1] += deduped_count;
                    int c = deduped_count;

                    update_feature_hist(feature_hist, f_idx, c);
                    fprintf(matrixfp, "%d %d %d\n", f_idx, total_barcodes + 1, deduped_count);
                    total_deduped_counts += deduped_count;
                }
                total_barcodes++;
            }
        }
    }
    
    // --- Step 3.5: Create cumulative histogram at index 0 ---
    build_cumulative_feature_hist(features, feature_hist);
    
    
    
    // --- Step 4: Final Cleanup ---
    // The barcode_to_deduped_hash is managed by the caller (finalize_processing)
    
    fclose(barcodesfp);
    fclose(matrixfp);
    fprintf(stderr,"closing matrix file\n");
    fprintf(stderr,"writing stats file\n");
    FILE *statsfp = fopen(stats_file, "w");
    fprintf (stderr, "Total feature counts %d\n", total_raw_counts);
    fprintf (stderr, "Total deduped feature counts %d\n", total_deduped_counts);
    fprintf (stderr, "Total barcodes %d\n", total_barcodes);
    fprintf (stderr, "Total excluded barcodes %d\n", total_excluded_barcodes);
    fprintf (stderr, "Total unique barcode UMIs %d\n", kh_size(hashes->sequence_umi_hash));
    fprintf (stderr, "Total whitelisted barcodes %d\n", kh_size(hashes->filtered_hash));
    fprintf (stderr,"Total feature counts %d total_unmatched_reads %ld\n", total_raw_counts, stats->total_unmatched_features);
    fprintf (stderr, "Percentage reads assigned to barcode %.4f\n", 100.0*(total_raw_counts/(double) (total_raw_counts+stats->total_unmatched_features)));
    fprintf (stderr, "Limited search fallback mode %s\n", feature_limited_fallback_mode ? "simple" : "full");
    fprintf (stderr, "Limited exact checks %zu\n", stats->limited_exact_checks);
    fprintf (stderr, "Limited exact hits %zu\n", stats->limited_exact_hits);
    fprintf (stderr, "Limited simple fallback calls %zu\n", stats->limited_simple_fallback_calls);
    fprintf (stderr, "Limited simple fallback hits %zu\n", stats->limited_simple_fallback_hits);
    fprintf (stderr, "Limited full fallback calls %zu\n", stats->limited_full_fallback_calls);
    fprintf (stderr, "Limited full fallback hits %zu\n", stats->limited_full_fallback_hits);
    fprintf (stderr, "Resolve calls total %zu\n", stats->resolve_calls_total);
    fprintf (stderr, "Resolve calls multi_alt %zu\n", stats->resolve_calls_multi_alt);
    fprintf (stderr, "Resolve outcomes total resolved=%zu no_hit=%zu too_many_n=%zu ambiguous_tie=%zu ambiguous_no_feature=%zu\n",
             stats->resolve_resolved,
             stats->resolve_no_hit,
             stats->resolve_too_many_n,
             stats->resolve_ambiguous_tie,
             stats->resolve_ambiguous_no_feature);
    fprintf (stderr, "Resolve outcomes multi_alt resolved=%zu no_hit=%zu too_many_n=%zu ambiguous_tie=%zu ambiguous_no_feature=%zu\n",
             stats->resolve_multi_alt_resolved,
             stats->resolve_multi_alt_no_hit,
             stats->resolve_multi_alt_too_many_n,
             stats->resolve_multi_alt_ambiguous_tie,
             stats->resolve_multi_alt_ambiguous_no_feature);
    fprintf (statsfp, "Total feature counts %d\n", total_raw_counts);
    fprintf (statsfp, "Total deduped feature counts %d\n", total_deduped_counts);
    fprintf (statsfp, "Total barcodes %d\n", total_barcodes);
    fprintf (statsfp, "Total excluded barcodes %d\n", total_excluded_barcodes);
    fprintf (statsfp, "Total unique barcode UMIs %d\n", kh_size(hashes->sequence_umi_hash));
    fprintf (statsfp, "Total whitelisted barcodes %d\n", kh_size(hashes->filtered_hash));
    fprintf (statsfp,"Total_unmatched_reads %ld\n", stats->total_unmatched_features);
    fprintf (statsfp, "Percentage reads assigned to barcode %.4f\n", 100.0*(total_raw_counts/(double) (total_raw_counts+stats->total_unmatched_features)));
    fprintf (statsfp, "Limited_search_fallback_mode %s\n", feature_limited_fallback_mode ? "simple" : "full");
    fprintf (statsfp, "Limited_exact_checks %zu\n", stats->limited_exact_checks);
    fprintf (statsfp, "Limited_exact_hits %zu\n", stats->limited_exact_hits);
    fprintf (statsfp, "Limited_simple_fallback_calls %zu\n", stats->limited_simple_fallback_calls);
    fprintf (statsfp, "Limited_simple_fallback_hits %zu\n", stats->limited_simple_fallback_hits);
    fprintf (statsfp, "Limited_full_fallback_calls %zu\n", stats->limited_full_fallback_calls);
    fprintf (statsfp, "Limited_full_fallback_hits %zu\n", stats->limited_full_fallback_hits);
    fprintf (statsfp, "Resolve_calls_total %zu\n", stats->resolve_calls_total);
    fprintf (statsfp, "Resolve_calls_multi_alt %zu\n", stats->resolve_calls_multi_alt);
    fprintf (statsfp, "Resolve_total_resolved %zu\n", stats->resolve_resolved);
    fprintf (statsfp, "Resolve_total_no_hit %zu\n", stats->resolve_no_hit);
    fprintf (statsfp, "Resolve_total_too_many_n %zu\n", stats->resolve_too_many_n);
    fprintf (statsfp, "Resolve_total_ambiguous_tie %zu\n", stats->resolve_ambiguous_tie);
    fprintf (statsfp, "Resolve_total_ambiguous_no_feature %zu\n", stats->resolve_ambiguous_no_feature);
    fprintf (statsfp, "Resolve_multi_alt_resolved %zu\n", stats->resolve_multi_alt_resolved);
    fprintf (statsfp, "Resolve_multi_alt_no_hit %zu\n", stats->resolve_multi_alt_no_hit);
    fprintf (statsfp, "Resolve_multi_alt_too_many_n %zu\n", stats->resolve_multi_alt_too_many_n);
    fprintf (statsfp, "Resolve_multi_alt_ambiguous_tie %zu\n", stats->resolve_multi_alt_ambiguous_tie);
    fprintf (statsfp, "Resolve_multi_alt_ambiguous_no_feature %zu\n", stats->resolve_multi_alt_ambiguous_no_feature);
    fclose(statsfp);

    if (feature_richness_hist) {
        plot_simple_histogram(output_directory, "feature_richness_histogram.html", "Feature Richness per Barcode", "Number of Distinct Features", "Frequency (Barcodes)", feature_richness_hist);
        vec_u32_destroy(feature_richness_hist);
    }
    if (feature_hist[0]) {
        plot_simple_histogram(output_directory, "feature_multiplicity_histogram.html", "Feature Multiplicity", "Deduplicated UMI Count", "Frequency", feature_hist[0]);
    }
        // After writing the text files, generate the heatmaps
    
    // --- Convert feature_hist (vec_u32_t**) to a dense matrix for the heatmap ---
    int max_len = 0;
    for (int i = 1; i <= features->number_of_features; i++) {
        if (feature_hist[i] && vec_u32_size(feature_hist[i]) > max_len) {
            max_len = vec_u32_size(feature_hist[i]);
        }
    }
    
    int max_deduped_count = (max_len > 0) ? max_len - 1 : 0;
    
    int **deduped_histograms =
        malloc((features->number_of_features + 1) * sizeof(int *));
    for (int i = 0; i <= features->number_of_features; ++i) {
        deduped_histograms[i] =
            calloc(max_deduped_count + 1, sizeof(int));
    }

    for (int i = 1; i <= features->number_of_features; ++i) {
        if (feature_hist[i]) {
            for (size_t j = 0; j < vec_u32_size(feature_hist[i]); j++) {
                deduped_histograms[i][j] = vec_u32_get(feature_hist[i], j);
            }
        }
    }

    // Now, use the populated deduped_histograms to get total counts and check the condition.
    int num_features_for_deduped_heatmap = 0;
    int temp_total_deduped_counts[features->number_of_features];
    for (int i = 0; i < features->number_of_features; ++i) {
        long feature_total = 0;
        // The histogram at index j stores the frequency of count j.
        // Sum j * frequency(j) to get the total counts for the feature.
        for (int j = 1; j <= max_deduped_count; j++) {
            feature_total += (long)j * deduped_histograms[i+1][j];
        }
        temp_total_deduped_counts[i] = feature_total;

        if (feature_total > min_heatmap) {
            num_features_for_deduped_heatmap++;
        }
    }

    if (num_features_for_deduped_heatmap < 2) {
        fprintf(stdout, "Skipping heatmap generation as there are fewer than 2 features with sufficient counts.\n");
    } else {
        generate_deduped_heatmap(output_directory, features, deduped_histograms, max_deduped_count, temp_total_deduped_counts, min_heatmap);

        // --- Step 2.5: Calculate feature richness histograms for heatmap ---
        // A more direct approach to building the histograms.

        // Step 1: Find max richness and build an inverted index (feature -> barcodes).
        khash_t(u32ptr) *feature_to_barcodes_hash = kh_init(u32ptr);
        int global_max_richness = 0;

        for (k = kh_begin(barcode_to_deduped_hash); k != kh_end(barcode_to_deduped_hash); ++k) {
            if (!kh_exist(barcode_to_deduped_hash, k)) continue;
            uint32_t barcode_key = kh_key(barcode_to_deduped_hash, k);
            void *deduped_hash_value = kh_val(barcode_to_deduped_hash, k);
            
            char barcode[FEATURE_LABEL_SIZE(barcode_code_length)];
            code2string((unsigned char *)&barcode_key, barcode, barcode_code_length);
            if (translate_NXT) translate_nxt_inplace(barcode, barcode_length);
            if (filtered_barcodes_hash) {
                if (!filtered_barcode_hash_contains(filtered_barcodes_hash, barcode))
                    continue;
            }

            khash_t(u32u32) *features_in_barcode = (khash_t(u32u32)*)deduped_hash_value;
            size_t n_feats_in_bc = kh_size(features_in_barcode);

            if (n_feats_in_bc == 0) continue;

            if (n_feats_in_bc > global_max_richness) {
                global_max_richness = n_feats_in_bc;
            }

            khint_t kf;
            for (kf = kh_begin(features_in_barcode); kf != kh_end(features_in_barcode); ++kf) {
                if (!kh_exist(features_in_barcode, kf)) continue;
                uint32_t f_idx = kh_key(features_in_barcode, kf);
                if (f_idx <= 0) continue;

                khint_t kfb = kh_get(u32ptr, feature_to_barcodes_hash, f_idx);
                barcode_list_t *barcodes_for_feature;
                if (kfb == kh_end(feature_to_barcodes_hash)) {
                    barcodes_for_feature = barcode_list_init();
                    int ret;
                    khint_t kh = kh_put(u32ptr, feature_to_barcodes_hash, f_idx, &ret);
                    kh_val(feature_to_barcodes_hash, kh) = barcodes_for_feature;
                } else {
                    barcodes_for_feature = (barcode_list_t*)kh_val(feature_to_barcodes_hash, kfb);
                }
                barcode_list_add(barcodes_for_feature, barcode_key);
            }
        }

        // Step 2: Allocate and zero the dense histogram matrix.
        int **richness_histograms =
            malloc((features->number_of_features + 1) * sizeof(int *));
        for (int i = 0; i <= features->number_of_features; ++i) {
            richness_histograms[i] =
                calloc(global_max_richness + 1, sizeof(int));
        }

        // Step 3: Populate the histogram matrix using the inverted index.
        for (k = kh_begin(feature_to_barcodes_hash); k != kh_end(feature_to_barcodes_hash); ++k) {
            if (!kh_exist(feature_to_barcodes_hash, k)) continue;
            uint32_t f_idx = kh_key(feature_to_barcodes_hash, k);
            barcode_list_t *barcodes = (barcode_list_t*)kh_val(feature_to_barcodes_hash, k);

            for (size_t i = 0; i < barcodes->n; ++i) {
                uint32_t bcode_key = barcodes->keys[i];
                khint_t kb = kh_get(u32ptr, barcode_to_deduped_hash, bcode_key);
                if (kb == kh_end(barcode_to_deduped_hash)) continue;
                khash_t(u32u32) *deduped_hash = (khash_t(u32u32)*)kh_val(barcode_to_deduped_hash, kb);
                int num_feats = kh_size(deduped_hash);

                if (num_feats > 0) {
                    richness_histograms[f_idx][num_feats]++;
                }
            }
        }

        // Step 4: Set column 0 to the max richness for each feature.
        for (int i = 1; i <= features->number_of_features; ++i) {
            int row_max = 0;
            for (int j = global_max_richness; j >= 1; --j) {
                if (richness_histograms[i][j] > 0) {
                    row_max = j;
                    break;
                }
            }
            richness_histograms[i][0] = row_max;
        }

        // --- Clean up ---
        for (k = kh_begin(feature_to_barcodes_hash); k != kh_end(feature_to_barcodes_hash); ++k) {
            if (kh_exist(feature_to_barcodes_hash, k)) {
                barcode_list_destroy((barcode_list_t*)kh_val(feature_to_barcodes_hash, k));
            }
        }
        kh_destroy(u32ptr, feature_to_barcodes_hash);

        generate_heatmap(output_directory, features, richness_histograms);

        for (int i = 0; i <= features->number_of_features; ++i)
            free(richness_histograms[i]);
        free(richness_histograms);
    }

    for (int i = 0; i <= features->number_of_features; ++i) {
        free(deduped_histograms[i]);
    }
    free(deduped_histograms);

    char features_file[LINE_LENGTH];
    sprintf(features_file,"%s/features.txt",output_directory);
    FILE *featuresfp=fopen(features_file,"w");
    if(!featuresfp){fprintf(stderr,"Error opening features file %s\n",features_file);exit(1);}
    for(int idx=0;idx<features->number_of_features;idx++)
        fprintf(featuresfp,"%s\n",features->feature_names[idx]);
    fclose(featuresfp);

    /* --- NEW: open the feature-per-cell CSV --- */
    char fpc_file[LINE_LENGTH];
    sprintf(fpc_file, "%s/feature_per_cell.csv", output_directory);
    FILE *fpcfp = fopen(fpc_file, "w");
    if (fpcfp == NULL) {
        fprintf(stderr, "Error opening feature_per_cell.csv\n");
        exit(1);
    }
    /* header */
    fprintf(fpcfp,
            "barcode,num_features,top_feature_index,total_deduped_umi\n");

    for (k = kh_begin(barcode_to_deduped_hash); k != kh_end(barcode_to_deduped_hash); ++k) {
        if (!kh_exist(barcode_to_deduped_hash, k)) continue;
        uint32_t barcode_key = kh_key(barcode_to_deduped_hash, k);
        void *deduped_hash_value = kh_val(barcode_to_deduped_hash, k);
        
        char barcode[FEATURE_LABEL_SIZE(barcode_code_length)];
        code2string((unsigned char *)&barcode_key, barcode, barcode_code_length);
        if (translate_NXT) translate_nxt_inplace(barcode, barcode_length);

        if (filtered_barcodes_hash) {
            if (!filtered_barcode_hash_contains(filtered_barcodes_hash, barcode)) {
                skipped_barcodes++;
                continue;
            }
        }
        processed_barcodes++;

        /* ------------------------------------
         *  Data for feature_per_cell.csv
         * ------------------------------------*/
        khash_t(u32u32) *features_in_barcode = (khash_t(u32u32)*)deduped_hash_value;
        size_t n_feats_in_bc = kh_size(features_in_barcode);

        uint32_t total_umi  = 0;
        uint32_t top_count  = 0;
        uint32_t top_feat   = 0;
        int tie = 0;

        khint_t kfeat;
        for (kfeat = kh_begin(features_in_barcode); kfeat != kh_end(features_in_barcode); ++kfeat) {
            if (!kh_exist(features_in_barcode, kfeat)) continue;
            uint32_t feat_idx = kh_key(features_in_barcode, kfeat);
            uint32_t feat_cnt = kh_val(features_in_barcode, kfeat);
            total_umi += feat_cnt;

            if (feat_cnt > top_count) {
                top_count = feat_cnt;
                top_feat  = feat_idx;
                tie = 0;
            } else if (feat_cnt == top_count) {
                tie = 1;
            }
        }
        if (tie) top_feat = 0;

        /* write the CSV line */
        fprintf(fpcfp, "%s,%zu,%u,%u\n",
                barcode, n_feats_in_bc, top_feat, total_umi);

        /* ------------------------------------ */
    }

    /* --- NEW: close CSV --- */
    fclose(fpcfp);
}

int find_closest_barcodes(unsigned char* code,unsigned char *corrected_codes, unsigned char *indices){
    int number_of_variants=0;
    for (int i=0; i<barcode_length; i++){
        unsigned char corrected_bases[3];
        //check whitelist for variant match
        int nmatches=find_variant_match(code, i, corrected_bases);
        if(nmatches){
            if (nmatches+number_of_variants > max_barcode_mismatches){
                return 0;
            }
            for (int j=0; j<nmatches && number_of_variants+j < max_barcode_mismatches; j++){
                memcpy(corrected_codes+(number_of_variants+j)*barcode_code_length, code, barcode_code_length);
                const int code_index = i / 4;
                corrected_codes[(number_of_variants+j)*barcode_code_length + code_index] = corrected_bases[j];
                indices[number_of_variants+j]=i;
            }
            number_of_variants+=nmatches;
        }
        if (number_of_variants > max_barcode_mismatches){
            return 0;
        }
    }
    return number_of_variants;
}
int find_variant_match(unsigned char *code, int sequence_index, unsigned char *corrected_bases ){
    const unsigned char index= sequence_index / 4;
    const unsigned char shift= 6-2*(sequence_index % 4);
    unsigned char mod_code[barcode_code_length];
    memcpy(mod_code, code, barcode_code_length);
    int number_of_variants=0; 
    for (unsigned char i=1; i<4; i++){
        unsigned char mod = code[index] ^ (i << shift );
        mod_code[index]=mod;
        uint32_t mod_key = feature_barcode_key(mod_code, barcode_code_length);
        khint_t k = kh_get(u32ptr, whitelist_hash, mod_key);
        if (k != kh_end(whitelist_hash)){
            corrected_bases[number_of_variants++]=mod;
        }
    }
    return number_of_variants;
}
static unsigned char *pending_quality(unmatched_barcodes_features_block *block,
                                      const memory_pool_collection *pools) {
    return (unsigned char *)block + pools->unmatched_barcodes_features_block_pool->block_size
           - sizeof(pf_read_quality);
}

static void count_rescued_read(unsigned char *code, unmatched_barcodes_features_block *block,
                               data_structures *hashes, memory_pool_collection *pools,
                               const sample_args *sample) {
    unmatched_barcodes_features entry;
    read_unmatched_barcodes_features_block(block, &entry);
    char umi[umi_length + 1];
    feature_decode_bases(entry.umi, umi, umi_length);
    pf_read_quality q;
    int use_quality = sample && pf_umi_uses_quality(sample->umi_policy.mode);
    if (use_quality) memcpy(&q, pending_quality(block, pools), sizeof(q));
    count_read(code, umi, entry.feature_index, hashes, pools, use_quality ? &q : NULL);
}

void process_pending_barcodes( data_structures *hashes, memory_pool_collection *pools, statistics *stats, double min_posterior, int legacy_cb_rescue, const sample_args *sample){
    unmatched_barcodes_features_block *current_entry_block = stats->unmatched_list.first_entry;

    /* A separate exact-input table cannot change when a rescue is applied. */
    if (legacy_cb_rescue || (sample && sample->exact_barcode_prior)) {
        while (current_entry_block != NULL) {
            unsigned char *retcode = find_best_posterior_match(current_entry_block, sample, min_posterior, stats, hashes);
            if (retcode != 0) {
                count_rescued_read(retcode, current_entry_block, hashes, pools, sample);
            }
            current_entry_block = current_entry_block->next;
        }
        return;
    }

    /* Default deterministic mode: evaluate all pending entries against frozen totals,
     * then apply accepted rescues in a separate pass. */
    typedef struct pending_rescue_selection {
        unmatched_barcodes_features_block *entry_block;
        unsigned char *barcode_code;
    } pending_rescue_selection;

    pending_rescue_selection *selections = NULL;
    size_t selections_n = 0;
    size_t selections_cap = 0;

    while (current_entry_block != NULL) {
        unsigned char *retcode = find_best_posterior_match(current_entry_block, sample, min_posterior, stats, hashes);
        if (retcode != 0) {
            if (selections_n == selections_cap) {
                size_t new_cap = (selections_cap == 0) ? 1024 : (selections_cap * 2);
                pending_rescue_selection *new_buf =
                    (pending_rescue_selection *)realloc(selections, new_cap * sizeof(*new_buf));
                if (!new_buf) {
                    fprintf(stderr, "WARNING: pending rescue selection buffer allocation failed; falling back to immediate legacy updates\n");
                    for (size_t i = 0; i < selections_n; i++) {
                        count_rescued_read(selections[i].barcode_code, selections[i].entry_block, hashes, pools, sample);
                    }
                    free(selections);

                    count_rescued_read(retcode, current_entry_block, hashes, pools, sample);

                    current_entry_block = current_entry_block->next;
                    while (current_entry_block != NULL) {
                        unsigned char *legacy_retcode =
                            find_best_posterior_match(current_entry_block, sample, min_posterior, stats, hashes);
                        if (legacy_retcode != 0) {
                            count_rescued_read(legacy_retcode, current_entry_block, hashes, pools, sample);
                        }
                        current_entry_block = current_entry_block->next;
                    }
                    return;
                }
                selections = new_buf;
                selections_cap = new_cap;
            }
            selections[selections_n].entry_block = current_entry_block;
            selections[selections_n].barcode_code = retcode;
            selections_n++;
        }
        current_entry_block = current_entry_block->next;
    }

    for (size_t i = 0; i < selections_n; i++) {
        count_rescued_read(selections[i].barcode_code, selections[i].entry_block, hashes, pools, sample);
    }
    free(selections);
}
unsigned char* find_best_posterior_match (unmatched_barcodes_features_block *entry_block, const sample_args *sample, double min_posterior, statistics *stats, data_structures *hashes){
    unmatched_barcodes_features entry_struct;
    unmatched_barcodes_features *entry=&entry_struct;
    read_unmatched_barcodes_features_block(entry_block, entry);
    if (!entry->feature_index){
        return 0;
    }
    double priors[max_barcode_mismatches+1];
    double evidence[max_barcode_mismatches+1];
    double total_counts_arr[max_barcode_mismatches+1];
    const double pseudocount = sample ? sample->barcode_pseudocount : 1.0;
    /* For the new priors, cancel a common quality factor before rounding.
     * E.g. 19.5 / 20 equals the cutoff 0.975, but scaling both weights by
     * the Q40 error rate can push their ratio above it. Preserve the
     * historical arithmetic for matched support with a full pseudocount. */
    int cancel_quality = (sample && sample->exact_barcode_prior) || pseudocount != 1.0;
    for (int i = 1; cancel_quality && i < entry->number_of_closest_barcodes; ++i)
        cancel_quality = entry->Qscores[i] == entry->Qscores[0];
    double total_evidence = 0.0;
    int trace = 0;
    char obs_barcode[FEATURE_LABEL_SIZE(barcode_code_length)];
    char umi_str[4 * umi_code_length + 1];
    pf_trace_rescue_init_once();
    if (pf_trace_rescue_enabled) {
        code2string(entry->barcode, obs_barcode, barcode_code_length);
        code2string(entry->umi, umi_str, umi_code_length);
        if (!pf_trace_rescue_list) {
            trace = 1;
        } else if (pf_trace_list_contains(pf_trace_rescue_list, obs_barcode)) {
            trace = 1;
        } else {
            for (int i = 0; i < entry->number_of_closest_barcodes; i++) {
                char cand_barcode[FEATURE_LABEL_SIZE(barcode_code_length)];
                unsigned char *cand = (entry->closest_barcodes) + i * barcode_code_length;
                code2string(cand, cand_barcode, barcode_code_length);
                if (pf_trace_list_contains(pf_trace_rescue_list, cand_barcode)) {
                    trace = 1;
                    break;
                }
            }
        }
    }
    for (int i=0; i<entry->number_of_closest_barcodes; i++){
        unsigned char *barcode = entry->closest_barcodes + i * barcode_code_length;
        const uint32_t key = feature_barcode_key(barcode, barcode_code_length);
        double total_counts = pseudocount;
        if (sample && sample->exact_barcode_prior) {
            if (hashes->exact_barcodes) {
                khint_t k = kh_get(u64u64, hashes->exact_barcodes, key);
                if (k != kh_end(hashes->exact_barcodes)) total_counts += kh_val(hashes->exact_barcodes, k);
            }
        } else {
            khint_t k = kh_get(u32ptr, hashes->filtered_hash, key);
            if (k != kh_end(hashes->filtered_hash)) {
                feature_counts *s = (feature_counts*)kh_val(hashes->filtered_hash, k);
                khint_t k0 = kh_get(u32u32, s->counts, 0);
                if (k0 != kh_end(s->counts)) total_counts += kh_val(s->counts, k0);
            }
        }
        total_counts_arr[i] = total_counts;
        priors[i] = cancel_quality ? 1.0 : pow(10, -0.1 * (entry->Qscores[i] - 33));
        evidence[i]=(double) total_counts * priors[i];
        total_evidence+=evidence[i];
    }
    if (trace) {
        fprintf(pf_trace_rescue_fp,
                "RESCUE obs=%s umi=%s feat=%u match_pos=%u nclose=%u min_post=%.6f\n",
                obs_barcode, umi_str, entry->feature_index, entry->match_position,
                entry->number_of_closest_barcodes, min_posterior);
        for (int i = 0; i < entry->number_of_closest_barcodes; i++) {
            char cand_barcode[FEATURE_LABEL_SIZE(barcode_code_length)];
            unsigned char *cand = (entry->closest_barcodes) + i * barcode_code_length;
            code2string(cand, cand_barcode, barcode_code_length);
            fprintf(pf_trace_rescue_fp,
                    "  cand[%d]=%s q=%u phred=%d total=%.17g prior=%.6e evidence=%.6e posterior=%.6e\n",
                    i, cand_barcode, (unsigned int)entry->Qscores[i],
                    (int)entry->Qscores[i] - 33, total_counts_arr[i],
                    priors[i], evidence[i],
                    (total_evidence > 0.0) ? (evidence[i] / total_evidence) : 0.0);
        }
    }
    for (int i = 0; total_evidence > 0 && i < entry->number_of_closest_barcodes; i++) {
        double posteriors = evidence[i] / total_evidence;
        if(posteriors > min_posterior){
            stats->pending_recovered++;
            if (trace) {
                char chosen_barcode[FEATURE_LABEL_SIZE(barcode_code_length)];
                unsigned char *chosen = (entry->closest_barcodes) + i * barcode_code_length;
                code2string(chosen, chosen_barcode, barcode_code_length);
                fprintf(pf_trace_rescue_fp,
                        "  chosen=%s posterior=%.6e\n",
                        chosen_barcode, posteriors);
            }
            return (entry->closest_barcodes) + i*barcode_code_length;
        }   
    }
    if (trace) {
        fprintf(pf_trace_rescue_fp, "  chosen=none\n");
    }
    return 0;
}
typedef struct {
    int feature_index;
    int hamming_distance;
    uint16_t match_position;
    const char *matching_sequence;
    char ambiguous;
} feature_match_candidate_t;

typedef void (*feature_match_eval_fn)(
    char *candidate,
    feature_arrays *features,
    int maxHammingDistance,
    int nThreads,
    int bestHammingDistance,
    int bestFeature,
    feature_match_candidate_t *out);

static void evaluate_feature_candidate_simple(
    char *candidate,
    feature_arrays *features,
    int maxHammingDistance,
    int nThreads,
    int bestHammingDistance,
    int bestFeature,
    feature_match_candidate_t *out)
{
    (void)nThreads;
    const int query_max_hamming = adaptive_query_max_hamming(
        features, maxHammingDistance, bestHammingDistance, (uint32_t)bestFeature);
    int myHammingDistance = query_max_hamming + 1;
    const int feature_index = simple_hamming_search(
        features, candidate, query_max_hamming, &myHammingDistance);

    out->feature_index = feature_index;
    out->hamming_distance = myHammingDistance;
    out->match_position = 0;
    out->matching_sequence = candidate;
    out->ambiguous = (feature_index == 0 && myHammingDistance <= query_max_hamming) ? 1 : 0;
}

static void evaluate_feature_candidate_parallel(
    char *candidate,
    feature_arrays *features,
    int maxHammingDistance,
    int nThreads,
    int bestHammingDistance,
    int bestFeature,
    feature_match_candidate_t *out)
{
    (void)bestHammingDistance;
    (void)bestFeature;
    int myHammingDistance = maxHammingDistance + 1;
    char *myMatchingSequence = NULL;
    uint16_t myMatchPosition = 0;
    const int feature_index = find_feature_match_parallel(
        features, candidate, maxHammingDistance, nThreads,
        &myHammingDistance, &myMatchingSequence, &myMatchPosition);

    out->feature_index = feature_index;
    out->hamming_distance = myHammingDistance;
    out->match_position = myMatchPosition;
    out->matching_sequence = myMatchingSequence ? myMatchingSequence : candidate;
    out->ambiguous = (feature_index == 0 && myHammingDistance <= maxHammingDistance) ? 1 : 0;
}

static int resolve_feature_over_n_alts(
    char **corrected_seqs,
    int nAlts,
    feature_arrays *features,
    int maxHammingDistance,
    int nThreads,
    feature_match_eval_fn evaluator,
    feature_match_candidate_t *best_out,
    char *ambiguous_out)
{
    feature_match_candidate_t best = {
        .feature_index = 0,
        .hamming_distance = maxHammingDistance + 1,
        .match_position = 0,
        .matching_sequence = NULL,
        .ambiguous = 0
    };
    char localAmbiguous = 0;

    for (int i = 0; i < nAlts; i++) {
        feature_match_candidate_t current = {
            .feature_index = 0,
            .hamming_distance = maxHammingDistance + 1,
            .match_position = 0,
            .matching_sequence = NULL,
            .ambiguous = 0
        };
        evaluator(
            corrected_seqs[i],
            features,
            maxHammingDistance,
            nThreads,
            best.hamming_distance,
            best.feature_index,
            &current);

        if (current.feature_index && current.hamming_distance == 0) {
            best = current;
            localAmbiguous = 0;
            break;
        }

        if (current.hamming_distance < best.hamming_distance) {
            best = current;
            // Strictly better match resets ambiguity state.
            localAmbiguous = 0;
        } else if (current.hamming_distance == best.hamming_distance) {
            if (best.feature_index && current.feature_index) {
                if (best.feature_index != current.feature_index) {
                    localAmbiguous = 1;
                }
            } else if (best.feature_index && current.ambiguous) {
                localAmbiguous = 1;
            }
        }
    }

    if (best_out) {
        *best_out = best;
    }
    if (ambiguous_out) {
        *ambiguous_out = localAmbiguous;
    }
    if (best.feature_index && !localAmbiguous && best.hamming_distance <= maxHammingDistance) {
        return best.feature_index;
    }
    return 0;
}

int simpleCorrectFeature(char *line, feature_arrays *features, int maxN, int maxHammingDistance, int *hamming_distance, statistics *stats){
    int best_feature = simple_search(features, line);
    *hamming_distance = 0;
    if (best_feature) {
        return best_feature;
    }

    const size_t length = strlen(line) - 1;
    const int max_alts = maxN > 0 ? (4 << ((maxN - 1) * 2)) : 1;
    char buffer[(length + 1) * max_alts];
    char *corrected_seqs[max_alts];
    int nAlts = checkSequenceAndCorrectForN(line, corrected_seqs, buffer, length, maxN);
    const int multi_alt = (nAlts > 1);
    if (nAlts <= 0) {
        *hamming_distance = maxHammingDistance + 1;
        pf_stats_record_resolve(stats, strchr(line, 'N') != NULL, PF_RESOLVE_REASON_TOO_MANY_N);
        return 0;
    }

    feature_match_candidate_t best = {
        .feature_index = 0,
        .hamming_distance = maxHammingDistance + 1,
        .match_position = 0,
        .matching_sequence = NULL,
        .ambiguous = 0
    };
    char myAmbiguous = 0;
    int resolved = resolve_feature_over_n_alts(
        corrected_seqs,
        nAlts,
        features,
        maxHammingDistance,
        1,
        evaluate_feature_candidate_simple,
        &best,
        &myAmbiguous);
    (void)myAmbiguous;
    *hamming_distance = best.hamming_distance;
    if (resolved) {
        pf_stats_record_resolve(stats, multi_alt, PF_RESOLVE_REASON_RESOLVED);
        return resolved;
    }
    if (myAmbiguous) {
        pf_stats_record_resolve(stats, multi_alt, PF_RESOLVE_REASON_AMBIGUOUS_TIE);
    } else if (best.hamming_distance <= maxHammingDistance) {
        pf_stats_record_resolve(stats, multi_alt, PF_RESOLVE_REASON_AMBIGUOUS_NO_FEATURE);
    } else {
        pf_stats_record_resolve(stats, multi_alt, PF_RESOLVE_REASON_NO_HIT);
    }
    return 0;
}
int checkAndCorrectFeature(char *line, feature_arrays *features,int maxHammingDistance, int nThreads, int *hamming_distance, char *matching_sequence, int maxN,char *ambiguous, uint16_t *match_position, statistics *stats){
    const size_t length=strlen(line)-1;
    const int max_alts = maxN > 0 ? (4 << ((maxN-1)*2)) : 1;
    char buffer[(length+1) * max_alts];
    char *corrected_seqs[max_alts];

    if (ambiguous) {
        *ambiguous = 0;
    }

    //return ambiguous if the hamming distance is non-zero but the feature is zero
    //return ambiguous if there are too many Ns ie. nAlts is zero - distinguish this by setting hamming distance to maxHammingDistance+1
    int nAlts=checkSequenceAndCorrectForN(line, corrected_seqs, buffer, length, maxN);
    const int multi_alt = (nAlts > 1);
    if (!nAlts){
        *hamming_distance=maxHammingDistance+1;
        if (ambiguous) {
            *ambiguous=1;
        }
        pf_stats_record_resolve(stats, strchr(line, 'N') != NULL, PF_RESOLVE_REASON_TOO_MANY_N);
        return 0;
    }

    feature_match_candidate_t best = {
        .feature_index = 0,
        .hamming_distance = maxHammingDistance + 1,
        .match_position = 0,
        .matching_sequence = NULL,
        .ambiguous = 0
    };
    char myAmbiguous = 0;
    int feature_index = resolve_feature_over_n_alts(
        corrected_seqs,
        nAlts,
        features,
        maxHammingDistance,
        nThreads,
        evaluate_feature_candidate_parallel,
        &best,
        &myAmbiguous);

    *hamming_distance = best.hamming_distance;
    if (ambiguous) {
        *ambiguous = myAmbiguous;
    }

    if (feature_index) {
        const size_t feature_len = (size_t)features->feature_lengths[feature_index - 1];
        const char *source = best.matching_sequence ? best.matching_sequence : line;
        memcpy(matching_sequence, source, feature_len);
        matching_sequence[feature_len] = '\0';
        if (match_position) {
            *match_position = best.match_position;
        }
        pf_stats_record_resolve(stats, multi_alt, PF_RESOLVE_REASON_RESOLVED);
        return feature_index;
    }
    if (myAmbiguous) {
        pf_stats_record_resolve(stats, multi_alt, PF_RESOLVE_REASON_AMBIGUOUS_TIE);
    } else if (best.hamming_distance <= maxHammingDistance) {
        pf_stats_record_resolve(stats, multi_alt, PF_RESOLVE_REASON_AMBIGUOUS_NO_FEATURE);
    } else {
        pf_stats_record_resolve(stats, multi_alt, PF_RESOLVE_REASON_NO_HIT);
    }
    return 0;
}

static int pf_hamming_search_fasthamming(
    const char *seq, int feat_len,
    feature_arrays *features, int maxHamming,
    int *out_hamming, int *out_ambiguous)
{
    unsigned char query_code[feat_len / 2 + 1];
    memset(query_code, 0, sizeof(query_code));
    int query_code_len = string2code((char *)seq, feat_len, query_code);
    int best_d = maxHamming + 1;
    int best_feat = 0;
    int n_best = 0;
    for (int i = 0; i < features->number_of_features; i++) {
        if (features->feature_code_lengths[i] != query_code_len) continue;
        int d = fuzzy_matching_codes(query_code, features->feature_codes[i],
                                     query_code_len, features->feature_lengths[i],
                                     maxHamming);
        if (d < best_d) {
            best_d = d;
            best_feat = i + 1;
            n_best = 1;
        } else if (d == best_d && (i + 1) != best_feat) {
            n_best++;
        }
        if (best_d == 0) break;
    }
    *out_hamming = best_d;
    if (n_best > 1) { *out_ambiguous = 1; return 0; }
    *out_ambiguous = 0;
    return (best_d <= maxHamming) ? best_feat : 0;
}

static int pf_single_offset_hash_search(
    const char *seq,
    int feat_len,
    feature_arrays *features,
    int maxHammingDistance,
    seq_hash_t *hot_d0,
    int *out_hamming,
    int *out_ambiguous)
{
    const int have_le1 = features->feature_hamming_le1_enabled;
    const int have_le2 = features->feature_hamming_le2_enabled;
    const seq_key_mode_t mode = features->code_hash_mode;
    const pf_lookup_strategy_t strategy = pf_get_lookup_strategy();

    *out_ambiguous = 0;

    if ((strategy >= PF_STRATEGY_HOT_D0 || use_hot_hash) && hot_d0) {
        uint32_t val = 0;
        if (mode == SEQ_KEY_64) {
            if (hot_d0->h64) {
                val = seq_hash_get_64(hot_d0, seq_encode_64_fixed(seq, feat_len));
            }
        } else if (hot_d0->h128) {
            val = seq_hash_get_128(hot_d0, seq_encode_128_fixed(seq, feat_len));
        }
        if (val && !(val & 0x80000000u)) {
            *out_hamming = 0;
            return (int)(val & 0x1FFFFFFFu);
        }
    }

    {
        const int idx = feature_lookup_seq(seq, feat_len);
        if (idx > 0) {
            if ((strategy >= PF_STRATEGY_HOT_D0 || use_hot_hash) && hot_d0) {
                hot_d0_insert(hot_d0, mode, seq, feat_len, (uint32_t)idx);
            }
            *out_hamming = 0;
            return idx;
        }
    }

    if (maxHammingDistance <= 0) {
        *out_hamming = maxHammingDistance + 1;
        return 0;
    }

    if (maxHammingDistance >= 1 && have_le1) {
        uint32_t payload = (mode == SEQ_KEY_64)
            ? seq_hash_get_64(&features->feature_hamming_le1_hash, seq_encode_64_fixed(seq, feat_len))
            : seq_hash_get_128(&features->feature_hamming_le1_hash, seq_encode_128_fixed(seq, feat_len));
        if (payload) {
            const int d = (int)((payload >> 29u) & 0x3u);
            const int amb = ((payload & 0x80000000u) != 0u);
            const int feat = (int)(payload & 0x1FFFFFFFu);
            *out_hamming = d;
            *out_ambiguous = amb;
            if (!amb && feat > 0 && d <= maxHammingDistance) {
                return feat;
            }
            return 0;
        }
        if (maxHammingDistance == 1) {
            *out_hamming = maxHammingDistance + 1;
            return 0;
        }
    }

    if (maxHammingDistance >= 2 && have_le2) {
        uint32_t payload = (mode == SEQ_KEY_64)
            ? seq_hash_get_64(&features->feature_hamming_le2_hash, seq_encode_64_fixed(seq, feat_len))
            : seq_hash_get_128(&features->feature_hamming_le2_hash, seq_encode_128_fixed(seq, feat_len));
        if (payload) {
            const int d = (int)((payload >> 29u) & 0x3u);
            const int amb = ((payload & 0x80000000u) != 0u);
            const int feat = (int)(payload & 0x1FFFFFFFu);
            *out_hamming = d;
            *out_ambiguous = amb;
            if (!amb && feat > 0 && d <= maxHammingDistance) {
                return feat;
            }
            return 0;
        }
        if (maxHammingDistance <= 2) {
            *out_hamming = maxHammingDistance + 1;
            return 0;
        }
    }

    if (maxHammingDistance > 2) {
        return pf_hamming_search_fasthamming(seq, feat_len, features,
                                             maxHammingDistance, out_hamming,
                                             out_ambiguous);
    }

    *out_hamming = maxHammingDistance + 1;
    return 0;
}

static int pf_search_hash_offsets(
    const char *read,
    int read_len,
    feature_arrays *features,
    int maxHammingDistance,
    int maxN,
    const int *offsets,
    int n_offsets,
    seq_hash_t *hot_d0,
    int *out_hamming,
    uint16_t *out_match_position)
{
    const int feat_len = features->common_length;
    int best_feat = 0;
    int best_d = maxHammingDistance + 1;
    uint16_t best_pos = 0;

    for (int oi = 0; oi < n_offsets; oi++) {
        const int off = offsets[oi];
        if (off < 0 || off + feat_len > read_len) {
            continue;
        }

        const char *subseq = read + off;
        int n_count = 0;
        int n_indices[maxN > 0 ? maxN : 1];
        int has_bad_base = 0;
        for (int p = 0; p < feat_len; p++) {
            char c = subseq[p];
            if (c == 'N' || c == 'n') {
                if (n_count >= maxN) {
                    has_bad_base = 1;
                    break;
                }
                n_indices[n_count++] = p;
            } else if (c != 'A' && c != 'C' && c != 'G' && c != 'T') {
                has_bad_base = 1;
                break;
            }
        }
        if (has_bad_base) {
            continue;
        }

        if (n_count == 0) {
            int d = maxHammingDistance + 1;
            int ambiguous = 0;
            int feat = pf_single_offset_hash_search(
                subseq, feat_len, features, maxHammingDistance, hot_d0, &d, &ambiguous);
            if (feat > 0 && d < best_d) {
                best_feat = feat;
                best_d = d;
                best_pos = (uint16_t)off;
                if (d == 0) {
                    break;
                }
            } else if ((feat > 0 && d == best_d && feat != best_feat) ||
                       (feat == 0 && ambiguous && d == best_d && d <= maxHammingDistance)) {
                best_feat = 0;
            }
            continue;
        }

        static const char bases[] = "ACGT";
        int n_alts = 1;
        for (int i = 0; i < n_count; i++) {
            n_alts *= 4;
        }

        char alt[MAX_FEATURE_SEQUENCE_LENGTH + 1];
        memcpy(alt, subseq, (size_t)feat_len);
        alt[feat_len] = '\0';

        for (int a = 0; a < n_alts; a++) {
            int tmp = a;
            for (int i = n_count - 1; i >= 0; i--) {
                alt[n_indices[i]] = bases[tmp & 3];
                tmp >>= 2;
            }

            int d = maxHammingDistance + 1;
            int ambiguous = 0;
            int feat = pf_single_offset_hash_search(
                alt, feat_len, features, maxHammingDistance, hot_d0, &d, &ambiguous);
            if (feat > 0 && d < best_d) {
                best_feat = feat;
                best_d = d;
                best_pos = (uint16_t)off;
                if (d == 0) {
                    goto done;
                }
            } else if ((feat > 0 && d == best_d && feat != best_feat) ||
                       (feat == 0 && ambiguous && d == best_d && d <= maxHammingDistance)) {
                best_feat = 0;
            }
        }
    }

done:
    *out_hamming = best_d;
    *out_match_position = best_pos;
    return best_feat;
}

size_t barcode_code2number(unsigned char *code){
    uint32_t key_val = feature_barcode_key(code, barcode_code_length);
    khint_t k = kh_get(u32ptr, whitelist_hash, key_val);
    if (k == kh_end(whitelist_hash)){
        return 0;
    }
    unsigned char *key = (unsigned char*)kh_val(whitelist_hash, k);
    return (key-whitelist)/barcode_code_length+1;
}
/* Store only exact whitelist observations. One table per worker avoids
 * locking on the read path. A failed table invalidates the whole sample. */
static void add_exact_support(data_structures *hashes, uint32_t key, uint64_t n) {
    if (hashes->prior_failed) return;
    if (!hashes->exact_barcodes) {
        hashes->exact_barcodes = kh_init(u64u64);
        if (!hashes->exact_barcodes) {
            hashes->prior_failed = 1;
            return;
        }
    }
    int inserted;
    khint_t k = kh_put(u64u64, hashes->exact_barcodes, key, &inserted);
    if (inserted < 0) hashes->prior_failed = 1;
    else if (inserted) kh_val(hashes->exact_barcodes, k) = n;
    else kh_val(hashes->exact_barcodes, k) += n;
}

/* Observe the original barcode once, before any feature/UMI filter or
 * correction. Bootstrap replay bypasses this step. */
static void record_exact_barcode(data_structures *hashes, char *read, int offset) {
    if (offset < 0 || strlen(read) < (size_t)offset + barcode_length ||
        !check_sequence(read + offset, barcode_length)) return;
    char bases[barcode_length + 1];
    memcpy(bases, read + offset, barcode_length);
    bases[barcode_length] = '\0';
    if (translate_NXT) translate_nxt_inplace(bases, barcode_length);
    unsigned char code[barcode_code_length];
    string2code(bases, barcode_length, code);
    const uint32_t key = feature_barcode_key(code, barcode_code_length);
    if (kh_get(u32ptr, whitelist_hash, key) != kh_end(whitelist_hash))
        add_exact_support(hashes, key, 1);
}

int checkAndCorrectBarcode(char **lines, int maxN, uint32_t feature_index, uint16_t match_position, data_structures *hashes, memory_pool_collection *pools, statistics *stats, int barcode_constant_offset) {
    return accept_feature(lines, maxN, feature_index, match_position, hashes, pools,
                          stats, barcode_constant_offset, NULL, 0);
}

static int accept_feature(char **lines, int maxN, uint32_t feature_index, uint16_t match_position,
                          data_structures *hashes, memory_pool_collection *pools, statistics *stats,
                          int barcode_constant_offset, const char *guide_q, unsigned guide_len) {
    char *sequence = feature_barcode_start(lines[0], barcode_constant_offset, barcode_length, umi_length);
    if (!sequence) {
        fprintf(stderr, "Error: Incomplete barcode %s\n", lines[0]);
        return 0;
    }
    if (!check_sequence(sequence + barcode_length, umi_length)){
        stats->nMismatches++;
        return 0;
    }
    pf_read_quality q;
    if (guide_len && pf_read_phred(&q, lines[1], barcode_constant_offset + barcode_length,
                                   umi_length, guide_q, match_position, guide_len)) {
        hashes->quality_failed = 1;
        return 0;
    }
    const pf_read_quality *quality = guide_len ? &q : NULL;
    //The return code should indicate whether we should calculate the barcode or not
    const int max_alts = maxN > 0 ? (4 << ((maxN-1)*2)) : 1;
    char buffer[(barcode_length + 1) * max_alts];
    char *corrected_seqs[max_alts];
    char *candidateBarcode = sequence;
    memset (buffer, 0, sizeof(buffer));

    pf_trace_namespace_init_once();
    char raw_barcode[barcode_length + 1];
    char translated_barcode[barcode_length + 1];
    memcpy(raw_barcode, candidateBarcode, barcode_length);
    raw_barcode[barcode_length] = '\0';
    memcpy(translated_barcode, raw_barcode, barcode_length + 1);
    translate_nxt_inplace(translated_barcode, barcode_length);
    const int trace_namespace =
        pf_trace_namespace_enabled &&
        (!pf_trace_namespace_list ||
         pf_trace_namespace_list_matches_barcode(raw_barcode));
    const int raw_whitelist_hit = pf_trace_whitelist_contains_barcode(raw_barcode);
    const int translated_whitelist_hit = pf_trace_whitelist_contains_barcode(translated_barcode);
    if (trace_namespace) {
        fprintf(pf_trace_namespace_fp,
                "NS_CHECK raw=%s translated=%s translate_NXT=%d feat=%u match_pos=%u raw_hit=%d translated_hit=%d\n",
                raw_barcode, translated_barcode, translate_NXT, feature_index,
                match_position, raw_whitelist_hit, translated_whitelist_hit);
    }
 
    //DEBUG_PRINT( "Checking barcode %s\n", candidateBarcode);    
    int nAlts=checkSequenceAndCorrectForN(candidateBarcode, corrected_seqs, buffer, barcode_length, maxN);
    if (!nAlts){
        if (trace_namespace) {
            fprintf(pf_trace_namespace_fp,
                    "NS_DECISION raw=%s decision=reject_invalid_barcode_characters\n",
                    raw_barcode);
        }
        stats->nMismatches++;
        return 0;
    }
    unsigned char code[barcode_code_length];
    if (nAlts == 1){
        char match_barcode[barcode_length + 1];
        memcpy(match_barcode, candidateBarcode, barcode_length);
        match_barcode[barcode_length] = '\0';
        if (translate_NXT) {
            translate_nxt_inplace(match_barcode, barcode_length);
        }

        string2code(match_barcode, barcode_length, code);
        uint32_t key = feature_barcode_key(code, barcode_code_length);
        khint_t kw = kh_get(u32ptr, whitelist_hash, key);
        if (kw != kh_end(whitelist_hash)){
            if (trace_namespace) {
                fprintf(pf_trace_namespace_fp,
                        "NS_DECISION raw=%s decision=%s\n",
                        raw_barcode,
                        translate_NXT ? "exact_translated" : "exact_raw");
            }
            count_read(code, sequence + barcode_length, feature_index, hashes, pools, quality);
            stats->valid++;            
            return 1;
        }
        unsigned char indices[max_barcode_mismatches+1];
        unsigned char corrected_codes[(max_barcode_mismatches+1)*barcode_code_length];
        stats->nMismatches++;
        int nMatches=find_closest_barcodes(code,corrected_codes, indices);
        if (trace_namespace) {
            fprintf(pf_trace_namespace_fp,
                    "NS_RESCUE raw=%s translated=%s n_matches=%d\n",
                    raw_barcode, translated_barcode, nMatches);
            for (int i = 0; i < nMatches; i++) {
                char candidate_match[barcode_length + 1];
                feature_decode_bases(corrected_codes + i * barcode_code_length,
                                     candidate_match, barcode_length);
                fprintf(pf_trace_namespace_fp,
                        "  cand[%d]=%s mismatch_pos=%u\n",
                        i, candidate_match, (unsigned int)indices[i]);
            }
        }
        if (!nMatches){
            if (trace_namespace) {
                fprintf(pf_trace_namespace_fp,
                        "NS_DECISION raw=%s decision=reject_no_close_match\n",
                        raw_barcode);
            }
            return 0;
        }

        //if unique closest barcode found then correct
        if (nMatches==1){
            char corrected_barcode[barcode_length+1];   
            feature_decode_bases(corrected_codes, corrected_barcode, barcode_length);
            if (trace_namespace) {
                fprintf(pf_trace_namespace_fp,
                        "NS_DECISION raw=%s decision=unique_rescue chosen=%s\n",
                        raw_barcode, corrected_barcode);
            }
            memcpy(sequence, corrected_barcode, barcode_length);
            stats->recovered++;
            count_read(corrected_codes, sequence + barcode_length, feature_index, hashes, pools, quality);
            stats->valid++;
            return 1;
        }
        else{
            //otherwise store it for later processing when we have counts to calculate the posterior probabilities
            if (nMatches > 1){
                unsigned char qscores[max_barcode_mismatches+1];
                if (!feature_rescue_qualities(lines[1], barcode_constant_offset, indices, nMatches, qscores)) {
                    fprintf(stderr, "Error: Incomplete barcode quality\n");
                    return 0;
                }
                if (trace_namespace) {
                    fprintf(pf_trace_namespace_fp,
                            "NS_DECISION raw=%s decision=pending n_matches=%d\n",
                            raw_barcode, nMatches);
                }
                unmatched_barcodes_features_block *pending = add_unmatched_barcode_store_feature(
                    code, corrected_codes, sequence + barcode_length, qscores, feature_index,
                    nMatches, match_position, pools, stats);
                if (quality) memcpy(pending_quality(pending, pools), quality, sizeof(*quality));
                stats->pending++;
            }
            return 0;
        }
        return 0;
    }
    else{
        stats->nMismatches++;
        int number_of_matches=0;
        unsigned char corrected_code[barcode_code_length];
        for (int i=0; i<nAlts; i++){
            char n_match_barcode[barcode_length + 1];
            memcpy(n_match_barcode, corrected_seqs[i], barcode_length);
            n_match_barcode[barcode_length] = '\0';
            if (translate_NXT) {
                translate_nxt_inplace(n_match_barcode, barcode_length);
            }
            unsigned char code[barcode_code_length];
            string2code(n_match_barcode, barcode_length, code);
            char corrected_barcode[barcode_length+1];   
            feature_decode_bases(code, corrected_barcode, barcode_length);
            uint32_t key = feature_barcode_key(code, barcode_code_length);
            khint_t k = kh_get(u32ptr, whitelist_hash, key);
            if (k != kh_end(whitelist_hash)){
                if (number_of_matches){
                    return 0;
                }
                else{
                    number_of_matches++;
                    memcpy(corrected_code, code, barcode_code_length);  
                }
            }
        }
        if (number_of_matches == 1){
            stats->recovered++;
            char corrected_barcode[barcode_length+1];   
            feature_decode_bases(corrected_code, corrected_barcode, barcode_length);
            if (trace_namespace) {
                fprintf(pf_trace_namespace_fp,
                        "NS_DECISION raw=%s decision=unique_N_rescue chosen=%s\n",
                        raw_barcode, corrected_barcode);
            }
            memcpy(sequence, corrected_barcode, barcode_length);
            count_read(corrected_code, sequence + barcode_length, feature_index, hashes, pools, quality);
            stats->valid++;
            return 1;
        }
        if (trace_namespace) {
            fprintf(pf_trace_namespace_fp,
                    "NS_DECISION raw=%s decision=reject_N_ambiguous matches=%d\n",
                    raw_barcode, number_of_matches);
        }
        return 0;
    }
}


void finalize_processing(feature_arrays *features, data_structures *hashes, char *directory, memory_pool_collection *pools, statistics *stats, uint16_t stringency, uint16_t min_counts, double min_posterior, int legacy_cb_rescue, khash_t(strptr)* filtered_barcodes_hash, int skip_emptydrops, int emptydrops_failure_fatal, int expected_cells, int emptydrops_use_fdr, int skip_qc_outputs, int *error_out, sample_args *sample){
    pf_phase_clock phase_clock = pf_phase_now();
    if (hashes->prior_failed) {
        fprintf(stderr, "Error: cannot allocate exact cell barcode evidence\n");
        if (error_out) *error_out = 1;
        return;
    }
    fprintf(stderr, "[pf-cb] prior=%s pseudocount=%.17g max_candidates=%d min_posterior=%.17g feature_n=%d\n",
            sample && sample->exact_barcode_prior ? "exact" : "matched",
            sample ? sample->barcode_pseudocount : 1.0, max_barcode_mismatches, min_posterior, max_feature_n);
    process_pending_barcodes(hashes, pools, stats, min_posterior, legacy_cb_rescue, sample);
    if (hashes->quality_failed) {
        fprintf(stderr, "Error: incomplete or invalid UMI/guide quality evidence or allocation failure\n");
        if (error_out) *error_out = 1;
        return;
    }
    phase_clock = pf_phase_report("pending_barcode_rescue", directory, phase_clock);
    double elapsed_time = get_time_in_seconds() - stats->start_time;
    fprintf(stderr, "Finished processing %ld reads in %.2f seconds (%.1f thousand reads/second)\n", stats->number_of_reads, elapsed_time, stats->number_of_reads / (double)elapsed_time / 1000.0);

    // total_feature_counts is populated separately by print_feature_sequences()
    int total_feature_counts[features->number_of_features + 1];

    // Create and populate the deduped counts using modular pf_counts API.
    pf_umi_policy policy = sample ? sample->umi_policy : (pf_umi_policy){PF_UMI_CONNECTED, 0};
    char seed[32] = "";
    if (pf_umi_uses_seed(policy.mode))
        snprintf(seed, sizeof(seed), " seed=%llu", (unsigned long long)policy.seed);
    fprintf(stderr, "[pf-umi] mode=%s stringency=%u min_counts=%u rule=%s%s\n",
            pf_umi_name(policy.mode), stringency, min_counts, pf_umi_rule(policy.mode), seed);
    pf_counts_result *counts_result = pf_build_deduped_counts_policy(
        hashes, features->number_of_features, stringency, min_counts, policy);
    phase_clock = pf_phase_report("umi_dedup", directory, phase_clock);
    if (!counts_result) {
        fprintf(stderr, "Error: failed to build deduped counts\n");
        if (error_out) *error_out = 1;
        return;
    }
    
    // Validate keys for tracing/debugging
    pf_trace_validate_keys(hashes, counts_result->barcode_to_deduped_hash);

    if (sample && sample->soft_guide_matrix && !sample->soft_deferred &&
        (!filtered_barcodes_hash || !kh_size(filtered_barcodes_hash))) {
        fprintf(stderr, "Error: fitted guides require an explicit list of called cells\n");
        if (error_out) *error_out = 1;
        pf_counts_result_free(counts_result);
        return;
    }

    // Stage 3: Filter stage
    // If no external filter is provided, run EmptyDrops to determine filtered barcodes.
    // If external filter is provided, use it directly.
    // If skip_emptydrops is set, skip the filter stage entirely.
    barcode_filter_config filter_config = {
        .output_dir = directory,
        .feature_names = features->feature_names,
        .n_features = features->number_of_features,
        .n_expected_cells = expected_cells,
        .translate_nxt = translate_NXT,
        .output_namespace = NULL,
        .skip_emptydrops = skip_emptydrops,
        .emptydrops_failure_fatal = emptydrops_failure_fatal,
        .emptydrops_use_fdr = emptydrops_use_fdr
    };
    
    khash_t(strptr) *active_filter = NULL;
    pf_filter_status filter_status = pf_filter_barcodes(
        counts_result,
        &filter_config,
        filtered_barcodes_hash,  // May be NULL
        &active_filter
    );
    phase_clock = pf_phase_report("barcode_filter", directory, phase_clock);
    
    // Handle filter status
    if (filter_status == PF_FILTER_FAILED) {
        if (emptydrops_failure_fatal) {
            fprintf(stderr, "ERROR: EmptyDrops failed (fatal mode)\n");
            if (error_out) *error_out = 1;
            pf_counts_result_free(counts_result);
            return;  // Bail out of this sample
        } else {
            fprintf(stderr, "WARNING: EmptyDrops failed; skipping filtered output\n");
        }
    } else if (filter_status == PF_FILTER_SKIPPED) {
        fprintf(stderr, "INFO: EmptyDrops skipped; no filtered output will be produced\n");
    }
    
    // Track if we created a new filter (need to free it later)
    int filter_is_owned = pf_filter_is_owned(active_filter, filtered_barcodes_hash);

    // Stage 2: Use mex_write_all() for all MEX output (barcodes.txt, features.txt,
    // matrix.mtx, stats.txt, feature_per_cell.csv, heatmaps, histograms).
    // This replaces the previous printFeatureCounts() calls.
    mex_writer_config config = {
        .output_dir = directory,
        .features = features,
        .hashes = hashes,
        .stats = stats,
        .filtered_barcodes_hash = NULL,  // First pass: unfiltered
        .min_heatmap_counts = min_heatmap,
        .skip_qc_outputs = skip_qc_outputs
    };
    
    // Write unfiltered results
    if (mex_write_all(&config, counts_result) != 0) {
        fprintf(stderr, "Error: mex_write_all failed for unfiltered output\n");
        if (error_out) *error_out = 1;
        if (filter_is_owned) pf_filter_free(active_filter);
        pf_counts_result_free(counts_result);
        return;
    }
    // Write feature_sequences.txt (populates total_feature_counts)
    print_feature_sequences(features, total_feature_counts, directory, hashes);
    
    // Write deduped_counts_histograms.txt using feature_hist from counts_result.
    // IMPORTANT: This must be done BEFORE the filtered mex_write_all() call,
    // because mex_write_all() clears and re-populates feature_hist.
    char deduped_hist_filename[FILENAME_LENGTH];
    sprintf(deduped_hist_filename, "%s/deduped_counts_histograms.txt", directory);
    FILE *deduped_hist_fp = fopen(deduped_hist_filename, "w");
    if (deduped_hist_fp == NULL) {
        perror("Failed to open deduped counts histograms file");
        if (filter_is_owned) pf_filter_free(active_filter);
        pf_counts_result_free(counts_result);
        exit(EXIT_FAILURE);
    }
    fprintf(deduped_hist_fp, "FeatureName\tDedupedCount\tFrequency\n");
    for (int i = 0; i < features->number_of_features; i++) {
        vec_u32_t *h = counts_result->feature_hist[i + 1]; // Histograms are 1-indexed
        if (h && vec_u32_size(h) > 0) {
            for (size_t j = 0; j < vec_u32_size(h); j++) {
                uint32_t frequency = vec_u32_get(h, j);
                if (frequency > 0) {
                    fprintf(deduped_hist_fp, "%s\t%zu\t%u\n", features->feature_names[i], j, frequency);
                }
            }
        }
    }
    fclose(deduped_hist_fp);

    // Process cumulative histogram (simplified - no EM fitting)
    // IMPORTANT: This must also be done BEFORE the filtered mex_write_all() call.
    {
        long cumulative_deduped_counts = 0;
        long cumulative_barcoded_counts = 0;
        long cumulative_feature_counts = 0;
        for (int i = 0; i < features->number_of_features; i++) {
            cumulative_deduped_counts += counts_result->total_deduped_counts[i];
            cumulative_barcoded_counts += counts_result->total_barcoded_counts[i];
            cumulative_feature_counts += total_feature_counts[i];
        }

        // Output summary to stderr for logging
        fprintf(stderr, "Cumulative counts: deduped=%ld, barcoded=%ld, features=%ld\n",
                cumulative_deduped_counts, cumulative_barcoded_counts, cumulative_feature_counts);
        
        // Generate simple histogram plot without EM fit
        plot_simple_histogram(directory, "umi_counts_histogram", "UMI Counts Distribution", 
                             "UMI Count", "Frequency", counts_result->feature_hist[0]);
    }
    
    // Write filtered results if we have a filter (either external or from EmptyDrops)
    // mex_write_all() clears and re-populates counts arrays internally.
    char adt_assign_dir[FILENAME_LENGTH];
    strcpy(adt_assign_dir, directory);
    if (active_filter) {
        snprintf(adt_assign_dir, FILENAME_LENGTH, "%s/filtered", directory);
        config.filtered_barcodes_hash = active_filter;
        if (mex_write_all(&config, counts_result) != 0) {
            fprintf(stderr, "Error: mex_write_all failed for filtered output\n");
            if (error_out) *error_out = 1;
            if (filter_is_owned) pf_filter_free(active_filter);
            pf_counts_result_free(counts_result);
            return;
        }
    }
    if (sample && sample->soft_guide_matrix &&
        pf_write_soft_guide_matrix(directory, features, hashes, sample, min_counts, active_filter)) {
        if (error_out) *error_out = 1;
        if (filter_is_owned) pf_filter_free(active_filter);
        pf_counts_result_free(counts_result);
        return;
    }

    // Clean up the filter if we created it (EmptyDrops case)
    if (filter_is_owned) {
        pf_filter_free(active_filter);
    }

    if (sample && sample->adt_mex_output) {
        pf_hash_mex_config hash_cfg;
        memset(&hash_cfg, 0, sizeof(hash_cfg));
        hash_cfg.base.assign_output_dir = adt_assign_dir;
        hash_cfg.base.mex_output_dir = directory;
        hash_cfg.base.features = features;
        hash_cfg.base.counts = counts_result;
        hash_cfg.base.stats = stats;
        hash_cfg.base.barcode_length = barcode_length;
        hash_cfg.base.umi_length = umi_length;
        hash_cfg.base.barcode_offset = sample->barcode_constant_offset;
        hash_cfg.base.feature_offset = sample->feature_constant_offset;
        hash_cfg.base.max_hamming_distance = sample->maxHammingDistance;
        hash_cfg.base.stringency = stringency;
        hash_cfg.base.umi_policy = policy;
        hash_cfg.base.exact_barcode_prior = sample->exact_barcode_prior;
        hash_cfg.base.barcode_pseudocount = sample->barcode_pseudocount;
        hash_cfg.base.command_line = adt_command_line[0] ? adt_command_line : NULL;
        hash_cfg.hash_demux_mode = sample->hash_demux_mode;
        hash_cfg.hash_feature_selector = sample->hash_feature_selector;
        hash_cfg.hash_demux_method = sample->hash_demux_method;
        hash_cfg.library_feature_type = sample->library_feature_type;
        hash_cfg.hash_min_total = sample->hash_min_total;
        hash_cfg.hash_min_top = sample->hash_min_top;
        hash_cfg.hash_min_ratio = sample->hash_min_ratio;
            hash_cfg.hash_sample_table = sample->hash_sample_table;
            hash_cfg.hash_min_pair_ratio = sample->hash_min_pair_ratio;
        if (pf_write_adt_mex_outputs(&hash_cfg) != 0) {
            fprintf(stderr, "Error: ADT/hash MEX output failed\n");
            if (error_out) *error_out = 1;
        }
    }
    
    // Clean up the counts result (frees all nested hash tables and arrays)
    phase_clock = pf_phase_report("mex_and_qc_output", directory, phase_clock);
    pf_counts_result_free(counts_result);
    pf_phase_report("counts_cleanup", directory, phase_clock);
}

void open_fastq_files(const char *barcode_fastq, const char *forward_fastq, const char *reverse_fastq, gzFile *barcode_fastqgz, gzFile *forward_fastqgz, gzFile *reverse_fastqgz) {
    *barcode_fastqgz = open_fastq_gz_reader(barcode_fastq, "R1");
    if (forward_fastq != NULL) {
        *forward_fastqgz = open_fastq_gz_reader(forward_fastq, "R2");
    }
    if (reverse_fastq != NULL) {
        *reverse_fastqgz = open_fastq_gz_reader(reverse_fastq, "R3");
    }
}
fastq_reader* allocate_fastq_reader( char **filenames, int nfiles, int filetype, size_t read_size, size_t read_buffer_lines) {
    fastq_reader *reader = malloc(sizeof(fastq_reader));
    int total_filename_length = 0;
    for (int i = 0; i < nfiles; i++) {
        total_filename_length += strlen(filenames[i])+1; 
    }
    reader->filenames = malloc(nfiles * sizeof(char *));
    reader->concatenated_filenames=malloc(total_filename_length);

    char *this_filename = reader->concatenated_filenames;
    for (int i = 0; i < nfiles; i++) {
        fprintf (stderr, "Filename %s\n", filenames[i]);
        //do no increment the last time to avoid overun of the buffe
    }

    for (int i = 0; i < nfiles; i++) {
        strcpy(this_filename, filenames[i]);
        reader->filenames[i] = this_filename;
        this_filename += strlen(filenames[i]) + 1;
    }
    reader->nfiles = nfiles;
    reader->gz_pointer = NULL;            // Initialize gz_pointer as needed
    reader->filetype = filetype;          // Set the filetype
    return reader;
}
fastq_reader_set *  allocate_fastq_reader_set( char **barcode_filenames, char **forward_filenames, char **reverse_filenames, int nfiles, size_t read_size, size_t read_buffer_lines) {
    fastq_reader_set *reader_set=calloc(1, sizeof(fastq_reader_set));
    reader_set->line_capacity = read_size + 1;
    fprintf(stderr, "allocating barcode reader\n");
    reader_set->barcode_reader=allocate_fastq_reader(barcode_filenames, nfiles, 1, read_size, read_buffer_lines);
    reader_set->forward_reader=NULL;
    reader_set->reverse_reader=NULL;
    if (forward_filenames != NULL ) {
        fprintf(stderr, "allocating forward reader\n");
        reader_set->forward_reader=allocate_fastq_reader(forward_filenames, nfiles, 2, read_size, read_buffer_lines);
    }
    if (reverse_filenames != NULL) {
        fprintf(stderr, "allocating reverse reader\n");
        reader_set->reverse_reader=allocate_fastq_reader(reverse_filenames, nfiles, 3, read_size, read_buffer_lines);
    }
    reader_set->read_buffer_lines = read_buffer_lines;
    reader_set->buffer_storage    = malloc(read_buffer_lines * (read_size + 1));
    reader_set->buffer            = malloc(read_buffer_lines * sizeof(char*));
    for (size_t i = 0; i < read_buffer_lines; ++i)
        reader_set->buffer[i] = reader_set->buffer_storage + i * (read_size + 1);

    reader_set->produce_index = reader_set->consume_index = reader_set->filled = 0;
    reader_set->done = 0;

    pthread_mutex_init(&reader_set->mutex, NULL);
    pthread_cond_init (&reader_set->can_produce, NULL);
    pthread_cond_init (&reader_set->can_consume, NULL);
    return reader_set;
}

/* BGZF preserves the existing producer ring and feature kernel. Views are
 * copied before next() releases their leases. The direct worker path can reuse
 * the same adapter without these copies in a subsequent change. */
static void *read_bgzf_by_set(fastq_reader_set *set) {
    fastq_reader *readers[3] = {set->barcode_reader, NULL, NULL};
    int n = 1;
    if (set->forward_reader) readers[n++] = set->forward_reader;
    if (set->reverse_reader) readers[n++] = set->reverse_reader;
    const size_t lines = 2 * n;
    sample_args *args = set->input_args;
    pf_bgzf_permits permits = {args->permit_hook_ctx,
                               args->permit_acquire_hook, args->permit_release_hook, NULL};
    if (args->bgzf_permit_acquire_hook && args->bgzf_permit_release_hook) {
        permits.context = args->bgzf_permit_hook_ctx;
        permits.acquire = args->bgzf_permit_acquire_hook;
        permits.release = args->bgzf_permit_release_hook;
        permits.observe = args->bgzf_observe_hook;
    }
    char error[1024] = "";
    pf_bgzf_input *input = NULL;
    long long count = 0;
    for (int f = 0; f < readers[0]->nfiles; ++f) {
        const char *paths[3];
        for (int i = 0; i < n; ++i) paths[i] = readers[i]->filenames[f];
        input = pf_bgzf_open(paths, n, set->bgzf_threads, args->bgzf_crc_check,
                             args->permit_hooks_enabled ? &permits : NULL,
                             error, sizeof(error));
        if (!input) goto finish;
        while (!max_reads || count < max_reads) {
            if (set->probe_only && set->chem_detect && set->chem_detect->done) goto finish;
            pf_bgzf_record records[3];
            int rc = pf_bgzf_next(input, records, error, sizeof(error));
            if (rc < 0) goto finish;
            if (!rc) break;
            for (int i = 0; i < n; ++i) {
                if (records[i].sequence_length + 2 > set->line_capacity ||
                    records[i].quality_length + 2 > set->line_capacity) {
                    snprintf(error, sizeof(error), "BGZF record %llu exceeds PF line capacity %zu",
                             (unsigned long long)records[i].ordinal, set->line_capacity);
                    goto finish;
                }
            }
            pthread_mutex_lock(&set->mutex);
            while (set->filled >= set->read_buffer_lines - lines) {
                if (set->probe_only && set->chem_detect && set->chem_detect->done) {
                    pthread_mutex_unlock(&set->mutex);
                    goto finish;
                }
                pthread_cond_wait(&set->can_produce, &set->mutex);
            }
            for (int i = 0; i < n; ++i) {
                char *seq = set->buffer[(set->produce_index + 2*i) % set->read_buffer_lines];
                char *qual = set->buffer[(set->produce_index + 2*i+1) % set->read_buffer_lines];
                memcpy(seq, records[i].sequence, records[i].sequence_length);
                memcpy(qual, records[i].quality, records[i].quality_length);
                seq[records[i].sequence_length] = '\n';
                seq[records[i].sequence_length + 1] = '\0';
                qual[records[i].quality_length] = '\n';
                qual[records[i].quality_length + 1] = '\0';
            }
            set->produce_index = (set->produce_index + lines) % set->read_buffer_lines;
            set->filled += lines;
            pthread_cond_signal(&set->can_consume);
            pthread_mutex_unlock(&set->mutex);
            ++count;
        }
        pf_bgzf_close(input);
        input = NULL;
        if (max_reads && count >= max_reads) break;
    }
finish:
    pf_bgzf_close(input);
    if (error[0]) {
        fprintf(stderr, "[pf-bgzf] lane=%d error: %s\n", set->thread_id, error);
        set->input_error = 1; /* Read only after pthread_join. */
    }
    pthread_mutex_lock(&set->mutex);
    set->done = 1;
    pthread_cond_broadcast(&set->can_consume);
    pthread_mutex_unlock(&set->mutex);
    return NULL;
}

// Producer thread function
void *read_fastqs_by_set(void *arg) {
    fastq_reader_set *set = (fastq_reader_set *)arg;
    if (set->use_bgzf) return read_bgzf_by_set(set);
    const int thread_id = set->thread_id;
    long long number_of_reads=0;
    const int number_of_readers = (set->forward_reader != NULL) + (set->reverse_reader != NULL) + 1;
    fastq_reader *readers[number_of_readers];
    readers[0]  = set->barcode_reader;
    const int lines_per_block   = 2 * number_of_readers;
    const int read_buffer_lines = set->read_buffer_lines;
    if (set->forward_reader != NULL) {
        readers[1] = set->forward_reader;
    }
    if (set->reverse_reader != NULL) {
        readers[number_of_readers - 1] = set->reverse_reader;
    }

    char line1[number_of_readers][LINE_LENGTH];
    char line2[number_of_readers][LINE_LENGTH];
    char dummy_line[LINE_LENGTH];
    int done = 0;
    // Open the files
    int file_index=0;
    for (int j=0; j<number_of_readers; j++){
        fprintf(stderr, "Opening file %s\n", readers[j]->filenames[file_index]);
        readers[j]->gz_pointer = open_fastq_gz_reader(readers[j]->filenames[file_index], "input");
    }
    while(!done){
        if (set->probe_only && set->chem_detect && set->chem_detect->done) {
            for (int j = 0; j < number_of_readers; j++) {
                if (readers[j]->gz_pointer) {
                    gzclose(readers[j]->gz_pointer);
                    readers[j]->gz_pointer = NULL;
                }
            }
            done = 1;
            continue;
        }

        int eof_detected = 0;
        for (int j = 0; j < number_of_readers; j++) {
            if (gzgets(readers[j]->gz_pointer, dummy_line, LINE_LENGTH) == Z_NULL ||
                gzgets(readers[j]->gz_pointer, line1[j], LINE_LENGTH) == Z_NULL ||
                gzgets(readers[j]->gz_pointer, dummy_line, LINE_LENGTH) == Z_NULL ||
                gzgets(readers[j]->gz_pointer, line2[j], LINE_LENGTH) == Z_NULL)
            {
                if (!gzeof(readers[j]->gz_pointer)) {
                    fprintf(stderr, "Thread %d: Error or incomplete record in FASTQ file %s\n",
                            thread_id, readers[j]->filenames[file_index]);
                    exit(EXIT_FAILURE);
                }
                eof_detected = 1;
                break; // Exit inner loop immediately
            }
        }

        if (eof_detected || (max_reads && number_of_reads >= max_reads)) {
            for (int j = 0; j < number_of_readers; j++) {
                if (readers[j]->gz_pointer) {
                    gzclose(readers[j]->gz_pointer);
                    readers[j]->gz_pointer = NULL;
                }
            }
            if (++file_index >= readers[0]->nfiles) {
                done = 1; // All files for this producer are processed
            } else {
                // Open the next set of files
                for (int j = 0; j < number_of_readers; j++) {
                    fprintf(stderr, "Thread %d opening next file: %s\n", thread_id, readers[j]->filenames[file_index]);
                    readers[j]->gz_pointer = open_fastq_gz_reader(readers[j]->filenames[file_index], "input");
                }
            }
            continue; // Restart the while loop
        }

        if (number_of_reads > 0 && number_of_reads % 1000000 == 0) {
            fprintf(stderr, "Thread %d has read %lld million records.\n", thread_id, number_of_reads / 1000000);
        }
        number_of_reads++;

        /* ---------- NEW: write a whole block into set->buffer ---------- */
        pthread_mutex_lock(&set->mutex);

        while (set->filled >= read_buffer_lines - lines_per_block) {
            if (set->probe_only && set->chem_detect && set->chem_detect->done) {
                pthread_mutex_unlock(&set->mutex);
                goto producer_probe_exit;
            }
            pthread_cond_wait(&set->can_produce, &set->mutex);
        }

        size_t p = set->produce_index;
        /* barcode (always) */
        strcpy(set->buffer[p],                             line1[0]);
        strcpy(set->buffer[(p+1)%read_buffer_lines],       line2[0]);

        int offset = 2;   /* start of next reader's lines */
        int r_idx  = 1;   /* reader index we are copying from */

        if (set->forward_reader) {            /* forward read present */
            strcpy(set->buffer[(p+offset)%read_buffer_lines],     line1[r_idx]);
            strcpy(set->buffer[(p+offset+1)%read_buffer_lines],   line2[r_idx]);
            offset += 2;
            r_idx  += 1;
        }
        if (set->reverse_reader) {            /* reverse read present */
            strcpy(set->buffer[(p+offset)%read_buffer_lines],     line1[r_idx]);
            strcpy(set->buffer[(p+offset+1)%read_buffer_lines],   line2[r_idx]);
        }

        set->produce_index = (p + lines_per_block) % read_buffer_lines;
        set->filled       += lines_per_block;
        pthread_cond_signal(&set->can_consume);
        pthread_mutex_unlock(&set->mutex);
    }
    
producer_probe_exit:
    for (int j = 0; j < number_of_readers; j++) {
        if (readers[j]->gz_pointer) {
            gzclose(readers[j]->gz_pointer);
            readers[j]->gz_pointer = NULL;
        }
    }

    pthread_mutex_lock(&set->mutex);
    set->done = 1;
    pthread_cond_broadcast(&set->can_consume);
    pthread_mutex_unlock(&set->mutex);
    
    fprintf(stderr, "Thread %d done reading\n", thread_id);
    pthread_exit(NULL);
}
int process_multiple_feature_sequences(int nsequences, char **sequences, int *orientations, feature_arrays *features, int maxHammingDistance, int nThreads, int feature_constant_offset, int max_feature_n, uint32_t *feature_index, int *hamming_distance, char *matching_sequence, uint16_t *match_position, statistics *stats) {
    /* Return the source mate for the accepted match. Callers only use
     * the index when the feature index is nonzero. */
    int best_mate = 0;

    int best_hamming_distance = maxHammingDistance;
    uint32_t best_feature_index = 0;
    char best_matching_sequence[LINE_LENGTH];
    uint16_t best_match_position=0;
    char ambiguous = 0;
    int myHammingDistance=maxHammingDistance;
    for (int i=0; i<nsequences; i++){
        DEBUG_PRINT( "Sequence %s\n", sequences[i]);
        if(sequences[i]){
            uint32_t myFeatureIndex=0;
            char my_matching_sequence[LINE_LENGTH];
            uint16_t my_match_position=0;
            if (orientations[i] != 1){
                process_feature_sequence(sequences[i], features, maxHammingDistance, nThreads, feature_constant_offset, max_feature_n, &myFeatureIndex, &myHammingDistance, my_matching_sequence, &my_match_position, stats);
                if (myFeatureIndex && myHammingDistance == best_hamming_distance) {
                    if (best_feature_index) {
                        ambiguous = 1;
                    }
                    else {
                        //first time we have a match
                        ambiguous = 0;
                        best_hamming_distance = myHammingDistance;
                        best_feature_index = myFeatureIndex;
                        best_mate = i;
                        best_match_position=my_match_position;
                        strcpy(best_matching_sequence, my_matching_sequence);
                    }
                }
                else if (myFeatureIndex && myHammingDistance < best_hamming_distance) {
                    ambiguous = 0;
                    best_hamming_distance = myHammingDistance;
                    best_feature_index = myFeatureIndex;
                    best_mate = i;
                    best_match_position=my_match_position;
                    strcpy(best_matching_sequence, my_matching_sequence);
                }
            }
            if (orientations[i] != 0){
                char reverse_sequence[LINE_LENGTH];
                strcpy(reverse_sequence, sequences[i]);
                reverse_complement_in_place(reverse_sequence);
                process_feature_sequence(reverse_sequence, features, maxHammingDistance, nThreads, feature_constant_offset, max_feature_n, &myFeatureIndex, &myHammingDistance, my_matching_sequence, &my_match_position, stats);
            }
        }
    }
    if (ambiguous || myHammingDistance > maxHammingDistance) {
        *feature_index = 0;
        *hamming_distance = best_hamming_distance;
    } else {
        *feature_index = best_feature_index;
        *hamming_distance = best_hamming_distance;
        *match_position = best_match_position;
        if (best_feature_index) {
            strcpy(matching_sequence, best_matching_sequence);
        }
    }
    return best_mate;
}
static int pf_bootstrap_already_matched(const uint32_t *matched, int count, uint32_t feature) {
    for (int i = 0; i < count; ++i)
        if (matched[i] == feature) return 1;
    return 0;
}

/* The general anchor loop visits every feature even after an offset lookup
 * has identified its only possible winner. For a single uniform anchor group,
 * skip those guaranteed mismatches. Keep the original feature/offset order:
 * it controls adaptive Hamming ceilings, first positions and learned counts. */
static void pf_bootstrap_uniform_anchor_search(
    char *sequence, int read_len, feature_arrays *features,
    int max_hamming, int max_n, statistics *stats,
    uint32_t *cached_index, int *cached_hamming, unsigned char *cache_valid,
    uint32_t *best_feature, int *best_hamming, uint16_t *best_position, char *ambiguous)
{
    const pf_anchor_group_entry *group = &pf_anchor_groups[0];
    const int feature_len = features->common_length;
    const int expected_offset = features->feature_offsets[0];
    const int deltas[3] = {0, -1, 1};
    /* Each accepted feature came from a distinct cached offset, so the number
     * of accepted features cannot exceed the number of positions in a read. */
    uint32_t matched[read_len > 0 ? read_len : 1];
    int matched_count = 0;
    int anchor_pos = pf_find_anchor_position(sequence, (size_t)read_len,
        group->anchor, group->anchor_len, 0);
    while (anchor_pos >= 0) {
        const int bc_pos = pf_anchor_bc_position(group->kind, anchor_pos,
                                               expected_offset, feature_len);
        int j = 0;
        while (j < features->number_of_features) {
            if (pf_bootstrap_already_matched(matched, matched_count, (uint32_t)j + 1)) {
                ++j;
                continue;
            }
            for (int k = 0; k < 3; ++k) {
                const int offset = bc_pos + deltas[k];
                if (offset < 0 || offset + feature_len > read_len) continue;
                if (!cache_valid[offset]) {
                    const int ceiling = adaptive_query_max_hamming(
                        features, max_hamming, *best_hamming, *best_feature);
                    int distance = max_hamming + 1;
                    cached_index[offset] = simpleCorrectFeature(sequence + offset,
                        features, max_n, ceiling, &distance, stats);
                    cached_hamming[offset] = distance;
                    cache_valid[offset] = 1;
                }
                if (cached_index[offset] != (uint32_t)j + 1) continue;
                matched[matched_count++] = cached_index[offset];
                feature_mode_record((int)cached_index[offset], offset);
                if (cached_hamming[offset] < *best_hamming) {
                    *best_hamming = cached_hamming[offset];
                    *best_feature = cached_index[offset];
                    *best_position = (uint16_t)offset;
                    *ambiguous = 0;
                } else if (cached_hamming[offset] == *best_hamming &&
                           *best_feature != cached_index[offset]) {
                    *ambiguous = 1;
                }
                break;
            }

            /* After a match, later offsets may still be unqueried. Visit the
             * next feature first, exactly as the general loop would. Once all
             * valid offsets are cached, only their returned indices can match. */
            int next = features->number_of_features;
            for (int k = 0; k < 3; ++k) {
                const int offset = bc_pos + deltas[k];
                if (offset < 0 || offset + feature_len > read_len) continue;
                if (!cache_valid[offset]) {
                    next = j + 1;
                    break;
                }
                const uint32_t candidate = cached_index[offset];
                if (candidate > (uint32_t)j + 1 &&
                    candidate <= (uint32_t)features->number_of_features &&
                    !pf_bootstrap_already_matched(matched, matched_count, candidate) &&
                    (int)candidate - 1 < next)
                    next = (int)candidate - 1;
            }
            j = next;
        }
        anchor_pos = pf_find_anchor_position(sequence, (size_t)read_len,
            group->anchor, group->anchor_len, anchor_pos + 1);
    }
}

static void search_feature_sequence(char *sequence, feature_arrays *features, int maxHammingDistance, int nThreads, int feature_constant_offset, int max_feature_n, uint32_t *feature_index, int *hamming_distance, char *matching_sequence, uint16_t *match_position, statistics *stats, seq_hash_t *hot_d0) {
    const size_t read_len = strlen(sequence);
    if (feature_mode_bootstrap_reads > 0 && features && features->feature_offsets &&
        feature_mode_hist && feature_mode_offsets && pf_has_anchor_arrays(features)) {
        const int offset_cache_len = (int)read_len;
        uint32_t offset_cached_idx[offset_cache_len > 0 ? offset_cache_len : 1];
        int offset_cached_hamming[offset_cache_len > 0 ? offset_cache_len : 1];
        unsigned char offset_cache_valid[offset_cache_len > 0 ? offset_cache_len : 1];
        memset(offset_cache_valid, 0, sizeof(offset_cache_valid));
        unsigned long long seen = __sync_add_and_fetch(&feature_mode_reads_seen, 1);
        int bootstrap_state =
            __atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE);
        if (bootstrap_state == 0 && seen >= (unsigned long long)feature_mode_bootstrap_reads) {
            if (__sync_bool_compare_and_swap(&feature_mode_bootstrap_done, 0, 2)) {
                if (pf_trace_bootstrap_enabled()) {
                    fprintf(stderr,
                            "[bootstrap] state 0->2 winner pthread=%lu seen=%llu threshold=%d\n",
                            (unsigned long)pthread_self(),
                            seen,
                            feature_mode_bootstrap_reads);
                }
                feature_mode_finalize(features);
                __sync_synchronize();
                __atomic_store_n(&feature_mode_bootstrap_done, 1, __ATOMIC_RELEASE);
                if (pf_trace_bootstrap_enabled()) {
                    fprintf(stderr,
                            "[bootstrap] state 2->1 pthread=%lu seen=%llu search_offsets=%d\n",
                            (unsigned long)pthread_self(),
                            seen,
                            feature_mode_n_search_offsets);
                }
            }
        }
        feature_mode_wait_for_finalize();
        bootstrap_state =
            __atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE);

        if (bootstrap_state == 1) {
            /* CRITICAL_PATH: tiered hash search at bootstrap-learned offsets.
             * Uses pf_search_hash_offsets for O(n_offsets) hash probes instead
             * of O(N_features) iteration. */
            const int feat_len = features->common_length;
            const int can_use_tiered =
                (features->number_of_mismatched_features == 0 &&
                 feat_len > 0 &&
                 feature_mode_search_offsets != NULL &&
                 feature_mode_n_search_offsets > 0);

            if (can_use_tiered) {
                int search_hamming = maxHammingDistance + 1;
                uint16_t search_pos = 0;
                int search_feat = pf_search_hash_offsets(
                    sequence, (int)read_len, features,
                    maxHammingDistance, max_feature_n,
                    feature_mode_search_offsets,
                    feature_mode_n_search_offsets,
                    hot_d0,
                    &search_hamming, &search_pos);

                if (search_feat > 0 && search_hamming <= maxHammingDistance) {
                    *feature_index = (uint32_t)search_feat;
                    *hamming_distance = search_hamming;
                    *match_position = search_pos;
                    memcpy(matching_sequence, sequence + search_pos,
                           features->feature_lengths[search_feat - 1]);
                    matching_sequence[features->feature_lengths[search_feat - 1]] = '\0';
                } else {
                    *feature_index = 0;
                    *hamming_distance = search_hamming;
                }
                return;
            }

            /* Fallback for mixed-length features: per-feature offset iteration */
            int bestHamming = maxHammingDistance + 1;
            uint32_t bestFeature = 0;
            uint16_t bestPos = 0;
            char ambiguous = 0;

            for (int j = 0; j < features->number_of_features; j++) {
                int mode_offset = feature_mode_offsets ? feature_mode_offsets[j] : -1;
                if (mode_offset < 0) {
                    continue;
                }
                int offsets[3] = {0, -1, 1};
                for (int k = 0; k < 3; k++) {
                    int current_offset = mode_offset + offsets[k];
                    if (current_offset < 0 || (size_t)current_offset + features->feature_lengths[j] > read_len) {
                        continue;
                    }
                    if (current_offset >= offset_cache_len) {
                        continue;
                    }
                    uint32_t idx = 0;
                    int tmp_hamming = maxHammingDistance + 1;
                    if (offset_cache_valid[current_offset]) {
                        idx = offset_cached_idx[current_offset];
                        tmp_hamming = offset_cached_hamming[current_offset];
                    } else {
                        const int query_max_hamming = adaptive_query_max_hamming(features, maxHammingDistance, bestHamming, bestFeature);
                        idx = simpleCorrectFeature(sequence + current_offset, features, max_feature_n, query_max_hamming, &tmp_hamming, stats);
                        offset_cache_valid[current_offset] = 1;
                        offset_cached_idx[current_offset] = idx;
                        offset_cached_hamming[current_offset] = tmp_hamming;
                    }
                    if (idx == (uint32_t)(j + 1)) {
                        if (tmp_hamming < bestHamming) {
                            bestHamming = tmp_hamming;
                            bestFeature = idx;
                            bestPos = (uint16_t)current_offset;
                            ambiguous = 0;
                        } else if (tmp_hamming == bestHamming && bestFeature != idx) {
                            ambiguous = 1;
                        }
                    }
                }
            }
            if (!ambiguous && bestFeature && bestHamming <= maxHammingDistance) {
                *feature_index = bestFeature;
                *hamming_distance = bestHamming;
                *match_position = bestPos;
                memcpy(matching_sequence, sequence + bestPos, features->feature_lengths[bestFeature - 1]);
                matching_sequence[features->feature_lengths[bestFeature - 1]] = '\0';
            } else {
                *feature_index = 0;
                *hamming_distance = bestHamming;
            }
            return;
        }

        // Bootstrap phase: require anchor; try mode if available, else scan anchor
        int bestHamming = maxHammingDistance + 1;
        uint32_t bestFeature = 0;
        uint16_t bestPos = 0;
        char ambiguous = 0;

        const int have_anchor_groups = pf_ensure_anchor_group_cache(features);
        if (have_anchor_groups && pf_uniform_bootstrap_anchor) {
            pf_bootstrap_uniform_anchor_search(sequence, (int)read_len, features,
                maxHammingDistance, max_feature_n, stats, offset_cached_idx,
                offset_cached_hamming, offset_cache_valid,
                &bestFeature, &bestHamming, &bestPos, &ambiguous);
        } else {
        const int n_features = features->number_of_features;
        unsigned char mode_anchor_seen_flags[n_features > 0 ? n_features : 1];
        unsigned char fallback_done_flags[n_features > 0 ? n_features : 1];
        memset(mode_anchor_seen_flags, 0, sizeof(mode_anchor_seen_flags));
        memset(fallback_done_flags, 0, sizeof(fallback_done_flags));

        // First pass: fast mode-centered checks around learned per-feature offsets.
        for (int j = 0; j < n_features; j++) {
            int expected_offset = features->feature_offsets[j];
            int feature_len = features->feature_lengths[j];
            int mode_offset = feature_mode_offsets ? feature_mode_offsets[j] : -1;
            int matched = 0;
            int mode_anchor_seen = 0;

            for (int anchor_kind = 0; anchor_kind < PF_ANCHOR_KINDS; anchor_kind++) {
                const char *anchor = NULL;
                int anchor_len = 0;
                if (!pf_get_feature_anchor(features, j, expected_offset, anchor_kind, &anchor, &anchor_len)) {
                    continue;
                }
                if (mode_offset >= 0) {
                    int anchor_pos = pf_anchor_mode_position(anchor_kind, mode_offset, expected_offset, feature_len);
                    if (pf_anchor_matches_at(sequence, read_len, anchor_pos, anchor, anchor_len)) {
                        mode_anchor_seen = 1;
                        int offsets[3] = {0, -1, 1};
                        for (int k = 0; k < 3; k++) {
                            int current_offset = mode_offset + offsets[k];
                            if (current_offset < 0 || (size_t)current_offset + feature_len > read_len) {
                                continue;
                            }
                            if (current_offset >= offset_cache_len) {
                                continue;
                            }
                            uint32_t idx = 0;
                            int tmp_hamming = maxHammingDistance + 1;
                            if (offset_cache_valid[current_offset]) {
                                idx = offset_cached_idx[current_offset];
                                tmp_hamming = offset_cached_hamming[current_offset];
                            } else {
                                const int query_max_hamming = adaptive_query_max_hamming(features, maxHammingDistance, bestHamming, bestFeature);
                                idx = simpleCorrectFeature(sequence + current_offset, features, max_feature_n, query_max_hamming, &tmp_hamming, stats);
                                offset_cache_valid[current_offset] = 1;
                                offset_cached_idx[current_offset] = idx;
                                offset_cached_hamming[current_offset] = tmp_hamming;
                            }
                            if (idx == (uint32_t)(j + 1)) {
                                matched = 1;
                                feature_mode_record(idx, current_offset);
                                if (tmp_hamming < bestHamming) {
                                    bestHamming = tmp_hamming;
                                    bestFeature = idx;
                                    bestPos = (uint16_t)current_offset;
                                    ambiguous = 0;
                                } else if (tmp_hamming == bestHamming && bestFeature != idx) {
                                    ambiguous = 1;
                                }
                                break;
                            }
                        }
                    }
                }
                if (matched) {
                    break;
                }
            }
            if (mode_anchor_seen) {
                mode_anchor_seen_flags[j] = 1;
            }
            if (matched) {
                fallback_done_flags[j] = 1;
            }
        }

        // Second pass: grouped anchor scan fallback.
        if (have_anchor_groups &&
            pf_anchor_group_features == features &&
            pf_anchor_groups &&
            pf_anchor_group_count > 0 &&
            pf_feature_prefix_group_ids &&
            pf_feature_suffix_group_ids) {
            for (int gid = 0; gid < pf_anchor_group_count; gid++) {
                const pf_anchor_group_entry *group = &pf_anchor_groups[gid];
                int scan_from = 0;
                int anchor_pos = pf_find_anchor_position(sequence, read_len, group->anchor, group->anchor_len, scan_from);
                while (anchor_pos >= 0) {
                    for (int fi = 0; fi < group->feature_count; fi++) {
                        int j = group->feature_indices[fi];
                        if (j < 0 || j >= n_features || fallback_done_flags[j] || mode_anchor_seen_flags[j]) {
                            continue;
                        }
                        int expected_offset = features->feature_offsets[j];
                        int feature_len = features->feature_lengths[j];
                        int bc_pos = pf_anchor_bc_position(group->kind, anchor_pos, expected_offset, feature_len);
                        int offsets[3] = {0, -1, 1};
                        for (int k = 0; k < 3; k++) {
                            int current_offset = bc_pos + offsets[k];
                            if (current_offset < 0 || (size_t)current_offset + feature_len > read_len) {
                                continue;
                            }
                            if (current_offset >= offset_cache_len) {
                                continue;
                            }
                            uint32_t idx = 0;
                            int tmp_hamming = maxHammingDistance + 1;
                            if (offset_cache_valid[current_offset]) {
                                idx = offset_cached_idx[current_offset];
                                tmp_hamming = offset_cached_hamming[current_offset];
                            } else {
                                const int query_max_hamming = adaptive_query_max_hamming(features, maxHammingDistance, bestHamming, bestFeature);
                                idx = simpleCorrectFeature(sequence + current_offset, features, max_feature_n, query_max_hamming, &tmp_hamming, stats);
                                offset_cache_valid[current_offset] = 1;
                                offset_cached_idx[current_offset] = idx;
                                offset_cached_hamming[current_offset] = tmp_hamming;
                            }
                            if (idx == (uint32_t)(j + 1)) {
                                fallback_done_flags[j] = 1;
                                feature_mode_record(idx, current_offset);
                                if (tmp_hamming < bestHamming) {
                                    bestHamming = tmp_hamming;
                                    bestFeature = idx;
                                    bestPos = (uint16_t)current_offset;
                                    ambiguous = 0;
                                } else if (tmp_hamming == bestHamming && bestFeature != idx) {
                                    ambiguous = 1;
                                }
                                break;
                            }
                        }
                    }
                    scan_from = anchor_pos + 1;
                    anchor_pos = pf_find_anchor_position(sequence, read_len, group->anchor, group->anchor_len, scan_from);
                }
            }
        } else {
            // Fallback path if grouped cache is unavailable.
            for (int j = 0; j < n_features; j++) {
                if (fallback_done_flags[j] || mode_anchor_seen_flags[j]) {
                    continue;
                }
                int expected_offset = features->feature_offsets[j];
                int feature_len = features->feature_lengths[j];
                int matched = 0;
                for (int anchor_kind = 0; anchor_kind < PF_ANCHOR_KINDS && !matched; anchor_kind++) {
                    const char *anchor = NULL;
                    int anchor_len = 0;
                    if (!pf_get_feature_anchor(features, j, expected_offset, anchor_kind, &anchor, &anchor_len)) {
                        continue;
                    }
                    int scan_from = 0;
                    int anchor_pos = pf_find_anchor_position(sequence, read_len, anchor, anchor_len, scan_from);
                    while (anchor_pos >= 0) {
                        int bc_pos = pf_anchor_bc_position(anchor_kind, anchor_pos, expected_offset, feature_len);
                        int offsets[3] = {0, -1, 1};
                        for (int k = 0; k < 3; k++) {
                            int current_offset = bc_pos + offsets[k];
                            if (current_offset < 0 || (size_t)current_offset + feature_len > read_len) {
                                continue;
                            }
                            if (current_offset >= offset_cache_len) {
                                continue;
                            }
                            uint32_t idx = 0;
                            int tmp_hamming = maxHammingDistance + 1;
                            if (offset_cache_valid[current_offset]) {
                                idx = offset_cached_idx[current_offset];
                                tmp_hamming = offset_cached_hamming[current_offset];
                            } else {
                                const int query_max_hamming = adaptive_query_max_hamming(features, maxHammingDistance, bestHamming, bestFeature);
                                idx = simpleCorrectFeature(sequence + current_offset, features, max_feature_n, query_max_hamming, &tmp_hamming, stats);
                                offset_cache_valid[current_offset] = 1;
                                offset_cached_idx[current_offset] = idx;
                                offset_cached_hamming[current_offset] = tmp_hamming;
                            }
                            if (idx == (uint32_t)(j + 1)) {
                                matched = 1;
                                fallback_done_flags[j] = 1;
                                feature_mode_record(idx, current_offset);
                                if (tmp_hamming < bestHamming) {
                                    bestHamming = tmp_hamming;
                                    bestFeature = idx;
                                    bestPos = (uint16_t)current_offset;
                                    ambiguous = 0;
                                } else if (tmp_hamming == bestHamming && bestFeature != idx) {
                                    ambiguous = 1;
                                }
                                break;
                            }
                        }
                        if (matched) {
                            break;
                        }
                        scan_from = anchor_pos + 1;
                        anchor_pos = pf_find_anchor_position(sequence, read_len, anchor, anchor_len, scan_from);
                    }
                }
            }
        }

        } // General anchor geometry.

        if (!bestFeature &&
            __atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE) == 0) {
            char bf_ambiguous = 0;
            int bf_hamming = maxHammingDistance;
            char bf_match_seq[LINE_LENGTH];
            uint16_t bf_match_pos = 0;
            int bf_feat = checkAndCorrectFeature(sequence, features, maxHammingDistance,
                                                  nThreads, &bf_hamming, bf_match_seq,
                                                  max_feature_n, &bf_ambiguous, &bf_match_pos, stats);
            if (!bf_ambiguous && bf_feat > 0 && bf_hamming <= maxHammingDistance) {
                bestFeature = (uint32_t)bf_feat;
                bestHamming = bf_hamming;
                bestPos = bf_match_pos;
                ambiguous = 0;
                feature_mode_record(bf_feat, (int)bf_match_pos);
            }
        }

        if (!ambiguous && bestFeature && bestHamming <= maxHammingDistance) {
            *feature_index = bestFeature;
            *hamming_distance = bestHamming;
            *match_position = bestPos;
            memcpy(matching_sequence, sequence + bestPos, features->feature_lengths[bestFeature - 1]);
            matching_sequence[features->feature_lengths[bestFeature - 1]] = '\0';
        } else {
            *feature_index = 0;
            *hamming_distance = bestHamming;
        }
        return;
    }
    if (require_feature_anchor_match) {
        if (features && features->feature_offsets && pf_has_anchor_arrays(features)) {
            const size_t read_len = strlen(sequence);
            for (int j = 0; j < features->number_of_features; j++) {
                int expected_offset = features->feature_offsets[j];
                int feature_len = features->feature_lengths[j];
                for (int anchor_kind = 0; anchor_kind < PF_ANCHOR_KINDS; anchor_kind++) {
                    const char *anchor = NULL;
                    int anchor_len = 0;
                    if (!pf_get_feature_anchor(features, j, expected_offset, anchor_kind, &anchor, &anchor_len)) {
                        continue;
                    }
                    int scan_from = 0;
                    int anchor_pos = pf_find_anchor_position(sequence, read_len, anchor, anchor_len, scan_from);
                    while (anchor_pos >= 0) {
                        int bc_pos = pf_anchor_bc_position(anchor_kind, anchor_pos, expected_offset, feature_len);
                        if (bc_pos >= 0 && (size_t)bc_pos + feature_len <= read_len) {
                            int tmp_hamming = 0;
                            uint32_t idx = simpleCorrectFeature(sequence + bc_pos, features, max_feature_n, maxHammingDistance, &tmp_hamming, stats);
                            if (idx == (uint32_t)(j + 1)) {
                                *feature_index = idx;
                                *hamming_distance = tmp_hamming;
                                *match_position = (uint16_t)bc_pos;
                                memcpy(matching_sequence, sequence + bc_pos, feature_len);
                                matching_sequence[feature_len] = '\0';
                                return;
                            }
                        }
                        scan_from = anchor_pos + 1;
                        anchor_pos = pf_find_anchor_position(sequence, read_len, anchor, anchor_len, scan_from);
                    }
                }
            }
        }
        *feature_index = 0;
        *hamming_distance = maxHammingDistance + 1;
        return;
    }
    if (use_feature_anchor_search && features && features->feature_offsets && pf_has_anchor_arrays(features)) {
        const size_t read_len = strlen(sequence);
        for (int j = 0; j < features->number_of_features; j++) {
            int expected_offset = features->feature_offsets[j];
            int feature_len = features->feature_lengths[j];
            for (int anchor_kind = 0; anchor_kind < PF_ANCHOR_KINDS; anchor_kind++) {
                const char *anchor = NULL;
                int anchor_len = 0;
                if (!pf_get_feature_anchor(features, j, expected_offset, anchor_kind, &anchor, &anchor_len)) {
                    continue;
                }
                int scan_from = 0;
                int anchor_pos = pf_find_anchor_position(sequence, read_len, anchor, anchor_len, scan_from);
                while (anchor_pos >= 0) {
                    int bc_pos = pf_anchor_bc_position(anchor_kind, anchor_pos, expected_offset, feature_len);
                    if (bc_pos >= 0 && (size_t)bc_pos + feature_len <= read_len) {
                        int tmp_hamming = 0;
                        uint32_t idx = simpleCorrectFeature(sequence + bc_pos, features, max_feature_n, maxHammingDistance, &tmp_hamming, stats);
                        if (idx == (uint32_t)(j + 1)) {
                            *feature_index = idx;
                            *hamming_distance = tmp_hamming;
                            *match_position = (uint16_t)bc_pos;
                            memcpy(matching_sequence, sequence + bc_pos, feature_len);
                            matching_sequence[feature_len] = '\0';
                            return;
                        }
                    }
                    scan_from = anchor_pos + 1;
                    anchor_pos = pf_find_anchor_position(sequence, read_len, anchor, anchor_len, scan_from);
                }
            }
        }
    }
    if (!use_feature_offset_array && limit_search != -1 && feature_constant_offset >= 0) {
        /* Build nearby candidate offsets in deterministic order: 0, +1, -1, +2, -2, ... */
        const int max_candidates = 2 * limit_search + 1;
        int candidate_offsets[max_candidates > 0 ? max_candidates : 1];
        int ncandidates = 0;
        for (int i = 0; i <= limit_search; i++) {
            for (int sign = 1; sign >= -1; sign -= 2) {
                if (i == 0 && sign == -1) {
                    continue;
                }
                int current_offset = feature_constant_offset + (i * sign);
                if (current_offset < 0 || current_offset >= (int)read_len) {
                    continue;
                }
                candidate_offsets[ncandidates++] = current_offset;
            }
        }

        if (feature_limited_fallback_mode == 1 && stats) {
            stats->limited_simple_fallback_calls++;
        }
        if (feature_limited_fallback_mode == 0 && stats) {
            stats->limited_full_fallback_calls++;
        }

        /*
         * Distance-phased policy over nearby offsets:
         * pass 0: exact hash at all candidate positions
         * pass 1: <=1 hash at all candidate positions (accept only d=1)
         * pass 2: <=2 hash at all candidate positions (accept only d=2)
         * ...
         */
        for (int d = 0; d <= maxHammingDistance; d++) {
            uint32_t pass_feature = 0;
            uint16_t pass_match_position = 0;
            int pass_ambiguous = 0;
            int pass_found = 0;
            for (int oi = 0; oi < ncandidates; oi++) {
                int current_offset = candidate_offsets[oi];
                int tmp_hamming = maxHammingDistance + 1;
                uint32_t idx = simpleCorrectFeature(
                    sequence + current_offset,
                    features,
                    max_feature_n,
                    d,
                    &tmp_hamming,
                    stats
                );
                if (d == 0 && stats) {
                    stats->limited_exact_checks++;
                }
                if (!idx || tmp_hamming != d) {
                    continue;
                }
                if (d == 0 && stats) {
                    stats->limited_exact_hits++;
                }
                pass_found = 1;
                if (!pass_feature) {
                    pass_feature = idx;
                    pass_match_position = (uint16_t)current_offset;
                } else if (pass_feature != idx) {
                    pass_ambiguous = 1;
                }
            }

            if (pass_found) {
                if (!pass_ambiguous) {
                    if (feature_limited_fallback_mode == 1 && stats && d > 0) {
                        stats->limited_simple_fallback_hits++;
                    }
                    if (feature_limited_fallback_mode == 0 && stats && d > 0) {
                        stats->limited_full_fallback_hits++;
                    }
                    *feature_index = pass_feature;
                    *hamming_distance = d;
                    *match_position = pass_match_position;
                    memcpy(matching_sequence, sequence + pass_match_position, features->feature_lengths[pass_feature - 1]);
                    matching_sequence[features->feature_lengths[pass_feature - 1]] = '\0';
                } else {
                    *feature_index = 0;
                    *hamming_distance = d;
                }
                return;
            }
        }

        *feature_index = 0;
        *hamming_distance = maxHammingDistance + 1;
        return;
    }
    static __thread unsigned long long _trace_tiered_hit = 0;
    static __thread unsigned long long _trace_tiered_miss = 0;
    static __thread unsigned long long _trace_tiered_ambig = 0;
    static __thread unsigned long long _trace_legacy = 0;
    static __thread unsigned long long _trace_fallthrough = 0;
    static __thread unsigned long long _trace_total = 0;
    const int trace_tiered = pf_trace_tiered_enabled();
    int bestHammingDistance=0;
    int variableMaxHammingDistance=maxHammingDistance;
    uint32_t myFeatureIndex=0;
    if (trace_tiered) _trace_total++;
    if (!use_feature_offset_array && feature_constant_offset >= 0) {
        const int feat_len = features->common_length;
        const int can_use_tiered = (features->number_of_mismatched_features == 0 &&
                                     feat_len > 0);

        if (can_use_tiered) {
            const int offsets[3] = { feature_constant_offset,
                                     feature_constant_offset + 1,
                                     feature_constant_offset - 1 };
            int tiered_hamming = maxHammingDistance + 1;
            uint16_t tiered_match_position = 0;
            const int tiered_feature_index = pf_search_hash_offsets(
                sequence,
                (int)read_len,
                features,
                maxHammingDistance,
                max_feature_n,
                offsets,
                3,
                hot_d0,
                &tiered_hamming,
                &tiered_match_position);

            if (tiered_feature_index > 0) {
                if (trace_tiered) _trace_tiered_hit++;
                *feature_index = (uint32_t)tiered_feature_index;
                *hamming_distance = tiered_hamming;
                *match_position = tiered_match_position;
                memcpy(matching_sequence,
                       sequence + tiered_match_position,
                       features->feature_lengths[tiered_feature_index - 1]);
                matching_sequence[features->feature_lengths[tiered_feature_index - 1]] = '\0';
                return;
            }
            if (tiered_hamming <= maxHammingDistance) {
                if (trace_tiered) _trace_tiered_ambig++;
                *feature_index = 0;
                *hamming_distance = tiered_hamming;
                *match_position = tiered_match_position;
                return;
            }
            if (trace_tiered) _trace_tiered_miss++;

        } else {
            if (trace_tiered) _trace_legacy++;
            /* Legacy per-offset cascade for mismatched-length features */
            int constantHammingDistance=0;
            myFeatureIndex = simpleCorrectFeature(sequence + feature_constant_offset, features, max_feature_n, maxHammingDistance, &constantHammingDistance, stats);
            if (myFeatureIndex) {
                memcpy(matching_sequence, sequence + feature_constant_offset, features->feature_lengths[myFeatureIndex - 1]);
                matching_sequence[features->feature_lengths[myFeatureIndex - 1]] = '\0';
                *match_position = feature_constant_offset;
                bestHammingDistance=constantHammingDistance;
                variableMaxHammingDistance=constantHammingDistance;
                if (constantHammingDistance == 0) {
                    *feature_index = myFeatureIndex;
                    *hamming_distance = bestHammingDistance;
                    return;
                }
            }
            int minusOne_feature_constant_offset = feature_constant_offset - 1;
            if (minusOne_feature_constant_offset >= 0) {
                int minusOneFeatureIndex = simpleCorrectFeature(sequence + minusOne_feature_constant_offset, features, max_feature_n, maxHammingDistance, &constantHammingDistance, stats);
                if (minusOneFeatureIndex && constantHammingDistance == 0) {
                    *feature_index = minusOneFeatureIndex;
                    *hamming_distance = bestHammingDistance;
                    *match_position = minusOne_feature_constant_offset;
                    return;
                }
                if (minusOneFeatureIndex && constantHammingDistance < bestHammingDistance) {
                    bestHammingDistance=constantHammingDistance;
                    myFeatureIndex=minusOneFeatureIndex;
                    *match_position = minusOne_feature_constant_offset;
                }
            }
            int plusOne_feature_constant_offset = feature_constant_offset + 1;
            if (plusOne_feature_constant_offset < (int)read_len) {
                int plusOneFeatureIndex = simpleCorrectFeature(sequence + plusOne_feature_constant_offset, features, max_feature_n, maxHammingDistance, &constantHammingDistance, stats);
                if (plusOneFeatureIndex && constantHammingDistance == 0) {
                    *feature_index = plusOneFeatureIndex;
                    *hamming_distance = bestHammingDistance;
                    *match_position = plusOne_feature_constant_offset;
                    return;
                }
                if (plusOneFeatureIndex && constantHammingDistance < bestHammingDistance) {
                    bestHammingDistance=constantHammingDistance;
                    myFeatureIndex=plusOneFeatureIndex;
                    *match_position = plusOne_feature_constant_offset;
                }
            }
        }
    }
    if (myFeatureIndex && bestHammingDistance) {
        char ambiguous = 0;
        char new_matching_sequence[LINE_LENGTH];
        uint16_t new_match_position;
        int variableHammingDistance=variableMaxHammingDistance;
        int new_feature_index = checkAndCorrectFeature(sequence, features, variableMaxHammingDistance, nThreads, &variableHammingDistance, new_matching_sequence, max_feature_n, &ambiguous, &new_match_position, stats);
        if (variableHammingDistance < variableMaxHammingDistance) {
            myFeatureIndex = new_feature_index; // even if zero keep the new feature index because that would mean ambiguity
            strcpy(matching_sequence, new_matching_sequence);
            bestHammingDistance=variableHammingDistance;
            *match_position=new_match_position;
        }
    } else if (!myFeatureIndex) {
        char ambiguous = 0;
        char new_matching_sequence[LINE_LENGTH];
        uint16_t new_match_position;
        int variableHammingDistance=maxHammingDistance;
        int newFeatureIndex = checkAndCorrectFeature(sequence, features, variableMaxHammingDistance, nThreads, &variableHammingDistance, new_matching_sequence, max_feature_n, &ambiguous, &new_match_position, stats);
        if (!ambiguous && newFeatureIndex && variableHammingDistance <= maxHammingDistance) {
            bestHammingDistance=variableHammingDistance;
            strcpy(matching_sequence, new_matching_sequence);
            myFeatureIndex = newFeatureIndex;
            *match_position=new_match_position;
        }
    }
    if (bestHammingDistance > maxHammingDistance) {
        myFeatureIndex = 0;
    }
    if (trace_tiered && !myFeatureIndex && !bestHammingDistance) _trace_fallthrough++;
    *feature_index = myFeatureIndex;
    *hamming_distance = bestHammingDistance;
    if (trace_tiered && (_trace_total & 0x1FFF) == 0 && _trace_total > 0) {
        fprintf(stderr, "[TRACE tid=%d] total=%llu tiered_hit=%llu tiered_miss=%llu tiered_ambig=%llu legacy=%llu fallthrough=%llu le1_enabled=%d common_len=%d mismatched=%d\n",
                (int)(unsigned long)pthread_self() % 1000, _trace_total,
                _trace_tiered_hit, _trace_tiered_miss, _trace_tiered_ambig,
                _trace_legacy, _trace_fallthrough,
                features ? features->feature_hamming_le1_enabled : -1,
                features ? features->common_length : -1,
                features ? features->number_of_mismatched_features : -1);
    }
}

/* A pattern match defines the whole candidate window. Guide bases outside
 * that window cannot compete, including a shorter guide with a different
 * flank. Rank all valid occurrences, even ones far from the modal offset. */
static void search_anchored_guides(const char *sequence, feature_arrays *features,
                                   int max_hd, int max_n, uint32_t *feature_index,
                                   int *distance, char *match, uint16_t *position,
                                   statistics *stats) {
    const int read_len = (int)strcspn(sequence, "\r\n");
    const int count = features->number_of_features;
    int best = max_hd + 1, winner = 0, best_pos = 0, tied = 0;
    int saw_n = 0, rejected_n = 0;
    for (int i = 0; i < count; ) {
        const pf_guide_layout *group = features->guide_layouts + i;
        i += group->group_size;
        const int left = (int)strlen(group->prefix);
        const int right = (int)strlen(group->suffix);
        const int len = group->length;
        if (left + len + right > read_len) continue;
        const int prefix = left && strpbrk(group->prefix, "ACGTacgt");
        const char *anchor = prefix ? group->prefix : group->suffix;
        int from = 0, hit;
        while ((hit = pf_find_anchor_position(sequence, read_len, anchor,
                                              prefix ? left : right, from)) >= 0) {
            from = hit + 1;
            const int pos = prefix ? hit + left : hit - len;
            if (pos < left || pos + len + right > read_len) continue;
            if (prefix && right && !pf_anchor_matches_at(sequence, read_len, pos + len,
                                                          group->suffix, right)) continue;
            if (!prefix && left && !pf_anchor_matches_at(sequence, read_len, pos - left,
                                                          group->prefix, left)) continue;

            const char *query = sequence + pos;
            int ns = 0, valid = 1;
            for (int k = 0; k < len; ++k) {
                if (query[k] == 'N') ++ns;
                else if (query[k] != 'A' && query[k] != 'C' &&
                         query[k] != 'G' && query[k] != 'T') valid = 0;
            }
            if (!valid) continue;
            saw_n |= ns > 0;
            if (ns > max_n) {
                rejected_n = 1;
                continue;
            }
            int candidate = 0, hd = max_hd + 1, ambiguous = 0;
            /* The fixed-length lookup needs the active panel, unique keys
             * and a complete table for the requested distance. A hit in
             * another layout must never mask an eligible guide. */
            const int covered = max_hd == 0 ||
                (max_hd == 1 && features->feature_hamming_le1_enabled) ||
                (max_hd == 2 && features->feature_hamming_le2_enabled);
            if (!ns && covered && group->group_size == count &&
                len <= MAX_FIXED_KEY_SEQ_LENGTH_128 &&
                feature_code_hash_mode == features->code_hash_mode &&
                (feature_code_hash_mode == SEQ_KEY_64 ?
                 feature_code_hash.h64 == features->feature_code_hash.h64 :
                 feature_code_hash.h128 == features->feature_code_hash.h128) &&
                seq_hash_size(&features->feature_code_hash, features->code_hash_mode) == (khint_t)count) {
                candidate = pf_single_offset_hash_search(query, len, features, max_hd,
                                                          NULL, &hd, &ambiguous);
            } else {
                /* Permitted Ns can expand to the reference base. Minimize over
                 * those expansions directly, without allocating 4^N strings. */
                for (int j = 0; j < group->group_size; ++j) {
                    const int idx = group[j].index;
                    const char *ref = features->feature_sequences[idx];
                    int d = 0;
                    for (int k = 0; k < len; ++k) {
                        d += query[k] != 'N' && query[k] != ref[k];
                        if (d > hd || d > max_hd) break;
                    }
                    if (d < hd) {
                        candidate = idx + 1;
                        hd = d;
                        ambiguous = 0;
                    } else if (d == hd) {
                        ambiguous = 1;
                    }
                }
            }
            if (hd > max_hd || hd > best) continue;
            if (hd < best) {
                best = hd;
                winner = candidate;
                best_pos = pos;
                tied = ambiguous;
            } else if (ambiguous || candidate != winner) {
                tied = 1;
            }
        }
    }
    *feature_index = tied ? 0 : (uint32_t)winner;
    *distance = best;
    *position = *feature_index ? (uint16_t)best_pos : 0;
    match[0] = '\0';
    if (*feature_index) {
        const int len = features->feature_lengths[winner-1];
        memcpy(match, sequence + best_pos, len);
        match[len] = '\0';
    }
    pf_stats_record_resolve(stats, saw_n, tied ? PF_RESOLVE_REASON_AMBIGUOUS_TIE :
                            winner ? PF_RESOLVE_REASON_RESOLVED :
                            rejected_n ? PF_RESOLVE_REASON_TOO_MANY_N : PF_RESOLVE_REASON_NO_HIT);
}

static void process_feature_sequence_internal(char *sequence, feature_arrays *features,
                                              int maxHammingDistance, int nThreads,
                                              int feature_constant_offset, int max_feature_n,
                                              uint32_t *feature_index, int *hamming_distance,
                                              char *matching_sequence, uint16_t *match_position,
                                              statistics *stats, seq_hash_t *hot_d0) {
    if (features && features->guide_layouts) {
        search_anchored_guides(sequence, features, maxHammingDistance, max_feature_n,
                               feature_index, hamming_distance, matching_sequence, match_position, stats);
        return;
    }
    search_feature_sequence(sequence, features, maxHammingDistance, nThreads,
                            feature_constant_offset, max_feature_n, feature_index,
                            hamming_distance, matching_sequence, match_position, stats, hot_d0);
}

void process_feature_sequence(char *sequence, feature_arrays *features, int maxHammingDistance, int nThreads, int feature_constant_offset, int max_feature_n, uint32_t *feature_index, int *hamming_distance, char *matching_sequence, uint16_t *match_position, statistics *stats) {
    process_feature_sequence_internal(sequence, features, maxHammingDistance, nThreads,
                                      feature_constant_offset, max_feature_n,
                                      feature_index, hamming_distance,
                                      matching_sequence, match_position,
                                      stats, NULL);
}

struct pf_direct_consumer_state {
    fastq_processor *processor_args;
    const sample_args *sample_args;
    struct chem_detect_state *chem_detect;
    int permit_hooks_enabled;
    uint64_t (*permit_acquire_hook)(void *hook_ctx);
    void (*permit_release_hook)(void *hook_ctx,
                                uint64_t wait_ns,
                                uint64_t work_units,
                                uint64_t work_bytes,
                                uint64_t work_ns);
    void *permit_hook_ctx;
    statistics *stats;
    data_structures *hashes;
    memory_pool_collection *pools;
    int thread_id;
    int nreaders;
    char *lines_buffer;
    char *lines[6];
    char **barcode_lines;
    char **forward_lines;
    char **reverse_lines;
    int permit_batch_count;
    uint64_t permit_batch_wait_ns;
    double permit_batch_start_sec;
    uint64_t permit_batch_work_bytes;
    seq_hash_t thread_hot_d0;
    int thread_hot_d0_active;
    unsigned int hot_check_counter;
};

void pf_direct_consumer_flush_permit(pf_direct_consumer_state *state) {
    if (!state || !state->permit_hooks_enabled || state->permit_batch_count <= 0) {
        return;
    }
    const double work_end_sec = get_time_in_seconds();
    uint64_t work_ns = 0;
    if (work_end_sec > state->permit_batch_start_sec) {
        work_ns = (uint64_t)((work_end_sec - state->permit_batch_start_sec) * 1000000000.0);
    }
    state->permit_release_hook(state->permit_hook_ctx,
                               state->permit_batch_wait_ns,
                               (uint64_t)state->permit_batch_count,
                               state->permit_batch_work_bytes,
                               work_ns);
    state->permit_batch_count = 0;
    state->permit_batch_wait_ns = 0;
    state->permit_batch_start_sec = 0.0;
    state->permit_batch_work_bytes = 0;
}

pf_direct_consumer_state *pf_direct_consumer_state_create(fastq_processor *processor_args,
                                                          int nreaders) {
    if (!processor_args || !processor_args->sample_args ||
        (nreaders != 2 && nreaders != 3)) {
        return NULL;
    }

    pf_direct_consumer_state *state =
        (pf_direct_consumer_state *)calloc(1, sizeof(pf_direct_consumer_state));
    if (!state) {
        return NULL;
    }

    const sample_args *sample_args = processor_args->sample_args;
    const int thread_id = processor_args->thread_id;
    state->processor_args = processor_args;
    state->sample_args = sample_args;
    state->chem_detect = sample_args->chem_detect;
    state->permit_hooks_enabled = sample_args->permit_hooks_enabled &&
                                  sample_args->permit_acquire_hook != NULL &&
                                  sample_args->permit_release_hook != NULL;
    state->permit_acquire_hook = sample_args->permit_acquire_hook;
    state->permit_release_hook = sample_args->permit_release_hook;
    state->permit_hook_ctx = sample_args->permit_hook_ctx;
    state->stats = &sample_args->stats[thread_id];
    state->hashes = &sample_args->hashes[thread_id];
    state->pools = sample_args->pools[thread_id];
    state->thread_id = thread_id;
    state->nreaders = nreaders;
    state->lines_buffer = (char *)malloc(6 * LINE_LENGTH);
    if (!state->lines_buffer) {
        free(state);
        return NULL;
    }
    for (int i = 0; i < 6; i++) {
        state->lines[i] = state->lines_buffer + i * LINE_LENGTH;
    }
    state->barcode_lines = state->lines;
    if (nreaders == 3) {
        state->forward_lines = state->lines + 2;
        state->reverse_lines = state->lines + 4;
    } else {
        state->forward_lines = state->lines + 2;
        state->reverse_lines = NULL;
    }

    pf_trace_reads_init_once();
    pf_trace_anchor_init_once();
    memset(&state->thread_hot_d0, 0, sizeof(state->thread_hot_d0));
    feature_arrays *features = sample_args->features;
    if ((pf_get_lookup_strategy() >= PF_STRATEGY_HOT_D0 || use_hot_hash) &&
        features &&
        features->number_of_mismatched_features == 0 &&
        features->common_length > 0) {
        seq_hash_init(&state->thread_hot_d0, features->code_hash_mode);
        if ((features->code_hash_mode == SEQ_KEY_64 && state->thread_hot_d0.h64) ||
            (features->code_hash_mode == SEQ_KEY_128 && state->thread_hot_d0.h128)) {
            state->thread_hot_d0_active = 1;
        }
    }

    return state;
}

int pf_direct_consumer_process_record(pf_direct_consumer_state *state,
                                      const char *barcode_sequence,
                                      const char *barcode_quality,
                                      const char *feature_sequence,
                                      const char *feature_quality,
                                      const char *feature_sequence2,
                                      const char *feature_quality2) {
    if (!state || !barcode_sequence || !barcode_quality ||
        !feature_sequence || !feature_quality) {
        return 0;
    }
    if (state->nreaders == 3 && (!feature_sequence2 || !feature_quality2)) {
        return 0;
    }
    if (state->sample_args->probe_only &&
        state->chem_detect &&
        state->chem_detect->done) {
        return 1;
    }

    const char *fields[6] = {barcode_sequence, barcode_quality, feature_sequence,
                             feature_quality, feature_sequence2, feature_quality2};
    size_t lengths[6];
    for (int i = 0; i < 6; ++i) lengths[i] = fields[i] ? strlen(fields[i]) : 0;
    return pf_direct_consumer_process_views(state, fields, lengths);
}

int pf_direct_consumer_process_views(pf_direct_consumer_state *state,
                                     const char *const *fields, const size_t *lengths) {
    if (!state || !fields || !lengths) return 0;
    if (state->sample_args->probe_only && state->chem_detect && state->chem_detect->done) return 1;
    uint64_t work_bytes = 0;
    for (int i = 0; i < 2 * state->nreaders; ++i) {
        size_t length = lengths[i];
        if (!fields[i] && !(i & 1)) return 0;
        if (!fields[i] && length) return 0;
        if (!fields[i]) length = lengths[i-1];
        if (length >= LINE_LENGTH) return 0;
        /* Default quality covers sequence bases, excluding its line ending. */
        if (!fields[i] && length && fields[i-1][length-1] == '\n') --length;
        int newline = fields[i] && length && fields[i][length-1] == '\n';
        if (length + (newline ? 1 : 2) > LINE_LENGTH) return 0;
        if (fields[i]) memcpy(state->lines[i], fields[i], length);
        else memset(state->lines[i], 'I', length);
        if (!newline) state->lines[i][length++] = '\n';
        state->lines[i][length] = '\0';
        work_bytes += length;
    }

    const sample_args *sample_args = state->sample_args;
    const int feature_constant_offset = sample_args->feature_constant_offset;
    const int barcode_constant_offset = sample_args->barcode_constant_offset;
    feature_arrays *features = sample_args->features;
    const int maxHammingDistance = sample_args->maxHammingDistance;
    const int nThreads = sample_args->nThreads;
    statistics *stats = state->stats;
    data_structures *hashes = state->hashes;
    memory_pool_collection *pools = state->pools;

    if (state->chem_detect && !state->chem_detect->done) {
        unsigned long long ticket = __sync_add_and_fetch(&state->chem_detect->ticket, 1);
        if (ticket <= (unsigned long long)state->chem_detect->max_reads) {
            char *barcode_seq = state->barcode_lines[0] + barcode_constant_offset;
            if (strlen(barcode_seq) >= (size_t)barcode_length) {
                char bc_buf[barcode_length + 1];
                memcpy(bc_buf, barcode_seq, barcode_length);
                bc_buf[barcode_length] = '\0';

                unsigned char raw_code[barcode_code_length];
                string2code(bc_buf, barcode_length, raw_code);
                uint32_t raw_key = feature_barcode_key(raw_code, barcode_code_length);
                if (kh_get(u32ptr, whitelist_hash, raw_key) != kh_end(whitelist_hash)) {
                    __sync_add_and_fetch(&state->chem_detect->raw_hits, 1);
                }

                translate_nxt_inplace(bc_buf, barcode_length);
                unsigned char nxt_code[barcode_code_length];
                string2code(bc_buf, barcode_length, nxt_code);
                uint32_t nxt_key = feature_barcode_key(nxt_code, barcode_code_length);
                if (kh_get(u32ptr, whitelist_hash, nxt_key) != kh_end(whitelist_hash)) {
                    __sync_add_and_fetch(&state->chem_detect->nxt_hits, 1);
                }
            }

            if (ticket == (unsigned long long)state->chem_detect->max_reads) {
                chem_detect_decide(state->chem_detect);
            }
        }
    }

    if (sample_args->probe_only && state->chem_detect && state->chem_detect->done) {
        return 1;
    }

    if (state->permit_hooks_enabled && state->permit_batch_count == 0) {
        state->permit_batch_wait_ns = state->permit_acquire_hook(state->permit_hook_ctx);
        state->permit_batch_start_sec = get_time_in_seconds();
        state->permit_batch_work_bytes = 0;
    }

    char matching_sequence[LINE_LENGTH];
    int hamming_distance = 0;
    uint32_t feature_index = 0;
    uint16_t match_position = 0;
    int missing_flag = 0;
    int barcode_ok = 0;

    if (sample_args->exact_barcode_prior && !sample_args->probe_only)
        record_exact_barcode(hashes, state->barcode_lines[0], barcode_constant_offset);
    int mate = 0;
    if (state->forward_lines && state->reverse_lines) {
        char *sequences[2] = {0, 0};
        int orientations[2] = {0, 0};
        sequences[0] = state->forward_lines[0];
        sequences[1] = state->reverse_lines[0];
        orientations[0] = 1;
        orientations[1] = 0;
        mate = process_multiple_feature_sequences(2, sequences, orientations, features,
                                           maxHammingDistance, nThreads,
                                           feature_constant_offset, max_feature_n,
                                           &feature_index, &hamming_distance,
                                           matching_sequence, &match_position,
                                           stats);
    } else {
        char *sequence = state->forward_lines ? state->forward_lines[0] : state->reverse_lines[0];
        process_feature_sequence_internal(sequence, features, maxHammingDistance, nThreads,
                                          feature_constant_offset, max_feature_n,
                                          &feature_index, &hamming_distance,
                                          matching_sequence, &match_position,
                                          stats,
                                          state->thread_hot_d0_active ? &state->thread_hot_d0 : NULL);
    }

    if (feature_index) {
        matching_sequence[features->feature_lengths[feature_index - 1]] = '\0';
        insert_feature_sequence(matching_sequence, feature_index, hamming_distance,
                                match_position, hashes, pools);
        barcode_ok = accept_feature(state->barcode_lines, max_barcode_n, feature_index, match_position,
                                    hashes, pools, stats, barcode_constant_offset, state->lines[3 + 2*mate],
                                    pf_umi_uses_quality(sample_args->umi_policy.mode) ?
                                    features->feature_lengths[feature_index - 1] : 0);
    } else {
        missing_flag = 1;
    }

    stats->number_of_reads++;
    if (state->thread_hot_d0_active && features && ((++state->hot_check_counter & 0x3FFFu) == 0u)) {
        khint_t hot_sz = seq_hash_size(&state->thread_hot_d0, features->code_hash_mode);
        khint_t full_sz = seq_hash_size(&features->feature_code_hash, features->code_hash_mode);
        if (full_sz > 0 && hot_sz >= full_sz / 10) {
            seq_hash_destroy(&state->thread_hot_d0, features->code_hash_mode);
            memset(&state->thread_hot_d0, 0, sizeof(state->thread_hot_d0));
            state->thread_hot_d0_active = 0;
        }
    }
    if (stats->number_of_reads % 1000000 == 0) {
        double elapsed_time = get_time_in_seconds() - stats->start_time;
        fprintf(stderr, "Processed %ld million reads in %.1f seconds\n",
                stats->number_of_reads / 1000000, elapsed_time);
    }
    if (missing_flag) {
        stats->nMismatches++;
        stats->total_unmatched_features++;
    }

    if (state->permit_hooks_enabled) {
        (void)barcode_ok;
        state->permit_batch_work_bytes += work_bytes;
        state->permit_batch_count++;
        if (state->permit_batch_count >= 64) {
            pf_direct_consumer_flush_permit(state);
        }
    }

    return 1;
}

void pf_direct_consumer_state_destroy(pf_direct_consumer_state *state) {
    if (!state) {
        return;
    }
    pf_direct_consumer_flush_permit(state);
    if (state->chem_detect && !state->chem_detect->done) {
        chem_detect_decide(state->chem_detect);
    }
    if (state->thread_hot_d0_active && state->sample_args && state->sample_args->features) {
        seq_hash_destroy(&state->thread_hot_d0, state->sample_args->features->code_hash_mode);
        state->thread_hot_d0_active = 0;
    }
    free(state->lines_buffer);
    free(state);
}

void *consume_reads(void *arg) {
    fastq_processor *processor_args = (fastq_processor *)arg;
    const int nsets = processor_args->nsets;
    fastq_reader_set **reader_sets = processor_args->reader_sets;
    const sample_args *sample_args = processor_args->sample_args;
    struct chem_detect_state *chem_detect = sample_args->chem_detect;
    const int permit_hooks_enabled = sample_args->permit_hooks_enabled &&
                                     sample_args->permit_acquire_hook != NULL &&
                                     sample_args->permit_release_hook != NULL;
    uint64_t (*permit_acquire_hook)(void *hook_ctx) = sample_args->permit_acquire_hook;
    void (*permit_release_hook)(void *hook_ctx, uint64_t wait_ns, uint64_t work_units, uint64_t work_bytes, uint64_t work_ns) = sample_args->permit_release_hook;
    void *permit_hook_ctx = sample_args->permit_hook_ctx;

    // Use thread-local statistics and hashes
    statistics *stats;  
    data_structures *hashes;  
    memory_pool_collection *pools;  
    const int thread_id = processor_args->thread_id;  
    // default to global (legacy) structures  
    stats  = &sample_args->stats[thread_id];  
    hashes = &sample_args->hashes[thread_id];  
    pools  = sample_args->pools[thread_id];

    int done=0;
    char *lines_buffer=malloc(6*LINE_LENGTH);
    char *lines[6];
    char done_flags[nsets];
    memset(done_flags, 0, nsets*sizeof(char));
    int rr_start = 0;
    int permit_batch_count = 0;
    uint64_t permit_batch_wait_ns = 0;
    double permit_batch_start_sec = 0.0;
    uint64_t permit_batch_work_bytes = 0;
    const int feature_constant_offset = sample_args->feature_constant_offset;
    const int barcode_constant_offset = sample_args->barcode_constant_offset;
    feature_arrays *features = sample_args->features;
    const int maxHammingDistance = sample_args->maxHammingDistance;
    const int nThreads = sample_args->nThreads;
    int nreaders=(reader_sets[0]->forward_reader && reader_sets[0]->reverse_reader)?3:2;
    const int lines_per_block=2*nreaders;           /* NEW – 4 or 6 lines */
    const int bootstrap_ordered_mode =
        (feature_mode_bootstrap_reads > 0 &&
         features &&
         features->feature_offsets &&
         feature_mode_hist &&
         feature_mode_offsets &&
         pf_has_anchor_arrays(features));
    const int bootstrap_serial_waiter = thread_id != 0 && bootstrap_ordered_mode;
    pf_trace_reads_init_once();
    pf_trace_anchor_init_once();
    seq_hash_t thread_hot_d0;
    memset(&thread_hot_d0, 0, sizeof(thread_hot_d0));
    int thread_hot_d0_active = 0;
    unsigned int hot_check_counter = 0;
    if ((pf_get_lookup_strategy() >= PF_STRATEGY_HOT_D0 || use_hot_hash) &&
        features &&
        features->number_of_mismatched_features == 0 &&
        features->common_length > 0) {
        seq_hash_init(&thread_hot_d0, features->code_hash_mode);
        if ((features->code_hash_mode == SEQ_KEY_64 && thread_hot_d0.h64) ||
            (features->code_hash_mode == SEQ_KEY_128 && thread_hot_d0.h128)) {
            thread_hot_d0_active = 1;
        }
    }
    bootstrap_replay_buf_t replay_buf;
    bootstrap_replay_init(&replay_buf);
    int replay_buf_drained = 0;
    for (int i=0; i<6; i++){
        lines[i]=lines_buffer+i*LINE_LENGTH;
    }
    char **barcode_lines = lines;
    char **forward_lines = 0;
    char **reverse_lines = 0;
    if (nreaders == 3) {
        forward_lines= lines + 2;
        reverse_lines = lines + 4;
    }
    if (nreaders == 2) {
        if (reader_sets[0]->forward_reader) {
            forward_lines = lines + 2;
        }
        else {
            reverse_lines = lines + 2;
        }
    }
    int empty_sweeps = 0;
    while (!done) {
        if (sample_args->probe_only && chem_detect && chem_detect->done) {
            for (int k = 0; k < nsets; k++) {
                pthread_mutex_lock(&reader_sets[k]->mutex);
                pthread_cond_signal(&reader_sets[k]->can_produce);
                pthread_mutex_unlock(&reader_sets[k]->mutex);
            }
            break;
        }

        if (bootstrap_serial_waiter) {
            int bootstrap_state =
                __atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE);
            if (bootstrap_state != 1) {
                if (bootstrap_state == 2) {
                    feature_mode_wait_for_finalize();
                } else if (feature_mode_reader_sets_drained(reader_sets, nsets)) {
                    break;
                } else {
                    usleep(100);
                }
                continue;
            }
        }

        if (empty_sweeps >= 2)
            usleep(100 * (empty_sweeps > 8 ? 8 : empty_sweeps));

        int data_available = 0;
        // During learning, wait for the next lane in round-robin order. Taking
        // whichever lane is ready changes the training population and which
        // reads receive the broader bootstrap search when decoder scheduling changes.
        const int ordered_bootstrap = bootstrap_ordered_mode &&
            __atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE) != 1;
        for (int sweep = 0; sweep < (ordered_bootstrap ? 1 : nsets); sweep++) {
            int i = (rr_start + sweep) % nsets;
            if (done_flags[i]){
                if (ordered_bootstrap) rr_start = (i + 1) % nsets;
                continue;
            }
            fastq_reader_set *set = reader_sets[i];

            int rc = pthread_mutex_trylock(&set->mutex);
            if (rc == EBUSY)
                continue;
            if (rc != 0) {
                fprintf(stderr, "FATAL: pthread_mutex_trylock returned %d (set %d)\n", rc, i);
                exit(EXIT_FAILURE);
            }

            if (set->filled < lines_per_block) {
                if (set->done && set->filled == 0) {
                    done_flags[i] = 1;
                    if (ordered_bootstrap) rr_start = (i + 1) % nsets;
                }
                pthread_mutex_unlock(&set->mutex);
                continue;
            }

            data_available = 1;
            empty_sweeps = 0;
            rr_start = (i + 1) % nsets;
            size_t c = set->consume_index;
            uint64_t work_bytes = 0;
            {
                char *end;
                end = stpcpy(barcode_lines[0], set->buffer[c]);
                work_bytes += (uint64_t)(end - barcode_lines[0]);
                end = stpcpy(barcode_lines[1], set->buffer[(c+1) % set->read_buffer_lines]);
                work_bytes += (uint64_t)(end - barcode_lines[1]);
            }
            if (forward_lines) {
                char *end;
                end = stpcpy(forward_lines[0], set->buffer[(c+2) % set->read_buffer_lines]);
                work_bytes += (uint64_t)(end - forward_lines[0]);
                end = stpcpy(forward_lines[1], set->buffer[(c+3) % set->read_buffer_lines]);
                work_bytes += (uint64_t)(end - forward_lines[1]);
            }
            if (reverse_lines) {
                int off = (nreaders == 3) ? 4 : 2;
                char *end;
                end = stpcpy(reverse_lines[0], set->buffer[(c+off) % set->read_buffer_lines]);
                work_bytes += (uint64_t)(end - reverse_lines[0]);
                end = stpcpy(reverse_lines[1], set->buffer[(c+off+1) % set->read_buffer_lines]);
                work_bytes += (uint64_t)(end - reverse_lines[1]);
            }
            set->consume_index = (set->consume_index + lines_per_block) % set->read_buffer_lines;
            set->filled      -= lines_per_block;
            pthread_cond_signal(&set->can_produce);
            pthread_mutex_unlock(&set->mutex);

            /* NXT/TRU auto-detection: sample first N reads */
            if (chem_detect && !chem_detect->done) {
                unsigned long long ticket = __sync_add_and_fetch(&chem_detect->ticket, 1);
                if (ticket <= (unsigned long long)chem_detect->max_reads) {
                    char *barcode_seq = barcode_lines[0] + barcode_constant_offset;
                    if (strlen(barcode_seq) >= (size_t)barcode_length) {
                        char bc_buf[barcode_length + 1];
                        memcpy(bc_buf, barcode_seq, barcode_length);
                        bc_buf[barcode_length] = '\0';

                        unsigned char raw_code[barcode_code_length];
                        string2code(bc_buf, barcode_length, raw_code);
                        uint32_t raw_key = feature_barcode_key(raw_code, barcode_code_length);
                        if (kh_get(u32ptr, whitelist_hash, raw_key) != kh_end(whitelist_hash)) {
                            __sync_add_and_fetch(&chem_detect->raw_hits, 1);
                        }

                        translate_nxt_inplace(bc_buf, barcode_length);
                        unsigned char nxt_code[barcode_code_length];
                        string2code(bc_buf, barcode_length, nxt_code);
                        uint32_t nxt_key = feature_barcode_key(nxt_code, barcode_code_length);
                        if (kh_get(u32ptr, whitelist_hash, nxt_key) != kh_end(whitelist_hash)) {
                            __sync_add_and_fetch(&chem_detect->nxt_hits, 1);
                        }
                    }

                    if (ticket == (unsigned long long)chem_detect->max_reads) {
                        chem_detect_decide(chem_detect);
                    }
                }
            }

            if (sample_args->probe_only && chem_detect && chem_detect->done) {
                break;
            }

            uint64_t wait_ns = 0;
            double work_start_sec = 0.0;
            if (permit_hooks_enabled && permit_batch_count == 0) {
                wait_ns = permit_acquire_hook(permit_hook_ctx);
                work_start_sec = get_time_in_seconds();
                permit_batch_wait_ns = wait_ns;
                permit_batch_start_sec = work_start_sec;
                permit_batch_work_bytes = 0;
            }

            //process the data
            char matching_sequence[LINE_LENGTH];
            int hamming_distance = 0;
            uint32_t feature_index = 0;
            uint16_t match_position = 0;
            int missing_flag=0;
            int barcode_ok = 0;
            int deferred_bootstrap_replay = 0;
            const int need_quality = pf_umi_uses_quality(sample_args->umi_policy.mode);
            if (sample_args->exact_barcode_prior && !sample_args->probe_only)
                record_exact_barcode(hashes, barcode_lines[0], barcode_constant_offset);
            int mate = 0;
            if (forward_lines && reverse_lines) {
                char *sequences[2]={0,0};
                int orientations[2]={0,0};
                sequences[0] = forward_lines[0];
                sequences[1] = reverse_lines[0];
                orientations[0] = 1;
                orientations[1] = 0;
                mate = process_multiple_feature_sequences(2, sequences, orientations, features, maxHammingDistance, nThreads, feature_constant_offset, max_feature_n, &feature_index, &hamming_distance, matching_sequence, &match_position, stats);
            }
            else {
                char *sequence=(forward_lines)?forward_lines[0]:reverse_lines[0];
                process_feature_sequence_internal(sequence, features, maxHammingDistance, nThreads,
                                                  feature_constant_offset, max_feature_n,
                                                  &feature_index, &hamming_distance,
                                                  matching_sequence, &match_position,
                                                  stats,
                                                  thread_hot_d0_active ? &thread_hot_d0 : NULL);
            }

            if (feature_mode_bootstrap_reads > 0 &&
                __atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE) != 1 &&
                feature_index == 0) {
                const char *feat_seq = (forward_lines) ? forward_lines[0]
                    : (reverse_lines ? reverse_lines[0] : NULL);
                const char *feat_seq2 = (forward_lines && reverse_lines)
                    ? reverse_lines[0] : NULL;
                if (feat_seq && bootstrap_replay_push(&replay_buf, barcode_lines[0],
                                                      barcode_lines[1], feat_seq,
                                                      feat_seq2, need_quality ? lines[3] : NULL,
                                                      need_quality && feat_seq2 ? lines[5] : NULL) == 0) {
                    deferred_bootstrap_replay = 1;
                } else if (feat_seq) {
                    if (need_quality) hashes->quality_failed = 1;
                    fprintf(stderr,
                            "WARNING: bootstrap replay buffer push failed; counting read as unmatched\n");
                }
            }

            // The mutex is removed from here
            if (!deferred_bootstrap_replay && feature_index){
                // need to have feature_index -1 because the feature index is 1 based but array in struct is 0 based
                matching_sequence[features->feature_lengths[feature_index - 1]] = '\0';
                insert_feature_sequence(matching_sequence, feature_index, hamming_distance, match_position, hashes, pools);
                barcode_ok = accept_feature(barcode_lines, max_barcode_n, feature_index, match_position,
                                            hashes, pools, stats, barcode_constant_offset, lines[3 + 2*mate],
                                            need_quality ? features->feature_lengths[feature_index - 1] : 0);
            }
            else if (!deferred_bootstrap_replay){
                missing_flag=1;
            }
            if (!deferred_bootstrap_replay &&
                pf_trace_anchor_enabled && features && features->feature_offsets &&
                pf_has_anchor_arrays(features)) {
                char *barcode_seq = barcode_lines[0] + barcode_constant_offset;
                char barcode_str[barcode_length + 1];
                memcpy(barcode_str, barcode_seq, barcode_length);
                barcode_str[barcode_length] = '\0';
                if (!pf_trace_anchor_list ||
                    pf_trace_list_contains(pf_trace_anchor_list, barcode_str)) {
                    if (pf_trace_anchor_all || feature_index == 0) {
                        if (pf_trace_anchor_max == 0 || pf_trace_anchor_emitted < pf_trace_anchor_max) {
                            char umi_str[umi_length + 1];
                            char feat_read[LINE_LENGTH];
                            const char *sequence = (forward_lines) ? forward_lines[0] : reverse_lines[0];
                            strncpy(feat_read, sequence, LINE_LENGTH - 1);
                            feat_read[LINE_LENGTH - 1] = '\0';
                            pf_trace_trim_newline(feat_read);
                            memcpy(umi_str, barcode_seq + barcode_length, umi_length);
                            umi_str[umi_length] = '\0';
                            fprintf(pf_trace_anchor_fp,
                                    "ANCHOR_TRACE bc=%s umi=%s feature_index=%u match_pos=%u seq=%s\n",
                                    barcode_str, umi_str, feature_index, match_position, feat_read);
                            const size_t read_len = strlen(feat_read);
                            for (int j = 0; j < features->number_of_features; j++) {
                                int expected_offset = features->feature_offsets[j];
                                int feature_len = features->feature_lengths[j];
                                for (int anchor_kind = 0; anchor_kind < PF_ANCHOR_KINDS; anchor_kind++) {
                                    const char *anchor = NULL;
                                    int anchor_len = 0;
                                    if (!pf_get_feature_anchor(features, j, expected_offset, anchor_kind, &anchor, &anchor_len)) {
                                        continue;
                                    }
                                    int scan_from = 0;
                                    int anchor_pos = pf_find_anchor_position(feat_read, read_len, anchor, anchor_len, scan_from);
                                    while (anchor_pos >= 0) {
                                        int bc_pos = pf_anchor_bc_position(anchor_kind, anchor_pos, expected_offset, feature_len);
                                        int tmp_hamming = 0;
                                        uint32_t idx = 0;
                                        if (bc_pos >= 0 && (size_t)bc_pos + feature_len <= read_len) {
                                            idx = simpleCorrectFeature(feat_read + bc_pos, features, max_feature_n, maxHammingDistance, &tmp_hamming, stats);
                                        }
                                        fprintf(pf_trace_anchor_fp,
                                                "  hit feat=%u name=%s anchor=%s anchor_pos=%d bc_pos=%d idx=%u hamming=%d\n",
                                                j + 1, features->feature_names[j],
                                                anchor_kind == PF_ANCHOR_PREFIX ? "prefix" : "suffix",
                                                anchor_pos, bc_pos, idx, tmp_hamming);
                                        scan_from = anchor_pos + 1;
                                        anchor_pos = pf_find_anchor_position(feat_read, read_len, anchor, anchor_len, scan_from);
                                    }
                                }
                            }
                            pf_trace_anchor_emitted++;
                        }
                    }
                }
            }
            if (!deferred_bootstrap_replay && barcode_ok && pf_trace_reads_enabled) {
                char *barcode_seq = barcode_lines[0] + barcode_constant_offset;
                char barcode_str[barcode_length + 1];
                memcpy(barcode_str, barcode_seq, barcode_length);
                barcode_str[barcode_length] = '\0';
                if (!pf_trace_reads_list ||
                    pf_trace_list_contains(pf_trace_reads_list, barcode_str)) {
                    char umi_str[umi_length + 1];
                    char bc_read[LINE_LENGTH];
                    char feat_read[LINE_LENGTH];
                    memcpy(umi_str, barcode_seq + barcode_length, umi_length);
                    umi_str[umi_length] = '\0';
                    strncpy(bc_read, barcode_lines[0], LINE_LENGTH - 1);
                    bc_read[LINE_LENGTH - 1] = '\0';
                    pf_trace_trim_newline(bc_read);
                    feat_read[0] = '\0';
                    if (forward_lines) {
                        strncpy(feat_read, forward_lines[0], LINE_LENGTH - 1);
                        feat_read[LINE_LENGTH - 1] = '\0';
                        pf_trace_trim_newline(feat_read);
                    } else if (reverse_lines) {
                        strncpy(feat_read, reverse_lines[0], LINE_LENGTH - 1);
                        feat_read[LINE_LENGTH - 1] = '\0';
                        pf_trace_trim_newline(feat_read);
                    }
                    fprintf(pf_trace_reads_fp,
                            "READ bc=%s umi=%s feat=%u match_pos=%u bc_seq=%s feat_seq=%s\n",
                            barcode_str, umi_str, feature_index, match_position, bc_read, feat_read);
                }
            }
            stats->number_of_reads++;
            if (thread_hot_d0_active && features && ((++hot_check_counter & 0x3FFFu) == 0u)) {
                khint_t hot_sz = seq_hash_size(&thread_hot_d0, features->code_hash_mode);
                khint_t full_sz = seq_hash_size(&features->feature_code_hash, features->code_hash_mode);
                if (full_sz > 0 && hot_sz >= full_sz / 10) {
                    seq_hash_destroy(&thread_hot_d0, features->code_hash_mode);
                    memset(&thread_hot_d0, 0, sizeof(thread_hot_d0));
                    thread_hot_d0_active = 0;
                }
            }
            if (stats->number_of_reads % 1000000 == 0)
            {
                double elapsed_time = get_time_in_seconds() - stats->start_time;
                fprintf(stderr, "Processed %ld million reads in %.1f seconds\n", stats->number_of_reads / 1000000, elapsed_time);
            }
            if (!deferred_bootstrap_replay && missing_flag){
                stats->nMismatches++;
                stats->total_unmatched_features++;
            }

            if (permit_hooks_enabled) {
                permit_batch_work_bytes += work_bytes;
                permit_batch_count++;
                if (permit_batch_count >= 64) {
                    const double work_end_sec = get_time_in_seconds();
                    uint64_t work_ns = 0;
                    if (work_end_sec > permit_batch_start_sec) {
                        work_ns = (uint64_t)((work_end_sec - permit_batch_start_sec) * 1000000000.0);
                    }
                    permit_release_hook(permit_hook_ctx, permit_batch_wait_ns,
                                        (uint64_t)permit_batch_count,
                                        permit_batch_work_bytes, work_ns);
                    permit_batch_count = 0;
                }
            }
            break; /* exit sweep loop */
        }
        done = 1;
        for (int i=0; i<nsets; i++){
            if (!done_flags[i]){
                done=0;
                break;
            }
        }
        if (!data_available && permit_hooks_enabled && permit_batch_count > 0) {
            double elapsed = get_time_in_seconds() - permit_batch_start_sec;
            permit_release_hook(permit_hook_ctx, permit_batch_wait_ns,
                                (uint64_t)permit_batch_count, permit_batch_work_bytes,
                                elapsed > 0 ? (uint64_t)(elapsed * 1e9) : 0);
            permit_batch_count = 0;
        }
        if (!done && !data_available) {
            empty_sweeps++;
        }
    }

    if (permit_hooks_enabled && permit_batch_count > 0) {
        const double work_end_sec = get_time_in_seconds();
        uint64_t work_ns = 0;
        if (work_end_sec > permit_batch_start_sec) {
            work_ns = (uint64_t)((work_end_sec - permit_batch_start_sec) * 1000000000.0);
        }
        permit_release_hook(permit_hook_ctx, permit_batch_wait_ns,
                            (uint64_t)permit_batch_count,
                            permit_batch_work_bytes, work_ns);
        permit_batch_count = 0;
    }

    if (!replay_buf_drained && replay_buf.count > 0 &&
        feature_mode_bootstrap_reads > 0 &&
        __atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE) != 1 &&
        __atomic_load_n(&feature_mode_reads_seen, __ATOMIC_ACQUIRE) >=
            (unsigned long long)feature_mode_bootstrap_reads) {
        fprintf(stderr,
                "[bootstrap-replay] thread %d waiting for bootstrap finalization (done=%d, %d buffered reads)\n",
                thread_id,
                __atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE),
                replay_buf.count);
        while (__atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE) != 1) {
            usleep(100);
        }
    }

    if (!replay_buf_drained && replay_buf.count > 0 &&
        __atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE) == 1) {
        bootstrap_replay_drain(&replay_buf, features, maxHammingDistance, nThreads,
                               feature_constant_offset, stats, hashes, pools,
                               barcode_constant_offset, &thread_hot_d0,
                               &thread_hot_d0_active, thread_id, "end-of-stream");
        replay_buf_drained = 1;
    } else if (!replay_buf_drained && replay_buf.count > 0) {
        fprintf(stderr,
                "[bootstrap-replay] thread %d discarding %d buffered reads (bootstrap_done=%d)\n",
                thread_id, replay_buf.count,
                __atomic_load_n(&feature_mode_bootstrap_done, __ATOMIC_ACQUIRE));
        for (int r = 0; r < replay_buf.count; r++) {
            stats->nMismatches++;
            stats->total_unmatched_features++;
        }
    }
    bootstrap_replay_free(&replay_buf);

    /* Drain finalization: if total reads < max_reads, decide now */
    if (chem_detect && !chem_detect->done) {
        chem_detect_decide(chem_detect);
    }

    if (thread_hot_d0_active) {
        seq_hash_destroy(&thread_hot_d0, features->code_hash_mode);
    }

    //free the lines buffer
    free(lines_buffer);
    pthread_exit(NULL);
}
void free_fastq_reader(fastq_reader *reader) {
    if (reader == NULL) return;
    // The gz_pointer is closed by the reader thread itself.
    free(reader->concatenated_filenames);
    free(reader->filenames);
    free(reader); // Free the reader struct itself here.
}
void free_fastq_reader_set(fastq_reader_set *reader_set) {
    free_fastq_reader(reader_set->barcode_reader);
    if (reader_set->forward_reader) {
        free_fastq_reader(reader_set->forward_reader);
    }
    if (reader_set->reverse_reader) {
        free_fastq_reader(reader_set->reverse_reader);
    }
    free(reader_set->buffer);
    free(reader_set->buffer_storage);
    pthread_mutex_destroy(&reader_set->mutex);
    pthread_cond_destroy(&reader_set->can_produce);
    pthread_cond_destroy(&reader_set->can_consume);
    free(reader_set);
}
void free_fastq_processor(fastq_processor *processor_args) {
    for (int i = 0; i < processor_args->nsets; i++) {
        if (processor_args->reader_sets[i]) {
            free_fastq_reader_set(processor_args->reader_sets[i]);
        }
    }
    pthread_mutex_destroy(&processor_args->process_mutex);
}
void merge_stats(statistics *merged_stats, statistics *thread_stats) {
    merged_stats->nMismatches += thread_stats->nMismatches;
    merged_stats->recovered += thread_stats->recovered;
    merged_stats->pending += thread_stats->pending;
    merged_stats->valid += thread_stats->valid;
    merged_stats->pending_recovered += thread_stats->pending_recovered;
    merged_stats->total_unmatched_features += thread_stats->total_unmatched_features;
    merged_stats->number_of_reads += thread_stats->number_of_reads;
    merged_stats->limited_exact_checks += thread_stats->limited_exact_checks;
    merged_stats->limited_exact_hits += thread_stats->limited_exact_hits;
    merged_stats->limited_simple_fallback_calls += thread_stats->limited_simple_fallback_calls;
    merged_stats->limited_simple_fallback_hits += thread_stats->limited_simple_fallback_hits;
    merged_stats->limited_full_fallback_calls += thread_stats->limited_full_fallback_calls;
    merged_stats->limited_full_fallback_hits += thread_stats->limited_full_fallback_hits;
    merged_stats->resolve_calls_total += thread_stats->resolve_calls_total;
    merged_stats->resolve_calls_multi_alt += thread_stats->resolve_calls_multi_alt;
    merged_stats->resolve_too_many_n += thread_stats->resolve_too_many_n;
    merged_stats->resolve_no_hit += thread_stats->resolve_no_hit;
    merged_stats->resolve_ambiguous_tie += thread_stats->resolve_ambiguous_tie;
    merged_stats->resolve_ambiguous_no_feature += thread_stats->resolve_ambiguous_no_feature;
    merged_stats->resolve_resolved += thread_stats->resolve_resolved;
    merged_stats->resolve_multi_alt_too_many_n += thread_stats->resolve_multi_alt_too_many_n;
    merged_stats->resolve_multi_alt_no_hit += thread_stats->resolve_multi_alt_no_hit;
    merged_stats->resolve_multi_alt_ambiguous_tie += thread_stats->resolve_multi_alt_ambiguous_tie;
    merged_stats->resolve_multi_alt_ambiguous_no_feature += thread_stats->resolve_multi_alt_ambiguous_no_feature;
    merged_stats->resolve_multi_alt_resolved += thread_stats->resolve_multi_alt_resolved;
}

typedef struct {
    void *dst_hash;
    memory_pool_collection *dst_pool;
} merge_context;

void merge_feature_counts(uint32_t key, void *value, void *user_data)
{
    merge_context *ctx = (merge_context *)user_data;
    khash_t(u32ptr) *dst = (khash_t(u32ptr)*)ctx->dst_hash;
    feature_counts *src_entry = (feature_counts *)value;
    khint_t k = kh_get(u32ptr, dst, key);
    feature_counts *dst_entry = (k != kh_end(dst)) ? (feature_counts*)kh_val(dst, k) : NULL;

    if (dst_entry) {
        /* merge the per-barcode feature counters */
        khint_t ksrc;
        for (ksrc = kh_begin(src_entry->counts); ksrc != kh_end(src_entry->counts); ++ksrc) {
            if (!kh_exist(src_entry->counts, ksrc)) continue;
            uint32_t feat_key = kh_key(src_entry->counts, ksrc);
            uint32_t add_val = kh_val(src_entry->counts, ksrc);
            khint_t kdst = kh_get(u32u32, dst_entry->counts, feat_key);
            if (kdst != kh_end(dst_entry->counts)) {
                kh_val(dst_entry->counts, kdst) += add_val;
            } else {
                int ret;
                khint_t kh = kh_put(u32u32, dst_entry->counts, feat_key, &ret);
                kh_val(dst_entry->counts, kh) = add_val;
            }
        }
    } else {
        dst_entry = (feature_counts*) allocate_memory_from_pool(ctx->dst_pool->feature_counts_pool);
        memcpy(dst_entry->sequence_code, src_entry->sequence_code, barcode_code_length);
        dst_entry->counts = kh_init(u32u32);
        khint_t ksrc;
        for (ksrc = kh_begin(src_entry->counts); ksrc != kh_end(src_entry->counts); ++ksrc) {
            if (!kh_exist(src_entry->counts, ksrc)) continue;
            uint32_t feat_key = kh_key(src_entry->counts, ksrc);
            uint32_t feat_val = kh_val(src_entry->counts, ksrc);
            int ret;
            khint_t kh = kh_put(u32u32, dst_entry->counts, feat_key, &ret);
            kh_val(dst_entry->counts, kh) = feat_val;
        }
        int ret;
        khint_t kh = kh_put(u32ptr, dst, key, &ret);
        kh_val(dst, kh) = dst_entry;
    }
}

void merge_feature_umi_counts(uint64_t key, void *value, void *user_data) {
    merge_context *ctx = user_data;
    khash_t(u64ptr) *dst = ctx->dst_hash;
    const feature_umi_counts *source = value;
    khint_t k = kh_get(u64ptr, dst, key);
    feature_umi_counts *entry;
    if (k == kh_end(dst)) {
        entry = allocate_memory_from_pool(ctx->dst_pool->feature_umi_counts_pool);
        memset(entry, 0, sizeof(*entry));
        memcpy(entry->sequence_umi_code, source->sequence_umi_code, 8);
        int absent;
        k = kh_put(u64ptr, dst, key, &absent);
        kh_val(dst, k) = entry;
    } else entry = kh_val(dst, k);
    // Keep source ownership intact: callers can free or reuse its pool after merging.
    if (source->counts) {
        for (khint_t j = kh_begin(source->counts); j != kh_end(source->counts); ++j)
            if (kh_exist(source->counts, j))
                pf_umi_add_count(entry, kh_key(source->counts, j), kh_val(source->counts, j));
    } else {
        pf_umi_add_count(entry, source->inline_feature, source->inline_count);
    }
    entry->visited += source->visited;
}

void merge_feature_sequences(const char *key, void *value, void *user_data) {
    merge_context *ctx = (merge_context *)user_data;
    khash_t(strptr) *merged_hash = (khash_t(strptr)*)ctx->dst_hash;
    feature_sequences *thread_entry = (feature_sequences *)value;
    khint_t k = kh_get(strptr, merged_hash, key);
    feature_sequences *merged_entry = (k != kh_end(merged_hash)) ? (feature_sequences*)kh_val(merged_hash, k) : NULL;
    if (merged_entry) {
        merged_entry->counts += thread_entry->counts;
    } else {
        merged_entry = (feature_sequences*) allocate_memory_from_pool(ctx->dst_pool->feature_sequences_pool);
        memcpy(merged_entry, thread_entry, dynamic_struct_sizes.feature_sequences);
        int ret;
        khint_t kh = kh_put(strptr, merged_hash, merged_entry->sequence, &ret);
        kh_val(merged_hash, kh) = merged_entry;
    }
}

void merge_queues(Queue *dest_q, Queue *src_q) {
    if (!src_q || !src_q->data) return;
    
    while(!is_empty(src_q)){
        enqueue(dest_q, dequeue(src_q));
    }
}

void merge_unmatched_barcodes(unmatched_barcodes_features_block_list *merged_list, unmatched_barcodes_features_block_list *thread_list, memory_pool_collection *merged_pool) {
    unmatched_barcodes_features_block *current_block = thread_list->first_entry;
    while (current_block) {
        unmatched_barcodes_features_block *new_block = (unmatched_barcodes_features_block*)allocate_memory_from_pool(merged_pool->unmatched_barcodes_features_block_pool);
        
        // Copy the data, excluding the 'next' pointer which will be set manually.
        memcpy(new_block, current_block, dynamic_struct_sizes.unmatched_barcodes_features_block);
        new_block->next = NULL;

        // Append to merged list
        if (merged_list->last_entry) {
            merged_list->last_entry->next = new_block;
            merged_list->last_entry = new_block;
        } else {
            merged_list->first_entry = new_block;
            merged_list->last_entry = new_block;
        }
        current_block = current_block->next;
    }

    // Detach the thread list
    thread_list->first_entry = NULL;
    thread_list->last_entry = NULL;
}

void merge_process_feature_thread_data(data_structures *dst_hashes,
                                       memory_pool_collection *dst_pool,
                                       statistics *dst_stats,
                                       data_structures *src_hashes,
                                       memory_pool_collection *src_pool,
                                       statistics *src_stats) {
    (void)src_pool;
    merge_stats(dst_stats, src_stats);
    pf_quality_merge(dst_hashes, src_hashes);
    dst_hashes->prior_failed |= src_hashes->prior_failed;
    if (src_hashes->exact_barcodes) {
        khash_t(u64u64) *table = src_hashes->exact_barcodes;
        for (khint_t i = kh_begin(table); i != kh_end(table); ++i) {
            if (kh_exist(table, i)) add_exact_support(dst_hashes, kh_key(table, i), kh_val(table, i));
        }
    }

    merge_context ctx;
    ctx.dst_pool = dst_pool;

    ctx.dst_hash = dst_hashes->filtered_hash;
    khint_t k;
    for (k = kh_begin(src_hashes->filtered_hash); k != kh_end(src_hashes->filtered_hash); ++k) {
        if (!kh_exist(src_hashes->filtered_hash, k)) continue;
        merge_feature_counts(kh_key(src_hashes->filtered_hash, k),
                             kh_val(src_hashes->filtered_hash, k),
                             &ctx);
    }

    ctx.dst_hash = dst_hashes->sequence_umi_hash;
    for (k = kh_begin(src_hashes->sequence_umi_hash); k != kh_end(src_hashes->sequence_umi_hash); ++k) {
        if (!kh_exist(src_hashes->sequence_umi_hash, k)) continue;
        merge_feature_umi_counts(kh_key(src_hashes->sequence_umi_hash, k),
                                 kh_val(src_hashes->sequence_umi_hash, k),
                                 &ctx);
    }

    ctx.dst_hash = dst_hashes->unique_features_match;
    for (k = kh_begin(src_hashes->unique_features_match); k != kh_end(src_hashes->unique_features_match); ++k) {
        if (!kh_exist(src_hashes->unique_features_match, k)) continue;
        merge_feature_sequences(kh_key(src_hashes->unique_features_match, k),
                                kh_val(src_hashes->unique_features_match, k),
                                &ctx);
    }

    merge_unmatched_barcodes(&dst_stats->unmatched_list,
                             &src_stats->unmatched_list,
                             dst_pool);
    merge_queues(dst_hashes->neighbors_queue, src_hashes->neighbors_queue);
}

static int pf_bgzf_assign_batch(void *opaque, unsigned worker,
                                const pf_bgzf_record *records, size_t count, int streams) {
    pf_direct_consumer_state *state = ((pf_direct_consumer_state **)opaque)[worker];
    int ok = 1;
    for (size_t n = 0; n < count && ok; ++n) {
        const char *fields[6] = {0};
        size_t lengths[6] = {0};
        for (int i = 0; i < streams; ++i) {
            const pf_bgzf_record *record = &records[n * streams + i];
            fields[2*i] = record->sequence; fields[2*i+1] = record->quality;
            lengths[2*i] = record->sequence_length; lengths[2*i+1] = record->quality_length;
        }
        ok = pf_direct_consumer_process_views(state, fields, lengths);
    }
    pf_direct_consumer_flush_permit(state);
    return ok;
}

void process_files_in_sample(sample_args *args) {
    pf_phase_clock phase_clock = pf_phase_now();
    //allocate buffers here
    //number of lines to read into the buffer
    double  min_posterior=args->min_posterior;
    // gposterior removed - EM functionality no longer needed
    const int sample_index = args->sample_index;
    const int nconsumers = args->consumer_threads_per_set;
    fastq_processor processor_args[nconsumers]; // Array of processor args

    fastq_files_collection *fastq_files=args->fastq_files;
    const int sample_offset=fastq_files->sample_offsets[sample_index];
    const int sample_size=fastq_files->sample_sizes[sample_index];
    int native_lanes[sample_size];
    int native_count = 0;
    /* Preflight every lane before launching producers or counting reads. */
    for (int i = 0; i < sample_size; ++i) {
        const char *paths[3] = {fastq_files->barcode_fastq[sample_offset+i],
            fastq_files->forward_fastq ? fastq_files->forward_fastq[sample_offset+i] : NULL,
            fastq_files->reverse_fastq ? fastq_files->reverse_fastq[sample_offset+i] : NULL};
        int native = args->bgzf_mode != PF_BGZF_OFF;
        char message[1024] = "";
        for (int j = 0; j < 3 && native; ++j) {
            if (!paths[j]) continue;
            int detected = pf_bgzf_detect(paths[j], message, sizeof(message));
            if (detected < 0) {
                fprintf(stderr, "[pf-bgzf] %s\n", message);
                if (args->error_out) *args->error_out = 1;
                return;
            }
            if (!detected) native = 0;
        }
        if (!native && args->bgzf_mode == PF_BGZF_RANGE) {
            fprintf(stderr, "[pf-bgzf] forced range requires regular BGZF files for every stream (lane %d)\n", i);
            if (args->error_out) *args->error_out = 1;
            return;
        }
        int streams = 1 + (paths[1] != NULL) + (paths[2] != NULL);
        if (native && (streams < 2 || args->read_buffer_lines <= 2*streams)) {
            fprintf(stderr, "[pf-bgzf] invalid stream count or insufficient reader queue capacity\n");
            if (args->error_out) *args->error_out = 1;
            return;
        }
        native_lanes[i] = native;
        native_count += native;
        fprintf(stderr, "[pf-bgzf] lane=%d effective=%s reason=%s\n", i,
                native ? "range" : "gzip", native ? "BGZF headers" :
                args->bgzf_mode == PF_BGZF_OFF ? "disabled" : "non-BGZF stream in lane");
    }
    fprintf(stderr, "[pf-bgzf] inflater_workers=%u producer_threads=%d consumer_threads=%d search_threads=%d permits=%s\n",
            native_count ? args->bgzf_threads : 0, sample_size, nconsumers, args->nThreads,
            args->permit_hooks_enabled ? "shared" : "none; inflater workers are additional to producers/consumers");

    

    if (args->filtered_barcodes_name && !args->filtered_barcodes_hash) {
        fprintf(stderr, "Looking for filtered barcodes file at %s\n", args->filtered_barcodes_name);
        char filtered_path[FILENAME_LENGTH];
        snprintf(filtered_path, FILENAME_LENGTH, "%s/%s", args->directory, args->filtered_barcodes_name);
        if (pf_file_exists(filtered_path)) {
            args->filtered_barcodes_hash = kh_init(strptr);
            read_barcodes_into_hash(filtered_path, args->filtered_barcodes_hash);
        }
        else {
            fprintf(stderr, "Error: Filtered barcodes file not found at %s\n", filtered_path);
        }
    }


    // Allocate and initialize arrays of statistics and data_structures
    args->stats = malloc(nconsumers * sizeof(statistics));
    args->hashes = malloc(nconsumers * sizeof(data_structures));
    args->pools = malloc(nconsumers * sizeof(memory_pool_collection*));
    if (!args->stats || !args->hashes || !args->pools) {
        perror("Failed to allocate memory for thread-local data");
        exit(EXIT_FAILURE);
    }
    for (int i = 0; i < nconsumers; i++) {
        initialize_statistics(&args->stats[i]);
        initialize_data_structures(&args->hashes[i]);
        // NEW: Initialize a memory pool for each consumer thread
        args->pools[i] = initialize_memory_pool_collection();
    }

    // Initialize the data structures
    fastq_reader_set *reader_sets[sample_size];
    unsigned native_index = 0;
    for (int i = 0; i < sample_size; ++i) {
        char **barcode_files = fastq_files->barcode_fastq + sample_offset + i;
        char **forward_files = (fastq_files->forward_fastq)
                               ? fastq_files->forward_fastq + sample_offset + i
                               : NULL;
        char **reverse_files = (fastq_files->reverse_fastq)
                               ? fastq_files->reverse_fastq + sample_offset + i
                               : NULL;

        reader_sets[i] = allocate_fastq_reader_set(barcode_files ,
                                                   forward_files ,
                                                   reverse_files ,
                                                   /* nfiles = */ 1,
                                                   args->average_read_length,
                                                   args->read_buffer_lines);
        reader_sets[i]->thread_id = i;
        reader_sets[i]->input_args = args;
        reader_sets[i]->use_bgzf = native_lanes[i];
        if (native_lanes[i]) {
            reader_sets[i]->bgzf_threads = args->bgzf_threads / native_count +
                (native_index++ < args->bgzf_threads % native_count);
        }
        reader_sets[i]->chem_detect = args->chem_detect;
        reader_sets[i]->probe_only = args->probe_only;
    }

    for (int i = 0; i < nconsumers; ++i) {
        processor_args[i].sample_args  = args;
        processor_args[i].reader_sets  = reader_sets;   /* array you built */
        processor_args[i].nsets        = sample_size;   /* one entry per lane */
        processor_args[i].thread_id    = i;
        processor_args[i].nreaders     = (fastq_files->forward_fastq &&
                                           fastq_files->reverse_fastq) ? 3 : 2;

        pthread_mutex_init(&processor_args[i].process_mutex, NULL);
    }

    int input_error = 0;
    phase_clock = pf_phase_report("reader_setup", args->directory, phase_clock);
    const int direct = native_count == sample_size && fastq_files->forward_fastq &&
        !fastq_files->reverse_fastq && !args->legacy_cb_rescue &&
        feature_mode_bootstrap_reads == 0 && !args->chem_detect && !args->probe_only;
    if (direct) {
        pf_direct_consumer_state *states[nconsumers];
        memset(states, 0, sizeof(states));
        for (int i = 0; i < nconsumers; ++i) {
            states[i] = pf_direct_consumer_state_create(&processor_args[i], 2);
            if (!states[i]) input_error = 1;
        }
        if (!input_error) {
            const char *paths[2*sample_size];
            for (int i = 0; i < sample_size; ++i) {
                paths[2*i] = fastq_files->barcode_fastq[sample_offset+i];
                paths[2*i+1] = fastq_files->forward_fastq[sample_offset+i];
            }
            pf_bgzf_permits permits = {args->permit_hook_ctx, args->permit_acquire_hook, args->permit_release_hook, NULL};
            if (args->bgzf_permit_acquire_hook && args->bgzf_permit_release_hook) {
                permits.context = args->bgzf_permit_hook_ctx;
                permits.acquire = args->bgzf_permit_acquire_hook;
                permits.release = args->bgzf_permit_release_hook;
                permits.observe = args->bgzf_observe_hook;
            }
            char error[1024] = "";
            input_error = !pf_bgzf_process_batches(paths, sample_size, 2, nconsumers,
                args->bgzf_threads, args->bgzf_crc_check, max_reads > 0 ? max_reads : 0,
                args->permit_hooks_enabled ? &permits : NULL, pf_bgzf_assign_batch,
                states, error, sizeof(error));
            if (input_error) fprintf(stderr, "[pf-bgzf] direct input error: %s\n", error);
        }
        for (int i = 0; i < nconsumers; ++i) pf_direct_consumer_state_destroy(states[i]);
    } else {
        fprintf(stderr, "[pf-bgzf] handoff=ring reason=mixed input, read layout or order-sensitive mode\n");
    pthread_t *producer_threads = malloc(sample_size * sizeof(pthread_t));
    for (int i = 0; i < sample_size; ++i) {
        if (pthread_create(&producer_threads[i],
                           NULL,
                           read_fastqs_by_set,
                           reader_sets[i]) != 0)
        {
            perror("Failed to create producer thread");
            exit(EXIT_FAILURE);
        }
    }
    pthread_t consumer_threads[nconsumers];
    fprintf(stderr, "Will use %d threads to process the reads\n", nconsumers);
    for (int j=0; j<nconsumers; j++){
        if (pthread_create(&consumer_threads[j], NULL, consume_reads, (void *)&processor_args[j]) != 0) {
            perror("Failed to create consumer thread");
            exit(EXIT_FAILURE);
        }
    }
    //join the threads
    for (int i = 0; i < sample_size; ++i)
        pthread_join(producer_threads[i], NULL);
    free(producer_threads);
    for (int j=0; j<nconsumers; j++){
        pthread_join(consumer_threads[j], NULL);
    }
    for (int i = 0; i < sample_size; ++i) input_error |= reader_sets[i]->input_error;
    }
    if (input_error && args->error_out) *args->error_out = 1;
    phase_clock = pf_phase_report("read_assign_and_join", args->directory, phase_clock);
    // Merge data from all threads into the first thread's data structures
    for (int i = 1; i < nconsumers; i++) {
        merge_process_feature_thread_data(&args->hashes[0], args->pools[0], &args->stats[0],
                                          &args->hashes[i], args->pools[i], &args->stats[i]);

        // After deep copying all data from thread i, we can free its data structures
        // and its memory pool, as they are no longer needed.
        destroy_data_structures(&args->hashes[i]);
        free_memory_pool_collection(args->pools[i]);
        //[i] = NULL; // Avoid double-free in later cleanup
    }
    phase_clock = pf_phase_report("thread_hash_merge_and_cleanup", args->directory, phase_clock);
    args->total_reads = args->stats[0].number_of_reads;
    args->unmatched_reads = args->stats[0].total_unmatched_features;
    if (!args->probe_only && !input_error) {
        // Since merging is not required, finalize using the first thread's data.
        finalize_processing(args->features, &args->hashes[0], args->directory, args->pools[0], &args->stats[0], args->stringency, args->min_counts, min_posterior, args->legacy_cb_rescue, args->filtered_barcodes_hash, args->skip_emptydrops, args->emptydrops_failure_fatal, args->expected_cells, args->emptydrops_use_fdr, args->skip_qc_outputs, args->error_out, args);
    }
    /* First-pass matches plus the barcode rescues counted in finalize_processing(). */
    args->matched_reads = args->stats[0].valid + args->stats[0].pending_recovered;
   
    phase_clock = pf_phase_now();
    // Free the reader sets
    for (int i = 0; i < sample_size; ++i)
        free_fastq_reader_set(reader_sets[i]);
    // need to write a free function for reader_sets
    for (int i = 0; i < nconsumers; i++) {
        pthread_mutex_destroy(&processor_args[i].process_mutex);
    }
    
    // Now that all processing is complete, clean up the resources from thread 0.
    destroy_data_structures(&args->hashes[0]);
    free_memory_pool_collection(args->pools[0]);
    
    // Now free the arrays themselves
    free(args->stats);
    free(args->hashes);
    free(args->pools);
    args->stats = NULL;
    args->hashes = NULL;
    args->pools = NULL;
    pf_phase_report("sample_cleanup", args->directory, phase_clock);
}

void initialize_data_structures(data_structures *hashes){
    hashes->touched = NULL;
    hashes->quality = NULL;
    hashes->quality_failed = 0;
    hashes->exact_barcodes = NULL;
    hashes->prior_failed = 0;
    hashes->filtered_hash = kh_init(u32ptr);
    hashes->unique_features_match = kh_init(strptr); // Keys/Values are memory-pooled
    hashes->sequence_umi_hash = kh_init(u64ptr);
    
    hashes->neighbors_queue=malloc(sizeof(Queue));
    //check if the memory allocation was successful
    if (hashes->neighbors_queue == NULL) {
        perror("Failed to allocate memory for neighbors queue");
        exit(EXIT_FAILURE);
    }
    init_queue(hashes->neighbors_queue);
}
void destroy_data_structures(data_structures *hashes){
    pf_quality_destroy(hashes->quality);
    if (hashes->exact_barcodes) kh_destroy(u64u64, hashes->exact_barcodes);
    if (hashes->neighbors_queue){
        if (hashes->neighbors_queue->data)free_queue(hashes->neighbors_queue);
        free(hashes->neighbors_queue);
    }
    if (hashes->filtered_hash) {
        // Destroy all feature_counts values
        khint_t k;
        for (k = kh_begin(hashes->filtered_hash); k != kh_end(hashes->filtered_hash); ++k) {
            if (kh_exist(hashes->filtered_hash, k)) {
                destroy_feature_counts(kh_val(hashes->filtered_hash, k));
            }
        }
        kh_destroy(u32ptr, hashes->filtered_hash);
    }
    if (hashes->unique_features_match) kh_destroy(strptr, hashes->unique_features_match);
    if (hashes->sequence_umi_hash) {
        // Destroy all feature_umi_counts values
        khint_t k;
        for (k = kh_begin(hashes->sequence_umi_hash); k != kh_end(hashes->sequence_umi_hash); ++k) {
            if (kh_exist(hashes->sequence_umi_hash, k)) {
                destroy_feature_umi_counts(kh_val(hashes->sequence_umi_hash, k));
            }
        }
        kh_destroy(u64ptr, hashes->sequence_umi_hash);
    }
}


int existing_output_skip(char keep_existing, char *directory){
    if (keep_existing && pf_file_exists(directory)){
        char matrix_filename[4096];
        strcpy(matrix_filename, directory);
        strcat(matrix_filename, "matrix.mtx");
        if (pf_file_exists(matrix_filename)){
            fprintf(stderr, "Matrix file %s found and skipping %s\n", matrix_filename, get_basename(directory));
            return 1;
        }
    }
    return 0;
}

int compare_file_sizes(const void *a, const void *b, void *context) {
    size_t *sizes = (size_t *)context;
    int index_a = *(int *)a;
    int index_b = *(int *)b;

    // Compare sizes in descending order (so larger sizes come first)
    if (sizes[index_a] < sizes[index_b]) {
        return 1;
    } else if (sizes[index_a] > sizes[index_b]) {
        return -1;
    } else {
        return 0;
    }
}

// Custom qsort that allows passing a context (like the sizes array)
void qsort_with_context(void *base, size_t num, size_t size, 
                        int (*compar)(const void *, const void *, void *), 
                        void *context) {
    char *ptr = (char *)base;
    for (size_t i = 0; i < num - 1; i++) {
        for (size_t j = i + 1; j < num; j++) {
            if (compar(ptr + i * size, ptr + j * size, context) > 0) {
                // Swap the elements
                char temp[size];
                memcpy(temp, ptr + i * size, size);
                memcpy(ptr + i * size, ptr + j * size, size);
                memcpy(ptr + j * size, temp, size);
            }
        }
    }
}

// Main function to sort the indices of samples by their size and store the order in sample_order
void cleanup_sample(memory_pool_collection *pools, data_structures *hashes){
    destroy_data_structures(hashes);
    free_memory_pool_collection(pools);
}

void reverse_in_place(char *str) {
    if (str) {
        char *end = str + strlen(str) - 1;
        while (str < end) {
            char temp = *str;
            *str = *end;
            *end = temp;
            str++;
            end--;
        }
    }
}
char complement(char base) {
    switch (base) {
        case 'A': return 'T';
        case 'T': return 'A';
        case 'C': return 'G';
        case 'G': return 'C';
        default: return base;  // For unexpected characters, return the base itself
    }
}

// Function to calculate the reverse complement of a sequence in place
void reverse_complement_in_place(char *seq) {
    int left = 0;
    int right = strlen(seq) - 1;

    // Loop through the sequence from both ends, swapping and complementing
    while (left <= right) {
        // Get the complement of both ends
        char left_complement = complement(seq[left]);
        char right_complement = complement(seq[right]);

        // Swap the left and right complements
        seq[left] = right_complement;
        seq[right] = left_complement;

        left++;
        right--;
    }
}

void reverse_complement_sequence(char *sequence,  char *reverse, int length){
    for (int i = 0; i < length; i++) {
        const char comp_base =match[(unsigned char)sequence[length - i - 1]];
        if (comp_base == 0){
            fprintf(stderr, "Error: Invalid base %c in sequence %s\n", sequence[length - i - 1], sequence);
            exit(EXIT_FAILURE);
        }
        reverse[i] = comp_base;
    }
    reverse[length] = '\0';
}

static char sample_barcode_buffer[LINE_LENGTH];

char* grab_sample_barcode(char *read, uint16_t feature_end, const sample_args *args){
    if (!args->sample_barcodes) return NULL;
    int offset;
    if (args->sample_constant_offset >= 0) offset = args->sample_constant_offset;
    else if (args->sample_offset_relative != 0) offset = (int)feature_end + args->sample_offset_relative;
    else return NULL;
    const int len = args->sample_barcodes->common_length;
    if (offset < 0) return NULL;
    int read_len = strlen(read);
    if (offset + len > read_len) return NULL;
    memcpy(sample_barcode_buffer, read + offset, len);
    sample_barcode_buffer[len] = '\0';
    return sample_barcode_buffer;
}

int find_sample_index(char *seq, const sample_args *args, int *hamming){
    if (!args->sample_barcodes) return 0;
    if (!seq) return 0;
    int hd=0;
    char dummy_match[LINE_LENGTH];
    uint16_t dummy_pos=0;
    int idx = checkAndCorrectFeature(seq, args->sample_barcodes, args->sample_max_hamming, /*threads*/1, &hd, dummy_match, args->sample_max_N, NULL, &dummy_pos, NULL);
    if (hamming) *hamming = hd;
    if (idx==0) return 0; // undetermined
    return idx; // 1-based index into sample_barcodes
}





void translate_nxt_inplace(char *barcode, int len) {
    if (!barcode) return;
    if (len >= 9) {
        barcode[7] = complement(barcode[7]);
        barcode[8] = complement(barcode[8]);
    }
}
