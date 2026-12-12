/*
 * remove_y_reads - Split FASTQ files based on Y-only BAM
 *
 * Reads a Y-only BAM file, builds a hash set of read names, and splits
 * FASTQ files into Y/noY partitions while preserving read order.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <getopt.h>
#include <pthread.h>
#include <errno.h>
#include <limits.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>
#include <stdint.h>
#include <stdbool.h>

#include "htslib/sam.h"
#include "htslib/kseq.h"
#include "htslib/khash.h"

// Older kseq readers expect zero, never a negative byte count. Inspect
// gzerror separately after the last record to distinguish errors from EOF.
static int read_chunk(gzFile file, void *buffer, unsigned len) {
    int n = gzread(file, buffer, len);
    return n > 0 ? n : 0;
}
KSEQ_INIT(gzFile, read_chunk)

// Hash map: key=64-bit hash, value=struct with length + second hash (for collision detection)
typedef struct {
    uint32_t len;
    uint64_t hash2;  // Second hash for collision detection
} qname_info_t;

KHASH_MAP_INIT_INT64(qname_set, qname_info_t)

// FNV-1a 64-bit hash (primary)
static inline uint64_t hash_qname(const char *s, int len) {
    uint64_t h = 14695981039346656037ULL;
    for (int i = 0; i < len; i++) {
        h ^= (uint64_t)(unsigned char)s[i];
        h *= 1099511628211ULL;
    }
    return h;
}

// djb2 64-bit hash (secondary, different algorithm for collision detection)
static inline uint64_t hash_qname2(const char *s, int len) {
    uint64_t h = 5381ULL;
    for (int i = 0; i < len; i++) {
        h = ((h << 5) + h) + (uint64_t)(unsigned char)s[i];
    }
    return h;
}

// Normalize qname:
// 1. Strip leading '@' (FASTQ format)
// 2. Strip trailing '/1' or '/2' (mate suffix)
// 3. Truncate at first whitespace or comment
// Returns normalized length
static int normalize_qname(const char *raw, int raw_len, char *out, int max_len) {
    const char *start = raw;
    int len = raw_len;
    
    // Skip leading '@' if present (FASTQ name lines)
    if (len > 0 && start[0] == '@') {
        start++;
        len--;
    }
    
    // Find end: stop at whitespace, tab, or comment
    int end = 0;
    while (end < len && start[end] != ' ' && start[end] != '\t' && 
           start[end] != '\n' && start[end] != '\r') {
        end++;
    }
    len = end;
    
    // Strip trailing /1 or /2 (mate suffix)
    if (len >= 2 && start[len-2] == '/' && 
        (start[len-1] == '1' || start[len-1] == '2')) {
        len -= 2;
    }
    
    // Copy to output
    if (len > max_len - 1) len = max_len - 1;
    memcpy(out, start, len);
    out[len] = '\0';
    return len;
}

// Load Y BAM into hash set
khash_t(qname_set) *load_y_bam(const char *bam_path, long *count) {
    khash_t(qname_set) *h = kh_init(qname_set);
    
    samFile *fp = sam_open(bam_path, "r");
    if (!fp) {
        fprintf(stderr, "Error: Cannot open %s\n", bam_path);
        exit(1);
    }
    
    bam_hdr_t *hdr = sam_hdr_read(fp);
    if (!hdr) {
        fprintf(stderr, "Error: Cannot read header from %s\n", bam_path);
        sam_close(fp);
        exit(1);
    }
    
    bam1_t *b = bam_init1();
    char norm[512];
    *count = 0;
    
    int status;
    while ((status = sam_read1(fp, hdr, b)) >= 0) {
        const char *qname = bam_get_qname(b);
        int qlen = strlen(qname);
        int norm_len = normalize_qname(qname, qlen, norm, sizeof(norm));
        
        uint64_t hash = hash_qname(norm, norm_len);
        uint64_t hash2 = hash_qname2(norm, norm_len);
        
        int absent;
        khint_t k = kh_put(qname_set, h, hash, &absent);
        if (absent) {
            qname_info_t info;
            info.len = (uint32_t)norm_len;
            info.hash2 = hash2;
            kh_val(h, k) = info;  // Store length + second hash for collision check
            (*count)++;
        }
    }
    
    bam_destroy1(b);
    bam_hdr_destroy(hdr);
    if (sam_close(fp) != 0 || status < -1) {
        fprintf(stderr, "Error reading Y alignments from %s\n", bam_path);
        exit(1);
    }

    fprintf(stderr, "Loaded %ld unique Y read names\n", *count);
    return h;
}

// Parse FASTQ filename into stem and extension
// Input: "sample_R1.fastq.gz" -> stem="sample_R1", ext=".fastq.gz"
// Input: "sample_R1.fq" -> stem="sample_R1", ext=".fq"
static void parse_fastq_name(const char *filename, char *stem, char *ext) {
    const char *base = strrchr(filename, '/');
    base = base ? base + 1 : filename;
    
    // Check for compound extensions first
    const char *gz = strstr(base, ".fastq.gz");
    if (gz) {
        int stem_len = gz - base;
        strncpy(stem, base, stem_len);
        stem[stem_len] = '\0';
        strcpy(ext, ".fastq.gz");
        return;
    }
    
    gz = strstr(base, ".fq.gz");
    if (gz) {
        int stem_len = gz - base;
        strncpy(stem, base, stem_len);
        stem[stem_len] = '\0';
        strcpy(ext, ".fq.gz");
        return;
    }
    
    // Single extensions
    const char *dot = strrchr(base, '.');
    if (dot && (strcmp(dot, ".fastq") == 0 || strcmp(dot, ".fq") == 0 ||
                strcmp(dot, ".gz") == 0)) {
        int stem_len = dot - base;
        strncpy(stem, base, stem_len);
        stem[stem_len] = '\0';
        strcpy(ext, dot);
    } else {
        strcpy(stem, base);
        strcpy(ext, "");
    }
}

// Resolve the directory before comparing names, even for nonexistent outputs.
typedef struct {
    char path[PATH_MAX], stage[PATH_MAX], backup[PATH_MAX];
    bool existing, published;
} output_t;

typedef struct {
    const char *input;
    output_t *outputs;
    khash_t(qname_set) *y_set;
    int level;
    long total, y_count, noy_count;
    bool ok;
} fastq_worker_t;

static bool plan_outputs(const char *input, const char *outdir, output_t *pair) {
    const char *slash = strrchr(input, '/');
    const char *base = slash ? slash + 1 : input;
    char stem[256], ext[32], parent[PATH_MAX], dir[PATH_MAX];
    if (strlen(base) >= sizeof(stem) || strlen(input) >= sizeof(parent)) return false;
    parse_fastq_name(input, stem, ext);
    if (!outdir && slash) {
        size_t n = slash - input + 1;
        memcpy(parent, input, n);
        parent[n] = 0;
        outdir = parent;
    }
    if (!realpath(outdir ? outdir : ".", dir)) return false;
    for (int i = 0; i < 2; ++i) {
        int n = snprintf(pair[i].path, PATH_MAX, "%s/%s_%s%s", dir, stem, i ? "noY" : "Y", ext);
        if (n < 0 || n >= PATH_MAX) return false;
    }
    return true;
}

static bool process_fastq(fastq_worker_t *worker, gzFile out_y, gzFile out_noy) {
    gzFile fp = gzopen(worker->input, "rb");
    if (!fp) return false;
    gzbuffer(fp, 128 * 1024);
    kseq_t *seq = kseq_init(fp);
    char norm[512];
    bool ok = true;
    khash_t(qname_set) *y_set = worker->y_set;
    int c;
    // kseq also accepts FASTA and skips arbitrary text before a header.
    // Require a complete FASTQ record at every boundary.
    while ((c = ks_getc(seq->f)) != -1) {
        if (c == '\n' || c == '\r') continue;
        seq->last_char = c;
        if (c != '@' || kseq_read(seq) < 0 || !seq->name.l ||
            !seq->seq.l || seq->qual.l != seq->seq.l) {
            ok = false;
            break;
        }
        int norm_len = normalize_qname(seq->name.s, seq->name.l, norm, sizeof(norm));
        
        uint64_t h = hash_qname(norm, norm_len);
        uint64_t h2 = hash_qname2(norm, norm_len);
        khint_t k = kh_get(qname_set, y_set, h);
        
        // Collision check: verify length AND second hash match if found
        bool is_y = false;
        if (k != kh_end(y_set)) {
            qname_info_t *info = &kh_val(y_set, k);
            if (info->len == (uint32_t)norm_len && info->hash2 == h2) {
                is_y = true;
            }
        }
        
        gzFile out = is_y ? out_y : out_noy;
        
        if (gzputs(out, "@") < 0 || gzputs(out, seq->name.s) < 0 ||
            (seq->comment.l && (gzputs(out, " ") < 0 || gzputs(out, seq->comment.s) < 0)) ||
            gzputs(out, "\n") < 0 || gzputs(out, seq->seq.s) < 0 ||
            gzputs(out, "\n+\n") < 0 || gzputs(out, seq->qual.s) < 0 ||
            gzputs(out, "\n") < 0) {
            ok = false;
            break;
        }
        ++worker->total;
        if (is_y) ++worker->y_count;
        else ++worker->noy_count;
    }
    kseq_destroy(seq);
    int status;
    gzerror(fp, &status);
    if (status != Z_OK && status != Z_STREAM_END) ok = false;
    if (gzclose(fp) != Z_OK) ok = false;
    return ok;
}

static gzFile open_stage(output_t *dest, int level) {
    char mode[] = "wb0";
    mode[2] += level;
    const char *base = strrchr(dest->path, '/') + 1;
    const int prefix = base - dest->path;
    if (prefix + 20 >= PATH_MAX) return NULL;
    memcpy(dest->stage, dest->path, prefix);
    strcpy(dest->stage + prefix, ".ysplit-XXXXXX");
    int fd = mkstemp(dest->stage);
    if (fd < 0) {
        dest->stage[0] = 0;
        return NULL;
    }
    gzFile out = gzdopen(fd, mode);
    if (!out) close(fd);
    else gzbuffer(out, 128 * 1024);
    return out;
}

static void *worker_thread(void *arg) {
    fastq_worker_t *w = arg;
    gzFile y = open_stage(&w->outputs[0], w->level);
    gzFile noy = open_stage(&w->outputs[1], w->level);
    w->ok = y && noy && process_fastq(w, y, noy);
    if (y && gzclose(y) != Z_OK) w->ok = false;
    if (noy && gzclose(noy) != Z_OK) w->ok = false;
    if (!w->ok) fprintf(stderr, "Error splitting FASTQ %s after %ld records\n", w->input, w->total);
    return NULL;
}

static bool same_file(const struct stat *a, const char *path) {
    struct stat b;
    return stat(path, &b) == 0 && a->st_dev == b.st_dev && a->st_ino == b.st_ino;
}

static bool validate_output(output_t *outputs, int index, const char *bam, char **paths, int n) {
    output_t *out = &outputs[index];
    for (int j = 0; j < index; ++j)
        if (!strcmp(out->path, outputs[j].path)) return false;
    struct stat st;
    if (lstat(out->path, &st) != 0) return errno == ENOENT;
    if (!S_ISREG(st.st_mode) || same_file(&st, bam)) return false;
    for (int j = 0; j < n; ++j)
        if (same_file(&st, paths[j])) return false;
    for (int j = 0; j < index; ++j)
        if (same_file(&st, outputs[j].path)) return false;
    out->existing = true;
    return true;
}

static bool publish_outputs(output_t *outputs, int n) {
    for (int i = 0; i < n; ++i) {
        output_t *out = &outputs[i];
        if (out->existing) {
            strcpy(out->backup, out->stage);
            strcat(out->backup, ".old");
            if (link(out->path, out->backup) != 0) {
                out->backup[0] = 0;
                return false;
            }
        }
        if (rename(out->stage, out->path) != 0) return false;
        out->published = true;
    }
    return true;
}

static bool split_all_fastqs(int n, char **paths, const char *outdir, const char *bam,
                             khash_t(qname_set) *y_set, int limit, int level) {
    if (limit > n) limit = n;
    pthread_t *threads = calloc(limit, sizeof(*threads));
    fastq_worker_t *workers = calloc(n, sizeof(*workers));
    output_t *outputs = calloc(2 * n, sizeof(*outputs));
    bool ok = threads && workers && outputs;
    for (int i = 0; ok && i < n; ++i) {
        workers[i] = (fastq_worker_t){.input=paths[i], .outputs=&outputs[2*i], .y_set=y_set, .level=level};
        ok = plan_outputs(paths[i], outdir, workers[i].outputs);
        if (!ok) fprintf(stderr, "Error deriving outputs for %s\n", paths[i]);
    }
    for (int i = 0; ok && i < 2*n; ++i) {
        ok = validate_output(outputs, i, bam, paths, n);
        if (!ok) fprintf(stderr, "Invalid or duplicate output: %s\n", outputs[i].path);
    }
    // Bound live workers and join every started thread, including on error.
    int started = 0, joined = 0;
    while ((ok && started < n) || joined < started) {
        if (ok && started < n && started - joined < limit) {
            if (pthread_create(&threads[started % limit], NULL, worker_thread, &workers[started])) {
                fprintf(stderr, "Failed to create worker for %s\n", paths[started]);
                ok = false;
            } else ++started;
        } else {
            pthread_join(threads[joined % limit], NULL);
            fastq_worker_t *w = &workers[joined++];
            if (!w->ok) ok = false;
            else fprintf(stderr, "%s: total=%ld Y=%ld noY=%ld\n", w->input, w->total, w->y_count, w->noy_count);
        }
    }
    if (ok && !publish_outputs(outputs, 2*n)) {
        perror("Failed to install split FASTQs");
        ok = false;
    }
    for (int i = 0; outputs && i < 2*n; ++i) {
        output_t *out = &outputs[i];
        if (!ok && out->published) {
            if (out->existing) {
                if (rename(out->backup, out->path))
                    fprintf(stderr, "Could not restore %s from %s\n", out->path, out->backup);
            } else unlink(out->path);
        } else if (*out->backup) unlink(out->backup);
        if (!out->published && *out->stage) unlink(out->stage);
    }
    free(outputs);
    free(workers);
    free(threads);
    return ok;
}

static void print_usage(const char *prog) {
    fprintf(stderr, "Usage: %s -y <Y.bam> [-o <out_dir>] [--threads N] "
                    "[--gzip-level N] fastq1 [fastq2 ...]\n", prog);
    fprintf(stderr, "\nOptions:\n");
    fprintf(stderr, "  -y, --ybam FILE     Y-only BAM file (required)\n");
    fprintf(stderr, "  -o, --outdir DIR    Output directory (default: alongside input)\n");
    fprintf(stderr, "  -t, --threads N     Number of threads (default: 1)\n");
    fprintf(stderr, "  -z, --gzip-level N  Gzip compression level 1-9 (default: 6)\n");
    fprintf(stderr, "  -h, --help          Show this help\n");
}

int main(int argc, char **argv) {
    char *ybam_path = NULL;
    char *outdir = NULL;
    int num_threads = 1;
    int gzip_level = 6;
    
    static struct option long_options[] = {
        {"ybam",       required_argument, 0, 'y'},
        {"outdir",     required_argument, 0, 'o'},
        {"threads",    required_argument, 0, 't'},
        {"gzip-level", required_argument, 0, 'z'},
        {"help",       no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };
    
    int c;
    while ((c = getopt_long(argc, argv, "y:o:t:z:h", long_options, NULL)) != -1) {
        switch (c) {
            case 'y': ybam_path = optarg; break;
            case 'o': outdir = optarg; break;
            case 't': num_threads = atoi(optarg); break;
            case 'z': gzip_level = atoi(optarg); break;
            case 'h': print_usage(argv[0]); return 0;
            default: print_usage(argv[0]); return 1;
        }
    }
    
    if (!ybam_path || optind >= argc) {
        fprintf(stderr, "Error: -y <Y.bam> and FASTQ files required\n");
        print_usage(argv[0]);
        return 1;
    }
    
    if (num_threads < 1) {
        fprintf(stderr, "Error: --threads must be >= 1\n");
        return 1;
    }
    
    if (gzip_level < 1 || gzip_level > 9) {
        fprintf(stderr, "Error: --gzip-level must be between 1 and 9\n");
        return 1;
    }
    
    // Load Y BAM
    long y_count;
    khash_t(qname_set) *y_set = load_y_bam(ybam_path, &y_count);
    
    if (y_count == 0) {
        fprintf(stderr, "Warning: No Y read names found in BAM\n");
    }
    
    // Split FASTQs
    int num_files = argc - optind;
    char **fastq_paths = &argv[optind];
    bool ok = split_all_fastqs(num_files, fastq_paths, outdir, ybam_path, y_set, num_threads, gzip_level);
    
    kh_destroy(qname_set, y_set);
    return ok ? 0 : 1;
}

