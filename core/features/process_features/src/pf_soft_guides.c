#include "../include/common.h"
#include "../include/globals.h"
#include "../include/prototypes.h"
#include "../include/utils.h"
#include "../include/pf_soft_guides.h"

typedef struct {
    uint32_t key;
    char label[FEATURE_LABEL_SIZE(4)];
} soft_cell;

/* One guide's reads on one UMI of one cell. */
typedef struct {
    uint32_t column, feature, reads, total;
} soft_share;

typedef struct {
    soft_share *items;
    size_t n, capacity;
} soft_shares;

static int soft_push(soft_shares *shares, uint32_t column, uint32_t feature,
                     uint32_t reads, uint32_t total) {
    if (shares->n == shares->capacity) {
        size_t capacity = shares->capacity ? shares->capacity * 2 : 1024;
        soft_share *items = realloc(shares->items, capacity * sizeof(*items));
        if (!items) return -1;
        shares->items = items;
        shares->capacity = capacity;
    }
    shares->items[shares->n++] = (soft_share){column, feature, reads, total};
    return 0;
}

static int soft_cell_order(const void *a, const void *b) {
    return strcmp(((const soft_cell *)a)->label, ((const soft_cell *)b)->label);
}

/* A total order on everything that enters a sum or a product, so that the
 * result cannot depend on hash bucket, worker or read order. */
static int soft_share_order(const void *a, const void *b) {
    const soft_share *x = a, *y = b;
    if (x->column != y->column) return x->column < y->column ? -1 : 1;
    if (x->feature != y->feature) return x->feature < y->feature ? -1 : 1;
    if (x->total != y->total) return x->total < y->total ? -1 : 1;
    if (x->reads != y->reads) return x->reads < y->reads ? -1 : 1;
    return 0;
}

static uint64_t soft_umi_reads(const feature_umi_counts *entry) {
    if (!entry->counts) return entry->inline_feature ? entry->inline_count : 0;
    uint64_t total = 0;
    for (khint_t k = kh_begin(entry->counts); k != kh_end(entry->counts); ++k)
        if (kh_exist(entry->counts, k) && kh_key(entry->counts, k) > 0)
            total += kh_val(entry->counts, k);
    return total;
}

static int soft_close(FILE *file, const char *path) {
    int failed = ferror(file);
    if (fclose(file)) failed = 1;
    if (failed) fprintf(stderr, "Error writing %s\n", path);
    return failed ? -1 : 0;
}

static FILE *soft_open(char *path, size_t size, const char *directory, const char *name) {
    if (snprintf(path, size, "%s/%s", directory, name) >= (int)size) return NULL;
    FILE *file = fopen(path, "w");
    if (!file) fprintf(stderr, "Error opening %s\n", path);
    return file;
}

typedef enum { SOFT_EXPECTED, SOFT_PRESENCE, SOFT_READS, SOFT_UMIS } soft_value;

/* Entries are column major with rows in feature reference order. */
static int soft_write_matrix(const char *directory, const char *name,
                             const soft_share *shares, size_t n_shares,
                             int n_features, size_t n_cells, size_t n_entries,
                             soft_value value) {
    char path[FILENAME_LENGTH];
    FILE *file = soft_open(path, sizeof(path), directory, name);
    if (!file) return -1;
    fprintf(file, "%%%%MatrixMarket matrix coordinate %s general\n",
            value == SOFT_READS || value == SOFT_UMIS ? "integer" : "real");
    fprintf(file, "%d %zu %zu\n", n_features, n_cells, n_entries);
    for (size_t a = 0; a < n_shares;) {
        double sum = 0.0, miss = 1.0;
        uint64_t reads = 0;
        size_t b = a;
        for (; b < n_shares && shares[b].column == shares[a].column &&
               shares[b].feature == shares[a].feature; ++b) {
            const double p = (double)shares[b].reads / (double)shares[b].total;
            sum += p;
            miss *= 1.0 - p;
            reads += shares[b].reads;
        }
        fprintf(file, "%u %u ", shares[a].feature, shares[a].column + 1);
        if (value == SOFT_READS)
            fprintf(file, "%llu\n", (unsigned long long)reads);
        else if (value == SOFT_UMIS) /* one record per UMI and guide */
            fprintf(file, "%zu\n", b - a);
        else
            fprintf(file, "%.17g\n", value == SOFT_PRESENCE ? 1.0 - miss : sum);
        a = b;
    }
    return soft_close(file, path);
}

int pf_write_soft_guide_matrix(const char *matrix_dir, const feature_arrays *features,
                               const data_structures *hashes, uint16_t min_counts,
                               khash_t(strptr) *filtered_barcodes_hash) {
    char directory[FILENAME_LENGTH], path[FILENAME_LENGTH];
    if (snprintf(directory, sizeof(directory), "%s/soft", matrix_dir) >= (int)sizeof(directory))
        return -1;
    if (barcode_code_length > 4) return -1;

    int status = -1;
    soft_cell *cells = NULL;
    uint32_t *column_of = NULL;
    soft_shares shares = {0};
    size_t n_cells = 0;
    khash_t(u32u32) *cell_index = kh_init(u32u32);
    if (!cell_index) return -1;

    /* The cells of the run, in byte order of their labels. */
    const size_t capacity = kh_size(hashes->filtered_hash);
    cells = malloc((capacity ? capacity : 1) * sizeof(*cells));
    if (!cells) goto done;
    for (khint_t k = kh_begin(hashes->filtered_hash); k != kh_end(hashes->filtered_hash); ++k) {
        if (!kh_exist(hashes->filtered_hash, k)) continue;
        const feature_counts *entry = kh_val(hashes->filtered_hash, k);
        soft_cell *cell = &cells[n_cells];
        cell->key = kh_key(hashes->filtered_hash, k);
        code2string((unsigned char *)entry->sequence_code, cell->label, barcode_code_length);
        if (translate_NXT) translate_nxt_inplace(cell->label, barcode_length);
        if (filtered_barcodes_hash &&
            !filtered_barcode_hash_contains(filtered_barcodes_hash, cell->label))
            continue;
        ++n_cells;
    }
    qsort(cells, n_cells, sizeof(*cells), soft_cell_order);
    for (size_t i = 0; i < n_cells; ++i) {
        int absent;
        khint_t k = kh_put(u32u32, cell_index, cells[i].key, &absent);
        if (absent < 0) goto done;
        kh_val(cell_index, k) = (uint32_t)i;
    }

    /* One record per UMI and guide, from the groups that qualify. */
    uint64_t n_umis = 0;
    for (khint_t k = kh_begin(hashes->sequence_umi_hash);
         k != kh_end(hashes->sequence_umi_hash); ++k) {
        if (!kh_exist(hashes->sequence_umi_hash, k)) continue;
        const feature_umi_counts *entry = kh_val(hashes->sequence_umi_hash, k);
        const uint32_t key = feature_barcode_key(entry->sequence_umi_code, barcode_code_length);
        const khint_t cell = kh_get(u32u32, cell_index, key);
        if (cell == kh_end(cell_index)) continue;
        const uint64_t total = soft_umi_reads(entry);
        if (total <= min_counts) continue;
        if (total > UINT32_MAX) goto done;
        const uint32_t column = kh_val(cell_index, cell);
        ++n_umis;
        if (!entry->counts) {
            if (soft_push(&shares, column, entry->inline_feature, entry->inline_count,
                          (uint32_t)total)) goto done;
            continue;
        }
        for (khint_t j = kh_begin(entry->counts); j != kh_end(entry->counts); ++j) {
            if (!kh_exist(entry->counts, j) || !kh_key(entry->counts, j) ||
                !kh_val(entry->counts, j)) continue;
            if (soft_push(&shares, column, kh_key(entry->counts, j),
                          kh_val(entry->counts, j), (uint32_t)total)) goto done;
        }
    }
    if (shares.n) qsort(shares.items, shares.n, sizeof(*shares.items), soft_share_order);

    /* Keep only cells with a qualifying UMI and number them in label order. */
    column_of = malloc((n_cells ? n_cells : 1) * sizeof(*column_of));
    if (!column_of) goto done;
    memset(column_of, 0, (n_cells ? n_cells : 1) * sizeof(*column_of));
    for (size_t i = 0; i < shares.n; ++i) column_of[shares.items[i].column] = 1;
    size_t n_columns = 0;
    for (size_t i = 0; i < n_cells; ++i)
        if (column_of[i]) column_of[i] = (uint32_t)n_columns++;
        else column_of[i] = UINT32_MAX;

    mkdir_p(directory);
    FILE *file = soft_open(path, sizeof(path), directory, "barcodes.txt");
    if (!file) goto done;
    for (size_t i = 0; i < n_cells; ++i)
        if (column_of[i] != UINT32_MAX) fprintf(file, "%s\n", cells[i].label);
    if (soft_close(file, path)) goto done;

    file = soft_open(path, sizeof(path), directory, "features.txt");
    if (!file) goto done;
    for (int i = 0; i < features->number_of_features; ++i)
        fprintf(file, "%s\n", features->feature_names[i]);
    if (soft_close(file, path)) goto done;

    size_t n_entries = 0;
    double total_expected = 0.0;
    for (size_t i = 0; i < shares.n; ++i) {
        soft_share *s = &shares.items[i];
        s->column = column_of[s->column];
        if (!i || s->column != s[-1].column || s->feature != s[-1].feature) ++n_entries;
        total_expected += (double)s->reads / (double)s->total;
    }
    static const char *const names[] = {"expected.mtx", "presence.mtx", "reads.mtx", "umis.mtx"};
    for (int value = SOFT_EXPECTED; value <= SOFT_UMIS; ++value)
        if (soft_write_matrix(directory, names[value], shares.items, shares.n,
                              features->number_of_features, n_columns, n_entries,
                              (soft_value)value))
            goto done;

    file = soft_open(path, sizeof(path), directory, "soft_summary.tsv");
    if (!file) goto done;
    fprintf(file, "rule\t%s\n", PF_SOFT_GUIDE_RULE);
    fprintf(file, "min_counts\t%u\n", min_counts);
    fprintf(file, "cells\t%zu\n", n_columns);
    fprintf(file, "entries\t%zu\n", n_entries);
    fprintf(file, "qualified_umis\t%llu\n", (unsigned long long)n_umis);
    fprintf(file, "total_expected\t%.17g\n", total_expected);
    if (soft_close(file, path)) goto done;
    fprintf(stderr, "[pf-soft] rule=%s min_counts=%u cells=%zu entries=%zu umis=%llu\n",
            PF_SOFT_GUIDE_RULE, min_counts, n_columns, n_entries, (unsigned long long)n_umis);
    status = 0;

done:
    if (status) fprintf(stderr, "Error: soft guide matrix failed for %s\n", matrix_dir);
    free(shares.items);
    free(column_of);
    free(cells);
    kh_destroy(u32u32, cell_index);
    return status;
}
