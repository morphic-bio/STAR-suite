#ifndef PF_MEX_INPUT_H
#define PF_MEX_INPUT_H

#include "../../../legacy/source/MexReader.h"
#include <limits.h>
#include <stdio.h>
#include <sys/stat.h>

/* Prefer uncompressed names. Never retry a corrupt plain file as gzip. */
static inline int pf_mex_path(char *path, size_t capacity, const char *dir, const char *name) {
    int n = snprintf(path, capacity, "%s/%s", dir, name);
    if (n < 0 || (size_t)n >= capacity) return -1;
    struct stat st;
    if (stat(path, &st) && errno == ENOENT) {
        if (capacity - n < 4) return -1;
        memcpy(path + n, ".gz", 4);
    }
    return 0;
}

static inline int pf_close_mex_input(gzFile file) {
    int status;
    gzerror(file, &status);
    int complete = gzeof(file) && (status == Z_OK || status == Z_STREAM_END);
    return gzclose(file) != Z_OK || !complete;
}

/* Read a feature or barcode axis into a single backing allocation. The
 * standalone caller takes column one of either TSV. EmptyDrops uses the
 * entire barcode line. Both retain barcode suffixes and source order. */
static inline int pf_load_mex_names(const char *path, int first_column,
                                    char ***names_out, char **storage_out, int *count_out) {
    char **names = NULL;
    char *storage = NULL;
    int count = 0;
    size_t bytes = 0;
    for (int pass = 0; pass < 2; ++pass) {
        gzFile file = gzopen(path, "rb");
        if (!file) goto fail;
        char line[4096];
        int i = 0;
        size_t used = 0;
        while (gzgets(file, line, sizeof(line))) {
            size_t len = strlen(line);
            if (len && line[len - 1] == '\n') line[--len] = '\0';
            if (len && line[len - 1] == '\r') line[--len] = '\0';
            if (len == sizeof(line) - 1 || !len || line[0] == '\t' ||
                i == INT_MAX || used > SIZE_MAX - len - 1) {
                gzclose(file);
                goto fail;
            }
            if (first_column) {
                len = strcspn(line, "\t");
                line[len] = '\0';
            }
            if (pass) {
                if (i >= count || len + 1 > bytes - used) {
                    gzclose(file);
                    goto fail;
                }
                names[i] = storage + used;
                memcpy(names[i], line, len + 1);
            }
            used += len + 1;
            ++i;
        }
        if (pf_close_mex_input(file)) goto fail;
        if (!pass) {
            count = i;
            bytes = used;
            if (!count) break;
            storage = malloc(bytes);
            names = calloc(count, sizeof(*names));
            if (!storage || !names) goto fail;
        } else if (i != count || used != bytes) goto fail;
    }
    *names_out = names;
    *storage_out = storage;
    *count_out = count;
    return 0;
fail:
    fprintf(stderr, "Invalid MEX axis %s\n", path);
    free(storage);
    free(names);
    return -1;
}

#endif
