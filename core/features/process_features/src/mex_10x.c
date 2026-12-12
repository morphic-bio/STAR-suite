#include "../include/mex_10x.h"
#include "../include/common.h"
#include "../include/globals.h"
#include "../include/prototypes.h"
#include "../include/pf_counts.h"
#include "../include/io.h"
#include "../include/pf_mex_input.h"
#include "../../feature_io.h"
#include "../../../legacy/source/OutputBatch.h"
#include <errno.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <zlib.h>

typedef struct {
    FILE *plain;
    gzFile gz;
} out_handle;

static int ensure_dir(const char *path) {
    struct stat st;
    if (stat(path, &st) == 0 && S_ISDIR(st.st_mode)) return 0;
    return mkdir(path, 0755);
}

static int out_close(out_handle *out) {
    int rc = 0;
    if (out->plain && close_count_file(out->plain, "MEX output")) rc = -1;
    if (out->gz && gzclose(out->gz) != Z_OK) rc = -1;
    return rc;
}

static int out_open(out_handle *out, const char *path, int plain, int gzip) {
    memset(out, 0, sizeof(*out));
    if (plain && !(out->plain = fopen(path, "w"))) return -1;
    if (gzip) {
        char gz_path[4096];
        int n = snprintf(gz_path, sizeof(gz_path), "%s.gz", path);
        if (n < 0 || (size_t)n >= sizeof(gz_path) || !(out->gz = gzopen(gz_path, "wb"))) {
            out_close(out);
            return -1;
        }
    }
    return 0;
}

static int out_line(const char *line, void *context) {
    out_handle *out = context;
    if (out->plain && fputs(line, out->plain) == EOF) return -1;
    if (out->gz && gzputs(out->gz, line) < 0) return -1;
    return 0;
}

static int out_printf(out_handle *out, const char *fmt, ...) {
    va_list args;
    va_start(args, fmt);
    char buf[16384];
    int n = vsnprintf(buf, sizeof(buf), fmt, args);
    va_end(args);
    if (n < 0 || (size_t)n >= sizeof(buf)) return -1;
    return out_line(buf, out);
}

static int write_axis(const char *source, const char *dest, const char *feature_type,
                      feature_arrays *features, int gzip, size_t *count) {
    out_handle out;
    if (out_open(&out, dest, 1, gzip)) return -1;
    int rc = 0;
    *count = 0;
    if (features) {
        for (int i = 0; i < features->number_of_features && !rc; ++i) {
            const char *name = features->feature_names[i];
            const char *id = features->feature_ids ? features->feature_ids[i] : name;
            if (!id || !id[0]) id = name;
            if (!name || !name[0]) name = id;
            rc = out_printf(&out, "%s\t%s\t%s\n", id, name, feature_type);
            ++*count;
        }
    } else {
        gzFile in = gzopen(source, "rb");
        if (!in) {
            out_close(&out);
            return -1;
        }
        char line[4096];
        while (!rc && gzgets(in, line, sizeof(line))) {
            if (!strchr(line, '\n') && !gzeof(in)) {
                rc = -1;
                break;
            }
            if (feature_type) {
                line[strcspn(line, "\r\n")] = '\0';
                if (!line[0]) continue;
                rc = out_printf(&out, "%s\t%s\t%s\n", line, line, feature_type);
            } else {
                if (!strcspn(line, "\r\n")) {
                    rc = -1;
                    break;
                }
                rc = out_line(line, &out);
            }
            ++*count;
        }
        if (pf_close_mex_input(in)) rc = -1;
        if (rc) fprintf(stderr, "Invalid MEX axis %s\n", source);
    }
    if (out_close(&out)) rc = -1;
    return rc;
}

static int write_matrix(const char *source, const char *dest, size_t features, size_t barcodes,
                        int plain, int gzip) {
    out_handle out;
    if (out_open(&out, dest, plain, gzip)) return -1;
    int rc = out_line("%%MatrixMarket matrix coordinate integer general\n", &out);
    MexReader reader;
    mex_open_with_comments(&reader, source, out_line, &out);
    reader.error = mex_axes_error(&reader, features, barcodes);
    if (!reader.error && (rc || out_line(reader.line, &out))) reader.error = "cannot write dimensions";
    uint32_t row, col;
    double value;
    while (mex_next(&reader, &row, &col, &value)) {
        /* Preserve the protein exporter's half-up rounding and long range. */
        if (value + 0.5 >= (double)LONG_MAX + 1.0) {
            reader.error = "rounded count exceeds long range";
            break;
        }
        if (out_printf(&out, "%u %u %ld\n", row, col, (long)(value + 0.5))) {
            reader.error = "cannot write matrix entry";
            break;
        }
    }
    if (mex_close(&reader)) {
        fprintf(stderr, "Invalid MEX %s: %s\n", source, reader.error);
        rc = -1;
    }
    if (out_close(&out)) rc = -1;
    return rc;
}

static int output_path(char *path, size_t size, const char *dir, const char *name, int gz) {
    int n = snprintf(path, size, "%s/%s%s", dir, name, gz ? ".gz" : "");
    return n < 0 || (size_t)n >= size;
}

/* A retry may have selected the plain output of a gzip-only input. Compare
 * decompressed data so that an identical retry preserves even the gzip header. */
static int same_matrix(const char *left, const char *right) {
    gzFile a = gzopen(left, "rb");
    if (!a) return 0;
    gzFile b = gzopen(right, "rb");
    if (!b) { gzclose(a); return 0; }
    char x[16384], y[16384];
    int same = 0;
    for (;;) {
        int n = gzread(a, x, sizeof(x));
        if (n < 0 || gzread(b, y, sizeof(y)) != n) break;
        if (n == 0) { same = 1; break; }
        if (memcmp(x, y, n)) break;
    }
    int failed = pf_close_mex_input(a);
    failed |= pf_close_mex_input(b);
    return same && !failed;
}

/* Stage the converted files beside their destinations until the matrix and
 * both axes have passed validation. Never truncate an in-place source. */
static int convert_mex(const char *input_dir, const char *output_dir, feature_arrays *features,
                       const char *feature_type, int gzip) {
    if (!input_dir || !output_dir || !feature_type || ensure_dir(output_dir)) return -1;
    const char *source_names[] = {"barcodes.txt", "features.txt", "matrix.mtx"};
    const char *names[] = {"barcodes.tsv", "features.tsv", "matrix.mtx"};
    char input[3][4096], dest[3][2][4096], staged[3][2][4096];
    int preserve[3][2] = {{0}};
    struct stat src, dst;
    gzip = !!gzip;
    for (int i = 0; i < 3; ++i) {
        if (pf_mex_path(input[i], sizeof(input[i]), input_dir, source_names[i])) return -1;
        if (i == 2 && stat(input[i], &src)) return -1;
        for (int gz = 0; gz <= gzip; ++gz) {
            char *to = dest[i][gz];
            if (output_path(to, sizeof(dest[i][gz]), output_dir, names[i], gz)) return -1;
            if (lstat(to, &dst) == 0) {
                if (!S_ISREG(dst.st_mode)) return -1;
                preserve[i][gz] = i == 2 && src.st_dev == dst.st_dev && src.st_ino == dst.st_ino;
            } else if (errno != ENOENT) return -1;
        }
    }
    star_output_batch batch = {0};
    const char *stage = star_output_stage(&batch, output_dir);
    if (!stage) return -1;
    size_t rows, cols;
    int rc = -1;
    for (int i = 0; i < 3; ++i) {
        for (int gz = 0; gz <= gzip; ++gz) {
            if (output_path(staged[i][gz], sizeof(staged[i][gz]), stage, names[i], gz)) {
                goto cleanup;
            }
        }
    }
    if (write_axis(input[0], staged[0][0], NULL, NULL, gzip, &cols) ||
        write_axis(input[1], staged[1][0], feature_type, features, gzip, &rows) ||
        write_matrix(input[2], staged[2][0], rows, cols, !preserve[2][0],
                     gzip && !preserve[2][1])) goto cleanup;

    if (gzip && preserve[2][0] && !preserve[2][1] && lstat(dest[2][1], &dst) == 0) {
        if (!same_matrix(staged[2][1], dest[2][1])) {
            fprintf(stderr, "Invalid MEX: conflicting in-place matrices, refusing to replace %s\n", dest[2][1]);
            goto cleanup;
        }
        /* Leave an identical gzip sibling (including its header) intact. */
        if (unlink(staged[2][1])) goto cleanup;
    }

    rc = 0;
cleanup:
    return star_output_finish(&batch, rc);
}

int pf_write_mex_10x_from_features(const char *input_dir, const char *output_dir,
                                   feature_arrays *features, const char *default_feature_type,
                                   int gzip_output) {
    if (!features) return -1;
    return convert_mex(input_dir, output_dir, features, default_feature_type, gzip_output);
}

int pf_write_mex_10x(const char *input_dir, const char *output_dir,
                     const char *feature_type, int gzip_output) {
    return convert_mex(input_dir, output_dir, NULL, feature_type, gzip_output);
}

static int gzip_copy(const char *path) {
    FILE *in = fopen(path, "r");
    if (!in) return -1;
    out_handle out;
    int rc = out_open(&out, path, 0, 1);
    if (!rc) {
        char line[4096];
        while (!rc && fgets(line, sizeof(line), in)) rc = out_line(line, &out);
        if (out_close(&out)) rc = -1;
    }
    if (ferror(in)) rc = -1;
    if (fclose(in)) rc = -1;
    return rc;
}

static uint32_t pf_barcode_string_to_key(const char *barcode) {
    unsigned char code[8];
    memset(code, 0, sizeof(code));
    string2code((char *)barcode, barcode_length, code);
    return feature_barcode_key(code, barcode_code_length);
}

static int stage_counts_subset(const char *assign_output_dir,
                                          const char *output_dir,
                                          feature_arrays *features,
                                          pf_counts_result *counts,
                                          const unsigned char *feature_include_mask,
                                          const char *default_feature_type,
                                          int gzip_output) {
    const int n_features = features->number_of_features;
    int n_selected = 0;
    int *old_to_new = calloc((size_t)n_features + 1, sizeof(int));
    if (!old_to_new) return -1;
    for (int i = 0; i < n_features; ++i) {
        if (feature_include_mask[i]) {
            n_selected++;
            old_to_new[i + 1] = n_selected;
        }
    }
    if (n_selected == 0) {
        free(old_to_new);
        return -1;
    }

    char barcodes_in[4096];
    if (output_path(barcodes_in, sizeof(barcodes_in), assign_output_dir, "barcodes.txt", 0)) {
        free(old_to_new);
        return -1;
    }
    FILE *bc_in = fopen(barcodes_in, "r");
    if (!bc_in) {
        free(old_to_new);
        return -1;
    }

    char **barcodes = NULL;
    size_t n_barcodes = 0;
    size_t barcodes_cap = 0;
    char line[4096];
    while (fgets(line, sizeof(line), bc_in)) {
        size_t len = strlen(line);
        while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) {
            line[--len] = '\0';
        }
        if (len == 0) continue;
        if (n_barcodes >= barcodes_cap) {
            barcodes_cap = barcodes_cap ? barcodes_cap * 2 : 64;
            char **tmp = realloc(barcodes, barcodes_cap * sizeof(char *));
            if (!tmp) {
                fclose(bc_in);
                for (size_t i = 0; i < n_barcodes; ++i) free(barcodes[i]);
                free(barcodes);
                free(old_to_new);
                return -1;
            }
            barcodes = tmp;
        }
        barcodes[n_barcodes] = strdup(line);
        if (!barcodes[n_barcodes]) {
            fclose(bc_in);
            for (size_t i = 0; i < n_barcodes; ++i) free(barcodes[i]);
            free(barcodes);
            free(old_to_new);
            return -1;
        }
        n_barcodes++;
    }
    int read_failed = ferror(bc_in);
    if (fclose(bc_in) || read_failed) {
        for (size_t i = 0; i < n_barcodes; ++i) free(barcodes[i]);
        free(barcodes);
        free(old_to_new);
        return -1;
    }

    char barcodes_out[4096];
    char features_out[4096];
    char matrix_out[4096];
    snprintf(barcodes_out, sizeof(barcodes_out), "%s/barcodes.tsv", output_dir);
    snprintf(features_out, sizeof(features_out), "%s/features.tsv", output_dir);
    snprintf(matrix_out, sizeof(matrix_out), "%s/matrix.mtx", output_dir);

    FILE *bc_fp = fopen(barcodes_out, "w");
    FILE *feat_fp = fopen(features_out, "w");
    if (!bc_fp || !feat_fp) {
        if (bc_fp) fclose(bc_fp);
        if (feat_fp) fclose(feat_fp);
        for (size_t i = 0; i < n_barcodes; ++i) free(barcodes[i]);
        free(barcodes);
        free(old_to_new);
        return -1;
    }

    for (int i = 0; i < n_features; ++i) {
        if (!feature_include_mask[i]) continue;
        const char *id = features->feature_ids ? features->feature_ids[i] : features->feature_names[i];
        const char *name = features->feature_names[i];
        if (!id || !id[0]) id = name;
        if (!name || !name[0]) name = id;
        fprintf(feat_fp, "%s\t%s\t%s\n", id, name, default_feature_type);
    }

    for (size_t col = 0; col < n_barcodes; ++col) {
        fprintf(bc_fp, "%s\n", barcodes[col]);
    }
    int rc = close_count_file(bc_fp, barcodes_out);
    if (close_count_file(feat_fp, features_out)) rc = -1;

    char matrix_tmp[4096];
    snprintf(matrix_tmp, sizeof(matrix_tmp), "%s/matrix_body.tmp", output_dir);
    FILE *body_fp = fopen(matrix_tmp, "w");
    if (!body_fp) {
        for (size_t i = 0; i < n_barcodes; ++i) free(barcodes[i]);
        free(barcodes);
        free(old_to_new);
        return -1;
    }

    long nnz = 0;
    for (size_t col = 0; col < n_barcodes; ++col) {
        uint32_t bkey = pf_barcode_string_to_key(barcodes[col]);
        khint_t kb = kh_get(u32ptr, counts->barcode_to_deduped_hash, bkey);
        if (kb == kh_end(counts->barcode_to_deduped_hash)) continue;
        khash_t(u32u32) *feat_hash = (khash_t(u32u32) *)kh_val(counts->barcode_to_deduped_hash, kb);
        for (khint_t kf = kh_begin(feat_hash); kf != kh_end(feat_hash); ++kf) {
            if (!kh_exist(feat_hash, kf)) continue;
            uint32_t f_idx = kh_key(feat_hash, kf);
            if (f_idx == 0 || f_idx > (uint32_t)n_features) continue;
            if (!feature_include_mask[f_idx - 1]) continue;
            int new_row = old_to_new[f_idx];
            if (new_row <= 0) continue;
            uint32_t val = kh_val(feat_hash, kf);
            if (val == 0) continue;
            fprintf(body_fp, "%d %zu %u\n", new_row, col + 1, val);
            nnz++;
        }
    }
    if (close_count_file(body_fp, matrix_tmp)) rc = -1;

    FILE *mtx_fp = fopen(matrix_out, "w");
    if (!mtx_fp) {
        remove(matrix_tmp);
        for (size_t i = 0; i < n_barcodes; ++i) free(barcodes[i]);
        free(barcodes);
        free(old_to_new);
        return -1;
    }
    fprintf(mtx_fp, "%%%%MatrixMarket matrix coordinate integer general\n");
    fprintf(mtx_fp, "%%metadata_json: {\"software_version\": \"assignBarcodes-0.1\", \"format_version\": 1}\n");
    fprintf(mtx_fp, "%d %zu %ld\n", n_selected, n_barcodes, nnz);
    FILE *body_in = fopen(matrix_tmp, "r");
    if (!body_in) {
        fclose(mtx_fp);
        remove(matrix_tmp);
        for (size_t i = 0; i < n_barcodes; ++i) free(barcodes[i]);
        free(barcodes);
        free(old_to_new);
        return -1;
    }
    while (fgets(line, sizeof(line), body_in)) {
        fputs(line, mtx_fp);
    }
    if (ferror(body_in)) rc = -1;
    if (fclose(body_in)) rc = -1;
    if (close_count_file(mtx_fp, matrix_out)) rc = -1;
    if (remove(matrix_tmp)) rc = -1;

    if (!rc && gzip_output && (gzip_copy(barcodes_out) || gzip_copy(features_out) ||
                               gzip_copy(matrix_out))) rc = -1;
    for (size_t i = 0; i < n_barcodes; ++i) free(barcodes[i]);
    free(barcodes);
    free(old_to_new);
    return rc;
}

int pf_write_mex_10x_from_counts_subset(const char *assign_output_dir,
                                          const char *output_dir,
                                          feature_arrays *features,
                                          pf_counts_result *counts,
                                          const unsigned char *feature_include_mask,
                                          const char *default_feature_type,
                                          int gzip_output) {
    if (!assign_output_dir || !output_dir || !features || !counts ||
        !feature_include_mask || !default_feature_type || ensure_dir(output_dir)) return -1;
    star_output_batch batch = {0};
    const char *stage = star_output_stage(&batch, output_dir);
    if (!stage) return -1;
    if (strlen(stage) + sizeof("/matrix_body.tmp") > 4096)
        return star_output_finish(&batch, -1);
    const int rc = stage_counts_subset(assign_output_dir, stage, features, counts,
                                       feature_include_mask, default_feature_type, gzip_output);
    return star_output_finish(&batch, rc);
}
