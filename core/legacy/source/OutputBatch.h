#ifndef STAR_SUITE_OUTPUT_BATCH_H
#define STAR_SUITE_OUTPUT_BATCH_H

#include <dirent.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

/* One private, flat staging directory per output directory. Only files
 * produced by the current invocation participate. Keep previous versions
 * until every rename succeeds, including across different output directories.
 * This handles reported errors, not process death or concurrent writers. */
typedef struct star_output_dir {
    char *dest, *stage;
    struct star_output_dir *next;
} star_output_dir;

typedef struct {
    star_output_dir *dirs;
} star_output_batch;

typedef struct star_output_file {
    char *dest, *stage, *backup;
    int existed, installed;
    struct star_output_file *next;
} star_output_file;

static inline char *star_output_path(const char *dir, const char *name) {
    size_t n = strlen(dir) + strlen(name) + 2;
    char *path = (char *)malloc(n);
    if (path) snprintf(path, n, "%s/%s", dir, name);
    return path;
}

static inline const char *star_output_stage(star_output_batch *batch, const char *dest) {
    if (!dest || !*dest) return NULL;
    star_output_dir *dir = (star_output_dir *)calloc(1, sizeof(*dir));
    if (!dir) return NULL;
    dir->dest = strdup(dest);
    dir->stage = star_output_path(dest, ".star-output-XXXXXX");
    if (!dir->dest || !dir->stage || !mkdtemp(dir->stage)) {
        fprintf(stderr, "Cannot stage outputs in %s: %s\n", dest, strerror(errno));
        free(dir->dest);
        free(dir->stage);
        free(dir);
        return NULL;
    }
    dir->next = batch->dirs;
    batch->dirs = dir;
    return dir->stage;
}

static inline int star_output_collect(star_output_dir *dir, star_output_file **files) {
    DIR *stream = opendir(dir->stage);
    if (!stream) return -1;
    int status = 0;
    for (;;) {
        errno = 0;
        struct dirent *entry = readdir(stream);
        if (!entry) {
            if (errno) status = -1;
            break;
        }
        const char *name = entry->d_name;
        if (!strcmp(name, ".") || !strcmp(name, "..")) continue;
        star_output_file *file = (star_output_file *)calloc(1, sizeof(*file));
        if (!file) { status = -1; break; }
        file->next = *files;
        *files = file;
        file->dest = star_output_path(dir->dest, name);
        file->stage = star_output_path(dir->stage, name);
        struct stat st;
        if (!file->dest || !file->stage || lstat(file->stage, &st) || !S_ISREG(st.st_mode)) {
            status = -1;
            break;
        }
    }
    if (closedir(stream)) status = -1;
    return status;
}

static inline int star_output_backup(star_output_file *file) {
    struct stat st;
    if (lstat(file->dest, &st)) return errno == ENOENT ? 0 : -1;
    if (!S_ISREG(st.st_mode)) { errno = EINVAL; return -1; }
    if (access(file->dest, W_OK) || chmod(file->stage, st.st_mode & 0777)) return -1;
    size_t n = strlen(file->stage) + sizeof(".previous");
    file->backup = (char *)malloc(n);
    if (!file->backup) return -1;
    snprintf(file->backup, n, "%s.previous", file->stage);
    if (link(file->dest, file->backup)) return -1;
    file->existed = 1;
    return 0;
}

/* Always finish the batch, including on an error in the writer. */
static inline int star_output_finish(star_output_batch *batch, int status) {
    star_output_file *files = NULL;
    for (star_output_dir *dir = batch->dirs; !status && dir; dir = dir->next) {
        status = star_output_collect(dir, &files);
        if (status) fprintf(stderr, "Cannot inspect staged outputs in %s\n", dir->stage);
    }
    for (star_output_file *file = files; !status && file; file = file->next) {
        status = star_output_backup(file);
        if (status) fprintf(stderr, "Error writing counts to %s: %s\n", file->dest, strerror(errno));
    }
    for (star_output_file *file = files; !status && file; file = file->next) {
        status = rename(file->stage, file->dest);
        if (status) fprintf(stderr, "Cannot publish %s: %s\n", file->dest, strerror(errno));
        else file->installed = 1;
    }
    int keep = 0;
    while (files) {
        star_output_file *file = files;
        files = file->next;
        if (status && file->installed &&
            (file->existed ? rename(file->backup, file->dest) : unlink(file->dest))) {
            fprintf(stderr, "Cannot roll back %s: %s\n", file->dest, strerror(errno));
            keep = 1;
        }
        free(file->backup);
        free(file->dest);
        free(file->stage);
        free(file);
    }
    while (batch->dirs) {
        star_output_dir *dir = batch->dirs;
        batch->dirs = dir->next;
        if (!keep) {
            DIR *stream = opendir(dir->stage);
            if (stream) {
                struct dirent *entry;
                while ((entry = readdir(stream))) {
                    const char *name = entry->d_name;
                    if (strcmp(name, ".") && strcmp(name, "..")) unlinkat(dirfd(stream), name, 0);
                }
                closedir(stream);
            }
        }
        if (keep || rmdir(dir->stage)) fprintf(stderr, "Retained output staging directory: %s\n", dir->stage);
        free(dir->dest);
        free(dir->stage);
        free(dir);
    }
    return status;
}

#ifdef __cplusplus
namespace star {
class OutputBatch {
    star_output_batch batch_{};
public:
    OutputBatch() = default;
    OutputBatch(const OutputBatch&) = delete;
    OutputBatch& operator=(const OutputBatch&) = delete;
    ~OutputBatch() { star_output_finish(&batch_, -1); }
    const char *stage(const char *dir) { return star_output_stage(&batch_, dir); }
    bool publish() { return star_output_finish(&batch_, 0) == 0; }
};
}
#endif
#endif
