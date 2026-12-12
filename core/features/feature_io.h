#ifndef STAR_SUITE_FEATURE_IO_H
#define STAR_SUITE_FEATURE_IO_H

#include <errno.h>
#include <stdio.h>
#include <sys/wait.h>

/* Preserve failures from every child, including children reaped to make room
 * for the next sample under --threads. A later successful sample must not
 * hide an earlier native input error. */
static inline int wait_for_sample(void) {
    int status = 0;
    pid_t child;
    do { child = waitpid(-1, &status, 0); } while (child < 0 && errno == EINTR);
    if (child < 0) { perror("waitpid"); return 1; }
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        fprintf(stderr, "Sample process %d failed (wait status %d)\n", (int)child, status);
        return 1;
    }
    return 0;
}

static inline int close_count_file(FILE *file, const char *path) {
    int failed = ferror(file);
    if (fclose(file) != 0 || failed) {
        fprintf(stderr, "Error writing counts to %s\n", path);
        return -1;
    }
    return 0;
}

#endif
