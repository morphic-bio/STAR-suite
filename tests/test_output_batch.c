/* Exercise rollback after a mixture of new and replaced files has been
 * installed. Link with --wrap=rename and run in an empty scratch directory. */
#include "OutputBatch.h"
#include <assert.h>

static int moves;
int __real_rename(const char *from, const char *to);
int __wrap_rename(const char *from, const char *to) {
    if (++moves == 3) {
        errno = EIO;
        return -1;
    }
    return __real_rename(from, to);
}

static void put(const char *dir, const char *value) {
    char *path = star_output_path(dir, "counts");
    FILE *stream = fopen(path, "w");
    assert(stream && fputs(value, stream) >= 0 && !fclose(stream));
    free(path);
}

int main(void) {
    star_output_batch batch = {0};
    for (int i = 0; i < 3; ++i) {
        char dir[] = "a";
        dir[0] += i;
        assert(!mkdir(dir, 0700));
        if (i != 1) put(dir, "previous");
        const char *stage = star_output_stage(&batch, dir);
        assert(stage);
        put(stage, "new");
    }
    struct stat before, after;
    assert(!stat("a/counts", &before));
    assert(star_output_finish(&batch, 0) != 0);
    assert(moves == 4); /* third install failed, then restored a/counts */
    assert(!stat("a/counts", &after) && before.st_ino == after.st_ino);
    assert(stat("b/counts", &after) && errno == ENOENT);
    assert(!stat("c/counts", &after) && after.st_size == 8);
    assert(!unlink("a/counts") && !unlink("c/counts"));
    assert(!rmdir("a") && !rmdir("b") && !rmdir("c"));
    return 0;
}
