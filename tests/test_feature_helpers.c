// Run against each counter's own objects and data structures.
#include "common.h"
#include "heatmap.h"
#include "memory.h"
#include "queue.h"
#include <assert.h>

int main(void) {
    Queue q;
    init_queue(&q);
    assert(is_empty(&q));
    for (uint64_t i = 0; i < 14; ++i) enqueue(&q, i);
    for (uint64_t i = 0; i < 10; ++i) assert(dequeue(&q) == i);
    for (uint64_t i = 14; i < 26; ++i) enqueue(&q, i);
    assert(size(&q) == 16 && peek(&q) == 10);
    // Grow a wrapped queue several times, then grow with front at zero.
    for (uint64_t i = 26; i < 111; ++i) enqueue(&q, i);
    for (uint64_t i = 10; i < 111; ++i) assert(dequeue(&q) == i);
    assert(is_empty(&q));
    clear_queue(&q);
    for (uint64_t i = 1; i <= 129; ++i) enqueue(&q, i);
    for (uint64_t i = 1; i <= 129; ++i) assert(dequeue(&q) == i);
    enqueue(&q, UINT64_MAX);
    assert(peek(&q) == UINT64_MAX);
    clear_queue(&q);
    assert(is_empty(&q));
    free_queue(&q);

    memory_pool *pool = initialize_storage_pool(sizeof(uint64_t), 2);
    uint64_t *slots[7];
    for (size_t i = 0; i < 7; ++i) {
        slots[i] = allocate_memory_from_pool(pool);
        assert(*slots[i] == 0);
        *slots[i] = i + 100;
    }
    for (size_t i = 0; i < 7; ++i) assert(*slots[i] == i + 100);
    free_memory_pool_storage(pool);

    feature_arrays features = {0};
    char *names[] = {"A", "empty", "B"};
    features.number_of_features = 3;
    features.feature_names = names;
    int a[] = {2, 4, 1}, empty[] = {0, 0, 0}, b[] = {2, 3, 2};
    int *rows[] = {NULL, a, empty, b};
    int counts[] = {5, 0, 5};
    generate_heatmap(".", &features, rows);
    generate_deduped_heatmap("./", &features, rows, 2, counts, 1);
    return 0;
}
