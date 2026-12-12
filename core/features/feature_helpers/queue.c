#include "common.h"
#include "queue.h"

void init_queue(Queue *queue) {
    queue->capacity = INITIAL_CAPACITY;
    queue->data = (uint64_t *)malloc(queue->capacity * sizeof(uint64_t));
    if (!queue->data) {
        fprintf(stderr, "Failed to allocate memory for queue\n");
        exit(EXIT_FAILURE);
    }
    queue->front = 0;
    queue->back = 0;
    queue->queue_size = 0;
}

void clear_queue(Queue *queue) {
    queue->front = 0;
    queue->back = 0;
    queue->queue_size = 0;
}

int is_empty(Queue *queue) {
    return queue->queue_size == 0;
}

size_t size(Queue *queue) {
    return queue->queue_size;
}

void enqueue(Queue *queue, uint64_t value) {
    if (queue->queue_size == queue->capacity) {
        const size_t old_capacity = queue->capacity;
        if (old_capacity > SIZE_MAX / sizeof(*queue->data) / 2) {
            fprintf(stderr, "Queue capacity overflow\n");
            exit(EXIT_FAILURE);
        }
        uint64_t *data = realloc(queue->data, 2 * old_capacity * sizeof(*data));
        if (!data) {
            fprintf(stderr, "Failed to grow queue\n");
            exit(EXIT_FAILURE);
        }
        // A full ring has front == back, even after wrapping. Move the
        // prefix behind the old tail before inserting at the new back.
        memcpy(data + old_capacity, data, queue->front * sizeof(*data));
        queue->data = data;
        queue->back = old_capacity + queue->front;
        queue->capacity = 2 * old_capacity;
    }
    queue->data[queue->back] = value;
    queue->back = (queue->back + 1) % queue->capacity;
    queue->queue_size++;
}

uint64_t dequeue(Queue *queue) {
    if (is_empty(queue)) {
        printf("Queue underflow\n");
        exit(EXIT_FAILURE);
    }
    uint64_t value = queue->data[queue->front];
    queue->front = (queue->front + 1) % queue->capacity;
    queue->queue_size--;
    return value;
}

uint64_t peek(Queue *queue) {
    if (is_empty(queue)) {
        printf("Queue is empty\n");
        exit(EXIT_FAILURE);
    }
    return queue->data[queue->front];
}

void free_queue(Queue *queue) {
    free(queue->data);
    queue->data = NULL;
    queue->front = 0;
    queue->back = 0;
    queue->queue_size = 0;
    queue->capacity = 0;
}
