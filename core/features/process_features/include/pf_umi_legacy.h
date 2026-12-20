#ifndef PF_UMI_LEGACY_H
#define PF_UMI_LEGACY_H

#include "common.h"

typedef struct {
    uint32_t feature;
    uint32_t reads;
    size_t next;
} pf_umi_vote;

typedef struct {
    khint_t bucket;
    size_t head;
} pf_umi_destination;

/* Reuse these buffers across components. Nodes are numbered from one in
 * feature_umi_counts.visited. Zero is the sentinel for nodes and votes. */
typedef struct {
    pf_umi_destination *nodes;
    pf_umi_vote *votes;
    size_t size, used, node_capacity, vote_capacity;
} pf_umi_groups;

/* The hash and raw depths stay fixed during traversal. Start at an unvisited
 * bucket. A component bounds scratch storage only, never the scope of a vote. */
int pf_group_legacy_component(khash_t(u64ptr) *raw, khint_t start, pf_umi_groups *groups);
void pf_free_umi_groups(pf_umi_groups *groups);

#endif
