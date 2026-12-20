#ifndef PF_UMI_LEGACY_H
#define PF_UMI_LEGACY_H

#include "common.h"

typedef struct {
    uint32_t feature;
    uint32_t reads;
    size_t next;
} pf_umi_vote;

typedef struct {
    size_t *heads;
    pf_umi_vote *votes;
    size_t used;
} pf_umi_groups;

/* Pass a zero-initialized result. The raw hash must stay fixed until release. */
int pf_group_legacy_umis(data_structures *hashes, pf_umi_groups *groups);
void pf_free_umi_groups(pf_umi_groups *groups);

#endif
