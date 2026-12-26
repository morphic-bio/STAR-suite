#ifndef PF_UMI_QUALITY_H
#define PF_UMI_QUALITY_H

#include "common.h"

/* One observation. Store these bytes at the end of a pending barcode
 * record only when a quality mode is active. */
typedef struct {
    uint32_t umi, guide, length;
} pf_read_quality;

int pf_read_phred(pf_read_quality *out, const char *barcode_q, int umi_pos, int umi_len,
                  const char *feature_q, unsigned pos, unsigned length);
void pf_quality_add(data_structures *hashes, uint64_t key, uint32_t feature,
                    const pf_read_quality *read);
void pf_quality_merge(data_structures *dst, const data_structures *src);
void pf_quality_destroy(struct pf_quality_table *table);

/* Return -1 for incomplete evidence, 0 for a discarded tie, else the guide. */
int pf_quality_pick(const struct pf_quality_table *table, uint64_t key,
                    const uint32_t *counts, uint32_t max_reads, pf_umi_policy policy);

#endif
