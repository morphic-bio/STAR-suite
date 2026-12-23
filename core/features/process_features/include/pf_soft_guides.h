#ifndef PF_SOFT_GUIDES_H
#define PF_SOFT_GUIDES_H
#include "common.h"
int pf_write_soft_guide_matrix(const char *root, const feature_arrays *features,
                               const data_structures *hashes, const sample_args *sample,
                               uint16_t min_counts, khash_t(strptr) *filter);
#endif
