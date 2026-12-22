#ifndef PF_SOFT_GUIDES_H
#define PF_SOFT_GUIDES_H

#include "common.h"

/* Optional fractional guide matrix, written beside an integer guide matrix.
 *
 * Reads are grouped by corrected cell barcode and identical raw UMI whatever
 * the integer UMI mode. A group qualifies when its total reads N exceed the
 * run's minimum read support. Guide g with n of those reads has the share
 * p = n / N. Per cell and guide:
 *   expected.mtx  sum of p over the cell's qualifying UMIs
 *   presence.mtx  1 - product of (1 - p) over the same UMIs
 *   reads.mtx     reads for the guide on those UMIs
 *   umis.mtx      those UMIs with any read for the guide
 * Presence is computed from read shares. It is not a calibrated probability
 * that the guide is present and can be too high where many guides share UMIs.
 */
#define PF_SOFT_GUIDE_RULE "identical_read_share_v1"

/* Writes <matrix_dir>/soft. A non-NULL filter keeps the listed barcodes only.
 * Returns 0 on success. Does not modify the count evidence. */
int pf_write_soft_guide_matrix(const char *matrix_dir, const feature_arrays *features,
                               const data_structures *hashes, uint16_t min_counts,
                               khash_t(strptr) *filtered_barcodes_hash);

#endif
