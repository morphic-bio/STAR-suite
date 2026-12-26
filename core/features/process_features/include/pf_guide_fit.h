#ifndef PF_GUIDE_FIT_H
#define PF_GUIDE_FIT_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

/* One observed guide on an identical raw UMI. Both indices are zero based.
 * UMI bases occupy the low 2*length bits, first base most significant. */
typedef struct {
    uint32_t cell, umi, guide, reads;
} pf_guide_observation;

typedef struct {
    uint64_t seed;
    int iterations, workers, umi_length;
} pf_guide_options;

#define PF_GUIDE_ITERATIONS 50
#define PF_GUIDE_SWEEPS 100
#define PF_GUIDE_MIN_CELLS 2000
#define PF_SOFT_GUIDE_RULE "fitted_presence_v1"

#define PF_GUIDE_TEMP ".pf-guide-votes.tmp"
typedef struct {
    pf_guide_options options;
    uint32_t min_counts, guides;
    uint64_t records;
} pf_guide_evidence;
typedef struct {
    char barcode[17];
    uint32_t umi, guide, reads;
} pf_guide_vote;

int pf_finish_guides(const char *source, const char *directory, const char *const *labels,
                     size_t cells, const char *const *names, int guides);

/* Called cells are in barcode order, including empty columns. The observations
 * may be reordered. All output goes in the supplied soft matrix directory. */
int pf_fit_guides(const char *directory, int cells, int guides, pf_guide_observation *data,
                  size_t size, const pf_guide_options *options, uint16_t min_counts);

#ifdef __cplusplus
}
#endif
#endif
