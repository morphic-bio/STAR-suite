#include "pf_soft_guides.h"
#include "globals.h"
#include "utils.h"
#include "prototypes.h"
#include <errno.h>

static int put_vote(FILE *out, pf_guide_vote *vote, uint32_t guide, uint32_t n,
                    pf_guide_evidence *e) {
    if (!guide || !n)
        return 0;
    vote->guide = guide - 1;
    vote->reads = n;
    ++e->records;
    return fwrite(vote, sizeof(*vote), 1, out) == 1 ? 0 : -1;
}

/* An RNA cell list may arrive after the feature counter is destroyed. Hold
 * aggregate votes only until that list is available. Use one file per library. */
int pf_write_soft_guide_matrix(const char *root, const feature_arrays *features,
                               const data_structures *hashes, const sample_args *sample,
                               uint16_t min_counts, khash_t(strptr) * filter) {
    if (!sample->soft_deferred && (!filter || !kh_size(filter))) {
        fprintf(stderr, "Error: fitted guides require a nonempty list of called cells\n");
        return -1;
    }
    char votes[FILENAME_LENGTH], directory[FILENAME_LENGTH];
    if (barcode_code_length > 4 || umi_length < 1 || umi_length > 16 ||
        snprintf(votes, sizeof votes, "%s/%s", root, PF_GUIDE_TEMP) >= (int)sizeof votes ||
        snprintf(directory, sizeof directory, "%s/filtered/soft", root) >= (int)sizeof directory)
        return -1;
    pf_guide_evidence e = {0};
    e.options = sample->guide_options;
    e.options.workers = sample->consumer_threads_per_set > 0 ? sample->consumer_threads_per_set : 1;
    e.options.umi_length = umi_length;
    e.min_counts = min_counts;
    e.guides = features->number_of_features;
    FILE *out = fopen(votes, "wb");
    if (!out)
        return -1;
    int failed = fwrite(&e, sizeof e, 1, out) != 1;
    khash_t(u64ptr) *raw = hashes->sequence_umi_hash;
    for (khint_t i = kh_begin(raw); !failed && i != kh_end(raw); ++i) {
        if (!kh_exist(raw, i))
            continue;
        const feature_umi_counts *r = kh_val(raw, i);
        pf_guide_vote vote = {0};
        unsigned char *code = (unsigned char *)r->sequence_umi_code;
        code2string(code, vote.barcode, barcode_code_length);
        vote.barcode[barcode_length] = 0;
        if (translate_NXT)
            translate_nxt_inplace(vote.barcode, barcode_length);
        if (!sample->soft_deferred && kh_get(strptr, filter, vote.barcode) == kh_end(filter))
            continue;
        for (int j = 0; j < umi_length; ++j)
            vote.umi =
                (vote.umi << 2) | ((code[barcode_code_length + j / 4] >> (6 - 2 * (j % 4))) & 3);
        if (!r->counts) {
            failed = put_vote(out, &vote, r->inline_feature, r->inline_count, &e);
        } else {
            for (khint_t j = kh_begin(r->counts); !failed && j != kh_end(r->counts); ++j)
                if (kh_exist(r->counts, j))
                    failed = put_vote(out, &vote, kh_key(r->counts, j), kh_val(r->counts, j), &e);
        }
    }
    if (fseek(out, 0, SEEK_SET) || fwrite(&e, sizeof e, 1, out) != 1)
        failed = 1;
    if (fclose(out))
        failed = 1;
    if (failed) {
        remove(votes);
        return -1;
    }
    if (sample->soft_deferred)
        return 0;
    const char **cells = calloc(kh_size(filter), sizeof(*cells));
    if (!cells) {
        remove(votes);
        return -1;
    }
    size_t n = 0;
    for (khint_t k = kh_begin(filter); k != kh_end(filter); ++k)
        if (kh_exist(filter, k))
            cells[n++] = kh_key(filter, k);
    mkdir_p(directory);
    int status = pf_finish_guides(votes, directory, cells, n,
                                  (const char *const *)features->feature_names, e.guides);
    free(cells);
    if (status)
        remove(votes);
    return status;
}
