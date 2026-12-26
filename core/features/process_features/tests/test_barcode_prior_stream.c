/* Feed a two-candidate rescue across batches and worker-local tables.
 * The Python fixture provides the panel, whitelist and MEX assertions. */
#include "../include/pf_api.h"
#include <assert.h>
#include <math.h>
#include <string.h>

#define VIEW(s) (pf_sequence_view){s, sizeof(s) - 1}

/* The pending read on worker zero is rescued only with the exact prior. */
static void check_read_totals(const pf_stats *stats, const char *prior) {
    assert(stats->total_reads == 21 && stats->unmatched_reads == 19);
    assert(stats->matched_reads == (strcmp(prior, "exact") ? 1u : 2u));
}

int main(int argc, char **argv) {
    assert(argc == 5 || argc == 6);
    int weighted = argc == 6 && !strcmp(argv[5], "weighted");
    int quality = argc == 6 && !strcmp(argv[5], "quality");
    assert(argc == 5 || weighted || quality);
    int split = weighted ? 4 : 2;
    pf_config *cfg = pf_config_create();
    assert(cfg);
    assert(pf_config_set_barcode_prior(cfg, "missing", 0.5) != 0);
    assert(pf_config_set_barcode_prior(cfg, "exact", NAN) != 0);
    assert(pf_config_set_barcode_prior(cfg, "exact", -1) != 0);
    assert(pf_config_set_barcode_prior(cfg, argv[4], 0.5) == 0);
    if (!strcmp(argv[4], "exact")) {
        pf_config_set_legacy_cb_rescue(cfg, 1);
        assert(!pf_init(cfg));
        pf_config_set_legacy_cb_rescue(cfg, 0);
    }
    pf_config_set_barcode_length(cfg, 16);
    pf_config_set_umi_length(cfg, 12);
    pf_config_set_barcode_offset(cfg, 3);
    pf_config_set_min_counts(cfg, weighted ? 1 : 0);
    if (weighted) {
        assert(!strcmp(argv[5], "weighted"));
        assert(pf_config_set_umi_dedup(cfg, PF_UMI_WEIGHTED, 20261220) == 0);
    }
    if (quality) assert(pf_config_set_umi_dedup(cfg, PF_UMI_QUALITY_DROP, 0) == 0);
    pf_config_set_search_threads(cfg, 1);
    pf_config_set_consumer_threads(cfg, 2);
    pf_config_set_skip_qc_outputs(cfg, 1);
    pf_config_set_skip_emptydrops(cfg, 1);
    pf_config_set_exact_guide_anchor(cfg, 1);
    pf_context *ctx = pf_init(cfg);
    pf_config_destroy(cfg);
    assert(ctx && pf_load_feature_ref(ctx, argv[1]) == PF_OK);
    assert(pf_load_whitelist(ctx, argv[2]) == PF_OK);

    /* A pending read and one feature hit on worker zero. Nineteen
     * background reads on worker one must only support the exact prior. */
    pf_read_record_view r[21] = {0};
    for (int i = 0; i < 21; ++i) {
        r[i].barcode_sequence = i ? VIEW("TGACCGTAGCACATCGTACACGTTGAGCTAC")
                                  : VIEW("TGAACGTAGCACATCGTACGCATAGTTCCTT");
        r[i].barcode_quality = VIEW("IIIIIIIIIIIIIIIIIIIIIIIIIIIIIII");
        r[i].feature_sequence = i < 2 ? VIEW("AGATGCGATTGAC") : VIEW("CCCCCCCCCCCCC");
        r[i].feature_quality = VIEW("IIIIIIIIIIIII");
    }
    if (weighted) {
        /* One 4/3/2 vote across workers. The singleton at an adjacent
         * UMI is below the explicit minimum set before selecting the mode. */
        for (int i = 0; i < 21; ++i) {
            r[i].barcode_sequence = i == 9 ? VIEW("TGAAAACCCAAGAAACCATAGCAGTACGATC")
                                          : VIEW("TGAAAACCCAAGAAACCATTGCAGTACGATC");
            if (i < 4 || i == 9) r[i].feature_sequence = VIEW("AGATGCGATTGAC");
            else if (i < 7) r[i].feature_sequence = VIEW("GCTACGTCTTGAC");
            else if (i < 9) r[i].feature_sequence = VIEW("CTGTATAGTTGAC");
        }
    }
    if (quality) {
        /* Worker 0 has a pending observation supporting guide 1. After
         * rescue it ties guide 2 from worker 1. Only the last UMI base
         * favors guide 1, despite guide 2 having higher guide quality. */
        r[0].feature_quality = VIEW("!!!!!!!!IIIII");
        r[1].feature_sequence = VIEW("CCCCCCCCCCCCC");
        r[2].barcode_sequence = VIEW("TGACCGTAGCACATCGTACGCATAGTTCCTT");
        r[2].barcode_quality = VIEW("IIIIIIIIIIIIIIIIIIIIIIIIIIIIII!");
        r[2].feature_sequence = VIEW("GCTACGTCTTGAC");
    }
    pf_direct_range_job *job = NULL;
    if (quality) {
        pf_read_record_view missing = r[0];
        missing.feature_quality = (pf_sequence_view){0};
        assert(pf_direct_range_begin(ctx, argv[3], "missing", 2, 2, &job) == PF_OK);
        assert(pf_direct_range_process_record_views(job, 0, &missing, 1) == PF_ERR_INVALID_ARG);
        pf_direct_range_abort(job);
        job = NULL;
    }
    assert(pf_direct_range_begin(ctx, argv[3], "direct", 2, 2, &job) == PF_OK);
    assert(pf_direct_range_process_record_views(job, 0, r, split) == PF_OK);
    assert(pf_direct_range_process_record_views(job, 1, r + split, 21 - split) == PF_OK);
    pf_stats stats;
    assert(pf_direct_range_end(job, &stats) == PF_OK);
    if (!weighted && !quality) check_read_totals(&stats, argv[4]);

    pf_record_stream *stream = NULL;
    assert(pf_process_records_begin(ctx, argv[3], "stream", &stream) == PF_OK);
    assert(pf_process_record_views(stream, r, split) == PF_OK);
    assert(pf_process_record_views(stream, r + split, 21 - split) == PF_OK);
    assert(pf_process_records_end(stream, &stats) == PF_OK);
    if (!weighted && !quality) check_read_totals(&stats, argv[4]);
    pf_destroy(ctx);
    return 0;
}
