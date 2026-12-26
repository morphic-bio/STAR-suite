/* Exercise concurrent callers with independent fit options and output trees.
 * Supply feature CSV, called barcodes and two empty output directories. */
#include "pf_api.h"
#include <assert.h>
#include <pthread.h>
#include <stdio.h>

struct input {
    pf_context *ctx;
    const char *dir;
};

static void *process(void *arg) {
    struct input *in = arg;
    const pf_read_record batch[] = {
        {"AAACCCAAGTAACCCCTGCAGTACGATC", "IIIIIIIIIIIIIIIIIIIIIIIIIIII",
         "GGACGTACCTTACCGGTAGTCCGACTAGCAA", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIII", NULL, NULL},
        {"AAACCCAAGTAACCCCTGCAGTACGATC", "IIIIIIIIIIIIIIIIIIIIIIIIIIII",
         "GGACGTGGATCGAACTAGTTCCAGACTAGCAA", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII", NULL, NULL}
    };
    assert(pf_process_records(in->ctx, batch, 2, in->dir, "guide", NULL) == PF_OK);
    return NULL;
}

int main(int argc, char **argv) {
    assert(argc == 5);
    struct input inputs[2];
    pthread_t workers[2];
    for (int i = 0; i < 2; ++i) {
        pf_config *cfg = pf_config_create();
        assert(cfg);
        pf_config_set_source_namespace(cfg, PF_NS_TRU);
        pf_config_set_target_namespace(cfg, PF_NS_TRU);
        pf_config_set_umi_length(cfg, 12);
        pf_config_set_min_counts(cfg, 0);
        pf_config_set_skip_heatmaps(cfg, 1);
        pf_config_set_skip_qc_outputs(cfg, 1);
        pf_config_set_skip_emptydrops(cfg, 1);
        pf_config_set_soft_guide_matrix(cfg, 1);
        assert(pf_config_set_guide_fit(cfg, i + 41, i + 2) == 0);
        inputs[i].ctx = pf_init(cfg);
        inputs[i].dir = argv[i + 3];
        pf_config_destroy(cfg);
        assert(inputs[i].ctx);
        assert(pf_load_feature_ref(inputs[i].ctx, argv[1]) == PF_OK);
        assert(pf_load_whitelist(inputs[i].ctx, argv[2]) == PF_OK);
        assert(pf_load_filtered_barcodes(inputs[i].ctx, argv[2]) == PF_OK);
    }
    for (int i = 0; i < 2; ++i)
        assert(!pthread_create(&workers[i], NULL, process, &inputs[i]));
    for (int i = 0; i < 2; ++i) {
        assert(!pthread_join(workers[i], NULL));
        pf_destroy(inputs[i].ctx);
    }
    return 0;
}
