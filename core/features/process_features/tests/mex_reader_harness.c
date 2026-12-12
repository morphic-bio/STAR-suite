/* Inspect the public standalone adapter at its real libscrna boundary. */
#include "pf_api.h"
#include "call_features.h"
#include "scrna_api.h"
#include "mex_10x.h"

int __real_scrna_emptydrops_run(const scrna_matrix_input *, const scrna_ed_config *, scrna_ed_result *);

int __wrap_scrna_emptydrops_run(const scrna_matrix_input *input, const scrna_ed_config *config,
                                scrna_ed_result *result) {
    printf("INPUT %u %u %zu %d %d %d\n", input->n_features, input->n_cells, input->sparse_nnz,
           (int)config->n_expected_cells, config->use_fdr_gate, config->disable_occupancy_filter);
    for (uint32_t i = 0; i < input->n_features; ++i) printf("FEATURE %s\n", input->features[i]);
    for (uint32_t i = 0; i < input->n_cells; ++i) {
        const uint32_t start = input->sparse_cell_index[i];
        printf("CELL %s %u %u %u", input->barcodes[i], input->umi_counts[i], start,
               input->n_genes_per_cell[i]);
        for (uint32_t j = 0; j < input->n_genes_per_cell[i]; ++j)
            printf(" %u=%u", input->sparse_gene_ids[start + j], input->sparse_counts[start + j]);
        putchar('\n');
    }
    return __real_scrna_emptydrops_run(input, config, result);
}

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    if (!strcmp(argv[1], "labels")) {
        cf_sparse_matrix *matrix = cf_load_mex(argv[2]);
        if (!matrix) return 2;
        char **names = matrix->row_names;
        matrix->row_names = NULL;
        cf_gmm_results *calls = cf_call_features_gmm(matrix, NULL);
        matrix->row_names = names;
        if (calls) {
            printf("UNLABELED %d %d [%s] [%s]\n", calls->num_features[0], calls->num_umis[0],
                   calls->feature_calls[0], calls->feature_calls[1]);
            cf_free_gmm_results(calls);
        }
        cf_free_matrix(matrix);
        return 0;
    }
    if (!strcmp(argv[1], "ed"))
        return pf_run_emptydrops_mex(argv[2], argv[3], 1, 1) != PF_OK;
    if (!strcmp(argv[1], "adt"))
        return pf_write_mex_10x(argv[2], argv[3], "Antibody Capture", 1) != 0;
    if (!strcmp(argv[1], "ref") || !strcmp(argv[1], "plain") || !strcmp(argv[1], "subset")) {
        char *ids[] = {"id1", "id2"};
        char *names[] = {"alpha", "beta"};
        feature_arrays features = {0};
        features.number_of_features = 2;
        features.feature_names = names;
        features.feature_ids = ids;
        if (!strcmp(argv[1], "subset")) {
            unsigned char mask[] = {1, 0};
            pf_counts_result *counts = pf_counts_result_init(2);
            if (!counts) return 2;
            initseq2Code();
            int rc = pf_write_mex_10x_from_counts_subset(argv[2], argv[3], &features, counts,
                                                          mask, "Antibody Capture", 1);
            pf_counts_result_free(counts);
            return rc != 0;
        }
        return pf_write_mex_10x_from_features(argv[2], argv[3], &features, "Antibody Capture",
                                              !strcmp(argv[1], "ref")) != 0;
    }
    return 2;
}
