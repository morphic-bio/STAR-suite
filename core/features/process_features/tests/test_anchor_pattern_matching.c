#include "../include/barcode_match.h"
#include "../include/globals.h"
#include "../include/io.h"
#include "../include/prototypes.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#define TEST_ASSERT(cond, msg) do { \
    if (!(cond)) { \
        fprintf(stderr, "FAIL: %s (line %d)\n", msg, __LINE__); \
        return 1; \
    } \
} while (0)

static int write_single_feature_csv(const char *csv_path, const char *pattern, const char *sequence) {
    FILE *f = fopen(csv_path, "w");
    if (!f) {
        return -1;
    }
    fprintf(f, "name,sequence,pattern\n");
    fprintf(f, "Guide1,%s,%s\n", sequence, pattern);
    fclose(f);
    return 0;
}

static int run_anchor_case(const char *tmp_dir, const char *case_name, const char *pattern, const char *feature_seq, const char *read_seq, int expected_match_pos) {
    char csv_path[512];
    snprintf(csv_path, sizeof(csv_path), "%s/%s.csv", tmp_dir, case_name);
    TEST_ASSERT(write_single_feature_csv(csv_path, pattern, feature_seq) == 0, "write feature CSV");

    feature_arrays *features = read_features_file(csv_path);
    TEST_ASSERT(features != NULL, "read features");
    TEST_ASSERT(features->number_of_features == 1, "single feature loaded");

    use_feature_anchor_search = 1;
    require_feature_anchor_match = 1;
    use_feature_offset_array = 0;
    feature_mode_bootstrap_reads = 0;
    feature_mode_reads_seen = 0;
    feature_mode_bootstrap_done = 0;
    limit_search = -1;

    uint32_t feature_index = 0;
    int hamming_distance = -1;
    uint16_t match_position = 0;
    char matching_sequence[LINE_LENGTH];
    char read_buf[LINE_LENGTH];
    strncpy(read_buf, read_seq, LINE_LENGTH - 1);
    read_buf[LINE_LENGTH - 1] = '\0';

    process_feature_sequence(read_buf, features, 0, 1, 0, 1, &feature_index, &hamming_distance, matching_sequence, &match_position, NULL);

    TEST_ASSERT(feature_index == 1, "feature assigned");
    TEST_ASSERT(hamming_distance == 0, "zero hamming");
    TEST_ASSERT((int)match_position == expected_match_pos, "match position");
    TEST_ASSERT(strcmp(matching_sequence, feature_seq) == 0, "matched sequence");

    char message[512];
    TEST_ASSERT(pf_enable_exact_guide_anchor(features, message, sizeof(message)), "enable exact");
    process_feature_sequence(read_buf, features, 0, 1, 0, 1, &feature_index, &hamming_distance, matching_sequence, &match_position, NULL);
    TEST_ASSERT(feature_index == 1 && match_position == expected_match_pos, "exact anchor at selected guide");

    /* The feature sequence stays intact. Require each supplied flank,
     * including both flanks of a two-sided pattern. */
    for (int side = 0; side < 2; ++side) {
        if (!(side ? features->feature_suffix_anchor_lengths[0] : features->feature_anchor_lengths[0])) continue;
        int pos = side ? expected_match_pos + (int)strlen(feature_seq) :
                         expected_match_pos - (int)features->feature_anchor_lengths[0];
        const char original = read_buf[pos];
        read_buf[pos] = original == 'A' ? 'G' : 'A';
        process_feature_sequence(read_buf, features, 0, 1, 0, 1, &feature_index, &hamming_distance, matching_sequence, &match_position, NULL);
        TEST_ASSERT(feature_index == 0, "mismatched flank rejected");
        read_buf[pos] = original;
    }

    free_feature_arrays(features);
    feature_code_hash.h64 = NULL;
    unlink(csv_path);
    return 0;
}

static int check_read(feature_arrays *features, const char *read, int max_hd, int max_n,
                      uint32_t expected, int pos, int distance) {
    char sequence[LINE_LENGTH], matched[LINE_LENGTH];
    strcpy(sequence, read);
    int hd = -1;
    uint32_t idx = 999;
    uint16_t start = 999;
    process_feature_sequence(sequence, features, max_hd, 1, 0, max_n,
                             &idx, &hd, matched, &start, NULL);
    TEST_ASSERT(idx == expected, read);
    TEST_ASSERT(start == pos, read);
    if (idx) {
        TEST_ASSERT(hd == distance, read);
        TEST_ASSERT(strlen(matched) == features->feature_lengths[idx - 1], read);
        TEST_ASSERT(!strncmp(read+pos, matched, strlen(matched)), read);
    } else {
        TEST_ASSERT(!matched[0], read);
    }
    return 0;
}

static int test_anchor_first(const char *dir) {
    char path[512], message[512];
    snprintf(path, sizeof(path), "%s/layouts.csv", dir);
    FILE *f = fopen(path, "w");
    TEST_ASSERT(f, "open layout panel");
    fputs("name,sequence,pattern\n"
          "long1,ACGTAC,TTAA(BC)GG\n"
          "long2,ACGTTC,TTAA(BC)GG\n"
          "short,ACG,CCCC(BC)\n"
          "right,TCGA,(BC)AANT\n"
          "other,ACGTGC,GTCA(BC)\n", f);
    fclose(f);
    feature_arrays *panel = read_features_file(path);
    TEST_ASSERT(pf_enable_exact_guide_anchor(panel,message,sizeof(message)), message);
    /* The unanchored short exact hit and the unanchored long exact hit
     * cannot win against a properly flanked guide or break a valid tie. */
    TEST_ASSERT(!check_read(panel,"GTTTTTTTAAACGTAGGG",1,0,1,10,1), "shift");
    TEST_ASSERT(!check_read(panel,"TTAAACGTGCGG",1,0,0,0,0), "tie");
    TEST_ASSERT(!check_read(panel,"TTAAACGTAGGG",0,0,0,0,0), "zero ceiling");
    TEST_ASSERT(!check_read(panel,"TTAAACGTACGA",1,0,0,0,0), "bad second flank");
    TEST_ASSERT(!check_read(panel,"TTAAACGTACG\n",1,0,0,0,0), "truncated");
    TEST_ASSERT(!check_read(panel,"GACGAAACT",1,0,4,1,1), "suffix");
    TEST_ASSERT(!check_read(panel,"TTAAACGTAGGGCCCCTCG",1,0,0,0,0), "different lengths tie");
    TEST_ASSERT(!check_read(panel,"TTAAACGTAGGGCCCCACG",1,0,3,16,0), "later exact");
    TEST_ASSERT(!check_read(panel,"CCCCACGCCCCACG",1,0,3,4,0), "same guide twice");
    TEST_ASSERT(!check_read(panel,"TTAAACGTANGG",1,0,0,0,0), "no guide N");
    TEST_ASSERT(!check_read(panel,"TTAAACGTANGG",1,1,1,4,0), "permitted guide N");
    /* ACGGAN expands to ACGGAC, one substitution from ACGTAC. */
    TEST_ASSERT(!check_read(panel,"TTAAACGGANGG",1,1,1,4,1), "guide N plus one mismatch");
    TEST_ASSERT(!check_read(panel,"TTAAACGGANGG",0,1,0,0,0), "mismatch still exceeds zero");
    TEST_ASSERT(!check_read(panel,"TTAAACGNANGG",1,1,0,0,0), "two Ns exceed one N");
    TEST_ASSERT(!check_read(panel,"TTAAACGTNCGG",1,1,0,0,0), "ambiguous guide N");
    TEST_ASSERT(!check_read(panel,"TTAAACGTAGGGN",1,0,1,4,1), "outside N");
    free_feature_arrays(panel);
    feature_code_hash.h64 = NULL;
    unlink(path);
    return 0;
}

static int test_uniform_lookup(const char *dir) {
    char path[512], message[512];
    snprintf(path, sizeof(path), "%s/uniform.csv", dir);
    FILE *f = fopen(path, "w");
    TEST_ASSERT(f, "open uniform panel");
    fputs("name,sequence,pattern\n"
          "one,ACGTACGT,(BC)TTAA\n"
          "two,ACGTACGA,(BC)TTAA\n", f);
    fclose(f);
    const int saved = feature_prehash_max_hamming;
    for (int tier = 0; tier <= 2; ++tier) {
        feature_prehash_max_hamming = tier;
        feature_arrays *panel = read_features_file(path);
        TEST_ASSERT(pf_enable_exact_guide_anchor(panel,message,sizeof(message)), message);
        TEST_ASSERT(panel->feature_hamming_le1_enabled == (tier >= 1), "tier one");
        TEST_ASSERT(panel->feature_hamming_le2_enabled == (tier == 2), "tier two");
        TEST_ASSERT(!check_read(panel,"ACGTACGCTTAA",1,0,0,0,0), "equal distances");
        TEST_ASSERT(!check_read(panel,"ACGTACGCTTAAACGTACGATTAA",1,0,2,12,0), "better after tie");
        TEST_ASSERT(!check_read(panel,"ACGTACGATTAAACGTACGATTAA",1,0,2,0,0), "same guide twice");
        TEST_ASSERT(!check_read(panel,"ACGTACGATTAAACGTACGTTTAA",1,0,0,0,0), "two guides");
        TEST_ASSERT(!check_read(panel,"GCGTACGTTTAA",1,0,1,0,1), "one mismatch");
        TEST_ASSERT(!check_read(panel,"GCGTNCGTTTAA",1,1,1,0,1), "suffix guide N plus one mismatch");
        TEST_ASSERT(!check_read(panel,"GAGTACGTTTAA",1,0,0,0,0), "above limit");
        TEST_ASSERT(!check_read(panel,"GAGTACGTTTAA",2,0,1,0,2), "two mismatches");
        TEST_ASSERT(!check_read(panel,"GATTACGTTTAA",3,0,1,0,3), "above prehash range");
        free_feature_arrays(panel);
        feature_code_hash.h64 = NULL;
    }
    feature_prehash_max_hamming = saved;
    unlink(path);
    return 0;
}

int main(void) {
    barcode_match_init();
    initialize_complement();
    initialize_unit_sizes();

    char tmp_template[] = "/tmp/pf_anchor_test_XXXXXX";
    char *tmp_dir = mkdtemp(tmp_template);
    TEST_ASSERT(tmp_dir != NULL, "mkdtemp");

    printf("Test: prefix anchor pattern... ");
    fflush(stdout);
    TEST_ASSERT(run_anchor_case(
        tmp_dir,
        "prefix_only",
        "AAAA(BC)",
        "CCGTAACCGGTTAACCGGTT",
        "TTTTAAAACCGTAACCGGTTAACCGGTTGGGG",
        8
    ) == 0, "prefix anchor case");
    printf("PASS\n");

    printf("Test: suffix anchor at BC=0 with wildcard N... ");
    fflush(stdout);
    TEST_ASSERT(run_anchor_case(
        tmp_dir,
        "suffix_only_bc_zero",
        "(BC)GTTTNAGAGCTAAGC",
        "ACGTACGTACGTACGTACGT",
        "GGACGTACGTACGTACGTACGTGTTTAAGAGCTAAGCTT",
        2
    ) == 0, "suffix anchor case");
    printf("PASS\n");

    printf("Test: prefix+suffix anchor pattern... ");
    fflush(stdout);
    TEST_ASSERT(run_anchor_case(
        tmp_dir,
        "prefix_suffix",
        "AAA(BC)TTN",
        "GGCCTTAAGG",
        "CCAAAGGCCTTAAGGTTAGG",
        5
    ) == 0, "prefix+suffix anchor case");
    printf("PASS\n");

    TEST_ASSERT(test_anchor_first(tmp_dir) == 0, "anchor first");
    TEST_ASSERT(test_uniform_lookup(tmp_dir) == 0, "uniform lookup");
    rmdir(tmp_dir);
    printf("All anchor pattern tests passed.\n");
    return 0;
}
