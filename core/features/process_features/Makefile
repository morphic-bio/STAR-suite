.DEFAULT_GOAL := all

CC=gcc
CXX=g++
AR=ar

# Directories
SRCDIR = src
INCDIR = include
VPATH = $(SRCDIR)
vpath feature_packed.c ..

# libscrna (EmptyDrops library)
LIBSCRNA_DIR = ../libscrna
LIBSCRNA_INC = $(LIBSCRNA_DIR)/include
LIBSCRNA = $(LIBSCRNA_DIR)/libscrna.a
LEGACY_HTSLIB_INC = ../../legacy/source/htslib

# Library flags (no cairo - heatmaps now use Plotly HTML+JSON)
HTS_LIBS := -lhts

DEFINES :=

# Source files (basenames only)
# Core library sources (shared by all tools)
# Note: plot_histogram.c is needed by assignBarcodes.c for histogram generation
# Note: heatmap.c now uses Plotly (HTML+JSON), no external dependencies
# pf_counts.c and mex_writer.c provide modular counts/output stages
# nbem.c provides NB-EM feature calling (SCEPTRE-style)
CORE_SRCS = assignBarcodes.c queue.c globals.c utils.c memory.c io.c barcode_match.c feature_packed.c pf_api.c pf_split_read.c call_features.c gmm.c nbem.c mex_10x.c adt_mex.c hash_demux.c plot_histogram.c pf_counts.c pf_umi_legacy.c pf_umi_quality.c pf_soft_guides.c mex_writer.c emptydrops_bridge.c barcode_filter.c heatmap.c

# CLI-specific sources
MAIN_SRCS = main.c
DEMUX_FASTQ_SRCS = demux_fastq.c
DEMUX_BAM_SRCS = demux_bam.c

# Full source lists for each target
SRCS_BASE = $(MAIN_SRCS) $(CORE_SRCS)
SRCS = $(SRCS_BASE)

# Compiler flags: optimise by default, but if DEBUG=1 build with symbols and no optimisations
ifeq ($(DEBUG),1)
    CFLAGS=-g -ggdb -Wall -O0 -I$(INCDIR) -I$(LIBSCRNA_INC) -fopenmp $(DEFINES)
else
    CFLAGS=-g -Wall -O3 -I$(INCDIR) -I$(LIBSCRNA_INC) -fopenmp $(DEFINES)
endif
LDFLAGS=-lm -lpthread -lz -fopenmp -lstdc++ $(HTS_LIBS)

# Object files
OBJS=$(SRCS:.c=.o)
CORE_OBJS=$(CORE_SRCS:.c=.o) pf_guide_fit.o pf_bgzf_input.o pf_BgzfRangeReader.o pf_BgzfBlockReader.o
INTEGRATED_CORE_OBJS=$(filter-out pf_BgzfRangeReader.o pf_BgzfBlockReader.o,$(CORE_OBJS))
BGZF_SOURCE = ../../legacy/source
BGZF_CXXFLAGS = $(CFLAGS) -std=c++17 -I$(BGZF_SOURCE) -pthread

# Executable names
TARGET=assignBarcodes
DEMUX_TARGET=demux_fastq
DEMUX_BAM_TARGET=demux_bam
CALL_FEATURES_TARGET=call_features

# Library target
LIB_TARGET=libprocess_features.a
INTEGRATED_LIB_TARGET=libprocess_features_integrated.a

# demux_fastq sources/objects
DEMUX_SRCS=demux_fastq.c io.c utils.c globals.c barcode_match.c feature_packed.c
DEMUX_OBJS=$(DEMUX_SRCS:.c=.o)

DEMUX_BAM_SRCS_FULL=demux_bam.c utils.c globals.c barcode_match.c feature_packed.c io.c memory.c
DEMUX_BAM_OBJS=$(DEMUX_BAM_SRCS_FULL:.c=.o)

# Test programs
TEST_API_TARGET=tests/test_pf_api
TEST_PRIOR_STREAM=tests/test_barcode_prior_stream
TEST_PF_COUNTS_TARGET=tests/test_pf_counts
TEST_MEX_WRITER_TARGET=tests/test_mex_writer
TEST_MEX_PARITY_TARGET=tests/test_mex_writer_parity
TEST_BARCODE_FILTER_TARGET=tests/test_barcode_filter
TEST_OFFSET_DETECTION_TARGET=tests/test_offset_detection
TEST_ANCHOR_PATTERN_TARGET=tests/test_anchor_pattern_matching
TEST_FILTERED_NAMESPACE_TARGET=tests/test_filtered_barcode_namespace
TEST_PF_API_ISOLATION_TARGET=tests/test_pf_api_context_isolation
TEST_PREHASH_AMBIGUITY_TARGET=tests/test_prehash_ambiguity
TEST_UNION_WHITELIST_TARGET=tests/test_union_whitelist
TEST_PREHASH_MEMORY_TARGET=tests/test_prehash_memory_safety
TEST_CATATAC_SPLIT_TARGET=tests/test_catatac_split_read
TEST_FEATURE_DUPLICATES_TARGET=tests/test_feature_duplicate_names
TEST_ZERO_N_FALLBACK_TARGET=tests/test_zero_n_fallback
TEST_FASTQ_PAIRING_TARGET=tests/test_fastq_pairing
TEST_FASTQ_DISCOVERY_TARGET=tests/test_fastq_discovery

$(TEST_FASTQ_DISCOVERY_TARGET): tests/test_fastq_discovery.c src/pf_api.c src/io.c
	$(CC) $(CFLAGS) -ffunction-sections -fdata-sections -o $@ tests/test_fastq_discovery.c src/io.c -Wl,--gc-sections $(LDFLAGS)

.PHONY: test-fastq-discovery
test-fastq-discovery: $(TEST_FASTQ_DISCOVERY_TARGET)
	./$(TEST_FASTQ_DISCOVERY_TARGET)

.PHONY: test-umi-neighbors
test-umi-neighbors: $(TARGET)
	python3 tests/test_umi_neighbors.py ./$(TARGET) --legacy
	python3 tests/test_umi_quality.py ./$(TARGET)
	python3 tests/test_soft_guides.py ./$(TARGET)

tests/test_feature_packed: tests/test_feature_packed.c feature_packed.o ../feature_packed.h
	$(CC) $(CFLAGS) -o $@ $< feature_packed.o

tests/mex_reader_harness: tests/mex_reader_harness.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c $< -o $@.o
	$(CXX) -o $@ $@.o -Wl,--wrap=scrna_emptydrops_run $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

.PHONY: test-feature-packed
test-feature-packed: tests/test_feature_packed
	./tests/test_feature_packed

test: test-fastq-discovery test-umi-neighbors test-feature-packed

PF_BGZF_TEST = ../../../tests/pf_bgzf_harness
$(PF_BGZF_TEST): ../../../tests/pf_bgzf_harness.cpp $(LIB_TARGET) $(LIBSCRNA)
	$(CXX) $(BGZF_CXXFLAGS) $< $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS) -o $@

.PHONY: all clean lib lib-integrated tools test test-adt-mex

all: lib tools

NATIVE_TESTS = $(TEST_PF_COUNTS_TARGET) $(TEST_MEX_WRITER_TARGET) $(TEST_MEX_PARITY_TARGET) $(TEST_BARCODE_FILTER_TARGET) $(TEST_OFFSET_DETECTION_TARGET) $(TEST_ANCHOR_PATTERN_TARGET) $(TEST_FILTERED_NAMESPACE_TARGET) $(TEST_PF_API_ISOLATION_TARGET) $(TEST_PREHASH_AMBIGUITY_TARGET) $(TEST_UNION_WHITELIST_TARGET) $(TEST_PREHASH_MEMORY_TARGET) $(TEST_FEATURE_DUPLICATES_TARGET) $(TEST_ZERO_N_FALLBACK_TARGET) $(TEST_FASTQ_PAIRING_TARGET)

$(TEST_PRIOR_STREAM): tests/test_barcode_prior_stream.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c $< -o $@.o
	$(CXX) -o $@ $@.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

.PHONY: test-native
test-native: $(NATIVE_TESTS) $(TEST_API_TARGET) $(TEST_PRIOR_STREAM) $(TARGET)
	@set -e; for program in $(NATIVE_TESTS); do echo "Running $$program"; ./$$program; done
	python3 tests/test_barcode_rescue.py ./$(TARGET) ./$(TEST_API_TARGET)
	python3 tests/test_barcode_prior.py ./$(TARGET) ./$(TEST_PRIOR_STREAM)

test: test-native test-regression

lib: $(LIB_TARGET)

# STAR already links BgzfRangeReader.o and BgzfBlockReader.o directly. Keep a
# separate archive for the integrated link so portable builds do not define
# those symbols twice; standalone process_features tools use the full archive.
lib-integrated: $(INTEGRATED_LIB_TARGET)

tools: $(TARGET) $(DEMUX_TARGET) $(DEMUX_BAM_TARGET) $(CALL_FEATURES_TARGET)

# Build libscrna first
$(LIBSCRNA):
	$(MAKE) -C $(LIBSCRNA_DIR) lib

$(CORE_OBJS) main.o: include/common.h include/pf_api.h include/pf_bgzf_input.h

# call_features uses only htslib's header-only numerical helpers. Resolve them
# from STAR's bundled HTSlib without changing the SAM API headers used by the
# standalone demux_bam tool.
call_features.o: include/call_features.h ../../legacy/source/MexReader.h
call_features.o: CFLAGS += -I$(LEGACY_HTSLIB_INC)

$(LIB_TARGET): $(CORE_OBJS)
	$(AR) rcs $@ $^

$(INTEGRATED_LIB_TARGET): $(INTEGRATED_CORE_OBJS)
	$(AR) rcs $@ $^

$(TARGET): main.o $(LIB_TARGET) $(LIBSCRNA)
	$(CXX) -o $@ main.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

$(DEMUX_TARGET): $(DEMUX_OBJS)
	$(CC) -o $@ $^ $(LDFLAGS)

$(DEMUX_BAM_TARGET): $(DEMUX_BAM_OBJS)
	$(CC) -o $@ $^ $(LDFLAGS)

$(CALL_FEATURES_TARGET): call_features_main.o $(LIB_TARGET) $(LIBSCRNA)
	$(CXX) -o $@ call_features_main.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# plot_histogram.o is needed by assignBarcodes but not in core lib
plot_histogram.o: plot_histogram.c
	$(CC) $(CFLAGS) -MMD -MP -c $< -o $@

# Fixed arithmetic for the seeded guide fit, including combined host builds.
pf_guide_fit.o: src/pf_guide_fit.cpp include/pf_guide_fit.h
	$(filter-out -march=native -ffast-math -Ofast,$(CXX) $(CFLAGS)) -std=c++17 -pthread -fno-fast-math -ffp-contract=off -MMD -MP -c $< -o $@

pf_bgzf_input.o: src/pf_bgzf_input.cpp include/pf_bgzf_input.h $(BGZF_SOURCE)/input/BgzfRangeReader.h
	$(CXX) $(BGZF_CXXFLAGS) -MMD -MP -c $< -o $@

pf_Bgzf%.o: $(BGZF_SOURCE)/input/Bgzf%.cpp $(BGZF_SOURCE)/input/BgzfRangeReader.h $(BGZF_SOURCE)/input/BgzfBlockReader.h
	$(CXX) $(BGZF_CXXFLAGS) -MMD -MP -c $< -o $@

# The implicit rule will now use VPATH to find the .c files in src/
%.o: %.c
	$(CC) $(CFLAGS) -MMD -MP -c $< -o $@

$(TEST_API_TARGET): tests/test_pf_api.c $(LIB_TARGET) $(LIBSCRNA)
	$(CXX) $(CFLAGS) -o $@ $< $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

$(TEST_CATATAC_SPLIT_TARGET): tests/test_catatac_split_read.c $(LIB_TARGET) $(LIBSCRNA)
	$(CXX) $(CFLAGS) -o $@ $< $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

$(TEST_FEATURE_DUPLICATES_TARGET): tests/test_feature_duplicate_names.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c tests/test_feature_duplicate_names.c -o tests/test_feature_duplicate_names.o
	$(CXX) -o $@ tests/test_feature_duplicate_names.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

$(TEST_ZERO_N_FALLBACK_TARGET): tests/test_zero_n_fallback.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c $< -o tests/test_zero_n_fallback.o
	$(CXX) -o $@ tests/test_zero_n_fallback.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

$(TEST_FASTQ_PAIRING_TARGET): tests/test_fastq_pairing.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c $< -o tests/test_fastq_pairing.o
	$(CXX) -o $@ tests/test_fastq_pairing.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# Note: test_pf_counts.c is pure C, compile with gcc then link with g++ for libscrna
$(TEST_PF_COUNTS_TARGET): tests/test_pf_counts.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c tests/test_pf_counts.c -o tests/test_pf_counts.o
	$(CXX) -o $@ tests/test_pf_counts.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# Note: test_mex_writer.c is pure C, compile with gcc then link with g++ for libscrna
$(TEST_MEX_WRITER_TARGET): tests/test_mex_writer.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c tests/test_mex_writer.c -o tests/test_mex_writer.o
	$(CXX) -o $@ tests/test_mex_writer.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# Parity test: compares mex_write_all() output vs printFeatureCounts() output
$(TEST_MEX_PARITY_TARGET): tests/test_mex_writer_parity.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c tests/test_mex_writer_parity.c -o tests/test_mex_writer_parity.o
	$(CXX) -o $@ tests/test_mex_writer_parity.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# Barcode filter test: tests emptydrops_bridge and barcode_filter modules
$(TEST_BARCODE_FILTER_TARGET): tests/test_barcode_filter.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c tests/test_barcode_filter.c -o tests/test_barcode_filter.o
	$(CXX) -o $@ tests/test_barcode_filter.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# Offset detection test: tests pf_api offset auto-detection and conflict handling
$(TEST_OFFSET_DETECTION_TARGET): tests/test_offset_detection.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c tests/test_offset_detection.c -o tests/test_offset_detection.o
	$(CXX) -o $@ tests/test_offset_detection.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# Anchor pattern test: validates prefix/suffix anchor support, including (BC)-at-0
$(TEST_ANCHOR_PATTERN_TARGET): tests/test_anchor_pattern_matching.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c tests/test_anchor_pattern_matching.c -o tests/test_anchor_pattern_matching.o
	$(CXX) -o $@ tests/test_anchor_pattern_matching.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# Filtered-barcode namespace lookup test
$(TEST_FILTERED_NAMESPACE_TARGET): tests/test_filtered_barcode_namespace.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c tests/test_filtered_barcode_namespace.c -o tests/test_filtered_barcode_namespace.o
	$(CXX) -o $@ tests/test_filtered_barcode_namespace.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# pf_api context/global-state isolation smoke test
$(TEST_PF_API_ISOLATION_TARGET): tests/test_pf_api_context_isolation.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c tests/test_pf_api_context_isolation.c -o tests/test_pf_api_context_isolation.o
	$(CXX) -o $@ tests/test_pf_api_context_isolation.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# Prehash ambiguity bookkeeping regression test
$(TEST_PREHASH_AMBIGUITY_TARGET): tests/test_prehash_ambiguity.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c tests/test_prehash_ambiguity.c -o tests/test_prehash_ambiguity.o
	$(CXX) -o $@ tests/test_prehash_ambiguity.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# Union whitelist expansion test
$(TEST_UNION_WHITELIST_TARGET): tests/test_union_whitelist.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c tests/test_union_whitelist.c -o tests/test_union_whitelist.o
	$(CXX) -o $@ tests/test_union_whitelist.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# Prehash memory safety test
$(TEST_PREHASH_MEMORY_TARGET): tests/test_prehash_memory_safety.c $(LIB_TARGET) $(LIBSCRNA)
	$(CC) $(CFLAGS) -c tests/test_prehash_memory_safety.c -o tests/test_prehash_memory_safety.o
	$(CXX) -o $@ tests/test_prehash_memory_safety.o $(LIB_TARGET) $(LIBSCRNA) $(LDFLAGS)

# Regression test: compares assignBarcodes output against saved baseline
.PHONY: test-regression
test-regression: $(TARGET)
	@echo "Running assignBarcodes regression test..."
	@./tests/test_assignbarcodes_regression.sh

test-adt-mex: $(TARGET)
	@chmod +x tests/test_adt_mex.sh
	@./tests/test_adt_mex.sh

test-hash-demux-mex: $(TARGET)
	@chmod +x tests/test_hash_demux_mex.sh
	@./tests/test_hash_demux_mex.sh

-include $(wildcard *.d)

clean:
	rm -f *.d $(TEST_PRIOR_STREAM) tests/test_feature_packed tests/mex_reader_harness
	rm -f $(TEST_FASTQ_DISCOVERY_TARGET)
	rm -f $(TEST_ZERO_N_FALLBACK_TARGET)
	rm -f *.o $(TARGET) $(DEMUX_TARGET) $(DEMUX_BAM_TARGET) $(CALL_FEATURES_TARGET) $(LIB_TARGET) $(INTEGRATED_LIB_TARGET) $(TEST_API_TARGET) $(TEST_PF_COUNTS_TARGET) $(TEST_MEX_WRITER_TARGET) $(TEST_MEX_PARITY_TARGET) $(TEST_BARCODE_FILTER_TARGET) $(TEST_OFFSET_DETECTION_TARGET) $(TEST_ANCHOR_PATTERN_TARGET) $(TEST_FILTERED_NAMESPACE_TARGET) $(TEST_PF_API_ISOLATION_TARGET) $(TEST_PREHASH_AMBIGUITY_TARGET) $(TEST_UNION_WHITELIST_TARGET) $(TEST_PREHASH_MEMORY_TARGET) $(TEST_CATATAC_SPLIT_TARGET) $(TEST_FEATURE_DUPLICATES_TARGET) $(TEST_FASTQ_PAIRING_TARGET) tests/*.o $(PF_BGZF_TEST)
