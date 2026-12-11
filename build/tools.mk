.PHONY: tools tools-clean vbem-tools yremove-tools feature-barcodes-tools process-features-tools process-features-lib star-feature-call
.PHONY: vbem-compute-expected-gc vbem-sample-fld vbem-compute-gc-bias vbem-em-quant vbem-transcriptvb-finalize release-companion-tools
.PHONY: vbem-ec-filter-test vbem-tximport-compat vbem-trimvalidate

# Default tool composition is selected in top-level Makefile.
# process_features is the canonical feature stack; keep feature-barcodes-tools
# as a compatibility alias that points to the same binaries.
tools: flex-tools slam-tools vbem-tools yremove-tools process-features-tools star-feature-call splitseq-guide-counts pipseq-guide-counts

vbem-tools: vbem-compute-expected-gc vbem-sample-fld vbem-compute-gc-bias vbem-em-quant vbem-ec-filter-test vbem-tximport-compat vbem-trimvalidate vbem-transcriptvb-finalize

vbem-compute-expected-gc:
	$(MAKE) -C $(VBEM_DIR)/tools/compute_expected_gc

vbem-sample-fld:
	$(MAKE) -C $(VBEM_DIR)/tools/sample_fld

vbem-compute-gc-bias:
	$(MAKE) -C $(VBEM_DIR)/tools/compute_gc_bias

vbem-em-quant:
	$(MAKE) -C $(VBEM_DIR)/tools/em_quant

vbem-ec-filter-test:
	$(MAKE) -C $(VBEM_DIR)/tools/ec_filter_test

vbem-tximport-compat:
	$(MAKE) -C $(VBEM_DIR)/tools/tximport_compat

vbem-trimvalidate:
	$(MAKE) -C $(VBEM_DIR)/tools/trimvalidate

vbem-transcriptvb-finalize: trim-qc-tools
	$(MAKE) -C $(LEGACY_SRC_DIR) transcriptvb-finalize

# Packaging builds the portable STAR binary first, then calls this target in a
# separate top-level make. Keeping all legacy-source companion executables in
# one submake prevents parallel dependency/configuration races in that tree.
release-companion-tools:
	$(MAKE) -C $(LEGACY_SRC_DIR) release-transcriptvb-finalize release-trim-qc-fastq release-trim-qc-merge

yremove-tools:
	$(MAKE) -C $(YREMOVE_FASTQ_DIR)/tools/remove_y_reads

feature-barcodes-tools:
	@echo "feature-barcodes-tools is a compatibility alias for process-features-tools"
	$(MAKE) -C $(PROCESS_FEATURES_DIR) tools

process-features-tools:
	$(MAKE) -C $(PROCESS_FEATURES_DIR) tools

process-features-lib:
	$(MAKE) -C $(PROCESS_FEATURES_DIR) lib

star-feature-call:
	$(MAKE) -C $(LEGACY_SRC_DIR) star_feature_call

tools-clean:
	$(RM) $(CORE_DIR)/features/splitseq_guides/splitseq_guide_counts
	$(RM) $(CORE_DIR)/features/pipseq_guides/pipseq_guide_counts
	$(MAKE) -C $(VBEM_DIR)/tools/compute_expected_gc clean
	$(MAKE) -C $(VBEM_DIR)/tools/sample_fld clean
	$(MAKE) -C $(VBEM_DIR)/tools/compute_gc_bias clean
	$(MAKE) -C $(VBEM_DIR)/tools/em_quant clean
	$(MAKE) -C $(VBEM_DIR)/tools/ec_filter_test clean
	$(MAKE) -C $(VBEM_DIR)/tools/tximport_compat clean
	$(MAKE) -C $(VBEM_DIR)/tools/trimvalidate clean
	$(MAKE) -C $(SLAM_DIR)/tools/slam_requant clean
	$(MAKE) -C $(SLAM_DIR)/tools/pileup_snp clean
	$(MAKE) -C $(FLEX_DIR)/tools/flexfilter clean
	$(MAKE) -C $(FLEX_DIR)/tools/molecule_first_resolver clean
	$(MAKE) -C $(YREMOVE_FASTQ_DIR)/tools/remove_y_reads clean
	$(MAKE) -C $(FEATURE_BARCODES_DIR) clean
	$(MAKE) -C $(PROCESS_FEATURES_DIR) clean

.PHONY: splitseq-guide-counts
splitseq-guide-counts: $(CORE_DIR)/features/splitseq_guides/splitseq_guide_counts

$(CORE_DIR)/features/splitseq_guides/splitseq_guide_counts: $(CORE_DIR)/features/splitseq_guides/count.cpp $(LEGACY_SRC_DIR)/SplitSeq.cpp $(addprefix $(LEGACY_SRC_DIR)/,SplitSeq.h BarcodeEditDistance.h BarcodeAlignmentLikelihood.h)
	$(CXX) $(CPPFLAGS) -O3 $(CXXFLAGS) -std=c++17 -I$(LEGACY_SRC_DIR) $(filter %.cpp,$^) $(LDFLAGS) -lz -o $@

.PHONY: pipseq-guide-counts
pipseq-guide-counts: $(CORE_DIR)/features/pipseq_guides/pipseq_guide_counts

$(CORE_DIR)/features/pipseq_guides/pipseq_guide_counts: $(CORE_DIR)/features/pipseq_guides/count.cpp $(LEGACY_SRC_DIR)/PipSeq.cpp $(LEGACY_SRC_DIR)/PipSeq.h
	$(CXX) $(CPPFLAGS) -O3 $(CXXFLAGS) -std=c++17 -I$(LEGACY_SRC_DIR) $(filter %.cpp,$^) $(LDFLAGS) -lz -o $@
