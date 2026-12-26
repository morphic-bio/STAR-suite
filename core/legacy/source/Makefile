# user may define the whole sets of flags
# LDFLAGS
# CPPFLAGS
# CXXFLAGS
# CFLAGS

# or these user-set flags that will be added to standard flags
LDFLAGSextra ?=
CXXFLAGSextra ?=

# user may define the compiler
CXX ?= g++

# Repo layout (STAR-suite)
ROOT_DIR := $(abspath ../../..)
FLEX_DIR := $(ROOT_DIR)/flex
SLAM_DIR := $(ROOT_DIR)/slam
VBEM_DIR := $(ROOT_DIR)/core/features/vbem
YREMOVE_FASTQ_DIR := $(ROOT_DIR)/core/features/yremove_fastq
BAMSORT_DIR := $(ROOT_DIR)/core/features/bamsort
PROCESS_FEATURES_DIR := $(ROOT_DIR)/core/features/process_features

FLEX_SRC_DIR := $(FLEX_DIR)/source
SLAM_SRC_DIR := $(SLAM_DIR)/source
SLAM_LIBEM_DIR := $(SLAM_SRC_DIR)/libem
VBEM_SRC_DIR := $(VBEM_DIR)/source
BAMSORT_SRC_DIR := $(BAMSORT_DIR)/source

LIBFLEX_DIR := $(FLEX_SRC_DIR)/libflex
LIBTRIM_DIR := $(VBEM_SRC_DIR)/libtrim
LIBEM_DIR := $(VBEM_SRC_DIR)/libem

FLEXFILTER_DIR := $(FLEX_DIR)/tools/flexfilter
REMOVE_Y_READS_DIR := $(YREMOVE_FASTQ_DIR)/tools/remove_y_reads
TRIMVALIDATE_DIR := $(VBEM_DIR)/tools/trimvalidate
COMPUTE_EXPECTED_GC_DIR := $(VBEM_DIR)/tools/compute_expected_gc

LIBFLEX_LIB := $(LIBFLEX_DIR)/libflex.a
LIBTRIM_LIB := $(LIBTRIM_DIR)/libtrim.a
LIBEM_LIB := $(LIBEM_DIR)/libem.a
COMPUTE_EXPECTED_GC_BIN := $(COMPUTE_EXPECTED_GC_DIR)/compute_expected_gc
PROCESS_FEATURES_DIR := $(ROOT_DIR)/core/features/process_features
PROCESS_FEATURES_LIB := $(PROCESS_FEATURES_DIR)/libprocess_features.a
PROCESS_FEATURES_INTEGRATED_LIB := $(PROCESS_FEATURES_DIR)/libprocess_features_integrated.a
LIBSCRNA_DIR := $(ROOT_DIR)/core/features/libscrna
LIBSCRNA_INC := $(LIBSCRNA_DIR)/include
LIBSCRNA_LIB := $(LIBSCRNA_DIR)/libscrna.a

# HTSlib selection.
#   HTSLIB=bundled  (default) compile and link STAR's vendored HTSlib.
#   HTSLIB=external compile against and link an installed HTSlib found with
#                   pkg-config (override with HTSLIB_CFLAGS / HTSLIB_LIBS).
# A host program that links libstar_suite.a together with other libraries
# built against an installed HTSlib should use HTSLIB=external so that one
# HTSlib ABI is used throughout the executable.
HTSLIB ?= bundled
PKG_CONFIG ?= pkg-config
HTSLIB_CFLAGS ?= $(shell $(PKG_CONFIG) --cflags htslib 2>/dev/null)
HTSLIB_LIBS ?= $(shell $(PKG_CONFIG) --libs htslib 2>/dev/null || printf '%s' '-lhts')
HTSLIB_DEP_STAMP := .depend.htslib_$(HTSLIB)

# Bulk transcript quantification (--quantMode TranscriptVB).
#   TRANSCRIPTVB=yes (default) build it.
#   TRANSCRIPTVB=no  leave it out of the programs and of libstar_suite.a; a run
#                    that asks for it stops during the parameter checks. Of libem,
#                    only the SLAM SNP model (slam_snp_em.o) is built in.
TRANSCRIPTVB ?= yes
TRANSCRIPTVB_STAMP := .transcriptvb_$(TRANSCRIPTVB)
ifeq ($(TRANSCRIPTVB),yes)
TRANSCRIPTVB_OBJECTS := TranscriptQuantEC.o TranscriptVBSidecar.o LibFormatDetection.o TranscriptQuantOutput.o
TRANSCRIPTVB_DEPS := libem compute_expected_gc
TRANSCRIPTVB_LIBS = $(LIBEM_LIB)
else ifeq ($(TRANSCRIPTVB),no)
TRANSCRIPTVB_OBJECTS := slam_snp_em.o
TRANSCRIPTVB_DEPS :=
TRANSCRIPTVB_LIBS :=
else
$(error TRANSCRIPTVB must be 'yes' or 'no', got '$(TRANSCRIPTVB)')
endif

ifeq ($(HTSLIB),bundled)
STAR_HTSLIB_CXXFLAGS := -DSTAR_EXTERNAL_HTSLIB=0
STAR_HTSLIB_INC := -Ihtslib
STAR_HTSLIB_LINK := -Lhtslib -Bstatic -lhts -Bdynamic
STAR_HTSLIB_DEPS := htslib/libhts.a
STAR_BUILD_CHECK :=
else ifeq ($(HTSLIB),external)
STAR_HTSLIB_CXXFLAGS := -DSTAR_EXTERNAL_HTSLIB=1
STAR_HTSLIB_INC := $(HTSLIB_CFLAGS)
STAR_HTSLIB_LINK := $(HTSLIB_LIBS)
STAR_HTSLIB_DEPS :=
STAR_BUILD_CHECK := check-external-htslib
else
$(error HTSLIB must be 'bundled' or 'external', got '$(HTSLIB)')
endif

SRC_CPP_ROOT := $(wildcard *.cpp)

VPATH := $(FLEX_SRC_DIR) $(SLAM_SRC_DIR) $(SLAM_LIBEM_DIR) $(VBEM_SRC_DIR) $(BAMSORT_SRC_DIR)

# pre-defined flags
LDFLAGS_shared := -pthread $(STAR_HTSLIB_LINK) -lz -lssl -lcrypto -ldl
# "Static" build follows upstream STAR behavior: link STAR objects and vendored
# htslib statically while keeping system libs dynamic for broad compatibility.
LIBGOMP_STATIC := $(shell $(CXX) -print-file-name=libgomp.a 2>/dev/null)
ifeq ($(notdir $(LIBGOMP_STATIC)),libgomp.a)
LDFLAGS_static_gomp := $(LIBGOMP_STATIC)
else
LDFLAGS_static_gomp := -lgomp
endif
LDFLAGS_static := -static-libgcc -static-libstdc++ -pthread $(STAR_HTSLIB_LINK) $(LDFLAGS_static_gomp) -Bdynamic -lz -lbz2 -llzma -lcurl -lssl -lcrypto -ldl
LDFLAGS_Mac :=-pthread -lz htslib/libhts.a
LDFLAGS_Mac_static :=-pthread -lz -static-libgcc htslib/libhts.a
LDFLAGS_gdb := $(LDFLAGS_shared)
GLIB_LIBS_SHARED := $(shell pkg-config --libs glib-2.0 2>/dev/null || echo "")
GLIB_LIBS_STATIC := $(shell pkg-config --static --libs glib-2.0 2>/dev/null || pkg-config --libs glib-2.0 2>/dev/null || echo "")

DATE_FMT = --iso-8601=seconds
ifdef SOURCE_DATE_EPOCH
    BUILD_DATE ?= $(shell date -u -d "@$(SOURCE_DATE_EPOCH)" "$(DATE_FMT)" 2>/dev/null || date -u -r "$(SOURCE_DATE_EPOCH)" "$(DATE_FMT)" 2>/dev/null || date -u "$(DATE_FMT)")
else
    BUILD_DATE ?= $(shell date "$(DATE_FMT)")
endif

BUILD_PLACE ?= $(HOSTNAME):$(shell pwd)

COMPTIMEPLACE := -D'COMPILATION_TIME_PLACE="$(BUILD_DATE) $(BUILD_PLACE)"'


STAR_SUITE_SOURCE_REVISION_VALUE := $(strip $(STAR_SUITE_COMMIT_SHA))
ifneq ($(STAR_SUITE_SOURCE_REVISION_VALUE),)
    STAR_SUITE_COMMIT_SHA_VALID := $(shell printf '%s\n' '$(STAR_SUITE_SOURCE_REVISION_VALUE)' | grep -Eq '^[[:xdigit:]]{40}$$' && printf '%s' yes)
    ifneq ($(STAR_SUITE_COMMIT_SHA_VALID),yes)
        $(error STAR_SUITE_COMMIT_SHA must be an exact 40-character hexadecimal commit SHA)
    endif
endif
ifeq ($(STAR_SUITE_SOURCE_REVISION_VALUE),)
    STAR_SUITE_SOURCE_REVISION_VALUE := $(strip $(shell git rev-parse HEAD 2>/dev/null))
    ifneq ($(STAR_SUITE_SOURCE_REVISION_VALUE),)
        GIT_TRACKED_DIRTY := $(shell git diff-index --quiet HEAD -- 2>/dev/null || printf '%s' -dirty)
        STAR_SUITE_SOURCE_REVISION_VALUE := $(STAR_SUITE_SOURCE_REVISION_VALUE)$(GIT_TRACKED_DIRTY)
    endif
endif
ifeq ($(STAR_SUITE_SOURCE_REVISION_VALUE),)
    STAR_SUITE_SOURCE_REVISION_VALUE := unversioned-source
endif
STAR_SUITE_SOURCE_REVISION := -D'STAR_SUITE_SOURCE_REVISION="$(STAR_SUITE_SOURCE_REVISION_VALUE)"'

GIT_CHECK := $(shell git status 1> /dev/null 2> /dev/null && echo 0)
ifneq ($(strip $(STAR_SUITE_COMMIT_SHA)),)
    GIT_BRANCH_COMMIT_DIFF := release commit $(STAR_SUITE_COMMIT_SHA)
else
ifeq ($(GIT_CHECK),0)
	GIT_DIFF := $(shell git diff --name-only | tr '\n' ' ')
    GIT_BRANCH_COMMIT_DIFF := $(shell git status | head -n 1) ; \
                                                    $(shell git log | head -n 1) ; \
                                                    diff files: $(GIT_DIFF)
endif
endif
ifeq ($(strip $(GIT_BRANCH_COMMIT_DIFF)),)
    GIT_BRANCH_COMMIT_DIFF := source revision $(STAR_SUITE_SOURCE_REVISION_VALUE)
endif
GIT_BRANCH_COMMIT_DIFF := -D'GIT_BRANCH_COMMIT_DIFF="$(GIT_BRANCH_COMMIT_DIFF)"'

# Defaults, can be overridden by make arguments or environment
CXXFLAGS ?= -pipe -Wall -Wextra
CFLAGS ?= -pipe -Wall -Wextra -O3
CXX_TARGET_MACHINE ?= $(shell $(CXX) -dumpmachine 2>/dev/null)
ifneq ($(filter x86_64% amd64%,$(CXX_TARGET_MACHINE)),)
CXXFLAGS_SIMD ?= -mavx2
else
CXXFLAGS_SIMD ?=
endif

# Unconditionally set essential flags and optimization options
# Packed ReadInfo is the only supported path (legacy removed)
# Include flex (klib/libflex), vbem (libtrim/libem), slam, and process_features headers
# Include current directory for IncludeDefine.h and other source headers
PROCESS_FEATURES_INC := $(ROOT_DIR)/core/features/process_features/include
CXXFLAGS_common := -std=c++11 -fopenmp -I. $(STAR_HTSLIB_INC) -I$(FLEX_SRC_DIR) -I$(LIBFLEX_DIR) -I$(LIBSCRNA_INC) -I$(VBEM_SRC_DIR) -I$(LIBEM_DIR) -I$(SLAM_SRC_DIR) -I$(BAMSORT_SRC_DIR) -I$(PROCESS_FEATURES_INC) $(STAR_HTSLIB_CXXFLAGS) $(COMPTIMEPLACE) $(GIT_BRANCH_COMMIT_DIFF) $(STAR_SUITE_SOURCE_REVISION)
ifeq ($(TRANSCRIPTVB),no)
CXXFLAGS_common += -DSTAR_SUITE_NO_TRANSCRIPTVB
endif
CXXFLAGS_main := -O3 $(CXXFLAGS_common)
CXXFLAGS_gdb := -O0 -g3 $(CXXFLAGS_common)

.PHONY: print-simd-config
print-simd-config:
	@printf 'target_machine=%s\n' '$(CXX_TARGET_MACHINE)'
	@printf 'simd_flags=%s\n' '$(CXXFLAGS_SIMD)'

# AddressSanitizer flags (enabled with ASAN=1)
ifdef ASAN
CFLAGS   += -fsanitize=address -fno-omit-frame-pointer -O1
CXXFLAGS += -fsanitize=address -fno-omit-frame-pointer -O1
LDFLAGS  += -fsanitize=address
endif

# CB/UB Parity validation (enabled with DEBUG_CB_UB_PARITY=1)
ifdef DEBUG_CB_UB_PARITY
CXXFLAGSextra += -DDEBUG_CB_UB_PARITY
endif

##########################################################################################################
OBJECTS = Genome_alignExcludeRegions.o systemFunctions.o SoloMemoryProfile.o CountingSinkStress.o funPrimaryAlignMark.o \
	SoloFeature_loadRawMatrix.o SoloFeature_emptyDrops_CR.o SoloFeature_emptyDrops_libscrna.o soloInputFeatureUMI.o SoloFeature_countSmartSeq.o SoloFeature_redistributeReadsByCB.o \
	SoloFeature_quantTranscript.o SoloFeature_sumThreads.o SoloFeature_countVelocyto.o SoloFeature_countVelocytoBridge.o SoloFeature_countCBgeneUMI.o \
	SoloFeature_collapseUMI_Graph.o SoloFeature_collapseUMIall.o SoloFeature_collapseUMI_fromHash.o SoloFeature_collapseUMI_fromBuckets.o SoloFeature_collapseUMI_fromBridgeHash.o SoloFeature_bridgeHashSnapshot.o SoloFeature_umiCorrection.o SoloFeature_materializeFromHash.o SoloFeature_metricsOutput.o SoloFeature_writeMexFromInlineHashDedup.o SoloFeature_flexfilter.o SoloFeature_addBAMtags.o SoloFeature_writeTagTable.o \
	SoloHDMoleculeWriter.o SpatialFeatureSidecar.o SpatialR1FastqTap.o SpatialGex.o SpatialGexSpill.o SpatialGexDownstreamSpool.o SpatialGexPipeline.o SpatialR1Decoder.o MultiGeneUmiCr.o CrMultimapRescuePolicy.o \
	MexWriter.o MexWriterUtil.o FlexDecisionSidecar.o \
	UMICorrector.o \
	ParametersClip_initialize.o ClipMate_clip.o ClipCR4.o opal/opal.o ClipMate_clipChunk.o ClipMate_initialize.o \
	Transcriptome_classifyAlign.o Transcriptome_geneFullAlignOverlap_ExonOverIntron.o Transcriptome_alignExonOverlap.cpp \
	SoloFeature_cellFiltering.o \
	SoloFeature_statsOutput.o bamSortByCoordinate.o SamtoolsSorter.o SoloBarcode.o \
	ParametersSolo.o FlexProbeHalfIndex.o FlexHashCacheStorage.o FlexProbePairKhash.o FlexHashScreen.o FlexHashCacheGenerate.o FlexPipeline.o SoloRead.o SoloRead_record.o \
	SoloReadBarcode.o SoloReadBarcode_getCBandUMI.o SoloBarcode_extractBarcode.o \
	SoloReadFeature.o SoloReadFeature_record.o SoloReadFeature_record_base.o flex/SoloReadFeature_record_flex.o SoloReadFeature_inputRecords.o \
	Solo.o PipSeq.o ParametersSoloPipseq.o SoloFeature_countPipseq.o SplitSeq.o ParametersSoloSplitseq.o ParametersSolo_assayParameter.o SoloReadBarcode_segmentedAssays.o SoloFeature.o SoloFeature_outputResults.o SoloFeature_processRecords.o SoloFeature_prepareReadInfoOnly.o SoloReadInfoLoader.o SoloReadInfoSink.o \
	PackedReadInfo.o InlineCBCorrection.o solo/CbCorrector.o solo/CbBayesianResolver.o GeneResolver.o \
	ReadAlign_transformGenome.o Genome_transformGenome.o Transcript_convertGenomeCigar.o \
	twoPassRunPass1.o samHeaders.o Genome_genomeLoad.o Genome_genomeOutLoad.o Transcript_transformGenome.o ReadAlign_outputSpliceGraphSAM.o \
	ReadAlign_mapOneReadSpliceGraph.o SpliceGraph.o SpliceGraph_swScoreSpliced.o SpliceGraph_swTraceBack.o \
	SpliceGraph_findSuperTr.o sjAlignSplit.o \
	GTF.o GTF_transcriptGeneSJ.o GTF_superTranscript.o SuperTranscriptome.o TranscriptomeFasta.o \
	ReadAlign_outputAlignments.o ReadAlign_resolveAmbiguousCBs.o ReadAlign_slamQuant.o \
		ReadAlign.o STARmain.o STAR.o StarHost.o $(TRANSCRIPTVB_OBJECTS) SlamQuant.o SlamSolver.o slam_vb_overdisp.o SlamCompat.o SlamVarianceAnalysis.o SlamReadBuffer.o SlamDump.o SlamQcOutput.o TrimQc.o TrimQcOutput.o TrimQcShard.o SnpMaskBuild.o \
	SharedMemory.o PackedArray.o SuffixArrayFuns.o Parameters.o Parameters_samAttributes.o InOutStreams.o SequenceFuns.o Genome.o ParametersGenome.o Stats.o \
	Transcript.o Transcript_alignScore.o Transcript_generateCigarP.o Chain.o \
	Transcript_variationAdjust.o Variation.o ReadAlign_waspMap.o \
	ReadAlign_storeAligns.o ReadAlign_stitchPieces.o ReadAlign_multMapSelect.o ReadAlign_mapOneRead.o readLoad.o \
	ReadAlign_loadCbqReadView.o CbqStarAdapter.o BgzfStarAdapter.o CbqWriter.o CbqYNoYWriter.o \
	ReadAlignChunk.o ReadAlignChunk_processChunks.o ReadAlignChunk_mapChunk.o \
	OutSJ.o outputSJ.o blocksOverlap.o ThreadControl.o sysRemoveDir.o \
	ReadAlign_maxMappableLength2strands.o binarySearch2.o\
	ReadAlign_outputTranscriptSAM.o ReadAlign_outputTranscriptSJ.o ReadAlign_outputTranscriptCIGARp.o ReadAlign_calcCIGAR.cpp \
	ReadAlign_createExtendWindowsWithAlign.o ReadAlign_assignAlignToWindow.o ReadAlign_oneRead.o ReadAlign_hashCacheSynth.o \
	ReadAlign_stitchWindowSeeds.o \
	ReadAlign_peOverlapMergeMap.o ReadAlign_mappedFilter.o \
	ParametersChimeric_initialize.o ReadAlign_chimericDetection.o ReadAlign_chimericDetectionOld.o ReadAlign_chimericDetectionOldOutput.o\
	ChimericDetection.o ChimericDetection_chimericDetectionMult.o ReadAlign_chimericDetectionPEmerged.o \
	stitchWindowAligns.o extendAlign.o stitchAlignToTranscript.o \
	ChimericSegment.cpp ChimericAlign.cpp ChimericAlign_chimericJunctionOutput.o ChimericAlign_chimericBAMoutput.o ChimericAlign_chimericStitching.o \
	Genome_genomeGenerate.o genomeParametersWrite.o genomeScanFastaFiles.o genomeSAindex.o \
	Genome_insertSequences.o insertSeqSA.o funCompareUintAndSuffixes.o funCompareUintAndSuffixesMemcmp.o \
	TimeFunctions.o ErrorWarning.o streamFuns.o stringSubstituteAll.o \
	Transcriptome.o Transcriptome_quantAlign.o Transcriptome_geneFullAlignOverlap.o \
	ReadAlign_quantTranscriptome.o Quantifications.o Transcriptome_geneCountsAddAlign.o \
	sjdbLoadFromFiles.o sjdbLoadFromStream.o sjdbPrepare.o sjdbBuildIndex.o sjdbInsertJunctions.o mapThreadsSpawn.o \
	FastxInputModule.o FastxMateReaders.o CbqInputModule.o BgzfBlockReader.o BgzfRangeReader.o CbBucketStore.o \
	Parameters_readFilesInit.o Parameters_openReadsFiles.cpp Parameters_closeReadsFiles.cpp Parameters_batchReset.cpp Parameters_readSAMheader.o \
	bam_cat.o serviceFuns.o GlobalVariables.cpp \
	BAMoutput.o BAMfunctions.o ReadAlign_alignBAM.o BAMbinSortByCoordinate.o signalFromBAM.o bamRemoveDuplicates.o BAMbinSortUnmapped.o \
	ProbeListIndex.o \
	SampleDetector.o \
	SoloBamParsing.o \
	ZGZXTags.o \
	FlexProbeIndex.o \
	CellRangerFormatter.o \
	PfMultiConfig.o PfMultiMexStub.o PfMultiAssign.o PfMultiTableImport.o PfMultiMerge.o PfMultiProcess.o VelocytoMexWriter.o \
	OcmMultiConfig.o OcmMultiMaterialize.o \
	CbUbTagInjector.o

# Unit tests for CR-compat regression components (built as a single binary)
OBJECTS_NO_MAIN := $(filter-out STAR.o STARmain.o,$(OBJECTS))
COMPAT_UNIT_TEST_SRC := $(ROOT_DIR)/tests/compat/test_cr_compat_components.cpp

.PHONY: compat-unit-tests
compat-unit-tests : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
compat-unit-tests : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS) $(shell pkg-config --libs glib-2.0 2>/dev/null || echo "")
compat-unit-tests : Depend.list parametersDefault.xxd $(OBJECTS_NO_MAIN) libflex libtrim libem $(COMPAT_UNIT_TEST_SRC)
	$(CXX) -o compat_unit_tests $(CXXFLAGS) $(COMPAT_UNIT_TEST_SRC) $(OBJECTS_NO_MAIN) $(LIBFLEX_LIB) $(LIBTRIM_LIB) $(LIBEM_LIB) $(LDFLAGS)

OCM_UNIT_TEST_SRC := $(ROOT_DIR)/tests/test_ocm_multi_unit.cpp
.PHONY: ocm-multi-unit-tests
ocm-multi-unit-tests : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
ocm-multi-unit-tests : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS) $(shell pkg-config --libs glib-2.0 2>/dev/null || echo "")
ocm-multi-unit-tests : Depend.list parametersDefault.xxd $(OBJECTS_NO_MAIN) libflex libtrim libem libprocess_features_integrated $(LIBSCRNA_LIB) $(OCM_UNIT_TEST_SRC)
	$(CXX) -o ocm_multi_unit_tests $(CXXFLAGS) $(OCM_UNIT_TEST_SRC) $(OBJECTS_NO_MAIN) $(LIBFLEX_LIB) $(LIBTRIM_LIB) $(LIBEM_LIB) $(PROCESS_FEATURES_INTEGRATED_LIB) $(LIBSCRNA_LIB) $(LDFLAGS)

SLAM_FIT_TEST_SRC := $(ROOT_DIR)/tests/slam/test_slam_fit_reuse.cpp
.PHONY: slam-fit-reuse-tests
slam-fit-reuse-tests : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
slam-fit-reuse-tests : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS) $(shell pkg-config --libs glib-2.0 2>/dev/null || echo "")
slam-fit-reuse-tests : Depend.list parametersDefault.xxd $(OBJECTS_NO_MAIN) libflex libtrim libem libprocess_features_integrated $(LIBSCRNA_LIB) $(SLAM_FIT_TEST_SRC)
	$(CXX) -o slam_fit_reuse_tests $(CXXFLAGS) $(SLAM_FIT_TEST_SRC) $(OBJECTS_NO_MAIN) $(LIBFLEX_LIB) $(LIBTRIM_LIB) $(LIBEM_LIB) $(PROCESS_FEATURES_INTEGRATED_LIB) $(LIBSCRNA_LIB) $(LDFLAGS)

# Standalone sidecar gather parity harness. Links only the sidecar reader and
# libem: no Genome, no suffix array, no STAR index. Demonstrates the gather half
# of the finalizer running without the index the in-STAR finalizer loads and
# frees. See docs/STANDALONE_VBEM_FINALIZER_20260807.md.
SIDECAR_GATHER_PARITY_SRC := $(ROOT_DIR)/tests/transcriptvb/sidecar_gather_parity.cpp
.PHONY: sidecar-gather-parity
sidecar-gather-parity : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
sidecar-gather-parity : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS)
sidecar-gather-parity : TranscriptVBSidecar.o libem $(SIDECAR_GATHER_PARITY_SRC)
	$(CXX) -o sidecar_gather_parity $(CXXFLAGS) $(SIDECAR_GATHER_PARITY_SRC) TranscriptVBSidecar.o $(LIBEM_LIB) $(LDFLAGS)

# Sparse-gate parity: proves restricting VB/EM to transcripts with non-zero EC
# support is exact, by running dense and gated VB over the same merged evidence.
SPARSE_GATE_PARITY_SRC := $(ROOT_DIR)/tests/transcriptvb/sparse_gate_parity.cpp
.PHONY: sparse-gate-parity
sparse-gate-parity : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
sparse-gate-parity : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS)
sparse-gate-parity : TranscriptVBSidecar.o libem $(SPARSE_GATE_PARITY_SRC)
	$(CXX) -o sparse_gate_parity $(CXXFLAGS) $(SPARSE_GATE_PARITY_SRC) TranscriptVBSidecar.o $(LIBEM_LIB) $(LDFLAGS)

# Standalone TranscriptVB shard finalizer: gathers sidecars and writes quant.sf
# without loading the STAR genome index. Links only the sidecar reader and libem.
TRANSCRIPTVB_FINALIZE_SRC := $(ROOT_DIR)/core/features/vbem/tools/transcriptvb_finalize/transcriptvb_finalize.cpp
.PHONY: transcriptvb-finalize
transcriptvb-finalize : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
transcriptvb-finalize : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS)
transcriptvb-finalize : TranscriptVBSidecar.o libem $(TRANSCRIPTVB_FINALIZE_SRC)
	$(CXX) -o transcriptvb_finalize $(CXXFLAGS) $(TRANSCRIPTVB_FINALIZE_SRC) TranscriptVBSidecar.o $(LIBEM_LIB) $(LDFLAGS)

# Release tarballs must not require the build image's OpenMP/C++ runtimes.
# STARstatic already embeds those runtimes; use the same link policy for the
# standalone finalizer shipped beside it.  Filtering -fopenmp from the final
# driver invocation prevents GCC from appending a second, dynamic -lgomp after
# the explicitly linked static libgomp archive.
.PHONY: release-transcriptvb-finalize
release-transcriptvb-finalize : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
release-transcriptvb-finalize : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_static) $(LDFLAGS)
release-transcriptvb-finalize : TranscriptVBSidecar.o libem $(TRANSCRIPTVB_FINALIZE_SRC)
	$(CXX) -o transcriptvb_finalize $(filter-out -fopenmp,$(CXXFLAGS)) $(TRANSCRIPTVB_FINALIZE_SRC) TranscriptVBSidecar.o $(LIBEM_LIB) $(LDFLAGS)


# Dependency scanning must include VPATH-built Flex sources. Without these
# entries, header/layout changes can leave stale Flex/Solo objects linked into
# STAR after an incremental build.
FLEX_DEP_CPP := $(filter-out $(addprefix $(FLEX_SRC_DIR)/,$(notdir $(SRC_CPP_ROOT))),$(wildcard $(FLEX_SRC_DIR)/*.cpp))
SOURCES := $(SRC_CPP_ROOT) $(wildcard input/*.cpp) $(FLEX_DEP_CPP) $(wildcard *.c) $(wildcard flex/*.cpp)

%.o : %.c
	$(CXX) -c $(CPPFLAGS) $(CFLAGS) $<

all: cleanCompileInfo STAR$(SFX)

# Standalone FlexFilter MEX tool (optional, not built by default)
# Requires STAR to be built first (needs libflex.a and MexWriter.o)
.PHONY: flexfilter
flexfilter: STAR$(SFX)
	$(MAKE) -C $(FLEXFILTER_DIR)

# Standalone remove_y_reads FASTQ splitter tool (optional, not built by default)
# Requires htslib to be built first
.PHONY: remove_y_reads
remove_y_reads: htslib/libhts.a
	$(MAKE) -C $(REMOVE_Y_READS_DIR)

# Standalone alignment replay tool for FastQC-like trim-QC output.
.PHONY: trim_qc_merge
trim_qc_merge : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
trim_qc_merge : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS)
trim_qc_merge : htslib/libhts.a TrimQc.o TrimQcOutput.o TrimQcShard.o Stats.o TimeFunctions.o trim_qc_merge.cpp
	$(CXX) -o trim_qc_merge $(CXXFLAGS) trim_qc_merge.cpp TrimQc.o TrimQcOutput.o TrimQcShard.o Stats.o TimeFunctions.o $(LDFLAGS)

.PHONY: release-trim-qc-merge
release-trim-qc-merge : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
release-trim-qc-merge : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_static) $(LDFLAGS)
release-trim-qc-merge : htslib/libhts.a TrimQc.o TrimQcOutput.o TrimQcShard.o Stats.o TimeFunctions.o trim_qc_merge.cpp
	$(CXX) -o trim_qc_merge $(filter-out -fopenmp,$(CXXFLAGS)) trim_qc_merge.cpp TrimQc.o TrimQcOutput.o TrimQcShard.o Stats.o TimeFunctions.o $(LDFLAGS)

.PHONY: trim_qc_replay
trim_qc_replay : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
trim_qc_replay : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS)
trim_qc_replay : htslib/libhts.a TrimQc.o TrimQcOutput.o Stats.o TimeFunctions.o trim_qc_replay.cpp
	$(CXX) -o trim_qc_replay $(CXXFLAGS) trim_qc_replay.cpp TrimQc.o TrimQcOutput.o Stats.o TimeFunctions.o $(LDFLAGS)

# Standalone FASTQ replay tool for FastQC-like trim-QC output.
.PHONY: trim_qc_fastq
trim_qc_fastq : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
trim_qc_fastq : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS)
trim_qc_fastq : htslib/libhts.a TrimQc.o TrimQcOutput.o TrimQcShard.o Stats.o TimeFunctions.o trim_qc_fastq.cpp
	$(CXX) -o trim_qc_fastq $(CXXFLAGS) trim_qc_fastq.cpp TrimQc.o TrimQcOutput.o TrimQcShard.o Stats.o TimeFunctions.o $(LDFLAGS)

.PHONY: release-trim-qc-fastq
release-trim-qc-fastq : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
release-trim-qc-fastq : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_static) $(LDFLAGS)
release-trim-qc-fastq : htslib/libhts.a TrimQc.o TrimQcOutput.o TrimQcShard.o Stats.o TimeFunctions.o trim_qc_fastq.cpp
	$(CXX) -o trim_qc_fastq $(filter-out -fopenmp,$(CXXFLAGS)) trim_qc_fastq.cpp TrimQc.o TrimQcOutput.o TrimQcShard.o Stats.o TimeFunctions.o $(LDFLAGS)

# Standalone input-contract harness for FASTX module parity/smoke tests.
.PHONY: fastx-input-harness
fastx-input-harness : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
fastx-input-harness : LDFLAGS := $(LDFLAGSextra) -lz -lcrypto
fastx-input-harness : FastxInputModule.o input/fastx_input_harness.cpp
	$(CXX) -o fastx_input_harness $(CXXFLAGS) input/fastx_input_harness.cpp FastxInputModule.o $(LDFLAGS)

# Per-mate reader threads against a copy of the single-threaded chunk fill.
.PHONY: fastx-mate-reader-harness
fastx-mate-reader-harness : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
fastx-mate-reader-harness : LDFLAGS := $(LDFLAGSextra) -lpthread
fastx-mate-reader-harness : FastxMateReaders.o input/fastx_mate_reader_harness.cpp
	$(CXX) -o fastx_mate_reader_harness $(CXXFLAGS) input/fastx_mate_reader_harness.cpp FastxMateReaders.o $(LDFLAGS)

# Standalone BGZF block/range harness for the phased T1-T5 ingest gates.
.PHONY: bgzf-input-harness
bgzf-input-harness : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
bgzf-input-harness : LDFLAGS := $(LDFLAGSextra) -lz -lpthread
bgzf-input-harness : BgzfBlockReader.o BgzfRangeReader.o BgzfStarAdapter.o input/bgzf_input_harness.cpp
	$(CXX) -o bgzf_input_harness $(CXXFLAGS) input/bgzf_input_harness.cpp BgzfBlockReader.o BgzfRangeReader.o BgzfStarAdapter.o $(LDFLAGS)

# Standalone packed-record and RAM/spill bucket harness for B1-B2.
.PHONY: cb-bucket-harness
cb-bucket-harness : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
cb-bucket-harness : LDFLAGS := $(LDFLAGSextra) -lpthread
cb-bucket-harness : CbBucketStore.o input/cb_bucket_harness.cpp
	$(CXX) -o cb_bucket_harness $(CXXFLAGS) input/cb_bucket_harness.cpp CbBucketStore.o $(LDFLAGS)

# Standalone BINSEQ probe harness. This is not production STAR integration; it
# decodes CBQ through bqtools and validates the result through the input contract.
.PHONY: binseq-probe-harness
binseq-probe-harness : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
binseq-probe-harness : LDFLAGS := $(LDFLAGSextra) -lz -lcrypto
binseq-probe-harness : FastxInputModule.o BinseqInputProbeModule.o input/binseq_probe_harness.cpp
	$(CXX) -o binseq_probe_harness $(CXXFLAGS) input/binseq_probe_harness.cpp BinseqInputProbeModule.o FastxInputModule.o $(LDFLAGS)

# Standalone native CBQ reader harness. This is the Phase 6A correctness
# prototype for BINSEQ and does not route CBQ through production STAR mapping.
.PHONY: cbq-reader-harness
cbq-reader-harness : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
cbq-reader-harness : LDFLAGS := $(LDFLAGSextra) -lcrypto -ldl
cbq-reader-harness : CbqInputModule.o input/cbq_reader_harness.cpp
	$(CXX) -o cbq_reader_harness $(CXXFLAGS) input/cbq_reader_harness.cpp CbqInputModule.o $(LDFLAGS)

# Ordered FASTQ/FASTQ.gz to CBQ encoder. This is intentionally sequential at
# the write boundary so CBQ record order matches FASTQ source order.
.PHONY: cbq-ordered-encoder
cbq-ordered-encoder : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
cbq-ordered-encoder : LDFLAGS := $(LDFLAGSextra) -lz -ldl
cbq-ordered-encoder : input/cbq_ordered_encoder.cpp CbqWriter.o
	$(CXX) -o cbq_ordered_encoder $(CXXFLAGS) input/cbq_ordered_encoder.cpp CbqWriter.o $(LDFLAGS)

# Standalone adapter parity harness. It compares the direct CBQ-to-STAR-buffer
# adapter against STAR's current synthetic FASTQ/readLoad input state.
.PHONY: cbq-star-adapter-harness
cbq-star-adapter-harness : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
cbq-star-adapter-harness : LDFLAGS := $(LDFLAGSextra) -ldl
# ClipMate_clip.o calls the PIP trimming functions of PipSeq.o.
cbq-star-adapter-harness : CbqInputModule.o CbqStarAdapter.o SequenceFuns.o ClipMate_clip.o PipSeq.o ClipCR4.o opal/opal.o input/cbq_star_adapter_harness.cpp
	$(CXX) -o cbq_star_adapter_harness $(CXXFLAGS) input/cbq_star_adapter_harness.cpp CbqInputModule.o CbqStarAdapter.o SequenceFuns.o ClipMate_clip.o PipSeq.o ClipCR4.o opal/opal.o $(LDFLAGS)

# Standalone process_features adapter harness. This exercises the native
# in-memory record API without routing CBQ through temporary FASTQ files.
.PHONY: cbq-pf-adapter-harness
cbq-pf-adapter-harness : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
cbq-pf-adapter-harness : LDFLAGS_PF := $(LDFLAGSextra) -L$(PROCESS_FEATURES_DIR) -lprocess_features -L$(LIBSCRNA_DIR) -lscrna $(HTSLIB_LIBS) -lm -lpthread -lz -fopenmp -ldl
cbq-pf-adapter-harness : CbqInputModule.o libprocess_features $(LIBSCRNA_LIB) input/cbq_pf_adapter_harness.cpp
	$(CXX) -o cbq_pf_adapter_harness $(CXXFLAGS) input/cbq_pf_adapter_harness.cpp CbqInputModule.o $(LDFLAGS_PF)

# Standalone star_feature_call tool for perturb-seq processing
# Requires libprocess_features.a to be built first
.PHONY: star_feature_call libprocess_features libprocess_features_integrated
libprocess_features:
	$(MAKE) -C $(PROCESS_FEATURES_DIR) lib

libprocess_features_integrated:
	$(MAKE) -C $(PROCESS_FEATURES_DIR) lib-integrated

star_feature_call: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
star_feature_call: LDFLAGS_PF := -L$(PROCESS_FEATURES_DIR) -lprocess_features -L$(LIBSCRNA_DIR) -lscrna -lm -lpthread -lz -fopenmp -Lhtslib -lhts
star_feature_call: libprocess_features htslib/libhts.a $(LIBSCRNA_LIB)
	$(CXX) $(CXXFLAGS) -o star_feature_call star_feature_call.cpp $(LDFLAGS_PF)

# Convenience target to rebuild only the MEX writer components
.PHONY: MexWriterObjs
MexWriterObjs: MexWriter.o MexWriterUtil.o
.PHONY: test_packed_readinfo
test_packed_readinfo:
	$(CXX) -std=c++11 -I./ -I$(FLEX_SRC_DIR) $(CPPFLAGS) $(CXXFLAGS) ../test/PackedReadInfo_test.cpp $(FLEX_SRC_DIR)/PackedReadInfo.cpp -o ../test/pri_test
	../test/pri_test

.PHONY: test_flex_probe_index
test_flex_probe_index: FlexProbeIndex.o
	$(CXX) -std=c++11 -I./ $(CPPFLAGS) $(CXXFLAGS) ../test/test_flex_probe_index.cpp FlexProbeIndex.o -lssl -lcrypto -o ../test/test_flex_probe_index

.PHONY: test_cellranger_format
test_cellranger_format: CellRangerFormatter.o
	$(CXX) -std=c++11 -I./ $(CPPFLAGS) $(CXXFLAGS) ../test/test_cellranger_format.cpp CellRangerFormatter.o -Lhtslib -lhts -lz -o ../test/test_cellranger_format

.PHONY: test_transcriptome_fasta
test_transcriptome_fasta: TranscriptomeFasta.o Genome.o GTF.o GTF_transcriptGeneSJ.o Parameters.o ParametersGenome.o InOutStreams.o SequenceFuns.o ErrorWarning.o streamFuns.o serviceFuns.o
	$(CXX) -std=c++11 -I./ $(CPPFLAGS) $(CXXFLAGS) ../test/test_transcriptome_fasta.cpp TranscriptomeFasta.o Genome.o GTF.o GTF_transcriptGeneSJ.o Parameters.o ParametersGenome.o InOutStreams.o SequenceFuns.o ErrorWarning.o streamFuns.o serviceFuns.o -Lhtslib -lhts -lz -o ../test/test_transcriptome_fasta

.PHONY: test_cellranger_parity
test_cellranger_parity: test_cellranger_format
	../test/run_cellranger_format_parity.sh

.PHONY: test_cellranger_golden
test_cellranger_golden: test_cellranger_format
	../test/test_cellranger_format \
		../test/fixtures/cellranger_format/test_genome.fa \
		../test/fixtures/cellranger_format/test_genes.gtf \
		/tmp/cpp_genome.fa /tmp/cpp_genes.gtf
	diff ../test/fixtures/cellranger_format/expected_genome.fa /tmp/cpp_genome.fa
	diff ../test/fixtures/cellranger_format/expected_genes.gtf /tmp/cpp_genes.gtf

.PHONY: test_cksum
test_cksum: CellRangerFormatter.o
	$(CXX) -std=c++11 -I./ $(CPPFLAGS) $(CXXFLAGS) ../test/test_cksum.cpp CellRangerFormatter.o -Lhtslib -lhts -lz -o ../test/test_cksum
	../test/test_cksum

.PHONY: test_download_untrusted
test_download_untrusted: CellRangerFormatter.o
	$(CXX) -std=c++11 -I./ $(CPPFLAGS) $(CXXFLAGS) ../test/test_download_untrusted.cpp CellRangerFormatter.o -Lhtslib -lhts -lz -o ../test/test_download_untrusted
	../test/test_download_untrusted

.PHONY: test_replace_unverifiable
test_replace_unverifiable: CellRangerFormatter.o
	$(CXX) -std=c++11 -I./ $(CPPFLAGS) $(CXXFLAGS) ../test/test_replace_unverifiable.cpp CellRangerFormatter.o -Lhtslib -lhts -lz -o ../test/test_replace_unverifiable
	../test/test_replace_unverifiable

.PHONY: test_autocksum
test_autocksum: CellRangerFormatter.o
	$(CXX) -std=c++11 -I./ $(CPPFLAGS) $(CXXFLAGS) ../test/test_autocksum.cpp CellRangerFormatter.o -Lhtslib -lhts -lz -o ../test/test_autocksum
	../test/test_autocksum

.PHONY: test_SoloReadInfoBaseline
# NOTE: This target links against most STAR objects (excluding STAR.o) which is heavy for a tiny harness.
# Once the loader abstraction is introduced, consider extracting a smaller test lib to reduce build time.
test_SoloReadInfoBaseline: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_SoloReadInfoBaseline: LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS)
test_SoloReadInfoBaseline: Depend.list parametersDefault.xxd $(OBJECTS_NO_MAIN)
	$(CXX) $(CXXFLAGS) ../test/SoloReadInfoBaseline_test.cpp $(OBJECTS_NO_MAIN) $(LDFLAGS) -o ../test/solo_readinfo_baseline
	../test/solo_readinfo_baseline

.PHONY: test test-slam-bulk
test-slam-bulk: STAR$(SFX)
	$(MAKE) -C $(SLAM_DIR)/tools/slam_requant
	STAR_BIN="$${STAR_BIN:-$(CURDIR)/STAR$(SFX)}" bash $(ROOT_DIR)/tests/run_slam_bulk_regression.sh

test: test-slam-bulk test_packed_readinfo test_FlexProbeRegion test_FlexDecisionSidecar test_FlexProbeHalfIndex test_ProbeListIndex test_SoloHDMoleculeWriter test_SpatialFeatureSidecar test_SpatialR1FastqTap test_SpatialR1DecoderHotpaths test_SpatialGex test_SpatialGexSpill test_SpatialGexDownstreamSpool test_MultiGeneUmiCr test_CrMultimapRescuePolicy test_complex_barcode_whitelist_lookup test_PipSeq test_SplitSeq

.PHONY: test_FlexProbeHalfIndex
test_FlexProbeHalfIndex: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_FlexProbeHalfIndex: FlexProbeHalfIndex.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_flex_probe_half_index.cpp FlexProbeHalfIndex.o -o ../test/test_flex_probe_half_index
	../test/test_flex_probe_half_index

.PHONY: test_FlexProbeRegion
test_FlexProbeRegion: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_FlexProbeRegion:
	$(CXX) $(CXXFLAGS) -I$(FLEX_SRC_DIR) ../test/test_flex_probe_region.cpp -o ../test/test_flex_probe_region
	../test/test_flex_probe_region

.PHONY: test_FlexDecisionSidecar
test_FlexDecisionSidecar: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_FlexDecisionSidecar: FlexDecisionSidecar.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_flex_decision_sidecar.cpp FlexDecisionSidecar.o -o ../test/test_flex_decision_sidecar
	../test/test_flex_decision_sidecar

.PHONY: test_ProbeListIndex
test_ProbeListIndex: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_ProbeListIndex: ProbeListIndex.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_probe_list_index.cpp ProbeListIndex.o -o ../test/test_probe_list_index
	../test/test_probe_list_index

.PHONY: test_CrMultimapRescuePolicy
test_CrMultimapRescuePolicy: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_CrMultimapRescuePolicy: CrMultimapRescuePolicy.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_cr_multimap_rescue_policy.cpp CrMultimapRescuePolicy.o -o ../test/test_cr_multimap_rescue_policy
	../test/test_cr_multimap_rescue_policy

.PHONY: test_SoloHDMoleculeWriter
test_SoloHDMoleculeWriter: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_SoloHDMoleculeWriter: SoloHDMoleculeWriter.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_solo_hd_molecule_writer.cpp SoloHDMoleculeWriter.o $(LDFLAGS_shared) -o ../test/test_solo_hd_molecule_writer
	../test/test_solo_hd_molecule_writer

.PHONY: test_SpatialFeatureSidecar
test_SpatialFeatureSidecar: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_SpatialFeatureSidecar: SpatialFeatureSidecar.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_spatial_feature_sidecar.cpp SpatialFeatureSidecar.o $(LDFLAGS_shared) -o ../test/test_spatial_feature_sidecar
	../test/test_spatial_feature_sidecar

.PHONY: test_SpatialR1FastqTap
test_SpatialR1FastqTap: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_SpatialR1FastqTap: SpatialR1FastqTap.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_spatial_r1_fastq_tap.cpp SpatialR1FastqTap.o $(LDFLAGS_shared) -o ../test/test_spatial_r1_fastq_tap
	../test/test_spatial_r1_fastq_tap

.PHONY: test_SpatialR1DecoderHotpaths
test_SpatialR1DecoderHotpaths: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_SpatialR1DecoderHotpaths: ../test/test_spatial_decoder_hotpaths.cpp SpatialR1Decoder.cpp SpatialR1Decoder.h
	$(CXX) $(CXXFLAGS) -I./ ../test/test_spatial_decoder_hotpaths.cpp $(LDFLAGS_shared) -o ../test/test_spatial_decoder_hotpaths
	../test/test_spatial_decoder_hotpaths

.PHONY: test_SpatialGex
test_SpatialGex: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_SpatialGex: SpatialGex.o SpatialR1Decoder.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_spatial_gex.cpp SpatialGex.o SpatialR1Decoder.o -o ../test/test_spatial_gex
	../test/test_spatial_gex

.PHONY: test_SpatialGexSpill
test_SpatialGexSpill: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_SpatialGexSpill: SpatialGexSpill.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_spatial_gex_spill.cpp SpatialGexSpill.o -o ../test/test_spatial_gex_spill
	../test/test_spatial_gex_spill

.PHONY: test_SpatialGexDownstreamSpool
test_SpatialGexDownstreamSpool: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_SpatialGexDownstreamSpool: SpatialGexDownstreamSpool.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_spatial_gex_downstream_spool.cpp SpatialGexDownstreamSpool.o -o ../test/test_spatial_gex_downstream_spool
	../test/test_spatial_gex_downstream_spool

# Runtime fixture paths are explicit; building this target launches no dataset.
.PHONY: build_test_SpatialFlexTransactions
build_test_SpatialFlexTransactions: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
build_test_SpatialFlexTransactions: SpatialGex.o SpatialR1Decoder.o SpatialGexPipeline.o SpatialGexSpill.o SpatialGexDownstreamSpool.o MultiGeneUmiCr.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_spatial_flex_transactions.cpp $^ -o ../test/test_spatial_flex_transactions

.PHONY: test_MultiGeneUmiCr
test_MultiGeneUmiCr: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_MultiGeneUmiCr: MultiGeneUmiCr.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_multi_gene_umi_cr.cpp MultiGeneUmiCr.o -o ../test/test_multi_gene_umi_cr
	../test/test_multi_gene_umi_cr

.PHONY: test_PipSeq
test_PipSeq:
	$(CXX) $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS) -I./ ../test/test_pipseq.cpp PipSeq.cpp -o ../test/test_pipseq
	@pip_test_dir=$$(mktemp -d) || exit 1; ../test/test_pipseq "$$pip_test_dir"; result=$$?; rm -rf "$$pip_test_dir"; exit $$result

# Writes its small allowlist fixtures to ../test/test_splitseq_work (untracked).
.PHONY: test_SplitSeq
test_SplitSeq:
	$(CXX) $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS) -I./ ../test/test_splitseq.cpp SplitSeq.cpp -o ../test/test_splitseq
	@mkdir -p ../test/test_splitseq_work && ../test/test_splitseq ../test/test_splitseq_work

.PHONY: test_SplitSeqTrim
test: test_SplitSeqTrim
test_SplitSeqTrim: libtrim
	$(CXX) $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS) -I./ -I$(VBEM_SRC_DIR) ../test/test_splitseq_trim.cpp $(LIBTRIM_LIB) -o ../test/test_splitseq_trim
	../test/test_splitseq_trim

.PHONY: test_complex_barcode_whitelist_lookup
test_complex_barcode_whitelist_lookup:
	$(CXX) $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS) -I./ ../test/test_complex_barcode_whitelist_lookup.cpp $(LDFLAGS_shared) -o ../test/test_complex_barcode_whitelist_lookup
	../test/test_complex_barcode_whitelist_lookup

.PHONY: test_MinimalSink
test_MinimalSink: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_MinimalSink: LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS)
test_MinimalSink: Depend.list parametersDefault.xxd $(OBJECTS_NO_MAIN)
ifeq ($(STAR_TEST_SKIP_TXOME),)
	$(CXX) $(CXXFLAGS) ../test/MinimalSink_test.cpp $(OBJECTS_NO_MAIN) $(LDFLAGS) -o ../test/minimal_sink_test
	../test/minimal_sink_test
else
	@echo "Skipping MinimalSink_test due to STAR_TEST_SKIP_TXOME=1 or missing STAR_TXOME_DIR"
endif
# Loader unit test
.PHONY: test_SoloReadInfoLoader
test_SoloReadInfoLoader: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_SoloReadInfoLoader: LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS)
test_SoloReadInfoLoader: Depend.list parametersDefault.xxd $(OBJECTS_NO_MAIN)
	$(CXX) $(CXXFLAGS) ../test/SoloReadInfoLoader_test.cpp $(OBJECTS_NO_MAIN) $(LDFLAGS) -o ../test/solo_readinfo_loader
	../test/solo_readinfo_loader

# Parity test (loader minimal vs counting)
.PHONY: test_SoloReadInfoParity
test_SoloReadInfoParity: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_SoloReadInfoParity: LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS)
test_SoloReadInfoParity: Depend.list parametersDefault.xxd $(OBJECTS_NO_MAIN)
	$(CXX) $(CXXFLAGS) ../test/SoloReadInfoParity_test.cpp $(OBJECTS_NO_MAIN) $(LDFLAGS) -o ../test/solo_readinfo_parity
	../test/solo_readinfo_parity

# CbCorrector unit test
.PHONY: test_CbCorrector
test_CbCorrector: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_CbCorrector: solo/CbCorrector.o
	$(CXX) $(CXXFLAGS) -I./ ../test/cb_corrector_test.cpp solo/CbCorrector.o $(LDFLAGS_shared) -o ../test/cb_corrector_test
	../test/cb_corrector_test

.PHONY: test_CbBayesianResolver
test_CbBayesianResolver: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_CbBayesianResolver: solo/CbBayesianResolver.o
	$(CXX) $(CXXFLAGS) -I./ ../test/cb_bayesian_resolver_test.cpp solo/CbBayesianResolver.o $(LDFLAGS_shared) -o ../test/cb_bayesian_resolver_test

.PHONY: test_CbBayesianResolverPhase2
test_CbBayesianResolverPhase2: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_CbBayesianResolverPhase2: solo/CbBayesianResolver.o
	$(CXX) $(CXXFLAGS) -I./ ../test/cb_bayesian_resolver_phase2_test.cpp solo/CbBayesianResolver.o $(LDFLAGS_shared) -o ../test/cb_bayesian_resolver_phase2_test
	../test/cb_bayesian_resolver_phase2_test

.PHONY: test_inline_hash_record_capture
test_inline_hash_record_capture: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS) -DINLINE_HASH_STANDALONE=0
test_inline_hash_record_capture: LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS) $(shell pkg-config --libs glib-2.0 2>/dev/null || echo "")
test_inline_hash_record_capture: Depend.list parametersDefault.xxd $(OBJECTS_NO_MAIN)
	$(CXX) $(CXXFLAGS) ../test/test_inline_hash_record_capture.cpp $(OBJECTS_NO_MAIN) $(LDFLAGS) -o ../test/test_inline_hash_record_capture
	../test/test_inline_hash_record_capture

.PHONY: test_inline_hash_resolver
test_inline_hash_resolver: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS) -DINLINE_HASH_STANDALONE=0
test_inline_hash_resolver: LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS) $(shell pkg-config --libs glib-2.0 2>/dev/null || echo "")
test_inline_hash_resolver: Depend.list parametersDefault.xxd $(OBJECTS_NO_MAIN)
	$(CXX) $(CXXFLAGS) ../test/test_inline_hash_resolver.cpp $(OBJECTS_NO_MAIN) $(LDFLAGS) -o ../test/test_inline_hash_resolver
	../test/test_inline_hash_resolver

.PHONY: test_inline_hash_clique
test_inline_hash_clique: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS) -DINLINE_HASH_STANDALONE=0
test_inline_hash_clique: LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS) $(shell pkg-config --libs glib-2.0 2>/dev/null || echo "")
test_inline_hash_clique: Depend.list parametersDefault.xxd $(OBJECTS_NO_MAIN)
	$(CXX) $(CXXFLAGS) ../test/test_inline_hash_clique.cpp $(OBJECTS_NO_MAIN) $(LDFLAGS) -o ../test/test_inline_hash_clique
	../test/test_inline_hash_clique

.PHONY: test_inline_hash_parity
test_inline_hash_parity: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS) -DINLINE_HASH_STANDALONE=0
test_inline_hash_parity: LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS) $(shell pkg-config --libs glib-2.0 2>/dev/null || echo "")
test_inline_hash_parity: Depend.list parametersDefault.xxd $(OBJECTS_NO_MAIN)
	$(CXX) $(CXXFLAGS) ../test/test_inline_hash_parity.cpp $(OBJECTS_NO_MAIN) $(LDFLAGS) -o ../test/test_inline_hash_parity
	../test/test_inline_hash_parity

.PHONY: test_gene_resolver
test_gene_resolver: CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
test_gene_resolver: GeneResolver.o
	$(CXX) $(CXXFLAGS) -I./ ../test/test_gene_resolver.cpp GeneResolver.o $(LDFLAGS_shared) -o ../test/test_gene_resolver
	../test/test_gene_resolver

.PHONY: test_SamtoolsSorter
test_SamtoolsSorter: libstar_suite $(BAMSORT_DIR)/test/SamtoolsSorter_test.cpp
	$(CXX) $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS) $(BAMSORT_DIR)/test/SamtoolsSorter_test.cpp $(STAR_HOST_LIB) $(STAR_HOST_LINK_ARGS) $(LDFLAGSextra) $(LDFLAGS) -o ../test/test_samtools_sorter
	../test/test_samtools_sorter

.PHONY: mex-integrity-harness
mex-integrity-harness: libstar_suite $(ROOT_DIR)/tests/test_mex_integrity.cpp
	$(CXX) $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS) $(ROOT_DIR)/tests/test_mex_integrity.cpp $(STAR_HOST_LIB) $(STAR_HOST_LINK_ARGS) $(LDFLAGSextra) $(LDFLAGS) -o mex_integrity_harness

.PHONY: test_trim_parity
test_trim_parity: libtrim
	$(MAKE) -C $(TRIMVALIDATE_DIR) test

.PHONY: test_trim_e2e
test_trim_e2e: STAR
	@echo "Running end-to-end trimming parity test..."
	@bash ../test/integration/trim/run_e2e_trim_parity.sh

.PHONY: ctest
ctest: test

# Pattern rule for root-level .cpp files to ensure CXXFLAGS_common (including third_party) is used
# This applies to files like SoloFeature_flexfilter.cpp that need the third_party include path
# Subdirectories (opal/, solo/, flex/) have their own specific rules that take precedence
%.o: %.cpp
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

%.o: %.c
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

flex/%.o: flex/%.cpp
	@mkdir -p flex
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

FastxInputModule.o: input/FastxInputModule.cpp input/FastxInputModule.h input/InputContract.h
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

FastxMateReaders.o: input/FastxMateReaders.cpp input/FastxMateReaders.h input/BgzfRangeReader.h
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

BinseqInputProbeModule.o: input/BinseqInputProbeModule.cpp input/BinseqInputProbeModule.h input/FastxInputModule.h input/InputContract.h
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

CbqInputModule.o: input/CbqInputModule.cpp input/CbqInputModule.h input/InputContract.h
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

BgzfBlockReader.o: input/BgzfBlockReader.cpp input/BgzfBlockReader.h
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

BgzfRangeReader.o: input/BgzfRangeReader.cpp input/BgzfRangeReader.h input/BgzfBlockReader.h
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

BgzfStarAdapter.o: input/BgzfStarAdapter.cpp input/BgzfStarAdapter.h input/BgzfRangeReader.h input/BgzfBlockReader.h input/InputContract.h
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

CbBucketStore.o: CbBucketStore.cpp CbBucketStore.h
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

CbqStarAdapter.o: input/CbqStarAdapter.cpp input/CbqStarAdapter.h input/CbqInputModule.h input/InputContract.h
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

SlamDump.o: $(SLAM_SRC_DIR)/SlamDump.cpp $(SLAM_SRC_DIR)/SlamDump.h $(SLAM_SRC_DIR)/SlamReadBuffer.h CheckedOutput.h

CbqWriter.o: input/CbqWriter.cpp input/CbqWriter.h
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

CbqYNoYWriter.o: input/CbqYNoYWriter.cpp input/CbqYNoYWriter.h input/CbqWriter.h input/CbqStarAdapter.h
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) $< -o $@

opal/opal.o : opal/opal.cpp opal/opal.h
	cd opal && \
	$(CXX) -c -I./ -std=c++11 $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGSextra) $(CXXFLAGS_SIMD) opal.cpp

solo/CbCorrector.o : $(FLEX_SRC_DIR)/solo/CbCorrector.cpp $(FLEX_SRC_DIR)/solo/CbCorrector.h
	@mkdir -p solo
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) -I./ $(FLEX_SRC_DIR)/solo/CbCorrector.cpp -o solo/CbCorrector.o

solo/CbBayesianResolver.o : $(FLEX_SRC_DIR)/solo/CbBayesianResolver.cpp $(FLEX_SRC_DIR)/solo/CbBayesianResolver.h
	@mkdir -p solo
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(CXXFLAGS_common) -I./ $(FLEX_SRC_DIR)/solo/CbBayesianResolver.cpp -o solo/CbBayesianResolver.o

.PHONY: clean
clean:
	'rm' -f *.o opal/opal.o solo/*.o flex/*.o STAR STARstatic STARlong libstar_suite.a libstar_suite.link star_feature_call mex_integrity_harness transcriptvb_finalize trim_qc_fastq trim_qc_merge trim_qc_replay fastx_input_harness fastx_mate_reader_harness bgzf_input_harness cb_bucket_harness binseq_probe_harness cbq_reader_harness cbq_ordered_encoder cbq_star_adapter_harness cbq_pf_adapter_harness Depend.list parametersDefault.xxd .depend.htslib_* .transcriptvb_*
	$(MAKE) -C $(LIBFLEX_DIR) clean
	$(MAKE) -C $(LIBTRIM_DIR) clean
	$(MAKE) -C $(LIBEM_DIR) clean
	$(MAKE) -C $(COMPUTE_EXPECTED_GC_DIR) clean
	$(MAKE) -C $(PROCESS_FEATURES_DIR) clean
	$(MAKE) -C $(LIBSCRNA_DIR) clean

.PHONY: CLEAN
CLEAN: clean
	$(MAKE) -C htslib clean


.PHONY: clean_solo
clean_solo:
	'rm' -f Solo*.o

.PHONY: cleanCompileInfo
cleanCompileInfo:
	'rm' -f STAR.o Parameters.o

ifneq ($(MAKECMDGOALS),clean)
ifneq ($(MAKECMDGOALS),CLEAN)
ifneq ($(MAKECMDGOALS),CLEAN)
ifneq ($(MAKECMDGOALS),clean_solo)
ifneq ($(MAKECMDGOALS),print-simd-config)
ifneq ($(MAKECMDGOALS),STARforMac)
ifneq ($(MAKECMDGOALS),STARforMacGDB)
$(HTSLIB_DEP_STAMP):
	@'rm' -f .depend.htslib_*
	@touch $@

# The dependency list and the objects whose code depends on TRANSCRIPTVB are
# rebuilt when it changes.
$(TRANSCRIPTVB_STAMP):
	@'rm' -f .transcriptvb_*
	@touch $@
STAR.o Parameters.o ReadAlign.o ReadAlign_outputAlignments.o: $(TRANSCRIPTVB_STAMP)

# Check before regenerating the included makefile. An order-only check does
# not invalidate cached dependencies.
.PHONY: check-external-htslib
check-external-htslib:
	@set -eu; tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT HUP INT TERM; \
	if ! printf '%s\n' '#include <htslib/khash.h>' '#include <htslib/sam.h>' \
	    'int main() { return hts_version() ? 0 : 1; }' | \
	    $(CXX) $(CPPFLAGS) $(CXXFLAGSextra) $(CXXFLAGS_common) -x c++ - \
	    -o "$$tmp/htslib-check" -x none $(LDFLAGSextra) $(LDFLAGS) $(HTSLIB_LIBS) \
	    >"$$tmp/htslib.log" 2>&1; then \
	    cat "$$tmp/htslib.log" >&2; \
	    echo 'ERROR: HTSLIB=external requires installed HTSlib headers and library.' >&2; \
	    echo 'Install libhts-dev (Debian/Ubuntu), or set PKG_CONFIG_PATH for your HTSlib installation.' >&2; \
	    echo 'Without pkg-config, set HTSLIB_CFLAGS and HTSLIB_LIBS to matching headers/library.' >&2; \
	    echo 'For a build with STAR'"'"'s bundled HTSlib, omit HTSLIB or set HTSLIB=bundled.' >&2; \
	    exit 2; \
	fi

Depend.list: $(SOURCES) parametersDefault.xxd $(STAR_HTSLIB_DEPS) $(HTSLIB_DEP_STAMP) $(TRANSCRIPTVB_STAMP) | $(STAR_BUILD_CHECK)
	@set -eu; tmp=$$(mktemp Depend.list.XXXXXX); \
	trap 'rm -f "$$tmp"' EXIT HUP INT TERM; \
	$(CXX) $(CPPFLAGS) $(CXXFLAGSextra) $(CXXFLAGS_common) -MM $(SOURCES) > "$$tmp"; \
	mv -f "$$tmp" "$@"
include Depend.list
endif
endif
endif
endif
endif
endif
endif

htslib : htslib/libhts.a

htslib/libhts.a :
	$(MAKE) -C htslib lib-static

# Source archives assign equal mtimes to inputs and tracked generated files.
# Check content on every make invocation, but preserve the header mtime when
# its bytes already match so dependency scanning and object builds stay cached.
.PHONY: force-parameters-default-check
force-parameters-default-check:

parametersDefault.xxd: parametersDefault force-parameters-default-check
	@set -eu; tmp=$$(mktemp parametersDefault.xxd.XXXXXX); \
	trap 'rm -f "$$tmp"' EXIT HUP INT TERM; \
	xxd -i parametersDefault > "$$tmp"; \
	if ! cmp -s "$$tmp" "$@"; then chmod 644 "$$tmp"; mv -f "$$tmp" "$@"; fi

# Ensure libflex is always rebuilt from scratch (clean first to remove stale objects)
# NOTE: After migration to libscrna, libflex.a no longer contains EmptyDrops/OrdMag/Occupancy.
#       Cleaning ensures old objects don't persist in the archive (ar rcs doesn't remove old members).
.PHONY: libflex
libflex:
	$(MAKE) -C $(LIBFLEX_DIR) clean
	$(MAKE) -C $(LIBFLEX_DIR) libflex.a

# Ensure libtrim is always rebuilt (sources may have changed)
.PHONY: libtrim
libtrim:
	$(MAKE) -C $(LIBTRIM_DIR) libtrim.a

# Ensure libem is always rebuilt (sources may have changed)
.PHONY: libem
libem:
	$(MAKE) -C $(LIBEM_DIR) libem.a

# Ensure the genomeGenerate expected-GC helper is available for TranscriptVB
# GC-bias index sidecars.
.PHONY: compute_expected_gc
compute_expected_gc:
	$(MAKE) -C $(COMPUTE_EXPECTED_GC_DIR) compute_expected_gc

# Ensure libscrna is available from clean source exports (e.g. Debian packaging)
.PHONY: libscrna
libscrna:
	$(MAKE) -C $(LIBSCRNA_DIR) libscrna.a

$(LIBSCRNA_LIB): libscrna

STAR$(SFX) : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
STAR$(SFX) : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS) $(GLIB_LIBS_SHARED)
STAR$(SFX) : Depend.list parametersDefault.xxd $(OBJECTS) libflex libtrim $(TRANSCRIPTVB_DEPS) libprocess_features_integrated $(LIBSCRNA_LIB)
	$(CXX) -o STAR$(SFX) $(CXXFLAGS) $(OBJECTS) $(LIBFLEX_LIB) $(LIBTRIM_LIB) $(TRANSCRIPTVB_LIBS) $(PROCESS_FEATURES_INTEGRATED_LIB) $(LIBSCRNA_LIB) $(LDFLAGS)

# Host library (star::host, docs/HOST_API.md). libstar_suite.a holds every
# STAR object except STARmain.o (the executable's main); the eight OBJECTS
# entries that STAR compiles as .cpp at link time are compiled to objects
# here. libstar_suite.link lists, on one line, what a host must link after
# the archive: STAR's dependent archives, HTSlib and system libraries.
# Headers for hosts: host/StarHost.h (includes host/PermitTypes.h) and
# host/SaturationPermitController.h. Build with HTSLIB=external when the
# host links other code built against an installed HTSlib.
STAR_HOST_LIB := libstar_suite.a
STAR_HOST_LINKFILE := libstar_suite.link
STAR_HOST_OBJECTS := $(patsubst %.cpp,%.o,$(filter-out STARmain.o,$(OBJECTS)))
ifeq ($(HTSLIB),bundled)
STAR_HOST_HTSLIB_LINK := $(abspath htslib/libhts.a)
else
STAR_HOST_HTSLIB_LINK := $(HTSLIB_LIBS)
endif
STAR_HOST_LINK_ARGS := $(abspath $(LIBFLEX_LIB) $(LIBTRIM_LIB) $(TRANSCRIPTVB_LIBS) $(PROCESS_FEATURES_INTEGRATED_LIB) $(LIBSCRNA_LIB)) \
	$(STAR_HOST_HTSLIB_LINK) -fopenmp -pthread -lz -lssl -lcrypto -ldl $(GLIB_LIBS_SHARED)

.PHONY: libstar_suite $(STAR_HOST_LINKFILE)
libstar_suite : $(STAR_HOST_LIB) $(STAR_HOST_LINKFILE)

$(STAR_HOST_LIB) : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
$(STAR_HOST_LIB) : Depend.list parametersDefault.xxd $(STAR_HOST_OBJECTS) libflex libtrim $(TRANSCRIPTVB_DEPS) libprocess_features_integrated $(LIBSCRNA_LIB)
	'rm' -f $@
	$(AR) rcs $@ $(STAR_HOST_OBJECTS)

$(STAR_HOST_LINKFILE) :
	@printf '%s\n' '$(strip $(STAR_HOST_LINK_ARGS))' > $@.tmp && mv -f $@.tmp $@

STARstatic$(SFX) : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) $(CXXFLAGS)
STARstatic$(SFX) : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_static) $(LDFLAGS) $(GLIB_LIBS_STATIC)
STARstatic$(SFX) : Depend.list parametersDefault.xxd $(OBJECTS) libflex libtrim $(TRANSCRIPTVB_DEPS) libprocess_features_integrated $(LIBSCRNA_LIB)
	$(CXX) -o STAR$(SFX) $(filter-out -fopenmp,$(CXXFLAGS)) $(OBJECTS) $(LIBFLEX_LIB) $(LIBTRIM_LIB) $(TRANSCRIPTVB_LIBS) $(PROCESS_FEATURES_INTEGRATED_LIB) $(LIBSCRNA_LIB) $(LDFLAGS)

STARlong$(SFX) : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) -D'COMPILE_FOR_LONG_READS' $(CXXFLAGS)
STARlong$(SFX) : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS)
STARlong$(SFX) : Depend.list parametersDefault.xxd $(OBJECTS)
	$(CXX) -o STARlong$(SFX) $(CXXFLAGS) $(OBJECTS) $(LDFLAGS)

STARlongStatic$(SFX) : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) -D'COMPILE_FOR_LONG_READS' $(CXXFLAGS)
STARlongStatic$(SFX) : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_static) $(LDFLAGS)
STARlongStatic$(SFX) : Depend.list parametersDefault.xxd $(OBJECTS)
	$(CXX) -o STARlong$(SFX) $(filter-out -fopenmp,$(CXXFLAGS)) $(OBJECTS) $(LDFLAGS)



POSIXSHARED : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) -DPOSIX_SHARED_MEM $(CXXFLAGS)
POSIXSHARED : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_shared) $(LDFLAGS)
POSIXSHARED : Depend.list parametersDefault.xxd $(OBJECTS)
	$(CXX) -o STAR$(SFX) $(CXXFLAGS) $(OBJECTS) $(LDFLAGS)

gdb : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_gdb) $(CXXFLAGS)
gdb : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_gdb) $(LDFLAGS) $(shell pkg-config --libs glib-2.0 2>/dev/null || echo "")
gdb : Depend.list parametersDefault.xxd $(OBJECTS) libflex libtrim $(TRANSCRIPTVB_DEPS) libprocess_features_integrated $(LIBSCRNA_LIB)
	$(CXX) -o STAR $(CXXFLAGS) $(OBJECTS) $(LIBFLEX_LIB) $(LIBTRIM_LIB) $(TRANSCRIPTVB_LIBS) $(PROCESS_FEATURES_INTEGRATED_LIB) $(LIBSCRNA_LIB) $(LDFLAGS)

gdb-long : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_gdb) -D'COMPILE_FOR_LONG_READS' $(CXXFLAGS)
gdb-long : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_gdb) $(LDFLAGS) $(shell pkg-config --libs glib-2.0 2>/dev/null || echo "")
gdb-long : Depend.list parametersDefault.xxd $(OBJECTS) libflex libtrim $(TRANSCRIPTVB_DEPS)
	$(CXX) -o STARlong $(CXXFLAGS) $(OBJECTS) $(LIBFLEX_LIB) $(LIBTRIM_LIB) $(TRANSCRIPTVB_LIBS) $(LDFLAGS)

STARforMacStatic : CXXFLAGS := $(CXXFLAGSextra) $(CXXFLAGS_main) -D'COMPILE_FOR_MAC' $(CXXFLAGS)
STARforMacStatic : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_Mac_static) $(LDFLAGS)
STARforMacStatic : Depend.list parametersDefault.xxd $(OBJECTS)
	$(CXX) -o STAR $(CXXFLAGS) $(OBJECTS) $(LDFLAGS)

STARlongForMacStatic : CXXFLAGS := -D'COMPILE_FOR_LONG_READS' $(CXXFLAGSextra) $(CXXFLAGS_main) -D'COMPILE_FOR_MAC' $(CXXFLAGS)
STARlongForMacStatic : LDFLAGS := $(LDFLAGSextra) $(LDFLAGS_Mac_static) $(LDFLAGS)
STARlongForMacStatic : Depend.list parametersDefault.xxd $(OBJECTS)
	$(CXX) -o STARlong $(CXXFLAGS) $(OBJECTS) $(LDFLAGS)
