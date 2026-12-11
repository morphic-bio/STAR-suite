# STAR-suite Docker image (Ubuntu 24.04)
# Multi-stage:
#   - builder   : compile and validate Makefile targets
#   - suite-base: minimal executable suite runtime (no Python)
#   - test-tier-a / test-tier-b: helper images for smoke tests

# -----------------------------------------------------------------------------
# Stage 1: Builder
# -----------------------------------------------------------------------------
FROM ubuntu:24.04 AS builder

ARG MAKE_JOBS=16
ARG STAR_SUITE_COMMIT_SHA
ARG TARGETARCH
ENV DEBIAN_FRONTEND=noninteractive
ENV MAKE_JOBS=$MAKE_JOBS
ENV STAR_SUITE_COMMIT_SHA=$STAR_SUITE_COMMIT_SHA

# Build dependencies
# - core/legacy uses vendored htslib
# - feature_barcodes/demux_bam includes <htslib/sam.h>, so libhts-dev is required
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    gcc \
    g++ \
    make \
    xxd \
    cmake \
    pkg-config \
    zlib1g-dev \
    libbz2-dev \
    liblzma-dev \
    libcurl4-gnutls-dev \
    libssl-dev \
    libglib2.0-dev \
    libhts-dev \
    git \
    ca-certificates \
    samtools \
    python3 \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /build

# Copy source (layer ordering: deps before source for cache)
COPY . .

# Remove every host-generated core artifact before an architecture-specific
# build.  In particular, opal/opal.o must not survive an x86 -> ARM64 context
# transition even if an older BuildKit source layer predates .dockerignore.
RUN make clean \
    && find . -type f \( -name '*.o' -o -name '*.a' \) -delete

# BuildKit supplies TARGETARCH for multi-platform builds. STAR's OPAL source
# uses SIMDe, so x86-64 may request AVX2 while ARM64 must let SIMDe select its
# native/emulated backend without an x86-only compiler flag.
RUN resolved_targetarch="${TARGETARCH:-$(dpkg --print-architecture)}" \
    && simd_config="$(make -s -C core/legacy/source print-simd-config)" \
    && printf '%s\n' "$simd_config" \
    && case "$resolved_targetarch" in \
         amd64) printf '%s\n' "$simd_config" | grep -qx 'simd_flags=-mavx2' ;; \
         arm64) printf '%s\n' "$simd_config" | grep -qx 'simd_flags=' ;; \
         *) echo "unsupported Docker target architecture: $resolved_targetarch" >&2; exit 1 ;; \
       esac

# Validate Makefile targets in order. STAR builds with its bundled HTSlib and
# needs no other suite.
RUN make -j"${MAKE_JOBS}" core \
    && make -j"${MAKE_JOBS}" flex \
    && make -j"${MAKE_JOBS}" slam \
    && make -j"${MAKE_JOBS}" feature-barcodes-tools \
    && make default \
    && make all \
    && test "$(core/legacy/source/STAR --source-revision)" = "${STAR_SUITE_COMMIT_SHA}"

# The spatial bridge and conventional Solo collapse paths share this resolver.
# Gate both adapters against their pre-refactor rules on every CI image build.
RUN make -C core/legacy/source test_MultiGeneUmiCr \
    && make -C core/legacy/source test_SpatialR1FastqTap \
    && make -C core/legacy/source test_PipSeq \
    && make -C core/legacy/source test_SplitSeq \
    && make -C core/legacy/source test_SplitSeqTrim

# Feature UMI correction must consider every single-base neighbor in both
# standalone counters (regression test added in v1.13.3).
RUN make -C core/features/process_features test-umi-neighbors \
    && make -C core/features/feature_barcodes test-umi-neighbors

# The Parse v3 and PIP-seq guide counters (built by make all) need the source tree, so their
# end-to-end tests run here rather than in Tier A. The dominance test checks the
# call_features files and settings printout that one-guide calling relies on.
RUN python3 tests/test_splitseq_guide_counts.py \
    && python3 tests/test_pipseq_guide_counts.py \
    && bash tests/multi_feature/test_larry_dominant_calling.sh

# Pre-build SLAM SNP EM test helper so Tier A can run without a compiler.
RUN g++ -std=c++11 -O2 \
    -I/build/slam/source -I/build/slam/source/libem \
    /build/tests/slam/test_slam_snp_em.cpp \
    /build/slam/source/libem/slam_snp_em.cpp \
    -o /build/tests/slam/test_slam_snp_em \
    -lm

# -----------------------------------------------------------------------------
# Stage 2: Suite Base Runtime (no test helpers, no Python)
# -----------------------------------------------------------------------------
FROM ubuntu:24.04 AS suite-base

ENV DEBIAN_FRONTEND=noninteractive

# Minimal runtime deps for core suite executables on Ubuntu 24.04.
RUN apt-get update && apt-get install -y --no-install-recommends \
    libstdc++6 \
    libgomp1 \
    zlib1g \
    libbz2-1.0 \
    liblzma5 \
    libcurl4t64 \
    libssl3t64 \
    libglib2.0-0t64 \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# Copy suite executables
COPY --from=builder /build/core/legacy/source/STAR /usr/local/bin/STAR
COPY --from=builder /build/core/legacy/source/star_feature_call /usr/local/bin/star_feature_call
COPY --from=builder /build/slam/tools/slam_requant/slam_requant /usr/local/bin/slam_requant
COPY --from=builder /build/slam/tools/pileup_snp/pileup_snp /usr/local/bin/pileup_snp
COPY --from=builder /build/flex/tools/flexfilter/run_flexfilter_mex /usr/local/bin/run_flexfilter_mex
COPY --from=builder /build/flex/tools/flexfilter/run_flexfilter_mex /usr/local/bin/flexfilter
COPY --from=builder /build/flex/tools/molecule_first_resolver/molecule_first_resolver /usr/local/bin/molecule_first_resolver
COPY --from=builder /build/flex/tools/molecule_first_resolver/molecule_first_bam_ledger /usr/local/bin/molecule_first_bam_ledger
COPY --from=builder /build/flex/tools/molecule_first_resolver/molecule_first_materialize /usr/local/bin/molecule_first_materialize
COPY --from=builder /build/core/legacy/source/transcriptvb_finalize /usr/local/bin/transcriptvb_finalize
COPY --from=builder /build/core/legacy/source/trim_qc_fastq /usr/local/bin/trim_qc_fastq
COPY --from=builder /build/core/legacy/source/trim_qc_merge /usr/local/bin/trim_qc_merge
COPY --from=builder /build/core/features/yremove_fastq/tools/remove_y_reads/remove_y_reads /usr/local/bin/remove_y_reads
COPY --from=builder /build/share/star-suite /usr/local/share/star-suite

WORKDIR /workspace

# Default behavior: executable suite image.
CMD ["/usr/local/bin/STAR", "--version"]

# -----------------------------------------------------------------------------
# Stage 3: Tier A Test Image (self-contained smoke tests)
# -----------------------------------------------------------------------------
FROM suite-base AS test-tier-a

ENV DEBIAN_FRONTEND=noninteractive
# binutils provides nm for tests/test_flex_gdna_removed.py.
RUN apt-get update && apt-get install -y --no-install-recommends \
    binutils \
    git \
    git-lfs \
    python3 \
    python3-pandas \
    samtools \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /build/tests /build/tests
COPY --from=builder /build/scripts /build/scripts
COPY --from=builder /build/flex/scripts /build/flex/scripts
WORKDIR /build

# -----------------------------------------------------------------------------
# Stage 4: Tier B Test Image (fixture-backed tests with extra helpers)
# -----------------------------------------------------------------------------
FROM suite-base AS test-tier-b

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
    samtools \
    python3 \
    python3-pandas \
    bc \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /build/tests /build/tests
COPY --from=builder /build/scripts /build/scripts
COPY --from=builder /build/flex/scripts /build/flex/scripts
WORKDIR /build
