# STAR Suite

STAR Suite updates the original STAR aligner by integrating four modules — STAR-core (with integrated TranscriptVB quantification), STAR-perturb, STAR-Flex, and STAR-SLAM — to provide complete internal C/C++ pipelines for bulk RNA-seq, scRNA-seq, Perturb-seq, 10x Flex, and SLAM-seq.
STAR-perturb supports gene expression and CRISPR guide calling for 10x Genomics Chromium libraries.
Its experimental RNA-only modes quantify gene expression in fixed-layout SPLiT-seq libraries, including Parse Biosciences Evercode WT v3, and in newer Illumina PIPseq libraries that use a three-base binning index.

The integration results in **substantial speedups** (STAR Suite 1.9.4: **1.6–4.2x for bulk RNA-seq** against an external stepwise pipeline; against Cell Ranger 9.0.1, **3.9x for scRNA-seq**, **4.8–5.8x for Perturb-seq**, and **17–23x for Flex** from the delivered FASTQ, up to **42x** from CBQ input) and a simplified toolchain that can be **installed through pre-compiled binaries** for researchers and agents. **No new external dependencies** are required; the suite is built entirely with the existing STAR toolchain and vendored components. **This is a drop-in replacement for the STAR aligner.**

[**STAR Suite v1.15.0**](https://github.com/morphic-bio/STAR-suite/releases/tag/v1.15.0)
puts the annotated splice junctions into indexes built with `--autoIndex Yes`
from a release name or URLs. Earlier versions left them out: rebuild such an
index with `--forceIndex Yes` and map the data again. The release also has new
code for the estimated number of cells in cell calling, which can move the
number of called cells slightly. It adds optional guide assignment by
identical UMI and corrects the read totals of feature libraries. Defaults for
guide assignment are unchanged. See the
[release notes](docs/RELEASE_NOTES_v1.15.0.md).
Version 1.14.2 fixed `--soloInlineHashMode yes` for RNA counting outside Flex.
Earlier versions wrote no RNA matrix unless an environment variable was also
set. See its [release notes](docs/RELEASE_NOTES_v1.14.2.md).
Version 1.14.1 changed the optional legacy UMI tie rule. Reprocess legacy
feature reads to adopt the new rule. See its
[release notes](docs/RELEASE_NOTES_v1.14.1.md)
and [reproduction settings](docs/feature_barcodes.md#cell-barcode-rescue).
The benchmark results below retain their measured release identities.
GitHub Releases also provides Ubuntu 22.04- and 24.04-built `.deb`
packages from the same source revision.
Use `STAR --upstream-version` for the underlying upstream STAR base
(`2.7.11b`) and `STAR --genome-compat-version` for the genome index
compatibility string (`2.7.4a`). Use `STAR --source-revision` to report the
exact full commit embedded in an official binary.

Advanced-user previews live on `dev-release` or version-scoped
`dev-release-vX.Y.Z` branches. Immutable prerelease tags use `vX.Y.Z-rcN`;
stable releases are tagged from `master`.

STAR Suite supports partial compilation: build only the module/tool targets you need instead of building the full suite every time.

Agent quickstart: see `AGENTS.md` for repo-specific guardrails, tests, and recent changes.

## Core Additions over STAR 2.7.11b

- **Speedup** (STAR Suite 1.9.5; see [Benchmarks](#benchmarks)): bulk RNA-seq **1.6x** faster than an external Trim Galore + STAR + Salmon pipeline and **4.3x** with Y-chromosome removal; scRNA-seq **3.9x** faster than Cell Ranger 9.0.1 on the public 10x PBMC 10K dataset; Perturb-seq **4.7x** (A375) and **6.2x** (MSK 30-KO, three feature libraries in one pass against two Cell Ranger runs); Flex **17.2–22.6x** from the original FASTQ and **20.2–41.0x** from CBQ input. Gene-level Spearman and Pearson **0.98–1.0** against the reference outputs.
- **Batch Mode** (`--batchMode 1`): Processes multiple FASTQs in one STAR invocation while reusing the loaded genome. Removes the need for `--genomeLoad` keep-in-memory workflows. Single-pass only (no `--twopassMode`); not supported with Solo (`--soloType`). Use `--outFileNamePrefixAuto 1` for per-sample subdirectories.
- **TranscriptVB Quantification** (`--quantMode TranscriptVB`): Variational Bayes and EM quantification for transcript-level abundance, with parity-oriented behavior against Salmon alignment-mode. Gene-level summarization via `--quantVBgenesMode Tximport`.
- **TranscriptVB Scatter/Gather** (`--quantVBSidecarOnly 1`): Writes compact,
  mergeable per-shard evidence; the packaged `transcriptvb_finalize` executable
  gathers shards into transcript- and gene-level abundance without loading the
  genome index.
- **Sharded Trim QC** (`--trimQcShardOut`): Records additive per-shard QC
  counters during alignment. Packaged `trim_qc_merge` and `trim_qc_fastq`
  executables merge distributed counters or collect the same report directly
  from FASTQ without reconstructing BAM files.
- **Parallel Reference I/O** (`--genomeLoadThreads`): Loads genome-index files
  concurrently, while TranscriptVB can opt into a parallel GC-background pass.
- **Transcriptome Output** (`--quantTranscriptomeSAMoutput`): Replaces the former `--quantTranscriptomeBan` with more explicit control (e.g., `BanSingleEnd_ExtendSoftclip`).
- **Reference Automation** (`--autoIndex Yes`): Automated reference download/build with `--cellrangerStyleIndex Yes` formatting and `--genomeGenerateTranscriptome Yes` for transcript-level quant workflows.
- **Native Gzip FASTQ Handling**: Automatic detection of `.gz` FASTQ inputs with internal zlib streaming — no `--readFilesCommand zcat` needed for correctness. FLEX FASTQ production recipes use this path by default; legacy external helper mode remains available via `--readFilesLegacyZcat Yes`.
- **Per-mate FASTQ/FASTA Reader Threads** (`--readFilesMateThreads auto|off|on`, default `auto`): Each mate is parsed on its own reader thread by a buffered parser, outside the mapping threads' input lock; the mapping threads pair reads by count from the start of each file and receive the same input as the single-threaded loop (`off`). The readers stand down for Flex, SLAM, TranscriptVB, batch mode and non-FASTQ/FASTA input. A single blank line before a read header, and blank lines at the end of a file, are skipped with a WARNING; two blank lines in a row before the end of a file are fatal.
- **CBQ/BINSEQ Input** (`--readFilesType Binseq PE|SE`): Native C++ CBQ reader plus an order-preserving FASTQ/FASTQ.gz-to-CBQ encoder for STAR mapper, STARsolo, OCM, Flex, SLAM, and process_features adapter workflows. Exact FASTQ-vs-CBQ parity smokes are registered in the production regression manifest. See [`docs/CBQ_FORMAT_AND_IMPLEMENTATION.md`](docs/CBQ_FORMAT_AND_IMPLEMENTATION.md) for the format and adapter reference.
- **Cutadapt-Compatible Trimming** (`--trimCutadapt Yes`): Native cutadapt-style trimming for bulk/PE workflows. Compatibility mode: `--trimCutadaptCompat Cutadapt3`.
- **Poly-G Trimming** (`--clip3pPolyG yes|no|auto`): Trims poly-G artifacts common on NovaSeq/NextSeq platforms. Default `auto` activates in CellRanger4 mode. Without this, poly-G reads can inflate specific genes (e.g., LINC00486) and degrade gene-level correlations.
- **Samtools-style BAM Sorting** (`--outBAMsortMethod samtools`): Spill-to-disk sort to reduce peak RAM pressure. Works with all modes including Flex.
- **Y/NoY Separation** (`--emitNoYBAM yes`, `--emitYNoYFastq yes`): Split BAM and FASTQ outputs by chrY alignment. Works with bulk and single-cell runs; for Flex it needs a BAM, which is a legacy route (`--flexLegacy yes`).
- **EmptyDrops_CR Integration**: CR-compatible EmptyDrops path (including libscrna-backed behavior in scRNA/perturb flows).
- **Molecule-first Barcode Assignment**: The opt-in
  `molecule_first_resolver` preserves finite read candidates through
  deterministic read-clique formation and candidate-specific UMI collapse,
  then emits strict, soft expected-count, hard, and gated-hard products before
  cell or spatial-bin calling. Existing STARsolo and Flex decoding remains the
  default compatibility path.
- **Integrated Visium HD 3' GEX** (`--soloSpatialGexIntegrated yes`): Fuses R1
  spatial decoding with post-alignment GeneFull evidence, retains ambiguous
  coordinate candidates through molecule-first resolution, and writes 2, 8,
  and 16 micrometer strict/soft/hard/gated-hard matrices. Bounded downstream
  spooling supports complete slides on smaller-memory hosts. The feature is
  opt-in; ordinary bulk, STARsolo, CR-compatible scRNA, and Flex runs keep
  their existing paths and defaults. To run it, see
  [Visium HD (STARgrid)](#visium-hd-stargrid).
- **Native Visium HD Flex** (`--soloSpatialFlexIntegrated yes`): From 1.9.5,
  resolves probes with the shared half-probe classifier and retains every
  spatial candidate coordinate through molecule resolution. The fused FASTQ
  path loads no genome and emits all four policies at 2, 8, and 16 micrometers
  through the existing memory or bounded spill engine. Ordinary gzip and
  native BGZF are supported. The retired spatial alignment route is rejected;
  see [spatial half-probe processing](docs/SPATIAL_FLEX_HALF_PROBE.md).
- **Solo Features**: `sF` BAM tag for feature type, `--soloCBtype String` for arbitrary barcode strings, `--soloCellReadStats Standard` for improved cell filtering.
- **CR-compat GEX** (`--soloCrGexFeature auto|gene|genefull`): Controls which GEX source is merged in CR-compat mode.
- **Per-library feature calls** (`star_feature_caller=dominant` in `--pfMultiConfig`): Opt-in in-process calls for a non-GEX library such as LARRY. The default rule is the production top-count rule (`top > runner-up`); optional per-library minimum UMI and top/runner-up ratio columns support stricter policies. See [feature barcode documentation](docs/feature_barcodes.md).
- **Native Velocyto MEX Packaging**: Current production binaries write raw and
  filtered Velocyto MEX under `outs/` internally. `prepare_velocyto_mex.py` is a
  legacy repair/backfill helper for old STAR outputs, not the normal production
  path.
- **OCM Composite Barcode Mode** (`--ocmMultiEnable yes`,
  `--ocmMultiBarcodeMode flex`): 10x OCM runs can promote the barcode to an
  effective `CB16+OCM_TAG8` before correction, UMI collapse, and Velocyto,
  run per-sample CR-compatible EmptyDrops after the OCM split, then emit Cell
  Ranger multi-compatible `outs/multi`,
  `outs/per_sample_outs`, and per-sample downstream mirrors.
- **CB/UB Tag Pairing** (`--soloCbUbRequireTogether yes|no`): Enforce CB/UB tag pairing for tag injection (default `yes`).

## Folder Structure

```
core/
  legacy/                        # Canonical STAR core tree (upstream layout preserved; not deprecated)
  features/                      # Shared overlays and feature tooling
    process_features/            # Perturb feature extraction/calling implementation
    feature_barcodes/            # Standalone barcode tools (assignBarcodes, demux)
    libscrna/                    # EmptyDrops/OrdMag/Occupancy shared library
flex/                    # Flex-specific code + tools
slam/                    # SLAM-seq code + tools
build/                   # Modular make fragments
scripts/                 # Suite-level helper scripts (see scripts/README.md)
docs/                    # Suite-level docs
tests/                   # Suite-level tests (see tests/ARTIFACTS.md for artifact locations)
tools/                   # Suite-level scripts/utilities
mcp_server/              # MCP server for scripted discovery/preflight/run workflows
share/star-suite/        # Packaged data: pinned recipe catalog and evidence snapshots, barcode lists
```

## Modules

- **STAR-core** (`core/`): Legacy STAR (indexing, bulk, Solo) plus shared utilities.
  Build: `make core` for the binary at `core/legacy/source/STAR`. STAR Suite
  depends on no other suite. The joint RNA + ATAC (multiome) binary is built
  by Multiomics Suite, which links STAR Suite through its host interface
  ([`docs/HOST_API.md`](docs/HOST_API.md)).
- **STAR-perturb** (`core/legacy/` + `core/features/process_features/`): CR-compatible perturb-seq path with integrated feature extraction/calling (`process_features` + `call_features`) and `crispr_analysis/` outputs in CR-compat mode.
  Primary run path: `STAR --pfMultiConfig ... --defaultCrCompat yes` (see STAR-perturb section below).
  Experimental add-ons since 1.13.0, RNA only: split-pool barcoding (`--soloSplitseqMode Fixed`) and the newer PIP chemistry (`--soloPipseqMode Illumina`). See [STAR-perturb add-ons](#star-perturb-add-ons-split-pool-and-pip-rna-experimental).
- **STAR-OCM scRNA-seq** (`core/legacy/`): GEM-X OCM support on the CR-compatible
  GEX path. Production uses `GeneFull Velocyto`, per-sample `EmptyDrops_CR`
  after OCM split, native `CB16+OCM_TAG8` effective barcodes, native per-sample
  MEX/Velocyto materialization, and optional Y/noY side outputs.
- **STAR-Flex** (`flex/`): FlexFilter pipeline and Flex-specific integrations.
  Build tools: `make flex` or `make flex-tools`.
- **STAR-SLAM** (`slam/`): SLAM-seq quantification, SNP masking, trimming/QC.
  Build tools: `make slam` or `make slam-tools`.
- **Feature Barcodes** (`core/features/feature_barcodes/`): Standalone barcode tools (`assignBarcodes`, `demux_bam`, `demux_fastq`) for perturb-seq testing.
  Build tools: `make feature-barcodes-tools`.
- **Process Features** (`core/features/process_features/`): Full feature extraction/calling pipeline (`assignBarcodes`, `call_features`, `demux_bam`, `demux_fastq`) and standalone tool (`star_feature_call`).
  Build tools: `make process-features-tools`, `make star-feature-call`.
- **Shared Feature Toolchains** (`core/features/`): Reusable tool layers used across modules, including `vbem` (TranscriptVB helpers), `yremove_*` (Y/noY splitting), `bamsort`, and `libscrna`.
  Build tools: `make vbem-tools`, `make yremove-tools`, plus in-core integrations.
- **MCP Server (tooling)** (`mcp_server/`): Agent automation service for dataset/test discovery and controlled execution (`list_datasets`, `list_test_suites`, `preflight`, `run_script`, `collect_outputs`), plus **STAR Launchpad** (`/launchpad/`) in the browser for workflow recipes (defaults to **`star_*`** CLI recipes; optional full list). See [`mcp_server/README.md`](mcp_server/README.md).
- **Helper Scripts** (`scripts/`): Standalone Python and Bash tools for FASTQ preflight, QC, parity benchmarking, downstream h5ad processing, and fixture management. These are not compiled into STAR; they run independently. Highlights include `preflight_library_pairing.py` (chemistry detection and library pairing for mislabeled Perturb-seq), `report_additional_parity_metrics.py` (STAR vs CR parity), and `build_gene_full_velocyto_h5ad.py` (Velocyto h5ad packaging). See [`scripts/README.md`](scripts/README.md) for the full catalogue.

## Benchmarks

These are the STAR Suite **1.9.5** results reported in the manuscript. The
protocol, comparator commands and parity definitions are in
[docs/PAPER_BENCHMARK_METHODOLOGY.md](docs/PAPER_BENCHMARK_METHODOLOGY.md); the
benchmark entry points are listed in
[publications/benchmarks/README.md](publications/benchmarks/README.md). Records
from earlier releases remain under `comparisons/` and `docs/` for history and are
not the current numbers.

**Protocol.** Every run used 32 threads with every input, output and scratch
file on local NVMe, one run at a time on a quiet machine with the page cache
dropped first; wall time is the whole process from `/usr/bin/time -v`. All rows
were measured on one server (Intel i9-13900KF, 24 cores / 32 threads, 126 GiB
RAM) except the 320k Flex rows, which ran on a rented AWS instance limited to
the same size (m6id.16xlarge at 32 vCPUs and 126 GiB, local NVMe) because that
Cell Ranger run needs about 3 TB of scratch. The reference is Cell Ranger 9.0.1
with BAM output and secondary analysis disabled (`--create-bam=false`,
`--nosecondary`), timed to completion; the MSK 30-KO reference is the sum of the
two Cell Ranger runs needed for the same outputs. Every Flex run of every tool
uses Cell Ranger's default probe filtering (the included probes of probe set
v1.1.0) on all three datasets. The bulk RNA-seq reference is
an external stepwise pipeline: Trim Galore 0.6.10 with FastQC, upstream STAR
2.7.11b (`--quantMode TranscriptomeSAM`), and Salmon 1.10.3 in alignment mode
with automatic library-type detection (`-l A --gcBias`); the with-Y-removal
reference adds an `awk`/`samtools`/`gzip` Y split. CBQ rows read binary input
converted once from the FASTQ; the conversion is excluded.

| Assay | Benchmark | STAR Suite 1.9.5 | Reference | Speedup |
|---|---|---:|---:|---:|
| Bulk RNA-seq | PPARG 35.1M PE, no Y-removal | 8 min 6 s | 12 min 49 s | 1.6x |
| Bulk RNA-seq | PPARG 35.1M PE, with Y-removal | 9 min 35 s | 40 min 47 s | 4.3x |
| scRNA-seq | 10x PBMC 10K, 3' v3 (638.9M pairs) | 16 min 18 s | 63 min 0 s | 3.9x |
| Perturb-seq | A375, gene expression + CRISPR guides | 2 min 26 s | 11 min 25 s | 4.7x |
| Perturb-seq | MSK 30-KO ES, gene expression + guides + LARRY, one pass | 27 min 6 s | 167 min 2 s | 6.2x |
| 10x Flex | JAX SC2300771 (2.01B pairs), original BGZF FASTQ | 3 min 20 s | 57 min 6 s | 17.2x |
| 10x Flex | JAX SC2300771, CBQ | 2 min 50 s | 57 min 6 s | 20.2x |
| 10x Flex | GSE325982 (1.12B pairs), plain gzip via rapidgzip | 4 min 17 s | 74 min 6 s | 17.3x |
| 10x Flex | GSE325982, CBQ | 1 min 48 s | 74 min 6 s | 41.0x |
| 10x Flex | 10x 320k scFFPE (7.30B pairs), original BGZF FASTQ (cloud) | 17 min 36 s | 6 h 37 min 38 s | 22.6x |
| 10x Flex | 10x 320k scFFPE, CBQ (cloud) | 10 min 45 s | 6 h 37 min 38 s | 37.0x |

| Assay | Benchmark (reference) | Concordance |
|---|---|---|
| Bulk RNA-seq | PPARG (Salmon) | gene Spearman 0.9992, Pearson 1.0000; transcript read-count Spearman 0.985, Pearson 0.99998 |
| scRNA-seq | 10x PBMC 10K (Cell Ranger 9.0.1) | 11,863 cells against 11,806; barcode Jaccard 0.995; cell Pearson 0.99999; mean per-cell Pearson 0.992; gene Spearman 0.990, Pearson 0.9998 |
| Perturb-seq | A375 (Cell Ranger 9.0.1) | CRISPR calls 100% (1,076 shared cells); feature-UMI Pearson 0.99999; barcode Jaccard 0.992; cell Pearson 0.99995; mean per-cell Pearson 0.992; gene Spearman 0.988, Pearson 0.980 |
| Perturb-seq | MSK 30-KO ES (Cell Ranger 9.0.1) | CRISPR calls 99.0%; feature-UMI Pearson 0.9994; barcode Jaccard 0.992 (32,898 cells against 32,670); cell Pearson 0.99998; mean per-cell Pearson 0.991; gene Spearman 0.993, Pearson 0.9994 |
| 10x Flex | JAX SC2300771 (Cell Ranger 9.0.1) | barcode Jaccard 0.988 (20,657 cells against 20,419); cell Pearson 0.99999; mean per-cell Pearson 0.9986; gene Spearman 0.99997, Pearson 0.9999997 |
| 10x Flex | GSE325982 (Cell Ranger 9.0.1) | barcode Jaccard 0.994 (38,671 cells against 38,444); cell Pearson 0.99997; mean per-cell Pearson 0.9952; gene Spearman 0.99996, Pearson 0.9999993 |
| 10x Flex | 10x 320k scFFPE (Cell Ranger 9.0.1) | barcode Jaccard 0.974 (333,411 cells against 325,410); cell Pearson 0.99998; mean per-cell Pearson 0.9990; gene Spearman 0.9999997, Pearson 0.9999997 |
| SLAM-seq | GRAND-SLAM 100K human fixture (GRAND-SLAM) | NTR Pearson 0.9989 / 0.9961 / 0.9944 at >= 20 / 50 / 100 reads (26 s run) |

Gene Spearman and Pearson correlate each gene's count, summed over the cells
both tools called, across every gene in both annotations (bulk: the read counts
each tool assigns to each gene, against Salmon). Cell Pearson correlates each
shared cell's total UMI count across cells; mean per-cell Pearson correlates one
shared cell's log-transformed counts across genes (genes with at least 20
counts in both outputs, detected in at least 1% of shared cells) and averages
over cells. Barcode Jaccard is the number of cells both tools call divided by
the number either calls. The multiplexed Flex libraries are compared with all
samples pooled, as quoted here; a Flex cell is its 16-base barcode together
with its sample tag. Per-sample values, averaged over samples, differ from the
pooled ones by less than 0.0001 for every correlation (JAX Jaccard 0.970-0.997
across samples, GSE325982 0.994-0.995, 320k 0.958-0.984); they are in the
manuscript's Supplementary Table S3 and are printed by
[`scripts/paper/concordance_levels.py`](scripts/paper/concordance_levels.py).

On the same PBMC 10K data, upstream STAR 2.7.11b with the community-optimized
CellGENI STARsolo parameters took 30 min 43 s and gave gene Spearman 0.950,
Pearson 0.993 and barcode Jaccard 0.994 against Cell Ranger 9.0.1; STAR Suite's
poly-G clipping and Cell Ranger-matched multimapper policy account for the
difference in gene-level counts. STAR-Flex loads no genome index: peak memory
was 24 GiB on JAX, 18 GiB on GSE325982 and 72 GiB on 320k with cell-barcode
buckets held in memory.
On spinning disk (matched cloud instances, reported in the manuscript's
supplement) STAR-Flex remains 12-20x faster than Cell Ranger from the original
files.

## Building & Installing

### From source

```bash
# Core STAR binary (STAR's bundled HTSlib; no other suite required)
make core

# Same binary compiled against an installed HTSlib (pkg-config htslib)
make core HTSLIB=external

# Module-focused builds
make flex           # core + Flex tools
make slam           # core + SLAM tools

# Individual tool targets
make feature-barcodes-tools    # assignBarcodes/demux (standalone)
make process-features-tools    # full process_features pipeline
make star-feature-call         # standalone feature caller
make vbem-tools                # TranscriptVB helpers
make yremove-tools             # Y/noY splitting tools

# Default build (core + common tools)
make                           # or: make default

# Build everything
make all
```

Selective filtering:

```bash
make default INCLUDE="core slam-tools"
make default EXCLUDE="flex-tools"
```

Run `make help` to see the full target list and descriptions.

`make core` uses STAR's bundled HTSlib and needs no other checkout.
`make core-portable` is kept as an alias. `HTSLIB=external` selects an installed
HTSlib; `PKG_CONFIG_PATH` selects a non-system installation. See
[source prerequisites](docs/compile_instructions.md). Do not copy or symlink the
bundled HTSlib headers into another directory. When changing the HTSlib
selection, run `make core-clean` first.

Since 1.10.0 STAR Suite no longer links Chromap Suite. The `--chromapAtac*`,
`--multiomeAtac*` and ATAC-only permit parameters moved with the multiome binary
to Multiomics Suite. `make star-host-lib` builds `libstar_suite.a` for host
programs such as that binary; see [`docs/HOST_API.md`](docs/HOST_API.md).

### From release artifacts

```bash
# Ubuntu package from a local artifact
sudo apt install ./star-suite_<version>_<arch>.deb

# Installer tarball (auto-detects host glibc level)
mkdir star-suite-installer
tar -xzf STAR-suite-<version>-linux-<arch>-installer.tar.gz -C star-suite-installer
./star-suite-installer/install.sh --prefix "$HOME/.local"

# Manual compatibility tarball
mkdir star-suite-glibc234
tar -xzf STAR-suite-<version>-linux-<arch>-glibc234.tar.gz -C star-suite-glibc234
./star-suite-glibc234/install.sh --prefix "$HOME/.local"
```

These are prebuilt binary packages: do not run `make` after extracting them.

Release tarballs are validated in clean Ubuntu 22.04 and 24.04 Docker containers before publication. The installer bundle auto-detects the host glibc level and chooses the right bundled binary.

Packaging/release details and artifact policy:
- `docs/Star-binary-distribution.md`
- `docs/Github-actions.md`

Compilation details (module-by-module, clean rebuilds, and clean Ubuntu 24.04 validation):
- `docs/compile_instructions.md`

## Docker

A multi-stage Docker setup (Ubuntu 24.04) provides a clean build environment and separate runtime/test images.

**Builder stage**: Compiles STAR Suite from source with no host leakage. Validates `make core`, `flex`, `slam`, `feature-barcodes-tools`, `default`, and `all`.

**Suite base runtime (`suite-base`)**: Minimal executable image with suite binaries (e.g. `STAR`) and no Python/test-only helpers.

**Test images** (built from `suite-base`):
- `test-tier-a`: self-contained smoke helpers.
- `test-tier-b`: fixture-backed helper stack (e.g. `python3`, `bc`, `samtools`).

### Quickstart

```bash
# Build suite base image (default tag: biodepot/star-suite:latest)
./scripts/docker/build_image.sh

# Override tag or parallel jobs
IMAGE_TAG=myorg/star-suite:v1 MAKE_JOBS=8 ./scripts/docker/build_image.sh

# Reproducibility check: force a clean rebuild (no cache)
docker build --no-cache --target suite-base -f docker/Dockerfile -t biodepot/star-suite:latest --build-arg MAKE_JOBS=8 .

# Run STAR from suite base image
docker run --rm biodepot/star-suite:latest

# Run Tier A smoke tests (builds/uses test-tier-a image)
./scripts/docker/run_smokes_tier_a.sh

# Run Tier B smoke tests (builds/uses test-tier-b image; requires fixtures)
./scripts/docker/run_smokes_tier_b.sh
```

### Fixture mount for Tier B

Tier B tests require data under `/storage`. Mount your fixture root:

```bash
docker run --rm -v /path/to/your/data:/storage biodepot/star-suite:test-tier-b bash -c "tests/run_cbub_regression_test.sh"
```

By default, `./scripts/docker/run_smokes_tier_b.sh` uses `STORAGE=/storage`.
Set `STORAGE=/path` to override (script uses it for the `-v` mount).

Expected layout: `/storage/A375`, `/storage/flex_filtered_reference`, etc. See `plans/docker_plan.md` for full fixture roots.

### STAR_BIN override

Smoke tests honor `STAR_BIN` to decouple from source-relative paths. Docker smoke wrappers set `STAR_BIN=/usr/local/bin/STAR` automatically.

### Validation

See [docs/docker_validation.md](docs/docker_validation.md) for the latest portability check results.

## Module Reference

This section documents the key features and flags for each module. For standard STAR flags not listed here, see `core/legacy/README.md`. Core additions are listed above in [Core Additions over STAR 2.7.11b](#core-additions-over-star-2711b).

### Flex

See [flex/README_flex.md](flex/README_flex.md) for the full pipeline reference.

From STAR Suite 1.9.4, STAR-Flex assigns each read to its probe from a half-probe (H1X2) hash cache and aligns nothing. Exact probe matches, and reads with at most one mismatch in each 25-base half of the probe, are resolved from the cache; halves that point to different probes are rejected as ambiguous. `--flex yes` selects this route by default and requires the cache, which is built once per probe set with `--runMode hashCacheGenerate --hashCacheTiers H0,H1X2` (see `hashCacheTiers` in the parameter reference).

The earlier alignment-based routes are **legacy**: probes embedded as pseudo-chromosomes in a hybrid reference and resolved by STAR's aligner, the alignment-validated H0/H1 cache, and BAM output with CB/UB tags or Y-chromosome splitting. They remain available with `--flexLegacy yes`, only to reproduce results from earlier releases.

Key flags:
- `--flex yes`: Enable Flex pipeline (half-probe route by default).
- `--soloHashScreenFile`: Half-probe (H1X2) cache; required with `--flex yes`.
- `--flexLegacy yes`: Permit a legacy alignment-based Flex route (reproducing earlier releases only).
- `--soloSampleWhitelist`: TSV mapping sample tags to labels.
- `--soloFlexAllowedTags`: TSV of the sample tags to call (the manuscript runs pass the sample whitelist here too).
- `--soloFlexCellCaller tag-aware` (default): calls tags that share a sample label as one sample, keeps CB16+TAG8 cell identities, and estimates cell counts itself; it rejects legacy expected-cell options such as `--soloFlexExpectedCellsPerTag`, which only `legacy` uses.
- `--soloProbeList`: Probe gene list (auto-detected from index if omitted).
- `--soloSampleProbes`: 10x probe barcode sequences file.

Features:
- Sample tag detection, 1MM pseudocount correction for CBs, clique-based UMI deduplication, and occupancy filtering.
- Y-chromosome splitting was tested on the legacy BAM route (`tests/TEST_REPORT_Y_SPLIT_FLEX.md`); the default 1.9.4 route writes no BAM.

#### Flex Parity: CR9-Projected Leiden UMAP

Using a fixed CR9 embedding removes the visual ambiguity from independently fit UMAPs. When full-align and no-align are both projected into the same CR9 PCA/UMAP space, they use the same 13 CR9 Leiden clusters and agree almost perfectly on shared cells: projected-label ARI `0.9979`, NMI `0.9967` on `20,315` shared cells.

| CR9 Reference | STAR-Flex Full Projected To CR9 | STAR-Flex No-Align Projected To CR9 |
|---|---|---|
| ![CR9 reference Leiden UMAP](docs/images/flex_parity/umap_sc2300771_cr9_reference.png) | ![STAR-Flex full projected to CR9 Leiden UMAP](docs/images/flex_parity/umap_sc2300771_fullalign_projected_to_cr9.png) | ![STAR-Flex no-align projected to CR9 Leiden UMAP](docs/images/flex_parity/umap_sc2300771_noalign_projected_to_cr9.png) |

### Visium HD (STARgrid)

STARgrid is the Visium HD pipeline of STAR Suite. It takes the reads of a
slide to count matrices at 2, 8 and 16 micrometres under four resolution
policies (strict, soft expected, hard and gated hard), for 3' gene expression
(`--soloSpatialGexIntegrated yes`, reads aligned to a genome) or Flex
(`--soloSpatialFlexIntegrated yes`, reads assigned to probes). Registration of
the tissue image, nucleus checks and the manuscript's result tables are in
[BioDepot/stargrid](https://github.com/BioDepot/stargrid).

`scripts/run_visium_hd.sh` runs STARgrid with the options used for the
manuscript, and the Launchpad recipe **STARgrid Visium HD** (`star_visium_hd`)
fills in the same command. You need:

- STAR Suite 1.12.2 or later (a release package or a build of this
  repository) and a clone of this repository for the scripts;
- `visium_hd_v1.slide` from a Space Ranger installation
  (`lib/python/cellranger/barcodes/`; the same file in Space Ranger 3.0.0,
  4.0.1 and 4.1.0). The barcode layout of the slide is 10x Genomics reference
  data and is not redistributed here;
- for 3' gene expression, a STAR genome index of the reference;
- for Flex, the slide's probe set CSV and the GTF of its reference. The probe
  cache is built from them once, which needs g++, about 30 GB of memory and
  30 GB of disk, and takes a few minutes.

```bash
SLIDE=/path/to/spaceranger-4.1.0/lib/python/cellranger/barcodes/visium_hd_v1.slide

# 3' gene expression
scripts/run_visium_hd.sh --mode gex --fastq-dir fastqs/ --slide "$SLIDE" \
    --genome-dir /path/to/star_index --out-dir run_gex --threads 16

# Flex
scripts/run_visium_hd.sh --mode flex --fastq-dir fastqs/ --slide "$SLIDE" \
    --flex-reference flex_reference --probe-set probe_set.csv --gtf genes.gtf.gz \
    --out-dir run_flex --threads 16
```

The script writes the barcode inputs to `run_gex/barcode_inputs` (pass
`--contract` to reuse them), counts the read pairs, runs STAR and keeps a log
in `run_visium_hd.log`. The matrices are in
`run_gex/SpatialGex.out/<policy>/square_002um`, `square_008um` and
`square_016um` (`SpatialFlex.out` in Flex mode), in Matrix Market format.
`--dry-run` prints the commands without running them; `--help` lists the
options.

Registration of the tissue image, the second stage of STARgrid, has the
Launchpad recipe **STARgrid Visium HD registration**
(`star_visium_hd_registration`). It needs a checkout of
[BioDepot/stargrid](https://github.com/BioDepot/stargrid) (`--stargrid`, or
`STARGRID_REPO`) with its C++ tools built, Cellpose-SAM, the slide's images and
layout file, and the counts of the first stage. It gives the position of every
2, 8 and 16 micrometre bin on the image
(`registered/positions_{002,008,016}um.parquet`). The recipe fills in
`scripts/run_visium_hd_registration.sh`, which passes its options to
`scripts/run_registration.sh` of that checkout.

STAR checks at the start that the output folder's file system has room for
its temporary files: about 170 GB for the 474 million read pairs of the
ovarian 3' slide and 255 GB for a Flex slide of 721 million read pairs.
Holding everything in memory would take about 205 and 310 GB; with less, the
spatial step spills to disk (`--memory-fraction`, default 0.5 of the available
memory), and it needs at least 9 GB, plus the genome index in 3' mode.

On 100,000-read subsets of the ovarian 3' slide and the colorectal Flex slide
of the manuscript, the script's matrices are identical to those of the
commands recorded for the manuscript, and the barcode inputs and probe cache
it builds are byte-identical to the ones used there. To reproduce a slide of
the manuscript from its public data, from the download to the registered
image, and check the matrices against ours, see
[Reproduce a slide](https://github.com/BioDepot/stargrid#reproduce-a-slide)
in BioDepot/stargrid; its
[`docs/DATASETS.md`](https://github.com/BioDepot/stargrid/blob/main/docs/DATASETS.md)
lists every dataset.

### SLAM

Version 1.13.3 corrects posterior estimates in both default SLAM tables. [SLAM release notes and migration details](docs/RELEASE_NOTES_v1.13.3.md)

See [slam/docs/SLAM_COMPATIBILITY_MODE.md](slam/docs/SLAM_COMPATIBILITY_MODE.md) and [slam/docs/SLAM_seq.md](slam/docs/SLAM_seq.md).

Integrated SLAM-seq quantification with paired-end support, GRAND-SLAM parity,
count-binomial output, and tximport-ready TranscriptVB gene counts:

Key flags:
- `--slamQuantMode 1`: Enable SLAM quantification.
- `--slamGrandSlamOut 1`: Generate GRAND-SLAM compatible output.
- `--slamCbOut 1 --slamCbFormat star|ezbakr`: Generate model-ready count-binomial output.
- `--slamMinCallableLength 30`: Require a minimum callable post-trim/overlap-consensus evidence length for SLAM transition statistics.
- `--slamCompatMode gedi`: Enable GEDI compatibility (intronic classification, lenient overlap, overlap weighting).
- `--slamCompatIntronic`, `--slamCompatLenientOverlap`: Fine-grained compat control.
- `--autoTrim variance`: Variance-based detection of artifact-prone read ends.
- `--slamTrim5p`, `--slamTrim3p`, `--slamCompatTrim5pMate1`, `--slamCompatTrim3pMate1`, `--slamCompatTrim5pMate2`, `--slamCompatTrim3pMate2`: Manual SE/PE trim guards.
- `--slamErrorRateFromBlank 1`: Seed error rate from a blank (e.g. no4sU) sample.
- `--outFileNamePrefixAuto 1`: Derive sample name from first FASTQ and route outputs into subdirs.
- `--slamDumpBinary 1 --slamDumpWeights 1`: Emit binary dumps for offline re-quantification with `slam_requant`.

Features:
- Gene-strand-aware counts and NTR posterior summaries for binomial and beta-binomial mixtures. Sample conversion-rate estimation is available with `--slamConvRateMode auto`.
- Paired-end transition coordinate handling with overlap consensus before counting.
- Fixed 2026-05 PE smoke trims for the NW panel: SE R1 `8/12`; PE R1 `8/13`, R2 `19/14`.
- Auto-trimming: variance-based detection of artifact-prone read ends.
- QC: comprehensive interactive HTML reports for T->C rates and error modeling.
- Batch layout organizes outputs into `alignments/`, `counts/`, `qc/`, `y_separated/`.
- Binary dump format documented in `slam/docs/SLAM_DUMP_FORMAT.md`.
- Reproducible PE smoke and production runbooks: `docs/RUNBOOK_SLAM_PE_100K_SMOKE.md`,
  `docs/RUNBOOK_SLAM_PE_DESEQ2_COUNT_SURFACES.md`, and
  `docs/RUNBOOK_SLAM_PE_PRODUCTION.md`.

### STAR-perturb / CR-Compat

See [docs/feature_barcodes.md](docs/feature_barcodes.md) and [docs/CRISPR_FEATURE_CALLING_IMPLEMENTATION_SUMMARY.md](docs/CRISPR_FEATURE_CALLING_IMPLEMENTATION_SUMMARY.md).

CR-compatible Solo behavior with integrated CRISPR feature calling:

Key flags:
- `--pfMultiConfig`: Cell Ranger-style multi processing with feature libraries.
- `--defaultCrCompat yes`: Apply the CR-compat perturb defaults bundle.
- `--dynamicThreadInterface 1`: Enable STAR/PF permit coordination.
- `--dynamicThreadConstMapPermits 32`: Start with full map-side permit budget.
- `--crAssignConsumerThreads 32`: Provision PF worker pool to full host budget.
- `--crAssignSearchThreads 1`: Per-consumer search-thread mode.
- `--crAssignUmiDedup connected|legacy|unique|corroborated|quality|quality-drop|weighted` selects feature UMI correction before calling. The default is `connected`, including with `--defaultCrCompat yes`. See [rules, recipes and verification](docs/feature_barcodes.md#feature-umi-correction).
- With `--crAssignUmiDedup unique`, STAR keeps distinct raw guide UMIs separate. For each corrected cell barcode and identical UMI, it gives one count to the guide with the most reads and drops ties for first. See [deterministic guide assignment](docs/feature_barcodes.md#deterministic-guide-assignment).
- Use `--crAssignUmiDedup quality-drop` to break read-count ties by mean UMI Phred and then mean guide Phred. Use `--crAssignUmiDedup quality` with `--crAssignUmiSeed` to draw among any remaining leaders. See [quality tie rules](docs/feature_barcodes.md#quality-tie-rules).
- With `--crAssignUmiDedup weighted`, STAR draws one guide per corrected cell barcode and identical raw UMI in proportion to read support. `--crAssignUmiSeed` selects a reproducible draw (default `0`). See [weighted guide assignment](docs/feature_barcodes.md#weighted-guide-assignment).
- `--crAssignGuideAnchor auto|exact` independently controls the [adjacent guide pattern check](docs/feature_barcodes.md#guide-anchor-matching). The default `auto` preserves the configured search.
- `--crAssignBarcodePrior matched|exact` and `--crAssignBarcodePseudocount` control [feature-library cell barcode rescue](docs/feature_barcodes.md#cell-barcode-rescue). Defaults are `matched` and `1`.
- `--crMinUmi`: Minimum UMI threshold for CRISPR feature calling (default `3`; `--defaultCrCompat yes` sets `10`; the A375 benchmark used `10` and the MSK LARRY library `2`).
- `--soloStrand`: Must match the gene-expression library: `Forward` for 10x 3', `Reverse` for 10x 5' libraries sequenced from read 2 only (Cell Ranger chemistry `SC5P-R2*`, e.g. A375).
- `--soloCrGexFeature`: Control merged GEX source (`auto`, `gene`, `genefull`).
- `--soloCrMode CR`: Enable CR-compatible single-cell behavior.
- `--crChemistry`: Barcode chemistry (`auto`, `NXT`, `TRU`). Default `auto` enables per-library auto-detection. Mixed NXT/TRU experiments are handled automatically; per-library overrides via the `star_chemistry` column in `--pfMultiConfig`.

Recommended execution profile (32-thread host):

```bash
--runThreadN 32 --dynamicThreadInterface 1 --dynamicThreadConstMapPermits 32 \
--dynamicThreadTelemetry 1 --crAssignConsumerThreads 32 --crAssignSearchThreads 1
```

Standalone tool (`star_feature_call`):
- `--compat-perturb`: CR9-compatible output layout (`crispr_analysis/`).
- `--feature-ref`, `--whitelist`, `--fastq-dir`, `--output-dir`: FASTQ -> MEX -> calls.
- `--call-only --mex-dir`: call_features-only pass on existing MEX.
- `--emptydrops-use-fdr`, `--min-umi`, `--ratio-test`: calling controls.

### STAR-perturb add-ons: split-pool and PIP RNA (experimental)

New in 1.13.0. Two modes count gene expression for single-cell libraries
whose cell barcode is not one whitelist segment followed by a UMI. They are
experimental add-ons for STAR-perturb.

| | Split-pool barcoding | PIP |
| --- | --- | --- |
| Mode | `--soloSplitseqMode Fixed` | `--soloPipseqMode Illumina` |
| Libraries | Split-pool (SPLiT-seq style) RNA: two to four barcode rounds at fixed positions on the barcode read, and a UMI | The newer PIP chemistry: a four-tier cell barcode and a three-base binning index, no UMI |
| Counting | Shared GEX multimapper rescue, then unique-gene UMI counting on the decoded cell barcode | Transcripts estimated per cell and gene from binning indices and fragment ends, following the published description of the chemistry |
| Cell calling | `EmptyDrops_CR` unless another `--soloCellFilter` is given | the same |
| Barcode lists | Your own, or the v3 lists in `share/star-suite/barcode_lists/splitseq_v3/` | Your own, or the set in `share/star-suite/barcode_lists/pipseq_readderived/` |
| Tools | `scripts/make_splitseq_lists.py` | `scripts/make_pipseq_tier_lists.py`, `scripts/make_pipseq_reference_gtf.py` |
| Launchpad recipe | `star_splitseq_rna` | `star_pipseq_rna` |
| Runbook | [docs/SPLITSEQ_RNA.md](docs/SPLITSEQ_RNA.md) | [docs/PIPSEQ_RNA.md](docs/PIPSEQ_RNA.md) |

What "experimental add-on" means here:

- **RNA only.** Each mode writes the gene-expression matrices of one library
  (`Solo.out/<feature>/raw` and `filtered`). Guide capture, `--pfMultiConfig`,
  the `crispr_analysis/` outputs and the Cell Ranger-compatible layout are not
  connected to these modes. For a perturbation screen on these platforms the
  guide library has to be processed separately; Parse v3 CRISPR Detect and
  PIP-seq guide libraries have guide counters, below.
- **STAR's own rules.** Alignment, gene assignment and cell calling are
  STAR's. Neither mode reproduces a kit vendor's pipeline or its
  cell-selection rule, and the cell caller is not tuned for these assays.
- **Checked on few libraries.** The checks are listed below; the runbooks give
  the figures with their sampling and limits.
- **May change.** Option names, defaults and outputs can change in a later
  release.

The barcode lists are packaged with every release. Each folder has a
`PROVENANCE.md` with the source, the checksums and what was checked on data.
The split-pool lists are written from the on-list and replacement list of the
kallisto-bustools documentation (BSD-2-Clause). The PIP set was read off the
barcode reads of one public library; it is not a manufacturer's list.

Checked so far:

- **Split-pool, annotation.** On the first 100,000 read pairs of the public
  IGVF library IGVFDS5482QPWM, all 94,999 accepted reads that carry the
  submitter's barcode and UMI annotation agree with it.
- **Split-pool, one v3 library at full depth** (GEO GSE352893, 97.5 million
  read pairs, 5.5 minutes on 16 threads). All 16,818 deposited cells are among
  the barcodes counted. Total counts per deposited cell are 0.88 of the
  deposited totals (Pearson 0.9987). Per-gene totals correlate at 0.908
  (0.970 on log counts); the deposit used another annotation. 64.8% of the
  reads have a valid barcode; in the first 2 million pairs, about a quarter
  of the barcode reads show no linker.
- **Split-pool, decoding on other libraries.** On the first reads of seven
  other public libraries whose records name the same kit, four decode at 83
  to 85%. Three do not fit the layout as supplied (69%, 27% and 0%) and were
  not followed up.
- **PIP, one library with a deposited matrix** (GEO GSE295097, 180 million
  read pairs, 8 minutes on 16 threads, 34 GB). 93.2% of the reads have an
  accepted barcode, and all 5,675 deposited cell labels have counts. With
  `GeneFull_Ex50pAS` on the mode's reference, measured before reads past a
  gene end were counted (`--soloPipseqGeneEnd Reject` gives the same counts),
  per-cell totals are 6.3% above
  the deposited ones (Pearson 0.9997 on log10 totals) and per-gene totals
  correlate at 0.956 on log(1 + count).

Not covered: guide reads inside either RNA mode (Parse v3 CRISPR Detect and
PIP-seq guide libraries have separate counters, below); split-pool kits newer than the v3
chemistry; split-pool reads whose linker is displaced (positions are fixed);
BAM output in the split-pool mode; the older PIP chemistry with a 12-base UMI.

Tests: `make -C core/legacy/source test_SplitSeq test_PipSeq`,
`tests/run_perturb_addons_contract.sh` (both modes from FASTQ to matrices on
generated inputs, and the list and reference tools),
`mcp_server/tests/test_star_splitseq_pipseq_recipes.py` (the recipes, run on
generated reads with the packaged lists) and
`tests/run_perturb_addons_100k_regression.sh` (each mode on the first 100,000
read pairs of a public library, against pinned matrices and metrics).

#### Parse CRISPR Detect guide libraries (experimental)

`scripts/count_splitseq_guides.py` counts a Parse v3 CRISPR Detect guide
library apart from the RNA run, one physical sublibrary at a time. Build it
with `make splitseq-guide-counts`. It writes a table of reads and UMIs for each
cell and guide and calls each guide on its own with two settings: the reads a
UMI needs (`--min-family-reads`, also accepted as `--crsp_read_thresh`) and the
UMIs a guide needs (`--min-guide-umis`, also `--crsp_tscp_thresh`). A cell can
receive several guides this way. `--cells` restricts counting to a list of
canonical 24-base cell barcodes.

For a screen analysed as one guide per cell, `--mex-dir` also writes the UMI
counts as a matrix. `call_features` (process_features) then gives each cell
its top guide when that guide has at least `-m` UMIs and at least
`--min-ratio` times the UMIs of the second guide; otherwise the cell is a
`Multiplet` or `Unassigned`:

```bash
python3 scripts/count_splitseq_guides.py \
  --r1 guide_R1.fastq.gz --r2 barcode_R2.fastq.gz \
  --whitelist-dir share/star-suite/barcode_lists/splitseq_v3/48_wells \
  --panel guides.csv.gz --cells cells.txt \
  --umi-family-policy directional --calling-policy absolute --crsp_read_thresh 3 \
  --output guide_counts.tsv --mex-dir guide_mex
core/features/process_features/call_features -m 3 -f 0 --min-ratio 2 guide_mex guide_calls
```

These values are an example, not a default: the right read and UMI settings
depend on the library, so try a few and compare the outputs.
`guide_calls/feature_call_details.csv` lists each cell's top and second
guides, their UMIs and the ratio, so other ratios and UMI settings can be
read from one run. Cell calling for the RNA library stays `EmptyDrops_CR`.
Details and the counter's own rules:
[docs/SPLITSEQ_RNA.md](docs/SPLITSEQ_RNA.md#parse-crispr-detect-guide-libraries).
Tests: `tests/test_splitseq_guide_counts.py` and
`tests/multi_feature/test_larry_dominant_calling.sh`, both run in the image
build.

#### PIP-seq guide libraries (experimental)

`scripts/count_pipseq_guides.py` counts the reads of a PIP-seq guide library
for each cell and guide, apart from the RNA run. Build it with
`make pipseq-guide-counts`. It decodes the barcode read with the RNA mode's
decoder, so a read's cell is the barcode the RNA run writes, and finds the
spacer in the guide read from a target sequence (or the read start) and a
displacement, as in the published direct-capture reference format. The
count is reads per cell and guide, as documented for direct capture;
`--mex-dir` writes a matrix for the same `call_features` dominance rule.
No public guide library from a current kit was found, so it is tested on
generated reads only. Details:
[docs/PIPSEQ_RNA.md](docs/PIPSEQ_RNA.md#guide-libraries). Test:
`tests/test_pipseq_guide_counts.py`, run in the image build.

### OCM scRNA-seq

See [docs/RUNBOOK_SCRNA_OCM_CR_COMPAT.md](docs/RUNBOOK_SCRNA_OCM_CR_COMPAT.md),
[docs/RUNBOOK_SCRNA_OCM_MULTI_MEX_MATERIALIZER_IMPLEMENTATION_20260519.md](docs/RUNBOOK_SCRNA_OCM_MULTI_MEX_MATERIALIZER_IMPLEMENTATION_20260519.md),
and [docs/RUNBOOK_JAX_SCRNASEQ02_OCM_20260518.md](docs/RUNBOOK_JAX_SCRNASEQ02_OCM_20260518.md).

OCM is treated as a CR-compatible GEX run with an effective sample-aware cell
barcode, not as a guide-feature library. In production, STAR derives an OCM tag
from bases 8-9 of the raw 16 bp barcode, appends the internal TAG8 suffix before
barcode correction/counting, runs per-sample CR-compatible EmptyDrops after the
OCM split, and later strips that suffix from Cell Ranger-compatible output
labels.

Key flags:
- `--ocmMultiEnable yes`: emit OCM multi-compatible outputs.
- `--ocmMultiConfig <config.csv>`: Cell Ranger multi-style config with
  `[samples]` and `ocm_barcode_ids`.
- `--ocmMultiBarcodeMode flex`: production mode; count on `CB16+OCM_TAG8`.
- `--ocmMultiOutputCompat cellranger`: writes `outs/multi`,
  `outs/per_sample_outs`, and downstream `samples/<sample>/run/outs` mirrors.
- `--soloFeatures GeneFull Velocyto`: expression and velocity surface used by
  the downstream h5ad/CellBender path.
- `--soloCellFilter None`: current split-before-ED OCM production mode; the
  native OCM materializer applies CR-compatible EmptyDrops separately per OCM
  sample.

OCM production should also use the dataset-specific whitelist family, the
MSK/UCSF GRCh38 2024-A STAR reference, and Y-removal for KOLF2-derived JAX
samples.

### QC Outputs

- **SLAM QC** (`--slamQcReport <prefix>`): Interactive HTML report (`.html`) and JSON metrics (`.json`) for T->C conversion rates, variance analysis, and trimming overlays.
- **FlexFilter QC** (`flexfilter_summary.tsv`): Cell calling statistics (EmptyDrops/OrdMag), cell counts, UMI thresholds, and filtering rates per sample.

## Sample Commands

**Core alignment:**

```bash
core/legacy/source/STAR \
  --runMode alignReads \
  --genomeDir /path/to/genome_index \
  --readFilesIn reads.fq.gz \
  --outFileNamePrefix out/ \
  --outSAMtype BAM SortedByCoordinate \
  --outSAMattributes NH HI AS nM MD
```

**Batch mode (bulk, single-pass, SE):**

```bash
core/legacy/source/STAR \
  --runMode alignReads \
  --genomeDir /path/to/genome_index \
  --readFilesIn A_R1.fq.gz,B_R1.fq.gz \
  --outFileNamePrefix /path/to/out_root/ \
  --outFileNamePrefixAuto 1 \
  --batchMode 1 \
  --outSAMtype BAM SortedByCoordinate
```

**Batch mode (bulk, single-pass, PE):**

```bash
core/legacy/source/STAR \
  --runMode alignReads \
  --genomeDir /path/to/genome_index \
  --readFilesIn A_R1.fq.gz,B_R1.fq.gz A_R2.fq.gz,B_R2.fq.gz \
  --outFileNamePrefix /path/to/out_root/ \
  --outFileNamePrefixAuto 1 \
  --batchMode 1 \
  --outSAMtype BAM SortedByCoordinate
```

**Flex Mode (10x Fixed RNA Profiling):**

```bash
core/legacy/source/STAR \
  --runMode alignReads \
  --genomeDir /path/to/flex_index \
  --readFilesIn reads_R2.fq.gz reads_R1.fq.gz \
  --flex yes \
  --soloHashScreenFile /path/to/flex_h01x2_cache.half.khash \
  --soloType CB_UMI_Simple \
  --soloCBwhitelist /path/to/737K-fixed-rna-profiling.txt \
  --soloSampleWhitelist sample_whitelist.tsv \
  --outFileNamePrefix output/
```

**SLAM Mode (Standard):**

```bash
core/legacy/source/STAR \
  --runMode alignReads \
  --genomeDir /path/to/genome_index \
  --readFilesIn reads.fq.gz \
  --outFileNamePrefix out/ \
  --outSAMtype BAM SortedByCoordinate \
  --outSAMattributes NH HI AS nM MD \
  --slamQuantMode 1 \
  --slamSnpBed /path/to/snps.bed
```

**SLAM Mode (GEDI Compatibility):**

```bash
core/legacy/source/STAR \
  --runMode alignReads \
  --genomeDir /path/to/genome_index \
  --readFilesIn reads.fq.gz \
  --slamQuantMode 1 \
  --slamCompatMode gedi \
  --autoTrim variance \
  --outFileNamePrefix output/
```

**SLAM PE 100K smoke (R1-only SE vs R1/R2 PE):**

```bash
bash scripts/run_slam_100k_se_pe_smoke.sh \
  --sample ARID1A-no4su_S50 \
  --sample ARID1A-6h-1_S43 \
  --threads 16
```

**SLAM PE production panel (safe dry-run default):**

```bash
bash scripts/run_slam_prod_set.sh \
  --pilot \
  --dry-run \
  --globus-dst-endpoint 61fb8b9a-9b52-456e-928c-30c0fb0140bf \
  --globus-dst-root SLAM-seq-PE-results
```

**SLAM Batch Mode (blank-first, SE/PE):**

```bash
core/legacy/source/STAR \
  --runMode alignReads \
  --genomeDir /path/to/genome_index \
  --readFilesIn blank_R1.fq.gz,0h_R1.fq.gz,6h_R1.fq.gz,24h_R1.fq.gz \
  --outFileNamePrefix /path/to/out_root/ \
  --outFileNamePrefixAuto 1 \
  --slamQuantMode 1 \
  --slamBatchMode 1 \
  --slamErrorRateFromBlank 1 \
  --slamSnpBed /path/to/snps.bed
```

For paired-end, pass **two comma-separated mate lists**:
`--readFilesIn blank_R1.fq.gz,0h_R1.fq.gz,... blank_R2.fq.gz,0h_R2.fq.gz,...`

**STAR-perturb (integrated CR-compat mode):**

The gene-expression FASTQs go in `--readFilesIn` (cDNA read first); the feature
libraries are listed in `--pfMultiConfig`. The option set below is the one used
for the manuscript's Perturb-seq benchmarks
([docs/PAPER_BENCHMARK_METHODOLOGY.md](docs/PAPER_BENCHMARK_METHODOLOGY.md)
Section 1.6); explicit options take precedence over the `--defaultCrCompat`
bundle, which on its own would select `Rescue` multimappers and
`Gene GeneFull` and sets no strand.

```bash
core/legacy/source/STAR \
  --runMode alignReads \
  --runThreadN 32 \
  --genomeDir /path/to/index \
  --readFilesIn gex_R2.fastq.gz gex_R1.fastq.gz \
  --readFilesBgzfMode auto \
  --pfMultiConfig /path/to/multi_config.csv \
  --soloType CB_UMI_Simple \
  --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 12 \
  --soloBarcodeReadLength 0 \
  --soloCBwhitelist /path/to/gex_whitelist.txt \
  --soloStrand Forward \
  --clipAdapterType CellRanger4 --clip3pPolyG yes \
  --alignEndsType Local --chimSegmentMin 1000000 \
  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
  --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR \
  --soloMultiMappers Unique --soloCrMultimapRescue yes \
  --soloCellFilter EmptyDrops_CR --soloCbUbRequireTogether no \
  --soloFeatures GeneFull --soloCrGexFeature genefull \
  --crMinUmi 10 \
  --dynamicThreadInterface 1 \
  --dynamicThreadConstMapPermits 32 \
  --crAssignSearchThreads 1 \
  --outSAMtype None \
  --outFileNamePrefix /path/to/outs/
```

Use `--soloStrand Reverse` (and omit `--clip3pPolyG` if the data are not
two-colour NovaSeq/NextSeq) for 10x 5' libraries sequenced from read 2 only,
such as the A375 benchmark.

**OCM scRNA-seq (native composite barcode mode):**

```bash
core/legacy/source/STAR \
  --runMode alignReads \
  --runThreadN 16 \
  --genomeDir /storage/autoindex_110_44/bulk_index \
  --readFilesIn "${R2_FILES}" "${R1_FILES}" \
  --readFilesCommand zcat \
  --outFileNamePrefix /path/to/library/run/ \
  --outSAMtype BAM Unsorted \
  --emitNoYBAM yes \
  --emitYNoYFastq yes \
  --clipAdapterType CellRanger4 \
  --clip3pPolyG yes \
  --soloType CB_UMI_Simple \
  --soloCBstart 1 --soloCBlen 16 \
  --soloUMIstart 17 --soloUMIlen 12 \
  --soloCBwhitelist /storage/scRNAseq_output/whitelists/3M-3pgex-may-2023_TRU.txt \
  --soloInlineCBCorrection yes \
  --soloCellFilter None \
  --soloFeatures GeneFull Velocyto \
  --soloCrGexFeature genefull \
  --soloCrMultimapRescue yes \
  --ocmMultiEnable auto \
  --ocmMultiConfig /path/to/cellranger_multi_config.csv \
  --ocmMultiBarcodeMode flex \
  --ocmMultiOutputCompat cellranger
```

**STAR-perturb (standalone feature pipeline):**

```bash
core/legacy/source/star_feature_call \
  --compat-perturb \
  --feature-ref /path/to/feature_reference.csv \
  --whitelist /path/to/whitelist.txt \
  --fastq-dir /path/to/feature_fastqs \
  --filtered-barcodes /path/to/filtered_barcodes.tsv \
  --output-dir /path/to/feature_out \
  --emptydrops-use-fdr \
  --min-umi 10
```

**STAR-perturb add-on: split-pool RNA (experimental):**

Positions and lists are given for round 1, round 2 and round 3 in that order.
The layout below is the v3 short-linker chemistry; other layouts and the list
format are in [docs/SPLITSEQ_RNA.md](docs/SPLITSEQ_RNA.md).

```bash
L=share/star-suite/barcode_lists/splitseq_v3/48_wells   # 96_wells for a 96-well round 1
core/legacy/source/STAR \
  --genomeDir /path/to/genome_index \
  --readFilesIn cDNA_R1.fastq.gz barcode_R2.fastq.gz --readFilesCommand zcat \
  --soloSplitseqMode Fixed \
  --soloSplitseqCBposition 50_8 30_8 10_8 \
  --soloSplitseqUMIposition 0_10 \
  --soloSplitseqWhitelist $L/round1.tsv $L/round2.tsv $L/round3.tsv \
  --soloStrand Forward --outSAMtype None \
  --runThreadN 16 --outFileNamePrefix /path/to/output/
```

**STAR-perturb add-on: PIP RNA (experimental):**

The cDNA read (R2) is first and the barcode read (R1) second. The reference
and the tier lists are described in [docs/PIPSEQ_RNA.md](docs/PIPSEQ_RNA.md).

```bash
T=share/star-suite/barcode_lists/pipseq_readderived
core/legacy/source/STAR \
  --genomeDir /path/to/pipseq_ref/index \
  --readFilesIn R2.fastq.gz R1.fastq.gz --readFilesCommand zcat \
  --soloPipseqMode Illumina \
  --soloPipseqWhitelist $T/readderived_tier1.tsv $T/readderived_tier2.tsv \
                        $T/readderived_tier3.tsv $T/readderived_tier4.tsv \
  --soloFeatures GeneFull_Ex50pAS --soloStrand Forward --outSAMtype None \
  --runThreadN 16 --outFileNamePrefix /path/to/output/
```

## STAR Launchpad (Recipe Builder)

If you prefer not to assemble command lines by hand, STAR Launchpad is a
browser-based recipe builder served from the STAR-suite MCP server. Select a
workflow, fill in parameters through a guided form, and get a validated,
copy-pasteable shell command.

![STAR Launchpad screenshot](docs/images/launchpad/launch.png)

### Quick start

```bash
# Install dependencies (once)
pip install -r mcp_server/requirements.txt

# Start Launchpad + MCP on one port
bash scripts/launchpad_server.sh up

# Open in your browser
# http://localhost:8765/launchpad/
```

### MCP endpoints

When the server is running on port `8765`, the main endpoints are:

- `http://127.0.0.1:8765/launchpad/` — Launchpad UI
- `http://127.0.0.1:8765/` — MCP streamable-HTTP endpoint
- `http://127.0.0.1:8765/sse` — MCP SSE endpoint

### MCP client setup

Use the endpoint that matches your client. If the server is running on another
host or port, replace the URL accordingly.

#### VS Code / GitHub Copilot

VS Code and GitHub Copilot use MCP over HTTP. Add a workspace config at
`.vscode/mcp.json`:

```json
{
  "servers": {
    "starSuite": {
      "type": "http",
      "url": "http://127.0.0.1:8765/"
    }
  }
}
```

Then reload the VS Code window or use the MCP commands in the Command Palette
to restart the server listing.

#### Cursor

Cursor uses the SSE MCP endpoint. Add this to your Cursor MCP config:

```json
{
  "mcpServers": {
    "star-suite": {
      "url": "http://127.0.0.1:8765/sse"
    }
  }
}
```

If Cursor is already open, reload the window after updating the config.

#### Claude

Claude can register the server over streamable HTTP:

```bash
claude mcp add --transport http star-suite http://127.0.0.1:8765/
```

Useful follow-up commands:

```bash
claude mcp list
claude mcp get star-suite
```

If you are connecting from another machine, use the remote host or public URL
instead of `127.0.0.1`.

### What it does

1. **Pick a recipe** -- choose a workflow (e.g. A375 CR-compatible alignment).
2. **Fill the form** -- parameters are grouped by category with defaults
   pre-filled, descriptions as help text, and constraints shown inline.
3. **Validate** -- the server checks required fields, types, and constraint
   rules. Errors and warnings appear inline.
4. **Generate** -- get the full bash command, environment variable overrides,
   and a checklist of required input files.
5. **Copy and run** -- paste the command into your terminal.

On localhost, **Run in shell** starts the selected workflow. The portable
launcher and browser assets from 1.9.5.b are included here: use
`star-suite-launchpad --setup` once, then `star-suite-launchpad`. From this
source tree, use `python3 scripts/launchpad_cli.py` with the same options.

STAR 1.10 delegates the Multiome engine to Multiomics Suite. The pinned catalog's
legacy Multiome recipe requires an external STAR 1.9.5.b runtime; its managed
job checks reject the standalone STAR 1.10 executable. See
[Multiome ownership and compatibility](docs/LAUNCHPAD_MULTIOME.md).

Server, API and launcher details: [`mcp_server/README.md`](mcp_server/README.md)

## Codespaces Walkthroughs

STAR Suite includes GitHub Codespaces walkthroughs for the main module entry points.

Start here:
- [Codespaces walkthrough summary](docs/CODESPACES_DEMO_WALKTHROUGHS_20260312.md)
- [Codespaces overview](docs/codespaces/00_overview.md)

Ready now:
- [Optional setup: build the small demo reference](docs/codespaces/01_setup_reference.md)
- [Bulk demo](docs/codespaces/02_bulk.md)
- [SLAM demo](docs/codespaces/03_slam.md)
- [Single-cell fixture builder](docs/codespaces/04_single_cell_fixture.md)

Work in progress:
- [Perturb demo](docs/codespaces/05_perturb.md)
- [Flex demo](docs/codespaces/06_flex.md)

Helpful follow-up guides:
- [If you already use STAR or Cell Ranger](docs/codespaces/07_star_cellranger_users.md)
- [Using your own data](docs/codespaces/08_using_your_own_data.md)

## More Detail

- Core usage: [core/legacy/README.md](core/legacy/README.md)
- Flex pipeline: [flex/README_flex.md](flex/README_flex.md)
- SLAM compatibility: [slam/docs/SLAM_COMPATIBILITY_MODE.md](slam/docs/SLAM_COMPATIBILITY_MODE.md)
- SLAM methodology: [slam/docs/SLAM_seq.md](slam/docs/SLAM_seq.md)
- STAR-perturb feature docs: [docs/feature_barcodes.md](docs/feature_barcodes.md)
- STAR-perturb add-on, split-pool RNA (experimental): [docs/SPLITSEQ_RNA.md](docs/SPLITSEQ_RNA.md)
- STAR-perturb add-on, PIP RNA (experimental): [docs/PIPSEQ_RNA.md](docs/PIPSEQ_RNA.md)
- OCM scRNA-seq runbook: [docs/RUNBOOK_SCRNA_OCM_CR_COMPAT.md](docs/RUNBOOK_SCRNA_OCM_CR_COMPAT.md)
- Velocyto CR-compat policy runbook: [docs/RUNBOOK_VELOCYTO_CR_COMPAT_POLICY_20260519.md](docs/RUNBOOK_VELOCYTO_CR_COMPAT_POLICY_20260519.md)
- STAR Suite binary distribution: [docs/Star-binary-distribution.md](docs/Star-binary-distribution.md)
- STAR-perturb A375 parity report: [tests/crispr_feature_calling_comparison_report.md](tests/crispr_feature_calling_comparison_report.md)
- Cell Ranger multi smoke tool: [docs/cr_multi.md](docs/cr_multi.md)
- Docker validation: [docs/docker_validation.md](docs/docker_validation.md)
