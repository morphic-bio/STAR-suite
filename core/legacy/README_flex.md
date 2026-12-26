# STAR-Flex: Extended Features for 10x Flex and Trimming

This document describes the STAR-Flex fork, which extends upstream STAR with additional features.

> **STAR Suite 1.9.4:** `--flex yes` assigns reads to probes from a half-probe (H1X2) hash cache and aligns nothing; no genome index is loaded. The cache is required; build it once per probe set with `--runMode hashCacheGenerate --hashCacheTiers H0,H1X2`. The alignment-based routes described in parts of this document (pseudo-chromosome alignment, the alignment-validated H0/H1 cache, BAM output with CB/UB tags, Y-chromosome splitting) are **legacy** and need `--flexLegacy yes`; use them only to reproduce results from an earlier release. The maintained Flex reference is [flex/README_flex.md](../../flex/README_flex.md); current speed and concordance numbers are in the top-level [README Benchmarks](../../README.md#benchmarks).

## Overview

STAR-Flex extends STAR with additional features:

1. **Cutadapt-style trimming** (`--trimCutadapt Yes`) for **bulk RNA-seq** with perfect parity to Trim Galore/cutadapt v5.1. For legacy datasets processed with Trim Galore + cutadapt 3.2, enable `--trimCutadaptCompat Cutadapt3` (see [docs/cutadapt_3.2_parity_report.md](docs/cutadapt_3.2_parity_report.md)). This is a general-purpose trimming feature usable with any STAR workflow (bulk RNA-seq, single-cell, etc.). See [docs/trimming.md](docs/trimming.md) for details.

2. **Inline hash-based pipeline for 10x Genomics Flex** (Fixed RNA Profiling) samples using probes for transcript detection and RTL tags for multiplexing. In STAR Suite 1.9.4 each read is assigned to a probe from a precomputed half-probe (H1X2) cache: an exact 50-base match is resolved directly; otherwise each 25-base half is looked up in exact and single-mismatch tables, the other half is scored by fast Hamming distance, and the read is accepted when the whole probe has at most 10 mismatches. A read anchored by more than one probe, or otherwise ambiguous, is rejected, and no read is aligned. The cache is built once from a hybrid reference with the regular genome and a synthetic chromosome for each probe. Earlier releases aligned reads to that hybrid reference with the STAR alignment routines, using the genomic hits to confirm the match and detect off-probe noise; that is now the legacy route (`--flexLegacy yes`). The rest of the workflow diverges from the standard STAR solo workflow, largely due to the presence of RTL tags for multiplexing samples. Because these are on the same mate as the probe and not the cell barcode, STAR's barcode and UMI correction, and UMI deduping routines could not be used. Furthermore, the noise characteristics of Flex are different that the native STAR's multimapping ad emptyDrops functions could not be used. A fast inline path was created to handle Flex processing.

The Flex pipeline includes:
- **Sample tag detection** identifies multiplexed sample barcodes
- **Inline hash capture** stores CB/UMI/gene tuples directly in memory, in cell-barcode buckets
- **Cell Barcode (CB) correction** applies 1MM pseudocount-based correction (Cell Ranger compatible)
- **UMI correction** uses clique-based 1MM deduplication
- **Cell calling** with the tag-aware caller (`--soloFlexCellCaller tag-aware`, the default): OrdMag and EmptyDrops run once per sample, and tags given the same sample label are called together as one group. A Flex cell is its 16-base barcode together with its sample tag (CB16+TAG8)
- **GEM occupancy filtering** after all samples are called: the number of distinct sample tags seen per 16-base barcode is fitted with a zero-truncated Poisson, and barcodes above the 0.999 quantile are removed
- **MEX output** produces raw and per-sample filtered matrices

When `--flex no` (default), STAR behavior is identical to upstream.

## STAR-Flex Extras

This fork adds several features beyond upstream STAR:

### Bulk RNA-seq Features

- **[Cutadapt-Style Trimming](docs/trimming.md)**: Perfect parity with Trim Galore/cutadapt v5.1 for quality and adapter trimming. For legacy datasets trimmed with Trim Galore + cutadapt 3.2, enable `--trimCutadaptCompat Cutadapt3` (see [docs/cutadapt_3.2_parity_report.md](docs/cutadapt_3.2_parity_report.md)).

- **TranscriptVB (VB/EM) + Salmon parity workflow**: STAR-Flex can quantify transcripts with variational Bayes (VB, default) or EM, and can run Salmon in alignment mode for cross-tool parity checks.
  - **STAR TranscriptVB** (VB by default; set `--quantVBem 1` for EM):
    ```bash
    STAR \
      --runMode alignReads \
      --genomeDir /path/to/star_index \
      --readFilesIn R2.fastq.gz R1.fastq.gz \
      --readFilesCommand zcat \
      --quantMode TranscriptVB \
      --quantVBLibType A \
      --quantVBAutoDetectWindow 1000 \
      --quantVBem 0 \
      --outFileNamePrefix out/
    ```
  - **Generate transcriptome BAM for Salmon (alignment-mode quant)**:
    ```bash
    STAR \
      --runMode alignReads \
      --genomeDir /path/to/star_index \
      --readFilesIn R2.fastq.gz R1.fastq.gz \
      --readFilesCommand zcat \
      --quantMode TranscriptomeSAM \
      --outSAMtype BAM Unsorted \
      --outFileNamePrefix out_trbam/
    ```
    This produces `out_trbam/Aligned.toTranscriptome.out.bam`.
  - **Salmon VB in alignment mode** (requires `transcriptome.fa`):
    ```bash
    salmon quant \
      -t /path/to/transcriptome.fa \
      -l A \
      -a out_trbam/Aligned.toTranscriptome.out.bam \
      --useVBOpt \
      -o salmon_out
    ```
    For gene-level Salmon output, also pass a gene map: `-g tx2gene.tsv` (format `transcript_id<TAB>gene_id`).
  - **tximport-style gene counts in STAR** (DESeq2-friendly):
    ```bash
    STAR \
      --runMode alignReads \
      --genomeDir /path/to/star_index \
      --readFilesIn R2.fastq.gz R1.fastq.gz \
      --readFilesCommand zcat \
      --quantMode TranscriptVB \
      --quantVBgenesMode Tximport \
      --outFileNamePrefix out/
    ```
    This writes `out/quant.genes.tximport.sf` in the standard `quant.sf`-like schema.
  - **Testing and expected correlations**:
    - TranscriptVB vs Salmon (alignment-mode VB) parity tests: `tests/transcriptvb/salmon_parity_test.sh`
    - tximport parity tests (STAR vs R tximport, and CLI tool): `tests/tximport/star_tximport_e2e_test.sh`
    - On the JAX PE validation runs, gene-level correlations between STAR and Salmon tximport-style summaries are typically very high (Spearman/Pearson ~0.99+), and base-vs-auto (trimming) parity is expected to be ~1.0.

- **[SLAM-seq (STAR-SLAM)](docs/SLAM_seq.md)**: Integrated SLAM-seq quantification with GRAND-SLAM parity.
  - **Features**:
    - **Gene Quantification**: Full gene-level NTR estimation (Binomial/EM models).
    - **GRAND-SLAM Output**: Generates `<prefix>SlamQuant.grandslam.tsv` for seamless tool compatibility (`--slamGrandSlamOut 1`).
    - **Auto-Trimming**: Robust variance-based detection of artifact-prone read ends (`--autoTrim variance`).
    - **QC Reports**: Comprehensive HTML reports for T->C rates, error modeling, and trimming (`--slamQcReport`).
  - **Usage**:
    ```bash
    STAR \
      --runMode alignReads \
      --genomeDir /path/to/star_index \
      --readFilesIn reads.fastq.gz \
      --slamQuantMode 1 \
      --slamGrandSlamOut 1 \
      --autoTrim variance \
      --slamQcReport output/qc_report \
      --outFileNamePrefix output/
    ```
  - **Documentation**: See **[docs/SLAM_seq.md](docs/SLAM_seq.md)** for detailed theory, usage guide, and parameter reference.
  - **Benchmarks**: See [docs/SLAM_METHOD_TECHNICAL_NOTE.md](docs/SLAM_METHOD_TECHNICAL_NOTE.md) for parity benchmarks.

- **Samtools-style spill-to-disk BAM sorting** (`--outBAMsortMethod samtools`): Optional coordinate-sorting backend that uses a spill-to-disk strategy (bounded by `--limitBAMsortRAM`) to reduce temporary disk usage compared to STAR’s legacy bin-based sorter.
  - Rationale: the legacy STAR sorter partitions alignments into many genomic bins and can create large temporary files; the spill-to-disk sorter keeps in-memory buffers up to the RAM cap and only writes spill files as needed.
  - Usage:
    ```bash
    STAR \
      --runMode alignReads \
      --genomeDir /path/to/star_index \
      --readFilesIn R2.fastq.gz R1.fastq.gz \
      --readFilesCommand zcat \
      --outSAMtype BAM SortedByCoordinate \
      --outBAMsortMethod samtools \
      --outBAMsortingThreadN 8 \
      --limitBAMsortRAM 24000000000 \
      --outFileNamePrefix out/
    ```
  - Notes:
    - Default remains `--outBAMsortMethod star`.
    - Works with `--emitNoYBAM yes` / `--keepBAM yes`.

- **[Y-Chromosome BAM Split](docs/Y_CHROMOSOME_BAM_SPLIT.md)**: Split BAMs by Y-chromosome alignment. Developed for **Morphic requirements for KOLF cell lines** (not connected to Flex pipeline). Works with both bulk and single-cell workflows.

### Index-Time Features

- **[AutoIndex + CellRanger-style references](docs/autoindex_cellranger.md)**: Optional reference download + integrity verification, CellRanger-style FASTA/GTF formatting, and automatic index creation in `--genomeDir` (`--autoIndex`, `--forceIndex`, `--forceAllIndex`, `--cellrangerLegacyGtfFilter`). Parity is guaranteed for formatted input files (`genome.fa`/`genes.gtf`) only.

- **[Transcriptome FASTA Generation](#transcriptome-fasta-generation)**: Generate `transcriptome.fa` during index creation for Salmon quantification parity and TranscriptVB error modeling. Eliminates the need to run gffread/rsem-prepare-reference separately.

### Flex-Specific Features

- **[Flex Pipeline](docs/flex_methodology.md)**: Inline hash pipeline for 10x Genomics Flex (Fixed RNA Profiling) samples.

For complete parameter reference, see [docs/flex_parameters.md](docs/flex_parameters.md) (STAR-Flex-only flags) and upstream `README.md` (all other parameters).

For detailed technical documentation of the flex data flow and algorithms, see [docs/flex_methodology.md](docs/flex_methodology.md).

## Quick Start

Build the half-probe cache once per probe set, from a Flex reference index (see [Building References](#building-references)):

```bash
STAR --runMode hashCacheGenerate \
  --runThreadN 16 \
  --genomeDir /path/to/flex_index \
  --soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen 16 \
  --soloUMIstart 17 --soloUMIlen 12 --soloBarcodeReadLength 0 \
  --soloCBwhitelist /path/to/737K-fixed-rna-profiling.txt \
  --flex yes --soloFeatures Gene \
  --soloProbeList probe_list.txt \
  --soloSampleWhitelist sample_whitelist.tsv \
  --soloSampleProbes probe-barcodes-fixed-rna-profiling-rna.txt \
  --soloSampleProbeOffset 68 \
  --hashCacheTiers H0,H1X2 \
  --hashCacheOutput /path/to/flex_h01x2_sequence_cache.bin \
  --outSAMtype None \
  --outFileNamePrefix cache_run/
```

Then run Flex. This is the command used for the STAR Suite 1.9.4 benchmarks (see `docs/PAPER_BENCHMARK_METHODOLOGY.md` at the repository root, Section 1.6; input-reader options are listed there and in [flex/README_flex.md](../../flex/README_flex.md#quick-start)):

```bash
STAR \
  --runThreadN 32 --flex yes --flexPipeline yes --flexNoAlign 1 \
  --readFilesIn R2.fastq.gz R1.fastq.gz \
  --soloType CB_UMI_Simple --soloCBstart 1 --soloUMIstart 17 --soloCBlen 16 --soloUMIlen 12 \
  --soloBarcodeReadLength 0 --soloCBwhitelist /path/to/737K-fixed-rna-profiling.txt \
  --soloSampleWhitelist sample_whitelist.tsv --soloFlexAllowedTags sample_whitelist.tsv \
  --soloSampleProbes probe-barcodes-fixed-rna-profiling-rna.txt --soloSampleProbeOffset 68 \
  --soloProbeList probe_list.txt \
  --soloHashScreenFile /path/to/flex_h01x2_sequence_cache.bin \
  --soloFeatures Gene --soloCellFilter None --soloMultiMappers Rescue \
  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR \
  --soloStrand Unstranded --clipAdapterType CellRanger4 --alignEndsType Local --chimSegmentMin 0 \
  --soloKeysCompat cr --soloBucketMode ram --soloBucketCount 256 \
  --soloRunFlexFilter yes --soloFlexCellCaller tag-aware --soloCellFilterBootstrapThreads 32 \
  --soloFlexEdFdrThreshold 0.01 --outSAMtype None --outSJtype None --dynamicThreadInterface 1 \
  --outFileNamePrefix output/
```

The tag-aware caller rejects legacy expected-cell options such as `--soloFlexExpectedCellsPerTag`. No genome index is loaded when the command is count-only (`--outSAMtype None`, `--outSJtype None`, `--chimSegmentMin 0`, `--soloFeatures Gene`); otherwise `Log.out` reports `Flex count-only no-genome: not active` with the reason, and STAR loads the index given by `--genomeDir`.

### Example: Y-Chromosome BAM Split (legacy route)

Flex BAM output needs genomic alignment, so it runs only on the legacy route (`--flexLegacy yes`) with a Flex reference index. To split BAM output into Y and noY files:

```bash
STAR \
  --genomeDir /path/to/flex_reference \
  --readFilesIn R2.fastq.gz R1.fastq.gz \
  --readFilesCommand zcat \
  --soloType CB_UMI_Simple \
  --soloCBwhitelist /path/to/737K-fixed-rna-profiling.txt \
  --flex yes \
  --flexLegacy yes \
  --soloSampleWhitelist sample_whitelist.tsv \
  --soloProbeList probe_list.txt \
  --soloSampleProbes probe-barcodes-fixed-rna-profiling-rna.txt \
  --soloSampleProbeOffset 68 \
  --soloFlexOutputPrefix output/per_sample \
  --soloMultiMappers Rescue \
  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
  --soloUMIfiltering MultiGeneUMI_CR \
  --soloUMIdedup 1MM_CR \
  --soloFeatures Gene \
  --outSAMtype BAM SortedByCoordinate \
  --emitNoYBAM yes \
  --outFileNamePrefix output/
```

This produces:
- `output/Aligned.sortedByCoord.out_Y.bam` - Reads with any Y-chromosome alignment
- `output/Aligned.sortedByCoord.out_noY.bam` - Reads with no Y-chromosome alignments
- Primary BAM (`output/Aligned.sortedByCoord.out.bam`) is suppressed by default

To emit a read-name list for FASTQ filtering (with or without Y/noY BAMs):

```bash
STAR \
  ... \
  --emitYReadNames yes \
  --outFileNamePrefix output/
```

This writes `output/Aligned.out_Y.names.txt` by default (override with `--YReadNamesOutput`).

To emit Y/noY FASTQ files directly during alignment:

```bash
STAR \
  ... \
  --emitYNoYFastq yes \
  --emitYNoYFastqCompression gz \
  --outFileNamePrefix output/
```

This creates FASTQs named after the input files, with `_Y` / `_noY` inserted before the last `_R1` or `_R2`.
For example, `Sample_R1_001.fastq.gz` becomes `Sample_Y_R1_001.fastq.gz` and `Sample_noY_R1_001.fastq.gz`
(output written under the `--outFileNamePrefix` directory).
If no `_R1`/`_R2` token is found, STAR falls back to `Y_reads.mateN.fastq(.gz)` and `noY_reads.mateN.fastq(.gz)` under the output prefix.
You can override names explicitly with `--YFastqOutputPrefix` and `--noYFastqOutputPrefix`.
If a separate barcode read is present (e.g., scRNA-seq R3), only the true mates (R1/R2) are emitted.

Edge cases to be aware of:
- If the reference has no Y contigs, the Y FASTQs are empty and a warning is logged.
- FASTA inputs produce `.fa(.gz)` outputs with `>` headers and no `+`/quality lines.
- Multiple input files per mate derive output names from the first file for each mate.
- `--emitYNoYFastqCompression none` writes uncompressed `.fastq`/`.fa` outputs.
- Unmapped reads are routed to noY.

You can use `--emitYNoYFastq yes` with `--outSAMtype None` to emit FASTQ files without BAM output.

To keep the primary BAM alongside the split files:

```bash
STAR \
  ... \
  --emitNoYBAM yes \
  --keepBAM yes \
  --outFileNamePrefix output/
```

**Note**: The Y/noY split is a general-purpose feature developed for **Morphic requirements for KOLF cell lines** (not Flex-specific). It works with both single-cell RNA-seq (Flex mode, legacy alignment route only) and bulk RNA-seq modes. In single-cell mode, R1/R2 are not traditional paired-end mates, so routing is based on each read's own alignments. In bulk paired-end mode, if either mate has a Y-chromosome alignment, both mates route to `_Y.bam`.

## Required Inputs

| Input | Description |
|-------|-------------|
| Half-probe cache | H0,H1X2 probe cache passed with `--soloHashScreenFile` (see [Quick Start](#quick-start)); required by `--flex yes` |
| Flex reference index | Hybrid genome with probe pseudo-chromosomes (see [Building References](#building-references)); needed once to build the cache, and at run time only for the legacy alignment route |
| CB whitelist | 10x barcode whitelist (e.g., `737K-fixed-rna-profiling.txt`) |
| Sample whitelist | TSV with one `label<TAB>TAG8` line per sample tag |
| Probe list | Gene list from probe set; must be the list the cache was built with |
| Sample probe barcodes | 10x probe barcode sequences file |

## Reading FASTQ input

Flex reads each lane with one thread per mate, and the per-read work (sample tag, probe
lookup, barcode extraction) runs on the shared worker pool rather than on the reader. A run
therefore scales with the number of lanes: with eight lane pairs the readers keep the pool fed,
and decompression is not the limit.

A single large gzip pair is the exception. There is one lane, so there are two reader threads,
and the run is bounded by inflating the larger mate on one core. Two options:

- **Use `--readFilesCommand` with a parallel decompressor.** This is the standard STAR
  mechanism and needs nothing linked into STAR:

  ```bash
  --readFilesCommand "rapidgzip -d -c -P 8"
  ```

  On a 51 GiB pair (1.12 billion read pairs, GSE325982) an earlier measurement took a
  no-alignment run from 9:35 to 4:44; with STAR Suite 1.9.4 and 32 threads the run takes
  4 min 28 s (see the top-level README Benchmarks). Eight decompression threads were enough; sixteen were no faster, because the limit moves to
  the reader consuming the pipe. Note that the decompressor's threads are outside STAR's thread
  budget, so size them with the rest of the machine in mind. Plain `zcat` is *slower* than
  letting STAR read the file itself (1:45 against 1:15 on a two-lane set): a pipe costs more
  than inflating directly into STAR's buffer, so only a genuinely parallel decompressor helps.

- **Convert to CBQ once** if the same reads will be processed more than once. The same 51 GiB
  pair runs in 1 min 47 s from CBQ with STAR Suite 1.9.4 (2:26 in the earlier measurement).
  CBQ input is experimental.

`--readFilesCommand` applies to FASTQ lanes only. With CBQ input STAR exits with an error
rather than ignoring it, and BGZF range reading stands down when a command is set, since the
bytes then arrive through a pipe rather than from a file that can be range-read.

## Parameters

### Master Switch

| Flag | Default | Description |
|------|---------|-------------|
| `--flex` | `no` | Enable flex pipeline (`yes`/`no`). `yes` selects the half-probe route: `--flexNoAlign 1`, fully fused pipeline, `--outSAMtype None` unless set explicitly |
| `--soloHashScreenFile` | - | Half-probe (H1X2) cache. If omitted, STAR uses `STAR_FLEX_HASH_SCREEN_CACHE`, then looks next to the probe list for `flex_h01x2_cache.half.khash` and then `flex_h01x2_sequence_cache.bin` |
| `--flexLegacy` | `no` | `yes` permits the legacy routes (H0/H1 cache without H1X2, aligning cache misses, `--no-hash-screen yes`, SAM/BAM output, spatial Flex), kept only to reproduce earlier releases |

### Y-Chromosome BAM Split

For Flex these need alignment and therefore `--flexLegacy yes`.

| Flag | Default | Description |
|------|---------|-------------|
| `--emitNoYBAM` | `no` | Enable Y-chromosome BAM splitting (`yes`/`no`). When enabled, emits two additional BAM files: `<out>_noY.bam` (reads with no Y-chromosome alignments) and `<out>_Y.bam` (reads with any Y-chromosome alignment). Primary BAM is suppressed by default unless `--keepBAM yes` is specified. |
| `--emitYReadNames` | `no` | Emit list of read names with any Y-chromosome alignment (one per line). Can be used with or without Y/noY BAMs. |
| `--emitYNoYFastq` | `no` | Emit Y/noY FASTQ files directly during alignment (`yes`/`no`). |
| `--emitYNoYFastqCompression` | `gz` | Compression for Y/noY FASTQ output (`gz`/`none`). |
| `--YFastqOutputPrefix` | - | Optional: override output prefix for Y FASTQ files (default: derived from input name; falls back to `Y_reads.mateN`). |
| `--noYFastqOutputPrefix` | - | Optional: override output prefix for noY FASTQ files (default: derived from input name; falls back to `noY_reads.mateN`). |
| `--keepBAM` | `no` | Keep primary BAM output when `--emitNoYBAM yes` is enabled (`yes`/`no`) |
| `--noYOutput` | - | Optional: override default path for noY BAM output (default: `<out>_noY.bam`) |
| `--YOutput` | - | Optional: override default path for Y BAM output (default: `<out>_Y.bam`) |
| `--YReadNamesOutput` | - | Optional: override output path for Y read names list (default: `<out>Aligned.out_Y.names.txt`) |

### Sample Detection

| Flag | Default | Description |
|------|---------|-------------|
| `--soloSampleWhitelist` | - | Path to sample tag whitelist TSV |
| `--soloProbeList` | auto | Path to probe gene list (auto-detects from genome index if not specified) |
| `--soloSampleProbes` | - | Path to 10x sample probe barcodes |
| `--soloSampleProbeOffset` | 68 | The one fixed offset used for the 8-base sample tag |
| `--soloSampleTagMismatch` | 1 | After an exact-table miss, query a separately constructed Hamming-1 cache; accept only unique-owner keys |
| `--soloSampleSearchNearby` | `no` | Compatibility flag; `yes` is rejected because neighboring offsets are not searched |
| `--soloSampleStrictMatch` | `no` | Set `yes` to disable the H1 tier and require an exact table entry |

See [the fixed sample-tag policy](../../docs/FLEX_SAMPLE_TAG_POLICY.md) for the
lookup order and ambiguity rules.

### FlexFilter (Cell Calling)

| Flag | Default | Description |
|------|---------|-------------|
| `--soloRunFlexFilter` | `no` | Run cell calling after the raw MEX is written; `--flex yes` sets `yes` unless given explicitly |
| `--soloFlexCellCaller` | `tag-aware` | `tag-aware`: one OrdMag + EmptyDrops model per sample label (pooled tags together), full CB16+TAG8 identities, joint occupancy fit. `legacy`: the earlier per-tag EmptyDrops + partition-occupancy caller |
| `--soloFlexAllowedTags` | - | Optional `label<TAB>TAG8` (or TAG8-only) file; restricts calling to these tags and supplies the sample labels used for grouping |
| `--soloFlexOutputPrefix` | - | Output prefix for per-sample MEX |
| `--soloCellFilterBootstrapThreads` | 0 | Bootstrap streams (0 = `--runThreadN`); the call set depends on this value |
| `--soloFlexFilteredGeneList` | - | Optional gene-ID allowlist for the per-sample filtered MEX; does not restrict calling |
| `--soloFlexExpectedCellsPerTag` | 0 | Legacy caller only: expected cells per sample tag (rejected by `tag-aware`) |
| `--soloFlexExpectedCellsTotal` | 0 | Legacy caller only: total expected cells (rejected by `tag-aware`) |

### EmptyDrops Parameters (Advanced)

| Flag | Default | Description |
|------|---------|-------------|
| `--soloFlexEdNiters` | 0 | Monte Carlo simulation iterations; 0 = 100,000 for `tag-aware`, 10,000 for `legacy` |
| `--soloFlexEdFdrThreshold` | 0 | FDR threshold for cell calling; 0 = 0.01 for `tag-aware`, 0.001 for `legacy` |
| `--soloFlexEdLower` | 0 | Legacy caller only: start of the ambient rank window (0 = 45,000). The tag-aware caller uses a fixed window of ranks 45,000-90,000 per tag and rejects this option |

## Output Structure

```
output/
├── Solo.out/Gene/raw/          # Raw MEX (all barcodes)
│   ├── barcodes.tsv
│   ├── features.tsv
│   └── matrix.mtx
├── per_sample/                  # Per-sample filtered MEX (labels from whitelist)
│   ├── SampleA/Gene/filtered/
│   ├── SampleB/Gene/filtered/
│   └── flexfilter_summary.tsv   # Cell calling statistics
├── Aligned.sortedByCoord.out_Y.bam      # Y-chromosome reads (legacy route, if --emitNoYBAM yes)
└── Aligned.sortedByCoord.out_noY.bam    # Non-Y reads (legacy route, if --emitNoYBAM yes)
```

With the tag-aware caller, barcodes in the per-sample filtered MEX keep the full CB16+TAG8 identity, so cells from tags pooled into one sample stay distinct.

When `--emitNoYBAM yes` is enabled (legacy route):
- `_Y.bam`: Contains all reads where any alignment (primary, secondary, or supplementary) touches a Y-chromosome contig
- `_noY.bam`: Contains all reads with no Y-chromosome alignments
- Primary BAM (`Aligned.sortedByCoord.out.bam` or `Aligned.out.bam`) is suppressed by default unless `--keepBAM yes` is specified
- Works with both `BAM Unsorted` and `BAM SortedByCoordinate` output types

## Building References

The half-probe cache is built from a hybrid reference index that includes a pseudo-chromosome for each probe: `--runMode hashCacheGenerate` reads the probe sequences from it (see [Quick Start](#quick-start)). A default `--flex yes` run does not load the index; aligning reads to the hybrid reference is the legacy route (`--flexLegacy yes`). Scripts are provided in `scripts/` to build these references:

### Integrated Index Generation (Recommended)

```bash
STAR --runMode genomeGenerate \
  --genomeDir /path/to/flex_index \
  --genomeFastaFiles /path/to/genome.fa \
  --sjdbGTFfile /path/to/genes.gtf \
  --sjdbOverhang 100 \
  --flexGeneProbeSet /path/to/Chromium_Human_Transcriptome_Probe_Set_v2.0.0_GRCh38-2024-A.csv \
  --runThreadN 8
```

#### Required Inputs

| Input | Description |
|-------|-------------|
| `--genomeFastaFiles` | Base genome FASTA file |
| `--sjdbGTFfile` | Gene annotation GTF file (can be gzipped) |
| `--flexGeneProbeSet` | 10x Flex probe CSV file (50bp gene probes) |

#### Flex Index Parameters

| Flag | Default | Description |
|------|---------|-------------|
| `--flexGeneProbeSet` | - | Path to 50bp gene probe CSV file |
| `--flexGeneProbeLength` | 50 | Expected probe length (fails if mismatch) |

#### Output Structure

```
flex_index/
├── probe_gene_list.txt           # Unique gene IDs with probes (auto-detected for --soloProbeList)
├── flex_probe_artifacts/         # Probe processing artifacts
│   ├── filtered_probe_set.csv    # Probes matching GTF genes
│   ├── probes_only.fa            # Probe-only FASTA
│   ├── probes_only.gtf           # Probe-only GTF entries
│   ├── genome.filtered.fa        # Hybrid FASTA (used for indexing)
│   ├── genes.filtered.gtf        # Hybrid GTF (used for indexing)
│   ├── probe_genes_exons.bed     # Probe coordinates
│   ├── probe_list.txt            # Unique gene IDs
│   └── metadata/
│       └── reference_manifest.json
├── Genome                        # Standard STAR index files
├── SA
├── SAindex
└── ... (other STAR index files)
```

#### Probe Filtering Rules

The integrated preprocessor applies these filters:
1. **50bp A/C/G/T only** - Fails if any probe has invalid length or characters
2. **Skip DEPRECATED** - Excludes probes marked as deprecated
3. **Gene match** - Keeps only probes whose gene_id exists in the target GTF
4. **Deterministic ordering** - Stable sort by gene_id then probe_id

### Alternative: Shell Scripts

For custom workflows or debugging, standalone shell scripts are available:

```bash
# Filter probes and build hybrid reference
./scripts/filter_probes_to_gtf.sh \
  --probe-set /path/to/probes.csv \
  --gtf /path/to/genes.gtf.gz \
  --base-fasta /path/to/genome.fa \
  --output-dir ./probe_artifacts
```

The legacy `build_filtered_reference.sh` and `make_filtered_star_index.sh` scripts are also available. See [scripts/README.md](scripts/README.md) for details.

### Using the Flex Index

After building, use the index with the probe gene list to generate the half-probe cache (see [Quick Start](#quick-start)), or to run a legacy alignment route:

```bash
STAR \
  --genomeDir /path/to/flex_index \
  --flex yes \
  --flexLegacy yes \
  ... # other flex parameters
  # --soloProbeList is auto-detected from probe_gene_list.txt in the index directory
```

## AutoIndex + CellRanger-Style References

STAR-Flex includes an index-time workflow to reproduce the “CellRanger-style” reference preparation (download → integrity checks → format FASTA/GTF → genomeGenerate).

```bash
STAR --runMode genomeGenerate \
  --genomeDir /path/to/index \
  --autoIndex Yes \
  --cellrangerStyleIndex Yes \
  --cellrangerLegacyGtfFilter Auto \
  --autoCksumUpdate Yes \
  --sjdbOverhang 100 \
  --runThreadN 16
```

An index built this way with version 1.14.2 or earlier lacks the annotated splice
junctions. Rebuild it with `--forceIndex Yes`; see the
[release notes](../../docs/RELEASE_NOTES_v1.15.0.md).

Key outputs and paths:
- Formatted inputs: `${genomeDir}/cellranger_ref/genome.fa`, `${genomeDir}/cellranger_ref/genes.gtf`
- Download cache (default): `${genomeDir}/cellranger_ref_cache` (override with `--cellrangerStyleCacheDir`)
- Rebuild controls: `--forceIndex Yes` (re-index), `--forceAllIndex Yes` (re-download + re-index)

Compatibility notes:
- Downloaded `refdata-gex-GRCh38-2024-A/star/genomeParameters.txt` reports `versionGenome 2.7.1a` and indicates it was built with Cell Ranger 8.0.0's STAR binary.
- Some benchmark bundles also include `star_2.7.11b/` as a locally regenerated compatibility index; it is distinct from the downloaded Cell Ranger `star/` index.
- Updated `2024-A` filtering adds 47 `protein_coding_LoF` genes and excludes 33 chrY PAR genes relative to legacy filtering.
- STAR-suite guarantees parity for formatted input files only (`cellranger_ref/genome.fa`, `cellranger_ref/genes.gtf`); generated STAR index binaries can differ by STAR index engine/version and build knobs.

See [docs/autoindex_cellranger.md](docs/autoindex_cellranger.md) for URL selection (`--cellrangerRefRelease` / `--faUrl` / `--gtfUrl`), checksum flags, and parity test scripts.

## Transcriptome FASTA Generation

STAR-Flex can generate `transcriptome.fa` during index creation, eliminating the need for separate gffread/rsem-prepare-reference runs. This is required for:
- **Salmon quantification** (identical output for parity)
- **TranscriptVB error modeling** (fragment length distribution estimation)

### Basic Usage

```bash
STAR --runMode genomeGenerate \
  --genomeDir /path/to/index \
  --genomeFastaFiles /path/to/genome.fa \
  --sjdbGTFfile /path/to/genes.gtf \
  --sjdbOverhang 100 \
  --genomeGenerateTranscriptome Yes \
  --runThreadN 8
```

This produces `${genomeDir}/transcriptome.fa` alongside the standard index files.

### Parameters

| Flag | Default | Description |
|------|---------|-------------|
| `--genomeGenerateTranscriptome` | `No` | Enable transcriptome FASTA generation (`Yes`/`No`) |
| `--genomeGenerateTranscriptomeFasta` | `-` | Custom output path (default: `${genomeDir}/transcriptome.fa`) |
| `--genomeGenerateTranscriptomeOverwrite` | `No` | Overwrite existing file (`Yes`/`No`) |

### CellRanger-Style Index

When `--cellrangerStyleIndex Yes`, STAR-Flex formats the annotation inputs into `${genomeDir}/cellranger_ref/`:
- `${genomeDir}/cellranger_ref/genome.fa`
- `${genomeDir}/cellranger_ref/genes.gtf`

When combined with `--genomeGenerateTranscriptome Yes`, the transcriptome is written to both:
- `${genomeDir}/transcriptome.fa` (standard path)
- `${genomeDir}/cellranger_ref/transcriptome.fa` (CellRanger-compatible path)

```bash
STAR --runMode genomeGenerate \
  --genomeDir /path/to/index \
  --genomeFastaFiles /path/to/genome.fa \
  --sjdbGTFfile /path/to/genes.gtf \
  --sjdbOverhang 100 \
  --genomeGenerateTranscriptome Yes \
  --cellrangerStyleIndex Yes \
  --runThreadN 8
```

### Output Format

The transcriptome FASTA follows Salmon conventions:
- **Headers**: Transcript IDs without version suffixes (e.g., `>ENST00000456328` not `>ENST00000456328.2`)
- **Line width**: 70 characters
- **Ordering**: Matches `transcriptInfo.tab` for Salmon parity
- **Negative strand**: Exons concatenated in genomic order, then reverse-complemented

### Verification

Test with the included chr21+chr22 subset:

```bash
./test/run_transcriptome_generation.sh --all
```

This runs:
1. **Synthetic tests**: Basic transcriptome generation with small fixtures
2. **Default path tests**: Validates `${genomeDir}/transcriptome.fa` output
3. **CellRanger tests**: Real GENCODE chr21+chr22 with CellRanger filtering

## Standalone FlexFilter Tool

A standalone tool `run_flexfilter_mex` is available for offline MEX processing. This allows re-running the OrdMag/EmptyDrops cell calling pipeline on existing composite MEX files without re-running STAR alignment.

The tool runs the **legacy** per-tag caller (expected-cell allocation, per-tag EmptyDrops, partition-occupancy filter) and by default strips output barcodes to 16 bases. It does not reproduce the tag-aware caller that `--flex yes` uses by default in STAR Suite 1.9.4; to reproduce STAR's calls, run STAR itself.

**Use cases:**
- Parameter tuning (adjust expected cells, EmptyDrops thresholds)
- Reprocessing with different filtering settings
- Integration with non-STAR pipelines (any tool producing composite CB+TAG MEX)
- Batch reprocessing of archived STAR outputs

### Building

The tool is optional and not built by the default `make STAR` target:

```bash
cd source
make flexfilter
```

This produces `tools/flexfilter/run_flexfilter_mex`.

### Input Requirements

The tool expects a composite MEX directory containing:
- `matrix.mtx` - Matrix Market sparse matrix (or `InlineHashDedup_matrix.mtx`)
- `barcodes.tsv` - Composite barcodes in CB16+TAG8 format (24 characters)
- `features.tsv` - Gene IDs (tab-separated)

The composite barcode format concatenates the 16bp cell barcode with the 8bp sample tag:
```
AAACCCAAGAAACACTACGTACGT  # CB16 (AAACCCAAGAAACACT) + TAG8 (ACGTACGT)
```

### Basic Usage

```bash
./tools/flexfilter/run_flexfilter_mex \
  --mex-dir /path/to/Solo.out/Gene/raw \
  --total-expected 12000 \
  --output-prefix /path/to/filtered_output
```

### Key Parameters

| Parameter | Description |
|-----------|-------------|
| `--mex-dir` | Path to composite MEX directory (required) |
| `--total-expected` | Total expected cells across all samples (required) |
| `--output-prefix` | Output directory prefix (required) |
| `--sample-whitelist` | TSV file mapping sample names to tag sequences |
| `--ed-lower-bound` | Lower UMI bound for EmptyDrops (default: 500) |
| `--ed-fdr` | FDR threshold for EmptyDrops (default: 0.01) |
| `--disable-occupancy` | Skip occupancy post-filter (for testing) |

### Output Structure

```
output_prefix/
├── SampleA/Gene/filtered/
│   ├── matrix.mtx
│   ├── barcodes.tsv
│   ├── features.tsv
│   └── EmptyDrops/
│       └── emptydrops_results.tsv
├── SampleB/Gene/filtered/
│   └── ...
└── flexfilter_summary.tsv
```

### Example Workflow: Reprocess with Different Expected Cells

```bash
# Original STAR run produced Solo.out/Gene/raw/
# Reprocess with higher cell expectation
./tools/flexfilter/run_flexfilter_mex \
  --mex-dir /storage/run1/Solo.out/Gene/raw \
  --total-expected 20000 \
  --output-prefix /storage/run1/refiltered_20k

# Or with explicit sample whitelist
./tools/flexfilter/run_flexfilter_mex \
  --mex-dir /storage/run1/Solo.out/Gene/raw \
  --sample-whitelist samples.tsv \
  --total-expected 15000 \
  --output-prefix /storage/run1/refiltered_explicit
```

Sample whitelist format (`samples.tsv`):
```
Sample_A	ACGTACGT
Sample_B	TGCATGCA
Sample_C	GGCCGGCC
```
Labels in the first column are used verbatim for per-sample directories, and the order in the whitelist is preserved.

### Testing

```bash
# Requires tests/gold_standard/ fixtures
./tools/flexfilter/test_smoke.sh

# Validate output format
./tools/flexfilter/validate_output.py /path/to/output
```

See [tools/flexfilter/README.md](tools/flexfilter/README.md) for complete CLI reference and advanced options.

## remove_y_reads - FASTQ Splitter

A standalone C tool that splits FASTQ files based on a Y-only BAM produced by STAR's `--emitNoYBAM` feature. Given the `_Y.bam` output from STAR's Y-chromosome split, this tool partitions original FASTQ files into Y/noY sets while preserving read order.

**Use cases:**
- Split FASTQ files after STAR alignment with Y/noY BAM output
- Prepare separate inputs for sex-specific analyses
- Filter out Y-chromosome reads from FASTQ files
- Downstream analysis requiring separate Y/non-Y FASTQs

**Key features:**
- Uses htslib for BAM reading and kseq.h for robust FASTQ parsing
- Dual-hash collision protection (FNV-1a + djb2) for read name lookup
- File-level threading with semaphore-bounded concurrency
- Preserves original read order in outputs
- Handles gzipped and uncompressed FASTQs

### Building

The tool is optional and not built by the default `make STAR` target:

```bash
cd source
make remove_y_reads
```

This produces `tools/remove_y_reads/remove_y_reads`.

Alternatively, build directly:

```bash
cd tools/remove_y_reads
make
```

### Basic Usage

```bash
./tools/remove_y_reads/remove_y_reads \
    -y Aligned.sortedByCoord.out_Y.bam \
    --threads 4 \
    --gzip-level 6 \
    -o output_dir \
    sample_R1.fastq.gz sample_R2.fastq.gz
```

**Output:** For each input FASTQ, produces `<stem>_Y.fastq.gz` and `<stem>_noY.fastq.gz`.

### Key Parameters

| Flag | Description |
|------|-------------|
| `-y, --ybam` | Y-only BAM file (required) |
| `-o, --outdir` | Output directory (default: alongside input) |
| `-t, --threads` | Number of parallel workers (default: 1) |
| `-z, --gzip-level` | Compression level 1-9 (default: 6) |
| `-h, --help` | Show help message |

### Features

- **Read order preservation**: Outputs maintain the same read order as input FASTQs
- **Name normalization**: Automatically handles FASTQ name formats (strips `@`, `/1`, `/2`, comments)
- **Collision detection**: Uses hash + length to guard against rare hash collisions
- **Multi-threaded**: Process multiple FASTQ files in parallel (file-level parallelism)
- **Gzip support**: Handles both compressed and uncompressed FASTQ files
- **Dynamic parsing**: Uses kseq.h for robust parsing of arbitrarily long reads

### Example Workflow

```bash
# Step 1: Run STAR with Y/noY split
STAR \
  --genomeDir /path/to/reference \
  --readFilesIn R1.fastq.gz R2.fastq.gz \
  --readFilesCommand zcat \
  --outSAMtype BAM SortedByCoordinate \
  --emitNoYBAM yes \
  --outFileNamePrefix output/

# Step 2: Split original FASTQs based on Y BAM
./tools/remove_y_reads/remove_y_reads \
    -y output/Aligned.sortedByCoord.out_Y.bam \
    --threads 4 \
    -o output/fastq_split \
    R1.fastq.gz R2.fastq.gz

# Result: output/fastq_split/R1_Y.fastq.gz, R1_noY.fastq.gz, etc.
```

### Testing

```bash
# Basic self-contained test
./tests/run_remove_y_reads_test.sh

# Comprehensive test (single-threaded, multithreaded, multiple files)
./tests/run_y_removal_comprehensive_test.sh
```

Test report generated at `tests/TEST_REPORT_REMOVE_Y_FASTQ.md`.

For detailed technical documentation, see [docs/Y_CHROMOSOME_BAM_SPLIT.md](docs/Y_CHROMOSOME_BAM_SPLIT.md).

## Building STAR-Flex

Standard STAR build process:

```bash
cd source
make -j8
```

The flex objects are automatically included in the build.

## Testing

See [docs/TESTING_flex.md](docs/TESTING_flex.md) for detailed testing instructions.

Quick test:

```bash
./tests/run_flex_multisample_test.sh
```

Gold standard comparison files are bundled in `tests/gold_standard/`.

## Code Organization

```
source/
├── libflex/                    # Core flex filtering library
│   ├── FlexFilter.cpp/h        # Main filter orchestration
│   ├── EmptyDropsMultinomial.cpp/h  # Full EmptyDrops
│   ├── OrdMagStage.cpp/h       # Simple EmptyDrops (OrdMag)
│   └── OccupancyGuard.cpp/h    # Occupancy-based filtering
├── solo/
│   └── CbCorrector.cpp/h       # CB correction with pseudocounts
├── SampleDetector.cpp/h        # Sample tag detection
├── InlineCBCorrection.cpp/h    # Inline hash CB correction
├── UMICorrector.cpp/h          # Clique-based UMI correction
├── MexWriter.cpp/h             # MEX matrix output
├── GeneResolver.cpp/h          # Probe-to-gene mapping
├── SoloFeature_flexfilter.cpp  # FlexFilter integration
├── SoloFeature_writeMexFromInlineHashDedup.cpp
└── UmiCodec.h                  # UMI encoding/decoding helpers

tools/flexfilter/               # Standalone FlexFilter CLI
├── run_flexfilter_mex.cpp      # Main CLI wrapper
├── Makefile                    # Build configuration
├── README.md                   # CLI documentation
├── test_smoke.sh               # Smoke test script
└── validate_output.py          # Output validation script

tools/remove_y_reads/           # Standalone FASTQ Y-splitter CLI
├── remove_y_reads.c            # Main implementation (C + htslib)
└── Makefile                    # Build configuration
```

## Compatibility

- Baseline: STAR 2.7.11b
- When `--flex no` (default), behavior is identical to upstream STAR
- Upstream `README.md` and `CHANGES.md` are not modified

## Code Statistics

STAR-Flex adds approximately **33,800 lines of C/C++ code** on top of upstream STAR 2.7.11b.

### Summary (excluding third-party libraries)

| Repository | Files | Lines |
|------------|-------|-------|
| Upstream STAR (2.7.11b) | 250 | 28,228 |
| STAR-Flex | 356 | 62,016 |
| **Difference** | **+106** | **+33,788** |

### Bulk/PE vs Flex (heuristic file classification)

| Category | Files | Lines |
|----------|-------|-------|
| Flex-specific | 25 | 9,670 |
| Bulk/PE-specific | 44 | 10,993 |
| Shared/core (includes overlap) | 287 | 41,353 |

Bulk/PE-specific includes (among others) `source/libtrim/` (trimming) and `source/libem/` (TranscriptVB/EM + tximport-style gene summaries).

### Key Bulk/PE Modules (selected)

| Path | Files | Lines |
|------|-------|-------|
| `source/libtrim/` | 4 | 962 |
| `source/libem/` | 26 | 4,873 |
| `source/TranscriptomeFasta.*` | 2 | 231 |
| `source/SamtoolsSorter.*` | 2 | 584 |
| `source/CellRangerFormatter.*` | 2 | 1,863 |

### Third-party Libraries (included in repo)

| Library | Lines | Files | Notes |
|---------|-------|-------|-------|
| PCG random (pcg_*.hpp) | 3,623 | 3 | New in STAR-Flex |
| klib/khash.h | 617 | 1 | New in STAR-Flex |
| SimpleGoodTuring | 300 | 1 | Present in upstream |

*Line counts include only compiled source files (`.c`, `.cpp`, `.h`, `.hpp`) under `source/`. Excludes `source/htslib/`, `source/opal/`, reference data, scripts, and test fixtures. Generated by `scripts/count_cpp_lines.sh --upstream-ref 2.7.11b`.*
