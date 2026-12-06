# SLAM-seq Quantification in STAR-SLAM

STAR-SLAM includes a fully integrated SLAM-seq quantification module ("STAR-Slam") that allows for gene-level quantification of metabolic labeling experiments (e.g., s4U labeling) directly within the aligner. The module writes gene-level count histograms, NTR estimates, variance-based trim profiles and QC reports.

## Overview

SLAM-seq (Thiol-linked Alkylation for the Metabolic sequencing of RNA) uses 4-thiouridine (4sU) incorporation into nascent RNA. Upon reverse transcription, 4sU interacts with Cytosine, leading to T-to-C transitions (in the sense strand) during sequencing. By quantifying these T->C conversions, one can distinguish newly synthesized RNA from pre-existing RNA.

STAR-Slam performs the following steps:
1.  **Alignment**: Maps reads to the reference genome.
2.  **SNP Handling**: Masks native SNPs (T->C) to avoid false positives, either using an input VCF/BED or internal detection.
3.  **Trimming and PE overlap handling**: Identifies noisy read ends and, for paired-end reads, resolves mate overlaps before transition counting.
4.  **Quantification**: Counts T->C conversions and estimates the New-to-Total Ratio (NTR) for each gene using a mixture of old and newly synthesized RNA.

## New Features in STAR-SLAM

*   **GRAND-SLAM Compatible Output**: Generates `<prefix>SlamQuant.grandslam.tsv` with posterior summaries and count fields described below.
*   **Count-binomial Output**: Generates `<prefix>SlamQuant.cB.tsv` for model-ready `(sample, feature, nT, TC, n)` count-binomial bins in compact STAR or EZbakR-like schemas.
*   **Paired-end SLAM Counting**: Supports paired-end inputs with independent mate trim windows, overlap consensus, and a minimum callable-length gate for transition statistics.
*   **TranscriptVB / tximport Surface**: Can emit Salmon-compatible `star_quant.sf` plus tximport gene counts for DESeq2. This is the recommended expression surface for DESeq2; do not use internal STAR gene counts for the primary SLAM DE analysis.
*   **Variance-based Auto-trimming**: Automatically detects optimal 5' and 3' trim points by analyzing the variance of T->C rates across read positions.
*   **Self-contained QC Reports**: Generates interactive HTML reports visualizing T->C conversion rates, error profiles, and trimming decisions.

## Usage

### Basic Command

```bash
STAR \
  --runMode alignReads \
  --genomeDir /path/to/index \
  --readFilesIn R1.fastq.gz R2.fastq.gz \
  --readFilesCommand zcat \
  --slamQuantMode 1 \
  --slamGrandSlamOut 1 \
  --slamCbOut 1 \
  --slamCbFormat star \
  --autoTrim variance \
  --slamQcReport qc_output/my_sample \
  --outFileNamePrefix output/
```

### Current Paired-end Smoke and Production Surface

The 2026-05 paired-end NW panel is smoke-tested by comparing the same 100K R1
downsample as single-end against the matched R1/R2 paired-end input:

```bash
bash scripts/run_slam_100k_se_pe_smoke.sh \
  --sample ARID1A-no4su_S50 \
  --sample ARID1A-6h-1_S43 \
  --threads 16
```

Pinned smoke/production settings:

- SE trim: `--slamCompatTrim5p 8 --slamCompatTrim3p 12`.
- PE trim: R1 `--slamCompatTrim5pMate1 8 --slamCompatTrim3pMate1 13`, R2 `--slamCompatTrim5pMate2 19 --slamCompatTrim3pMate2 14`.
- Callable gate: `--slamMinCallableLength 30`.
- TranscriptVB: `--quantMode TranscriptVB --quantTranscriptomeSAMoutput BanSingleEnd --quantVBgenesMode Tximport`.
- SLAM outputs: `--slamGrandSlamOut 1 --slamCbOut 1 --slamCbFormat star`.
- SNP mask: `/mnt/pikachu/slam_blank_artifacts_20260201/mask/snps_from_vcf.bed.gz`.

Latest 100K treatment smoke result: PE vs R1-only SE NTR Pearson `0.972806`
on high-confidence genes; tximport gene NumReads Pearson `0.932203`
for the treatment sample and `0.938455` for noSU. The noSU NTR correlation is
not a pass/fail gate because background conversion is sparse. Full metrics are
recorded in `docs/RUNBOOK_SLAM_PE_100K_SMOKE.md`.

For the full panel, use `scripts/run_slam_prod_set.sh`. It runs one sample at a
time, emits Y/noY BAM and FASTQ derivatives, submits Globus transfers in the
background by default, and cleans transferred large files to keep local disk
usage reasonable. Launchpad/MCP expose this as the private
`slam_pe_production` recipe; its empty-form default is `--pilot --dry-run`.

### Batch Layout + Blank-First Error Rate

For multi-fastq SLAM runs where a **blank** (e.g., no4sU) should set the background error
rate, STAR can derive a per-sample output layout automatically while keeping a common root.
This is useful for large series (0h/6h/24h) where you want a consistent directory structure.

```bash
STAR \
  --runMode alignReads \
  --genomeDir /path/to/index \
  --readFilesIn /path/to/blank_no4su_R1.fastq.gz \
  --readFilesCommand zcat \
  --slamQuantMode 1 \
  --slamGrandSlamOut 1 \
  --slamSnpBed /path/to/snps.bed \
  --trimScope first \
  --trimSource /path/to/blank_no4su_R1.fastq.gz \
  --slamErrorRateFromBlank 1 \
  --outFileNamePrefix /path/to/output_root/ \
  --outFileNamePrefixAuto 1
```

**What `--outFileNamePrefixAuto` does**

- Derives the sample name from the first read file:
  - Strips `.fastq(.gz)`/`.fq(.gz)` and trailing `_R1/_R2` tokens.
- Uses `--outFileNamePrefix` as a **root** and creates subdirectories:
  - `alignments/`, `qc/`, `counts/`, `y_removed/`
- Auto‑routes outputs:
  - SLAM QC (`slamQcJson/Html`) → `qc/`
  - SlamQuant tables → `counts/`
  - `_Y.bam` / `_noY.bam` → `y_removed/`

### SLAM Batch Mode (--slamBatchMode)

For processing multiple SLAM-seq FASTQs in a single STAR invocation with shared genome loading:

```bash
STAR \
  --runThreadN 24 \
  --genomeDir /path/to/index \
  --readFilesIn /path/to/blank.fastq.gz,/path/to/0h.fastq.gz,/path/to/6h.fastq.gz,/path/to/24h.fastq.gz \
  --readFilesCommand zcat \
  --outFileNamePrefix /path/to/output/ \
  --outFileNamePrefixAuto 1 \
  --slamQuantMode 1 \
  --slamGrandSlamOut 1 \
  --slamSnpMaskIn /path/to/snps.bed.gz \
  --trimScope first \
  --slamErrorRateFromBlank 1 \
  --slamBatchMode 1
```

**What `--slamBatchMode 1` does**:

- Enables batch processing of multiple FASTQs with a single genome load
- When combined with `--slamErrorRateFromBlank 1`, the **first FASTQ** (blank) is used to compute the background T→C error rate, which is then applied to all subsequent samples
- Requires `--slamQuantMode 1`
- Incompatible with Solo/single-cell processing (use single-sample mode for scRNA-seq)
- Recommended with `--outFileNamePrefixAuto 1` for per-sample output routing

**V1 Limitations**:
- Per-sample outputs are separated by prefix/dirs; Log.out remains a combined run log
- For paired-end input, provide **two comma‑separated lists** (R1 and R2):
  ```
  --readFilesIn R1_1.fastq.gz,R1_2.fastq.gz R2_1.fastq.gz,R2_2.fastq.gz
  ```

### Key Parameters

#### Quantification Control
*   `--slamQuantMode 1`: Enables SLAM-seq quantification.
*   `--slamGrandSlamOut 1`: (Default: 1) Enables generation of the GRAND-SLAM compatible output file `<prefix>SlamQuant.grandslam.tsv`.
*   `--slamOutFile`: (Optional) Custom name for the standard STAR-style output (default: `<prefix>SlamQuant.out`).
*   `--slamCbOut 1`: Enables model-ready count-binomial output `<prefix>SlamQuant.cB.tsv`.
*   `--slamCbOutFile`: (Optional) Custom cB output path. A `.gz` suffix writes gzip-compressed TSV.
*   `--slamCbFormat star|ezbakr`: Selects the compact STAR-SLAM cB schema or an EZbakR-like schema.
*   `--slamMinCallableLength <N>`: Minimum callable bases after SLAM trim windows and paired-end overlap consensus. Reads or pairs below the threshold are excluded from SLAM transition/NTR/cB/GrandSLAM statistics.
*   `--slamErrorRateFromBlank 1`: Derive `slamErrorRate` from the detection pass (useful when the first file is a blank).
*   `--trimScope first` + `--trimSource <blank>`: Use the blank to define trimming parameters that apply to all files.

#### Auto-Trimming (`--autoTrim variance`)
Reads often exhibit higher error rates or chemical artifacts at the 5' and 3' ends, which can confound T->C conversion detection. STAR-SLAM introduces a robust **variance-based** auto-trimming method.

*   **Theory**: We calculate the standard deviation of T->C transition rates at each read position across a sample of reads. Artifact-prone ends typically show high variance, while the "clean" middle section shows low, stable variance.
*   **Method**: Each half of the smoothed standard deviation profile gets its own one-line or two-line fit, selected by BIC. A one-line fit gives zero inferred trim at that end. Paired external controls use both `--trimSource R1` and `--trimSourceMate2 R2`.
*   **Parameters**:
    *   `--autoTrim variance`: Enable variance-based trimming.
    *   `--trimScope`:
        *   `first`: (Default) Compute trims from the first file and apply to all (efficient for similar libraries).
        *   `per-file`: Compute and apply trims independently for each input file (requires distinct file markers).

#### Quality Control (`--slamQcReport`)
Generates comprehensive QC reports to validate the experiment and trimming performance.

*   `--slamQcReport <prefix>`: Generates:
    *   `<prefix>.slam_qc.json`: Raw QC metrics.
    *   `<prefix>.slam_qc.html`: Interactive self-contained HTML report.
*   **Report Contents**:
    *   **T->C Rate**: T->C mismatch rate by read position.
    *   **T->C Stdev & Fit**: Visualization of the variance curve and the segmented regression lines used for trimming.
    *   **Trim Overlay**: Visual indication of the chosen 5' and 3' trim points.

#### SNP Handling
A supplied or built SNP mask excludes the entire overlapping fragment by default (`--slamSnpMaskMode fragment`). With `--slamSnpMaskMode position`, the aligned fragment keeps its other callable positions. The masked position contributes to neither conversions nor trials. The callable-length threshold applies after masking.

Use `--slamSnpMaskIn` for BED and `--slamSnpMaskVcfIn` for VCF. The default VCF allele policy includes all SNP alleles. Set `--slamSnpMaskVcfAlleles conversion` to select genomic T→C or A→G. In genotype mode the selected sample must carry an eligible ALT.

The integrated FASTQ mask builder applies the mapping and base quality cutoffs and the splice, indel and soft-clip flanks before mate consensus and pileup. In conversion-only mode its BED reports the corresponding ALT. In any-mismatch mode the allele field is `.`. Per-site depth and mismatch counts use two unsigned 32-bit counters. Each can represent up to 4,294,967,295 observations and saturates at that limit. The log reports how many distinct sites reached that limit.

`--slamSnpDetect 1` makes an additional full alignment pass over each sample to detect sites with the configured mismatch fraction. STAR reopens the input and excludes those positions from conversions, trials and callable length during quantification. This includes reference-matching reads and reads with zero conversions. Lanes belonging to one sample share the detected mask. Each batch sample gets its own mask.

#### Strand and sample-rate inference

Bulk `--slamStrandness Sense` assigns sense alignments, `Antisense` assigns reverse-stranded alignments and `Unspecific` permits both. Each assigned gene uses its annotated RNA strand for trials and conversions. Genes without a known strand are skipped. At opposite-strand overlaps each eligible gene receives its own counts. Such ambiguous fragments are excluded from blank and variance calibration and split equally between orientations in the unstranded transition summaries.

`--slamConvRateMode fixed` uses `--slamConvRate` (default 0.05). With `--slamConvRateMode auto`, each sample estimates the labeled component rate from the first two factorial moments of reads with at least two trials, at the configured or calibrated background error. Both moments use the same assignment weights. This eliminates the gene-specific new fraction and incorporates the fitted model's dispersion when enabled. The log records the informative assignment weight, identifiability, estimate and rate used. When auto mode cannot identify the rate, STAR and `slam_requant` write `NA` in the fitted numeric fields. Counts, coverage and histograms remain available.

## Output Files

1.  **`<prefix>SlamQuant.grandslam.tsv`**: (New) A tab-separated file mirroring the GRAND-SLAM output format.
    *   Columns: `Gene`, `Symbol`, `Readcount`, `0.05 quantile`, `Mean`, `MAP`, `0.95 quantile`, `alpha`, `beta`, `Conversions`, `Coverage`, `Double-Hits`, `Double-Hit Coverage`, `min2`, `Length`.
    *   The mean, MAP and equal-tail 90% interval summarize the one-dimensional NTR posterior conditional on the error and conversion rates and dispersion. The binomial mixture uses a uniform prior. The beta-binomial mixture uses the configured Beta prior. Zero-trial reads carry no mixture information.
    *   Positive `alpha` and `beta` match the posterior mean and variance. Software that uses these shapes computes intervals under the Beta approximation. `min2` counts weighted reads with at least two conversions. Double-hit counts, double-hit coverage and gene length are unavailable (`NA`).
2.  **`<prefix>SlamQuant.out`**: Native `NTR` and `MAP` report the posterior mode. `Sigma` reports the posterior standard deviation.
3.  **`<prefix>SlamQuant.cB.tsv`**: Optional count-binomial output when `--slamCbOut 1`.
    *   STAR schema: `sample`, `feature_id`, `feature_name`, `nT`, `TC`, `n`.
    *   EZbakR-like schema: `sample`, `rname`, `sj`, `GF`, `XF`, `nT`, `TC`, `n`.
    *   `n` is the STAR-SLAM weighted read count for that `(sample, feature, nT, TC)` bin and can be fractional.
4.  **`<prefix>.slam_qc.html`**: The interactive QC report (if `--slamQcReport` is used).
5.  **TranscriptVB / tximport files**: When `--quantMode TranscriptVB --quantVBgenesMode Tximport` is enabled, STAR-SLAM writes Salmon-compatible transcript quantification (`star_quant.sf`) and tximport-ready gene counts. Use this surface for primary DESeq2 analysis.

## DESeq2 Surface

Use the Salmon-compatible TranscriptVB surface for primary DESeq2:

```text
star_quant.sf -> tximport -> DESeqDataSetFromTximport
```

The SLAM callable gate is an evidence gate for T->C transition statistics, not
the default expression gate. Primary DESeq2 should use the full TranscriptVB
expression surface. Callable-filtered DESeq2 can be run only as a sensitivity
analysis after creating a separate matched quantification surface. See
`docs/RUNBOOK_SLAM_PE_DESEQ2_COUNT_SURFACES.md` for the design caveat and the
pinned DESeq2 container version.

## Binary Dump Format

When `--slamDumpBinary 1` / `--slamDumpWeights 1` are enabled, STAR-SLAM writes
binary dumps (`*_slam_dump.bin`) and weight sidecars (`*_slam_weights.bin`).
In batch mode with `--outFileNamePrefixAuto 1`, these live under
`alignments/<sample>/` alongside the BAMs.
The **bitwise** file format (header + records) is documented in:

```
slam/docs/SLAM_DUMP_FORMAT.md
```

## Theory: Variance-Based Trimming

Standard trimming methods often rely on base quality (Phred) or simple adapter matching. However, in SLAM-seq, chemical modifications can cause specific conversion artifacts at read ends that don't always correspond to low quality scores.

The **variance-based** approach is based on the observation that true metabolic labeling signals (T->C) should be distributed somewhat uniformly or stochastically across the read length in the aggregate, whereas artifacts often manifest as highly variable conversion rates at specific positions (usually ends).

By plotting the **Standard Deviation of T->C rates** vs **Read Position**, we typically observe:
*   High/Variable Stdev at 5' end (Artifacts).
*   Low/Flat Stdev in the middle (Clean signal).
*   High/Variable Stdev at 3' end (Artifacts).

BIC selects one or two linear segments independently in each half of the curve. The terminal segment of a two-segment fit sets the trim for that end, subject to the trim cap. Blank calibration applies its 3′ window relative to each observed read or mate length.
