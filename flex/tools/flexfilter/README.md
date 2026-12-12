# run_flexfilter_mex - Standalone MEX FlexFilter Wrapper

**Purpose**: Read composite MEX files (CB+TAG barcodes) and run libflexfilter pipeline to produce per-sample split MEX outputs.

> **STAR Suite 1.9.4:** this tool runs the **legacy** per-tag caller
> (expected-cell allocation, per-tag OrdMag/EmptyDrops, partition-occupancy
> filter) and strips output barcodes to 16 bases unless `--keep-cb-tag` is given.
> STAR's default Flex caller is now `--soloFlexCellCaller tag-aware`, which calls
> tags that share a sample label as one group, keeps CB16+TAG8 identities and
> fits occupancy jointly across samples (see `docs/FLEX_MODEL_FEATURES.md`), so
> this tool does not reproduce STAR's default calls. The option names below
> follow the current `run_flexfilter_mex --help`.

---

## Overview

This tool provides a standalone entry point to the libflexfilter pipeline, consuming the composite MEX output from STAR's inline-hash MEX writer and producing filtered, per-sample MEX directories.

**Pipeline stages:**
1. **Load composite MEX** - Reads matrix.mtx, barcodes.tsv (CB16+TAG8), features.tsv
2. **Tag extraction** - Parses composite barcodes to extract tag sequences
3. **Dominance** - (Optional) Filter to dominant tag per cell
4. **OrdMag** - Order-of-magnitude filtering per tag
5. **EmptyDrops** - Multinomial-based cell calling per tag
6. **Per-sample output** - Write filtered MEX for each tag/sample

---

## Building

From the repository root:

```bash
# Build via main Makefile (requires STAR built first)
cd source && make flexfilter

# Or directly from this directory
cd tools/flexfilter && make
```

**Output**: `tools/flexfilter/run_flexfilter_mex` binary

---

## Usage

### Basic Example

```bash
./run_flexfilter_mex \
  --mex-dir /storage/100K/SC2300771/alignment/InlineHashDedup \
  --total-expected 12000 \
  --output-prefix /storage/100K/SC2300771/flexfilter_output
```

### With Allowed Tags Filter

```bash
./run_flexfilter_mex \
  --mex-dir /path/to/composite_mex \
  --allowed-tags /path/to/allowed_tags.tsv \
  --total-expected 12000 \
  --output-prefix /path/to/output
```

### With Custom Parameters

```bash
./run_flexfilter_mex \
  --mex-dir /path/to/composite_mex \
  --total-expected 12000 \
  --output-prefix /path/to/output \
  --simple-ed-expected-cells 5000 \
  --ed-lower-bound 500 \
  --ed-sim-n 10000 \
  --ed-fdr 0.01 \
  --total-partitions 115000 \
  --recovery-factor 0.606
```

---

## Required Inputs

### --mex-dir

Path to directory containing composite MEX files:
- `matrix.mtx` - Matrix Market sparse matrix (1-based indices)
- `barcodes.tsv` - Composite barcodes (CB16+TAG8 format, 24 chars)
- `features.tsv` - Gene IDs/names (tab-separated)

**Composite barcode format**:
```
AAACCCAAGAAACACTACGTACGT  (CB16 + TAG8 = 24 chars)
AAACCCAAGAAACACTTGCATGCA
AAACCCAAGAAACACTGGCCGGCC
```

### --total-expected

Total expected cells across all tags/samples.

This is used to allocate expected cells per tag (proportional to UMI counts).

**Example**: If you expect 12,000 total cells across all samples, use `--total-expected 12000`

### --output-prefix

Output directory prefix for per-sample MEX outputs.

**Output structure** (sample labels are taken verbatim from the whitelist when provided; otherwise auto-derived; whitelist order is preserved):
```
<output-prefix>/
  SampleA/
    Gene/
      filtered/
        matrix.mtx
        barcodes.tsv
        features.tsv
        EmptyDrops/
          emptydrops_results.tsv
  SampleB/
    ...
  flexfilter_summary.tsv  (aggregate)
```

---

## Optional Inputs

### Choosing samples

Omit both sample options to discover all tags present in this composite
matrix. To restrict processing, supply one of the two files below. A missing,
unreadable, blank or comments-only file is an error. Lines starting with
`#` are comments.

### --sample-whitelist

Supply one sample name and eight-base tag per line, separated by a tab.
Each name identifies a distinct output directory. Reusing an output name
is an error in this standalone per-tag tool. For grouped samples, use STAR's
tag-aware Flex caller.

A named sample with no matching cells or no passing cells retains its own
row with zero final cells and zero UMIs in `flexfilter_summary.tsv`. No MEX
is emitted for that sample. If a previous matrix remains there, the run stops
and preserves it. Use a fresh output prefix.

The standalone command stages all sample matrices, EmptyDrops tables and the
summary before replacing any of them. A reported write or installation error
triggers rollback across these outputs. Existing files must be writable regular
files on a filesystem that supports hard links. Wait for a successful exit
before reading the results. This protection does not cover concurrent writers
or abrupt termination during file replacement.

### --allowed-tags

Path to TSV file with allowed tag sequences (one per line).

**Format**:
```
ACGTACGT
TGCATGCA
GGCCGGCC
```

Only composite barcodes with these tag sequences will be processed.

### --cells-per-tag-json

Path to JSON file specifying expected cells per tag (overrides auto-allocation).

**Format** (TODO - not yet implemented):
```json
{
  "ACGTACGT": 4000,
  "TGCATGCA": 5000,
  "GGCCGGCC": 3000
}
```

---

## Parameters

### Tag Allocation Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--simple-ed-expected-cells` (alias `--ordmag-expected-cells`) | 3000 | Expected cells for allocation |
| `--no-tag-weights-umi` | (off) | Allocate expected cells equally across tags instead of UMI-weighted |

### EmptyDrops Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--ed-sim-n` | 10000 | Monte Carlo iterations |
| `--ed-fdr` | 0.01 | FDR threshold for cell calling |
| `--ed-use-fdr` / `--ed-use-rawp` | FDR gate | Select the FDR gate or the raw p-value gate |
| `--ed-rawp-threshold` | - | Raw p-value threshold when the raw p-value gate is used |
| `--ed-lower-bound` | 500 | Inclusive UMI floor for candidates |
| `--ed-ambient-umi-max` | 100 | Maximum UMI count for ambient barcodes |
| `--ed-retain-count` | 120000 | Retain window size |
| `--use-simple-empty-drops` | (off) | Force Simple EmptyDrops (otherwise fallback only) |
| `--simple-ed-min-rescues` / `--simple-ed-min-ambient` / `--simple-ed-min-candidates` | 50 / 100 / 100 | Fallback triggers |
| `--bootstrap-seed` | 0 | Bootstrap RNG seed |

### Occupancy Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--total-partitions` | 115000 | Total partitions (for occupancy) |
| `--recovery-factor` | 0.606 | Recovery factor (1/1.65) |
| `--occupancy-percentile` | 0.999 | Percentile for occupancy cutoff |
| `--occupancy-sim-gems` | 1000000 | Monte Carlo GEMs |

### Output and Debug/Testing Flags

| Flag | Description |
|------|-------------|
| `--keep-cb-tag` | Keep full CB16+TAG8 barcodes in output (default: strip to 16 bases) |
| `--disable-occupancy` | Disable occupancy filter (for testing) |
| `--debug-tag-log` | Enable detailed per-tag logging |
| `--debug-output-dir <path>` | Directory for debug outputs |

---

## Output Format

### Per-Sample MEX Directories

For each sample with passing cells, the tool creates the following files.

```
<output-prefix>/<sample_label>/Gene/filtered/
  matrix.mtx          # Filtered sparse matrix (1-based)
  barcodes.tsv        # Filtered composite barcodes
  features.tsv        # Gene IDs/names (same as input)
```

### EmptyDrops Outputs

```
<output-prefix>/<sample_label>/Gene/filtered/EmptyDrops/
  emptydrops_results.tsv # Per-barcode EmptyDrops results
```

### Aggregate Summary

```
<output-prefix>/flexfilter_summary.tsv
```

Contains aggregate statistics across all tags/samples.

---

## Validation

### Check Output Structure

```bash
ls -R <output-prefix>/
```

Directory names match the supplied sample labels or the automatically derived labels.
Only samples with passing cells have a MEX directory containing counts.

### Verify Barcode Counts

```bash
wc -l <output-prefix>/<sample_label>/Gene/filtered/barcodes.tsv
```

Should match the number of passing cells for that sample.

### Compare to Expected

```bash
cat <output-prefix>/flexfilter_summary.tsv
```

Check total passing cells vs `--total-expected`

---

## Example Workflow

### 1. Run STAR with Inline-Hash MEX Writer

```bash
STAR ... (your params) \
  --outFileNamePrefix /storage/output/
```

**Output**: `/storage/output/InlineHashDedup_*.{mtx,tsv}`

### 2. Run FlexFilter

```bash
./run_flexfilter_mex \
  --mex-dir /storage/output \
  --total-expected 12000 \
  --output-prefix /storage/output/flexfilter
```

**Output**: Per-sample MEX in `/storage/output/flexfilter/<sample_label>/`

### 3. Load into Seurat/Scanpy

```r
# R/Seurat (sample label preserved)
library(Seurat)
sample_a <- Read10X("/storage/output/flexfilter/SampleA/Gene/filtered/")
seurat_obj <- CreateSeuratObject(sample_a, ...)
```

```python
# Python/Scanpy
import scanpy as sc
adata = sc.read_10x_mtx("/storage/output/flexfilter/SampleA/Gene/filtered/")
```

---

## Troubleshooting

### Error: "Could not open MEX directory"

Check that `--mex-dir` points to a directory containing `matrix.mtx`, `barcodes.tsv`, `features.tsv`.

### Error: "No composite barcodes found"

Check barcode format in `barcodes.tsv` - should be 24 characters (CB16 + TAG8).

### No samples to process

Check that the supplied list contains usable rows. For `--allowed-tags`,
at least one tag must occur in the composite matrix.

### Low cell counts

- Check `--total-expected` is reasonable
- Try adjusting `--ordmag-target-pct` or `--ed-fdr-threshold`
- Use `--debug-tag-log` to see per-stage filtering

---

## Notes

- **No Solo involvement**: This tool is completely independent of STAR's Solo pipeline
- **No replayer involvement**: Reads MEX directly, no keys.bin processing
- **Deterministic**: Given same inputs/params, produces identical outputs
- **Composite barcodes**: Handles CB16+TAG8 format (24 chars total)
- **Tag extraction**: Automatically extracts last 8 chars as tag sequence

---

## Status

✅ **Implemented**: Basic CLI framework, FlexFilter integration  
✅ **Tested**: Compiles with libflex  
⏳ **TODO**: JSON parsing for `--cells-per-tag-json`  
⏳ **TODO**: Add synthetic test case  

**Date**: 2025-11-23  
**Version**: 1.0
