## Introduction

`process_features` is a collection of fast, parallelized utilities for feature barcode processing in single-cell experiments. It provides tools for feature assignment, demultiplexing, and feature calling, serving as a powerful, open-source alternative to proprietary tools.

**Key components:**
- **`assignBarcodes`** - Feature barcode assignment from FASTQs
- **`call_features`** - Feature calling with dominant mode or CR9-compatible GMM
- **`demux_fastq`** - FASTQ demultiplexing by probe barcode
- **`demux_bam`** - BAM-based probe × cell-barcode matrix generation
- **`libprocess_features.a`** - Static library for programmatic integration

This module is part of STAR-suite and uses khash for all hash table operations (no GLib dependency).

---

## assignBarcodes

`assignBarcodes` is a fast, parallelized utility designed for targeted sequencing analysis in single-cell experiments. It efficiently assigns feature barcodes from FASTQ files to a known set of sequence barcodes.

Key features include:
- **Tiered Hash Lookup:** When all features have the same length, reads are matched against prebuilt exact, 1-mismatch and 2-mismatch hash tables. The exhaustive search below is the fallback for reads the tables cannot serve (see [Search methodology](#search-methodology)).
- **Exhaustive Search:** Unlike other tools, `assignBarcodes` can perform an exhaustive search, enabling it to identify feature barcodes in both ATAC-seq and RNA-seq data, significantly increasing coverage in targeted sequencing.
- **Advanced Error Correction:** Implements customizable error correction for sequence barcodes, handling substitutions and indels, inspired by methodologies used in tools like CellRanger.
- **Fuzzy Matching:** Provides fuzzy matching capabilities for feature sequences to account for sequencing errors.
- **UMI Deduplication:** Correctly handles UMI-based deduplication with strategies tailored for different sequencing assays (e.g., targeted vs. whole-transcriptome). It intelligently handles UMI sequencing errors by identifying and collapsing connected cliques of similar UMIs.
- **High Performance:** Achieves high processing speeds (e.g., ~1 million reads/second on a standard laptop for targeted sequencing) through multi-level parallelization.

## Quick start
### Installation

On Ubuntu/Debian:
```bash
sudo apt-get update
sudo apt-get -y install build-essential zlib1g-dev
cd process_features
make
sudo cp assignBarcodes /usr/local/bin
```

**Note:** Heatmap generation now uses Plotly (HTML+JSON) and has no external dependencies. The previous Cairo/PNG dependency has been removed.

#### Docker
Alternatively, you can use the Docker container `biodepot/process_features:latest` or build it from the provided Dockerfile.

## Usage

Directory discovery accepts names ending in `.fastq` or `.fq`, optionally
followed by `.gz`, `.bgz` or `.bgzf` (case-insensitive). The feature readers use
zlib and accept plain FASTQ, gzip and BGZF content. Receipt files such as
`sample_R1_001.fastq.gz.receipt.json` are not reads. Symbolic links are selected
by their entry name and must resolve to a regular file. Explicit file lists
retain their existing behavior. Discovery preserves the alphabetical order,
mate pairing and split-read validation of the selected files.

```bash
assignBarcodes [options] [directory1 directory2 ...]
```

The tool can accept input FASTQ files in two ways:
1.  **By directory:** Positional arguments specifying directories containing FASTQ files. The tool will search for files matching the patterns for barcode, forward, and reverse reads.
2.  **By file list:** Using `--barcode_fastqs`, `--forward_fastqs`, and `--reverse_fastqs` to provide comma-separated lists of files.

## Flags and Descriptions

### Input & Output Files

| Flag | Argument | Description | Default |
| :--- | :--- | :--- | :--- |
| `-w`, `--whitelist` | `[filename]` | Whitelist file for sequence barcodes. | (required) |
| `-f`, `--featurelist` | `[filename]` | Feature list file (CSV with 'name' and 'sequence' columns). | (required) |
| `-d`, `--directory` | `[path]` | Base output directory. A subdirectory will be created for each sample. | (required) |
| `--filtered_barcodes` | `[filename]` | A file containing a list of barcodes to process, one per line. If provided, only these barcodes will be processed. | |
| `--min_heatmap` | `[int]` | Minimum deduped count for a feature to be included in the Feature Counts Heatmap. | 0 |
| `--barcode_fastqs` | `[string]` | Comma-separated list of barcode FASTQ files. | |
| `--forward_fastqs` | `[string]` | Comma-separated list of forward read FASTQ files. | |
| `--reverse_fastqs` | `[string]` | Comma-separated list of reverse read FASTQ files. | |
| `--barcode_fastq_pattern` | `[string]` | Pattern to identify barcode FASTQ files in directories. | `_R1_` |
| `--forward_fastq_pattern` | `[string]` | Pattern to identify forward read FASTQ files. | `_R2_` |
| `--reverse_fastq_pattern` | `[string]` | Pattern to identify reverse read FASTQ files. | `_R3_` |

When a FASTQ directory is supplied, read-pattern matches are resolved as mate
sets rather than as independent filename substrings. If a name contains more
than one `_R1_` token, each position is tested by replacing that occurrence
with the configured R2/R3 patterns. The unique position that produces existing
mates is used. Multiple mate-producing positions are rejected as ambiguous.
| `-k`, `--keep_existing` | | If output files exist, skip processing for that sample. | `false` |

### Barcode & Feature Processing

| Flag | Argument | Description | Default |
| :--- | :--- | :--- | :--- |
| `-b`, `--barcode_length`| `[int]` | Length of the sequence barcode. | `16` |
| `-u`, `--umi_length` | `[int]` | Length of the Unique Molecular Identifier (UMI). | `12` |
| `-o`, `--feature_constant_offset`| `[int]` | Global feature offset. If not provided, auto-detected from pattern column. | auto |
| `-B`, `--barcode_constant_offset`| `[int]` | Starting position of the barcode and UMI in the read. | `0` |
| `--limit_search` | `[int]` | **Hard bound**: restrict feature search to `N` bases around `feature_constant_offset`. No global fallback outside the window is performed. Set to `-1` to search the entire read. | `-1` |
| `--feature_limited_mode` | `in_window_full` or `in_window_simple` | In-window matcher when `--limit_search >= 0`. Both modes are strictly confined to the search window; no out-of-window rescue occurs. | `in_window_full` |
| `--feature_limited_fallback` | `full` or `simple` | **Deprecated** alias for `--feature_limited_mode`. Accepts `full`/`simple` (equivalent to `in_window_full`/`in_window_simple`). Emits a deprecation warning. | |
| `--feature_prehash_max_hamming` | `[int]` | Deepest feature hash table to build (0 = none, 1 = exact + 1-mismatch, 2 = exact + 1- and 2-mismatch). See [Tiered hash lookup](#tiered-hash-lookup). | `2` |
| `--feature_prehash_max_entries` | `[int]` | Entry budget; a mismatch table whose estimated size exceeds it is not built. | `50000000` |
| `--feature_prehash_memory_budget` | `[bytes]` | Memory budget for the hash tables (`0` = auto-detect). | `0` |
| `--force_individual_offsets` | | Use per-feature offsets from pattern column (slower for large feature sets). | `false` |
| `-r`, `--reverse_complement_whitelist` | | Reverse complement the whitelist barcodes before use. | `false` |
| `-a`, `--as_named` | | Treat all input files as part of a single sample. | `false` |

### Error Correction & Thresholds

| Flag | Argument | Description | Default |
| :--- | :--- | :--- | :--- |
| `-m`, `--maxHammingDistance` | `[int]` | Maximum Hamming distance for a feature sequence to be considered a match (inclusive). | `1` |
| `--umi_dedup` | `connected`, `legacy`, `unique`, `corroborated`, `quality`, `quality-drop` or `weighted` | Feature UMI grouping and vote. | `connected` |
| `--umi_seed` | unsigned 64-bit integer | Reproducible draw for weighted or quality assignment. | `0` |
| `-s`, `--stringency` | `[int]` | Stringency for UMI deduplication. See [UMI de-duplication](#umi-de-duplication) section for details. | `1` |
| `-i`, `--min_counts` | `[int]` | Minimum read count for a UMI clique to be considered for counting. | `0` |
| `-M`, `--min_posterior` | `[float]` | Minimum posterior probability to rescue a barcode with sequencing errors. | `0.975` |
| `--max_barcode_mismatches` | `[int]` | Maximum number of whitelist candidates one substitution away. Exceeding the cap rejects rescue. | `3` |
| `--barcode_prior` | `matched` or `exact` | Estimate support from matched reads or all exact whitelist observations. | `matched` |
| `--barcode_pseudocount` | `[float]` | Finite nonnegative support added to each candidate before quality weighting. | `1` |
| `--feature_n` | `[int]` | Maximum number of 'N' bases allowed in a feature sequence. | `1` |
| `--barcode_n` | `[int]` | Maximum number of 'N' bases allowed in a sequence barcode. | `1` |
| `--max_reads` | `[long]` | Maximum number of reads to process from each FASTQ file. | `0` (all) |
| `--min_prediction` | `[int]` | Minimum prediction threshold for feature assignment (advanced, rarely needed). | `1` |

### EM Fitting (Removed)

*The EM fitting functionality has been removed from this version. Feature assignment now uses direct counting only.*

### Performance & Parallelism

| Flag | Argument | Description | Default |
| :--- | :--- | :--- | :--- |
| `-t`, `--threads` | `[int]` | Maximum number of concurrent processes (samples to process in parallel). | `8` |
| `-S`, `--search_threads` | `[int]` | Manually set the number of threads for the feature search step (per consumer thread). Overrides automatic allocation. | `4` |
| `-c`, `--consumer_threads_per_set`| `[int]` | Manually set the number of consumer threads per sample. Overrides automatic allocation. | `1` |
| `-R`, `--read_buffer_lines` | `[int]` | Number of lines for the read buffer. | `1024` |
| `-L`, `--average_read_length` | `[int]` | Estimated average read length for buffer allocation. | `300` |

### Namespace & Compatibility

| Flag | Argument | Description | Default |
| :--- | :--- | :--- | :--- |
| `--translate_NXT` | | Complement positions 8 and 9 of cell barcodes at output/filter stages. | `false` |
| `--source_namespace` | `NXT` or `TRU` | Namespace of the filtered barcode file. Required when `--filtered_barcodes` is used (unless `--allow_union_whitelist` is set). When source != target, barcodes are normalized at ingress. | — |
| `--target_namespace` | `NXT` or `TRU` | Namespace of assignment output. Required when `--filtered_barcodes` is used (unless `--allow_union_whitelist` is set). | — |
| `--allow_union_whitelist` | | Accept mixed NXT+TRU whitelist and filtered barcode files. Expands filtered barcodes at ingress so both namespace forms are present. Legacy compat for raw 3M-february-2018.txt union whitelists. | `false` |

### Miscellaneous

| Flag | Argument | Description | Default |
| :--- | :--- | :--- | :--- |
| `-v`, `--debug` | | Enable verbose debug output. | `false` |


## Example Usage

```bash
./assignBarcodes \
    -d ./output_dir/ \
    -w /path/to/10x_whitelist.txt \
    -f /path/to/features.csv \
    -T 32 \
    -t 8 \
    -m 5 \
    -u 12 \
    -o 26 \
    --limit_search 5 \
    --barcode_fastq_pattern R1 \
    --forward_fastq_pattern R2 \
    /path/to/sample1_fastqs/ \
    /path/to/sample2_fastqs/
```
This command processes two samples located in separate directories. It uses 32 available threads, forking up to 8 sample-processing jobs at a time.

## Anchor-first guide search

`--guide_anchor auto` preserves the configured search. With learned offsets
it checks the limited window (center and ±1) without requiring fresh
flank matches, including for eligible imperfect guides. Use
`--guide_anchor exact` to scan every read for complete reference flanks,
then compare the adjacent guide bases at each occurrence. Each pattern
needs `(BC)` and at least one fixed A, C, G or T. Pattern N is a wildcard.
The guide N and Hamming limits apply independently inside the guide window.
With `--feature_n 1 -m 1`, a read can have one N and one substitution
at another position. The matcher uses the minimum Hamming distance over
possible replacements of the N. The unique best guide within the
Hamming limit wins. A tie between guides drops the
read. Repeated occurrences of one winning guide count once.

Exact search skips offset detection and bootstrap learning. A guide can
appear at a new position or first appear late in a library. UMI grouping
is independent. See [STAR integration and examples](../../../docs/feature_barcodes.md#guide-anchor-matching).

## Feature Offset Detection

By default, `assignBarcodes` automatically detects the optimal feature offset from the pattern column in your feature reference CSV. This provides the best balance of speed and accuracy for most datasets.

### How It Works

1. **Pattern Column**: If your feature CSV contains a `pattern` column with `(BC)` markers (e.g., `ACGTACGT(BC)TGCA`), the offset is extracted as the position of `(BC)`.

2. **Auto-Detection**: At startup, `assignBarcodes` scans all feature offsets and finds the **dominant offset** (the offset used by the most features):
   - If all features share the same offset → uses it as global offset (fast path)
   - If multiple offsets detected → **warns** and proceeds with dominant offset

3. **Heterogeneity Detection**: Multiple offsets are flagged if the second-most-common offset is used by more than 5% of features relative to the dominant offset. This threshold catches meaningful heterogeneity while ignoring one-off outliers.

4. **User Override**: You can explicitly control offset behavior:
   ```bash
   # Use specific global offset (skip auto-detection)
   --feature_constant_offset 26
   
   # Force per-feature offsets (slower for large feature sets)
   --force_individual_offsets
   
   # Make heterogeneous offsets a fatal error (strict preflight)
   --strict-offset-check
   ```

### Offset Control Flags

| Flag | Description |
|------|-------------|
| `--feature_constant_offset N` | Use explicit global offset N (skips auto-detection) |
| `--force_individual_offsets` | Use per-feature offsets from pattern column (slower for 10k+ features) |
| `--strict-offset-check` | Error instead of warn on heterogeneous offsets (for automated pipelines) |

### Default Behavior (Warning)

```
WARNING: Multiple feature offsets detected in pattern column.
         Dominant offset: 26 (used by 9500 features)
         Other offsets detected:
           offset 30: 500 features (5.3%)

         Proceeding with dominant offset 26.
         Use --force_individual_offsets for per-feature offsets, or
         --strict-offset-check to make this an error.

[offset-detect] Auto-detected global offset: 26 (from 10000 features with pattern)
```

### Strict Mode (Error)

With `--strict-offset-check`, heterogeneous offsets produce an error:

```
WARNING: Multiple feature offsets detected in pattern column.
         Dominant offset: 26 (used by 9500 features)
         Other offsets detected:
           offset 30: 500 features (5.3%)

ERROR: --strict-offset-check is set. To proceed, choose one of:
  1. --force_individual_offsets   Use per-feature offsets (slower for large feature sets)
  2. --feature_constant_offset 26  Use dominant offset globally (faster)
  3. Remove --strict-offset-check to use dominant offset with warning
```

### When to Use `--force_individual_offsets`

Use this flag when your feature reference contains features with genuinely different offsets (e.g., mixed CRISPR guide lengths like 15bp, 16bp, 20bp). This enables per-feature offset matching but is **slower for large feature sets (10k+ features)** due to per-read offset array lookups.

---

## Search methodology

#### Initial fixed position search
For targeted sequencing, most of the of read sequences will have a constant start sequence of fixed length. `assignBarcodes` attempts to make a match here first. If no match is found, then it does a more expensive exhaustive search. The scope of this search can be controlled with the `--limit_search` flag.

#### Windowed search (`--limit_search`)

When `--limit_search N` is set (N >= 0), feature matching is **strictly confined** to a window of N bases on either side of `feature_constant_offset`. This is a **hard bound**: reads whose true feature falls outside the window will remain unmatched. No global fallback or out-of-window rescue is performed.

Within the window, offsets are tried in deterministic order (0, +1, -1, +2, -2, …) using a distance-phased policy: exact matches are tried at all candidate positions first, then Hamming-1 matches, then Hamming-2, etc. up to `maxHammingDistance`.

The `--feature_limited_mode` flag selects which in-window matcher is used:
- **`in_window_full`** (default) — uses `simpleCorrectFeature` with distance-phased sweeps across all candidate offsets.
- **`in_window_simple`** — same in-window matching; differs only in stats tracking labels.

The old `--feature_limited_fallback` flag is a deprecated alias that accepts `full`/`simple` and maps them to the corresponding `in_window_*` mode.

#### Union whitelist support (`--allow_union_whitelist`)

Some legacy workflows (particularly those using the raw `3M-february-2018.txt` file or early STARsolo runs before namespace separation) produce filtered barcode sets containing a mix of NXT and TRU namespace barcodes. By default, `assignBarcodes` expects single-namespace inputs and may miss cells when the filtered barcode namespace doesn't match the assignment namespace.

When `--allow_union_whitelist` is set:
1. At filtered barcode ingress, each barcode's NXT/TRU translation (complement of positions 8 and 9) is computed and inserted into the hash if not already present.
2. This doubles the coverage of the filtered barcode set so both namespace forms are available for downstream lookup regardless of which namespace a read's cell barcode is in.
3. A `WARNING` is emitted to stderr reporting the number of translations added.
4. The expansion is idempotent — running it twice produces the same result.
5. On allocation failure the tool aborts with a clear error rather than silently proceeding with a partial expansion.

This flag does **not** change feature matching, Hamming distance scoring, or assignment logic. It only affects the filtered barcode ingress path.

> **Important:** `filtered_barcode_hash_contains()` uses strict exact-only matching (no runtime translated fallback).  If filtered barcodes are in a different namespace than the assignment output, barcodes will be silently dropped unless you either (a) set `--source_namespace` and `--target_namespace` for ingress normalization, or (b) use `--allow_union_whitelist` for mixed-namespace files.

**When to use**: Only for legacy datasets where the filtered barcode file is known to contain mixed-namespace barcodes. New workflows should use namespace-split whitelist files and explicit chemistry settings.

**STAR integration**: Use `--crAssignAllowUnionWhitelist 1` in the STAR parameter file to enable this mode through the STAR pipeline.

#### Tiered hash lookup
When every feature in the reference has the same length, `assignBarcodes` builds hash tables when it loads the feature list: the exact feature sequences, every sequence within 1 mismatch of a feature, and every sequence within 2 mismatches. `--feature_prehash_max_hamming` (default 2) sets the deepest table, and a mismatch table is not built if its estimated size exceeds `--feature_prehash_max_entries` or `--feature_prehash_memory_budget`. A table entry that is equally close to two different features is marked ambiguous when the table is built, and a read that hits it is left unassigned rather than given to either feature.

At each candidate position a read is looked up in the exact table, then in the 1-mismatch table, then in the 2-mismatch table, up to the mismatch ceiling (`-m`). When the table for the ceiling has been built, a miss there is final for that position and no Hamming scan is run. A ceiling of 1 is therefore served by the 1-mismatch table; the LARRY library (245,979 barcodes) in the MSK 30-KO Perturb-seq benchmark ran this way (`star_max_hamming` 1).

#### Exhaustive search
The exhaustive search (fast-Hamming) is the fallback behind the hash tables. It is used when the mismatch ceiling is above 2, when the tables were not built (for example, features of different lengths), and, with `--limit_search -1`, to look through the rest of the read when no feature is found near the expected offset. The exhaustive search checks the entire read against all the feature barcodes at all possible starting positions in the read. For ATAC-seq the search is done in both orientations. We use a novel method that converts the query and match sequences to bitcodes. We uses bitwise ops and a lookup table for hamming distance evaluation of 4 basepairs chunks with a bitops and lookup and can be vectorized by the compiler for even greater speedup. Additionally, the search is broken down into four independent subsearches which are performed in parallel for a 16x speedup over the simple Hamming search.

## Error correction
### Sequence barcodes
For ambiguous barcodes, `--barcode_prior matched` uses the feature-matched
reads with valid UMIs and exact or uniquely corrected barcodes.
`--barcode_prior exact` instead counts exact input barcodes once before
feature and UMI validation. It cannot be combined with `--legacy-cb-rescue`.
Both choices work with all three UMI grouping rules. For example,
`--barcode_prior exact --barcode_pseudocount 0.5 --max_barcode_mismatches 7`
keeps unseen candidates in the posterior with half a count each.
See [the weighting rule and STAR options](../../../docs/feature_barcodes.md#cell-barcode-rescue).

The error correction handles Ns (unknown base pairs) and sequencing errors. To take into account sequencing errors, a barcode can be at most 1 base pair different from a single valid barcode and then it will be assigned to that barcode. If there are multiple barcodes, then we look at the quality scores and the number of barcodes variants observed and find the most likely match for the barcode based on the posterior probability. This is described in the Cell Ranger documentation.
To handle N's the user specifies a maximum number of Ns (`--barcode_n`) that are tolerated. All the possible base pairs are substituted for an N and then compared to see if a unique barcode is found.
### Feature barcodes
To handle sequencing errors, the user specifies a maximum Hamming distance (`-m`). If a sequence matches a feature barcode within the Hamming distance and uniquely to a sequence with a minimum distance then it is assigned to that feature barcode. For N's up to a maximum specified by the user (`--feature_n`), all possible variations are generated for the N's and checked against the possible sequences. If there is a unique best match (minimum Hamming distance) that is less than or equal to the maximum Hamming distance (inclusive) then it is assigned to that feature barcode. When the hash tables are in use, a unique hit at the expected position is final and a hit on an ambiguous table entry leaves the read unassigned. Otherwise assignments are tentative, pending the completion of the comprehensive search (unless there is an exact match). If there is no exact match, the comprehensive search attempts to find a better match.

## Feature Assignment (Simplified)

Feature assignment now uses direct counting without probabilistic modeling. Each read that matches a feature sequence within the allowed Hamming distance is directly counted towards that feature. This provides a simpler, more transparent approach to feature quantification.

## UMI de-duplication

For each library, count supporting reads for each cell barcode, feature
and UMI after read assignment and cell barcode correction.

- **`--umi_dedup connected` (default)** pools all features in a cell.
  Join UMIs one substitution apart, including through chains of neighbors.
  Sum read support by feature within each connected component.
- **`--umi_dedup legacy`** compares raw UMIs within each cell and feature.
  For each UMI, consider itself and its one-substitution neighbors.
  Choose the UMI with the most original reads for this feature. On a tie,
  choose the lexicographically largest UMI (A < C < G < T). Move the
  reads once, simultaneously. Regroup by cell and corrected UMI and sum
  support by feature. A 4–3–2 split gives the first feature one molecule.
  A 4–4–2 split gives none. The one-base comparison is between UMIs.
  Feature sequence matching still uses `-m`.
- **`--umi_dedup unique`** groups reads by corrected barcode and identical
  raw UMI. Count one molecule for the sole read leader when total reads
  exceed `--min_counts`. A 4–3–2 split gives one molecule to the first
  feature. A 4–4–2 split gives none. Neighboring UMIs stay separate.
  No seed is needed.
- **`--umi_dedup corroborated`** awards a read tie to the tied leader
  with uniquely most outright wins in other qualifying UMIs of the
  cell. Equal or absent support leaves it unassigned.
- **`--umi_dedup quality-drop`** retains the read leaders, then breaks
  ties by mean UMI Phred followed by mean matched guide Phred. It drops
  unresolved ties. The guide score excludes flanks and accounts for guide length.
- **`--umi_dedup quality`** uses the same comparisons, then draws uniformly
  among any remaining leaders with `--umi_seed` (default 0). Both quality
  modes require Phred+33 input and keep distinct UMI sequences separate.
- **`--umi_dedup weighted`** keeps distinct UMI sequences separate, even
  one substitution apart. Each corrected cell barcode and identical raw UMI
  with more than `--min_counts` total reads yields one molecule. The probability
  of choosing a feature is its read fraction in that group. This applies to
  ties and unequal counts alike. A single supported feature always wins.

All four identical-UMI modes require `-s 1` and apply to the whole standalone
input panel. Supply a guide panel for guide analysis. In all four modes
`stats.txt` records `umiDedup`, `umiDedupRule` and `umiMinCounts`.
Weighted and quality also record `umiSeed`. Plain `star_feature_call` and the C API
include single reads by default in these four modes. STAR and assignBarcodes
include them in all modes at the default stringency and minimum.
See [read floors, seed and reference order](../../../docs/feature_barcodes.md#using-identical-umi-modes).

The legacy tie rule above is a change since v1.14.0, which kept the source
when no single neighbor was strictly stronger than all other candidates.
For example, with one read each on two neighboring UMIs of the same guide,
the new rule yields one count. If one UMI has more reads, its depth takes
priority over sequence order. The tie rule applies only within a feature.
Routing uses the raw counts after barcode rescue. Temporary storage is
reused for each connected component, including isolated UMIs.

The `[pf-umi]` log line identifies the rule as `legacy_one_hop_max_lex_v2`,
`connected_v1`, `identical_unique_max_v1`, `identical_read_weighted_v1`,
`identical_max_phred_drop_v1` or `identical_max_phred_draw_v1`.
Weighted and quality logs also record the seed. STAR receipts record `umiDedupRule` and ADT provenance
records `umi_dedup_rule`. See the [comparison on saved inputs](../../../docs/FEATURE_GUIDE_AND_UMI_DECISIONS.md).

### Voting in connected and legacy groups

- At the default `-s 1`, legacy keeps the unique read leader. Connected
  also requires its fraction to exceed 0.001.
- At `-s 2` through `-s 999`, both modes require a unique leader with a
  read fraction strictly above `stringency / 1000`. Use `-s 500` for a
  strict majority.
- At `-s 1000` and higher, only groups with one supported feature qualify.
- For the above rules, the group's read total must exceed `--min_counts`.
  The winner receives one count. At `-s 0`, each feature whose own read
  count exceeds `--min_counts` receives one count.

### Parallelization

There are two main levels of parallelization used in `assignBarcodes`:
1.  **Process-Level Parallelism**: For handling multiple samples, `assignBarcodes` can fork a separate process for each sample. The maximum number of concurrent processes is controlled by `-t`. This is highly efficient for processing large datasets with many samples.
2.  **Thread-Level Parallelism**: Within each sample's process, a multi-threaded producer-consumer model is used.
    -   **Producer-Consumer Model**: One thread reads the FASTQ files (barcode, forward, and reverse reads) and populates a buffer. Multiple consumer threads pull data from this buffer to perform barcode processing and feature assignment.
    -   **Parallel Hamming Search**: The exhaustive search for feature sequences (the fallback behind the hash tables) is parallelized using OpenMP. The search is broken down into four independent sub-searches that are executed concurrently. The number of threads for this search can be controlled with `-S`.

The number of consumer threads is managed with the `-c` flag. This two-level parallel architecture ensures high performance by maximizing CPU utilization across multiple cores and machines.

### Feature and sequence file formats

**Sequence barcodes** (`--whitelist`) are provided one barcode per line. Standard sequence barcode whitelists from 10x work fine.

**Feature barcodes** (`--featurelist`) should be provided as comma separated files with a header line. The header line must contain a 'sequence' field and a 'name' field. The other fields are ignored.

### Output format
The assignments are outputted in matrix market format which essentially has 3 files listing the barcodes, features and count matrix.

### QC files
#### Run stats
In the output directory for each sample, `stats.txt` contains run statistics.
```
Total feature counts 31993392
Total deduped feature counts 6765455
Total unique barcode UMIs 9148050
Total whitelisted barcodes 259694
Total_unmatched_reads 7236844
Percentage reads assigned to barcode 81.5529
```
#### Matched sequences
Each assigned feature sequence is listed in the `feature_sequences.txt` file.
```
Feature Index Sequence Hamming_distance Counts Feature_name
  1 CAACTGCGTCCATGAAACAATAGACGCAGTTGAGAGTGGC  0      11 5_PDX1
  2 GGTATGTGAACATACAACATAGGAGTTGGTTACAAGGAAT  0      32 12_PAX6
  2 GGTATGTGAACATACAACATAGaAGTTGGTTACAAGGAAT  1       1 12_PAX6
...
```
Each of the matched sequences is displayed under the feature index that they are matched to. Mismatches relative to the reference feature are shown in lowercase.

#### Interactive Average UMI Histogram Plot
An interactive HTML plot file named `umi_counts_histogram.html` is generated in each sample's output directory. This plot displays the cumulative histogram of feature counts per barcode, overlaid with the Expectation-Maximization (EM) model fit.

Key features of this plot include:
- **Interactive Scales:** A dropdown menu allows switching the Y-axis between linear and logarithmic scales for better visualization of count distributions.
- **Component Visualization:** The individual components of the EM fit (e.g., noise, signal, multiplets) are plotted as separate lines.
- **Cutoff Lines:** Vertical lines indicate the minimum and maximum signal cutoffs determined by the EM model.
- **Detailed Information:** Hovering over the plot provides detailed information about the observed counts and the fitted model values.

This plot is crucial for quality control, allowing for a visual assessment of the EM model's performance and the resulting signal-to-noise separation.


###### Histogram example
![Histogram example](./graphics/umi_histogram.png)

## Repository Organization

The repository is organized into the following main directories:

-   **`src/`**: Contains all the C source code files.
    -   `main.c`: The main entry point for `assignBarcodes`.
    -   `assignBarcodes.c`: Core logic for barcode assignment, error correction, and feature matching.
    -   `call_features.c`: Feature calling implementation (dominant mode + GMM mode).
    -   `call_features_main.c`: CLI entry point for `call_features` tool.
    -   `gmm.c`: 1D 2-component GMM with tied covariance (CR9-compatible).
    -   `pf_api.c`: Library API implementation for programmatic integration.
    -   `demux_fastq.c`: FASTQ demultiplexing by probe barcode.
    -   `demux_bam.c`: BAM-based probe × cell-barcode matrix generation.
    -   `plot_histogram.c`: Functions for generating interactive QC histograms.
    -   `io.c`: Functions related to reading FASTQ files and handling input.
    -   `memory.c`: Memory management utilities, including memory pools.
    -   `queue.c`: Queue data structure for parallel processing.
    -   `utils.c`: Helper functions used across the application.
    -   `globals.c`: Definitions of global variables.
    -   `heatmap.c`: Functions for generating QC heatmap HTML/JSON outputs.
    -   `barcode_match.c`: Barcode matching and k-mer lookup functions.
-   **`include/`**: Contains all the header files.
    -   `pf_api.h`: **Public library API** for programmatic integration.
    -   `call_features.h`: **Feature calling API** (dominant + GMM modes).
    -   `gmm.h`: **GMM algorithm header** for CR9-compatible calling.
    -   `common.h`: Common headers, structs, and macros.
    -   `khash_wrapper.h`: Wrapper for klib's khash library (no GLib dependency).
    -   `prototypes.h`: Function prototypes for `src/` functions.
    -   `globals.h`: Header for global variables.
    -   `io.h`: Header for I/O functions.
    -   `memory.h`: Header for memory management utilities.
    -   `queue.h`: Header for the queue data structure.
    -   `utils.h`: Header for utility functions.
    -   `plot_histogram.h`: Header for histogram plotting functions.
    -   `heatmap.h`: Header for heatmap generation functions.
    -   `barcode_match.h`: Header for barcode matching functions.
-   **`tests/`**: Contains test programs.
    -   `test_pf_api.c`: Test program for library API validation.
    -   `test_max_hamming_inclusive.sh`: Hamming distance test script.
    -   `test_limit_search_hard_bound.sh`: Verifies `--limit_search` hard-bound semantics and `--feature_limited_mode` / `--feature_limited_fallback` alias parity.
    -   `test_union_whitelist.c`: Tests `expand_hash_union_namespace()` expansion logic and `filtered_barcode_hash_contains()` with mixed NXT+TRU barcode sets.
-   **`scripts/`**: Contains utility scripts for testing and other purposes.
-   **`Makefile`**: The main makefile for compiling the project.

### Build Targets

```bash
make all          # Build library + all CLI tools
make lib          # Build libprocess_features.a only
make tools        # Build CLI tools only
make test         # Build test programs
make clean        # Remove all build artifacts
```

### Conditional Build Flags

```bash
make DEBUG=1       # Debug symbols, no optimizations
```

### From STAR-suite Root

```bash
make process-features-tools   # Build process_features module
make process-features-lib     # Build libprocess_features.a only
make all                      # Build everything including process_features
``` 

## QC and Interactive Plots

### Interactive UMI Count Histogram

An interactive HTML plot (`umi_counts_histogram.html`) is generated in each sample's output directory. This plot provides a simple visualization of UMI count distributions for quality control purposes.

**Key features:**
- **Simple Histogram:** Shows the frequency distribution of UMI counts across all features.
- **Interactive Display:** Basic Plotly-based visualization with hover information.
- **Quality Assessment:** Helps identify overall count distribution patterns and potential data quality issues.

---

### Feature Counts Heatmap

An interactive heatmap (`Feature_counts_heatmap.html`) and data file (`Feature_counts_heatmap.json`) are generated for each sample. The heatmap shows:
- **Rows:** Features.
- **Columns:** UMI counts (starting from 1).
- **Color Intensity:** Number of barcodes with that UMI count for the feature.
- **Bar Graph:** Above the heatmap, a bar graph shows the total number of barcodes for each UMI count across all features.
- **Color Bar:** Indicates the scale of counts (Plasma colorscale).
- **Filtering:** Only features with deduped counts above the threshold set by `--min_heatmap` are shown.

This heatmap provides a visual summary of the count distribution for each feature, helping to identify features with abnormal count profiles or multiplet artifacts.

**Output files:**
- `Feature_counts_heatmap.html` - Interactive Plotly visualization
- `Feature_counts_heatmap.json` - Raw matrix data for programmatic access

---

### Feature Richness Heatmap

A second heatmap (`Feature_types_heatmap.html` + `Feature_types_heatmap.json`) is generated for each sample to visualize feature richness:
- **Rows:** Features.
- **Columns:** The total number of unique feature types present in a barcode (richness level).
- **Color Intensity:** The number of barcodes where the given feature (row) was observed that contained a specific total number of feature types (column).
- **Bar Graph:** Above the heatmap, a bar graph shows the total number of barcodes for each richness level across all features.
- **Color Bar:** Indicates the scale of counts (Plasma colorscale).
- **Filtering:** Only features with at least one observed count are shown.

This heatmap helps visualize the complexity of features within single barcodes, which is useful for identifying potential multiplets and assessing the overall quality of the feature capture.

**Output files:**
- `Feature_types_heatmap.html` - Interactive Plotly visualization
- `Feature_types_heatmap.json` - Raw matrix data for programmatic access

---

### JSON Data Format

The JSON heatmap data files contain:
```json
{
  "title": "Feature Counts (Deduplicated) Heatmap",
  "feature_labels": ["Feature1", "Feature2", ...],
  "column_labels": [1, 2, 3, ...],
  "column_sums": [100, 50, 25, ...],
  "matrix": [[1, 2, 0], [0, 5, 3], ...],
  "type": "deduped_counts",
  "num_features": 10,
  "num_filtered_features": 8,
  "num_columns": 50
}
```

---

*For more details on the plotting implementation, see `src/plot_histogram.c` and `src/heatmap.c`.* 

---

## call_features – Feature Calling Tool

`call_features` assigns dominant features (perturbations) to cells based on UMI counts from MEX output. It supports two modes:

### Dominant Mode (Default)
Uses deterministic thresholding rules:
- If no features pass `min_counts`: Unassigned
- If one feature passes: Assigned, if the ratio test passes
- If multiple pass, dominant assigned if:
  - `max_count/total >= fraction` AND
  - `max_count - second_max >= margin` (second_max among the passing features) AND
  - the ratio test passes
- Ratio test (`--min-ratio R`, off by default): the top count is at least R times the
  second-largest count over all features, including features below `min_counts`
- Otherwise: Multiplet (ambiguous)

For a pure top/second rule, turn off the fraction test: `-m 3 -f 0 --min-ratio 2` assigns
the top feature when it has at least 3 UMIs and at least twice the UMIs of any other feature.
Barcodes with no counts in the matrix are not listed.

### GMM Mode (CR9-Compatible)
Uses Gaussian Mixture Model per-feature, compatible with Cell Ranger 9:
- Transforms counts: `x = log10(1 + counts)`
- Fits 2-component GMM with tied covariance
- Positive component = component with higher mean
- Cell positive if: `counts >= min_umi_threshold` AND assigned to positive component

**Note**: For exact CR9 parity, use filtered barcodes (cells) not raw barcodes. See parity test in `plans/CR9_feature_calling_GMM_plan.md`.

### Usage

```bash
# Dominant mode (default)
./call_features /path/to/mex /path/to/output

# GMM mode (CR9-compatible)
./call_features --gmm /path/to/mex /path/to/output

# GMM with custom threshold
./call_features --gmm --min_umi 5 /path/to/mex /path/to/output
```

### CLI Options

| Flag | Argument | Description | Default |
|------|----------|-------------|---------|
| `--gmm` | – | Use CR9-compatible GMM calling | off |
| `-m`, `--min_counts` | int | (Dominant) Min UMI count for consideration | 2 |
| `-f`, `--fraction` | float | (Dominant) Required fraction for dominant | 0.8 |
| `-g`, `--margin` | int | (Dominant) Required margin over second-best | 1 |
| `--min-ratio` | float ≥ 1 | (Dominant) Required top/second ratio, second over all features | off |
| `-u`, `--min_umi` | int | (GMM) Minimum UMI threshold | 3 |

### Output Files

**Dominant mode:**
- `feature_calls.csv` – Per-cell feature assignments
- `feature_calls_summary.txt` – Summary statistics
- `feature_call_details.csv` – Per-cell call with the top and second features over all
  features, their UMIs, the cell's total UMIs and the top/second ratio (`inf` when there is
  no second feature). Written by the CLI; the STAR-integrated dominance call does not write it.

**GMM mode (CR9-compatible):**
- `protospacer_calls_per_cell.csv` – Per-cell feature calls
- `protospacer_calls_summary.csv` – Summary by category
- `protospacer_umi_thresholds.csv` – UMI thresholds per feature
- `protospacer_umi_thresholds.json` – JSON format thresholds

---

## Library API (libprocess_features.a)

The library provides a C API for programmatic integration with STAR-suite or other pipelines.

### Feature Processing API (`pf_api.h`)

```c
#include "pf_api.h"

// Create configuration with defaults
pf_config *config = pf_config_create();
pf_config_set_max_hamming_distance(config, 2);

// Initialize processing context
pf_context *ctx = pf_init(config);
pf_config_destroy(config);

// Load references
pf_load_feature_ref(ctx, "features.csv");
pf_load_whitelist(ctx, "whitelist.txt");

// Process FASTQs
pf_stats stats;
pf_process_fastq_dir(ctx, "/path/to/fastqs", "/path/to/output", &stats);

// Cleanup
pf_destroy(ctx);
```

### Feature Offset Auto-Detection (pf_api)

The `pf_api` automatically detects the optimal feature offset from the pattern column when processing begins. This behavior matches the CLI.

**Default Behavior (Warn + Proceed):**
- If `pf_config_set_feature_offset()` is NOT called, auto-detection is enabled
- At processing time, `pf_api` scans feature offsets from the pattern column
- If all features share the same offset → used as global offset
- If multiple offsets detected → **warns** and uses dominant offset
- If no pattern offsets found → defaults to 0 with a warning

**Heterogeneity Rule (5% Second-Best Dominance):**
- Offsets are flagged as heterogeneous if the second-most-common offset is used by >5% of features relative to the dominant offset
- This catches meaningful heterogeneity while ignoring one-off outliers

**Strict Mode (Error on Heterogeneity):**
- If `pf_config_set_strict_offset_check(config, 1)` is called, heterogeneous offsets return `PF_ERR_MULTI_OFFSET_DETECTED`
- Use `pf_get_error(ctx)` to retrieve the detailed error message with guidance
- Default is non-strict (warn + proceed with dominant offset)

**Conflict Detection:**
- If both `pf_config_set_feature_offset()` AND `pf_config_set_use_feature_offset_array(1)` are called, processing returns `PF_ERR_OFFSET_CONFLICT`

**Example:**
```c
pf_config *config = pf_config_create();

// Option 1: Use auto-detect (default)
// pf_api scans pattern column at processing time

// Option 2: Explicit global offset (skips auto-detect)
pf_config_set_feature_offset(config, 26);

// Option 3: Per-feature offsets from pattern column
pf_config_set_use_feature_offset_array(config, 1);

// ERROR: Cannot combine options 2 and 3
// pf_process_fastq_dir() returns PF_ERR_OFFSET_CONFLICT

pf_context *ctx = pf_init(config);
// ...
pf_error err = pf_process_fastq_dir(ctx, fastq_dir, output_dir, &stats);
if (err == PF_ERR_MULTI_OFFSET_DETECTED) {
    fprintf(stderr, "%s\n", pf_get_error(ctx));
    // Handle: either set explicit offset or enable per-feature array
}
```

### Feature Calling API (`call_features.h`)

```c
#include "call_features.h"

// Load MEX matrix
cf_sparse_matrix *matrix = cf_load_mex("/path/to/mex");

// Dominant mode calling
cf_config *config = cf_config_create();
cf_call_results *results = cf_call_features(matrix, config);
cf_write_calls_csv(results, "feature_calls.csv");

// GMM mode calling (CR9-compatible)
cf_gmm_config *gmm_config = cf_gmm_config_create();
cf_gmm_results *gmm_results = cf_call_features_gmm(matrix, gmm_config);
cf_write_protospacer_calls_per_cell(gmm_results, "protospacer_calls_per_cell.csv");

// Cleanup
cf_free_results(results);
cf_free_gmm_results(gmm_results);
cf_free_matrix(matrix);
```

### Building with the Library

```bash
# Link against libprocess_features.a
gcc -o my_tool my_tool.c -L/path/to/process_features -lprocess_features \
    -lm -lpthread -lz -fopenmp -lhts
```

---

## demux_fastq – sample-level demultiplexing helper

`demux_fastq` is a light-weight helper that groups raw FASTQ reads into per-sample folders based on an 8-base probe barcode ("probe 8-mer") embedded in one of the reads.  It re-uses the same feature-matching core that powers `assignBarcodes` but is optimised for the simple one-to-one lookup required for demultiplexing.

### Typical run
```bash
./demux_fastq \
  --probe_barcodes tables/probe-barcodes-fixed-rna-profiling-rna.txt \
  --sample_map    tables/probe-barcode-to-sample-mapping.txt \
  --outdir        demux_out \
  --probe_read    R2      # probe 8-mer lives in R2
  --probe_offset  68      # 0-based offset inside that read
  --threads       4       # number of consumer threads
  <FASTQ_DIR>
```
The command above scans `<FASTQ_DIR>` for matching R1/R2/R3 files (or accepts explicit file lists via the CLI flags), extracts the probe barcode from each read, maps it back to a sample name, and writes the complete (potentially paired) reads into `demux_out/<sample>/`.

### Required files

| file | description |
|------|-------------|
| **probe_barcodes** | TSV with at least three columns: *variant 8-mer*, *_unused_*, *human-readable name*.  Only the first and third columns are used. |
| **sample_map**     | TSV mapping a library ID + probe name to a final sample identifier. First column must contain the *library ID* (e.g. `SC123`), second the *probe name* (`BC001`), third the *sample name*. |

### CLI flags

| flag | arg | description | default |
|------|-----|-------------|---------|
| `--probe_barcodes`  | path | Required. See above. | – |
| `--sample_map`      | path | Required. See above. | – |
| `--outdir`          | dir  | Output directory. One sub-dir per sample will be created. | `.` |
| `--probe_read`      | enum | Which read contains the probe 8-mer. One of `R1`,`R2`,`R3`. | `R2` |
| `--probe_offset`    | int  | 0-based offset of the 8-mer inside the chosen read. | – |
| `--barcode_fastqs`,`--forward_fastqs`,`--reverse_fastqs` | list | Comma-separated explicit FASTQ lists. Skip autodetection. | – |
| `--barcode_fastq_pattern`,`--forward_fastq_pattern`,`--reverse_fastq_pattern` | str | Filename substrings to locate FASTQs when scanning directories. | `_R1_`,`_R2_`,`_R3_` |
| `--direct_search`   | –   | Force a direct 64-bit compare of 8-mers instead of the hash lookup. By default the program auto-chooses the direct path when the number of probe variants ≤128. |
| `--max_records`     | int | Stop after N reads (dev/debug). `0` = no limit. | `0` |
| `--threads`         | int | Number of *consumer* threads that process the shared read buffer. One *producer* thread is always used. | `1` |
| `-v`, `--debug`     | –   | Verbose debug output. | off |

### Internal algorithm & parallelism
1. **K-mer extraction** – For every read the probe 8-mer is sliced out (offset controlled by `--probe_offset`).  Non-ACGT bases abort the lookup.
2. **Direct vs hash lookup** – Implemented in `barcode_match.c::feature_lookup_kmer()`.
   * *Direct 64-bit path* – On machines with unaligned-load tolerance the 8 bases are copied into a `uint64_t`, looked up in a lazily-built parallel array of pre-converted probe 8-mers (`uint64_t[]`).  O( #variants ) linear search; fast because the array ≤128 elements and the compare is one CPU instruction.
   * *Hash path* – Falls back to a khash table keyed by the packed 2-bit encoding of the sequence (64- or 128-bit key, `feature_lookup_seq()`).  Constant-time for large variant sets.
3. **Producer/consumer I/O** –
   * *Producer* thread streams R1/R2/R3 with `zlib` (`gzgets`) and writes **full read blocks** (all 4 FASTQ lines × present reads) into a ring buffer.
   * Multiple *consumer* threads pull blocks, perform probe lookup, resolve the sample, and write to gzipped sinks.
   * **Per-sink mutexes** guard concurrent writes so different threads can write different samples in parallel while preventing interleaving within a file.
4. **Output sinks** – Created lazily in `get_or_open_sink()`.  One sink per sample, filenames re-use the original read basename.  Closed and destroyed after each input set to keep file descriptors bounded.

### Integration with `barcode_match.c`
The *bridge* functions added to `barcode_match.c` expose a slim API:
```c
int feature_lookup_kmer(const char *seq, int len,
                        const struct feature_arrays *fa,
                        int direct_search);
```
`demux_fastq` relies exclusively on this call.  Internally it delegates to:
* `ensure_feature_u64()` – builds the aligned `uint64_t` probe table on first use.
* `feature_lookup_code()` – shared hash lookup used by both `demux_fastq` and `assignBarcodes`.

Because both tools share the same feature arrays and global `feature_code_hash`, improvements in one place automatically benefit the other.

### File organisation expected by `demux_fastq`
```
<run>/
  sample_SC123_R1_001.fastq.gz  # barcode read (16 bp bc + umi)
  sample_SC123_R2_001.fastq.gz  # forward read (probe 8-mer at offset 68)
  sample_SC123_R3_001.fastq.gz  # reverse read (may be empty)
```
After running the utility the output folder looks like:
```
demux_out/
  undetermined/
    sample_SC123_unk_R1_001.fastq.gz  # reads without a valid probe
  SampleA/
    sample_SC123_R1_001.fastq.gz
    sample_SC123_R2_001.fastq.gz
    sample_SC123_R3_001.fastq.gz
  SampleB/
    ...
```

### Performance notes
With `--threads 4` on a 4-core laptop the producer saturates ~200 MB/s decompression while consumers reach ~80 kreads/s each, fully utilising all cores.  Direct 64-bit probe matching is ~35 % faster than the hash path for the default 128-variant table.

---

## test_files in version control
`test_files/` contains large binary/FASTQ test datasets and is therefore **ignored** in version control.  The root `.gitignore` already includes a `test*` wildcard entry, which covers `test_files/` while still retaining useful scripts such as `scripts/test_demux.sh`.  No additional ignore patterns are required. 

## demux_bam – BAM → probe × cell-barcode matrix
 `demux_bam` reads a STARsolo-aligned BAM and produces a Matrix-Market triplet
 where rows are sample-barcode probes (e.g. `BC001`), columns are cell barcodes
 (`CB`), and values are the number of UNIQUE UMIs that survived all filters
 (duplicates, non-primary, map-quality, etc.).

 ### Typical run
 ```bash
 ./demux_bam \
     --bam input.bam \
     --outdir out_probe_matrix \
     --sample_probes tables/probe-barcodes-fixed-rna-profiling-rna.txt \
     --probe_offset 68 \
     --search_nearby            # optional ±1 / ±2 fallback
     --count_intergene          # optional keep GX='-' reads
     -S 4 -t 1
 ```

### CBUB mode (STAR cb/ub stream)
When using STARsolo with the `--soloMultiMappers Unique` option, STAR can output a binary file (`Aligned.out.cb_ub.bin`) containing pre-parsed cell barcode and UMI information. This can be used instead of extracting tags from the BAM file for improved performance:

```bash
./demux_bam \
    --bam Aligned.out.bam \
    --CBUB_file Aligned.out.cb_ub.bin \
    --whitelist /path/to/737K-fixed-rna-profiling.txt \
    --outdir out_probe_matrix \
    --sample_probes tables/probe-barcodes-fixed-rna-profiling-rna.txt \
    --probe_offset 68 \
    -S 4 -t 1
```

**Note:** The `--whitelist` parameter is required when using `--CBUB_file` to convert cell barcode indices back to actual barcode strings.

#### Binary format reference

The binary file begins with a 32-byte header followed by fixed-width records. All integers are little-endian `uint64_t` unless noted otherwise.

| Header field | Meaning | Typical value |
|--------------|---------|---------------|
| `status_bits` | Number of bits used for the missing-tag sentinel. Only `1` is currently supported. | `1` |
| `cb_bits` | Bit width of the 1-based cell-barcode index. | `20` |
| `umi_bits` | Bit width of the packed UMI (`2 × length`). Must be even. | `24` (12 bp UMI) |
| `record_count` | Total number of records in the file. | matches number of BAM alignments |

Each record packs `status_bits + cb_bits + umi_bits` bits, aligned to the next byte. Bits are stored least-significant-bit first.

1. **Status (1 bit):** `1` indicates valid CB/UB; `0` marks the read as missing tags and causes `demux_bam` to skip the alignment.
2. **CB index (`cb_bits` bits):** 1-based index into the STAR barcode whitelist; `0` is treated as missing.
3. **UMI (`umi_bits` bits):** `umi_bits / 2` two-bit symbols encoding bases (`00=A`, `01=C`, `10=G`, `11=T`). `demux_bam` reconstructs the ASCII UMI string and re-uses existing counting logic.

#### Processing flow in CBUB mode
1. `demux_bam` opens the binary stream, validates the header, and precomputes the per-record byte width.
2. For every BAM alignment read, the next CBUB record is decoded to retrieve the status flag, CB index, and UMI sequence.
3. The CB index is translated back to a whitelist barcode string; the UMI string replaces the BAM `UB` tag.
4. Gene tags are still taken from the BAM (`--gene_tag`, fallback `GE`), so downstream probe counting, filtering, and output generation remain unchanged.

### CLI flags (current)
| flag | arg | description | default |
|------|-----|-------------|---------|
| `--bam`            | path | Input BAM (STARsolo style) | – |
 | `--outdir`         | dir  | Output directory | `.` |
| `--sample_probes`  | path | TSV: variant-8-mer, unused, probe-name | – |
| `--probe_offset`   | int  | 0-based offset of the 8-mer inside the read | `68` |
| `--search_nearby`  | –   | Also test offsets +1, +2, -1, -2 | off |
| `--cb_tag`         | str  | BAM tag for cell barcode | `CB` |
| `--ub_tag`         | str  | BAM tag for UMI | `UB` |
| `--gene_tag`       | str  | Preferred gene tag (fallback `GE`) | `GX` |
| `--whitelist`      | path | 10x-style whitelist; required with `--CBUB_file` | – |
| `--count_intergene`| –   | KEEP reads whose `GX` starts with `'-'` | off |
| `--save_read_to_cb`| –   | Write `read_to_cb_umi_gene.txt` map | off |
| `--CBUB_file`      | path | Optional STAR cb/ub tag stream (`Aligned.out.cb_ub.bin`) | – |
| `--hts_threads`, `-S` | int | BAM BGZF threads | `2` |
| `--threads`, `-t`  | int | Consumer shards (currently 1 = single-thread) | `1` |
 | `--min_mapq`       | int  | Minimum MAPQ to keep | `0` |
 | `--no_primary_filter` | – | Keep secondary & supplementary | **off** |
 | `--keep_dup`       | –   | Keep PCR/optical duplicates | **off** |
 | `--max_records`    | int | Process first *N* reads (debug) | `0` |
 | `-v`, `--debug`    | –   | Verbose diagnostics | off |

 ### Output files
 * **barcodes.tsv**   – all CBs that received ≥1 probe count  
 * **features.tsv**   – probe names (from `--sample_probes`)  
 * **matrix.mtx**     – rows = probes, cols = CBs, vals = uint32 counts  
 * **stats.txt**      – run summary (total / usable reads, per-probe totals)  
 * **read_to_cb_umi_gene.txt** (only with `--save_read_to_cb`)  

### Algorithm
1. **Tag extraction** – pull `CB`, `UB`, and preferred `gene_tag` (fallback `GE`). In CBUB mode the CB/UB values come from the binary stream; otherwise they are read from BAM aux tags. Skip read if any tag missing; optionally skip when `GX == '-'` unless `--count_intergene` is set.
2. **Filtering** – primary-alignment filter (unless `--no_primary_filter`), duplicate filter via `BAM_FDUP` (unless `--keep_dup`), MAPQ filter (`--min_mapq`)
3. **Probe lookup** – slice 8-mer at `--probe_offset`; if not found and `--search_nearby` is enabled, retry offsets ±1 / ±2 until located or exhausted.
4. **Counting** – For every accepted read: convert probe index to 0-based `p` (0 = no match), maintain a khash table `cb_id → uint16_t[n_probes]`, increment `arr[p-1]` (only if `p>0`).
5. **Output** – Write `features.tsv`, `barcodes.tsv` (alphabetical CB order), `matrix.mtx` (coordinate format, integer field), and summary stats.

This design removes the heavy `(CB,UB,Gene)` dedup hash, relies on the BAM duplicate flag plus `primary_only` for deduplication, cuts memory to O(#active_CB × #probes × 4 bytes), and eliminates ambiguous CB handling. 
