# Feature Barcode Tools (process_features)

`process_features` is the canonical feature-processing implementation in this
repo. Both FASTQ feature extraction and MEX feature calling are built from the
same `libprocess_features` core.

## Build

```bash
make process-features-tools
```

Binaries are produced in `core/features/process_features/`:
- `assignBarcodes`
- `demux_fastq`
- `demux_bam`
- `call_features`

Compatibility alias:
```bash
make feature-barcodes-tools
```
This target is a compatibility alias and builds the same
`core/features/process_features` tools.

## Guide anchor matching

The pattern in a guide reference specifies sequence beside the guide
barcode `(BC)`. A read can match the guide exactly and differ in the
adjacent sequence. Select how STAR handles that read independently of
UMI correction.

| STAR option | Eligible reads in CRISPR Guide Capture |
|---|---|
| `--crAssignGuideAnchor auto` (default) | Preserve the configured search. After learning positions STAR can accept a guide without a matching flank. |
| `--crAssignGuideAnchor exact` | Find the reference flanks anywhere on the read, then match the enclosed or adjacent guide by Hamming distance. |

With bootstrap enabled, `auto` learns offsets from anchored observations.
After learning, the limited search checks the learned positions and
one base on either side. It applies the guide mismatch limit without
rechecking flanks. Fixed-length panels search the union of learned
windows. Mixed-length panels search each guide at its learned window.
A shifted guide with complete flanks outside the windows can still
match in `exact` mode.

With `exact`, STAR skips offset learning and scans each distinct
combination of prefix, suffix and guide length from the first read.
Every guide needs a pattern with at least one fixed A, C, G or T.
Pattern N is a wildcard. For `ACNT(BC)TAGC` both flanks must match
at the same occurrence. Truncated flanks and windows are ineligible.

Only guides with that layout compete at a matching position. STAR
scores substitutions inside the guide using the configured Hamming
limit. For example, a limit of one allows one substitution in the guide
and requires all fixed flank bases to match. The guide N limit applies
only inside its window. Each permitted N can take the reference base
without using a substitution. For example, with both limits set to one,
`ACGGAN` matches `ACGTAC` at distance one. The fourth base differs and
the N can take C. The smallest distance wins across occurrences.
Different guides tied at that distance make the read ambiguous. Repeated
best occurrences of one guide count once. This search precedes barcode
rescue and UMI counting. It allows no insertions or deletions.

For example, keep one-step UMI correction while varying the read rule.

```sh
--crAssignUmiDedup legacy --crAssignGuideAnchor auto
--crAssignUmiDedup legacy --crAssignGuideAnchor exact
```

Both settings also work with `connected`. For a Multiomics build that
includes this STAR revision, put `--crAssignGuideAnchor,exact` in
`[processing-options]`. Inspect `guideAnchor` in each
`assignBarcodes.api_run.txt`. It records `auto`, `exact` or
`not_applicable`. The anchor-first search also records
`guideAnchorRule=anchor_first_hamming_v1` and `featureModeBootstrapReads=0`.
STAR leaves other library types and split reads with
`star_feature_search_mode=free` unchanged. Imported matrices have no
reads to check. Guide libraries are identified by their configured role,
including when a per-library reference uses Custom labels.

For a standalone guide panel use `assignBarcodes --guide_anchor exact`,
`star_feature_call --guide-anchor exact` or
`pf_config_set_exact_guide_anchor(config, 1)`. These entry points apply
the search to the entire supplied reference. A read-level check requires
extracting features again from reads.

## Cell barcode rescue

Three choices are independent. Guide matching selects reads from the
feature sequence. Cell barcode rescue uses the barcode read. UMI grouping
runs after rescue. In particular, an exact **barcode prior** can be used
with automatic **guide search**.

| STAR option | Effect on ambiguous cell barcodes in read-based feature libraries |
|---|---|
| `--crAssignBarcodePrior matched` (default) | Count feature-matched reads with valid UMIs and exact or uniquely corrected cell barcodes. By default STAR freezes these counts before resolving pending reads. |
| `--crAssignBarcodePrior exact` | Count every exact A/C/G/T whitelist barcode in the library input to the counter, including records without a feature match or usable UMI. Exclude corrections from this evidence. |
| `--crAssignBarcodePseudocount 1` (default) | Add this finite nonnegative amount to each candidate, including those without observations. Use `0.5` for half-count smoothing. |
| `--crAssignMaxBarcodeMismatches 7` | Allow up to seven candidate barcodes one substitution away. A larger candidate set fails rescue. This example overrides the counter default of three. |

For competing candidates, weight each by
`(observed reads + pseudocount) × 10^(-Q/10)`, using Phred Q at the
differing position. Divide by the sum of all weights. The posterior
must exceed `--crAssignMinPosterior` (default 0.975). Zero total
weight leaves the read unresolved. A unique one-substitution candidate
still follows the direct correction path. With the new settings, identical
qualities cancel before weighting, so multiplying every weight by a
common factor cannot round a boundary case up. The original matched
prior with a pseudocount of one keeps STAR Suite v1.14.0 arithmetic.
For example, equal-quality candidates with 38 and zero supporting reads
give 39/40. Floating-point rounding of the weighted ratio can put this
boundary just above the cutoff, so some such reads are accepted.

The exact prior applies the configured barcode offset and namespace
translation and counts each original input once, including during
bootstrap. It requires `--crAssignLegacyCbRescue 0`, which disables
sequential updating. All seven UMI modes can use it. The additional
exact-count table is allocated only when used.

The [A375 and MSK comparison](FEATURE_GUIDE_AND_UMI_DECISIONS.md#barcode-rescue-and-guide-search)
used the following STAR equivalents for the legacy and exact row.
These are settings selected on those two libraries.

```sh
--crAssignUmiDedup legacy --crAssignGuideAnchor exact \
--crAssignMaxHamming 1 --crAssignFeatureN 1 --crAssignBarcodeN 1 \
--crAssignMaxBarcodeMismatches 7 --crAssignMinPosterior 0.975 \
--crAssignBarcodePrior exact --crAssignBarcodePseudocount 0.5 \
--crAssignLegacyCbRescue 0
```

For the connected and automatic row replace the first two options with
`--crAssignUmiDedup connected --crAssignGuideAnchor auto`. All rows require extraction from reads.
A saved matrix cannot supply additional barcode observations.

| Interface | Example arguments for cell barcode rescue |
|---|---|
| `assignBarcodes` | `--barcode_prior exact --barcode_pseudocount 0.5 --max_barcode_mismatches 7` |
| `star_feature_call` extraction | `--barcode-prior exact --barcode-pseudocount 0.5 --max-barcode-mismatches 7` |
| C API | `pf_config_set_barcode_prior(cfg, "exact", 0.5)` and `pf_config_set_max_barcode_mismatches(cfg, 7)` |

Check `barcodePrior`, `barcodePseudocount`, `maxBarcodeMismatches`,
`minPosterior` and `legacyCbRescue` in `assignBarcodes.api_run.txt`.
The counter logs effective settings under `[pf-cb]`. ADT quantification
records `barcode_prior` and `barcode_pseudocount` in
`protein_quant_summary.json`.

## Feature UMI correction

STAR applies `--crAssignUmiDedup connected|legacy` to every read-based
feature library in the run. The default is `connected`. Each library's
`assignBarcodes.api_run.txt` records `umiDedup` and `umiDedupRule`.
These two modes record `connected_v1` or `legacy_one_hop_max_lex_v2`.
The ADT summary uses `umi_dedup` and `umi_dedup_rule`. For a Multiomics experiment
with this STAR revision, add `--crAssignUmiDedup,legacy` under
`[processing-options]`. Imported count tables bypass UMI processing.

Use `assignBarcodes --umi_dedup legacy` or `star_feature_call --umi-dedup legacy`
for standalone extraction. For the C API call
`pf_config_set_legacy_umi_dedup(config, 1)` before initializing the context.
See the [counting rules](../core/features/process_features/README.md#umi-de-duplication)
and [tie decision and evidence](FEATURE_GUIDE_AND_UMI_DECISIONS.md).

### Deterministic guide assignment

Use `--crAssignUmiDedup unique` to count one molecule for the guide with
the unique highest read count within each corrected cell barcode and
identical raw UMI. No seed is needed. For 4, 3 and 2 reads, the guide
with 4 reads wins. For 4, 4 and 2 reads, the group contributes nothing.
The total reads across all guides must exceed `--crAssignMinCounts`
(effective default 0). Barcode rescue and worker merging precede the vote.

All five identical-UMI modes keep distinct UMI sequences separate.
For example, two UMIs one base apart with one read each for the same
guide give two molecules under each of these rules. Under `legacy` these two
UMIs merge before voting and give one molecule. Guide matching remains
independent. Set `--crAssignGuideAnchor` and `--crAssignMaxHamming`
separately.

### Quality tie rules

Use `--crAssignUmiDedup quality-drop` to discard ties that survive
both quality comparisons. Use `--crAssignUmiDedup quality --crAssignUmiSeed 20261220`
to keep one of the remaining leaders. Both modes apply the same steps to
each qualifying corrected cell barcode and identical raw UMI.

1. Keep only the guides with the highest read count. A sole leader wins.
2. Compare mean Phred across UMI bases in all reads supporting each
   remaining guide. Retain the highest mean.
3. If still tied, compare mean Phred across the matched guide bases in
   those reads. Exclude flanks and barcode bases. Each guide's own
   length supplies its denominator.
4. A sole remaining guide receives one molecule. If several remain,
   `quality-drop` gives no count and `quality` draws uniformly among them.

For a 4–4–2 split only the two guides with four reads compete on quality.
The [implementation](../core/features/process_features/src/pf_umi_quality.c)
uses integer sums and cross multiplication, so equal means remain equal
across worker merges. Quality scores describe base calls. Higher quality
alone does not establish the source molecule of two competing guides.
Both modes require Phred+33 quality data. They allocate additional storage
for the observed barcode, UMI and guide combinations. In-memory callers
must supply the quality spans.

| Interface | Drop unresolved ties | Draw among unresolved leaders |
|---|---|---|
| STAR | `--crAssignUmiDedup quality-drop` | `--crAssignUmiDedup quality --crAssignUmiSeed 20261220` |
| assignBarcodes | `--umi_dedup quality-drop` | `--umi_dedup quality --umi_seed 20261220` |
| star_feature_call extraction | `--umi-dedup quality-drop` | `--umi-dedup quality --umi-seed 20261220` |
| C API before `pf_init` | `pf_config_set_umi_dedup(cfg, PF_UMI_QUALITY_DROP, 0)` | `pf_config_set_umi_dedup(cfg, PF_UMI_QUALITY, 20261220)` |

The respective receipt identifiers are `identical_max_phred_drop_v1`
and `identical_max_phred_draw_v1`. A draw also records `umiSeed`.

### Corroborated counts

Use `--crAssignUmiDedup corroborated`, `--umi_dedup corroborated`,
`--umi-dedup corroborated` or `PF_UMI_CORROBORATED` to record
`identical_max_outright_v1`. Start with the identical raw UMI groups
of `unique`. Each qualifying UMI with a sole read leader gives that
guide one outright win in the cell. Freeze this table before breaking
any tie. Among tied read leaders, award the UMI to the one with strictly
more outright wins than all other leaders. Equal or absent support
leaves the UMI unassigned. A settled tie cannot support a later one.
The same minimum applies to both passes. No seed is used.

This option affects counts and thresholds such as two UMIs. It cannot
add a new nonzero cell–guide pair relative to `unique` because the
winner must already have a qualifying UMI in that cell.

### Weighted guide assignment

Add the following options to a STAR run with `--pfMultiConfig` and guide reads.

```sh
--crAssignUmiDedup weighted --crAssignUmiSeed 20261220
```

STAR groups reads by corrected cell barcode and **identical raw UMI** within
each read-based CRISPR Guide Capture library. Distinct UMIs stay separate,
including one-base neighbors. A group with more total reads than
`--crAssignMinCounts` (effective default 0) yields exactly one molecule.
A single guide wins automatically. When several guides share the UMI, STAR
draws one guide in proportion to each guide's read count. For 4, 3 and 2 reads
the probabilities are 4/9, 3/9 and 2/9. Two guides with equal counts have an
equal chance. Each matrix entry is an integer count of wins.

Weighted assignment gives weaker guides a chance to win and awards one
molecule even on a tie. This can increase both recovery and the number of
additional detections. Compare several seeds if conclusions depend on
low counts. The choice of UMI rule leaves barcode rescue, guide matching,
RNA counting and guide calling unchanged. To inspect the count matrix before
calling, use `--crGuideCaller none`. A positive matrix entry alone does not
imply a downstream guide call.

<a id="using-unique-and-weighted-modes"></a>

### Using identical-UMI modes

In a mixed STAR run, all five rules apply to read-based CRISPR Guide Capture
libraries. Other read-based feature libraries use `connected`.
STAR warns if the feature assignment phase finds no read-based guide
library for the requested mode. Imported matrices bypass assignment.
Check each guide library's
`assignBarcodes.api_run.txt` for `umiDedup=unique` and
`umiDedupRule=identical_unique_max_v1`, or `umiDedup=weighted`,
`umiDedupRule=identical_read_weighted_v1` and `umiSeed`.
Standalone extraction applies the rule to the entire supplied panel.

| Interface | Unique maximum | Weighted assignment |
|---|---|---|
| STAR | `--crAssignUmiDedup unique` | `--crAssignUmiDedup weighted --crAssignUmiSeed 20261220` |
| assignBarcodes | `--umi_dedup unique` | `--umi_dedup weighted --umi_seed 20261220` |
| star_feature_call extraction | `--umi-dedup unique` | `--umi-dedup weighted --umi-seed 20261220` |
| C API before `pf_init` | `pf_config_set_umi_dedup(cfg, PF_UMI_UNIQUE, 0)` | `pf_config_set_umi_dedup(cfg, PF_UMI_WEIGHTED, 20261220)` |

All five modes require stringency 1. For a single-winner group the total read
support must strictly exceed the configured minimum. The defaults below
give the fewest reads needed to qualify. The voting rule still determines
whether the group has a winner.

| Extraction path | Connected or legacy | Unique, corroborated, quality, quality-drop or weighted |
|---|---:|---:|
| STAR or assignBarcodes | 1 | 1 |
| star_feature_call without `--compat-perturb` | 2 | 1 |
| star_feature_call with `--compat-perturb` | 1 | 1 |
| C API with no explicit minimum | 2 | 1 |

Switching from connected or legacy to an identical-UMI mode in plain
`star_feature_call` changes the read floor
as well as grouping and voting. That tool has no independent read-floor
option. `--compat-perturb` also changes extraction settings. To control
the floor separately use STAR `--crAssignMinCounts`, assignBarcodes
`--min_counts` or the API's `pf_config_set_min_counts`. An explicit API
value takes precedence regardless of setter order.

The seed is an unsigned decimal 64-bit integer. Seed 0 is the reproducible
default. Only weighted and quality accept nonzero seeds. All five modes
record the rule and effective minimum in the standalone `[pf-umi]` line
and `stats.txt`. Weighted and quality runs also record the seed. Protein JSON
records `umi_seed` as a decimal string so readers with floating-point
numbers retain every digit.

The [sampler](../core/features/process_features/include/pf_umi_weighted.h)
uses SplitMix64 mixing of the seed and the packed barcode and UMI, rejection
sampling and feature reference order. Weighted draws select a uniform read
index. Quality draws select a uniform index among the final tied leaders.
With fixed counts, quality sums, barcode and UMI lengths, reference order
and seed, the draw is independent of input order and worker scheduling.
Reordering the feature reference can change the winner. The key omits the
library name. Use different seeds in separate runs when independent draws
are needed across libraries with shared barcodes and UMIs.

### Fractional guide matrices

The opt-in fit estimates guide presence separately in each read-based
CRISPR Guide Capture library. The integer counter and guide caller keep
their settings. Use an explicit filtered barcode list in standalone runs
or the RNA cell calls in STAR. An empty or missing list is an error.
The complete sorted cell list includes cells without guide reads.

| Interface | Enable | Seed | Iterations |
|---|---|---|---|
| STAR | --crAssignSoftGuideMatrix 1 | --crAssignGuideFitSeed | --crAssignGuideFitIterations |
| assignBarcodes | --soft_guide_matrix | --guide_fit_seed | --guide_fit_iterations |
| star_feature_call | --soft-guide-matrix | --guide-fit-seed | --guide-fit-iterations |
| C API before pf_init | pf_config_set_soft_guide_matrix(cfg, 1) | pf_config_set_guide_fit(cfg, seed, iterations) | same call |

For an explicit called-cell list in star_feature_call, pass
`--filtered-barcodes FILE --source-namespace TRU --target-namespace TRU`
when both the list and the output use TRU. Set either namespace to NXT
when appropriate. The counter translates the list at input if the two
namespaces differ. Fitted extraction requires both settings for an
explicit list. In assignBarcodes use the corresponding underscore options.

The default seed is 1. The fit uses 50 Monte Carlo EM iterations (allowed
range 1 to 100,000) and averages 100 final Gibbs sweeps after burn-in.
The model combines guide abundance and cell uptake, negative binomial
molecule capture, Poisson background and a depth-dependent distribution
of read support within a UMI. It uses every observed UMI, even below
the integer read floor. Inside the fit, directional merging follows
one-base UMI neighbours within each cell. A source with n reads across
guides can join a neighbour with at least 2n − 1 reads. The integer
UMI policy has no effect on the fit.

Files in `filtered/soft/` use one-based Matrix Market indices, guides
as rows and called cells as columns. Use the accompanying features and
barcodes files to align them with other matrices.

| File | Contents |
|---|---|
| probability.mtx | Fitted probability q for every observed cell and guide. A binary call uses q ≥ 0.5. |
| presence.mtx | Fractional exposure for RapidGLM. With u the model probability at zero molecules, keep (q − u) / (1 − u) strictly above 0.01 before rounding. |
| guide_model.tsv | Model parameters, including the capture grid and per-guide abundances. |
| expected.mtx | Sum of the guide's within-UMI read fractions. |
| reads.mtx, umis.mtx | Supporting reads and number of contributing raw UMIs. |
| soft_summary.tsv | Rule fitted_presence_v1, fit status, settings, counts, upper capture mass, and changes in shape and background over the last five iterations or available interval. |

The three support matrices group identical raw UMIs only and require
total reads strictly above the configured minimum. They remain available
when fewer than 2,000 cells are called or no guide is observed. In those
cases the counter removes old fit files and records why it skipped fitting.
The fit sizes each guide's likelihood table from the most merged UMIs
supporting it in any one cell. The counter skips the optional fit if this exceeds
1,024, or if the library averages more than 61.44 merged UMIs per observed
cell–guide pair, which exceeds the capture grid. No counts are clipped.
The integer and support matrices remain available. Check the status in
`soft_summary.tsv` before reading probabilities. A `molecule_limit` warning
identifies the cell and guide and records their one-based column and row.
A `capture_grid_limit` warning applies to the library. Neither condition
produces fitted matrices. Empty lines in a called-cell file are ignored.
Standalone fits require a readable, nonempty list even with EmptyDrops
enabled. Fit seed and iteration options require fitting to be enabled.

A fit owns its parameters and scratch space. Barcode and UMI sorting,
per-cell streams and 256 fixed reduction blocks give reproducible results
for a given machine and build across worker counts. Other math libraries
can change the last digits and therefore some draws. Use fresh output
directories when turning the option off.


### Selecting a mode in recipes

| Entry point | Explicit legacy selection |
|---|---|
| STAR with a feature library | `--crAssignUmiDedup legacy` |
| Multiomics count | `--crAssignUmiDedup,legacy` in `[processing-options]` |
| STAR Suite benchmark and smoke scripts with feature reads | `export STAR_FEATURE_UMI_DEDUP=legacy` |
| MCP perturbation and 100k parity workflows | `cr_assign_umi_dedup: legacy` |
| Catalog CAT-ATAC and DOGMA-HIV workflows | `feature_umi_dedup: legacy` or `--feature-umi-dedup legacy` |

Use a Multiomics checkout for the two combined catalog harnesses. The
`star_suite_dir` field names the checkout containing the harness. Select a
Multiomics build containing STAR Suite 1.14.0 or later. For historical
reproduction, retain the original executable and the recorded mode.
Check the build revision when a receipt lacks a rule identifier.

With legacy correction, each UMI and its one-substitution neighbors
compete within the same feature using original read support. The revised rule
breaks equal support by choosing the lexicographically largest sequence
(A < C < G < T). Version 1.14.0 retained the original UMI in such ties.
Record the build revision as well as the mode. Recompute from feature reads
to apply the change. The subsequent vote between features still discards
ties for first. At default stringency
a 4–3–2 split on one corrected cell and UMI gives one molecule to the
four-read feature. A 4–4–2 split gives none. Guide sequence matching,
`--soloUMIdedup` for RNA and `--crMinUmi` for calling are separate settings.
Record the mode in each comparison and check each read-based library's
receipt. Compare UMI totals separately from final guide assignments.
Identical assignments can coexist with different molecule counts.

## Shared barcode and matrix code

Both feature counters use [feature_packed.h](../core/features/feature_packed.h)
and [feature_packed.c](../core/features/feature_packed.c) for two-bit encoding,
decoding, single-substitution UMI neighbors and barcode quality offsets.
The first base occupies the high two bits of each byte. Use
`feature_decode_bases` for a buffer sized to the sequence length plus one.
`code2string` takes a byte count and decodes four bases per byte. For
compatibility with v1.13.4, feature barcode labels and external filter keys
include the trailing A padding of a partial byte. A 13-base barcode therefore
uses a 16-base filter key. Allocate `FEATURE_LABEL_SIZE(barcode_code_length)`
bytes for the complete string. Both counters use the configured barcode
length for exact lookup and rescue. The maximum barcode length is 16 bases.
A 12-base barcode uses three bytes of the 32-bit lookup key and the remaining
byte is zero. The first UMI base therefore cannot affect the barcode lookup.
The barcode and UMI together must fit in eight bytes after each is rounded up
to whole bytes. Each counter retains its own visited state and clique resolution.

The [shared helpers](../core/features/feature_helpers) provide queue, memory
pool and heatmap implementations. Each counter's original source and header
paths link to them so existing builds use the correct local types. Growing
the UMI traversal queue now preserves FIFO order even when it wraps. This
can change counts for components with more than 16 pending neighbors.

### A375 sweep

`bash scripts/a375_feature_sweep.sh` keeps its historical
`core/features/feature_barcodes/assignBarcodes` default. Build it with
`make -C core/features/feature_barcodes all`. To select the public counter
after `make feature-barcodes-tools`, set
`ASSIGN_BIN="$PWD/core/features/process_features/assignBarcodes"`.
Each run saves the actual arguments in `command.txt`.

The sweep uses the raw matrix by default. Setting `FILTERED_BARCODES`
selects `filtered/matrix.mtx` and the corresponding barcode and feature
files. A missing selected matrix stops the sweep. For filtered input with
the public counter, set both `SOURCE_NAMESPACE` and `TARGET_NAMESPACE`
to the actual barcode namespaces (`NXT` or `TRU`). The sweep never infers
a namespace. Reference totals include only rows matching `CR_FEATURE_TYPE`.
Both totals skip Matrix Market dimensions. A supplied reference must have
complete barcode and typed feature axes of the declared lengths, with
nonnegative integer counts. If a reference file is supplied both plain and
compressed, its decompressed contents must agree.

[MexReader.h](../core/legacy/source/MexReader.h) validates Matrix Market
coordinates, record counts and stream completion. Duplicate coordinates and
explicit zeros each occupy a record in this general reader.

The feature caller expects one final UMI total per feature and cell. The
native writer emits this total from the deduplicated count hash. All MEX
inputs to `call_features`, including external matrices, must have unique
(row, column) coordinates. The caller reports the first duplicate it detects
and stops before calling. Repeated reads of one guide are normal upstream
of deduplication. If you supply both `features.txt` and a typed `features.tsv`,
GMM checks the full row order against either the ID or the name column before
applying the feature types.

| Consumer | Conversion for valid input |
| --- | --- |
| `call_features` | Reads unsigned 32-bit integers. Callers using signed counts check cell totals against `INT_MAX`. GMM and NB-EM also check feature totals. |
| Standalone `pf_run_emptydrops_mex` | Keeps the historical unsigned decimal prefix. Both `2.7` and `2e3` contribute 2. Supply integer counts. |
| Protein MEX export | Rounds half up to a `long` and preserves header comments. In-place export preserves the source matrix. A conflicting gzip sibling stops a retry before publication. |
| OCM | Truncates pooled and previously filtered routing counts. Native sample and Velocyto routing rounds half up and skips rounded zeros. |

### Publishing feature outputs

Each MEX call through `call_features` or `star_feature_call` stages its
result files beside their destinations. Combined GMM and ambient-FDR mode
publishes both sets for a sample together. Protein and hash MEX exports use
the same protection per matrix, including the axes and compressed copies.
Explicit debug paths and unrelated files are outside these sets.

On a reported write or installation error, the command fails and restores
previous files. Existing result files must be writable regular files and
their filesystem must support hard links for temporary backups. Empty output
directories can remain. If restoration itself fails, the error identifies the
directory retained for recovery. Readers should wait for successful completion.
Separate file replacements cannot guarantee a consistent view during an
update, after a crash, or with concurrent writers.

## Quick Usage (assignBarcodes)

```bash
core/features/process_features/assignBarcodes \
  --whitelist /path/to/whitelist.txt \
  --featurelist /path/to/feature_ref.csv \
  --directory /path/to/output \
  /path/to/fastq_dir
```

## Native BGZF FASTQ input

Standalone `assignBarcodes` accepts `--readFilesBgzfMode auto|off|range`,
`--bgzfReaderThreads N`, and `--bgzfCrcCheck 0|1`. Embedded STAR feature
assignment selects the same adapter with `--crAssignBgzfMode auto|off|range`.
`auto` detects BGZF metadata; ordinary gzip and unsupported mixed layouts keep
the established reader. `range` requires supported BGZF input and reports an
error otherwise. No genome reference or BGZF index is needed by standalone PF.

Compatible two-stream feature libraries use bounded leased batches and the
common direct worker kernel. Chemistry detection, third-stream layouts and
order-sensitive rescue keep the queued path. Continue using the normal shared
budget (`--dynamicThreadInterface 1 --crAssignConsumerThreads -1
--crAssignSearchThreads 1`) for concurrent GEX and feature assignment.
See [cross-module measurements and limits](benchmarks/CROSS_MODULE_PERFORMANCE_20260910.md).

## Feature matching

When all features in a reference have the same length, `assignBarcodes` builds
hash tables of the exact feature sequences and of every sequence within 1 and 2
mismatches (`--feature_prehash_max_hamming`, default 2). Reads are looked up in
these tables first, up to the mismatch ceiling (`--maxHammingDistance`, or
`--crAssignMaxHamming` / `star_max_hamming` inside STAR). A table entry equally
close to two features is marked ambiguous when the table is built, and reads
that hit it are left unassigned. The vectorized exhaustive Hamming search
(fast-Hamming) is the fallback: it scans the feature library when the ceiling is
above 2 or the tables were not built. See
[`core/features/process_features/README.md`](../core/features/process_features/README.md#search-methodology).

## Quick Usage (call_features from MEX)

```bash
core/features/process_features/call_features --gmm \
  /path/to/mex_dir \
  /path/to/output_dir
```

## Feature Offset Detection

By default, `assignBarcodes` and the `pf_api` library automatically detect the optimal feature offset from the `pattern` column in your feature reference CSV.

### How It Works

1. **Pattern Column**: If your feature CSV has a `pattern` column with `(BC)` markers (e.g., `NNNN(BC)NNNN`), the offset is extracted as the position of `(BC)`.

2. **Auto-Detection**: At startup, the tool scans all feature offsets:
   - If all features share the same offset → uses it as global offset (fast path)
   - If multiple offsets detected (>5% heterogeneity) → warns and proceeds with the dominant offset; with `--strict-offset-check` it stops with an error

3. **User Override**: You can explicitly control offset behavior:
   ```bash
   # Use specific global offset (skips auto-detection)
   --feature_constant_offset 26
   
   # Force per-feature offsets (slower for large feature sets)
   --force_individual_offsets

   # Make heterogeneous offsets a fatal error
   --strict-offset-check
   ```

### Warning: Multiple Offsets Detected

If your feature reference has heterogeneous offsets, you'll see:

```
WARNING: Multiple feature offsets detected in pattern column.
         Dominant offset: 26 (used by 9500 features)
         Other offsets detected:
           offset 30: 500 features (5.3%)

         Proceeding with dominant offset 26.
         Use --force_individual_offsets for per-feature offsets, or
         --strict-offset-check to make this an error.
```

With `--strict-offset-check` the run stops instead and lists the choices
(`--force_individual_offsets`, `--feature_constant_offset 26`, or removing
`--strict-offset-check`).

**Resolution:**
- Use `--force_individual_offsets` if features genuinely have different offsets (e.g., mixed assay types)
- Use `--feature_constant_offset N` to apply the dominant offset globally (faster for large feature sets)

### Error: Conflicting Flags

You cannot specify both `--feature_constant_offset` and `--force_individual_offsets`:

```
Error: Cannot specify both --force_individual_offsets and --feature_constant_offset.
       Use --force_individual_offsets for per-feature offsets from pattern column,
       or --feature_constant_offset N for a single global offset.
```

### pf_api Usage

The library API (`pf_api.h`) follows the same behavior:

```c
pf_config *config = pf_config_create();

// Option 1: Use auto-detect (default, no setter call needed)
// Option 2: Explicit global offset
pf_config_set_feature_offset(config, 26);
// Option 3: Per-feature offsets from pattern
pf_config_set_use_feature_offset_array(config, 1);

pf_context *ctx = pf_init(config);
// ...
pf_error err = pf_process_fastq_dir(ctx, fastq_dir, output_dir, &stats);
if (err == PF_ERR_MULTI_OFFSET_DETECTED) {
    fprintf(stderr, "%s\n", pf_get_error(ctx));
}
if (err == PF_ERR_OFFSET_CONFLICT) {
    fprintf(stderr, "%s\n", pf_get_error(ctx));
}
```

## MEX Stub Conversion

`assignBarcodes` outputs `features.txt` and `barcodes.txt`. To create 10x-style TSVs:

```bash
tools/feature_barcodes/assignbarcodes_mex_stub.py \
  --assign-out /path/to/output \
  --feature-csv /path/to/feature_ref.csv
```

This writes `features.tsv` and `barcodes.tsv` alongside the existing `matrix.mtx`.

## Notes
- Canonical implementation path: `core/features/process_features`.
- `core/features/feature_barcodes` is retained only as a compatibility path.

## ADT / Protein MEX (`--output-mode adt_mex`)

For Multiomics Suite protein quantification, `assignBarcodes` can emit a gzipped
10x MEX directory directly (`barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`)
with `Antibody Capture` feature rows and provenance sidecars. See
`docs/RUNBOOK_PROCESS_FEATURES_ADT_MEX.md`.

The same `adt_mex` mode also supports **HTO/CMO hash libraries** and mixed
ADT+HTO references: hash rows emit under `hash/` (feature type
`Multiplexing Capture`), optional protein-only rows under `protein/`, and native
hash demux sidecars (`hash_demux_assignments.tsv`, singlet/doublet/negative lists,
`hash_demux_summary.json`). See `docs/RUNBOOK_NATIVE_HTO_CMO_FEATURE_DEMUX_20260615.md`.

In **pf-multi** configs, ADT/protein is another feature-library arm (same path as
gRNA or LARRY): declare a non-GEX `feature_types` value such as `Antibody Capture`,
`ADT`, or `Protein`, provide `star_feature_ref`, and the permits-based runner
calls `assignBarcodes` with ADT MEX mode for that library only. Multiomics Suite
consumes the resulting `protein.mex_dir`; STAR-suite does not orchestrate CLR or
downstream packaging.

HTO/CMO libraries use the same `adt_mex` assign path with `feature_types` such as
`Multiplexing Capture`, `HTO`, or `CMO`. Optional pf-multi columns
`star_hash_demux`, `star_hash_feature_selector`, `star_hash_demux_method`,
`star_hash_min_total`, `star_hash_min_top`, and `star_hash_min_ratio` map to the
matching `assignBarcodes` CLI flags.

---

## Per-Library Dominance Calling (Custom / LARRY)

`pfMultiConfig` can call an individual non-GEX feature library inside the STAR
run. Add these columns to the selected `[libraries]` row:

```csv
star_feature_caller,star_feature_call_min_umi,star_feature_call_min_ratio
dominant,2,2.0
```

`star_feature_caller=dominant` is opt-in; an absent value leaves existing
feature-library behavior unchanged. The thresholds default to 1 UMI and 1:1,
with a required one-UMI margin, matching the production downstream rule
`top_count > second_count`. A tie fails. Set `star_feature_call_min_umi=2` and
`star_feature_call_min_ratio=2.0` explicitly for the stricter 2-UMI/2:1 policy.
The ratio is against the second feature, not all other features combined.
There is no additional fraction-of-total threshold on the integrated path.

For a LARRY row with `star_library_id=larry_es`, STAR writes
`outs/feature_analysis/larry_es/feature_calls.csv` and
`feature_calls_summary.txt` during pf-multi finalization, using that library's
filtered feature MEX. The CSV contains `barcode,feature_call,num_features,num_umis`;
unassigned and ambiguous observed barcodes are marked `Unassigned` and
`Multiplet`. The per-library `pf_library_provenance.tsv` records the policy
and output path. `feature_per_cell.csv` remains a count summary, not the
thresholded call table.

The integrated caller uses the same `process_features` dominance engine as
`call_features --guide-caller dominant`. Its standalone CLI now also accepts
`--min-ratio`; use `--fraction 0 --min_counts 1 --min-ratio 1 --margin 1`
to reproduce the integrated defaults. The standalone CLI also writes
`feature_call_details.csv`, with each cell's top and second features over all
features, their UMIs, the cell total and the top/second ratio; the integrated
path writes only `feature_calls.csv` and the summary. `--crGuideCaller` and `--crMinUmi`
continue to control CRISPR GMM/FDR calling only.

Regression checks:
`tests/multi_feature/test_multi_feature_config.sh`,
`tests/multi_feature/test_larry_dominant_calling.sh`, and
`tests/multi_feature/test_larry_dominant_pf_multi.sh`.

## CRISPR Feature Calling (CR-Compat Mode)

When running STAR with `--pfMultiConfig` and CRISPR Guide Capture features, STAR automatically runs GMM-based feature calling after EmptyDrops filtering.

### Parameter: `--crMinUmi N`

**Default:** 3 (general STAR Suite default). The `--defaultCrCompat yes` and
`--defaultA375Parity yes` bundles set 10 unless `--crMinUmi` is given.

Controls the minimum UMI threshold for feature calling. Adjust based on assay type:

| Assay Type | Recommended Value | Rationale |
|------------|-------------------|-----------|
| **CRISPR Guide Capture (general)** | 3 (default) | Baseline setting across perturb/lineage contexts |
| **A375 CR-parity fixture** | 10 (override) | Fixture-specific parity target |
| **Lineage Barcodes** | 2-3 | Stable features with minimal noise - lower threshold captures more signal |
| **FLEX Probes** | 10 | Similar characteristics to CRISPR guides |

### Example

```bash
# CRISPR Guide Capture (general default)
STAR ... --pfMultiConfig config.csv

# A375 CR-parity fixture (explicit override)
STAR ... --pfMultiConfig config.csv --crMinUmi 10

# Lineage Barcodes (lower threshold)
STAR ... --pfMultiConfig config.csv --crMinUmi 3
```

### Output

CR-compat mode produces `outs/crispr_analysis/`:
- `protospacer_calls_per_cell.csv` - Per-cell feature assignments
- `protospacer_calls_summary.csv` - Calling statistics
- `protospacer_umi_thresholds.csv` - GMM-derived UMI thresholds

See `tests/crispr_feature_calling_comparison_report.md` for validation details.

### Ambient-FDR Guide Calling and QC

Perturb-seq runs default to `auto`: Cell Ranger-compatible GMM calls stay in
the standard root `crispr_analysis/` files, and ambient-background FDR calls are
written as QC/tuning sidecar outputs when raw guide MEX and the finalized
EmptyDrops simple-cell knee are available.

```bash
STAR ... --pfMultiConfig config.csv
STAR ... --pfMultiConfig config.csv --crGuideCaller gmm
STAR ... --pfMultiConfig config.csv --crGuideCaller ambient-fdr --crGuideFdr 0.01
```

Parameters:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--crGuideCaller` | `auto` | `auto`, `gmm`, `ambient-fdr`, `both`, or `none` |
| `--crGuideFdr` | `0.01` | Default FDR threshold for ambient-FDR calls |
| `--crGuideFdrMinUmi` | `1` | Minimum observed guide UMI count for ambient-FDR calls |
| `--crGuideFdrEmitQvalues` | `sparse` | `sparse` writes observed-entry q-values; `none` skips the q-value matrix |

`auto` preserves compatibility mode root outputs by running the
Cell Ranger-compatible GMM caller, and also writes ambient-FDR QC outputs when
raw guide MEX and the finalized cell set are available. Use `gmm` for strict
GMM-only output, `both` for explicit GMM plus ambient-FDR, `ambient-fdr` for
FDR-only outputs, and `none` to skip guide calling.

Ambient-FDR estimates guide background from raw CRISPR guide UMIs in non-cell
barcodes, then computes q-values only for the finalized called-cell universe.
In integrated STAR runs that universe is the EmptyDrops simple-cell knee
(`is_simple_cell == 1`), not rescued-tail candidates that may also appear in
`outs/filtered_feature_bc_matrix`. It applies BH over the full called-cell by
guide universe (`n_cells * n_guides`) while sorting only observed cell-guide
p-values. Missing cell-guide entries are not materialized; they imply
`qvalue = 1` and are non-calls.

Ambient-FDR outputs are written under `outs/crispr_analysis/ambient_fdr/`:

- `guide_fdr_calls_per_cell.csv`
- `guide_fdr_summary.json`
- `guide_fdr_threshold_sweep.tsv`
- `guide_ambient_rates.tsv`
- `guide_qvalues.mtx`
- `guide_qvalues_barcodes.tsv`
- `guide_qvalues_features.tsv`

`guide_fdr_calls_per_cell.csv` includes the FDR call at the configured
threshold plus count support for downstream QC:

- `num_umis`: total UMIs across called guides in the cell
- `min_called_umi`: minimum UMI count among called guides; 0 for no-call cells
- `max_called_umi`: maximum UMI count among called guides; 0 for no-call cells
- `min_qvalue`: best observed guide q-value in the cell
- `call_status`: `none`, `singlet`, or `multiplet`

The UMI floor is intentionally a call filter, not part of the q-value
calculation. Downstream h5ad integration can annotate these fields with
`scripts/integrate_feature_library.py --ambient-fdr-calls-csv`. If an existing
compatibility workflow passes `--calls-csv protospacer_calls_per_cell.csv`, the
script also auto-discovers the sibling
`ambient_fdr/guide_fdr_calls_per_cell.csv` when present. The MuData builder
propagates `guide_fdr_*` columns from RNA AnnData to top-level `mdata.obs`.
This keeps manual tuning simple after inspecting QC plots, e.g. filtering on
`guide_fdr_min_qvalue` and `guide_fdr_min_called_umi`.

`star_feature_call --call-only` can run the same caller from existing MEX
outputs by passing the desired called-cell MEX as `--mex-dir` and the raw MEX
as `--raw-mex-dir`. For post hoc CAT-ATAC/Perturb-seq QC, use a knee-filtered
MEX if you want the integrated STAR cell universe.

```bash
star_feature_call --call-only --compat-perturb \
  --guide-caller both \
  --mex-dir /path/to/outs/filtered_feature_bc_matrix \
  --raw-mex-dir /path/to/outs/raw_feature_bc_matrix \
  --output-dir /path/to/output
```

---

## Per-Library NXT/TRU Chemistry Override

10x 3' HT experiments may use mixed NXT/TRU chemistries across libraries
(e.g., mRNA GEX with TRU barcodes, gRNA CRISPR Guide Capture with NXT
barcodes). STAR supports per-library chemistry specification via the
`star_chemistry` column in the pfMultiConfig `[libraries]` section.

### pfMultiConfig `star_chemistry` Column

| Value | Behavior |
|-------|----------|
| `TRU` | Explicit TRU chemistry; auto-detection skipped for this library |
| `NXT` | Explicit NXT chemistry; auto-detection skipped for this library |
| `auto` | Auto-detect chemistry from reads for this library |
| *(empty or absent)* | Inherit from `--crChemistry` flag (default: `auto`) |

**Precedence**: `star_chemistry` column > `--crChemistry` flag > auto-detect.

### Example

```csv
[libraries]
fastqs,sample,library_type,feature_types,star_chemistry
/path/to/mRNA,DE_30KO,Gene Expression,Gene Expression,TRU
/path/to/PolyIII,DE_30KO,CRISPR Guide Capture,CRISPR Guide Capture,NXT
/path/to/LARRY,DE_30KO,Custom,Custom,TRU

[feature]
ref,/path/to/feature_ref.csv
```

The `star_` prefix avoids collision with any future 10x-native column.
Cell Ranger silently ignores unknown columns, so the same config file
works with both STAR and Cell Ranger.

### Merge Normalization

At merge time, all feature library barcodes are normalized to the output
namespace (TRU by default, controlled by `--crOutputChemistry`). This
ensures the merged MEX has a consistent barcode namespace regardless of
per-library chemistry differences.

---

## Per-Library Feature Reference and Library ID

When multiple feature libraries of different types are present (e.g., gRNA +
lineage barcodes), each library can specify its own feature reference CSV and
a stable output identifier.

### pfMultiConfig Columns

| Column | Description |
|--------|-------------|
| `star_feature_ref` | Per-library feature reference CSV path. When set, the global `[feature] ref` is not used for this library, and type-based filtering is skipped. |
| `star_library_id` | Stable provenance/output key for the library. Auto-generated as `{sample}_{feature_types}_{index}` when absent. Must be unique across libraries. |

**Feature ref precedence**: `star_feature_ref` (per-library) > `--crFeatureRef` (CLI flag) > `[feature] ref` (config global).

### Data-Driven Feature Routing

Any non-GEX `feature_types` value in the config is automatically routed to
`assignBarcodes`. This means custom types like "Lineage", "Custom", or
"CRISPRa Activation" work without requiring hardcoded support. Known 10x
types (CRISPR Guide Capture, Antibody Capture, Multiplexing Capture) map to
their canonical `featureRefType`; unknown types use their `feature_types`
verbatim.

### Example

```csv
[libraries]
fastqs,sample,library_type,feature_types,star_chemistry,star_feature_ref,star_library_id
/path/to/mRNA,DE_30KO,Gene Expression,Gene Expression,TRU,,gex_de
/path/to/PolyIII,DE_30KO,CRISPR Guide Capture,CRISPR Guide Capture,NXT,/path/to/ref_grna.csv,grna_de
/path/to/LARRY,DE_30KO,Custom,Custom,TRU,/path/to/ref_larry.csv,larry_de
/path/to/ADT,DE_30KO,Protein,Protein,TRU,/path/to/ref_protein.csv,adt_de

[feature]
ref,/path/to/ref_grna.csv
```

In this example:
- The gRNA library uses its own `star_feature_ref` (no filtering needed).
- The LARRY lineage library uses a separate reference CSV with LARRY barcodes.
- The ADT/protein library is routed like any other feature library; pf-multi
  enables `assignBarcodes --output-mode adt_mex` for `Antibody Capture`, `ADT`,
  or `Protein` rows and writes protein MEX sidecars under
  `cr_assign/<feature_types>/<star_library_id>/`.
- The global `[feature] ref` is a fallback for libraries without `star_feature_ref`.

### Validation

- `star_feature_ref` must point to an existing file (hard error at parse time).
- `star_library_id` must be unique across all libraries (hard error on duplicates).
- Missing trailing fields are padded with empty strings (backward compatible).

---

## Per-Library Max Hamming Distance

When running multiple feature libraries with very different sequence lengths
(e.g., 8-nt gRNA guides vs 40-nt lineage barcodes), a single global Hamming
distance is suboptimal. `star_max_hamming` lets each library specify its own
max Hamming distance independently.

### pfMultiConfig Column

| Column | Description |
|--------|-------------|
| `star_max_hamming` | Per-library max Hamming distance override. When set, overrides the global `--crAssignMaxHamming` for this library only. Empty or absent = use global. |

**Precedence**: `star_max_hamming` (per-library) > `--crAssignMaxHamming` (CLI flag).

### Example

```csv
[libraries]
fastqs,sample,library_type,feature_types,star_chemistry,star_feature_ref,star_library_id,star_max_hamming
/path/to/mRNA,DE_30KO,Gene Expression,Gene Expression,TRU,,gex_de,
/path/to/PolyIII,DE_30KO,CRISPR Guide Capture,CRISPR Guide Capture,NXT,/path/to/ref_grna.csv,grna_de,1
/path/to/LARRY,DE_30KO,Custom,Custom,TRU,/path/to/ref_larry.csv,larry_de,5
```

In this example:
- The gRNA library (30 guides, 8 nt) uses Hamming=1, appropriate for short sequences.
- The LARRY library (245K barcodes, 40 nt) uses Hamming=5, enabling deeper fuzzy matching.
- The GEX row has no `star_max_hamming`; GEX does not use feature assignment.

### Guidance

| Sequence length | Recommended max Hamming |
|-----------------|-------------------------|
| 8–10 nt | 1 |
| 15–20 nt | 2 |
| 30–40 nt | 3–5 |

Higher Hamming distances on short sequences risk spurious matches (e.g.,
Hamming=5 on 8-nt sequences allows 62.5% of positions to mismatch). The
hash tables cover ceilings of 1 and 2 only, and their memory grows with the
ceiling and library size, so per-library control avoids building tables that a
library does not need. A ceiling above 2 is served by the slower fast-Hamming
scan of the whole library. The MSK 30-KO benchmark in the manuscript ran the
LARRY library at `star_max_hamming` 1, served by its 1-mismatch table
(`scripts/paper/run_msk_30polyko_benchmark.sh`).

---

## Optimized Benchmark Parameters (CR-Compat)

When running STAR benchmarks in CR-compat mode (GEX + features), use these
parameters for optimal throughput and parity. **Do not hardcode thread
counts**; use the dynamic interface so threads are auto-sized. The exact
options of the manuscript's STAR Suite 1.9.4 Perturb-seq runs are listed in
[`docs/PAPER_BENCHMARK_METHODOLOGY.md`](PAPER_BENCHMARK_METHODOLOGY.md)
Section 1.6.

### Required Threading Parameters

```bash
--runThreadN 32                    # (or nproc)
--dynamicThreadInterface 1         # permit pool shared by alignment and feature assignment
--crAssignConsumerThreads -1       # AUTO-SIZE from runThreadN (DO NOT hardcode 4)
--crAssignSearchThreads 1          # 1 search thread per consumer (prevents oversubscription)
```

**Why these values matter:**

| Parameter | Bad value | Effect | Correct |
|-----------|-----------|--------|---------|
| `crAssignConsumerThreads` | `4` (hardcoded) | Only 5 threads active during feature assignment (~15% CPU) | `-1` (auto) |
| `crAssignSearchThreads` | `4` | Oversubscription: 31×4=124 threads, thrashing | `1` |
| `dynamicThreadInterface` | `0` (off) | No permit pool: alignment and feature assignment do not share one thread budget | `1` |

### Full Reference Command

```bash
/usr/bin/time -v STAR \
  --runThreadN 32 \
  --dynamicThreadInterface 1 \
  --genomeDir /path/to/genome \
  --readFilesIn R2_files R1_files \
  --readFilesCommand zcat \
  --outSAMtype None \
  --clipAdapterType CellRanger4 \
  --clip3pPolyG yes \
  --alignEndsType Local \
  --chimSegmentMin 1000000 \
  --soloType CB_UMI_Simple \
  --soloCBstart 1 --soloCBlen 16 \
  --soloUMIstart 17 --soloUMIlen 12 \
  --soloBarcodeReadLength 0 \
  --soloCBwhitelist /path/to/3M-february-2018_TRU.txt \
  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
  --soloUMIfiltering MultiGeneUMI_CR \
  --soloUMIdedup 1MM_CR \
  --soloMultiMappers Unique \
  --soloCellFilter EmptyDrops_CR \
  --soloCbUbRequireTogether no \
  --soloStrand Forward \
  --soloFeatures GeneFull \
  --soloCrGexFeature genefull \
  --soloCrMultimapRescue yes \
  --pfMultiConfig /path/to/config.csv \
  --crChemistry TRU \
  --crOutputChemistry TRU \
  --crWhitelist /path/to/3M-february-2018_TRU.txt \
  --crMinUmi 3 \
  --crAssignMaxHamming 1 \
  --crAssignFeatureOffset 0 \
  --crAssignLimitSearch -1 \
  --crAssignMinCounts 0 \
  --crAssignMaxBarcodeMismatches 5 \
  --crAssignFeatureN 0 \
  --crAssignBarcodeN 1 \
  --crAssignConsumerThreads -1 \
  --crAssignSearchThreads 1 \
  --crFeatureRef /path/to/feature_ref.csv
```

### Notes

- **No BAM for benchmarks**: Use `--outSAMtype None` unless BAM output is
  needed. Saves significant I/O and disk.
- **No `GX`/`UR` for count parity**: Do not add these BAM attributes to the
  benchmark command. `GX` is alignment-level rather than final `GeneFull` or
  CR-compatible counting policy, and `UR` is intentionally the raw,
  uncorrected UMI. Compare the final MEX matrices and cell calls instead.
- **GeneFull only**: Skip `Gene` and `Velocyto` unless specifically required.
  Each adds a full pass over the read array.
- **Poly-G trimming**: Always `--clip3pPolyG yes` for NovaSeq/NextSeq data
  (auto-detected in CellRanger4 mode, but explicit is safer).
- **Strand**: `--soloStrand Forward` is for 3' libraries. 10x 5' libraries
  sequenced from read 2 only (Cell Ranger chemistry `SC5P-R2*`, e.g. A375)
  need `--soloStrand Reverse`; `Unstranded` drops reads where opposite-strand
  genes overlap and counts antisense reads.
- **Chemistry**: Set `--crChemistry TRU` or `NXT` explicitly when known.
  Auto-detect can misclassify certain samples (see AALG1 autodetect bug).
- **Per-library Hamming**: Use `star_max_hamming` column when mixing short
  guides (h=1) with long barcodes (h=5). See section above.

### DOGMA-plex paired hashes and per-library ambient-FDR (development)

`star_hash_demux_method=pair` uses `star_hash_sample_table`, a tab-delimited
`sample, hash_a, hash_b` table whose feature IDs must be present in the hash
mask. Relative paths resolve against the pf-multi config. Pairs are unordered;
duplicate pairs or sample IDs, missing IDs and self-pairs are rejected.
`star_hash_min_pair_ratio` defaults to 2.0. A cell is negative when total UMIs
are below `star_hash_min_total` or the second tag is below `star_hash_min_top`;
otherwise second/max(third,1) below the pair ratio is a multiplet. A passing
pair must occur in the sample table to be a singlet; other pairs are
`unknown_pair`. Ties retain reference-row order. The output records the third
tag, canonical ID-sorted pair, sample and pair ratio, plus per-sample summary
counts. The default `ratio` output format is unchanged.

Standalone assignBarcodes uses `--hash-demux-method pair --hash-sample-table
TABLE --hash-min-pair-ratio 2`. The corresponding C API setters are
`pf_config_set_hash_sample_table` and `pf_config_set_hash_min_pair_ratio`.

`star_feature_caller=ambient-fdr` now accepts a named non-GEX library with
`star_feature_call_fdr` (default 0.01) and `star_feature_call_min_umi` (default
1). Each library is called independently, even when two libraries share a
feature type. Raw counts are limited to barcodes observed in GEX; the call
universe is the EmptyDrops `is_simple_cell` set, including zero-feature cells.
An unavailable simple-cell set is an error for this explicit calling mode.
BH correction covers cells times features. Output lives in
`outs/feature_analysis/<library_id>/ambient_fdr/feature_*`, with q-value matrix
rows = cells, columns = features, and absent entries = 1. Library-level raw and
cell MEX snapshots are retained alongside the calling output for auditing.
The existing automatic CRISPR path and `guide_*` output names remain unchanged.

DOGMA-plex CellTag references use `feature_type=CellTag`, the prefix pattern
`GACGAGCTGTACAAGTAAAT(BC)` and `star_max_hamming=0`; never relabel them as guides.
All three feature arms use TRU/GEX barcodes. Only ATAC needs ARC translation.
The Multiomics Suite runbook owns assay decoding and production acceptance.
