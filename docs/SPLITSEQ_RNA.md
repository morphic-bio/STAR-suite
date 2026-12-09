# SPLiT-seq RNA baseline

`--soloSplitseqMode Fixed` decodes fixed split-pool barcode segments and a real
UMI, then uses ordinary STAR alignment and UMI counting. Select
`--soloSplitseqMode FixedEdit2` for two-edit barcode matching with Bayesian tie resolution and a per-read trace.
Both modes default to
`GeneFull` and the existing `EmptyDrops_CR` caller without assay-specific tuning.
The ordinary `soloUMIdedup` default (`1MM_All`) remains in effect; explicit
standard UMI deduplication/filtering options remain available.

Fixed mode uses the shared STAR Suite GEX resolver (`--soloCrMultimapRescue yes`).
With its default evidence policy, one countable exonic alignment wins across
genomic loci. With an intron-inclusive feature, one countable intronic alignment
can win when there are no countable exonic alignments. On a single alignment
overlapping several gene bodies, `GeneFull` gives transcript-concordant exons
priority. The default `--soloMultiMappers Unique` counts reads resolved to one
gene before UMI collapse. For the v1.13.0 split-pool behavior, specify
`--soloCrMultimapRescue no`.

The current development baseline retains this CR-compatible gene-assignment
strategy at every locus, including the overlapping genes on chromosome 19.
Use the shared resolver for these reads and report disagreements with the
comparison pipeline under the gene IDs each pipeline assigned. When citing a
run that applied a gene-pair override, identify it as an experimental comparison.
Experimental rRNA exclusion and alternative multimapper-resolution
policies are deferred. Keep assay-specific barcode handling, UMI collapse and
cell calling configured independently of this gene-assignment decision.

## Invocation

Supply a layout and allowlists for the actual library. Coordinates below are
zero-based `offset_length`, in **round 1, round 2, round 3 cell-ID order**:

```bash
STAR --genomeDir /path/to/index \
  --readFilesIn RNA_R1.fastq.gz barcode_R2.fastq.gz --readFilesCommand zcat \
  --soloSplitseqMode Fixed \
  --soloSplitseqCBposition 78_8 48_8 10_8 \
  --soloSplitseqUMIposition 0_10 \
  --soloSplitseqWhitelist round1.tsv round2.tsv round3.tsv \
  --outSAMtype None --runThreadN 8 --outFileNamePrefix /path/to/output/
```

This example layout is declared by the deposited
[IGVF RNA layout IGVFFI2031CEME](https://igvf-public.s3.amazonaws.com/2026/08/29/7503b73d-1543-4c6d-84fd-1da5fe11602d/IGVFFI2031CEME.yaml.gz).
It is not a universal Evercode or SPLiT-seq version preset. Confirm the read and
allowlist orientations and any well replacement mapping for the target data.
There is no seqspec runtime dependency. Linkers are skipped at the supplied
coordinates; no linker alignment or variable-phase search is performed.

### Optional read-through trimming

`--soloSplitseqTrimAdapter offset_length` enables adapter-only trimming of the
cDNA read with the existing Cutadapt-style `libtrim` engine. The template is the
reverse complement of that zero-based region of the **raw barcode read**. Choose
a region containing the primer-proximal barcode plus sufficient adjacent linker
sequence, so the trim boundary removes the barcode rather than only the linker.
For a layout with this construct at R2 positions 56–85, the geometry is `56_30`.
This is assay-specific geometry, not an automatically inferred kit preset.

`--soloSplitseqTrimMinOverlap` defaults to 21 bases; the matching error rate is
0.1. This is an adapter-match requirement, not a minimum cDNA alignment length.
A template that is too short or contains a non-ACGT base is skipped. Raw R2,
barcode correction, and primer aliases are unchanged. No quality filter or new
minimum insert length is applied; the normal alignment filters decide whether
the remaining cDNA is usable, and barcode metrics include empty inserts.

Construct removal happens **before** existing `clip*` processing, allowing
CellRanger4 TSO and poly-A/poly-G clipping to remain enabled. Do not combine this
option with `--trimCutadapt Yes`, whose existing general-purpose path bypasses
ClipMate. The option is disabled by default and requires `--soloSplitseqMode
Fixed`; it has not been validated with `FixedEdit2`, which rejects it.
Trimming totals are included in `Log.final.out`. Generic validation:
`tests/test_splitseq_readthrough.py` (synthetic trim/count/routing cases) and
`core/legacy/test/test_splitseq_trim.cpp` (direct boundary and mate checks).

### v3 chemistry (short linkers)

The barcode read of the v3 chemistry holds the UMI at bases 0-9, round 3 at
10-17, the linker `ATGAGGGGTCAG`, round 2 at 30-37, the linker
`TCCAACCACCTC` and round 1 at 50-57 (zero-based). The kallisto-bustools
documentation gives the same layout for its `SPLIT-SEQ` v3 technology string
(`1,10,18,1,30,38,1,50,58:1,0,10:0,0,0`).

```bash
L=share/star-suite/barcode_lists/splitseq_v3/48_wells   # 96_wells for a 96-well round 1
STAR --genomeDir /path/to/index \
  --readFilesIn RNA_R1.fastq.gz barcode_R2.fastq.gz --readFilesCommand zcat \
  --soloSplitseqMode Fixed \
  --soloSplitseqCBposition 50_8 30_8 10_8 \
  --soloSplitseqUMIposition 0_10 \
  --soloSplitseqWhitelist $L/round1.tsv $L/round2.tsv $L/round3.tsv \
  --soloStrand Forward --outSAMtype None --runThreadN 16 --outFileNamePrefix /path/to/output/
```

The lists in `share/star-suite/barcode_lists/splitseq_v3/` are written by
`scripts/make_splitseq_lists.py` from the on-list and the replacement list of
the kallisto-bustools documentation (Pachter lab, BSD-2-Clause);
`PROVENANCE.md` there records the source commit, the checksums and what was
checked on data. `round1.tsv` counts the random-hexamer barcode of a well as
the oligo-dT barcode of the same well, so a cell is one barcode. Use the list
that matches the round-1 wells of the library: a list with unused wells lets a
sequencing error be corrected into one of them. The lists have been checked
on reads for round-1 wells 1 to 48 (one library, below); wells 49 to 96 of
`96_wells` come from the source files alone.

Well labels for the cell barcodes of a run:

```bash
python3 scripts/make_splitseq_lists.py \
  --onlist share/star-suite/barcode_lists/splitseq_v3/source/splitseqv3_barcodes.txt \
  --replace share/star-suite/barcode_lists/splitseq_v3/source/splitseqv3_replace.txt \
  --wells 48 --label-barcodes /path/to/output/Solo.out/GeneFull/raw/barcodes.tsv --out-dir labels
```

`labels/barcode_wells.tsv` gives the three wells of every barcode and the
label `%02d_%02d_%02d` of their indices (row-major: A1 = 1, B1 = 13). Sample
assignment from round-1 wells is the experiment's own table and is not
applied here. An output directory can be used again. A run that fails while
it makes or checks its files leaves the directory as it was. A run that gets
further replaces the tool's own files: it removes `summary.json` first and
writes it last. If that step fails, the directory can hold files of both runs
and has no `summary.json`; use a directory only when `summary.json` is there.

## Internal sample demultiplexing

Add `--soloSplitseqSampleMap samples.tsv` to process pooled biological samples
within **one sublibrary** directly from the paired FASTQs. The first two TSV
columns are a round-1 barcode sequence and a sample name; an optional header is
`round1_sequence` and `sample`. Extra metadata columns are ignored. Round 1
here means the first segment given to `--soloSplitseqCBposition`, checked
against the first list given to `--soloSplitseqWhitelist`; list the sample
round first. For example:

```text
round1_sequence sample
ACGTACGT        control
TGCATGCA        control
GCTAGCTA        treated
```

Use the experiment's well-to-sample table and matching allowlists. Sample-map
barcodes are resolved through the round-1 allowlist's exact observed-to-canonical
replacement. Canonical sequences absent from the observed column are accepted
as well. Aliases of a canonical well must agree on the sample; conflicting
assignments fail before alignment. Names must begin with an ASCII letter or
number, contain only letters, numbers, `_`, `-`, or `.`, and be at most 128
characters. `unassigned` is reserved, and names that differ only by letter case
are rejected because each name becomes a directory.

Reads are decoded and counted once with the **complete canonical cell barcode**.
Grouping wells into one sample does not merge those wells. The default shared
GEX `EmptyDrops_CR` caller receives only that sample's count columns, with a
separate ambient profile and bootstrap. No pooled cell call is used to decide
sample-level calls.

Under `Solo.out/<feature>/`, outputs include:

- `raw/`: complete pooled raw counts, retained for auditing.
- `samples/<sample>/raw/` and `filtered/`: per-sample MEX matrices; nonempty
  sample inputs also have `filtered/EmptyDrops/` diagnostics, whose cell
  indices count the sample's own barcodes, not the pooled ones.
- `samples/unassigned/raw/`: decoded cells whose round-1 well has no sample
  assignment. These counts are retained and excluded from cell calling.
- `filtered/`: union of the independently called sample cells.
- `Sample.stats.tsv`: observed raw barcodes, counted barcodes, raw UMIs, and
  called cells per group. All sample groups plus `unassigned` conserve pooled
  raw columns and counts, including columns with zero counts.

Empty configured groups receive complete empty MEX matrices. `--soloCellFilter
None` retains routing and raw outputs while omitting all filtered outputs. This
initial implementation requires `--soloSplitseqMode Fixed` (`FixedEdit2`
rejects the sample map), one UMI deduplication method,
`--soloMultiMappers Unique`, and the standard libscrna EmptyDrops backend with
bootstrap (no legacy knee/backend or simple-only mode). Gene assignment retains
the usual `--soloCrMultimapRescue` behavior. Separate sublibraries still need
separate invocations and distinct downstream namespaces.

The advisory preflight below remains useful when demultiplexing has not been
configured. Its accepted 50% threshold does not infer a biological sample table;
internal demultiplexing requires the explicit sample map.

## Barcode contract

### Advisory sample-code check

`scripts/preflight_sample_multiplexing.py` checks whether known sample codes
suggest a pooled input. It accepts a TSV whose first two columns are barcode
sequence and sample label; several sequences may belong to the same sample.
Use a map belonging to the experiment and the correct barcode-read offset.
The script samples 10,000 reads by default and uses exact matches only.

```bash
python3 scripts/preflight_sample_multiplexing.py \
  --fastq barcode_R2.fastq.gz --barcode-offset 78 \
  --sample-map sample_codes.tsv --json-out sample_preflight.json
```

With at least 1,000 sampled reads, a warning requires at least 50% of reads to
match the map and less than 95% of matching reads to belong to the largest
sample group. Grouping happens by sample label, so several well/primer codes
for one sample do not trigger a multiplex warning. Both fractions are
configurable (`--min-compatible-fraction`, `--single-sample-fraction`).
`--demultiplex-configured` suppresses the warning while retaining its evidence.

This is a standalone advisory preflight; STAR startup does not invoke it
automatically. A warning does not change processing or return a failing exit
status. Bad FASTQ/map inputs do fail. A negative result describes only the
sampled reads and supplied map; it does not establish the identity of unmatched
reads or infer a biological loading table. Sample-code overlap between
experiments can be appreciable, so a weak match is not enough to assign labels.

### Cell and UMI representation

- Supply 2–4 nonoverlapping CB segments and one nonoverlapping UMI region.
  Total CB length is at most 31 bases; UMI length is 1–16 bases.
- Allowlist files are plain text, one observed A/C/G/T sequence per line, with
  an optional second column giving its same-length canonical replacement.
  Files have no header. Empty lines are ignored; duplicate observed entries,
  invalid bases, wrong lengths, extra columns and empty files are errors.
- In `--soloSplitseqMode Fixed`, each round uses an exact match first, then a unique Hamming-distance-one
  match. Several rounds can each be corrected in one read. A segment one
  substitution from several observed entries is rejected as ambiguous, unless
  all of them map to the same canonical sequence. One non-ACGT base in a round
  counts as that round's one substitution; two or more reject the read
  (`barcode_non_acgt`). There is no abundance-based tie resolution and no
  requirement for a whole-tuple exact supporting read.
- Replacement is applied **once after correction**, never chained. Multiple
  observed entries may map to one canonical sequence, allowing primer-barcode
  aliases or explicit well replacement. The caller must supply the correct
  mapping; no sample/well mapping is guessed or downloaded.
- Select `--soloSplitseqMode FixedEdit2` to rank the allowlist oligos by global
  Levenshtein distance to each full barcode at its configured zero-based R2
  offset. Both ends of each window stay fixed. A substitution, insertion or
  deletion costs one. A non-ACGT base matches no kit base. Allow up to two
  edits per round and six across the read. For each round the closest oligos
  determine the candidate wells, folding aliases before checking for ties.
  All combinations of those wells share the minimum total distance.
- In `FixedEdit2`, a unique minimum enters UMI processing directly. For ties,
  STAR counts exact observations of each complete, primer-specific oligo tuple
  across the input sublibrary, including reads with unmapped cDNA or invalid
  UMIs. Each equally close oligo tuple receives its exact read count plus one,
  multiplied by the base-quality likelihood across its barcode windows. STAR
  uses the shared spatial barcode alignment likelihood (Phred-scaled
  substitutions and insertions, Q30 deletion). It sums compatible primer
  scores for each physical barcode and normalizes over the tied barcodes.
  A unique winner with posterior at least **0.95** enters UMI processing.
  Set `--soloSplitseqMinPosterior` to a probability from 0 to 1 to change
  this inclusive cutoff. For example, `--soloSplitseqMinPosterior 0.975`
  selects 97.5%. A top-two posterior difference of at most 1e-12 counts as a tie.
- When the Bayesian call falls below the cutoff or ties, STAR ranks the same
  candidate barcodes using exact observations from the **first 1,000,000
  input read pairs** in supplied lane order. On shorter runs it uses every
  input pair. It sums counts for equally close primer tuples belonging to each
  candidate without pseudocounts. The unique candidate with the highest
  positive count enters UMI processing, even if a different candidate leads
  in the full library. Equal highest counts or zero observations leave the
  read unresolved.
  Use `--soloSplitseqFrequencyBackup no` to require the Bayesian cutoff alone.
- `<outFileNamePrefix>Splitseq.ties.tsv` records every minimum-distance tie,
  including reads with invalid UMIs. Each row gives the FASTQ identifier,
  zero-based input file index, raw barcode and UMI, total and per-round edits,
  the best posterior, the assigned barcode (`-` when unresolved), and all
  candidate barcode/posterior pairs. `assignment_method` records `bayesian`,
  `prefix_frequency`, or `unresolved`. `assigned_posterior` gives the
  selected barcode's posterior, which can differ from the highest posterior.
  `candidate_exact_counts` reports full/prefix counts for each candidate
  when the frequency check is available. In `canonical_candidates`, commas
  separate wells and vertical bars separate rounds in cell-ID order. Trace
  row order can vary with mapping threads. STAR stages tied reads in its
  temporary directory and resolves them before constructing the raw matrix.
- Cell IDs concatenate canonical segments in the supplied order. Only observed
  tuples enter counting; the Cartesian barcode product is never allocated.
  IDs are deterministic and do not depend on allowlist ordering or threads.
- Process one biological sublibrary per invocation; lanes from that same
  sublibrary may share a run. Keep the experiment and sublibrary identity in
  downstream metadata when joining matrices. Distinct sublibraries must not
  be pooled under these sequence-only cell IDs.

The UMI follows the normal STAR path, including rejection of non-ACGT UMIs and
homopolymers, followed by the configured UMI collapse. For CC-Perturb-seq, add
`--soloSplitseqUMIhomopolymer keep`: a UMI of one repeated base, such as
`AAAAAAAAAA`, is then counted like any other UMI. Reads with such UMIs are
present in public Parse Split Pipe output. UMIs with a non-ACGT base are rejected
either way, and the default, `remove`, is unchanged. Split barcode correction
is separate from UMI correction. The mode disables the simple-CB correction and
inline hash paths that assume a global whitelist. Conflicting assay-owned CLI
settings are errors.

## Outputs and scope

The standard `Solo.out/GeneFull/raw/` and `filtered/` MEX directories are emitted;
an enabled caller with zero called cells still produces a valid empty filtered
matrix. `--soloCellFilter None` is available for upstream-only checks.
`Solo.out/Splitseq.metrics.tsv` reports barcode acceptance, rejection reasons,
UMI rejection and per-round correction counts. Every read is counted in
exactly one of `barcode_exact`, `barcode_corrected`, `read_too_short`,
`barcode_non_acgt`, `barcode_no_match`, `barcode_ambiguous`, `umi_non_acgt` and
`umi_homopolymer`, so these sum to `reads_total`. With
`--soloSplitseqUMIhomopolymer keep`, `umi_homopolymer` is 0 and those reads
count under `barcode_exact` or `barcode_corrected`. `barcode_exact` and
`barcode_corrected` are the reads passed to alignment and counting; the
`roundN_corrected` rows count those reads again per corrected round. The
standard feature statistics describe the subsequent counting stage.

This implementation supports RNA with one feature: `Gene`, `GeneFull`,
`GeneFull_Ex50pAS` or `GeneFull_ExonOverIntron`.
The guide library has its own counting command, described below. The RNA path
does not integrate BAM/tag output, automatic kit detection, Flex, two-pass or
restart modes. Its baseline cell caller uses ordinary STAR settings without
assay-specific tuning.

## Parse CRISPR Detect guide libraries

Build the counter once with `make splitseq-guide-counts`. Run it once per
physical sublibrary. Pass all lanes for that sublibrary together, in the same
order for R1 and R2. Separate runs preserve sublibrary identity when barcode
sequences recur. For a comparison on GEX cells, supply that sublibrary’s
canonical 24-base expression barcodes, one per line.

```bash
python3 scripts/count_splitseq_guides.py \
    --r1 guide_R1.fastq.gz --r2 barcode_R2.fastq.gz \
    --whitelist-dir share/star-suite/barcode_lists/splitseq_v3/48_wells \
    --panel guides.csv.gz --cells expression_barcodes.txt --output guide_counts.tsv
```

The guide CSV supplies `#Guide_Name`, `Prefix`, `Guide_Sequence` and `Suffix`.
This layout uses a shared terminal 12-base upstream anchor, a 20-base spacer
and the first 16 downstream scaffold bases. Matching uses the forward R1
orientation. The following rules are defaults for this command.

1. Look for the first exact upstream anchor and test the adjacent spacer if its
   zero-based start is 20 through 110 inclusive. If the first exact anchor is
   absent or out of range, search that interval for one-substitution anchors
   and require agreement across the guide identities they support. At a given
   position, the closest panel spacer within one substitution wins. Ties leave
   that position unassigned.
2. If the upstream search leaves the read unassigned, test the spacer at
   offset 35, then at 34 and 36 if needed. Conflicting flank identities give
   no assignment. Require the immediate downstream scaffold within one
   substitution. For a verified panel overlap, `--overlaps` takes a TSV with
   columns `guide`, `partner`, `shift`. A read can also support the first guide
   if it matches the partner spacer starting 1–19 bases later and the
   scaffold immediately after that partner, each within one substitution.
   Set `--expected-offset` for a different known start within the search interval.
3. Decode R2 with the native three-round v3 Edit2 policy, posterior cutoff
   0.95 and first-million frequency backup. The three 8-base R2 segments start
   at 50, 30 and 10 by default. For another split-pool layout, supply the
   round starts in cell-ID order with `--barcode-offsets` and provide the
   corresponding round lists. The raw 10-base UMI starts at zero.
   Count exact barcode support from
   all three rounds, including exact primer aliases. Group accepted reads by
   canonical cell, guide and raw 10-base UMI. Exclude ambiguous and homopolymer
   UMIs. A family qualifies at 40 reads and at least 3% of the largest family
   for that cell and guide. Set these floors with `--min-family-reads`
   and `--min-family-percent`.
4. Call a guide with four or more qualifying UMIs, three or more exact-barcode
   reads, and at least 10% exact-barcode support among its assigned reads in
   that cell. Set these floors with `--min-guide-umis`,
   `--min-exact-barcode-reads` and `--min-exact-barcode-percent`.
   Multiple guides can pass independently.

To reproduce a study’s absolute thresholds, pass `--calling-policy absolute`
and its read and transcript minimums. For example, GSE320250 used
`--crsp_read_thresh 3 --crsp_tscp_thresh 1`. These are aliases for
`--min-family-reads 3 --min-guide-umis 1`. With these three flags, three
assigned reads sharing a raw UMI qualify one family and one qualifying family
calls the guide in that cell. This mode disables the relative family-size
and exact-barcode support filters. Read placement and UMI handling can be
selected separately. [Study processing record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9538365)

These options reproduce the deposited guide calls closely on the GSE320250
HSPC CRISPR Detect layout.

```text
--guide-position-policy fixed --expected-offset 35
--umi-family-policy merge-2-plus-1
--calling-policy absolute --crsp_read_thresh 3 --crsp_tscp_thresh 1
```

`fixed` searches for a complete 20-base spacer at the specified zero-based
R1 offset. Set `--guide-offset-tolerance N` to search up to N bases on
either side. At offset 37, a tolerance of 1 tests starts 36–38 and a
tolerance of 2 tests 35–39. The default of 0 tests only the canonical start.
An exact spacer anywhere in the window wins over a one-substitution match.
Among matches with the same number of substitutions, the start closest to the
canonical offset wins. If different guides tie on both measures, the read
stays unassigned. Each read contributes to at most one guide. The default
`anchored` policy uses the upstream and downstream evidence described above.

`merge-2-plus-1` pairs a two-read UMI with an unused singleton one base
away within the same cell and guide. Each UMI participates at most once.
Parents and eligible children are prioritized by ascending UMI sequence.
The three reads form one family before the configured filters run. The TSV
retains the original distinct-UMI count in `raw_umis`; `qualifying_umis`
uses the merged families. The default UMI policy is `raw`. For overlapping
spacers a fixed-window call can reproduce a published label even when the
flanked sequence favors the primary guide.

`directional` merges UMIs within the same cell and guide by the directional
method of [UMI-tools](https://doi.org/10.1101/gr.209601.116). UMIs are visited
from most to fewest reads, with ties broken by ascending UMI sequence
(A < C < G < T). Each UMI not yet merged starts a family. A UMI one
substitution away from a family member joins that family when twice its read
count, minus one, is at most the member's read count. The new member's own
one-substitution neighbors are then tested against it in the same way, so a
family can extend through a chain of smaller UMIs. The family's reads are the
sum over its UMIs, and the read, relative-size and UMI minimums apply to these
families. The default minimums were set for raw families; with this policy,
set `--min-family-reads` and `--min-guide-umis` for the study. As with
`merge-2-plus-1`, `raw_umis` keeps the distinct-UMI
count and `qualifying_umis` counts merged families. Standard error reports the
number of UMIs absorbed into a larger family as `merged_directional`.

The sparse TSV reports assigned reads, exact-barcode reads, distinct raw UMIs,
qualifying UMIs and a 0/1 call for each observed cell–guide pair. An absent
pair has zero support. Omitting `--cells` counts all accepted barcodes.
Standard error reports the input pair count and read totals for each matching
rule. A published guide label can validate the call. Validating molecule
counts requires a deposited guide-count matrix.

### One guide per cell: the dominance rule

The thresholds above call each guide on its own, so a cell can carry several
guides. For a screen analysed as one guide per cell, write the qualifying UMI
counts as a matrix with `--mex-dir` and call them with the dominance rule of
`call_features` (process_features):

```bash
python3 scripts/count_splitseq_guides.py \
    --r1 guide_R1.fastq.gz --r2 barcode_R2.fastq.gz \
    --whitelist-dir share/star-suite/barcode_lists/splitseq_v3/48_wells \
    --panel guides.csv.gz --cells expression_barcodes.txt \
    --umi-family-policy directional --calling-policy absolute --crsp_read_thresh 3 \
    --output guide_counts.tsv --mex-dir guide_mex
core/features/process_features/call_features -m 3 -f 0 --min-ratio 2 guide_mex guide_calls
```

`--mex-dir` writes `features.txt` (panel order), `barcodes.txt` (the `--cells`
list in file order, or every barcode in the table) and `matrix.mtx`, holding
each pair's `qualifying_umis`. The read floor and, under the default calling
policy, the relative family size decide which UMIs count.
`--crsp_tscp_thresh` and the exact-barcode filters change only the TSV's
`called` column, not the matrix. Build `call_features` with
`make process-features-tools`.

`call_features` assigns a cell its top guide when that guide has at least
`-m` UMIs and at least `--min-ratio` times the UMIs of the second guide. The
second guide is counted over all guides, including those below `-m`. A cell
whose top guide reaches `-m` but fails the ratio is a `Multiplet`; otherwise
it is `Unassigned`. `-f 0` turns off the default requirement that the top
guide hold 80% of the cell's UMIs. Cells with no counted UMIs are not
listed. `feature_calls.csv` gives the calls. `feature_call_details.csv` adds
each cell's top and second guides, their UMIs, the cell total and the
top/second ratio, so other ratios and UMI minimums can be read from one run.
Low-read UMIs on other guides raise the second guide's count, so the read
floor also changes how many cells are multiplets.

There is no single default for these settings; compare the outputs of a few.

## Validation

### Tests in the repository

Decoder checks: `core/legacy/test/test_splitseq.cpp`
(`make -C core/legacy/source test_SplitSeq`).
FASTQ-to-MEX checks: `tests/test_splitseq_smoke.py` (small generated genome;
no external data). These cover correction in multiple rounds, a single
non-ACGT base, ambiguous and invalid barcodes, replacement aliases, 24-base
cell IDs, ordinary UMI collapse, default EmptyDrops, empty results, thread
consistency, nested and shared exons, and genomic multimapper rescue.
Two and four rounds: `tests/test_splitseq_rounds.py` runs both ends of the
range from FASTQ to matrix, the four-round layout with the largest cell
barcode the mode allows (31 bases), and checks that 32 bases and five rounds
are refused.
List tool: `tests/test_make_splitseq_lists.py` (generated lists, well
restriction, labels, errors, an output directory used again, a replacement
of its files that fails part way, and the bundled lists against their source
files).
`tests/run_perturb_addons_contract.sh` runs these Python tests together.
Guide counter: `tests/test_splitseq_guide_counts.py` (generated paired FASTQs;
guide placement, barcode support, thresholds, UMI policies, and the matrix
passed to `call_features`). It builds the counter and `call_features` first
and runs in the Docker image build.
Public reads: `tests/run_perturb_addons_100k_regression.sh` runs the mode on
the first 100,000 read pairs of SRR41469160 (GSE352893) with the bundled
`48_wells` lists and the v1.13.0 rescue-off setting. It compares mapping counts, the raw and filtered matrices
and every row of `Splitseq.metrics.tsv` with
`tests/fixtures/perturb_addons_100k_golden.json`. The fixture is made by
`tests/setup_perturb_addons_100k_fixture.py` and is not tracked.

### Public libraries

On the first 100,000 read pairs of the public IGVF library IGVFDS5482QPWM, all
94,999 accepted reads that carry the submitter's barcode and UMI annotation
agree with it, and the raw matrix equals that of an independent decoder
followed by ordinary STAR counting on the same reads. Both were measured
before the single non-ACGT base rule, which accepts 12 more of those reads and
adds five matrix entries.

One public v3 library at full depth: GEO GSE352893, run SRR41469160
(97,458,666 read pairs, 48 round-1 wells), with the bundled `48_wells` lists,
the v1.13.0 defaults and a GENCODE v44 index with 38,606 genes; 5.5 minutes on
16 threads, 31 GB. The deposited matrix
(`GSE352893_iPSC_K562_mixed_integrated.h5mu`, 16,818 cells, named by well
indices, filtered to fewer than 5,000 counts per cell) comes from the
depositor's own processing. Locations and checksums are in
`tests/ARTIFACTS.md`.

| Check | Result |
| --- | --- |
| Reads with a valid barcode | 64.8% (60.4% exact, 4.4% corrected) |
| Deposited cells found among the barcodes counted, by well label | 16,818 of 16,818 |
| The 16,818 barcodes with the highest counts that are deposited cells | 16,419; the other 399 have 4,103 or more counts here (about 620 match when the well indices are shuffled) |
| Total counts per deposited cell, this mode / deposited | 0.880 (Pearson of the per-cell totals 0.9987) |
| Counts per gene on the 38,597 gene IDs present in both, summed over the deposited cells, this mode / deposited | 0.937 (Pearson over genes 0.908; 0.970 on log(1 + count)) |

- This compares one run with one depositor's processing under another
  annotation. The per-cell figure is about total counts and says nothing
  about individual genes; the per-gene figures show agreement, not
  equivalence. 6.1% of the deposited counts are in gene IDs that the index
  used here does not have (the deposit lists 62,710 gene IDs). No run with a
  matched annotation has been made, so the remaining difference is not
  attributed.
- Why a third of the reads have no valid barcode was looked at on the first
  2,000,000 read pairs. 24.4% of the barcode reads have neither linker within
  three mismatches at its position nor an exact copy of a linker anywhere.
  300,000 of those pairs were aligned: 62.2% mapped uniquely (18.8% to
  several places), and 186,478 of the 186,495 uniquely mapped pairs face each
  other, with a median template length of 275 bases. That is what fragments
  with cDNA at both ends and no barcode give; the other reads of the group
  were not examined, and how such fragments entered the library is not
  established. Of the reads that do have both linkers within two mismatches,
  95.5% decode (measured on the first 300,000 barcode reads).
- Decoding alone was measured, with the same rule and the unrestricted lists,
  on the first 120,000 to 360,000 barcode reads of seven other public
  libraries whose records name the kit; the seven were chosen before any was
  looked at, and nothing was aligned. Four decode at 83 to 85%
  (SRR34942214, SRR34992469, SRR38228195, SRR40643600). Three do not fit
  this layout as supplied and were not followed up: SRR33458973 decodes at
  69%, SRR34861592 at 27% and SRR25750549 at 0%; in the last two, round 3
  matches while rounds 2 and 1 fall away, as for a different barcode-read
  layout. These figures describe the libraries named, not every library of
  the kit.
- Reads whose linker is displaced by one base (about 2% in these libraries)
  are not decoded: positions are fixed.
