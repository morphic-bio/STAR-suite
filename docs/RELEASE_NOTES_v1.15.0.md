# STAR Suite v1.15.0

## Indexes built from a release name or URLs had no splice junctions

**Rebuild an index if STAR Suite downloaded its reference, and map your data
again.** This concerns `--runMode genomeGenerate` with `--autoIndex Yes` and no
`--sjdbGTFfile`, including Flex references built that way. Every release up to
1.14.2 left the annotated splice junctions out of these indexes. Indexes built
with `--sjdbGTFfile` have their junctions.

Without the junctions, some spliced reads align to a processed pseudogene
instead. Ribosomal protein genes then lose counts, and genes that contain such a
pseudogene gain them.

We counted one public 10x Multiome RNA library (GSE288996, DMSO replicate 1,
164.6 million read pairs) on both indexes. In the 13,315 cells called both times:

| Molecules | Index without junctions | Index with junctions |
| --- | ---: | ---: |
| All genes | 68.3 million | 69.2 million |
| Ribosomal protein genes | 6.7 million | 7.7 million |
| *AMBRA1* | 82,268 | 6,983 |
| *PLEKHA7* | 40,958 | 1,753 |

To check an index, look in its folder. It has this fault if
`sjdbList.fromGTF.out.tab` lists junctions and there is no `sjdbInfo.txt`. To
repair it, repeat the command that built it and add `--forceIndex Yes`.
Downloaded files are used again.

- An index built from a release name or URLs is now the same as one built from
  the files themselves.
- `--faUrl` and `--gtfUrl` now work without `--autoIndex Yes`. The annotation was
  ignored before.
- Index building stops if annotated junctions would be left out.
- STAR warns when it maps to an index with this fault, and when
  `--autoIndex Yes` keeps one.

## Cell calling: a new estimate of the number of cells

The first step of cell calling with `--soloCellFilter EmptyDrops_CR` needs an
expected number of cells. STAR Suite estimates it from the counts, for Flex
samples too. That estimate has new code.

For an expected number N, STARsolo's simple filter keeps F(N) barcodes. The
estimate is the N with the least (F(N) - N)²/N, the rule in the
[10x Genomics documentation](https://www.10xgenomics.com/support/software/cell-ranger/latest/algorithms-overview/cr-gex-algorithm).
It is averaged over 100 resamples of the barcodes, as before. The new code tries
every whole N up to the limit. Earlier versions tried a spaced set of values.

Cell calls stay the same or move very little. We called cells again with both
versions on 22 matrices from public 10x Chromium data. In 21 of them the cell
lists and p-values are identical. The other is a test file with a median of three
UMIs per barcode, too shallow to define cells: 9,065 barcodes pass instead of
11,227. In four samples of a public Flex dataset, three lists are identical and
the fourth has 23,001 cells instead of 23,004.

These options do not use the estimate, as before. Outside Flex,
`--soloEmptyDropsLegacyKnee yes`, `--soloEmptyDropsLegacy yes` and
`--soloEmptyDropsMode simple` use the number given to `--soloCellFilter`, 3,000
by default. For Flex, `--soloFlexCellCaller legacy` takes the number of cells
from its own options.

The simulation that tests the remaining barcodes against the ambient profile
also has new code. It gives the same p-values as version 1.14.2.

## Optional guide assignment by identical UMI

`--crAssignUmiDedup unique` counts one molecule for the guide with
the most reads at a corrected cell barcode and identical raw UMI.
Ties for first contribute nothing. Distinct UMIs stay separate even
when one base differs. This mode is deterministic and requires no seed.
The rule identifier is `identical_unique_max_v1`.

`--crAssignUmiDedup corroborated` uses each tied read leader's
outright wins on other qualifying UMIs in the same cell. The leader
with strictly the most wins gets the UMI. Otherwise the UMI is
dropped. This changes counts only. The receipt records
`identical_max_outright_v1`.

`--crAssignUmiDedup quality-drop` breaks ties for the most reads by
mean UMI Phred, then mean Phred over the matched guide. It discards ties
that remain. `--crAssignUmiDedup quality` instead uses a uniform seeded
draw for those ties. Neither mode overrides a sole read leader.
Both require quality data. The run receipt records `identical_max_phred_drop_v1`
or `identical_max_phred_draw_v1` and includes the seed for the latter.

`--crAssignUmiDedup weighted` draws one guide per corrected cell barcode
and identical raw UMI, in proportion to read support. It includes ties
and keeps one-base UMI neighbors separate. `--crAssignUmiSeed` defaults to
0. Each weighted guide library records its seed and rule in the run receipt.
The default remains `connected` and the legacy rule is unchanged.
STAR warns when one of these modes is set and the run has no guide
library to count from reads.
Weighted and quality extraction save the seed in `stats.txt` and write it as a
decimal string in protein JSON.

In `star_feature_call` without `--compat-perturb` and in the C API,
unique, corroborated, quality-drop, quality and weighted include single-read groups by default. Connected and legacy
retain their two-read minimum there. STAR, assignBarcodes and
`star_feature_call --compat-perturb` include single reads by default
in all seven modes.

See [guide assignment](feature_barcodes.md#deterministic-guide-assignment)
for mixed libraries, standalone commands, C API and reproducibility.

## Fitted guide presence

Enable `--crAssignSoftGuideMatrix 1`, `--soft_guide_matrix` or
`--soft-guide-matrix` to fit called cells separately in each guide
library. The [guide](feature_barcodes.md#fractional-guide-matrices)
covers the probability and exposure matrices in `filtered/soft/`,
the seed, iterations and small-library behaviour. In `star_feature_call`,
set `--source-namespace` and `--target-namespace` for an explicit
list of called cells with fitted extraction. Integer counts
and defaults are unchanged.

## Large feature libraries

- Feature UMI correction now clears and scans only features present in a group. Connected and legacy counting rules, trace order and output formats are unchanged.

## Read totals of feature libraries

`assignBarcodes.api_run.txt` and `pf_stats` now hold the total, matched and
unmatched reads of a library read from paired FASTQ files. These were 0 on
that path.

Matched reads are now the reads accepted at first pass plus those recovered
later by cell barcode rescue, on paired FASTQ, stream and direct range input.
Stream and direct range input reported first-pass matches only. Unmatched reads
are those with no feature. A read with a feature whose cell barcode is not
accepted is in neither number. The counts are unchanged.

## Host library without bulk transcript quantification

`make -C core/legacy/source TRANSCRIPTVB=no libstar_suite` builds the
[host library](HOST_API.md#without-bulk-transcript-quantification) without the
code behind `--quantMode TranscriptVB`, for programs that embed STAR and do not
need it. The default is `yes`, and the released programs still include it.

## Licence and notices

STAR Suite is under the MIT licence, as before. The Debian package's
copyright file named the GPL and now names the MIT licence, like `LICENSE`. The
licence files name the copyright holders: Alexander Dobin for the original STAR,
and Ling-Hong Hung for the STAR Suite extensions, `process_features` and
`feature_barcodes`.

[THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md) collects the notices of
other projects' code. The packages install it with the licence in
`share/star-suite/licenses`. Nine developer notes and scripts about comparisons
with other programs were removed. No program used them.

## When to rerun

- **Indexes built from a release name or URLs:** rebuild them and map the data
  again, as described at the top.
- **Cell calls:** no rerun is needed. To apply the new estimate to saved counts
  outside Flex, use `--runMode soloCellFiltering` with
  `--soloCellFilter EmptyDrops_CR` on the raw matrix.
- **Read totals of feature libraries:** count the library again if you need the
  corrected totals. The feature counts do not change.
- **New guide options:** count the feature library again from its reads.

On the same index, gene counts and default feature counts are unchanged from
1.14.2. Indexes built with `--sjdbGTFfile` can be reused.
