# Guide matching, barcode rescue and feature UMI decisions

## Identical raw guide UMIs in the planned 1.15.0 release

When two guides share an identical UMI in one corrected cell, the UMI
sequence and its population frequency are the same for both. Guide
abundance depends on the experiment. Neither quantity breaks a tie here.

`unique` discards every read-count tie. The two [quality modes](feature_barcodes.md#quality-tie-rules)
give priority to stronger read support, then UMI base quality, then
matched guide base quality. The latter two compare means across all
supporting reads. UMI base quality comes first because the UMI identifies
the shared group. The guide comparison excludes flanks and normalizes
by guide length. This ordering is a heuristic. The scores cannot determine
which guide generated a molecule with certainty.

Use `quality-drop` to avoid introducing a random choice when the read
evidence is still tied. Use `quality` with a recorded seed for an integer
count per qualifying group. A seed controls only the last step. `weighted`
retains its original behavior of sampling by read support even when one guide
has more reads. These are optional guide policies. Connected and legacy
grouping are unchanged.

## Barcode rescue and guide search

**STAR Suite 1.14.1, 20 December 2026.** Keep connected grouping
(`connected_v1`), automatic search, matched barcode support plus one
and a three-candidate limit as defaults. Legacy uses
`legacy_one_hop_max_lex_v2`. The [complete comparison command](feature_barcodes.md#cell-barcode-rescue)
sets guide matching, UMI correction and barcode rescue separately.

### Final comparison on the two development libraries

At `1a19068`, standalone `assignBarcodes` and `star_feature_call`
reprocessed 9,748,584 A375 and 98,744,572 MSK read pairs with fixed
RNA panels. These full-depth measurements predate the version bump.
The integrated STAR path was tested on small fixtures. We selected the
tie order, guide search and barcode settings using both archives.
A separate guide library must be scored once with these settings frozen
before drawing conclusions about generalization.

Distance sums absolute count differences against Cell Ranger 9.0.1 over
all cell–guide entries. A375 scores 11 guides. MSK fits all 30 and scores
29 shared guides because the archive labels SIX2 as Custom. Equal guide
sets include jointly empty cells. A fitted cell belongs to the saved STAR
filtered RNA panel and has `is_simple_cell=1` in `emptydrops_results.tsv`.
The fit uses those cells to estimate the guide thresholds.

| UMI | Guide anchor | A375 distance | MSK distance | A375 equal sets / 1,160 | MSK equal sets / 32,655 |
|---|---|---:|---:|---:|---:|
| connected | auto | 21,888 | 331,387 | 1,153 | 32,442 |
| legacy | auto | 26,692 | 335,980 | 1,153 | 32,441 |
| connected | exact | 4,463 | 5,881 | 1,153 | 32,508 |
| legacy | exact | **16** | **938** | **1,153** | **32,509** |

Seven barcode candidates, one barcode N and one guide N, with one independent guide substitution. Exact barcode support plus 0.5, posterior above 0.975.

With connected grouping, auto counted a net 26,257 more A375 and
328,166 more MSK UMIs than exact. It changed the shared guide set
in zero A375 cells and 78 MSK cells. Of those 78, six gained agreement
with the archive and 72 lost agreement.

With legacy and exact, all 1,127 fitted A375 cells and 30,293 of
30,305 fitted MSK cells agreed. The 12 MSK discrepancies at equal
counts involve different thresholds. The other seven A375 and 134
MSK discordant cells were outside the STAR fit. MSK fit all 30 guides
and scored 29 shared guides. Retaining SIX2, labeled Custom in the
archive, gave 31,414 equal sets. This test does not measure RNA cell
calling, other assays or the complete pipeline.

On A375, connected with exact flanks has four counts above and 4,459
below the archive. Legacy with auto has 26,691 above and one below.
Automatic search adds reads and connected grouping absorbs more UMIs.
Their effects partly offset within cell–guide entries. Connected with
auto has 21,845 above and 43 below. Legacy with exact has six above
and ten below. These opposite effects explain why connected is closer
with auto. The distance itself never cancels changes across entries.

### Which rules are documented?

The [10x feature reference guide](https://www.10xgenomics.com/support/software/cell-ranger/9.0/analysis/inputs/cr-feature-ref-csv)
specifies exact constant bases in the pattern, single-base wildcards
for pattern Ns and up to one substitution in the extracted barcode.
A wildcard in a reference pattern differs from an N observed in a guide.
The [10x barcode correction overview](https://www.10xgenomics.com/support/software/cell-ranger/9.0/algorithms-overview/cr-gex-algorithm)
describes observed whitelist frequencies, one-base neighbors, base
quality and a posterior above 0.975 for gene expression.

Those pages do not specify the within-guide UMI sequence tie order,
the precise search order across multiple anchors, the guide N budget,
which feature-library reads feed the prior, a seven-candidate cap or
a half-count pseudocount. These are STAR Suite choices. Output comparisons
cannot establish the vendor implementation or its rationale.

### Default and comparison settings

Keep **connected UMI grouping and automatic guide search** as defaults.
When bootstrap has learned positions, the limited search checks the
center and one base to either side. Accept eligible guides in that
window without another flank test. This applies to imperfect guides
within the configured limit too. Equal-length panels can use the union
of learned positions. Mixed-length panels use the learned window for
each guide. Keep the existing behavior for learning and replay.

The frozen comparison uses **legacy grouping and exact flanks**. Scan complete patterns anywhere in the read, then use Hamming
distance inside the guide. A permitted N can take the reference base
and leaves the substitution allowance available. Allow up to one N and
one substitution in the guide for these comparisons. Allow no indels.
The two guide rules accept different reads in both directions. In particular a
complete, shifted pattern can fall outside the learned window.

Keep [barcode rescue](feature_barcodes.md#cell-barcode-rescue) independent
of both choices. The test setting uses up to seven one-substitution
candidates, all exact input cell barcodes as support, a pseudocount of
0.5 per candidate and a strict posterior cutoff of 0.975. Counting
barcode evidence before feature and UMI validation prevents the guide
search from selecting the observations that set the barcode prior.
Unseen candidates keep positive weight. Seven covered both whitelists
in the earlier limit sweep. Eight and nine gave identical matrices.
The existing defaults of matched support and a pseudocount of one
remain available without flags. No general change to barcode defaults
or chemistry recipes follows from these two guide libraries.

### Evidence for retaining the limited search

In a direct R2 check at the main guide starts (zero-based 63 for the
two dominant A375 guides and 20 for all 30 MSK guides), count exact
guide sequences before cell barcode correction or UMI grouping.
The final column counts reads in the preceding column that also carry
the modal 20-base prefix outside the guide and reference flank.

| Library | Exact guide at fixed start | Imperfect flank | Separate prefix present |
|---|---:|---:|---:|
| A375 | 9,042,209 | 170,669 | 155,667 (91.2%) |
| MSK | 86,494,781 | 2,690,554 | 2,470,823 (91.8%) |

Direct sequence check. Exact guide, no guide Ns, no barcode selection or candidate limit.

This supports preserving reads with a recognizable layout even when
their flank differs. A second sequence in the same read cannot establish
the biological origin of every match. The archive measures compatibility.

A separate observation of the automatic search at `3849787` counted
the selected position **before barcode rescue**, including eligible
imperfect guides. Exclude the initial 95,957 A375 and 95,999 MSK hits
during learning. Both instrumented runs reproduced every raw matrix
entry of their uninstrumented controls.

| Library | One base earlier | Center | One base later | Off-center share after learning |
|---|---:|---:|---:|---:|
| A375 | 47,491 | 9,209,708 | 47,163 | 94,654 / 9,304,362 (1.02%) |
| MSK | 2,617,708 | 90,405,825 | 314,915 | 2,932,623 / 93,338,448 (3.14%) |

Seven barcode candidates, one barcode N and one guide N, with one independent guide substitution. Connected with auto and exact barcode support plus 0.5.

These fractions describe the selected offsets. An estimate of the
increment over a center-only search would require a separate comparison.
The full auto versus exact contrast also changes flank eligibility,
learning and coverage of larger shifts.

### Full-depth verification with barcode rescue

On A375 the earlier trace at seven candidates and one N left 96 missing
molecules and five excess counts. The archived barcode ranked first on
all 104 reads supporting those 96 molecules. For 81 reads all competing
barcodes had zero observed support. At the same cutoff, reducing the
pseudocount to 0.5 recovered 82 of the 96 with matched support and 86
with all exact support. Removing unseen candidates altogether increased
count distance to 46 with all exact support. The A375 sweep reached a
distance of 12 at 0.4. We chose 0.5 as a simple common test setting
and kept the cutoff fixed. The optimum varied with the comparison metric.

With half-count smoothing and equal Phred qualities, 19 observed
reads for one candidate and zero for the other give 19.5/20. This
equals the cutoff and must fail. Multiplying both weights by the Q40
error probability can round the ratio up. With exact support or a
pseudocount other than one, cancel a common quality factor first.
This removed 52 pending MSK reads with exact flanks and 53 with auto
under the all-exact prior. Each MSK run lost two raw UMIs. Their
destination barcodes were outside the fixed panel. Matched support
plus one retains the v1.14.0 arithmetic.

A separate matched-plus-one audit used the actual rescue decisions and
tested equality with 39/40 using integer weights for equal qualities.
All boundary cases had equal qualities. With the three-candidate default,
connected and auto, MSK had 133 exact ties among 780,810 pending reads.
Rounding put 118 above the cutoff and left 15 unresolved. A375 had none
among 71,413. With seven candidates, legacy and exact, MSK had 143 ties
among 947,045 pending reads. Of those, 99 passed and 44 failed. A375
had none among 117,909. Both checks allowed one barcode N, one guide N
and one independent guide substitution. These are read counts before
UMI grouping. They do not establish how many final molecules changed.

At `1a19068` we reprocessed 9,748,584 A375 and 98,744,572 MSK read
pairs using standalone extraction and GMM calling. We held the RNA
panels fixed and checked the reference counts against archived Cell
Ranger 9.0.1 HDF5 matrices. The legacy and exact control reproduced
every raw matrix entry of the previous seven-candidate, one-N run.
All three A375 rows matched the trace predictions for all 12,760
cell–guide entries. Distances sum absolute differences at those entries
and the 946,995 MSK entries. Parentheses show excess and deficit counts.

| Barcode support | Added count | A375 distance (+ / −) | MSK distance (+ / −) |
|---|---:|---:|---:|
| Matched | 1 | 101 (5 / 96) | 1,012 (237 / 775) |
| Matched | 0.5 | 23 (9 / 14) | 998 (300 / 698) |
| All exact | 0.5 | 16 (6 / 10) | 938 (264 / 674) |

Seven barcode candidates, one barcode N and one guide N, with one independent guide substitution. Legacy with exact flanks, posterior above 0.975.

For legacy grouping with exact flanks the barcode changes alone left
all guide sets and fitted thresholds unchanged. The final comparison above
holds exact barcode support and the half count fixed.

## Legacy moves reads once

Within a corrected cell and feature, compare a UMI with itself and every
UMI one substitution away. Use the original read counts after cell barcode
rescue. Choose the highest count, then the lexicographically largest UMI
(A < C < G < T). Each source contributes once. A destination can receive
reads even if its own reads move elsewhere. v1.14.0 kept the source unless
one neighbor was strictly stronger than every other candidate.

For a 1–2–4 chain whose ends differ at two positions, the middle UMI
receives one read and the last receives six. The archived A375 BAM
retained both destinations for all 74 such single-guide chains. Across
1,996 single-guide groups with a moving intermediate, following each move
to its end would erase 2,106 observed molecules. Among the 1,730 groups
with identical STAR and BAM support, one step matched every group and
following the chain to its end matched none.

Vote across features only after correction. At default legacy stringency,
4–3–2 awards one molecule to the first feature and 4–4–2 awards none.
Sequence order never resolves a feature tie. Connected pools a full
component and then votes once. See the [full counting rules](../core/features/process_features/README.md#umi-de-duplication).

## Why sequence order follows depth in legacy

On the fixed A375 panel, the archived Cell Ranger 9.0.1 BAM retained the
larger UMI in all 22,853 isolated equal-depth pairs with exactly those two
raw contributors. In another 1,083 pairs the STAR trace showed equal depth
but the archive retained the smaller sequence. The BAM contained reads
only for the smaller sequence in 825 pairs and more reads for it in 258. The [published counting description](https://www.10xgenomics.com/support/software/cell-ranger/9.0/algorithms-overview/cr-gex-algorithm)
leaves the sequence order unspecified. [BAM tags](https://www.10xgenomics.com/support/software/cell-ranger/9.0/analysis/outputs/cr-outputs-bam)
establish the observed choices. Their implementation rationale cannot be
verified from those outputs. We did not consult vendor source.

Choosing by Phred likelihood and then ascending sequence on the same
A375 depth ties would reproduce only 5,276 of the 22,853 archived labels.
On a separate MSK check that ordering agreed with the opposite read of
the insert in 7,630 of 8,033 pairs with a single supported sequence.
These checks have different targets. The MSK result measures sequence
support on one library. It does not establish compatibility or how many
molecules a group represents. Connected trace experiments are separate
from the legacy correction.

## History of the search comparisons

These tables document earlier experiments. The comparison at the top
uses different settings. None of the distance tables uses the software
default of three barcode candidates.

### Matrix agreement with archived counts

Each row uses the same saved STAR read assignments within a panel.
Distance is the sum of absolute differences across cell–guide entries
relative to Cell Ranger 9.0.1. A375 covers 1,160 cells and 11 guides.
MSK covers 32,655 cells and 29 scored guides. All 30 MSK guides took
part in the vote before SIX2 was excluded from scoring.

| Rule | A375 molecules | A375 distance | MSK molecules | MSK distance |
|---|---:|---:|---:|---:|
| Connected | 3,023,135 | 20,745 | 13,460,733 | 330,791 |
| v1.14.0 legacy | 3,054,883 | 52,391 | 13,491,520 | 359,680 |
| Legacy with depth and descending sequence | 3,028,015 | 25,527 | 13,466,999 | 335,375 |

Five barcode candidates, zero guide Ns, one barcode N, one guide substitution and matched support plus one. Auto search.

Connected has the smallest distance with automatic search here too.
The final grid above separates the opposing effects of grouping and search.
On A375 the **additional molecules** in legacy fall by 26,868,
from 31,748 to 4,880. The **distance gap** falls by 26,864, from 31,646
to 4,782. Counts can move toward or away from the reference in each cell.

With eligible reads taken from the archived A375 BAM, the revised legacy
rule reproduced all 8,609,668 corrected destinations. This includes 19
reads that lost the feature vote. Seven homopolymer reads lacked a
corrected UMI and were excluded. All 3,002,492 retained molecules matched
by cell, guide, UMI and read support. Which reads receive a feature
assignment matters independently of UMI correction. MSK lacks an
equivalent saved BAM.

### Why the guide anchor setting is independent

A read may match the guide sequence exactly and differ in the adjacent
anchor. A molecule absent from the archived count can have direct read
support. Keep the configured search by default. For compatibility
experiments, the [optional exact check](feature_barcodes.md#guide-anchor-matching)
tests each read's pattern without consulting another program's output.
It leaves the guide substitution allowance and UMI policy unchanged.

For each isolated STAR UMI with no archived scored molecule within one
substitution, seek an isolated control with the same cell, guide and STAR
read depth and an exact UMI in both outputs. Keep matched pairs where
the exact raw cell barcode and UMI retrieve the STAR read depth on each
side and every retrieved read contains the exact guide. Count groups
with an exact guide immediately beside its exact anchor on at least one
read. A375 uses a prefix and MSK uses a suffix.

| Library | STAR-only groups | Matched controls |
|---|---:|---:|
| A375 | 1 / 19,378 | 19,378 / 19,378 |
| MSK | 7 / 171,675 | 171,673 / 171,675 |

Five barcode candidates, zero guide Ns, one barcode N, one guide substitution and matched support plus one. Auto extraction followed by an exact guide sequence check.

This selected comparison measures association with archived output.
A read with an exact guide and a different flank can still carry signal.
Keep automatic search as the default.

### Full-depth guide test

At revision `61b14c4`, the first exact option checked the flanks of a
guide chosen by the original search. We ran both UMI rules on
9,748,584 A375 and 98,744,572 MSK read pairs. The RNA cells, guide
mismatch allowance of one and GMM configuration were fixed. Both automatic
search runs reproduced the corresponding saved matrices above. The
table uses the same count distance and scores complete called guide
sets on those cells, including jointly empty sets.

| UMI | Anchor | A375 distance | MSK distance | A375 equal sets / 1,160 | MSK equal sets / 32,655 |
|---|---|---:|---:|---:|---:|
| connected | auto | 20,745 | 330,791 | 1,153 | 32,442 |
| legacy | auto | 25,527 | 335,375 | 1,153 | 32,441 |
| connected | exact | 6,326 | 21,601 | 1,153 | 32,501 |
| legacy | exact | 1,892 | 16,688 | 1,153 | 32,502 |

Five barcode candidates, zero guide Ns, one barcode N, one guide substitution and matched support plus one. The exact option here was a post-selection filter.

Legacy with exact flanks gave the closest count agreement in that test.
The MSK fit included all 30 guides. Restricting
the comparison to 29 shared guides accounts for the archived Custom
label on SIX2. Including SIX2 in the STAR sets gives 31,408 matches
with legacy and exact flanks.

On shared guides, seven A375 and 134 MSK discordant cells fall outside
the saved STAR fitting subset. Within that fit all 1,127 A375 cells agree.
Of 30,305 MSK cells, 12 have a STAR-only call at equal counts and
different thresholds, and seven have an archive-only call at lower STAR
counts. These tests used standalone extraction and GMM calling with
saved RNA results. Full pipeline and other assay comparisons remain open.

### Find the anchor before ranking guides

On A375, the first exact option missed guides outside the learned
position ±1. Across the two counted guides, all 8,609,675 archived
guide-tagged reads on the panel contained the exact prefix followed
by the observed guide within one substitution of its reference.
5,192 of these reads fell outside the learned window. Of those, 5,054
had a perfect guide. A positional shift can preserve the entire local
pattern. Scanning for its flanks and using Hamming distance inside the
guide covers this case without introducing an edit-distance rule.

At the molecule-group level the earlier A375 comparison had 1,891
counts missing and five extra. The five-candidate limit for barcode
rescue accounted for 1,035 missing counts. A further 744 had shifts,
16 had a competing short guide without its required anchor and one
showed both effects. The other 95 involved the barcode posterior
threshold (90), an N in the guide (four) or an N after the guide (one).
Two opposing pairs canceled when summed within cell and guide, giving
the 1,892 distance. Another 87 groups changed only the UMI label.

At `16f30e7` the exact rule scans complete layouts anywhere in the read
and ranks only eligible guides. It records `anchor_first_hamming_v1`.
We repeated the same comparison with the same Hamming limit of one,
five barcode candidates and fixed RNA cells.

| UMI | Anchor | A375 distance | MSK distance | A375 equal sets / 1,160 | MSK equal sets / 32,655 |
|---|---|---:|---:|---:|---:|
| connected | auto | 20,745 | 330,791 | 1,153 | 32,442 |
| legacy | auto | 25,527 | 335,375 | 1,153 | 32,441 |
| connected | exact | 5,571 | 6,446 | 1,153 | 32,508 |
| legacy | exact | 1,131 | 1,518 | 1,153 | 32,509 |

Five barcode candidates, zero guide Ns, one barcode N, one guide substitution and matched support plus one. The exact option here used the anchor-first scan.

With legacy and exact anchors all 1,127 fitted A375 cells agreed. The
12 disagreements among 30,305 fitted MSK cells had identical counts and
different guide thresholds. Retaining SIX2 in the STAR sets gave 31,414
matches on 32,655 cells. The comparison uses the same 29 shared guides
as above. Legacy and exact gave the smallest distances in this grid. Keep connected and auto as the defaults.

Of the 1,129 missing groups under the new A375 legacy and exact rule,
1,035 exceeded the five-candidate limit, 90 failed the posterior cutoff
and four had an N in the guide. Six groups had one extra count, three
with a homopolymer UMI and three with a rescued cell barcode. Two
opposing pairs canceled, giving 1,131. Another 57 groups differed
only in the winning UMI.

Separately, allowing seven one-substitution barcode candidates on A375
recovered 1,029 of the 1,035 groups. Six failed the posterior cutoff.
One extra group disappeared. The distance fell to 105 with the same
called guide sets. This diagnostic
leaves the barcode radius and posterior threshold unchanged. It gives
no evidence about background on other libraries. Keep barcode rescue
independent of the guide search.

## Why retain the feature implementation

The feature counter can use packed keys and per-feature support directly,
reuse temporary storage across components and keep routing separate from
voting. STARsolo 2.7.11b served as a comparator only. On saved A375 data
its `1MM_CR` routine chose the same direct destinations when guides were
treated as genes. Its separate `MultiGeneUMI_CR` filter can reject a
corrected winner if an originally stronger competitor moved away.

Applying that extra filter to STAR inputs with auto search (five candidates,
zero guide Ns, one barcode N and matched support plus one) lowered one count in 13 A375
entries and 113 MSK entries. All 13 and 111 of 113 respectively moved
closer to the archived counts. On the archived A375 input the two votes
agreed throughout. Keep the existing vote and investigate differences
in read eligibility separately.
