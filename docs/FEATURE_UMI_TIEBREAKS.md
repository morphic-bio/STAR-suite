# Feature UMI correction and compatibility

Decision of 20 December 2026. The legacy rule is identified by
`legacy_one_hop_max_lex_v2`. The default rule is `connected_v1`.
The [mode guide](feature_barcodes.md#feature-umi-correction) describes
how to select a rule and check it in a run receipt. The
[latest comparison](#barcode-rescue-and-guide-search) uses the
seven-candidate barcode setting. Earlier tables retain the settings
used for each diagnostic.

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
raw contributors. Each of the 1,083 apparent reversals had more eligible
reads for the smaller UMI. The [published counting description](https://www.10xgenomics.com/support/software/cell-ranger/9.0/algorithms-overview/cr-gex-algorithm)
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

## Matrix agreement with archived counts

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

Connected has the smallest distance with automatic guide search.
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

Legacy with exact flanks gave the closest count agreement in that test.
The MSK fit included all 30 guides. Restricting
the comparison to 29 shared guides accounts for the archived Custom
label on SIX2. Including SIX2 in the STAR sets gives 31,408 matches
with legacy and exact flanks.

On shared guides, seven A375 and 134 MSK discordant cells fall outside
STAR's saved simple-cell fit. Within that fit all 1,127 A375 cells agree.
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

With legacy and exact anchors all 1,127 fitted A375 cells agreed. The
12 disagreements among 30,305 fitted MSK cells had identical counts and
different guide thresholds. Retaining SIX2 in the STAR sets gave 31,414
matches on 32,655 cells. The comparison uses the same 29 shared guides
as above. These results support using legacy and exact for compatibility
on these libraries. Keep connected and auto as the defaults.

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

## Barcode rescue and guide search

### Default and compatibility settings

Keep **connected UMI grouping and automatic guide search** as defaults.
When bootstrap has learned positions, the limited search checks the
center and one base to either side. Accept eligible guides in that
window without another flank test. This applies to imperfect guides
within the configured limit too. Equal-length panels can use the union
of learned positions. Mixed-length panels use the learned window for
each guide. Keep the existing behavior for learning and replay.

For **compatibility comparisons** use **legacy grouping and exact
flanks**. Scan complete patterns anywhere in the read, then use Hamming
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
destination barcodes were outside the fixed panel. Matched support plus one retains its earlier arithmetic.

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

For legacy grouping with exact flanks the barcode changes alone left
all guide sets and fitted thresholds unchanged. The following table
holds exact barcode support and the half count fixed. Equal sets
include jointly empty cells.

| UMI | Guide anchor | A375 distance | MSK distance | A375 equal sets / 1,160 | MSK equal sets / 32,655 |
|---|---|---:|---:|---:|---:|
| connected | auto | 21,888 | 331,387 | 1,153 | 32,442 |
| legacy | auto | 26,692 | 335,980 | 1,153 | 32,441 |
| connected | exact | 4,463 | 5,881 | 1,153 | 32,508 |
| legacy | exact | **16** | **938** | **1,153** | **32,509** |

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

## Why retain the feature implementation

The feature counter can use packed keys and per-feature support directly,
reuse temporary storage across components and keep routing separate from
voting. STARsolo 2.7.11b served as a comparator only. On saved A375 data
its `1MM_CR` routine chose the same direct destinations when guides were
treated as genes. Its separate `MultiGeneUMI_CR` filter can reject a
corrected winner if an originally stronger competitor moved away.

Applying that extra filter to STAR inputs lowered one count in 13 A375
entries and 113 MSK entries. All 13 and 111 of 113 respectively moved
closer to the archived counts. On the archived A375 input the two votes
agreed throughout. Keep the existing vote and investigate differences
in read eligibility separately.
