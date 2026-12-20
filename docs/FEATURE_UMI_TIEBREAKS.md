# Feature UMI correction and compatibility

Decision of 20 December 2026. The legacy rule is identified by
`legacy_one_hop_max_lex_v2`. The default rule is `connected_v1`.
The [mode guide](feature_barcodes.md#feature-umi-correction) describes
how to select a rule and check it in a run receipt.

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
