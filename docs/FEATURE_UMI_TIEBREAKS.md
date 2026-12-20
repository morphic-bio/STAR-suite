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

Connected has the smallest whole-matrix distance on both STAR panels.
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
It cannot establish biological accuracy or the effect of enabling the
flag on a full run. The matrix table above uses the original STAR inputs.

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
