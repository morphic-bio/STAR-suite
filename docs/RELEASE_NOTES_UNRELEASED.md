# Unreleased changes since v1.14.0

## Optional feature-library cell barcode prior

`--crAssignBarcodePrior exact` counts exact whitelist observations before
feature and UMI filtering. `--crAssignBarcodePseudocount` controls support
added to every candidate. Both choices are independent of UMI grouping
and guide matching. Defaults remain `matched` and `1`. Selecting a new
prior or pseudocount can change counts and requires reprocessing reads.
Check `barcodePrior` and `barcodePseudocount` in the assignment receipt.
See [the formula, controls and standalone equivalents](feature_barcodes.md#cell-barcode-rescue).

## Optional anchor-first guide search

`--crAssignGuideAnchor exact` scans the read for complete reference
flanks, then ranks the adjacent guides by Hamming distance before barcode
rescue. This handles shifted guides without learning an offset and excludes
unanchored competitors. A tie between different best guides drops the read.
The receipt records `guideAnchorRule=anchor_first_hamming_v1`. Reprocess
guide reads to apply the option to a previous analysis. The default `auto`
preserves existing search behavior. Both choices work independently of
`--crAssignUmiDedup`. STAR records the effective guide setting per
library. See [scope, standalone tools and examples](feature_barcodes.md#guide-anchor-matching).

## Feature UMI correction for 1.14.1

**The optional legacy mode can change counts.** When one feature has
several equally supported UMI candidates in the same cell, STAR Suite
now chooses the lexicographically largest among the strongest candidates
(A < C < G < T). Candidates include the source and its one-substitution
neighbors. [v1.14.0](RELEASE_NOTES_v1.14.0.md) kept the source unless
one neighbor was uniquely strongest and stronger than the source.
Reads still move once, using the original depths. The subsequent
feature vote and the default connected counting rule are unchanged.

The fix applies to `--crAssignUmiDedup legacy` and `--umi_dedup legacy`
for read-based feature libraries. Reprocess legacy feature reads and
dependent calls to adopt it. To reproduce a v1.14.0 legacy measurement,
retain the v1.14.0 binary, mode and inputs. Existing matrices lack the
read support needed to reapply correction. Genome indexes can be reused.

STAR now records `umiDedupRule` in `assignBarcodes.api_run.txt`.
ADT output records `umi_dedup_rule` in `protein_quant_summary.json`.
The values are `legacy_one_hop_max_lex_v2` and `connected_v1`.
Both outputs retain the mode field. For older receipts without a rule,
verify the build revision. See [the evidence and limitations](FEATURE_UMI_TIEBREAKS.md).

Legacy correction reuses temporary storage across components. Repeated
counts on one raw table start with fresh traversal state in either mode.
