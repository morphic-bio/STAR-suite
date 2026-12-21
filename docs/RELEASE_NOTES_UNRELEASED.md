# Planned v1.15.0 (unreleased)

### Optional guide assignment by identical UMI

`--crAssignUmiDedup unique` counts one molecule for the guide with
the most reads at a corrected cell barcode and identical raw UMI.
Ties for first contribute nothing. Distinct UMIs stay separate even
when one base differs. This mode is deterministic and requires no seed.
The rule identifier is `identical_unique_max_v1`.

`--crAssignUmiDedup weighted` draws one guide per corrected cell barcode
and identical raw UMI, in proportion to read support. It includes ties
and keeps one-base UMI neighbors separate. `--crAssignUmiSeed` defaults to
0. Each weighted guide library records its seed and rule in the run receipt.
The default remains `connected` and the legacy rule is unchanged.
STAR warns when the feature assignment phase has no eligible guide reads.
Weighted extraction saves the seed in `stats.txt` and writes it as a
decimal string in protein JSON.

In `star_feature_call` without `--compat-perturb` and in the C API,
unique and weighted include single-read groups by default. Connected and legacy
retain their two-read minimum there. STAR, assignBarcodes and
`star_feature_call --compat-perturb` include single reads by default
in all four modes.

See [guide assignment](feature_barcodes.md#deterministic-guide-assignment)
for mixed libraries, standalone commands, C API and reproducibility.
