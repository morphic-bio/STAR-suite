# Planned v1.15.0 (unreleased)

### Optional guide assignment by identical UMI

`--crAssignUmiDedup unique` counts one molecule for the guide with
the most reads at a corrected cell barcode and identical raw UMI.
Ties for first contribute nothing. Distinct UMIs stay separate even
when one base differs. This mode is deterministic and requires no seed.
The rule identifier is `identical_unique_max_v1`.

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
STAR warns when the feature assignment phase has no eligible guide reads.
Weighted and quality extraction save the seed in `stats.txt` and write it as a
decimal string in protein JSON.

In `star_feature_call` without `--compat-perturb` and in the C API,
unique, quality-drop, quality and weighted include single-read groups by default. Connected and legacy
retain their two-read minimum there. STAR, assignBarcodes and
`star_feature_call --compat-perturb` include single reads by default
in all six modes.

See [guide assignment](feature_barcodes.md#deterministic-guide-assignment)
for mixed libraries, standalone commands, C API and reproducibility.

### Optional fractional guide matrices

`--crAssignSoftGuideMatrix 1` (`assignBarcodes --soft_guide_matrix`,
`star_feature_call --soft-guide-matrix`) adds a `soft/` directory beside
the raw and filtered guide matrices with the expected count, presence,
read support and UMI support of each guide in each cell. It is off by
default and leaves every other output unchanged. Presence is computed from
read shares (`identical_read_share_v1`). It is not a calibrated probability
and can be too high where many guides share UMIs. See
[fractional guide matrices](feature_barcodes.md#fractional-guide-matrices).
