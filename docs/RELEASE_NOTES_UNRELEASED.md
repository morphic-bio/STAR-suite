# Planned v1.15.0 (unreleased)

### Optional guide assignment by identical UMI

`--crAssignUmiDedup unique` counts one molecule for the guide with
the most reads at a corrected cell barcode and identical raw UMI.
Ties for first contribute nothing. Distinct UMIs stay separate even
when one base differs. This mode is deterministic and requires no seed.
The rule identifier is `identical_unique_max_v1`.

`--crAssignUmiDedup corroborated` uses each tied read leader's
outright wins on other qualifying UMIs in the same cell. A sole
supported leader wins. This changes counts only. The receipt records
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
STAR warns when the feature assignment phase has no eligible guide reads.
Weighted and quality extraction save the seed in `stats.txt` and write it as a
decimal string in protein JSON.

In `star_feature_call` without `--compat-perturb` and in the C API,
unique, corroborated, quality-drop, quality and weighted include single-read groups by default. Connected and legacy
retain their two-read minimum there. STAR, assignBarcodes and
`star_feature_call --compat-perturb` include single reads by default
in all seven modes.

See [guide assignment](feature_barcodes.md#deterministic-guide-assignment)
for mixed libraries, standalone commands, C API and reproducibility.

### Fitted guide presence

Enable `--crAssignSoftGuideMatrix 1`, `--soft_guide_matrix` or
`--soft-guide-matrix` to fit called cells separately in each guide
library. The [guide](feature_barcodes.md#fractional-guide-matrices)
covers the probability and exposure matrices in `filtered/soft/`,
the seed, iterations and small-library behaviour. In `star_feature_call`,
set `--source-namespace` and `--target-namespace` for an explicit
list of called cells with fitted extraction. Integer counts
and defaults are unchanged.

### Large feature libraries

- Feature UMI correction now clears and scans only features present in a group. Connected and legacy counting rules, trace order and output formats are unchanged.

### Read totals of feature libraries

`assignBarcodes.api_run.txt` and `pf_stats` now hold the total, matched and
unmatched reads of a library read from paired FASTQ files. These were 0 on
that path.

Matched reads are now the reads accepted at first pass plus those recovered
later by cell barcode rescue, on paired FASTQ, stream and direct range input.
Stream and direct range input reported first-pass matches only. Unmatched reads
are those with no feature. A read with a feature whose cell barcode is not
accepted is in neither number. The counts are unchanged.

### Licence files

The licence files name the copyright holders: Alexander Dobin for the original
STAR, and Ling-Hong Hung for the STAR Suite extensions, `process_features` and
`feature_barcodes`. The licence is still MIT.
