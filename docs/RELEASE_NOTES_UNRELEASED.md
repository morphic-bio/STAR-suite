# Unreleased changes since v1.14.1

### Optional read-weighted guide assignment

`--crAssignUmiDedup weighted` draws one guide per corrected cell barcode
and identical raw UMI, in proportion to read support. It includes ties
and keeps one-base UMI neighbors separate. `--crAssignUmiSeed` defaults to
0. Each weighted guide library records its seed and rule in the run receipt.
The default remains `connected` and the legacy rule is unchanged.

See [weighted guide assignment](feature_barcodes.md#weighted-guide-assignment)
for mixed libraries, standalone commands, C API and reproducibility.
