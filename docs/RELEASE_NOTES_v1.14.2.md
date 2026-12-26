# STAR Suite v1.14.2

## Fast RNA counting without an environment variable

`--soloInlineHashMode yes` counts RNA from hash tables in memory. Outside Flex,
earlier versions also needed `STAR_SOLO_NONFLEX_HASH_BRIDGE=1` in the
environment. Without it, v1.14.1 mapped every read and wrote no RNA matrix. An
RNA-only run still ended with exit code 0. A run with feature libraries or
Velocyto stopped with an error after mapping.

The option now works on its own, and STAR ignores the variable. Scripts that
set it need no change.

## Unsupported combinations stop before mapping

Outside Flex, `--soloInlineHashMode yes` needs:

- `--outSAMtype None`
- `--soloMultiMappers Unique`
- `--soloUMIfiltering MultiGeneUMI_CR` and `--soloUMIdedup 1MM_CR`
- a barcode list in `--soloCBwhitelist`, of up to 16,777,216 barcodes
- UMIs of up to 12 bases
- only `Gene`, `GeneFull`, `GeneFull_ExonOverIntron`, `GeneFull_Ex50pAS` and
  `Velocyto` in `--soloFeatures`

STAR now checks these at the start and names the option to change. Use
`--soloInlineHashMode no` for other combinations. With `--soloType
CB_UMI_Complex` the UMI length is known only from the reads, so that one check
comes after mapping.

## Results that need a rerun

In earlier versions, two combinations finished without a warning when the
variable was set:

- **UMIs longer than 12 bases.** Only the last 12 bases were compared, so
  molecules that differed only in the earlier bases were counted as one. Count
  these libraries again with `--soloInlineHashMode no`. 10x Chromium UMIs have
  10 or 12 bases and are not affected.
- **`SJ` or `VelocytoSimple` in `--soloFeatures`.** Their matrices were missing.
  The gene matrices from the same run are correct.

All other counts are unchanged from v1.14.1. Genome indexes can be reused.
