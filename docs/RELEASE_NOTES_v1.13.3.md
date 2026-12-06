# STAR Suite v1.13.3

## Feature-barcode UMI counting

Earlier versions of `assignBarcodes` skipped the first base of each four-base
block when looking for UMIs one substitution apart. In a 10- or 12-base UMI,
these were positions 1, 5 and 9. In a 16-base UMI, position 13 was also
skipped. Reads carrying those substitutions could count as separate molecules.
When a group contained reads for competing features, splitting the group
could also change which feature received the count.

The standalone counter and STAR’s integrated feature counter now check every
UMI position. To update CRISPR, antibody or sample-tag results produced by those
counters, regenerate the feature matrices from the feature reads and rerun the
guide, protein or sample-tag analyses that used those matrices. Calling again
on an old matrix retains the old molecule counts. STARsolo gene expression,
PIP-seq RNA and Visium HD expression use separate counting code. Existing
gene-expression matrices and genome indexes can be reused.

Source users can build the standalone counter with `make feature-barcodes-tools`.
The source archive no longer includes the outdated compatibility executable
under `core/features/feature_barcodes/`.

## Verification

The paired-FASTQ regression checks all three possible substitutions at every
position of 9-, 10-, 11-, 12- and 16-base UMIs in both feature counters. It
also checks identical UMIs, two substitutions, transitive groups, competing
features and tied votes in the emitted matrices.
