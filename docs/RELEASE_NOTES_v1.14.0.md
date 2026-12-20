# STAR Suite v1.14.0

## Optional feature UMI correction

Use `--crAssignUmiDedup legacy` with STAR or `--umi_dedup legacy` with
`process_features/assignBarcodes`. The default remains `connected`.
The setting covers guide capture, antibody, multiplexing and custom
libraries, including the CAT-ATAC split-read guide layout. Each library
is processed independently. STARsolo gene expression, ATAC fragments,
precounted tables and downstream guide caller settings are unchanged.

Within one cell and feature, legacy moves a weaker UMI to a stronger
one a single substitution away. Features then compete on each corrected
cell–UMI pair. At default stringency the feature with the most reads wins
one molecule. A tie for first discards the group.

The [10x Feature Barcode description](https://www.10xgenomics.com/support/software/cell-ranger/7.2/analysis/running-pipelines/cr-feature-bc-analysis)
refers to [gene expression UMI counting](https://www.10xgenomics.com/support/software/cell-ranger/9.0/algorithms-overview/cr-gex-algorithm).
STAR Suite makes a single simultaneous pass using raw read depths and
leaves a UMI unchanged if several stronger neighbors tie for first.
These implementation choices cover cases the public description leaves
open. Agreement with particular software versions requires measurement.
See [the full rules](../core/features/process_features/README.md#umi-de-duplication).

## Exclusive counting fix

At stringency 1,000 or higher a second supported feature could cause
the first feature in reference order to receive a count. Both feature
counters now discard the entire shared group. The default setting of 1
was unaffected by this issue.

## Recipes and validation

The [feature mode guide](feature_barcodes.md#feature-umi-correction) lists
the STAR, standalone, Multiomics, shell and MCP settings. The bundled
catalog pins the 1.14.0 CAT-ATAC and DOGMA-HIV recipes. These accept
the combined harnesses in a Multiomics checkout. Existing benchmark
commands retain their default behavior when the mode is omitted.
The CR compatibility preset alone leaves connected components enabled.

## When to reprocess

Regenerate feature matrices from reads if you select legacy or previously
used stringency 1,000 or higher. Recompute dependent guide calls,
demultiplexing and downstream analyses. An existing matrix does not
contain per-UMI read support. Genome indexes can be reused.
