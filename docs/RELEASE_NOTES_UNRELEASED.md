# Unreleased changes since v1.13.3

## Split-pool RNA mode (experimental)

Runs that use none of the new options below give the same output as before.

- `--soloSplitseqMode FixedEdit2` matches each barcode round within two edits. Ties between equally close barcodes are resolved with Bayesian scores from exact barcode observations, then by exact counts in the first 1,000,000 read pairs; every tie is recorded in `Splitseq.ties.tsv`. `Fixed` is unchanged.
- `--soloSplitseqSampleMap` routes counted cells to samples by their round-1 well within one sublibrary. Each sample gets raw and filtered matrices under `samples/<name>/`, with its own EmptyDrops_CR call; the top-level filtered matrix is the union of the sample calls, and `Sample.stats.tsv` summarises each group. Requires `--soloSplitseqMode Fixed`.
- `--soloSplitseqTrimAdapter offset_length` and `--soloSplitseqTrimMinOverlap` trim read-through constructs from the cDNA read before the `clip*` steps, using the reverse complement of a region of the barcode read. Requires `--soloSplitseqMode Fixed`.
- `scripts/preflight_sample_multiplexing.py` reports whether known sample codes suggest a pooled input. It is advisory and is not run by STAR.
- `--soloSplitseqUMIhomopolymer keep` counts a UMI of one repeated base, such as `AAAAAAAAAA`, instead of rejecting it. Use it for CC-Perturb-seq. The default, `remove`, keeps the previous behaviour, and UMIs with a non-ACGT base are rejected either way. Works with `Fixed` and `FixedEdit2`.
- `scripts/count_splitseq_guides.py` counts Parse v3 CRISPR Detect guide libraries, separately from the RNA run, and calls guides for each cell. Build it with `make splitseq-guide-counts`. `--umi-family-policy` selects how UMIs one substitution apart are handled before the thresholds: `raw` (the default) keeps every UMI separate, `merge-2-plus-1` pairs a two-read UMI with one singleton, and `directional` merges UMIs by the UMI-tools directional rule. `--mex-dir` also writes the qualifying UMI counts as a matrix for `call_features`, whose dominance rule (`-m 3 -f 0 --min-ratio 2`, for example) assigns one guide per cell. [Parse CRISPR Detect guide libraries](SPLITSEQ_RNA.md#parse-crispr-detect-guide-libraries)

[Split-pool RNA mode](SPLITSEQ_RNA.md)

## PIP RNA mode (experimental)

- PIP runs with `GeneFull_Ex50pAS`, the feature of the `star_pipseq_rna` recipe, now count reads that run past the end of a gene, so their counts change. `--soloPipseqGeneEnd` decides what happens to a unique alignment that extends past the end of one gene, which `GeneFull_Ex50pAS` alone leaves without a gene. `Body20`, the new default, assigns it to that gene when at least 20% of the read is in the gene's body. `Exon50` requires at least 50% of the read in the gene's exons. Both require that no other gene overlaps the read and that the gene is on the read's strand. The two percentages are those of Illumina's documented read classes, and Illumina's pipeline counts both classes by default. `Reject` leaves the read without a gene and gives the same output as before. With another `--soloFeatures` the default does nothing, and `Body20` or `Exon50` given on the command line is an error. When a rule applies, `Pipseq.metrics.tsv` reports how many counted reads it assigned. The recipe offers the setting as `solo_pipseq_gene_end`. The PIP profile of the 100K regression golden is re-recorded for the new default.
- New tests cover gene assignment at the 50% exon and gene-end boundaries under each gene-end setting (`tests/test_pipseq_gene_assignment.py`, in the add-on contract), and automatic calibration on 20 complete barcodes of a public library (`pipseq-barcode-ipm`, a local module-suite row, which runs with `--soloPipseqGeneEnd Reject`, the rule its frozen expectations were computed with).
- `scripts/count_pipseq_guides.py` counts PIP-seq guide libraries apart from the RNA run. Build it with `make pipseq-guide-counts`. R1 goes through the RNA mode's barcode decoder, so a read's cell is the barcode the RNA run writes. Each panel row gives a target sequence in R2, or the read start, and the displacement to the spacer, in the published direct-capture reference format; a target and a spacer may each differ by one substitution. The count is reads per cell and guide, with the distinct binning-index values beside it. `--cells` restricts counting to the RNA run's cells, and `--mex-dir` writes a matrix for `call_features`. No public guide library from a current kit was found, so the counter is tested on generated reads only (`tests/test_pipseq_guide_counts.py`, run in the image build). [Guide libraries](PIPSEQ_RNA.md#guide-libraries)

[PIP RNA mode](PIPSEQ_RNA.md)

## Feature calling

- In dominance mode the `call_features` command also writes `feature_call_details.csv`: each cell's call, its top and second features counted over all features, their UMIs, the cell's total UMIs and the top/second ratio. The settings printout now includes `--min-ratio`. `feature_calls.csv`, the summary and the dominance calls made inside STAR are unchanged. [call_features](../core/features/process_features/README.md#call_features--feature-calling-tool)

## Alignment

- `--alignExcludeRegions regions.bed` excludes genomic placements in the listed regions at run time, with the same index. It is off by default, and alignments without it are unchanged. Short-read genomic alignment only: Flex, chimeric detection, long-read builds and transformed indexes are rejected. [Runtime alignment exclusion](RUNTIME_ALIGNMENT_EXCLUSION.md)

## Trimming statistics

- With `--outFilterType BySJout`, reads held for the second mapping stage were counted twice in the trimming statistics of `Log.final.out` and of the trim QC report under `--trimCutadapt Yes`. They are now counted once. Alignments and counts do not change.
