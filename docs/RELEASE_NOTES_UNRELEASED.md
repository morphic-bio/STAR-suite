# Unreleased changes since v1.13.2

## STAR-SLAM quantification outputs

The default native and GRAND-SLAM-format tables now report uncertainty from the fitted new/old RNA mixture. Pipelines that compare fitted values across samples should use a single solver version throughout. The default conversion rate is still 0.05, external masks still discard overlapping fragments by default, and VCF masks still accept all eligible SNP allele types by default.

| Output | Change from v1.13.2 |
| --- | --- |
| Native `NTR` and `MAP` | Both report the posterior mode. With a uniform prior and zero informative trials the reported value is 0.5. |
| Native `Sigma` | Posterior standard deviation, conditional on the rates used. |
| GRAND-SLAM-format `Mean`, quantiles, `alpha`, `beta` | Posterior mean, 5th and 95th percentiles, and positive shapes of a moment-matched Beta approximation. The `MAP` column remains available for point-estimate comparisons. |
| GRAND-SLAM-format `min2` | Weighted number of reads with at least two conversions. |
| GRAND-SLAM-format `Double-Hits`, `Double-Hit Coverage`, `Length` | Unavailable fields contain the literal `NA`. Configure numeric table readers to recognize this missing value. |

On the shallow Sense fixture, all 7,532 genes had identical read, conversion and trial counts. The count-binomial and transition tables were byte-identical. Among genes with trials, 1,342 MAP values changed by more than 0.000001, with a largest absolute change of 0.000309. The two genes without trials went from 0.1 to 0.5. Native Sigma and GRAND-SLAM-format Mean changed for every gene. The median absolute change in Mean was 0.242 on this fixture.

## STAR-SLAM changes affecting existing commands

- The default `--slamQcReport -` disables the optional comprehensive report. Supply a prefix to write its JSON and HTML files.
- Bulk Sense, Antisense and Unspecific count conversions on each assigned gene’s annotated strand. All three skip genes whose strand is unknown.
- With `--trimScope per-file --outFilterType BySJout`, junction filtering pools support across lanes and replays held reads with their original lane’s trims. This also applies during internal SNP discovery.
- With `--outFilterType BySJout`, the mask built from `--slamSnpMaskBuildFastqs` now counts the control reads that the junction filter holds for its second stage. Masks built from spliced controls can gain sites.
- Paired-end calibration with an external `--trimSource` requires its mate via `--trimSourceMate2`. Flat profiles yield zero inferred artifact trim and 3′ windows follow each read’s length.
- Trim detection and blank calibration leave out fragments that overlap genes on opposite strands under Unspecific, and reads that the strand filter removes in single-cell runs. Those reads no longer count toward `--autoTrimMaxReads`.
- `--slamSnpDetect 1` performs a sample-wide discovery alignment followed by quantification with the detected sites excluded from both conversions and trials. Allow for the extra input read and alignment. SNP depth and mismatch counters now support up to 4,294,967,295 observations per site.
- `--slamVbOverdisp 1` fits the beta-binomial mixture with posterior quadrature. This replaces the variational fit and changes the reported summaries.
- New binary dumps use version 3. The current requantifier can read versions 1 and 2. Regenerate old dumps from the alignments to resolve genes overlapping on opposite strands.
- Dump records carry the input lane of each read in every trim scope. Under `--trimScope first` the field was 0 for all lanes, so dumps of multi-lane runs differ from older ones there, and `slam_requant --trimScope per-file` now groups them by lane.
- Integrated SNP mask construction now applies the mapping quality, base quality and flank settings. Position-level external masking and sample-specific conversion rate estimation are opt-in. When an automatic rate is unidentifiable, fitted fields in both live and replay output contain `NA`, the dump stores the rate as −1, and `slam_requant` asks for `--convRate` when it replays such a dump without one.
- The debug gene and read tables record strand-filter drops for each gene the filter removes. These arise in single-cell runs whose `--soloStrand` admits genes that `--slamStrandness` rejects.

[SLAM options and output fields](../slam/docs/SLAM_seq.md) · [Dump format](../slam/docs/SLAM_DUMP_FORMAT.md)

## Split-pool RNA mode (experimental)

Runs that use none of the new options below give the same output as before.

- `--soloSplitseqMode FixedEdit2` matches each barcode round within two edits. Ties between equally close barcodes are resolved with Bayesian scores from exact barcode observations, then by exact counts in the first 1,000,000 read pairs; every tie is recorded in `Splitseq.ties.tsv`. `Fixed` is unchanged.
- `--soloSplitseqSampleMap` routes counted cells to samples by their round-1 well within one sublibrary. Each sample gets raw and filtered matrices under `samples/<name>/`, with its own EmptyDrops_CR call; the top-level filtered matrix is the union of the sample calls, and `Sample.stats.tsv` summarises each group. Requires `--soloSplitseqMode Fixed`.
- `--soloSplitseqTrimAdapter offset_length` and `--soloSplitseqTrimMinOverlap` trim read-through constructs from the cDNA read before the `clip*` steps, using the reverse complement of a region of the barcode read. Requires `--soloSplitseqMode Fixed`.
- `scripts/preflight_sample_multiplexing.py` reports whether known sample codes suggest a pooled input. It is advisory and is not run by STAR.

[Split-pool RNA mode](SPLITSEQ_RNA.md)

## PIP RNA mode (experimental)

Behaviour is unchanged. New tests cover gene assignment at the 50% exon and gene-end boundaries (`tests/test_pipseq_gene_assignment.py`, in the add-on contract) and automatic calibration on 20 complete barcodes of a public library (`pipseq-barcode-ipm`, a local module-suite row). [PIP RNA mode](PIPSEQ_RNA.md)

## Alignment

- `--alignExcludeRegions regions.bed` excludes genomic placements in the listed regions at run time, with the same index. It is off by default, and alignments without it are unchanged. Short-read genomic alignment only: Flex, chimeric detection, long-read builds and transformed indexes are rejected. [Runtime alignment exclusion](RUNTIME_ALIGNMENT_EXCLUSION.md)

## Trimming statistics

- With `--outFilterType BySJout`, reads held for the second mapping stage were counted twice in the trimming statistics of `Log.final.out` and of the trim QC report under `--trimCutadapt Yes`. They are now counted once. Alignments and counts do not change.
