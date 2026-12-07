# STAR Suite v1.13.3

## Feature-barcode UMI counting

Earlier versions of `assignBarcodes` skipped the first base of each four-base
block when looking for UMIs one substitution apart. In a 10- or 12-base UMI,
these were positions 1, 5 and 9. In a 16-base UMI, position 13 was also
skipped. Reads carrying those substitutions could count as separate molecules.
When a group contained reads for competing features, splitting the group
could also change which feature received the count. With a minimum read count
per molecule, counts can also rise: two single-read UMIs one skipped base apart
each fell below the minimum and were not counted, and now form one counted
molecule. `star_feature_call` requires at least two reads per molecule unless
`--compat-perturb` is given; the standalone counter applies a minimum when
`--min_counts` is above 0.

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

## Bulk STAR-SLAM quantification

The default native and GRAND-SLAM-format tables now report uncertainty from the fitted new/old RNA mixture. Pipelines that compare fitted values across samples should use a single solver version throughout. The default conversion rate is still 0.05, external masks still discard overlapping fragments by default, and VCF masks still accept all eligible SNP allele types by default.

| Output | Change from v1.13.2 |
| --- | --- |
| Native `NTR` and `MAP` | Both report the posterior mode. With a uniform prior and zero informative trials the reported value is 0.5. |
| Native `Sigma` | Posterior standard deviation, conditional on the rates used. |
| GRAND-SLAM-format `Mean`, quantiles, `alpha`, `beta` | Posterior mean, 5th and 95th percentiles, and positive shapes of a moment-matched Beta approximation. The `MAP` column remains available for point-estimate comparisons. |
| GRAND-SLAM-format `min2` | Weighted number of reads with at least two conversions. |
| GRAND-SLAM-format `Double-Hits`, `Double-Hit Coverage`, `Length` | Unavailable fields contain the literal `NA`. Configure numeric table readers to recognize this missing value. |

## Bulk STAR-SLAM processing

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

## Verification

The paired-FASTQ regression checks all three possible substitutions at every
position of 9-, 10-, 11-, 12- and 16-base UMIs in both feature counters. It
also checks identical UMIs, two substitutions, transitive groups, competing
features and tied votes in the emitted matrices.

The bulk SLAM regression exercises stranded counting, calibration, SNP masks,
splice-junction replay and live versus requantified output.
