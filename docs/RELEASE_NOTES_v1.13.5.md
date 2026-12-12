# STAR Suite v1.13.5

This patch corrects feature-barcode counts and standalone Flex sample
reporting. It detects incomplete inputs and protects prior outputs on
reported write failures. Existing STAR genome indexes can be reused.

## When to reprocess

- **Feature barcodes.** Regenerate feature matrices from reads if you used
  short cell barcodes, particularly 12, 13 or 14 bases. Both feature counters
  now use the configured number of packed bytes for lookup. For a 12-base
  barcode, the first UMI byte could previously affect the cell lookup.
  External barcode labels retain the existing padding to whole bytes.
- **UMI counting.** Both feature counters could lose queued neighbors when
  a large connected UMI group caused the queue to grow. This could split
  a group into multiple counts. Rerun feature counting and dependent guide
  calls if affected. A final count matrix alone cannot tell you whether
  the queue grew. The correction preserves the existing neighbor and
  clique rules. It applies to feature counting, independently of ordinary
  STARsolo gene-expression UMI processing.
- **Multi-library runs.** Check CSV files with Windows line endings. A
  threshold or library identifier in the last column could be ignored.
  Rerun affected stages with the intended configuration.
- **Standalone Flex.** Recheck sample reports if a list was missing or
  blank, sample labels repeated, or the destination contained older
  matrices. Rerun filtering from the intact composite matrix into a fresh
  directory. A named sample with no matching cells now keeps its own
  zero-count row.
- **A375 sweep reports.** Regenerate comparisons that counted the Matrix
  Market dimensions or selected the wrong matrix. The sweep uses raw
  counts unless filtered barcodes were explicitly supplied.

## Input and output checks

- The guide caller expects one final UMI total per cell and feature. It
  rejects duplicate coordinates and out-of-range counts. GMM checks the
  row order when combining feature names with a separate type table.
  NB-EM handles small inputs with fewer cells than covariates.
- In standalone Flex, omit both sample options to discover all tags.
  Missing, unreadable and blank lists are errors. Repeated output names
  are rejected. The grouped tag-aware STAR workflow remains separate.
- The ordered CBQ encoder checks gzip completion and protects both input
  mates. SLAM dump assembly validates worker record counts before cleanup.
  In-place protein matrix conversion preserves the original on retries.
- Guide calls, standalone Flex results and protein or hash matrix exports
  stage related files and restore previous versions on detected installation
  errors. Existing destinations must be writable regular files on a filesystem
  that supports hard links. Wait for a successful exit before reading results.
  This protection does not cover concurrent writers or sudden termination.

## Source builds

Source archives no longer contain old builds of `demux_fastq` or
`demux_bam`. To build these compatibility tools from source, run
`make -C core/features/feature_barcodes all`.

Flex and feature tools now share more implementation files through
repository links. Preserve symbolic links when copying source trees. The
active multi-library implementation is `PfMulti`. External builds that
included the removed internal `CrMulti` headers should use `PfMulti`.
