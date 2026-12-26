# Test Artifacts Tracking

This file tracks where **test outputs and artifacts** should live and what is
expected to be **untracked** in git. If you add a new smoke/regression test,
update this file with its output location.

## Hardening follow-up

`tests/test_hardening_inputs.py` uses generated FASTQ and MEX fixtures,
temporary links, sample lists and CLI outputs under `$TMPDIR/star-hardening-*`.
The harness also compiles the temporary rollback test from
`tests/test_output_batch.c` there. It removes the fixtures and binary on exit. Local clean build exports and review logs
are in `/tmp/star-recheck.*/`. Local review receipts are under
`tests/consistency_review_output_20261211/followup_20261212/repairs/`.
Keep those artifacts untracked.

## Rounds B and C

Local control builds, exported source trees, compiler logs, sanitizer traces
and synthetic byte comparisons live under `/tmp/round-bc.*/`. The SLAM/CBQ,
PfMulti parser, helper and sweep tests use disposable directories under
`$TMPDIR` or `/tmp`. The Flex caller comparison uses a fresh `tag-aware/`
directory there with generated matrices, call lists and candidate ledgers.
The EmptyDrops programs build under `tests/emptydrops/` and the standalone
caller under `core/features/libscrna/bin/`. Keep these outputs untracked.

## v1.13.4 reliability checks

The feature rescue, guide publication, FASTQ split and SLAM/CBQ checks
use temporary directories under `$TMPDIR` or `/tmp`. The feature build
contract creates a temporary failing executable under the exported
`core/features/process_features/tests/` and removes it. Executor tests use
the pytest temporary root. The saved feature regression writes to
`core/features/process_features/tests/fixtures/assignbarcodes_baseline/actual/`.
Local build exports, sanitizer results and test logs are under
`/tmp/star-consistency.*/`. Keep all of these outputs untracked.

## BAM sorter integrity checks

`make -C core/legacy/source test_SamtoolsSorter` builds the ignored
`core/legacy/test/test_samtools_sorter` executable and uses a temporary
`/tmp/samtools_sorter_test_XXXXXX/` directory. The dual-output regression
uses `$TMPDIR/star-bam-dual-*/` for synthetic FASTQs, the reference and BAMs.
Both tests clean up after success. CI retains the samtools comparison summary
and logs under `host-api/bam-parity/` in the `partial-build-host-api` artifact.

Local review fixtures and validation receipts for the BAM and TranscriptVB
repairs live in the ignored `tests/module_review_output_20261211/` directory.

## Module consistency review (2026-12-11)

The [review and refactor plan](../docs/REVIEW_MODULE_CONSISTENCY_20261211.md)
uses synthetic fixtures. Probe sources, build observations, logs and checksums
are in the ignored `tests/consistency_review_output_20261211/` directory on
Pikachu. The `repairs/` subdirectory holds the local CI summaries and the
supplemental Y/noY routing diagnostics. The isolated build and disposable inputs used `/tmp/star-consistency.*/`.

## Output integrity regressions

`tests/test_bam_finalization.py` and `tests/test_output_integrity.py` use
`$TMPDIR/star-bam-final-*/` and `$TMPDIR/star-output-integrity-*/` respectively.
Both remove their synthetic inputs and outputs on exit. The Make target
`mex-integrity-harness` builds the ignored
`core/legacy/source/mex_integrity_harness` executable.

`tests/test_feature_mex.py` and `tests/test_ocm_mex.py` remove their generated
fixtures and outputs from `$TMPDIR/star-feature-mex-*/` and
`$TMPDIR/star-ocm-mex-*/` on exit. The builds produce ignored executables
`core/features/process_features/tests/mex_reader_harness`,
`core/features/process_features/tests/test_feature_packed` and
`core/legacy/source/ocm_multi_unit_tests`. Separate baseline comparisons
with `tests/run_ocm_direct_counts_regression.py` keep the fixtures, per-run
completion records and `PARITY.json` in the requested `--output` directory.
The local v1.13.4 comparison used `/tmp/round-a.*/parity-labels/` and saved
controls from `/tmp/round-a.*/parity/`.

## RNA counting with --soloInlineHashMode yes

`tests/test_inline_hash_mode.py` builds a tiny genome and synthetic reads
under `$TMPDIR/star-inline-hash-*` and removes them on exit. Use `--outdir`
to keep them.

## Feature UMI neighbor regression

`tests/test_feature_umi_modes.py` builds a tiny genome and five synthetic
libraries under `$TMPDIR/star-feature-umi-*` and removes them on exit.
The fixture checks guide patterns with connected and legacy correction,
unique-maximum votes and seeded draws on both guide layouts, and
effective modes on other libraries. Standalone UMI tests also check
tie handling and reversed read and panel order in `$TMPDIR/star_feature_umi_neighbors_*`.
These temporary fixtures are removed at exit.
Local build and validation logs for weighted assignment are under
`/tmp/star-weighted-20261220/`. Local
build and validation logs for the optional anchor check are under
`/tmp/star-guide-anchor.*/`.
The standalone full-depth comparisons on Pikachu are under
`~/guide-anchor-20261220-61b14c4/` (original and diagnostic replays)
and `~/guide-anchor-20261220-16f30e7/` (anchor-first search, including
the A375 barcode candidate limit diagnostic).
The standalone barcode-prior regression creates and removes
`$TMPDIR/pf-barcode-prior-*`. Local guide extraction and call comparisons
are under `~/guide-review-20261220/` (initial build and position and
threshold diagnostics) and `~/guide-review-20261220-strict/` (equal-quality
boundary fix, build logs, control comparisons and fixed-panel results).
The local 1.14.0 build and test logs are under `/tmp/star-suite-1140-<uid>/`.

`test_umi_neighbors.py` writes synthetic FASTQs and feature matrices under
`$TMPDIR/star_feature_umi_neighbors_*` (normally `/tmp`) and removes them on exit.

## Parse v3 guide counting

`tests/test_splitseq_guide_counts.py` writes synthetic paired FASTQs, a guide panel,
round lists, overlap definitions and count tables in a system temporary directory.
The test removes these files on exit. The full GSE330222 count tables for the two
sublibraries are under `/mnt/pikachu/k562-parse-guides-20261204/default_policy_01/`.
The CC day-0 count tables (IGVFDS5257JGQO) are under
`/mnt/pikachu/cc-guide-validation-20261204/k562_policy_day0_01/`.
The fixed-position and matched anchored runs on the same six CC libraries
are under `/mnt/pikachu/cc-guide-validation-20261204/fixed_position_day0_01/`.
The matched ±1 and ±2 guide-position comparisons are under
`/mnt/pikachu/cc-guide-validation-20261204/offset_tolerance_01/`.
The GSE320250 replicate-2 r01 study-threshold run and per-call read evidence
are under `/mnt/pikachu/parse-guide-hspc-gse320250/r01_missed_01/`.
The overlapping-guide audit with read identifiers and raw UMI family tables is
under `/mnt/pikachu/parse-guide-hspc-gse320250/r01_overlap_molecules_01/`.
The r01 and held-out r02 fixed-position comparisons and production guide
counts are under `/mnt/pikachu/parse-guide-hspc-gse320250/overlap_policy_01/`.
The check that the default command still reproduces the GSE330222 tables, with
the `directional` UMI policy run on the same inputs, is under
`/mnt/pikachu/k562-parse-guides-20261204/directional_counter_check_01/`.

## Bulk SLAM regression fixtures

`tests/slam/test_bulk_slam.py` writes synthetic FASTQs, an index, masks, count tables, QC and optional Valgrind logs to the fresh directory supplied on the command line. The regression wrapper stores these files under `$OUT_ROOT/bulk`. Without `OUT_ROOT` the test works in a scratch `star-slam-bulk.*` directory under the system temporary directory, removes it after a pass and keeps it after a failure. Passing `--deep` also writes the 140,000-read SNP pileup and mask-caller regressions under `deep/` in that directory. `tests/slam/check_grandr_posterior.R` reads those tables for independent integration and grandR checks.

## Batch BAM file handles and SLAM per-file regressions (2026-11-21)

- `tests/batch_bam_handles_regression.py` compares a baseline and a candidate
  STAR on single, merged and batch runs and records peak open files.
- `tests/slam_per_file_tmp_regression.py` compares SLAM `--trimScope per-file`
  outputs with a first-file-scope reference.
- Both write only to the fresh directory passed as `--out`. Use `/tmp/` or
  `tests/*_output*/`, and keep the outputs out of git.

## Local split-pool multiplex inspection (2026-11-21)

- `/mnt/pikachu/parse-multiplex-prototype-20261121/` holds bounded public IGVF
  FASTQ prefixes, paired 50K-read Parse RNA/guide fixtures, a freshly compiled
  standalone STAR split-pool decoder probe and read-level diagnostic outputs.
- The CC sample-routing assessment uses first-10K barcode-read heads from
  sample-demultiplexed files; the Parse survey uses first-10K heads from 14
  RNA sublibraries. Prefix files ending `.fastq.gz.prefix` are intentionally
  incomplete gzip streams. Complete source files were not MD5-verified.
- Keep these files untracked. Dataset-specific scripts and execution receipts
  are retained in private provenance. This is a barcode/layout assessment,
  not a timing benchmark, gene-count comparison or cell-calling validation.
- The `*_warning_fixture/` directories hold bounded single-sample CC heads
  and round-robin recombinations used to assess the sample-code preflight.
  `tests/test_preflight_sample_multiplexing.py` creates its generated FASTQs
  and maps in automatically removed temporary directories.

## Public PIPseq v3 input download (2026-11-13)

- Dataset: PRJNA1170298 / SRR30911721, wild-type mouse brain single-cell
  RNA-seq using PIPseq T20 v3.0.
- Location: `/storage/pipseq_v3/PRJNA1170298/SRR30911721/`.
- `fastq/` holds the paired ENA FASTQs (25.45 GB compressed); incomplete
  transfers use `.part` names. `barcodes/` holds the four Teichlab v3 tier
  allowlists (96 sequences each, lengths 8/6/6/8).
- `manifest.json` and `metadata/` retain source URLs, ENA metadata/MD5 values
  and barcode SHA256 values. `download_fastqs.py`, `logs/`, and
  `download_status.json` retain transfer execution and status.
- `DOWNLOAD_COMPLETE.json` is written only after both FASTQs pass size and
  ENA MD5 verification. Barcode matching against the reads is not yet validated.
- Keep downloaded data and transfer artifacts outside git. This acquisition
  does not run STAR or any analysis pipeline.

## Public PIPseq v5 layout prefixes (2026-11-14)

- Dataset: GSE291758 / GSM8841894, PIPseq V PBMC RNA-seq.
- Location: `/storage/pipseq_v5/GSE291758/layout_prefixes/20261114T151005Z/`.
- Contains the first 1 MiB of compressed SRR32666640 R1/R2 and SRR32666639 R1,
  plus the first 10,000 complete FASTQ records extracted from each prefix.
- Files ending `.fastq.gz.prefix` are intentionally incomplete gzip streams;
  use the extracted `.first10000.fastq` files for the bounded fixture.
- Complete archive files were not downloaded or MD5-verified. Data and
  generated files remain untracked; this is not an alignment benchmark.

## v1.13.0 release validation (2026-11-17)

- Output root: `/storage/cc_pip_native_real_validation/20261117T160000Z_release_v1.13.0/`,
  one folder per step (`core_unit_tests_*`, `module_suite_*`,
  `emptydrops_parity_*`, `server_tests_*`, `splitseq_full_*`, `pipseq_full_*`
  and their `*_compare_*` folders, `splitseq_recall_*`, `container_build_*`,
  `container_tier_a_*`, `suite_cbq_*`, `flex_half_probe_control_v1122_*`,
  `partial_builds_*`), each with its command, logs and exit status;
  `bin/` holds the binary that was tested (built from commit `ba470a1`).
- The full-depth runs read the public libraries listed in the next two
  sections and are compared with the runs named there. Only matrices are
  written; no BAM.
- Some manifest rows write under `/tmp` (`/tmp/slam_*`,
  `/tmp/pf_dynamic_permit_100k_*`, `/tmp/star_cellbender_cuda_*`).

## 100K fixtures of the STAR-perturb add-on regression (2026-11-18)

- `/storage/downsampled_100K/splitseq_gse352893/` and
  `/storage/downsampled_100K/pipseq_gse295097/`: the first 100,000 read pairs
  of SRR41469160 (GSE352893) and of SRR33231853 (GSE295097), written by
  `tests/setup_perturb_addons_100k_fixture.py` as `cDNA.fastq.gz` and
  `barcode.fastq.gz` with a `manifest.json` that holds their SHA256
  (source files: the next two sections). About 9 MB and 8 MB; untracked.
- `tests/run_perturb_addons_100k_regression.sh` reads them with
  `/storage/autoindex_110_44/bulk_index` and the packaged lists and compares
  with `tests/fixtures/perturb_addons_100k_golden.json` (recorded with a build
  of the v1.13.0 source, 8 threads). Outputs go to `OUT_ROOT`, by default a
  fresh `/tmp/star-perturb-addons-100k-*`.

## PIP automatic IPM on 20 full-depth barcodes (2026-11-18)

The local manifest case `perturb-addons/pipseq-barcode-ipm` uses
`/storage/pipseq_v5/GSE295097/ipm_fixture_20cb_v1/` (`PIPSEQ_IPM_FIXTURE`).
It contains 389,865 read pairs and `expected.tsv` for ranks 2,001–2,020 of SRR33231853
by descending assigned reads, with barcode sequence breaking ties. The expected
cell/gene rows come from the full-depth ledger before fixture execution. Counts
were recalculated using the subset's IPM. Of 43,151 groups, 918 would change
if IPM were fixed at one.

The case checks the paired FASTQs, expected rows, packaged lists and PIP-specific
index against `tests/fixtures/pipseq_ipm_golden.json`. The index defaults to
`/storage/references_public/pipseq_gencode_v44/index` (`PIPSEQ_IPM_GENOME`).
Run `tests/run_production_module_regression_suite.sh --run --case pipseq-barcode-ipm`
or `tests/run_pipseq_ipm_regression.sh`. The standalone runner writes the STAR
output, exact argv, verification report and `PASS` in a fresh `OUT_ROOT`
or `/tmp/star-pipseq-ipm-*`.

## Contract tests of the STAR-perturb add-ons and of cell filtering (2026-11-17)

- `tests/run_perturb_addons_contract.sh` (split-pool and PIP RNA modes, their
  list and reference tools) and `tests/run_solo_cell_filtering_contract.sh`
  (`--runMode soloCellFiltering`, `TopCells`) generate their inputs and write
  to `OUT_ROOT`, by default a fresh
  `/tmp/star_suite_perturb_addons_contract_<UTC>_<pid>/` or
  `/tmp/star_suite_solo_cell_filtering_contract_<UTC>_<pid>/`. Both are rows of
  `tests/production_module_regression_manifest.tsv` and Tier A container
  smokes. The recipe tests
  (`mcp_server/tests/test_star_splitseq_pipseq_recipes.py`) write under
  pytest's temporary directory.
- The PIP gene-assignment regression writes its generated genome, paired FASTQs,
  per-case logs, ledgers and matrices under `OUT_ROOT/pipseq_gene_assignment/`
  in the add-on contract, or the explicit `--out` for a standalone run.
- `make -C core/legacy/source test_SplitSeq` writes its small allowlists to
  `core/legacy/test/test_splitseq_work/` (untracked).

## Split-pool v3 lists and the GSE352893 check (2026-11-16, 2026-11-17)

- Bundled lists: `share/star-suite/barcode_lists/splitseq_v3/` (source files of
  the kallisto-bustools documentation, `pachterlab/kb_docs` commit
  `a4a4d985a4491264e02aa29807dff06f31e09fec`, BSD-2-Clause; generated lists;
  `PROVENANCE.md` with checksums). Bundled PIP tier lists:
  `share/star-suite/barcode_lists/pipseq_readderived/` (the lists of the next
  section).
- Reads: GEO GSE352893 / GSM10165610, run SRR41469160, fetched from SRA with
  `prefetch` and written with `fasterq-dump --split-files --include-technical`:
  `/storage/cc_perturb_seq/GSE352893/acquire_SRR41469160_20261116T190530Z/`
  (`fastq/SRR41469160_1.fastq.gz`, cDNA read, 64 bases, SHA256 prefix
  `5391c97b`; `fastq/SRR41469160_2.fastq.gz`, barcode read, 58 bases, SHA256
  prefix `069ae022`; 97,458,666 pairs; full checksums in `MANIFEST.tsv`).
- Deposited matrix: `/storage/benchmark_candidates_20261114/GSE352893/processed/GSE352893_iPSC_K562_mixed_integrated.h5mu`
  (16,818 cells; its `uns/provenance_json` states the count limits applied).
- Full-depth run of `--soloSplitseqMode Fixed` (branch build `f5ff7e2`,
  index `/storage/autoindex_110_44/bulk_index`):
  `/storage/cc_perturb_seq/GSE352893/star_full_20261116T214013Z/`; comparison
  with the deposited matrix: `compare_published_v2_20261116T214844Z/`; reads
  without linkers and their alignments: `linker_groups_2m_*`, `map_*`,
  `linker_alignments_*` in the same directory.
- Heads of other public libraries (first 8,000,000 bytes of each barcode-read
  file from the ENA mirror) and their decode shares:
  `/storage/cc_perturb_seq/parse_v3_public_peeks/`.
- Keep read files and deposited files untracked.

## Public HAP1 and K562 SPLiT-seq comparisons (2026-11-25)

- `/mnt/pikachu/cc-count-discrepancy-20261122/20261125T082901Z_parse_external_validation/`
  contains the GSE296244 HAP1 inputs, the 16-million-pair GSE330222 K562
  subset, the deposited count matrices and the paired STAR outputs.

## Newer PIP barcode tier lists (2026-11-14, revised 2026-11-15)

- The four tier lists used for the PIP checks are derived from public reads
  alone with `scripts/make_pipseq_tier_lists.py`: the 96 most frequent
  sequences at each tier position in the first 500,000 barcode reads of
  GSE291758 / SRR32666640, among reads in which the three constant linkers
  match exactly at one phase. No reference list enters the derivation.
- Location: `/storage/cc_pip_native_real_validation/20261115T110445Z_pip_tiers_and_dragen_comparison/tiers_from_reads_500k_*/`
  (`readderived_tier{1..4}.tsv`, per-tier read counts and `summary.json`).
- Cross-check only: `/storage/pipseq_v5/GSE333448/dragen446_barcode_reference/20261114T152447Z/`
  holds five public GEO `barcodes.tsv.gz` files (GSM9890436–GSM9890440, whose
  sample metadata identifies DRAGEN 4.4.6 processing). The tier sequences in
  those cell labels are the same 96 per tier. Barcode-label files only; no
  FASTQs, BAMs or count matrices were downloaded for this. Keep deposited
  files untracked.

## Public PIPseq library with a deposited matrix: GSE295097 (2026-11-15)

- Dataset: GSE295097 / GSM8942285 (organoid_Ctrl), BioProject PRJNA1253453,
  run SRR33231853: 180,144,123 read pairs, 45 + 151 bases.
- Location: `/storage/pipseq_v5/GSE295097/`.
  - `fastq/SRR33231853_{1,2}.fastq.gz` from
    `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR332/053/SRR33231853/`, retrieved
    2026-11-15; 4,364,631,954 and 13,291,753,035 bytes; MD5
    `e1bdfdc610ce24e27a983c693c2da284` and `18204177b5027e4a74faf5a91c4cd782`,
    as listed by ENA, verified. `DOWNLOAD_COMPLETE.json` is written after both
    pass.
  - `published/`: `<sample>.scRNA.filtered.{barcodes,features,matrix}` files of
    the three GEO samples (GSM8942285–GSM8942287) from
    `https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8942nnn/<GSM>/suppl/`,
    retrieved 2026-11-15. Control sample MD5: barcodes
    `3267f0427e1fd62701b577143a34c748`, features
    `2a092f56bfe0daf71922079bf90527c5`, matrix
    `4b10197d01a81f62fed3bd56cb942dba`.
- What is recorded about how the deposited matrices were made: the GEO sample
  records name PIPseeker 3.3.3; the methods of the publication (PMC13529364)
  name DRAGEN on BaseSpace; the file names follow the published DRAGEN
  documentation; the cell labels are 28 bases, four tier sequences; the 40,429
  features are exactly the GENCODE v44 genes that are not pseudogenes or small
  RNAs. No software version is stated. Only filtered matrices are deposited;
  SRA holds FASTQ files and no alignments.
- `/storage/references_public/gencode_v44/gencode.v44.primary_assembly.annotation.gtf.gz`
  from `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/`,
  MD5 `b182a9f3b134b9cc2da566a2b1692557` (matches `MD5SUMS`). Used to classify
  genes, not for alignment.
- Run outputs: `/storage/cc_pip_native_real_validation/20261115T110445Z_pip_tiers_and_dragen_comparison/`
  (first full-depth run, comparison) and
  `/storage/cc_pip_native_real_validation/20261115T142139Z_branch_changes_and_read_trace/`
  (identity checks of the changed binary, full-depth runs with the mode's own
  trimming, the tagged BAM, the read trace, and the master-against-branch
  regression runs `regress_*`). Results are summarised in
  `docs/PIPSEQ_RNA.md`. Removed on 2026-11-15 to free disk space, with their
  commands, logs and receipts kept in place: the tagged BAM
  (`ctrl_full_guide_ex50pas_bam_*/Aligned.out.bam`, 23.4 GB, about 22 minutes
  to regenerate) and the cutadapt-trimmed reads of the first full-depth run
  (`ctrl_full_trim_tso_*`, `ctrl_full_trim_polya_*`, 38.8 GB).
  Dataset-specific scripts, commands and receipts are in
  the private provenance repository under the host's provenance policy.
- What is documented about the annotation (pages retrieved 2026-11-15): the
  DRAGEN Single Cell RNA app guide
  (`https://help.multiomics.illumina.com/dragen-single-cell-rna/run-set-up-in-bssh/manual-launch`)
  gives GENCODE v44 as the default GTF of the built-in hg38 references and
  says that with this kit the pseudogene, shortRNA and rRNA biotypes are
  ignored; the DRAGEN product files page
  (`https://support.illumina.com/sequencing/sequencing_software/dragen-bio-it-platform/product_files.html`)
  describes the annotation files as the comprehensive GENCODE annotation on
  the reference chromosomes only. No annotation file was taken from Illumina.
- `/storage/references_public/gencode_v44/gencode.v44.annotation.gtf.gz` from
  the same GENCODE release directory, MD5 `ee330cfe6d0654ba9b9cf434d5c1bfb1`
  (matches `MD5SUMS`), 62,700 genes. Dropping the three classes as
  `scripts/make_pipseq_reference_gtf.py --drop pseudogene,shortRNA,rRNA` does
  leaves 40,429 genes, identical with version suffixes to the deposited
  feature list.
- PIP reference: `/storage/references_public/pipseq_gencode_v44/`. `genes.gtf`
  is the tool's default output for that file (also without read-through
  genes; 39,523 genes; SHA256
  `257ab732d8395ab28b052c6fef5c5b954785b13a6692f883bd6926b321753c53`),
  `report.json` its report, `index/` the STAR index (28 GB) built with the
  branch binary at `008b981`, `--sjdbOverhang 100`, on the GRCh38
  primary-assembly sequence already used for the other indexes
  (`/storage/autoindex_110_44/bulk_index/cellranger_ref/genome.fa`).
  `README.md` there repeats the commands.
- Gene-list runs of 2026-11-15:
  `/storage/cc_pip_native_real_validation/20261115T204650Z_annotation_documentation/`
  (`ctrl_full_doclist_*` on the documented list, `ctrl_full_pipref_*` on the
  reference, `gene_list_change_effect_three_lists_*` the side-by-side table).
  The index of the documented list is in `index_documented_gene_list_*/index`
  there (28 GB) and is not needed again.
- Molecule-counting check of 2026-11-16:
  `/storage/cc_pip_native_real_validation/20261116T095954Z_transcript_counting_recipe/`.
  - `ctrl_full_pipref_ex50pas_bam_*`: the `GeneFull_Ex50pAS` run on the
    reference repeated with an unsorted BAM (`NH HI AS nM CR CB UR GX GN sF`,
    22 GB, 19 minutes, same binary). Its ledger and matrix are byte-identical
    to `ctrl_full_pipref_genefull_ex50pas_*` of 2026-11-15
    (`bam_run_equals_previous_run_*`).
  - `fragments_from_bam_*`: the 122,362,778 counted reads of every barcode,
    collapsed to 56,557,444 rows of cell, gene, BI, strand, contig, 5' base,
    leftmost base and read count (four `.npy` files, 1.3 GB, with
    `barcodes.txt` and `contigs.txt`). Any other counting rule can be tried on
    this table without aligning again.
  - `recount_recipe_*`: the documented recipe recomputed from that table and
    compared with the mode's ledger (19,731,758 groups, all equal), the
    points the documentation leaves open, and the comparison with the
    deposited matrix. `entry_presence_*` and `above_ten_bins_vs_published_*`
    are the same comparison from the ledger alone.
  - Documentation read for the recipe, retrieved 2026-11-16: the transcript
    counting sections of the DRAGEN 4.4, 4.5 and 4.6 guides
    (`https://help.dragen.illumina.com/dragen-v4.6/product-guides/dragen-v4.6/dragen-single-cell-pipeline/dragen-scrna-illumina`
    and the 4.5 and 4.4 pages), identical in the three versions, with the
    worked example of their figure. The preprint they cite (bioRxiv
    10.1101/2024.10.04.616561) describes an earlier counting method with an
    integer correction factor; it was read and not used.
- Keep all of this untracked.

## Spatial decoder hot-path equivalence (2026-10-26)

- `make -C core/legacy/source test_SpatialR1DecoderHotpaths` builds
  `core/legacy/test/test_spatial_decoder_hotpaths` and prints its deterministic
  case counts. Keep the executable and captured logs untracked.
- It compares likelihood bits with the original recurrence, edit distances
  with an independent scalar oracle, and target-scan hit order/distances
  including cache reuse. It creates no scientific output matrices.
- Performance investigation builds, failed attempts, logs and full-slide
  identity manifests remain under `/mnt/pikachu/star-spatial/runs/20261026_perf_*`
  and `/mnt/lhhung/20261026_perf_*` on xenium24; do not commit those artifacts.

## OrdMag stream and SLAM QC patch regressions (2026-10-16)

- `tests/emptydrops/test_ordmag_parallel` prints its result and creates no data
  files. It checks explicit 1/2/4/16/32 workers and automatic selection with
  `OMP_NUM_THREADS` set and unset, on both estimated and supplied recovery.
- `tests/run_slam_qc_worker_lengths.sh` writes constructed inputs, an index,
  commands and QC outputs under a fresh `OUT_BASE` or
  `/tmp/slam-qc-worker-lengths.*`. Keep its outputs untracked.
- Release-gate and DMSO1 count-change records stay in the external validation
  bundle; no original result directory is overwritten.

## Feature module namespace and context tests (2026-10-14)

- `test_filtered_barcode_namespace` creates a temporary whitelist with the
  prefix `/tmp/pf-filtered-namespace-` and removes it on success.
- `test_pf_api_context_isolation` creates feature tables and a whitelist in
  `/tmp/pf-context-isolation-*` and removes the directory on success.
- Test executables and captured output remain untracked.

## Host API 1.10 Release Gates (2026-09-28)

- Local rc1 source handoff:
  `/mnt/pikachu/star_suite_v1100_gates_20260928/releases/v1.10.0-rc1/`.
  `LOCAL_RC.json` pins tag/commit/tree and gate evidence; source archive and
  `SHA256SUMS` remain untracked. This is not a binary release or publication.
- September 29 follow-up: `acceptance_20260928/` under the gate root holds
  the fresh container build, SLAM repeats, seeded H5AD comparisons, repaired
  UCSF fixture, host-API/Tier A checks and TranscriptVB repeatability controls.
  One-off command drivers are in the root's `tools/`. See
  `docs/VALIDATION_STAR_1_10_0_20260929.md` and `VALIDATION_STATUS_v3.json`
  for current G-S1/G-S2/G-S3 acceptance. Original failures and superseded
  diagnostic reports remain.
- `tests/host_api/compare_h5ad_values.py` writes a new `--report` JSON and
  refuses overwrites. Its unit tests use automatically removed temporary
  HDF5 files. `tests/slam/compare_sam_records.py` prints a read-only comparison
  report; its unit tests use in-memory byte strings.
- Local gate binaries, captured outputs, status tables, and comparisons belong
  under `/mnt/pikachu/star_suite_v1100_gates_20260928/`, not in git. The initial
  session scratch location is recorded in the 1.10 host-API handoff.
- `tests/host_api/audit_gate_batch.py` reads an existing G-S1 batch and writes
  an optional, new JSON report via `--report`. It never runs a workload and
  refuses to overwrite a report. Passing this execution audit is not a claim
  of output parity or passing performance gates.
- `tests/host_api/test_audit_gate_batch.py` uses temporary
  `/tmp/star-host-gate-audit-*` fixtures, removed automatically.
- The follow-up tools and outputs remain under the same artifact root:
  `followup_20260928/` preserves saved-telemetry validation, historical Flex
  replay builds, and the explicit-legacy-caller E2E runs. Original gate
  results are not overwritten or retrospectively relabeled as passing.
- `tests/test_pf_dynamic_permit_validation.py` uses temporary
  `/tmp/pf_permit_validation_*` fixtures, removed automatically, without STAR.
- `tests/test_inline_cb_velocyto.py` writes its synthetic reference, FASTQs,
  commands, and counts to `--outdir` or `/tmp/star-inline-velo-*`. For the
  storage-fix investigation, see `ocm_storage_before*` and
  `ocm_storage_fix_validation/` under the gate artifact root. The initial
  control fixture needed CR multimapper rescue for transcript annotations
  and a filtered-barcode source; that failed setup is preserved separately.
- `ocm_storage_fix_validation/` also retains `STAR.tested`, the completed CBQ
  and FASTQ outputs, the ordinary-GEX control and the original wrapper's
  stale Y-removal rejection failure. Read-only `--validate-yremove-plan`
  checks the saved preparation scripts without overwriting or running STAR.
  Individual validation outcomes are recorded in the 1.10 host-API handoff.

## Source Build Regressions (2026-09-27)

- `tests/test_htslib_build_discovery.py`: temporary `star-htslib-build-test-*`
  fixtures, removed automatically.
- `tests/test_scrna_gex_counts.py`: synthetic reference, gzip pairs, MEX outputs,
  and logs in `/tmp/star-scrna-gex-counts-*` or explicit `--outdir`.
- `tests/run_solo_smoke.sh`: synthetic reference, three-read/two-molecule MEX,
  sorted BAM, and logs in `tests/solo_smoke/` or fresh `SOLO_SMOKE_OUTDIR`.
- `tests/run_partial_make_regression.sh`: fresh `/tmp/star-partial-make.*` (or
  explicit `OUT_ROOT`), with source exports, per-target build logs/binaries, and
  `summary.tsv`. Keep all generated files untracked. CI uploads logs only.
- Local missing-header reproduction, clean build checks, and v1.9.5 binary/
  `.deb` installation checks: `/tmp/star-htslib-build-20260927/`.
- Plain scRNA-seq 100K paired PBMC fixture:
  `/storage/downsampled_100K/pbmc10k_gex/` (FASTQs and source/checksum manifest).
  `tests/run_scrna_gex_100k_regression.sh` writes to a fresh
  `/tmp/star-scrna-gex-100k-*` or `OUT_ROOT`; raw/filtered MEX, BAM, commands, and
  `report.json` stay untracked. Only the small reviewed golden summaries belong
  in `tests/fixtures/`. Initial validation is under the build-regression root
  above, in `gex100k-*` directories.

## Canonical locations

1) **Run logs + reports (parameter smoke suite)**
   - Location: `plans/artifacts/parms_tests_YYYYMMDD/`
   - Generated by: `tests/run_parms_tests.sh`
   - Contents: `report.md`, per-test logs under `logs/`
   - Status: untracked (plans/ is gitignored except specific plans)

2) **Smoke / integration test outputs under tests/**
   - Convention: write outputs into a subdir ending in `_output` or `_output_*`
   - Examples (already gitignored):
     - `tests/flex_inline_test_output/`
     - `tests/flex_cbub_validation_output/`
     - `tests/*_output*/`
   - Status: untracked

3) **Temporary scratch paths**
   - Use `/tmp/...` for large intermediate outputs
   - Status: untracked

## When adding a new test

- Pick a deterministic output directory under `tests/` that matches the
  gitignore patterns (e.g. `tests/my_new_smoke_output/`).
- Add the output path here if it’s not already covered by existing patterns.
- If output must be preserved long-term, store a summary under `plans/` and
  link to the external artifact location.

## Known untracked artifacts (current)

- `/home/lhhung/pf_larry_regression_20260911/` (feature-search policy regression diagnostics, clean build logs, full A375 revert validation in `a375_revert_star/`, semantic feature-MEX and bytewise GEX comparisons; see `docs/HANDOFF_PF_SEARCH_REVERT_A375_VALIDATION_20260911.md`)
- `.codespaces-demo/` (Codespaces demo cache, downloaded public fixtures, tiny indices, and walkthrough runs)
- `plans/artifacts/parms_tests_YYYYMMDD/` (logs + report)
- `tests/*_output*/` (smoke/regression outputs)
- `tests/catatac_guide_arm_smoke_output/` (CAT-ATAC trimodal guide-arm smoke: oracle vs native split-read MEX parity, `parity.json`, `split_read_metrics.tsv`, GEX `barcodes.tsv` stub check; default 50K captured reads via `CATATAC_GUIDE_MAX_READS`, set `200000` for 2M-fixture gate)
- `tests/catatac_guide_arm_pf_multi_smoke_output/` (STAR pf-multi guide-arm smoke: `star_layout=catatac_guide` + `star_barcode_output_map`, native matrix parity, GEX `barcodes.tsv` checks, `pf_multi_verify.json`; default 1K reads via `CATATAC_GUIDE_MAX_READS`)
- `tests/catatac_trimodal_downsample_smoke_output/` (CAT-ATAC trimodal STAR smoke: GEX Solo + Chromap ATAC + guide pf-multi in one invocation; default 100K via `CATATAC_TRIMODAL_MAX_READS`, optional inline ATAC peak MEX via `CATATAC_TRIMODAL_INLINE_ATAC_PEAK_MEX=yes`; `trimodal_verify.json`)
- `/tmp/hiv_dogma_gse239916/star_four_arm_downsample/` (HIV DOGMA four-arm table-backed pf-multi smoke outputs; `hiv_state_counts.tsv` + `star_run_*/`; `tests/multi_feature/test_hiv_dogma_four_arm_table_smoke.sh`)
- `/tmp/hiv_dogma_hto_demux_smoke_*` (native HTO demux assignBarcodes smoke; `tests/multi_feature/test_hiv_dogma_hto_demux_smoke.sh`)
- `/tmp/table_gex_pf_multi_star_smoke_*/` (fast GEX + table Custom pf-multi STAR smoke; `tests/multi_feature/test_table_gex_pf_multi_star_smoke.sh`)
- `/tmp/mixed_adt_hto_pf_multi_star_smoke_*/` (GEX + mixed ADT+HTO hash demux pf-multi merge smoke; `tests/multi_feature/test_mixed_adt_hto_pf_multi_star_smoke.sh`)
- `/mnt/pikachu/catatac_gse288996/full_bench/catatac_trimodal_staged/` (persistent per-read-count ATAC triplet downsample cache for trimodal smokes, e.g. `atac_100000/`, `atac_2000000/`)
- `/mnt/pikachu/catatac_gse288996/full_bench/catatac_trimodal_smoke_100k_20260614T023346Z/` (fresh 2026-06-14 CAT-ATAC trimodal 100K smoke output retained outside the repo checkout; wrapper passed and `trimodal_verify.json` records GEX, ATAC, guide, and merged-MEX checks)
- `/mnt/pikachu/catatac_gse288996/full_bench/catatac_trimodal_smoke_100k_ambient_fdr_*/` (CAT-ATAC trimodal 100K smokes run from merged ambient-FDR builds; includes GEX, Chromap ATAC, guide pf-multi, CR-compatible GMM outputs, and `outs/crispr_analysis/ambient_fdr/` sparse q-value sidecars)
- `/mnt/pikachu/catatac_gse288996/full_bench/catatac_trimodal_smoke_100k_knee_fdr_*/` (CAT-ATAC trimodal 100K smokes for EmptyDrops simple-cell guide-caller universe validation; includes GMM and ambient-FDR CRISPR outputs plus `trimodal_verify.json`)
- `/mnt/pikachu/catatac_gse288996/full_bench/catatac_ambient_fdr_knee_validation_*/` (post hoc CAT-ATAC full-run guide-caller validation artifacts: CRISPR-only raw MEX, EmptyDrops-knee filtered MEX, ambient-FDR/GMM outputs, rescued-tail barcode list, and denominator/call-overlap summaries)
- `tests/catatac_srr_naming_output/` (SRR32265756_{1,2,3}.fastq.gz symlink naming discovery smoke)
- `tests/bulk_pe_multisample_equivalence_output_*/` (batch vs sequential bulk PE multisample equivalence smoke)
- `tests/mixed_chemistry_filtered_smoke_output_*/` (downsampled MSK mixed-chemistry filtered-cell smoke)
- `tests/mixed_chemistry_autodetect_smoke_output_*/` (downsampled MSK mixed-chemistry autodetect smoke)
- `tests/flex_yremove_smoke_output_*/` (Flex integrated Y-removal vs remove_y_reads smoke)
- `tests/solo_yremove_smoke_output_*/` (vanilla Solo integrated Y-removal vs remove_y_reads smoke)
- `tests/perturb_yremove_smoke_output_*/` (perturb integrated Y-removal vs remove_y_reads smoke)
- `tests/perturb_velocyto_mex_smoke_output_*/` (UCSF 100K perturb smoke producing raw/filtered velocyto MEX surfaces)
- `tests/ucsf_corrected_production_100k_output_*/` (corrected UCSF production 100K smoke: Y/noY BAM/FASTQ, packaged velocyto MEX, downstream h5ads, CellBender, and paper wrapper manifests)
- `tests/multiome_mudata_smoke_output_*/` (PBMC 3K multiome MEX/MuData smoke outputs: split GEX/ATAC MEX, prototype h5ad/h5mu files, evidence/cell-call summaries)
- `tests/jax_multiome_lane_smoke_*/` (JAX Multiome one-lane STAR/Chromap smoke outputs: `LOCAL_MEX_READY.txt`, Y/noY BAM/FASTQ, GeneFull/Velocyto MEX, Chromap sorted BAM + binary sidecar, sidecar-derived peaks/summits, native ATAC peak MEX/metrics, remote CellBender h5ads, `REMOTE_POST_MEX_READY.txt`, and `.h5mu` files)
- `/mnt/pikachu/JAX_Multiome01_processed/star_multiome*/` (JAX_Multiome01 STAR/Chromap production roots: metadata-derived sample manifests, per-sample local STAR/Chromap MEX boundary outputs, remote post-MEX h5ads/CellBender/MuData, production logs, and Globus large-file transfer state. Generated BAM and Y/noY FASTQ derivatives may be removed locally after successful Globus transfer; raw input FASTQs under `/mnt/pikachu/JAX_Multiome01/raw` are preserved.)
- `/mnt/pikachu/JAX_scRNAseq02_processed/ocm_oracle_smoke_*/` (JAX scRNAseq02 `25E32-L3` OCM oracle smoke roots: staged 2M read-pair FASTQ downsample, rendered existing-binary STAR command, GeneFull/Velocyto/Y-removal smoke outputs when run, native OCM multi MEX materialization under `outs/multi` and `outs/per_sample_outs`, and Cell Ranger multi layout validation reports. Raw source FASTQs under `/mnt/pikachu/JAX_scRNAseq02/raw` are preserved.)
- `/mnt/pikachu/JAX_scRNAseq02_processed/ocm_cbq_100k_*/` (JAX scRNAseq02 OCM FASTQ-vs-CBQ 100K parity roots from `tests/run_cbq_ocm_composite_smoke.sh`; contains paired CBQ and FASTQ STAR runs, staged FASTQs/CBQs, native OCM MEX outputs, wrapper logs, and CBQ/Y-removal gate logs.)
- `/tmp/star_suite_cbq_ocm_composite_smoke_*/` (local JAX scRNAseq02 OCM CBQ smoke roots from `tests/run_cbq_ocm_composite_smoke.sh`; contains 1K CBQ and optional FASTQ parity STAR runs, staged FASTQs/CBQs, native OCM MEX outputs, and CBQ/Y-removal gate logs.)
- `/mnt/pikachu/JAX_scRNAseq02_processed/ocm_lowmem*_smoke_*/` (JAX OCM low-memory/aggressive-spill smoke roots, including 8192-bucket Velocyto range spill and optional binary GeneFull spool checks.)
- `/mnt/pikachu/JAX_scRNAseq02_processed/ocm_prod_25E32-L3_*/` (full-depth first-sample JAX OCM production attempts; contains large BAM/FASTQ/MEX outputs and logs, not for commit.)
- `/mnt/pikachu/JAX_scRNAseq02_processed/ocm_memprof_*` (Solo memory profile harness outputs: `STAR_SOLO_MEMORY_PROFILE=1`, `tests/run_solo_memory_profile_harness.sh --ladder` or `--downsample-read-pairs`; checkpoints in `logs/star.log`.)
- `tests/ucsf_velocyto_100k_matrix_output_*/` (diagnostic 100K UCSF staged-input matrix varying `Gene`, BAM output, and Y-split emission to isolate zero-Velocyto conditions)
- `tests/ucsf_velocyto_exact_100k_output_*/` (canonical STAR Velocyto parity: deterministic 1 vs N threads on 100K fixture)
- `tests/ucsf_velocyto_exact_2m_output_*/` (same on full UCSF 2M when `UCSF_2M_PFCONFIG` is set)
- `tests/ucsf_velocyto_hash_100k_output_*/` / `tests/ucsf_velocyto_hash_2m_output_*/` (Stage 2: `STAR_VELOCYTO_INTEGRATED_HASH=1` vs global sorted replay; env `UCSF_VELOCYTO_HASH_*_OUTDIR`)
  - may also contain downstream STAR-cell QC outputs such as `downstream_genefull_velocyto_100k_starcells/`
  - may also contain per-feature-library downstream outputs such as:
    - `downstream_genefull_velocyto_100k_starcells_featurelibs_v2/feature_libraries/*/raw_feature_library.h5ad`
    - `downstream_genefull_velocyto_100k_starcells_featurelibs_v2/feature_libraries/*/filtered_feature_library.h5ad`
- `tests/trim_qc_replay_smoke_output/` (standalone alignment replay smoke for FastQC-like trim-QC JSON/HTML)
- `tests/trim_qc_fastq_smoke_output/` (standalone FASTQ replay smoke for FastQC-like trim-QC JSON/HTML)
- `/tmp/star_suite_cbq_ordered_encoder_smoke/` (ordered C++ FASTQ/FASTQ.gz to CBQ encoder smoke outputs and contract dumps)
- `/tmp/star_suite_cbq_ynoy_smoke/` (ordered CBQ Y/noY emission smoke outputs, dumps, and synthetic genome)
- `tests/sceptre_example_output_*` (SCEPTRE vignette runs)
- `tests/sceptre_example_*_mex` (SCEPTRE vignette MEX exports)
- `tests/nbem_sceptre_example_*` (NB-EM outputs on SCEPTRE vignette MEX)
- `tests/nbem_sceptre_parity_example_low_*` (SCEPTRE-parity Poisson EM on SCEPTRE example low)
- `tests/crispat_vignette/` (crispat vignette outputs)
- `tests/crispat_vignette_mex/` (crispat vignette MEX export)
- `tests/crispat_vignette_mex_0_4/` (crispat vignette subset MEX for gRNA 0-4)
- `tests/crispat_vignette_mex_0_9/` (crispat vignette subset MEX for gRNA 0-9)
- `tests/nbem_crispat_vignette_output/` (NB-EM outputs on crispat vignette MEX)
- `tests/nbem_crispat_vignette_output_0_4/` (NB-EM outputs on crispat vignette subset)
- `tests/nbem_crispat_vignette_output_0_4_revert/` (NB-EM outputs on crispat vignette subset 0-4, reverted behavior)
- `tests/nbem_crispat_vignette_output_0_4_revert2/` (NB-EM outputs on crispat vignette subset 0-4, reverted behavior rerun)
- `tests/nbem_crispat_vignette_output_0_4_current/` (NB-EM outputs on crispat vignette subset 0-4, current code rerun)
- `tests/nbem_crispat_vignette_output_0_4_noguard/` (NB-EM outputs on crispat vignette subset 0-4, no LL-decrease guard)
- `tests/nbem_crispat_vignette_output_0_4_guard_prob05/` (NB-EM outputs on crispat vignette subset 0-4, guard + prob-threshold 0.5)
- `tests/nbem_crispat_vignette_output_0_4_gap005/` (NB-EM outputs on crispat vignette subset 0-4, multiplet gap 0.05)
- `tests/nbem_crispat_vignette_output_0_4_noseed/` (NB-EM outputs on crispat vignette subset 0-4, no seed)
- `tests/nbem_crispat_vignette_output_0_9/` (NB-EM outputs on crispat vignette subset 0-9)
- `tests/nbem_crispat_vignette_output_0_9_noseed/` (NB-EM outputs on crispat vignette subset 0-9, no seed)
- `tests/nbem_crispat_vignette_output_0_9_current/` (NB-EM outputs on crispat vignette subset 0-9, current code rerun)
- `tests/nbem_crispat_vignette_output_0_9_bk3/` (NB-EM outputs on crispat vignette subset 0-9, backup-threshold 3)
- `tests/nbem_crispat_vignette_output_0_9_bk2/` (NB-EM outputs on crispat vignette subset 0-9, backup-threshold 2)
- `tests/nbem_crispat_vignette_output_0_9_prob07/` (NB-EM outputs on crispat vignette subset 0-9, prob-threshold 0.7)
- `tests/nbem_crispat_vignette_output_0_4_poisson_seed/` (NB-EM outputs with Poisson seed on crispat vignette subset)
- `tests/nbem_crispat_vignette_output_0_4_fallback_dom/` (NB-EM outputs with fallback dominance on crispat vignette subset)
- `tests/baselines/flex_pre_modular_*/` (Flex modular integration baselines)
- `tests/emptydrops_parity_output_*/` (EmptyDrops legacy vs libscrna parity outputs)
- `tests/ucsf_gex_gray_em_harness_output_*/` (post hoc UCSF gray-zone admission evaluation using CellGenI/EM-like labels inside the current run tail window)
- `tests/ucsf_gex_gray_em_heuristics_output_*/` (cheap heuristic analysis for UCSF gray-zone barcodes, comparing CellGenI-style admissions against CR-supported tail cells)
- `tests/ucsf_gex_gray_threshold_cv_output_*/` (5-fold validation outputs for a simple gray-zone threshold rule using genes_detected, entropy, and top_gene_frac)
- `tests/ucsf_gex_gray_postqc_filter_output_*/` (gray-zone-only post-EmptyDrops QC cleanup mirroring downstream `combineFilters.py` semantics: min/max genes detected plus mitochondrial fraction cutoff)
- `/mnt/pikachu/guide_ambient_fdr_bench_*/` (ambient-FDR guide-caller call-only benchmark artifacts: guide-only MEX links, regenerated `calls/`, threshold/AUC/low-UMI summary TSVs, and run metadata)
- `/storage/A375/guide_ambient_fdr_callonly_*/` (A375 call-only `star_feature_call --guide-caller both` CRISPR artifacts with GMM and ambient-FDR outputs)
- `/storage/A375/test_cr_compat_ambient_fdr_*/` (A375 integrated CR-compatible STAR runs with `--crGuideCaller auto` or `both`, including combined MEX and `outs/crispr_analysis/ambient_fdr/`)
- `/storage/A375/test_cr_compat_crispr_*/` (A375 integrated CR-compatible CRISPR regression outputs from `tests/test_cr_compat_crispr_calling.sh`, including combined MEX, sorted BAM, and root `outs/crispr_analysis/protospacer_*` compatibility files)
- `tests/ucsf_velocyto_gexonly_exact_100k_output_*/` (GEX-only Velocyto exact/debug harness on a 100K downsampled corrected UCSF `EBs2_2/GEX` fixture; stream vs deterministic replay plus Gene/GeneFull parity)
- `/storage/ucsf-velocyto-validation/` (GEX-only Velocyto baseline, parity, timing, and trace artifacts on corrected UCSF `EBs2_2/GEX`)
  - small GEX-only frozen baseline:
    - `/storage/ucsf-velocyto-validation/gexonly_baseline_100k_20260327_041314/`
  - 10M GEX-only frozen baseline:
    - `/storage/ucsf-velocyto-validation/gexonly_baseline_10m_20260327_050146/`
  - 10M GEX-only parity + timing:
    - `/storage/ucsf-velocyto-validation/gexonly_10m_parity_timing_20260327_051303/`
  - 10M GEX-only Stage 2 hash validation:
    - `/storage/ucsf-velocyto-validation/gexonly_10m_hash_stage2_20260327_055002/`
  - full corrected `EBs2_2/GEX` stream vs hash at 32 threads:
    - `/storage/ucsf-velocyto-validation/full_gex_velocyto_stream_vs_hash_t32_20260327_064213/`
  - full corrected `EBs2_2/GEX` mixed `GeneFull` bridge + Velocyto hash run:
    - `/storage/ucsf-velocyto-validation/full_gex_geneFull_bridge_velocyto_hash_t32_20260327_080206/`
  - targeted `GeneFull` drift traces:
    - `/storage/ucsf-velocyto-validation/geneFull_barcodewide_legacy_20260327_132834/`
    - `/storage/ucsf-velocyto-validation/geneFull_barcodewide_bridge_20260327_133045/`
- `/tmp/velocyto_bisect_runs/` (clean-build UCSF 100K Velocyto regression bisect and trace artifacts across upstream/current commits, including `velocyto_trace_{readinfo,count}.txt`)
- `/tmp/ucsf_velocyto_cbub_smoke_*` (host-local UCSF 100K smoke for the shared `packedReadInfo` lifetime; validates non-zero Velocyto plus CB/UB tags in unsorted noY BAM; protected dataset, do not redistribute outputs)
- `/tmp/ucsf_velocyto_cbub_stage_*` (host-local dry-run staging roots used by `tests/run_ucsf_velocyto_cbub_smoke.sh`; protected dataset, do not redistribute outputs)
- `tests/flexfilter_parity_output_*/` (FlexFilter parity outputs vs production baseline)
- `/tmp/*` (temporary scratch outputs)
- `/tmp/star-scrna-sidecar-off-golden-*` (self-contained synthetic normal-scRNA index, FASTQs, and Solo outputs used to verify byte-identical sidecar-off GeneFull MEX parity)
- `/tmp/star-spatial-r1-tap-guard.*` (ephemeral logs for the default-off fused R1 tap CLI guard)
- `/mnt/pikachu/solo_bridge_determinism_*` (non-Flex Solo bridge determinism
  harness outputs from `tests/run_solo_bridge_determinism_harness.sh`: paired
  STAR runs, bridge-stage digest TSVs, optional per-CB digest TSVs, raw/filtered
  GeneFull MEX outputs, logs, and comparison summaries)
- `/tmp/star_suite_fastx_contract_star_smoke` (synthetic STAR Fastx input-contract smoke: tiny genome, FASTQ/FASTQ.gz/manifest runs, and Y/noY FASTQ gate logs)
- `/storage/solo_fastx_scaling_fix_20260809/` (serialized 10-million-read UCSF GEX STARsolo scaling investigation: affected STAR Suite v1.3.1, fixed default and upstream-compatible modes, official upstream STAR 2.7.11b, 8/32-thread logs, timing/RSS records, and byte-parity MEX outputs; see `docs/SOLO_FASTX_SCALING_FIX_20260809.md`)
- `/tmp/star_suite_binseq_probe_smoke` (synthetic BINSEQ probe smoke: source FASTQ, CBQ generated by `bqtools`, `bqtools info`, decoded scratch, and normalized input-contract dumps)
- `/tmp/star_suite_binseq_upstream_fixture_smoke` (network-fetched ARC BINSEQ fixture smoke: cloned `ArcInstitute/binseq` data files, `bqtools info --json`, and probe dumps from `data/subset.cbq`)
- `/tmp/star_suite_cbq_cpp_reader_smoke` (synthetic native C++ CBQ reader smoke: source FASTQ, CBQ generated by `bqtools`, and normalized input-contract dumps for direct plus manifest reader paths)
- `/tmp/star_suite_cbq_star_input_smoke` (synthetic STAR CBQ input smoke: tiny genome, paired/single-end source FASTQ, CBQ generated by `bqtools`, FASTQ-vs-CBQ direct/manifest/multisample/batch alignment outputs, level-0 CBQ alignment parity, SAM body parity dumps, and batch read-group checks)
- `/tmp/star_suite_cbq_solo_e2e_smoke` (synthetic STARsolo CBQ E2E smoke: tiny genome/GTF, whitelist, FASTQ-vs-CBQ raw Gene MEX parity, level-0 CBQ parity, manifest CBQ parity, and forced indexed-CBQ range-mode parity)
- `/tmp/star_suite_cbq_pf_adapter_smoke` (synthetic process_features CBQ adapter smoke: assignBarcodes baseline fixture, gzipped FASTQ reference run, CBQ in-memory record run, direct-PF CBQ range-counting run, direct indexed decode gates, and MEX/count parity outputs)
- `/tmp/star_suite_cbq_pf_direct_pf_*` (process_features CBQ direct range-counting timing/parity roots: 100K and full-lane perturb CBQ runs, queue/direct outputs, canonical parity reports, and `/usr/bin/time -v` logs)
- `/tmp/star_suite_cbq_chromap_adapter_smoke` (synthetic Chromap CBQ adapter smoke: paired-read and barcode CBQ inputs, materialized Chromap FASTQ contract files, payload parity dumps, and optional Chromap mapping output)
- `/tmp/star_suite_libchromap_cbq_contract_smoke` (synthetic STAR libchromap CBQ contract smoke: generated ATAC FASTQ/CBQ inputs, Chromap index, FASTQ-vs-CBQ contract-runner fragments, and parity dumps)
- `/tmp/star_suite_cbq_e2e_module_regression_*` (aggregate CBQ E2E/module regression wrapper logs for BINSEQ probe, native CBQ reader, STAR mapper, STARsolo, process_features, and Chromap adapter smokes)
- `/tmp/star_suite_bgzf_ingest_tests` (BGZF ingest T1-T7 fixtures, reference-scanner JSON, harness output, truncation diagnostics, and T7 regression outputs)
- `/home/lhhung/STAR-suite-bgzf-ingest-benchmark-20260901` (full JAX SC2300771 gzip/BGZF/CBQ SSD benchmark output directories plus excluded diagnostic runs; committed timing and STAR logs are under `docs/benchmarks/bgzf_ingest_20260901/`)
- `/tmp/star_suite_cbq_flex_100k_*` (host-local SC2300771 100K FLEX FASTQ-vs-CBQ runs: ordered lane CBQs, FASTQ and CBQ STAR-Flex outputs, count parity diffs, and order-normalized BAM-body parity dumps)
- `/tmp/star_suite_cbq_flex_range_100k_*` (host-local SC2300771 800K FLEX no-genome FASTQ-vs-indexed-CBQ-range parity runs: ordered lane CBQs, count-only STAR-Flex outputs, range activation logs, and byte-level count-output parity)
- `/home/lhhung/jax_bam_offset0_100k_20260907_v2/` (host-local SC2300771 8-lane, 100K-per-lane BAM offset-0 validation: ordered CBQs, coordinate-sorted BAM, canonical H0+H1 fused no-align control, decision ledgers, raw MEX deltas, commands, timing logs, and checksums)
- `/tmp/star_flex_cbq_range_full_ssd_*` (host-local SC2300771 full-production FLEX no-genome indexed-CBQ-range benchmark outputs on SSD, including `BENCHMARK_TIME.txt`, STAR logs, raw Gene MEX, and filtered per-sample summaries)
- `/mnt/pikachu/cbq_solo_ingestion_benchmark_*` (FASTQ-vs-native-CBQ STARsolo ingestion timing runs from `tests/run_cbq_solo_ingestion_benchmark.sh`; per-mode `BENCHMARK_SUMMARY.txt` files are the authoritative completion artifacts)
- `/tmp/star_suite_production_module_regression_*` (manifest-driven production-module regression wrapper logs, per-case stdout/stderr, and preflight/run summaries)
- `/mnt/pikachu/star-spatial/gex_sidecar_tests/20260722_ovarian_100k_v1/` (preserved first source-only Visium HD ovarian 3-prime 100K attempt; all computational stages completed, but the wrapper correctly withheld its completion marker because the initial validator did not skip the materializer summary metadata preamble)
- `/mnt/pikachu/star-spatial/gex_sidecar_tests/20260722_ovarian_100k_v2/` (authoritative completed source-only Visium HD ovarian 3-prime 100K run for the modern post-rescue GeneFull sidecar, raw-R1 candidate join, candidate-specific `MultiGeneUMI_CR`, and 2/8/16-micrometer policy matrices; no historical run artifact was copied into it)
- `/mnt/pikachu/star-spatial/gex_sidecar_tests/20260722_ovarian_100k_v2_space_ranger_sanity/` (read-only descriptive comparison of the completed source-only 100K policy matrices against the published full ovarian Space Ranger 4.0.1 raw binned H5 artifacts; never consumed as resolution evidence or a tuning target)
- `/mnt/pikachu/star-spatial/gex_sidecar_tests/20260722_ovarian_100k_serial_concurrency_control_v1/` (fresh source-only serial producer control for the Visium HD GEX fork/join scheduler; authoritative completion marker: `RUN_COMPLETE.json`)
- `/mnt/pikachu/star-spatial/gex_sidecar_tests/20260722_ovarian_100k_concurrent_v1/` (fresh source-only 8+8-thread concurrent R1/STAR producer validation; byte-identical scheduling-independent outputs versus the serial control)
- `/mnt/pikachu/star-spatial/gex_sidecar_tests/20260722_ovarian_100k_concurrent_star_weighted_v1/` (fresh source-only 4+12-thread producer-allocation check; byte-identical outputs and no 100K timing benefit)
- `/mnt/pikachu/star-spatial/gex_fused_tests/20260724_ovarian_100k_contracts_v1/` (fresh source-only serial contracts oracle for fused paired-read validation; authoritative completion marker: `RUN_COMPLETE.json`)
- `/mnt/pikachu/star-spatial/gex_fused_tests/20260724_ovarian_100k_fused_v1/` (fresh source-only fused STAR-owned paired-input run; decoder consumed only the raw-R1 FIFO, the join reopened no FASTQ, and all 49 scheduling-independent parity files matched the contracts oracle exactly)
- `/mnt/pikachu/star-spatial/gex_fused_tests/20260724_ovarian_100k_fused_v1_space_ranger_sanity.json` (read-only 12-row descriptive comparison of the fused policy matrices with published ovarian Space Ranger 4.0.1 raw binned matrices; never used as resolution evidence)
- `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260724_ovarian_100k_integrated_v3/` (preserved launch-preflight failure: the wrapper incorrectly pre-created STAR's requested temporary directory; no genome or FASTQ processing occurred)
- `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260724_ovarian_100k_integrated_v4/` (completed clean-build, pre-N-policy integrated 100K baseline; exact scalar parity with the accepted annotated bridge oracle)
- `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260724_ovarian_100k_integrated_cxx11_n_1t_1740/` (completed one-thread C++11/N-policy integrated 100K run with wrapper completion summary)
- `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260724_ovarian_100k_integrated_n_v5/` (completed 16-thread C++11/N-policy integrated 100K run; all 36 policy MEX files are byte-identical to the one-thread run)
- `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260724_ovarian_100k_integrated_n_spill_v6/` (completed forced-spill C++11/N-policy integrated 100K run; 92 overflow runs and byte-identical policy MEX outputs versus all-memory)
- `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260724_ovarian_100k_integrated_accept_{allmem_1802,spill_1804,sidecar_1806,1t_retry2_1816}/` (final source-only acceptance roots: all-memory, forced compact spill, diagnostic-sidecar coexistence, and one-thread determinism; all 36 policy MEX components are byte-identical)
- `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260724_ovarian_100k_integrated_accept_{1t_1808,1t_retry_1812}/` (non-computational failed launches caused respectively by a concurrent clean rebuild and a concurrent partial runner edit; no STAR input was opened and neither root is resumable)
- `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260724_ovarian_100k_n_decoder_debug_v1/` (optional source-only decoder audit used to compare N-bearing raw barcode candidate retention with the retained matched Space Ranger 100K BAM; never used as resolution input)
- `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260724_merge_gate_1820/` (serialized pre-merge audit logs and outputs: focused spatial tests, source-only 100K reruns, CRISPR regression diagnosis/fix, exact Flex 800K classifier replay, bounded Flex 100K integration, persistent-oracle CBQ suite, production contracts, CB/UB, SLAM, GEX, and Flex CR-config smokes; exploratory failed reproductions remain diagnostic and are not acceptance results)
- `/mnt/pikachu/star-spatial/10x/visium_hd_3prime_human_ovarian_ff_min_depth/downsample_2m_scaling_v1/` (balanced scaling-only fixture: first 500,000 source read pairs from each of four lanes, exactly 2,000,000 pairs total; paired IDs, 43/75-nt lengths, gzip integrity, checksums, and summary verified; not an oracle)
- `/mnt/pikachu/star-spatial/gex_in_memory_scaling/20260724_ovarian_2m_clean_d90c92fc/` (serialized 1/8/16/32-thread all-memory scaling matrix using one clean binary; every accepted point has wrapper and integrated completion markers; `failed_threads_4_concurrent_rebuild_1810` is a pre-exec exit-127 diagnostic excluded from results)
- `/tmp/ucsf_cr_config_1m_smoke_*` (real UCSF perturb CR-config fixture smoke outputs)
- `/tmp/ucsf_batch_cr_multifeature_tiny_*` (synthetic UCSF perturb multifeature CR-config tiny smoke outputs)
- `/tmp/flex_cr_config_smoke_*` (Flex CR-config smoke outputs)
- `/tmp/flex_cr_config_star_section_smoke_*` (Flex CR-config smoke outputs using `[star]` probe catalog/offset extensions)
- `/tmp/msk_ed_instrumented_*` (MSK EmptyDrops backend-instrumentation reruns with per-barcode candidate and ambient debug tables)
- `/tmp/msk_libscrna_ambientswap_*` (MSK libscrna tool-only ambient-swap experiments isolating legacy rank-window ambient vs current `SimpleED` ambient)
- `/tmp/msk_ambient_policy_*` / `/tmp/msk_ambient_policy_recheck_*` (MSK tool-only ambient fallback policy sweeps: current `10%`, `2%`, and absolute-minimum guarded rank-window experiments)
- `/tmp/msk_gex_multimap_*guarded*` (MSK GEX-only guarded EmptyDrops reruns used for bridge vs conventional, `Unique` vs `EM`, score-floor, and poly-G toggle audits)
- `/storage/MSK-perturb-comparison/bench_cellgeni_msk_rerun_clean_20260403_225322/` (fresh `7a7fb08` CellGENI-style MSK GEX-only rerun; barcode-identical to archived `bench_cellgeni_msk_20260401_162259/` and used to reconfirm the `0.9975` CR9 Jaccard)
- `/storage/MSK-perturb-comparison/paper_bench_emptydrops_guarded_*` (MSK full 3-library perturb reruns after the guarded ambient EmptyDrops fix, including the completeness rerun `paper_bench_emptydrops_guarded_redo_20260403_214718`)
- `/tmp/msk_guarded*_compute_parity.tsv` (headline MSK parity summaries from fresh guarded reruns)
- `/tmp/public_bulk_fixture_*` (public GEO bulk PE smoke fixtures downloaded via `scripts/download_public_bulk_fixture.sh`)
- `/tmp/slam_pe_100k_smoke_*`, `/tmp/slam_min_callable_smoke_*`,
  `/tmp/slam_parity_smoke_*`, and `/tmp/slam_cbq_divergence_harness_*`
  (SLAM-seq paired-end 100K SE/PE smoke outputs, compare logs,
  TranscriptVB/cB/GrandSLAM count surfaces, exact STAR-vs-dump-requant pre-NTR
  parity, and staged SE/PE FASTQ-vs-CBQ divergence reports; reproduced by
  `scripts/run_slam_100k_se_pe_smoke.sh`, `tests/run_slam_parity_smoke.sh`, and
  `tests/run_slam_cbq_divergence_harness.sh`)
- `/mnt/pikachu/star-suite-test-runs/slam-pinned-parity-*` (fresh full
  manifest-verified SLAM fixture runs using the recovered January index;
  contains the recorded command, manifest log, STAR output, QC, and all
  dump-requant comparison reports)
- `tests/transcriptvb_chr22_parity_output_*/` (TranscriptVB chr22 same-BAM
  Salmon parity smoke outputs from `tests/run_transcriptvb_chr22_parity_smoke.sh`;
  contains STAR auto-detect TranscriptVB output, Salmon `-p 1` same-BAM output,
  logs, and `summary.tsv`)
- `tests/bamsort_samtools_byte_parity_output_*/` (synthetic SE/PE BAM-sort
  parity outputs from `tests/run_bamsort_samtools_byte_parity.sh`; contains tiny
  generated reference/FASTQs, STAR unsorted+sorted BAMs, samtools-sorted
  comparator BAMs, logs, and `summary.tsv`; do not commit generated BAMs)
- `benchmarks/nfcore_rnaseq_compare/fixtures/chr22/` (small cached public chr22
  PE fixture used by the TranscriptVB Salmon-parity smoke)
- `benchmarks/nfcore_rnaseq_compare/runs/chr22_20260626_003522/` (retained
  local 2026-06-26 TranscriptVB parity artifact with diagnostic intermediates and
  final comparison reports; do not commit generated BAMs or quant outputs)
- `tests/pparg_vb_trace_20k_bamorder_*_20260627/` (TranscriptVB PPARG 20K
  same-BAM-order Salmon parity diagnostics; contains STAR TranscriptVB output,
  Salmon same-transcriptome-BAM output, trace TSVs, GC/effective-length dumps,
  and run logs; do not commit generated BAMs or quant outputs)
- `/storage/JAX_PE/results/pparg_vb_parity_full_mt_20260627_070754/`
  (full PPARG no-Y internal TranscriptVB plus Salmon QC parity sanity rerun;
  contains `parity_summary_normal_mt.tsv`, `parity_counts_normal_mt.tsv`,
  `top_diffs_normal_mt.tsv`, STAR/Salmon logs, and generated BAM/quant outputs;
  do not commit generated BAMs or quant outputs)
- `/storage/JAX_PE/results/pparg_serial_full_mt_20260627_073956/`
  (full PPARG lean serial comparator using Trim Galore, upstream STAR, and
  Salmon; useful for timing context only, not an apples-to-apples replacement for
  the paper wrapper benchmark)
- `/storage/JAX_PE/results/pparg_prod_benchmark_no_y_20260627_172349/`
  (full PPARG no-Y production-mode wrapper benchmark; integrated arm completed
  with sorted BAM plus internal TranscriptVB in `8:54.52`, with no integrated
  transcriptome BAM or Salmon QC; matched external control completed in
  `16:09.61`, split as decompress `1:18.01`, trimvalidate `6:53.71`, STAR
  TranscriptomeSAM `6:56.55`, and Salmon `1:01.34`)
- `/storage/JAX_PE/results/pparg_yfastq_header_fix_100k_20260701/`
  (PPARG 100K paired-end downsample used to validate byte-equivalent
  decompressed Y/no-Y FASTQ output between integrated STAR-suite and the
  external Trim Galore + awk/samtools/gzip path; contains failed intermediate
  attempts and the passing `thread1_length_limited_fix/` and
  `thread32_length_limited_fix/` runs; do not commit generated BAMs, FASTQs, or
  quant outputs)
- `/mnt/pikachu/SLAM-Seq-PE-results/prod_full_20260511T103908Z/` (active
  2026-05 SLAM paired-end full-panel production root; protected local dataset,
  Y/noY BAM/FASTQ derivatives are uploaded by Globus and cleaned locally, do
  not redistribute outputs)
- `/mnt/pikachu/ucsf-perturb-yremove*/samples/*/run/read_qc.trim_qc.{json,html}` (STAR read-level FastQC-like QC reports when UCSF perturb runners are launched with `--trim-qc`)
- `/mnt/pikachu/ucsf-perturb-yremove_all_velocyto*/samples/*/qc/read_qc_r2.{json,html}` (standalone FASTQ replay QC reports on UCSF GEX R2 inputs, written into processed sample roots)
- `/mnt/pikachu/ucsf-perturb-yremove_velocyto_cellbender_prod_globus_fixtruwl_20260330_225009/` (corrected UCSF production rerun with TRU Solo whitelist + NXT CR whitelist, remote CellBender watcher handoff, and 2026-03-31 adaptive downstream QC repair)
  - STAR-only continuation log:
    `/mnt/pikachu/ucsf-perturb-yremove_velocyto_cellbender_prod_globus_fixtruwl_20260330_225009/STAR_ONLY_RELAUNCH_FIX_20260331_072949.log`
  - remote watcher log:
    `/mnt/pikachu/ucsf-perturb-yremove_velocyto_cellbender_prod_globus_fixtruwl_20260330_225009/REMOTE_SCAN_RELAUNCH_FIX_20260331_072949.log`
  - adaptive QC repair pilot:
    `/mnt/pikachu/ucsf-perturb-yremove_velocyto_cellbender_prod_globus_fixtruwl_20260330_225009/samples/EBs1_1/downstream_genefull_velocyto_cellbender/adaptive_repair_20260331_085330.log`
  - adaptive threshold artifact:
    `/mnt/pikachu/ucsf-perturb-yremove_velocyto_cellbender_prod_globus_fixtruwl_20260330_225009/samples/EBs1_1/downstream_genefull_velocyto_cellbender/adaptive_qc_threshold.json`
- `/storage/A375/` (external A375 datasets + smoke outputs; e.g. `star_gex_smoke/`, `star_multi_smoke_cpp/`, `fastqs/`, `outputs/`)
  - Downsampled MEX output: `/storage/A375/star_multi_smoke/assign/downsampled/`
  - NB-EM calls (A375 CRISPR-only MEX): `/storage/A375/nbem_a375_20260128_075248/`
  - Poisson-EM calls (A375 CRISPR-only MEX): `/storage/A375/poisson_em_a375_20260128_075938/`
  - SCEPTRE-parity calls (A375 CRISPR-only MEX): `/storage/A375/sceptre_parity_a375_20260128_081139/`
  - CRISPR compat runs:
    - `/storage/A375/assign_anchor_mode_h3_min0_20260123_233445/`
    - `/storage/A375/assign_anchor_mode_h1_min0_20260123_235424/`
    - `/storage/A375/assign_anchor_mode_h1_min0_n0_20260124_000205/`
    - `/storage/A375/assign_anchor_mode_h3_min0_trace_GTGTGATGTGTGGTCA_20260123_234434/`
  - SCEPTRE outputs: `/storage/A375/sceptre_runs/`
- `/storage/ucsf-2M/` (UCSF downsampled perturb fixtures + parity outputs)
  - CR baselines: `/storage/ucsf-2M/cellranger_runs/`
  - Canonical STAR 2M fixture (2026-02-24 refresh):
    - Sequential fixture symlink:
      `/storage/ucsf-2M/star_runs/fixture_ucsf2m_current_sequential`
      -> `star_2m_sequential_search1_20260224_090102`
    - Dynamic fixture symlink:
      `/storage/ucsf-2M/star_runs/fixture_ucsf2m_current_dynamic`
      -> `star_2m_dynamic_active_seq816_search1_20260224_081839`
    - Fixture consistency report:
      `/tmp/ucsf2m_seq_vs_fixture_20260224_090754/COMPARE_REPORT.txt`
    - Promotion summary:
      `/tmp/ucsf2m_seq_fixture_check_20260224_091148/SUMMARY.txt`
  - Call-only parity outputs:
    - `/storage/ucsf-2M/callonly_parity_masterclean_20260217_073728/`
    - `/storage/ucsf-2M/compat_gate_ucsf_callonly_20260218_014137/`
- `/storage/100K/ucsf_solo_binary_spool_20260324/` (non-Flex Solo binary temp-spool experiment on pre-bridge base)
  - Warm-cache legacy baseline on corrected UCSF `iPSC2_1/GEX` 2M fixture:
    - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_baseline_warm/`
  - First legacy baseline run on same fixture:
    - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_baseline/`
  - Experimental binary-spool run on same fixture:
    - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_binaryspool/`
  - Experimental chunked in-memory binary-spool run on same fixture:
    - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_binaryspool_memory_chunked/`
  - Hybrid RAM-first spill-cap validation:
    - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_binaryspool_memory_spill_v1/`
      - `STAR_SOLO_BINARY_SPOOL_IN_MEMORY=1`
      - `STAR_SOLO_BINARY_SPOOL_IN_MEMORY_LIMIT_MB=32`
    - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_binaryspool_memory_spill_1mb_v1/`
      - forced-spill bug discovery run; exposed spill-boundary write bug
    - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_binaryspool_memory_spill_1mb_v3/`
      - fixed forced-spill validation run; exact `Summary.csv` + raw MEX parity
- `/storage/paper_bench_solo_binary_spool_20260324/` (full corrected UCSF binary-spool experiments)
  - Full corrected UCSF `EBs2_2` chunked in-memory spool:
    - `/storage/paper_bench_solo_binary_spool_20260324/ucsf_ebs2_2_chunkedmem/`
- `/storage/ucsf-full/` (UCSF full-sample perturb runs)
  - Dynamic 32x32 benchmark run:
    - `/storage/ucsf-full/bench_20260218_dynamic_first/runs/star_full_dynamic_32x32_20260224_092512/`
  - STAR full fixture baseline:
    - `/storage/ucsf-full/bench_20260218_dynamic_first/runs/star_full_iPSC2_1_AALG2_forward_rescue_guides_bootstrap_20260221_010635/`
  - Cell Ranger full reference (32 cores):
    - `/storage/ucsf-full/bench_20260218_dynamic_first/cellranger_runs/cr_full_iPSC2_1_AALG2_crstar32_20260218_205804/`
  - STAR vs CR parity report (dynamic 32x32 run):
    - `/tmp/ucsf_full_dynamic_32x32_vs_cr_20260224_101314/`
- `/storage/flex_multilane_20K/SC2300771/` (multi-lane Flex smoke fixture: 8 lane pairs x 20K reads each = 160K PE reads total, seqtk seed=42, created by `tests/create_flex_multilane_20k_fixture.sh`)
- `/storage/downsampled_100K/SC2300771/results/flex_h01_*` (Flex H0/H1 cache pilot artifacts, including synthetic cache builds, 100-probe parity runs, and full-probe cache/scan outputs)
- `/storage/downsampled_100K/SC2300771/results/flex_hash_screen_internal_*` (internal Flex hash-screen 100K E2E runs, including the exact-parity full-16-whitelist run `flex_hash_screen_internal_full16_20260315_203745/`)
- `/storage/100K/ucsf_solo_optimization_20260324/`
  - Solo-only non-Flex UCSF GEX benchmark artifacts from
    `tests/run_ucsf_solo_gex_100k_benchmark.sh`
  - Current optimized benchmark root:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_total/`
  - 2M optimized benchmark root:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_total/`
  - Matching baseline benchmark root:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_total_baseline/`
  - Matching 2M baseline benchmark root:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_total_baseline/`
  - Same-binary 2M optimized guard run:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_samebin_opt/`
  - Same-binary 2M legacy-guard run:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_samebin_legacy/`
  - Same-binary 100k `soloMultiMappers=Unique` legacy control for experimental
    non-Flex inline-hash bridge:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_legacy_v2/`
  - Same-binary 100k experimental non-Flex inline-hash bridge run
    (`STAR_SOLO_NONFLEX_HASH_BRIDGE=1`, `--soloInlineHashMode yes`):
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_hashbridge_v4/`
  - Refreshed same-binary 100k `soloMultiMappers=Unique` legacy control after
    fixing stats aggregation and invalid-UMI rejection:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_legacy_v3/`
  - Refreshed same-binary 100k experimental non-Flex inline-hash bridge run
    after those two fixes:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_hashbridge_v6/`
  - Legacy control used for problem-3 sidecar validation:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_legacy_v4/`
  - Problem-3 sidecar validation run before CB key-space fix:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_hashbridge_v8/`
  - Problem-3 sidecar validation run after CB key-space fix:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_hashbridge_v9/`
  - Problem-4 ambiguous-CB bridge validation before raw-CB fix:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_hashbridge_v10/`
  - Problem-4 ambiguous-CB bridge validation after raw-CB fix:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_hashbridge_v11/`
  - Problem-4 follow-up validation after fixing 15-bit gene key aliasing in the
    non-Flex bridge:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_hashbridge_v12/`
  - Targeted trace run for the `73` bridge-only raw barcodes:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_hashbridge_trace73/`
  - Matched 2M `soloMultiMappers=Unique` legacy control:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_legacy/`
  - Matched 2M `soloMultiMappers=Unique` unified non-Flex bridge run:
    `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge/`
  - Failed debug iterations while bringing up the experimental bridge:
    - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_hashbridge_v2/`
    - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_unique_hashbridge_v3/`
- `/storage/MSK-perturb-comparison/paper_artifacts/`
  - MSK 30-KO 30-guide gRNA parity paper artifacts:
    - `/storage/MSK-perturb-comparison/paper_artifacts/msk_grna_parity_30guide_20260306/`
    - contents:
      - `guide_counts/guide_stage_summary.tsv`
      - `guide_counts/guide_per_feature_filtered.tsv`
      - `guide_counts/guide_parity_summary.json`
      - `call_concordance/call_concordance_summary.json`
      - `call_concordance/call_pair_counts.tsv`
      - `call_concordance/call_mismatch_rows.tsv`
  - MSK residual GEX watchlist molecule provenance:
    - `/storage/MSK-perturb-comparison/paper_artifacts/msk_cr_molecule_provenance_20260307/`
    - contents:
      - `cr_molecule_provenance_watchlist.json`
      - `README.txt`

## Flex Full-Scale Benchmark Artifacts

- `/storage/flex_lanesteal_full_20260323_204028/` — Flex lane-steal full 2.011B run: 32 threads, 8 lanes, mapping 24m35s + Solo 1m58s
- `/storage/flex_fullalign_2024ref_20260325_020044/` — refreshed full aligned Flex benchmark on GRCh38-2024-A: wall 23m30s, mapping complete 20m55s, Solo counting 2m07s
  - archived filtered per-sample MEX: `/storage/flex_fullalign_2024ref_20260325_020044/per_sample_filtered/`
  - parity TSV/log bundle vs CR9/CR7: `/storage/flex_fullalign_2024ref_20260325_020044/flex_parity_cr9/`
- `/storage/flex_fullalign_2024ref_emptydrops_clean_20260404_010557/` — fresh full aligned Flex benchmark after EmptyDrops changes and clean rebuild, but run with the full 16-tag allowlist by mistake: wall 23m49s, final cells 52,461
  - filtered per-sample MEX: `/storage/flex_fullalign_2024ref_emptydrops_clean_20260404_010557/per_sample_filtered/`
  - parity TSV/log bundle vs CR9/CR7: `/storage/flex_fullalign_2024ref_emptydrops_clean_20260404_010557/flex_parity_cr9/`
  - CR9 means: barcode Jaccard `0.981379`, cell Pearson `0.999974`, gene Pearson `0.999929`
- `/storage/flex_fullalign_2024ref_emptydrops_4tags_20260404_030310/` — canonical fresh full aligned Flex benchmark after EmptyDrops changes on the 4-tag README/CR9 parity surface (`BC004/BC006/BC007/BC008`): wall 23m22s, final cells 20,316
  - filtered per-sample MEX: `/storage/flex_fullalign_2024ref_emptydrops_4tags_20260404_030310/per_sample_filtered/`
  - parity TSV/log bundle vs CR9/CR7: `/storage/flex_fullalign_2024ref_emptydrops_4tags_20260404_030310/flex_parity_cr9/`
  - CR9 means: barcode Jaccard `0.981379`, cell Pearson `0.999974`, gene Pearson `0.999929`
- `/storage/flex_noalign_full_20260325_022459/` — refreshed no-align Flex benchmark on GRCh38-2024-A: wall 10m41s, mapping complete 8m34s, Solo counting 1m45s
  - archived filtered per-sample MEX: `/storage/flex_noalign_full_20260325_022459/per_sample_filtered/`
  - parity TSV/log bundle vs CR9/CR7: `/storage/flex_noalign_full_20260325_022459/flex_parity_cr9/`
- `/storage/flex_noalign_full_emptydrops_clean_20260404_013103/` — fresh no-align Flex benchmark after EmptyDrops changes and clean rebuild, but run with the full 16-tag allowlist by mistake: wall 10m33s, final cells 52,461
  - filtered per-sample MEX: `/storage/flex_noalign_full_emptydrops_clean_20260404_013103/per_sample_filtered/`
  - parity TSV/log bundle vs CR9/CR7: `/storage/flex_noalign_full_emptydrops_clean_20260404_013103/flex_parity_cr9/`
  - CR9 means: barcode Jaccard `0.981387`, cell Pearson `0.999974`, gene Pearson `0.999929`
- `/storage/flex_noalign_2024ref_emptydrops_4tags_20260404_032741/` — canonical fresh no-align Flex benchmark after EmptyDrops changes on the 4-tag README/CR9 parity surface (`BC004/BC006/BC007/BC008`): wall 10m33s, final cells 20,316
  - filtered per-sample MEX: `/storage/flex_noalign_2024ref_emptydrops_4tags_20260404_032741/per_sample_filtered/`
  - parity TSV/log bundle vs CR9/CR7: `/storage/flex_noalign_2024ref_emptydrops_4tags_20260404_032741/flex_parity_cr9/`
  - CR9 means: barcode Jaccard `0.981387`, cell Pearson `0.999974`, gene Pearson `0.999929`
- `/tmp/star_flex_fastq_full_ssd_internalgzip_20260531T180321Z/` — current topline Flex count-only no-genome FASTQ.gz benchmark on SSD, using STAR internal gzip (no `--readFilesCommand zcat`): wall `10:17.97`, mapping complete `8:13`, max RSS `44,071,412 KB`, mapping speed `12,107.14M reads/hour`
  - byte-identical count outputs vs whole-lane CBQ no-genome for `Solo.out/Gene`, `Solo.out/Barcodes.stats`, and `per_sample_filtered`
- `/tmp/star_flex_cbq_range_full_ssd_20260531T111048Z/` — current topline Flex count-only no-genome CBQ benchmark on the full SC2300771 2.011B-read sample, using SSD-staged level-0 CBQs and indexed CBQ range readers: wall `7:22.46`, mapping complete `3:50`, Solo counting `3:12`, max RSS `47,982,080 KB`, mapping speed `17,156.56M reads/hour`
  - range planner log: `39 ranges across 8 lanes and 2011130186 records`
  - counters: `triageKeep=1681459858`, `triageDeny=16111757`, `triageMiss=313558571`
  - old whole-lane CBQ no-genome comparison: `8:38.52`, `43,378,292 KB`, `14,538.29M reads/hour`
- **FLEX no-align inline-hash snapshot harness (optimized collapse binary, 2026-03-26):** `tests/run_flex_snapshot_noalign_full.sh` on the full `/storage` Flex sample, internal gzip only. Logs show the khash accumulate + per-bucket gene sort path and `Collapse timing: accumulate=… bucket_build=… bucket_sort=…` (not the pre-optimization `extract/sort/group` lines). Snapshot **`/storage/flex_snapshot_noalign_opt_20260326/count_v1/flex_snapshot.bin`** (~**3.4 GiB**, **224,941,678** flex hash entries).
  - Count-mode replay (`FLEX_SNAPSHOT_COMPARE=count`): **`/storage/flex_snapshot_noalign_opt_20260326/count_v1/`** — count-surface validation in `compare.log`; replay skips mapping and stops after `countCBgeneUMI`. Seed wall ~**10:49**, max RSS ~**84.8M kB**; replay wall ~**1:47**, max RSS ~**38.4M kB**.
  - Full parity replay (`FLEX_SNAPSHOT_COMPARE=full`): **`/storage/flex_snapshot_noalign_opt_20260326/full_v1/`** — strict `diff` on `per_sample` (raw+filtered) and `Solo.out` OK; same snapshot size/entry count as count run. Seed/replay wall and RSS within a few seconds of the count run.
  - Pre-optimization recorded reruns (still show `Collapse timing: extract=… sort=… group=…`): **`/storage/flex_snapshot_noalign_20260325_rerun_count_v1/`**, **`/storage/flex_snapshot_noalign_20260325_rerun_full_v1/`**.
- **FLEX no-align snapshot harness (CSR collapse, 2026-03-26):** CB-first CSR design replaces the khash triplet accumulator. Logs show `Grouping hash entries by CB (CSR scatter + per-CB local dedup)...` and `Collapse timing: cb_count=… scatter=… sort=… scan=… total=…`. Collapse total **5.5 s** (was 22.4 s with khash accumulator, was 17.2 s with old extract/sort/group). Solo `collapseUMIall_fromHash` **55 s** (was 72 s). Replay wall **1:30** (was 1:47).
  - Count mode: **`/storage/flex_snapshot_noalign_csr_20260326/count_v1/`** — seed wall **10:32**, replay **1:30**, RSS unchanged (~84.8M / 38.4M kB). Snapshot 224,941,678 entries, 3.6 GiB.
  - Full parity: **`/storage/flex_snapshot_noalign_csr_20260326/full_v1/`** — `per_sample` + `Solo.out` strict diff OK. Same timings as count run.
- **FLEX no-align snapshot harness (CSR direct-emit, 2026-03-26):** Eliminates the `unordered_map` regroup, `cbTagKeys` sort, and final `triplets` sort from `buildInlineMatrixFromHash`. The CSR scan now emits composite barcodes, triplets, and `SampleMatrixData` directly into `InlineMatrixBundle` during Phase 4. `buildInlineMatrixFromHash` removed as dead code. Collapse total **5.9 s** (unchanged from CSR v1). Solo `collapseUMIall_fromHash` **49.6 s** (was 52.6 s in CSR v1). Full parity validated.
  - Full parity: **`/storage/flex_snapshot_noalign_csr_20260326/full_v2/`** — `per_sample` + `Solo.out` strict diff OK. 1,835,323 composite barcodes, 98,890,928 triplets, 18,129 genes.
- **FLEX no-align snapshot harness (cleanup + fused counting, 2026-03-26):** Dead code removal (`buildInlineMatrixFromHash`), fused pre-dedup counting into Phase 1 CB counting (eliminates redundant 224M-entry hash scan), 1 MiB setvbuf for MexWriter, zero-copy barcode passthrough. Solo `collapseUMIall_fromHash` **47.6 s** (was 49.6 s). `processRecords` **50.2 s** (was 52.2 s). Full parity validated.
  - Full parity: **`/storage/flex_snapshot_noalign_csr_20260326/full_v3/`** — `per_sample` + `Solo.out` strict diff OK.
- `/mnt/pikachu/benchmark_cr9_flex_full/` — CellRanger 9.0.1 Flex reference: SC2300771 full 2.011B reads, 32 cores, 59 min, March 19 2026
- `/home/lhhung/cellranger-multi/` — CellRanger 7.0.0 Flex reference: SC2300771 full, 32 cores, ~5 hr, Dec 2023
- `comparisons/flex_parity_20260323_215847/` — Flex parity TSVs: STAR vs CR9 and CR7, generated by `scripts/paper/run_flex_parity.sh`
- `/mnt/pikachu/compare_flex/figures_20260330_sc2300771_compare/` — local Flex Leiden/UMAP comparison bundle for SC2300771: independent pipeline runs, joint-pair UMAPs, gene correlations, and CR9-reference projections
  - source projection outputs: `/mnt/pikachu/compare_flex/figures_20260330_sc2300771_compare/cr9_reference_projection_20260330/`
  - tracked README figures copied to `docs/images/flex_parity/`
- `tests/remote_ucsf_downstream_100k_smoke_*.log` — local orchestrator logs for `tests/run_remote_ucsf_downstream_100k_smoke.sh`
  - per-run outputs are copied back under the sample root, e.g. `tests/ucsf_corrected_production_100k_output_20260329_171919/samples/EBs2_2/downstream_remote_100k_smoke_<timestamp>/`
- `tests/remote_cellbender_100k_smoke_*.log` — local orchestrator logs for `tests/run_remote_cellbender_100k_smoke.sh`
  - per-run copied-downstream smoke roots live under `tests/remote_cellbender_100k_smoke_<timestamp>/`
  - expected outputs include `cellbender/cellbender_counts.h5` on success or `cellbender/CELLBENDER_FAILED.txt` on sparse 100K fallback, plus regenerated `final_counts.h5ad`

## Flex Modular Integration Baselines

- `tests/baselines/flex_pre_modular_20260125_060551/` - Stage 0 baseline before libscrna integration
  - `flex_inline_test/` - Inline hash mode output (BAM + Solo.out)
  - `flex_inline_baseline.log` - Test execution log
  - `source_inventory.md` - Files to be migrated from libflex to libscrna

## SLAM-seq Blank/Time-course Artifacts (Stage 0a)

- Location: `/mnt/pikachu/slam_blank_artifacts_20260201/`
- Generated by: `scripts/run_slam_blank_artifacts.sh`
- Dataset: `/mnt/pikachu/NW-5-21/SLAM-Seq` (ARID1A time-course)
- VCF: `/storage/HPSI0114i-kolf_2.wgs.gatk.haplotype_caller.20170425.genotypes.vcf.gz`
- Contents:
  - `mask/snps_from_vcf.bed.gz` + `.tbi` - SNP mask derived from VCF
  - `star_internal/{0h,6h,24h,blank}_*` - Internal STAR-SLAM outputs (BAM + SlamQuant)
  - `gedi/{0h,6h,24h,blank}.tsv.gz` - GEDI/GRAND-SLAM reference outputs
  - `compare/compare_internal_*.txt` - Parity reports (STAR vs GEDI)
  - `qc/trim_6h.slam_qc.json` - Auto-trim detection (trim5p=11, trim3p=10)
- Parity results (Pearson / Spearman NTR correlation):
  - 0h: 0.948 / 0.958
  - 6h: 0.949 / 0.960
  - 24h: 0.939 / 0.963
- Status: PASS (all correlations ≥ 0.9)

### Stage 1+2 Blank Model Outputs

- Location: `/mnt/pikachu/slam_blank_artifacts_20260201/blank_model/`
- Generated by: `scripts/run_slam_blank_model.sh`
- Contents:
  - `blank_transition_model.tsv` - 0h transition rates + regression coefficients
  - `blank_transition_model.global.tsv` - no4su (QC blank) transition rates
  - `pe_estimates.tsv` - p_e estimates for all samples
  - `blank_model_summary.json` - Machine-readable summary
- Key finding: **0h is NOT a valid blank** (2.04% T>C vs 0.08% in no4su)
- Recommendation: Use no4su as primary blank for this dataset

### Stage 1+2 Blank Model (no4su as Primary)

- Location: `/mnt/pikachu/slam_blank_artifacts_20260201/blank_model_no4su/`
- Generated by: `slam/tools/blank_model/build_blank_model.py`
- Contents:
  - `blank_transition_model.tsv` - no4su (true blank) transition rates
  - `blank_transition_model.global.tsv` - 0h (QC comparison) rates
  - `pe_estimates.tsv` - p_e estimates for 6h, 24h, blank
- Results:
  - no4su T>C: 0.00084 (0.084%) - true error rate
  - 0h T>C: 0.02042 (2.04%) - NOT a blank
  - Regression p_e closely matches no4su rate

### 1M FASTQ Analysis (SLAM BAM Plan)

- Location: `/mnt/pikachu/slam_blank_artifacts_20260201/fastq_1M_runs/`
- Generated by: `scripts/run_slam_1M_alignments.sh` (prior work)
- Contents:
  - 283 samples aligned with STAR-SLAM (1M reads each)
  - `SLAM_1M_ANALYSIS_SUMMARY.md` - Full analysis summary
  - `slam_1M_tc_rates.tsv` - T>C rates for all samples
  - `slam_1M_three_method_comparison.tsv` - STAR vs PySAM vs GEDI
- Parity: Pearson r = 0.978 (STAR vs GrandSLAM)

### 1M FASTQ Trimmed Parity (Auto‑trim)

- Location: `/mnt/pikachu/slam_blank_artifacts_20260201/fastq_1M_runs_trimmed/`
  - STAR‑SLAM trimmed outputs (trim5p=11, trim3p=10)
- GEDI trimmed parity base: `/mnt/pikachu/slam_blank_artifacts_20260201_trimmed_parity/`
  - SNP‑masked BAMs: `fastq_1M_runs/gedi/bam_masked/`
  - GEDI outputs + compare logs under `fastq_1M_runs/gedi` and `fastq_1M_runs/compare`
  - Status: PASS (Pearson ≥ 0.94 for 0h/6h/24h)

### 1M FASTQ VB Over‑dispersion Parity (GEDI)

- Location: `/mnt/pikachu/slam_blank_artifacts_20260201_vb/`
- Generated by:
  - `scripts/run_slam_1M_alignments.sh` with `STAR_EXTRA_ARGS="--slamVbOverdisp 1"`
  - `scripts/run_slam_gedi_parity.sh`
- Notes:
  - Untrimmed compat run (trim disabled)
  - VB params: `slamVbOverdispPhi=50`, `slamVbOverdispPriorAlpha=1.0`, `slamVbOverdispPriorBeta=1.0`
  - GEDI MAP missing for `ARID1A_no4su` (parity skipped)
- Parity (Pearson NTR, readcount ≥ 20):
  - 0h: 0.9499
  - 6h: 0.9428
  - 24h: 0.9417

## Default Groups Smoke Tests

- Harness: `tests/run_default_groups_smoke.sh`
- Outputs: `/tmp/default_group_test_*.log` (temporary per-test logs)
- Tests each `--default-*` parameter bundle by running existing smoke tests
- Uses `STAR_EXTRA_ARGS` environment variable to inject default group flags
- Supported groups: `bulk`, `scrna`, `crcompat`, `flex`, `slam`, `vbem`, `a375`, `cbub`

### Minimal Default Bundle Fixtures

These scripts validate that default bundles work with minimal explicit parameters:

- `tests/run_default_bundle_scrna_fixture.sh`
  - Outputs: `/tmp/default_bundle_scrna_*/` (cleaned up after test)
  - Validates `--defaultCoreScrna` sets `soloType Droplet`, etc.
  - Does NOT override `--soloType` (lets default bundle set it)
  
- `tests/run_default_bundle_bulk_fixture.sh`
  - Outputs: `/tmp/default_bundle_bulk_*/` (cleaned up after test)
  - Validates `--defaultBulk` sets `outSAMtype BAM SortedByCoordinate`, etc.

## PF Dynamic Permit 100K Smoke

- Harness: `tests/run_pf_dynamic_permit_100k_smoke.sh`
- Fixture defaults:
  - GEX tier: `/storage/A375/fastqs/1k_CRISPR_5p_gemx_fastqs/gex/downsampled_100000_v2`
  - CRISPR tier: `/storage/A375/fastqs/1k_CRISPR_5p_gemx_fastqs/crispr/downsampled_100000_v2`
- Outputs: `/tmp/pf_dynamic_permit_100k_*/`
  - `baseline_off/` (optional hook-disabled reference run)
  - `dynamic_on/` (hook-enabled run)
  - `variable_3_2_4/` (runtime retune sequence `3->2->4`)
  - `variable_1_2_1/` (runtime retune sequence `1->2->1`)
  - `forced_exit_probe/` + `forced_exit_recovery/` (timeout-kill and recovery guard)
  - `*/cr_assign/.../assignBarcodes.api_run.txt` (permit delta assertions)
- Validates:
  - `enableStarDynamicPermitHooks` toggles correctly with `--dynamicThreadInterface`
  - `dynamicPermitDelta.feature.*` counters are non-zero in dynamic mode
  - `dynamicPermitDelta.{acquires,feature.acquires} == dynamicPermitDelta.{workUnits,feature.workUnits}`
  - map-domain deltas remain zero in pf-only stage
  - variable retune sequences (`3->2->4`, `1->2->1`) apply without deadlock
  - forced early-exit timeout is followed by a successful recovery run
  - optional raw/filtered MEX parity between baseline and dynamic runs
- Status: untracked

## BAM SLAM Quantification Tool

- Tool: `slam/tools/bam_slam_quant/bam_slam_quant.py`
- Handoff: `plans/HANDOFF_bam_slam_tool_20260202.md`
- Features:
  - BAM-based SLAM quantification (post-hoc counting)
  - SNP masking, trimming, strandness support
  - Outputs STAR-SlamQuant-compatible tables
- Parity: Matches PySAM methodology (2.21% vs 2.24% for 6h labeled)
- Limitation: Gene-level quantification needs GTF optimization

## Feature Hash Benchmark Suite

- Harness runner: `tests/benchmarks/feature_hash/scripts/run_feature_hash_bench_suite.sh`
- Harness sources:
  - `tests/benchmarks/feature_hash/src/pf_exact_search_microbench.c`
  - `tests/benchmarks/feature_hash/src/pf_exact_crossover_bench.c`
  - `tests/benchmarks/feature_hash/src/hamming1_strategy_bench.cpp`
  - `tests/benchmarks/feature_hash/src/hamming1_full_larry_bench.cpp`
  - `tests/benchmarks/feature_hash/src/hash_read_scaling_larry.cpp`
- Outputs: `/tmp/feature_hash_bench_suite_*/`
  - `exact_vs_encoded.txt`
  - `exact_crossover_ucsf.txt`
  - `hamming_strategy.txt`
  - `hamming_full_larry.txt` (when `RUN_FULL_LARRY=1`)
  - `hash_read_scaling_larry.txt` (when `RUN_LARRY_SCALING=1`)
- Session artifacts (2026-03-01):
  - `/tmp/pf_exact_microbench_rand_20260301_212750/`
  - `/tmp/pf_exact_crossover_20260301_213344/`
  - `/tmp/pf_exact_crossover_20260301_213354/`
  - `/tmp/hamming1_strategy_bench_20260301_214110/`
  - `/tmp/hamming1_full_larry_20260301_215418/`
  - `/tmp/hash_read_scaling_larry_20260301_215902/`

## A375 Perturb-seq Full Benchmark (2026-03-15)

- Benchmark dir: `/tmp/a375_bench_32t_20260315_072752/`
- Committed results: `comparisons/a375_perturb_full_benchmark_20260315/`
- STAR output: `/tmp/a375_bench_32t_20260315_072752/star_a375_32t_nobam_v4/`
- CR output: `/tmp/a375_bench_32t_20260315_072752/cr_a375_32t_nobam/`

## UCSF Bootstrap / Tiered Hash Debug (2026-03-17)

- Current-surface verification:
  - `/tmp/ucsf_bootstrap_regression_current_20260317_080129/`
- Exploratory replay/bootstrap finalize experiment:
  - `/tmp/ucsf_bootstrap_regression_patched_20260317_080624/`
- Forced direct tiered-hash at offset `0`:
  - `/tmp/ucsf_hash_offset0_20260317/`
- Forced direct tiered-hash at offset `31`:
  - `/tmp/ucsf_hash_offset31_20260317/`
- Primary notes:
  - `docs/HANDOFF_BOOTSTRAP_TIERED_HASH_ACTIVATION_20260317.md`

## Flex Internal Hash-Screen 100K E2E (2026-03-15)

- Harness: `tests/run_flex_hash_screen_internal_100k.sh`
- Cache:
  - `/storage/downsampled_100K/SC2300771/results/flex_h01_full_cache_20260315_153914/reclassified/sequence_cache.bin`
- Completed runs:
  - `/storage/downsampled_100K/SC2300771/results/flex_hash_screen_internal_20260315_193538/`
    - `hash_on/` internal H0/H1 keep + internal deny
    - `legacy/` same-binary `--no-hash-screen yes` control
  - `/storage/downsampled_100K/SC2300771/results/flex_hash_screen_internal_exactonly_20260315_194025/`
    - `hash_on/` exact-only keep (`0,+1,-1` offset scan) + internal deny
    - `legacy/` aborted after startup because the prior legacy control was reused
- Status: untracked

## Flex Hash-Screen Replay Regression (2026-07-24)

- Harness: `tests/run_flex_hash_screen_replay_regression.sh`
- Inputs (checksum-pinned by the harness):
  - `/storage/downsampled_100K/SC2300771/results/flex_h01_full_cache_20260315_153914/reclassified/sequence_cache.bin`
  - `/storage/downsampled_100K/SC2300771/results/flex_hash_screen_dump_20260320_005618/hash_screen_dump_v2.bin`
- Default output: `/tmp/star_suite_flex_hash_screen_replay/`
- The retained 800K-read decision surface replaces the missing, derived
  `sequence_cache_bc004_full16.bin` as the exact classifier regression. The
  100K MEX comparison remains a separate downstream integration test.
- Status: untracked

## Flex Internal Hash-Screen 2M E2E (2026-03-18)

- Harness: `tests/run_flex_hash_screen_internal_2M.sh`
- Cache: `/storage/downsampled_100K/SC2300771/results/flex_h01_full_cache_20260315_153914/reclassified/sequence_cache.bin`
- Completed runs:
  - `/storage/downsampled_2M/SC2300771/results/flex_hash_screen_internal_20260318_212014/`
    - `hash_on/` H0/H1 keep + deny (DENY restored)
    - `legacy/` same-binary `--no-hash-screen yes` control
- 2M results (16M reads, 8 lanes x 2M):
  - Wall-clock: hash_on 1:46 vs legacy 3:42 = **52.1% speedup (2.09x)**
  - Alignment calls: 2,470,053 / 16M = 15.4% = **84.6% reduction**
  - Raw MEX pair discrepancy: 14,209 / 10.8M = **0.132%**
    - 12,501 pairs only in hash_on
    - 1,708 pairs only in legacy
    - 4,069 shared pairs with count mismatch (0.038%)
  - Barcodes: 61 only in hash_on, 7 only in legacy
  - Features: identical
- Status: untracked

## TranscriptVB PPARG Segfault Debug / Fix Validation (2026-03-20)

- GDB repro on clean debug build:
  - `/tmp/pe_bulk_vb_gdb_20260320_0944/`
    - `gdb_bt.log`
    - `run/Log.out`
- Patched smoke validation after guarding early `RAchunk` free:
  - `/tmp/pe_bulk_vb_patch_smoke_20260320_1009/`
    - `run/Log.out`
    - `stdout.log`
    - `stderr.log`
- Status: untracked

## Hash Cache H2 OOM Investigation Samples (2026-03-20)

- H0+H1+H2, 100 probes, 8 threads:
  - `/tmp/h2_keep_rate_20260320_1020/`
- H0+H1 only, 100 probes, 8 threads:
  - `/tmp/h01_keep_rate_20260320_1033/`
- Patched khash dedup rewrite validation:
  - `/tmp/h2_keep_rate_patched_20260320/`
  - `/tmp/h01_keep_rate_patched_20260320/`
  - `/tmp/h01_keep_rate_patched2_20260320/`
- Synthetic R1 offset fix + reduced ASAN leak check:
  - `/tmp/h2_asan_20260320/`
- Full patched 30-thread H0/H1/H2 rerun:
  - `/tmp/h2_full_rerun_20260320/`
- Status: untracked

## Solo Full UCSF EBs2_2 Benchmark A/B (2026-03-24)

- Full baseline on corrected `EBs2_2` README harness:
  - `/storage/paper_bench_solo_full_20260324/ucsf_ebs2_2_standard_baseline/`
- First full optimized non-Flex bridge attempt:
  - `/storage/paper_bench_solo_full_20260324/ucsf_ebs2_2_standard_solohash_optimized/`
  - failed with bridge packed-gene overflow at `>32768` genes
- Second full optimized non-Flex bridge attempt after 16-bit/tagless bridge-key patch:
  - `/storage/paper_bench_solo_full_20260324/ucsf_ebs2_2_standard_solohash_optimized_v2/`
  - passed the packed-gene overflow, then was killed with exit `137` during Solo finalize
- Third attempt (direct hash collapse, no `materializeRGUFromHash`; code 2026-03-24):
  - `/storage/paper_bench_solo_full_20260324/ucsf_ebs2_2_standard_solohash_optimized_v3/`
  - entered direct bridge collapse, then was killed with exit `137`
- Fourth attempt after fix 5 (drain thread-local bridge hashes directly):
  - `/storage/paper_bench_solo_full_20260324/ucsf_ebs2_2_standard_solohash_optimized_v4/`
  - completed successfully; no OOM
- Current-branch full baseline rerun:
  - `/storage/paper_bench_solo_full_20260324/ucsf_ebs2_2_standard_baseline_mastermerge_v2/`
  - completed successfully; `Summary.csv` matches the archived baseline
- Notes:
  - baseline completed in `19:46.33`, peak RSS `72504156 kB`
  - optimized v2 reached peak RSS `127126724 kB` before kill (materialize + legacy collapse OOM)
  - optimized v3 reached peak RSS `127682252 kB` before kill (direct bridge collapse OOM)
  - optimized v4 completed in `22:38.81`, peak RSS `70575848 kB`
  - baseline mastermerge v2 completed in `19:48.45`, peak RSS `68149756 kB`
  - see `docs/HANDOFF_SOLO_OPTIMIZATION_20260324.md`

## Solo 2M Direct Bridge Memory Validation (2026-03-24)

- Fresh 2M resample on direct bridge path:
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_v3/`
- Exact same-FASTQ rerun on direct bridge path:
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_samefastq_v1/`
- Same-FASTQ rerun after memory fixes 1-4:
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_samefastq_v2/`
- Same-FASTQ rerun after deferred-accounting bug fix:
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_samefastq_v3/`
- Same-FASTQ rerun after fix 5 (thread-local bridge-hash drain):
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_samefastq_v4/`
- Post-spool-merge direct-hash `Unique` rerun on the bridge branch:
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v1/`
- Post-spool-merge direct-hash `Unique` after sumThreads ambiguous resolve + deferred finalize (v2 architecture):
  - intended long-term path: `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v2/`
  - agent validation mirror (same FASTQs / command): `/tmp/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v2/` (2026-03-24)
- Post-spool-merge direct-hash `Unique` with **CB-sharded** bridge collapse (no global `recs`):
  - intended path: `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v3/`
  - agent validation mirror: `/tmp/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v3/` (2026-03-24)
- Post-spool-merge direct-hash `Unique` with **CB-sharded grouped khashes** (no full `BridgeHashRec` staging layer):
  - intended path: `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v4/`
  - agent validation mirror: `/tmp/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v4/` (2026-03-24)
- Post-spool-merge direct-hash `Unique` **v5** (grouped khash → flat per-shard `vector` + multi-pointer merge; no `unordered_map<wlCb, vector<...>>` rebuild):
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v5/`
  - agent mirror: `/tmp/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v5/` (2026-03-24)
- Post-spool-merge direct-hash `Unique` **v6** (scratch/parity investigation on MultiGene aggregation; collapse logic aligned with v5 — see `docs/HANDOFF_SOLO_OPTIMIZATION_20260324.md`, subsection "Direct bridge v6 scratch / parity notes"):
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v6/`
- Post-spool-merge direct-hash `Unique` **v7a** (khash retained + per-shard sorted `khiter_t` index; no full-shard `vector<ShardRow>` — see `docs/HANDOFF_SOLO_OPTIMIZATION_20260324.md`, subsection "Direct bridge v7a"):
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v7a/`
- Post-spool-merge direct-hash `Unique` **v8** (insert-time packed slots + `CB→slot ids`; global tuple merge; no shard khash / sorted `khiter_t` — see `docs/HANDOFF_SOLO_OPTIMIZATION_20260324.md`, subsection "Direct bridge v8"):
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v8/`
- Post-spool-merge direct-hash `Unique` **v9** (v8 minus unused insert-time CB slot list; `unordered_map` wl→slot ids for observed CBs only — see `docs/HANDOFF_SOLO_OPTIMIZATION_20260324.md`, subsection "Direct bridge v9"):
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v9/`
- Post-spool-merge direct-hash `Unique` **v10** (v9 + flat per-CB MultiGeneUMI_CR aggregates in `collapseOneBarcodeRows`; no nested umi→gene maps — see `docs/HANDOFF_SOLO_OPTIMIZATION_20260324.md`, subsection "Direct bridge v10"):
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_postmerge_v10/`
- Clean paired validation roots for the v9 vs v10 MultiGene hot-path question (same 2M FASTQs; clean rebuilds from the same commit; use these instead of the stored standalone v9/v10 roots for strict parity claims):
  - v9 paired control:
    `/storage/100K/ucsf_solo_optimization_20260324/validation_pair_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_paired_v9/`
  - v10 paired candidate:
    `/storage/100K/ucsf_solo_optimization_20260324/validation_pair_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_paired_v10/`
- Same-binary ambiguity-fix determinism check after aggregated CB-quality evidence was introduced:
  - `/tmp/iPSC2_1_GEX_2M_aggqual_check_run1/`
  - `/tmp/iPSC2_1_GEX_2M_aggqual_check_run2/`
- Post-spool-merge legacy `Unique` control on the same branch / same FASTQs:
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_legacy_postmerge_v1/`
- Current-branch legacy control on the same FASTQs:
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_legacy_mastermerge_v1/`
- Older pre-direct bridge 2M run for historical comparison:
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_2M_unique_hashbridge/`
- Notes:
  - same-FASTQ direct peak RSS: `40395468 kB`
  - same-FASTQ direct after memory fixes 1-4 peak RSS: `40213304 kB`
  - same-FASTQ direct after deferred-accounting bug fix peak RSS: `40213020 kB`
  - same-FASTQ direct after fix 5 peak RSS: `40214224 kB`
  - current-branch legacy peak RSS: `40193584 kB`
  - older pre-direct bridge peak RSS: `44360304 kB`

## Solo non-Flex bridge v10 tuple redesign (2026-03-25)

- Implemented on clean base `735ed6e` in isolated worktree: exact hash uses global `(wlCb, umi24, gene16)` keys; ambiguous side uses `bridgeAmbigUmiGene_` aggregates; per-key aggregated ambiguous read accounting (gene U/M counts, readInfo counts, sample read-flag templates, `bridgeAmbigPinCandQuals_`); readInfo-only ambiguous CBs use `bridgeAmbigReadInfoOrphan_` (merged on first gene, pin-only epilogue at resolve — same lifecycle as legacy `bridgePinOrphans_`); no `bridgeAmbigPinFlat_` / per-read pin replay vectors; representative best `cbQual`; `CbBayesianResolver` skips the UMI term when the histogram is empty.
- 2M UCSF GEX check (same FASTQs and STAR CLI as `validation_pair_20260324/iPSC2_1_GEX_2M_unique_hashbridge_direct_paired_v9`, `STAR_SOLO_NONFLEX_HASH_BRIDGE=1`, fresh `--outTmpDir`):
  - `/tmp/v10_redesign_2m_parity3/` (local scratch; untracked)
- Observed vs paired v9 control: `pending=20003` (match v9); `added_to_hash=12902` (match v9); `resolved=10398` vs v9 `10412` (−14); `Summary.csv` still differs slightly (e.g. 7225 vs 7226 cells, ~46 unique reads in cells) and raw/filtered matrices + filtered barcodes are not byte-identical — expect residual drift from key-level pin aggregation and from attributing ambiguous read counts to the Bayes-resolved CB when resolution succeeds (legacy per-read path used the pin winner only). `/usr/bin/time -v` max RSS ~38.3 GiB for this 2M run.

## Full UCSF EBs2_2 GEX bridge tuple redesign (2026-03-25)

- Corrected full-sample **EBs2_2** GEX lanes only in `readFilesIn`; same CLI family as `paper_bench_solo_full_20260324/ucsf_ebs2_2_standard_solohash_optimized_v4` (Solo + `pfMultiConfig` + CR-assign flags); `STAR_SOLO_NONFLEX_HASH_BRIDGE=1`, `--soloInlineHashMode yes`, 32 threads, worktree binary.
- Artifact root: `/storage/100K/ucsf_solo_bridge_redesign_20260325/ucsf_ebs2_2_gexonly_bridge_redesign_v1/` (`RUN_COMMAND.sh`, `time.txt`, `BENCHMARK_SUMMARY.txt`).
- `/usr/bin/time -v`: wall **20:07.92**, max RSS **70985716 kB**; mapping log **531 s** (10:19:27 → 10:28:18); `collapseUMIall_fromBridgeHash` **277.749 s**, `countCBgeneUMI` **279.954 s**, `processRecords` **505.697 s**.
- Compare: direct bridge v4 wall **22:38.81** / RSS **70575848 kB** / mapping log **678 s**; baseline mastermerge v2 wall **19:48.45** / RSS **68149756 kB** (see `docs/HANDOFF_SOLO_OPTIMIZATION_20260324.md`).

## Full UCSF EBs2_2 GEX bridge — CSR grouped collapse (2026-03-25)

- Worktree binary; same CLI family as `ucsf_ebs2_2_gexonly_bridge_redesign_v1`; no global tuple sort; per-CB `(gene, umi)` sort; nested MultiGene maps still present before flat rewrite.
- Artifact: `/storage/100K/ucsf_solo_bridge_redesign_20260325/ucsf_ebs2_2_gexonly_csr_groupedcollapse_20260325_v2/`
- `collapseUMIall_fromBridgeHash` ~**208 s**, `processRecords` ~**439 s**, wall ~**19:07**, max RSS ~**70233136 kB**.

## Full UCSF EBs2_2 GEX bridge — flat MultiGene collapse (2026-03-25)

- Worktree `/tmp/star-suite-v10-redesign-20260325`; replaces nested `umiGeneMapCount` / `umiGeneMapCount0` / per-gene `umiCorrected` in `SoloFeature_collapseUMI_fromBridgeHash.cpp` with per-CB `MgRow` buffer + sort-by-corrected-UMI resolution; `countCellGeneUMI` sized with upper bound `totalHashSize * countMatStride`; fused `nReadPerCB` / `nCbGeneSeg` into main CB loop.
- Artifact: `/storage/100K/ucsf_solo_bridge_redesign_20260325/ucsf_ebs2_2_gexonly_flat_multigene_20260325/`
- `/usr/bin/time -v`: wall **16:22.00**, max RSS **70368812 kB**; `collapseUMIall_fromBridgeHash` **48.125 s**, `countCBgeneUMI` **50.112 s**, `processRecords` **277.645 s**; `Summary.csv` top lines align with CSR v2 within small threading/cell-call drift (e.g. **13721** vs **13724** estimated cells).

## UCSF 2M — flat MultiGene bridge check (2026-03-25)

- Fresh tmp root: `/tmp/v10_flat_mg_2m_20260325/` — wall **~93 s**, max RSS **~40197056 kB**; `collapseUMIall_fromBridgeHash` **~0.11 s**; `STAR_SOLO_NONFLEX_HASH_BRIDGE=1`, same FASTQ/CLI family as `iPSC2_1_GEX_2M_unique_hashbridge_direct_samefastq_v4`.

## Non-Flex bridge hash snapshot harness (2026-03-25)

- **Snapshot-out:** `STAR_SOLO_BRIDGE_HASH_SNAPSHOT_OUT=/abs/path.bin` on a normal direct-bridge run; written at entry to `collapseUMIall_fromBridgeHash()` (after resolve + clique correction). Log line: `STAR_SOLO_BRIDGE_HASH_SNAPSHOT_OUT wrote N bridge hash entries`.
- **Replay:** `STAR_SOLO_BRIDGE_HASH_SNAPSHOT_IN` + **`STAR_SOLO_BRIDGE_HASH_SNAPSHOT_REPLAY_SKIP_READS=1`** (required); entire `mapThreadsSpawn()` is skipped (no FASTQ decompression, no read loading, no thread pool for mapping); `closeReadsFiles()` kills decompression processes immediately; loads hash + bridge read-accounting fields; runs the same collapse and downstream Solo output. Do not combine `_IN` and `_OUT` in one process.
- **Format (v2):** magic `STARBG2\0`, `version=2`, `featureType`, `cbWLsize`, `runThreadN`, `statsReadN`, `totalHashEntries`, immediate/pin/flag metadata counts. Hash sections: `uint64 n` then `n` packed 16-byte `(uint64 key, uint32 val, uint32 pad)` rows written/read as bulk blocks; `kh_resize` pre-sizes hash on load. Remaining sections (immediate counts, pin vectors, flagCounts, stats, cbReadCount) also use bulk read/write. Little-endian; incompatible magic/version/dimension exits with error.
- **Smoke (250k PE reads, 4 threads, worktree binary):** snapshot `/tmp/bg_snap_test.bin` (~42 MiB for 312 hash rows in this downsample); seed `/tmp/bg_snap_smoke_seed/`, replay `/tmp/bg_snap_smoke_replay/`. `collapseUMIall_fromBridgeHash` **~0.001 s** on replay vs **~0.095 s** seed; `processRecords` **~0.17 s** both; `Summary.csv` matches seed on GeneFull / saturation / cell lines; differs on mapping- and Q30-derived rows (expected when mapping is skipped).
- **Full-sample EBs2_2 v1 seed/replay (done 2026-03-25):** same CLI family as `ucsf_ebs2_2_gexonly_flat_multigene_20260325`; snapshot **`…/ucsf_ebs2_2_flatmg_snapshot_v1.bin`** (~**4.9 GiB**, **323,956,844** hash rows, format `STARBG1`). Seed wall ~**17:05**, replay wall ~**13:37** (mapping overhead ~350 s, snapshot load ~28 s); **raw/filtered `matrix.mtx` byte-identical**.
- **v2 format + mapping skip (done 2026-03-25):** format `STARBG2` — bulk I/O (block read/write per hash section), `kh_resize` pre-sizing, no sort-on-write. Replay short-circuit moved from `mapChunk()` to `STAR.cpp` (`mapThreadsSpawn()` skipped entirely; `closeReadsFiles()` called immediately). Snapshot **`/storage/100K/ucsf_solo_bridge_snapshot_20260325/ucsf_ebs2_2_flatmg_snapshot_v2.bin`** (~**4.9 GiB**, **323,954,266** hash rows). Seed: `…/ucsf_ebs2_2_flatmg_snapshot_seed_v1/` (wall **16:27**, RSS **70294 MB**). Replay: `…/ucsf_ebs2_2_flatmg_snapshot_replay_v1/` (wall **7:56**, RSS **48627 MB**; snapshot load **4.9 s**; collapse **71 s**). **raw/filtered `matrix.mtx` byte-identical**. Summary: GeneFull/cells/UMI/saturation all identical; Q30/genome mapping `-nan`/0 on replay (expected, mapping skipped entirely).
- **v2 vs v1 replay improvement:** wall **7:56 vs 13:37** (−42%); snapshot load **4.9 s vs 28 s** (−83%); mapping overhead **0 s vs 350 s** (−100%); RSS **49 GB vs 68 GB** (−28%).
- **Shell hygiene:** seed `RUN_COMMAND.sh` unsets `STAR_SOLO_BRIDGE_HASH_SNAPSHOT_IN` / `_REPLAY_SKIP_READS`; replay unsets `_OUT`.

## Solo Binary Spool UCSF 2M Benchmarks (2026-03-24)

- Corrected UCSF `iPSC2_1/GEX` 2M downsample, `--soloMultiMappers Rescue --soloCrMultimapRescue yes`
- Binary spool worktree baseline runs:
  - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_baseline/`
  - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_baseline_warm/`
- Binary spool on-disk run:
  - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_binaryspool/`
- Experimental in-memory binary spool run:
  - `/storage/100K/ucsf_solo_optimization_20260324/iPSC2_1_GEX_100k_total/`
  - Note: current wrapper script ignored the custom output root and reused the above STAR output path.
- Experimental chunked in-memory binary spool run:
  - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_binaryspool_memory_chunked/`
- Hybrid RAM-first spill-cap validation:
  - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_binaryspool_memory_spill_v1/`
    - `STAR_SOLO_BINARY_SPOOL_IN_MEMORY=1`
    - `STAR_SOLO_BINARY_SPOOL_IN_MEMORY_LIMIT_MB=32`
  - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_binaryspool_memory_spill_1mb_v1/`
    - forced-spill bug discovery run; exposed spill-boundary write bug
  - `/storage/100K/ucsf_solo_binary_spool_20260324/iPSC2_1_GEX_2M_binaryspool_memory_spill_1mb_v3/`
    - fixed forced-spill validation run; exact `Summary.csv` + raw MEX parity
- Full corrected UCSF `EBs2_2` chunked in-memory spool benchmark:
  - `/storage/paper_bench_solo_binary_spool_20260324/ucsf_ebs2_2_chunkedmem/`
- Status: untracked

## Solo overnight UCSF GEX-only no-BAM (`run_ucsf_gexonly_no_bam_benchmark.sh`) (2026-03-26)

- Root: `/storage/solo_overnight_20260326/ucsf_gexonly_no_bam/`
- **Completed — historical vanilla (`7a7fb08`):**
  - `/storage/solo_overnight_20260326/ucsf_gexonly_no_bam/star_vanilla_7a7fb08_retry2/`
  - Binary: `/tmp/star-7a7f-hist-retry/core/legacy/source/STAR` (commit `7a7fb08865edb8aa69285a3a0bc6e14c51feeb45`)
  - `BENCHMARK_SUMMARY.txt`: 32 threads, **13872** filtered cells, wall **1435 s** (~23.9 min), `read_decompress=zcat`
  - `/usr/bin/time -v`: max RSS **~66309 MiB** (~64.7 GiB), exit **0**; `nohup_time.log` shows mapping finished → Solo counting finished → `finished successfully`
  - Do **not** rerun; wrapper + STAR completed successfully (see `AGENTS.md` **Benchmark Hygiene** for completion signals).
- **Completed — CellGENI-style historical replay (`7a7fb08`, exact archived surface):**
  - `/storage/solo_overnight_20260326/ucsf_gexonly_no_bam/star_cellgeni_historical_7a7fb08_rerun_20260403_232313/`
  - Binary: `/tmp/star-cellgeni-7a7fb08-rerun/core/legacy/source/STAR` (commit `7a7fb08865edb8aa69285a3a0bc6e14c51feeb45`)
  - `BENCHMARK_SUMMARY.txt`: 32 threads, **13847** filtered cells, wall **0:22:04.00**
  - `PARITY_vs_CR9.txt`: fresh rerun parity against `/storage/cr9_ebs2_2_benchmark_20260318/cr9_ebs2_2/outs/per_sample_outs/cr9_ebs2_2/count/sample_filtered_feature_bc_matrix`
  - Rerun filtered barcodes are **exactly identical** to archived `star_cellgeni_historical_7a7fb08_truwhitelist_genefullonly_20260326/` (`13847/13847` shared; Jaccard `1.0`)
- **Completed — modern optimized** (repo `core/legacy/source/STAR`, `feature/flex-optimization-using-solo-20260325` build):
  - `/storage/solo_overnight_20260326/ucsf_gexonly_no_bam/star_optimized_current_retry2/`
  - `BENCHMARK_SUMMARY.txt`: 32 threads, **13728** filtered cells, wall **947 s** (~15.8 min), `read_decompress=native_gzip`
  - `/usr/bin/time -v` (`nohup_time.log`): max RSS **~56220720 KiB** (~54.9 GiB), elapsed **~15:47**, exit **0**
  - **CR9 GEX parity (Gene Expression only):** `GEX_PARITY_vs_CR9.txt` (from `scripts/run_ucsf_gexonly_gex_parity_vs_cr.sh`; `report_additional_parity_metrics.py --skip-feature-call-parity`, NXT translation `--translate both`, min 20 counts / 1% cells per gene). CR reference: `/storage/ucsf-full/bench_20260218_dynamic_first/cellranger_runs/cr_full_iPSC2_1_AALG2_crstar32_20260218_205804/`.
  - **Parity headline (read the full report; cell lists differ):** This CR `outs/filtered_feature_bc_matrix/barcodes.tsv.gz` has **7325** barcodes (multi-library count). STAR GEX-only Solo filtered **13728** TRU barcodes. After NXT→TRU translation, **filtered** barcode Jaccard **~0.002** (40 shared); **`filtered_vs_filtered`** per-barcode / per-gene correlations in the report are **not** comparable to the perturb-seq README table (almost no shared filtered cells). More informative slice: **`raw_restricted_to_cr_filtered`** — **5574** common barcodes; per-gene (filtered genes **171**) Pearson **~0.395**, Spearman **~0.488** (still not the full-sample perturb parity surface).
- Status: untracked

## Solo overnight perturb no-BAM (serialized matrix, native `.gz`, 2026-03-26)

All three runs used **`USE_READFILES_ZCAT=0`** (no external `zcat`), **`--outSAMtype None`** where applicable, repo `core/legacy/source/STAR`, 32 threads, executed **serially** on one host.

### UCSF EBs2_2

- Root: `/storage/solo_overnight_20260326/ucsf_perturb_no_bam/`
- **Completed:** `ebs2_2_no_bam_nativegzip_20260326_075154/` (`run_ucsf_ebs2_2_benchmark.sh` `--no-yremove`)
- `BENCHMARK_SUMMARY.txt`: **13,721** cells, wall **1252 s** (~20.9 min)
- `nohup_time.log` (`/usr/bin/time -v`): elapsed **~20:52**, max RSS **~68296484 KiB** (~66.7 GiB), exit **0**

### MSK 30polyKO (3-library)

- Root: `/storage/solo_overnight_20260326/msk_perturb_no_bam/`
- **Completed:** `msk30ko_no_bam_nativegzip_20260326_081323/` (`run_msk_30polyko_benchmark.sh` `--no-bam`)
- `BENCHMARK_SUMMARY.txt`: **30,567** cells, wall **1713 s** (~28.6 min)
- `nohup_time.log`: elapsed **~28:33**, max RSS **~81650380 KiB** (~79.7 GiB), exit **0**

### A375 1k CRISPR 5' GemX

- Root: `/storage/solo_overnight_20260326/a375_perturb_no_bam/`
- **Completed:** `a375_no_bam_nativegzip_20260326_084220/` (`run_a375_benchmark.sh` with `A375_OUTDIR=…`)
- `BENCHMARK_SUMMARY.txt`: **1,187** cells, wall **258 s** (~4.3 min)
- `nohup_time.log`: elapsed **~4:18**, max RSS **~44214344 KiB** (~43.2 GiB), exit **0**

### Script note

- `run_ucsf_ebs2_2_benchmark.sh`, `run_msk_30polyko_benchmark.sh`, and `run_a375_benchmark.sh` honor **`USE_READFILES_ZCAT=0`** to omit `--readFilesCommand zcat` (default remains zcat for paper repro).
- Status: untracked

## Flex No-Align InlineCBCorrection Benchmark (2026-03-26)

- Full SC2300771 sample, `--flexNoAlign 1`, 32 threads
- Tests whether `InlineCBCorrection` H0/H1 hash speeds up mapping vs legacy `matchCBtoWL`
- **Result: 20% mapping regression** (601s vs 501s). More reads captured (+22.5M) but per-read overhead too high.
- v4 run (InlineCBCorrection on): `/storage/flex_snapshot_noalign_csr_20260326/full_v4_cbcorr/`
- v3 run (legacy matchCBtoWL): `/storage/flex_snapshot_noalign_csr_20260326/full_v3/`
- Details: `docs/HANDOFF_FLEX_NOALIGN_SNAPSHOT_HARNESS_20260325.md` § "InlineCBCorrection benchmark"
- v5 run (lean H0 khash replacing binarySearchExact): `/storage/flex_snapshot_noalign_csr_20260326/full_v5_h0hash/`
  - Bit-identical output. No wall-clock improvement — mapping is gzip-I/O-bound, not CB-lookup-bound.
  - Details: `docs/HANDOFF_FLEX_NOALIGN_SNAPSHOT_HARNESS_20260325.md` § "Lean H0 khash"
- Status: untracked

## JAX scRNAseq02 OCM Composite-Barcode Smoke (2026-05-20)

- Harness: `scripts/run_jax_scrnaseq02_ocm_composite_smoke.sh`
- Adapter: `scripts/ocm_composite_adapter.py`
- Runbook: `docs/RUNBOOK_SCRNA_OCM_COMPOSITE_BARCODE_METHOD_20260520.md`
- Default STAR mode: native `--ocmMultiBarcodeMode flex`
  (`CB16+OCM_TAG8` before correction/counting); adapter also supports the old
  helper-only `CB17` fixtures.
- External output roots:
  - `/mnt/pikachu/JAX_scRNAseq02_processed/ocm_composite_smoke_100k_*`
  - `/mnt/pikachu/JAX_scRNAseq02_processed/ocm_composite_smoke_50m_*`
- Status: untracked; do not commit staged FASTQs, STAR outputs, Cell Ranger
  pipestances, materialized MEX outputs, or parity reports.

## TranscriptVB GC Effective Length Smoke

- Harness: `tests/test_transcriptvb_gc_effective_length.sh`
- Output root: `/tmp/star_suite_transcriptvb_gc_effective_length_*`
- Contents: generated two-transcript FASTA, tiny C++ test program, compiled
  helper binary, and `test.log`.
- Status: untracked.

## GenomeGenerate Expected GC Smoke

- Harness: `tests/test_genome_generate_expected_gc.sh`
- Output root: `/tmp/star_suite_genome_expected_gc_*`
- Contents: synthetic genome/GTF, generated STAR index, `transcriptome.fa`,
  `expected_gc.tsv`, and first/second genomeGenerate logs.
- Status: untracked.

## Molecule-first bounded materializer (2026-07-22)

- Harness: `tests/run_molecule_first_materializer_bounded_test.sh`
- Synthetic scratch: `/tmp/star_suite_molecule_first_materializer_bounded.*`
- External 100K equivalence outputs:
  `/mnt/pikachu/molecule_first_materializer_100k_{unsorted,streaming}_20260722_*`
- Full-slide optimized outputs and timing records:
  `/mnt/pikachu/molecule_first_materializer_fullslide_1mm_cr_20260722_*`
- Contents: post-collapse strict, soft-expected, hard, and gated-hard MEX at
  2, 8, and 16 um; private spill files exist only while the process is live.
- Status: untracked; never commit external resolver TSVs, MEX matrices, spill
  records, or timing logs.

## Integrated Visium HD GEX downstream spool (2026-07-25)

- Runbook: `docs/RUNBOOK_VISIUM_HD_GEX_DOWNSTREAM_SPOOL_20260725.md`
- Fresh 100K acceptance roots:
  - `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260725_ovarian_100k_downstream_spool_fail_v1/`
  - `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260725_ovarian_100k_downstream_spool_spill_v3/`
  - `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260725_ovarian_100k_downstream_spool_1t_manyrun_v1/`
  - `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260725_ovarian_100k_downstream_spool_sidecar_v1/`
- Contents: integrated strict, soft-expected, hard, and gated-hard MEX at 2,
  8, and 16 um; run summaries and STAR logs. Private downstream spools and
  `.partial` MEX roots are removed only on successful commit.
- Status: untracked; never commit MEX output, binary spool records, sidecars,
  FASTQs, timing logs, or reference data.

## Native Visium HD Flex spatial families (2026-07-26)

- Runbook:
  `docs/RUNBOOK_VISIUM_HD_NATIVE_FLEX_SPATIAL_FAMILIES_20260726.md`
- Fresh CRC 100K acceptance roots:
  - `/mnt/pikachu/star-spatial/native_flex_tests/20260726_crc_100k_native_spatial_flex_release_1t_memory_v1/`
  - `/mnt/pikachu/star-spatial/native_flex_tests/20260726_crc_100k_native_spatial_flex_release_32t_memory_v1/`
  - `/mnt/pikachu/star-spatial/native_flex_tests/20260726_crc_100k_native_spatial_flex_release_32t_forced_spill_v1/`
  - `/mnt/pikachu/star-spatial/native_flex_tests/20260726_crc_100k_native_spatial_flex_release_32t_memory_repeat_v1/`
- Ordinary integrated-GEX isolation regression:
  `/mnt/pikachu/star-spatial/gex_in_memory_tests/20260726_ovarian_100k_integrated_native_flex_regression_v1/`
- Contents: native Flex spatial-family summaries; strict, soft-expected, hard,
  and gated-hard 2/8/16-micrometer MEX; STAR logs; and deterministic/spill
  comparisons.
- Status: untracked; never commit MEX output, binary spool records, FASTQs,
  timing logs, or reference data.

## Flex gDNA diagnostic 100K acceptance (2026-07-27)

Historical only: the estimator and its source-derived fixtures were withdrawn
from the corrected v1.9.5.a release on 2026-09-27. These results must not be used
as implementation guidance or as evidence of a currently supported feature.

- Runbook: `docs/RUNBOOK_FLEX_GDNA_DIAGNOSTIC_20260727.md`
- Fresh authorized fixture root:
  `/storage/downsampled_100K/SC2300771/results/flex_gdna_100k_20260727_v1/`
- Contents: v3 H0/H1 cache with probe-region metadata; one completed STAR Flex
  run; per-sample and library gDNA diagnostics; MEX outputs; timing, memory,
  binary/cache hashes, and logs.
- Status: untracked. The fixture was executed once; do not rerun it without new
  authorization and do not commit FASTQs, cache binaries, MEX files, or logs.

## Flex 400K-read regression and OrdMag sensitivity (2026-09-08)

- Report, run scripts, and verifiers:
  `/mnt/pikachu/star_suite_paper/analysis/control_400k_reads_recheck_20260908/`
- AWS benchmark output: `/scratch/control_400k_reads_recheck_20260908_v1`
  on `i-06de289faa5d78117` (`uw`, `us-west-2`).
- Inputs: original 100K read pairs per L001–L004 under
  `/scratch/cr9_320k_100k_per_lane_tag_fusion_20260907/fastqs`.
- Current STAR raw MEX exactly matches the historical H1X2 control. All 48
  external caller executions completed; current/prototype callsets agree in
  every paired arm. The separate OrdMag robustness reproducer fails: a
  76-UMI colorectal perturbation changes 4,561 calls, including 4,538 barcodes
  with identical UMI totals. The count-target sensitivity remains unresolved;
  the later quality-ranking change below fixes input-order tie behavior.
- `verify_regression.py` checks completed artifacts without launching a run;
  `check_ordmag_tie_robustness.py` reproduces the known count-only tie failure.
- Keep FASTQs, matrices, ledgers, and binary outputs untracked. A new benchmark
  execution remains subject to the local repeat-authorization policy.

## OrdMag quality ranking and MT score validation (2026-09-08)

- Report, saved source, clean build hashes, unit tests, C API/CLI fixtures, and
  collected regression summaries:
  `/mnt/pikachu/star_suite_paper/analysis/ordmag_quality_ties_20260908/`.
- Remote: `/scratch/ordmag_quality_ties_20260908_v1` on
  `i-06de289faa5d78117` (`uw`, `us-west-2`); eight serial caller runs COMPLETE.
- Both gene-only and MT/gene variants preserve final calls on matched CR L004
  and current full STAR lymph-node controls. Barcode-axis reversal changes zero
  calls; the old caller changed 9,490. Bootstrap count-target sensitivity remains.
- Protocol: `docs/ORDMAG_QUALITY_RANKING.md`. `verify_results.py` validates saved
  results without launching another caller.
- Rejected nearest-whole-tie candidate and its midpoint cliff evidence:
  `/mnt/pikachu/star_suite_paper/analysis/ordmag_ties_20260908/`; remote
  `/scratch/ordmag_ties_20260908_v1`. Do not use it as the accepted fix.
- MT gene IDs were derived from the actual reference GTF; its hash, gene list,
  and exact feature matches are saved with the final results.
- Large matrices, binaries, and barcode ledgers remain untracked. No FDR policy
  or persistent binary matrix cache was changed by this work.

### Native Flex quality-caller integration and L004 (2026-09-08)

- Local report/provenance: `/mnt/pikachu/star_suite_paper/analysis/flex_internal_l004_20260908/`.
- Isolated clean build: `/tmp/flex_internal_l004_20260908_v1`.
- Remote L004 run: `/scratch/flex_internal_l004_20260908_v1`, instance `i-06de289faa5d78117`.
- Valid integration fixture: `fixture_v4` (exact internal/external ledgers, frozen quality caller numerical parity). Earlier `fixture_v1`/`fixture_v2`/`fixture_v3` have degenerate synthetic ambient profiles and are preserved failed fixtures, not L004 executions.
- Exact source snapshot, patch, source/binary hashes, build logs, all five unit tests, fixture logs, SSM payload and execution IDs are retained. Full L004 completed with STAR exit 0. All eight MEX/ledger checks pass and lymph-node internal/external replay is exact. Original wrapper tail-only postcondition was corrected in read-only postprocessing; STAR was not repeated. See README.md and results/.

### Read-to-molecule audit after native L004 validation (2026-09-08)

- Local report, read ledger, all discordant UMI families, production source
  replay and exact coordinate comparison:
  `/mnt/pikachu/star_suite_paper/analysis/l004_read_count_audit_20260908/`.
- Remote: `/scratch/l004_read_count_audit_20260908_v2` on the same instance.
- Scope: existing 400K control (100K read pairs per L001–L004), not full-depth
  L004 read decisions. No STAR execution was repeated.
- Production UMI replay reproduces every actual STAR MEX coordinate/count;
  CR counted read families reproduce the CR MEX. The BAM-enabled and original
  CR controls also have identical count coordinates.
- Net STAR excess 322 = 343 molecules from UMI read-count ties + 33 other
  STAR-only molecules − 54 unmatched-tag CR-only molecules. This audit does
  not change the UMI corrector or cell-caller thresholds.
- Preserve ledgers, matrices, copied source, build identities and archive
  manifests outside git. See `coordinate_replay_validation.json` for the
  exact validation and `README.md` for scope and source trace.

### Full-depth L004 barcode-stage audit (2026-09-08)

- Local: `/mnt/pikachu/star_suite_paper/analysis/l004_barcode_stage_audit_20260908/`.
- Remote: `/scratch/l004_barcode_stage_audit_20260908_v1`, instance
  `i-06de289faa5d78117`; SSM `f7f18a58-06a1-4fa6-9fe0-cd057b7e790a` Success.
- Saved call/rank ledgers plus one streaming CR-MEX totals pass; no caller,
  bootstrap, Monte Carlo, or STAR read-processing rerun.
- Retain `summary.json`, paired `candidate_decisions.tsv.gz`, complete input
  `barcode_membership.tsv.gz`, cached `cr_barcode_totals.tsv.gz`, input hashes,
  source/build identity and archive manifest outside git.
- Candidate sets Jaccard 0.991097; common tested tail has 2,969 CR-input-only
  rescues versus 44 STAR-input-only. Final arm-to-arm Jaccard 0.811365 is a
  different comparator from STAR versus official CR calls (0.833996).

### L004 stage restrictions on unchanged STAR counts (2026-09-09)

- Report and exact restriction lists:
  `/mnt/pikachu/star_suite_paper/analysis/l004_stage_restriction_replay_20260909/`.
- Main remote: `/scratch/l004_stage_restriction_replay_20260909_v2`; SSM
  `a44c08bd-d3c9-4c16-8129-46c6a2704bf9`, Success/exit 0.
- Independent ambient-only control:
  `/scratch/l004_stage_restriction_replay_20260909_ambient_only_v1`; SSM
  `c9865867-7c10-41b3-8a1f-5e8e57985944`, Success/exit 0.
- Existing STAR library functions receive explicit primary, candidate and
  ambient sets. Baseline callset, probabilities and profile reproduce saved
  STAR results exactly. No production caller source or STAR counts changed.
- Ambient-only change improves official-CR Jaccard 0.833996 -> 0.892115.
  Cumulative CR primary/candidate restrictions and logged ambient window reach
  0.911886; reconstructed CR-count-ranked ambient membership reaches 0.919928.
  Native ambient tie-selected identities are unavailable; see report limits.
- `counts_cache/star_l004_ln_raw.h5ad`: raw 707,278-barcode x 18,129-feature
  STAR LN counts; 40,638,363 nonzero coordinates and 54,293,016 UMIs. Complete
  sparse arrays and axes validated after round trip. Hash/S3 provenance is in
  `counts_cache/h5ad_manifest.json`.
- Keep main and ambient-only result archives, full candidate/profile ledgers,
  source/build manifests, and restriction files outside git. The failed v1
  adapter validation used a different RNG seed, stopped before restricted
  arms, and is preserved separately; v2 matches the existing API seed 1.

### L004 OrdMag controls with fixed ambient (2026-09-09)

- Report, exact primary restrictions, candidate ledgers and paired transition
  analysis: `/mnt/pikachu/star_suite_paper/analysis/l004_ordmag_fixed_ambient_20260909/`.
- Two serial primary-set controls completed at
  `/scratch/l004_ordmag_fixed_ambient_20260909_v1`, SSM
  `9089bde5-7106-424d-8960-d3e4814ae8fe`, Success/exit 0. Same STAR counts,
  ambient [90,000,180,000), 38,404 candidates and FDR 0.01 throughout.
- STAR-ranked 5,773 primaries: final 17,373, shared official CR 16,887,
  missed 1,286, extras 486, Jaccard 0.905032. This removes 352 extras and
  73 official cells from the saved fixed-ambient baseline. Reconstructed
  CR-ranked 5,773 primaries reach 0.906398. The target is a diagnostic control,
  not a production default. See README for native primary tie ambiguity.
- New count-only OrdMag trace on CR totals restricted to STAR features:
  `/scratch/l004_ordmag_projected_counts_20260909_v1`, SSM
  `10f71a2b-929c-4bf3-8525-da1b34adc555`, Success/exit 0; recovered estimate
  6,210, retained target 6,513. Reuses unchanged STAR estimator, 180,000 input
  barcodes and 48 bootstrap workers; no final-cell calling on this input.
- `archive.json`, `projected_archive.json`, source/build manifests and
  `projected_trace_execution.json` retain hashes, S3 locations and completion
  evidence. `paired_effects.json` and transition TSVs isolate primary demotion
  from BH changes with unchanged common-tail raw p-values. No production
  caller source changed or identical benchmark was repeated.

### CR OrdMag parameter distribution and final-cell reconciliation (2026-09-09)

- Report: `/mnt/pikachu/star_suite_paper/analysis/l004_umi_expected_cells_20260909/`.
- Read-only audit of all eight native CR raw H5 matrices, runtime logs and
  public documentation. Remote `/scratch/l004_cr_ordmag_distribution_20260909_v2`,
  SSM `8f3e52e9-1c26-4189-b418-b2451c7c85dc`, Success/exit 0 and COMPLETE.
- All-eight filtered-H5 count reconciliation SSM
  `7e2bccb0-917f-4493-a630-f4351c9811a9`, Success: final L004 CR count 253,873,
  exactly matching the saved oracle. Logged OrdMag parameters sum to 128,053;
  those parameters must not be labeled the final recovered-cell total.
- `cr_distributions_completed/` stores complete barcode-axis and UMI-total
  `.npy` caches, matrix hashes, sample log mappings and statistics. All
  717,686 nonzero lymph-node totals exactly match the earlier cached CR MEX.
- `cr_stage_reconciliation.json`, `cr_distribution_comparison.tsv`, rank-curve
  PNG/PDF and `distribution_summary.json` separate parameter, initial-call,
  tail-rescue and final-cell comparisons. Initial counts remain unavailable
  for two samples; do not substitute final counts or approximations.
- No production source or expected-cell allocation policy changed. Prepared
  STAR raw-MEX counter was not executed. Preserve execution/setup records,
  result archive and `cr_distribution_archive.json` outside git.

### L004 median-budget OrdMag-only experiment (2026-09-09)

- Report and results: `/mnt/pikachu/star_suite_paper/analysis/l004_median_budget_ordmag_20260909/`.
- User-defined expected inputs sum to 48,000, proportional to median UMI among
  all >=500-UMI barcodes, separately calculated from each matrix. This is only
  an OrdMag input budget; it does not cap primary or final calls.
- Sixteen distinct serial arms completed once at
  `/scratch/l004_median_budget_ordmag_20260909_v1`; SSM
  `c64dc360-48d5-41d4-9bab-36a44944b62f`, Success/exit 0, with root and per-arm
  COMPLETE files. Eight STAR quality inputs and eight CR-count controls use
  the unchanged STAR OrdMag library. No tail rescue or production source edits.
- LN primary STAR/CR-count calls: old 6,912/5,222; new 4,747/4,673. Primary
  Jaccard improves 0.747156 -> 0.950714. Native CR logged 5,773 primaries and
  remains a separate comparator. Total new primaries: STAR 82,563, CR-count
  83,306; pooled Jaccard bounds 0.980525–0.980927. No final-cell inference.
- `summary.json`, `primary_comparison.tsv`, `primary_jaccards.tsv`, all eight
  STAR primary lists, allocations, input/build hashes, execution logs,
  driver/wrapper/analysis scripts and unchanged-source validation are retained.
  CR quality keys are unavailable; reported overlap bounds cover every UMI
  boundary-tie choice. LN's new overlap is exact because its boundary is unique.
- Result archive SHA-256:
  `086022dffa87c50613310f41e03417895d2fa64023e265e9e88c4e1ba2058c10`.
  S3 location is recorded in `archive.json`; review files in
  `review_archive.json`. Reuse saved results instead of repeating a caller run.

### L004 LN final calls with median-budget STAR primaries (2026-09-09)

- Report and transition ledgers:
  `/mnt/pikachu/star_suite_paper/analysis/l004_median_budget_final_20260909/`.
- One new final-cell arm uses the exact saved 4,747 STAR primaries, cached STAR
  LN counts, unchanged 38,404-candidate pool, fixed [90,000,180,000) ambient,
  and the existing 10K MC / seed 1 / 8-thread / BH FDR 0.01 tail caller.
- Final Jaccard against official CR decreases 0.892115 -> 0.889545: 17,016
  calls, 16,566 shared, 1,607 missed, 450 extras. The new set removes 394
  official cells and 388 extras. Of the 394 official losses, 338 are demoted
  primaries rejected by the tail and 56 are common-tail losses after BH with
  identical raw p-values. Earlier STAR-quality 5,773-primary control: 0.905032.
- Remote `/scratch/l004_median_budget_final_20260909_v1`; SSM
  `8e80e78f-d66a-4b52-97fa-69edaa5406a3`, Success/exit 0 with wrapper COMPLETE.
  Result archive SHA-256:
  `25cc5c0101cff4203684a7db1f8fed0db8f10841082e0ef9a587f3bb34770ee6`.
  Hashes and S3 locations are recorded in `archive.json` and `review_archive.json`.
- Scope is LN final cells only. Counts/profile/likelihoods and common-tail
  raw p-values validated unchanged. No production source edit, MEX reread,
  alignment, OrdMag rerun or baseline caller rerun.

### L004 56,000 median budget: 3,500 per tag hypothesis (2026-09-09)

- Report: `/mnt/pikachu/star_suite_paper/analysis/l004_median_budget_56000_20260909/`.
- Same candidate-median weights and cached inputs as the 48,000 experiment;
  expected-input sums change to 56,000. Sixteen new OrdMag arms plus one new
  STAR LN final-cell arm completed serially once with unchanged caller binaries.
- LN: STAR/CR-count primaries 5,468/5,308, primary Jaccard 0.941622. Final
  official-CR Jaccard 0.903060, versus 0.889545 at 48,000 and 0.892115 for
  original automatic OrdMag with the same fixed ambient. Final STAR cells
  17,281; shared 16,824; missed 1,349; extras 457. Relative to 48,000: +258
  official cells and +7 extras. Earlier 5,773-primary restriction remains 0.905032.
- All-eight primary totals STAR 88,232 / CR-count 88,857; pooled Jaccard
  bounds 0.978714–0.979400. Final-cell testing covers LN only. Counts, profile,
  candidates, likelihoods and common-tail raw p-values validated unchanged.
- Remote `/scratch/l004_median_budget_56000_20260909_v1`; SSM
  `dfc1fa0f-2614-4738-845e-d02bb2fb6b36`, Success/exit 0 and wrapper COMPLETE.
  Result archive SHA-256:
  `b03da78a7d35b727dc159b2b10327bc7f25970be083e1b42805b2c1becfca208`.
  S3 locations and review archive hashes are in `archive.json` and
  `review_archive.json`. Preserve exact input allocation, saved lists, metrics
  and transition ledgers; no identical caller repeat is authorized.
- This tests a user-defined expected-input scale, not CR internals. No count
  normalization, production source change or adopted general Flex default.

### L004 LN OrdMag control at native CR expected input 5,718 (2026-09-09)

- Report: `/mnt/pikachu/star_suite_paper/analysis/l004_ordmag_native_expected_control_20260909/`.
- One new unchanged STAR OrdMag execution on the same top-180K CR totals,
  with explicit expected input 5,718 from the native runtime log. Returns
  5,889 primaries versus native CR 5,773 (+2.01%). At the saved 48,000-budget
  expected input 4,469 it returned 4,673 (-19.05%). Large deficit removed by
  matching expected input; percentile/divisor/bootstrap settings unchanged.
- Remote `/scratch/l004_ordmag_native_expected_control_20260909_v1`; SSM
  `dbb06b95-d19b-429a-a245-52929e57a926`, Success/exit 0 and COMPLETE.
  `control_result.json` contains full execution/diagnostic/log evidence;
  SHA-256 `f64f27cd3488523235c29f195fefff644fff390f987f0a2abc79893c7f9d7a15`.
  S3 locations are in `archive.json` and `review_archive.json`.
- CR-median allocation maps that expected input to 61,409.48 total budget,
  or 3,838.09 per tag. This is an LN calibration point, not a universal CR
  default. No tail execution, new count cache, source change or identical rerun.

### L004 direct OrdMag objective sweep (2026-09-09)

- Report: `/mnt/pikachu/star_suite_paper/analysis/l004_direct_ordmag_formula_20260909/README.md`.
- Sixteen serial standalone numerical evaluations completed once, exit 0 and
  wrapper COMPLETE. User formula: every integer N=2..45,000, linear 99th
  percentile, strict UMI > m/10, no bootstrap. No production caller execution.
- LN has seven exact zero-loss CR minima (4,682–7,033) and five STAR minima
  (4,615–7,842), so this formulation does not select a unique expected N.
  Native logged N remains 5,718; native primary count remains 5,773.
- Representative smallest-minimum primary sets give LN STAR/CR Jaccard
  0.975983, with 4,615/4,682 primaries. Pooled all-eight Jaccard 0.985015.
  No tail run or final-cell improvement claim. Full 24bp identities retained.
- `results/summary.json`, full `.npz`/`.tsv.gz` curves, primary sets, numerical
  script, objective PNG/PDF, manifests and wrapper logs are retained. All
  tested STAR cutoffs exclude omitted ranks beyond the cached top 180,000.
- All nine previously tracked production/test/doc hashes remain unchanged.

### L004 native OrdMag N/loss parameter audit (2026-09-09)

- Report: `/mnt/pikachu/star_suite_paper/analysis/l004_ordmag_parameter_audit_20260909/README.md`.
- Native LN log explicitly reports N=5,718 and loss 0.004181068568834495.
  Direct raw-count loss 24.331759 was not a validated reproduction of that
  logged quantity; do not infer a contradiction in CR's objective from it.
- Fresh raw-H5 totals and barcode axis exactly match the cached raw data.
  Raw totals reproduce native eligible count 38,749 and boundary 1,765.
  Validated included-feature mask (18,129 genes) gives direct loss 31.440364;
  percentile/rounding variants do not recover the native N/loss pair.
- Four generic LN bootstrap/search controls and seven other-sample controls
  completed once, serially. LN was reused in the all-eight comparison.
  Mean optimized loss can be small while raw loss at mean N is large. Other
  seven N estimates are within 0.7% of native; LN 5,127 differs from 5,718.
  Aggregation is a supported hypothesis, not identified CR internals.
- Authoritative cached totals: `corrected_feature_totals/`; corrected SSM
  `198722fc-a248-4bde-8163-2bdb76d8e1db`, Success/exit 0 and COMPLETE.
  Corrected archive SHA-256:
  `291106bfe91d5dfd4555f4493cff8c75b099eac9d80835df8f2e8ab3669e3443`.
  Earlier extraction/recovery artifacts contain superseded target-set metadata;
  see report for the serialization and byte-encoded index correction.
- No production caller, tail, alignment, source change or identical caller rerun.

### L004 STAR lymph-node aggregated OrdMag estimate (2026-09-09)

- Report: `/mnt/pikachu/star_suite_paper/analysis/l004_star_aggregation_estimate_20260909/README.md`.
- One new generic diagnostic on complete STAR LN cached totals: expected
  N=7,930; mean optimized loss 0.003390498; replicate-N SD 6,491.26. Saved
  CR same-procedure comparator reused: N=5,127 / loss 0.003740071. Native
  logged CR N remains 5,718. This does not resolve the expected-count gap.
- Direct threshold at the new STAR N retains 7,873 barcodes, cutoff 1,455
  UMIs. This direct F is distinct from an internal count-bootstrap result.
- `results/summary.json` preserves full replicate traces and input hashes;
  `star_ln_all_nonzero_totals.npy` caches all 707,278 sorted nonzero totals;
  `direct_threshold_primary.txt` preserves full 24bp identities.
- Wrapper exit 0 and COMPLETE. LN only; no tail, alignment, MEX reread,
  production source change or identical caller repeat.


## Full 320K Flex feature-universe / occupancy benchmark (2026-09-09)

- Local source snapshot, build, tests, reports and provenance:
  `/mnt/pikachu/star_suite_paper/analysis/full320k_feature_occupancy_benchmark_20260909/`
- Cloud runs and binary count caches:
  `/scratch/full320k_feature_occupancy_20260909_v1/` on `i-06de289faa5d78117`.
- Durable results:
  `s3://star-suite-320k-benchmark-alt-171440768238-us-west-2-20260904/analysis-tools/full320k_feature_occupancy_20260909_v1/results/`
- Report: `docs/HANDOFF_FULL320K_FLEX_FEATURE_OCCUPANCY_BENCHMARK_20260909.md`.
- One CBQ and one BGZF full run; no STAR genome-index load, BAM, or decision sidecar.
- Production source changes remain in the isolated snapshot; `benchmark_only.patch`
  passes an apply check against the primary checkout.

## JAX Simple-ED primary UMI floor regression (2026-09-09)

- Artifacts and reusable binary matrix cache:
  `/mnt/pikachu/star_suite_paper/analysis/jax_simpleed_floor_regression_20260909/`.
- Report: `docs/HANDOFF_JAX_SIMPLE_ED_FLOOR_REGRESSION_FIX_20260909.md`.
- Fresh baseline and corrected caller builds; one serialized replay each on
  the complete saved JAX CBQ no-align raw MEX. No reference-index load, read
  ingestion, BAM, sidecar, deprecated-probe run or performance benchmark.
- Baseline exactly reproduces all sixteen saved stage counts and final full
  barcode identities. Corrected real-sample stage diagnostics are byte-identical
  before occupancy. Unused-tag final calls: 71,677 to 2; real-sample occupancy
  removals: 588 to 12; 576 real identities restored and no newly lost identities.
- All six shared caller tests and the expanded internal grouped Flex fixture
  passed. `primary_floor.patch` contains the narrowly scoped production fix;
  `baseline_jax/` and `fixed_jax/` contain complete stage diagnostics and calls.

## Full 320K hybrid lymph calls with global occupancy (2026-09-09)

- Report and artifacts:
  `/mnt/pikachu/star_suite_paper/analysis/full320k_hybrid_occupancy_20260909/`.
- Fresh floor-corrected caller reconstructs seven missing pre-occupancy sets
  from the existing raw HDF5 cache; original lymph pre-calls are reused.
  Original full-library occupancy reproduces all eight final identity sets.
- Substitute saved hybrid lymph calls and refit production occupancy across
  all sixteen tags. Lambda changes from 2.295900 to 2.323956/2.325121; cutoff
  remains 8. Fixed-stage/automatic hybrid lymph post-occupancy Jaccards are
  0.962084/0.956683; 377/381 lymph removals, none CR-matching.
- Pooled Jaccards: matched baseline 0.954406, fixed-stage hybrid 0.964547,
  automatic hybrid 0.964052. Other samples' pre-calls are held fixed.
- Cloud: `/scratch/full320k_hybrid_occupancy_20260909_v1` on
  `i-06de289faa5d78117`; successful SSM execution and verified result archive.
  No read ingest, reference-index load, BAM, sidecar or STAR-only deprecated
  quantification was run. This remains an explicitly hybrid diagnostic.

## Full 320K deprecated-feature hybrid test across all samples (2026-09-09)

- Report, summaries, exact callsets and verification:
  `/mnt/pikachu/star_suite_paper/analysis/full320k_all_samples_deprecated_20260909/`.
- Three matched arms across all eight samples, all at 100K simulations:
  active-only control, hybrid with fixed starting stages, and hybrid with
  automatic stages. Seven samples required 21 serial new caller executions;
  three validated 100K lymph arms were reused. Each arm refits occupancy
  across the complete sixteen-tag library.
- Pooled post-occupancy Jaccards: 0.954180 active, 0.965767 hybrid fixed,
  0.973943 hybrid automatic. Automatic improves all eight samples; fixed
  stages regress in colorectal. Automatic CR misses fall 7,813 to 337;
  CR-absent calls rise 7,438 to 8,360. Precision decreases 0.2189 percentage
  points while recall increases to 99.8964%.
- Fitted lambda changes 2.296316 to 2.356127 for automatic hybrid; cutoff
  remains 8. Occupancy removes 4,520 calls, none CR-matching. Minimum final
  included-export UMIs is 114; no calls below 100 in any arm.
- All original STAR active counts remain identical. Added 542 deprecated
  feature rows come from CR output HDF5s and remain excluded from the
  18,129-feature export universe. This is a labeled hybrid diagnostic,
  not independent STAR deprecated-probe quantification.
- Cloud root: `/scratch/full320k_all_samples_deprecated_20260909_v1` on
  `i-06de289faa5d78117`. Durable S3 prefix:
  `s3://star-suite-320k-benchmark-alt-171440768238-us-west-2-20260904/analysis-tools/full320k_all_samples_deprecated_20260909_v1`.
- SSM `c3cc41b9-bb6a-4a1c-8fc2-22144926ebec`, Success/exit 0. Archive SHA-256:
  `e12a58534f575c9fc51a3de9d19d33cca5ded9840b037dd73287766e543b3bf2`.
- Source manifest and all pre/post full barcode metrics independently
  verified locally. No read ingest, genome-index load, BAM, sidecar,
  production source change or Cell Ranger source inspection.

## Full 320K STAR deprecated-feature integration (2026-09-09)

- Main source and tested executable updated. Report:
  `docs/HANDOFF_FULL320K_STAR_DEPRECATED_20260909.md`; invocation:
  `docs/FLEX_MODEL_FEATURES.md`.
- Local source snapshot, implementation patch, build/tests, binary backup,
  verified results, and per-sample comparisons:
  `/mnt/pikachu/star_suite_paper/analysis/full320k_star_deprecated_20260909/`.
- One full CBQ and one full BGZF cloud execution, serialized at 48 threads,
  100K simulations, diagnostics on, no genome-index load, BAM or decision
  sidecar. Each processes 7,303,142,230 pairs; times 1,217.150 / 1,452.071 s,
  peak RSS 138.852 / 139.944 GiB. Raw coordinates and all callsets are exact
  between formats.
- STAR independently quantifies 542 deprecated features from reads, using
  623 added public-panel probe parents. Model/export features: 19,068 / 18,129.
  No CR counts enter the model. The original active counts lose only 639
  UMIs over 628 coordinates out of 1,283,927,962 prior active UMIs.
- All eight samples improve against the matched 100K active-only control.
  Pooled Jaccard 0.954180 → 0.973961; lymph 0.862962 → 0.957777. CR misses
  7,813 → 331; CR-absent calls 7,438 → 8,360. Pooled cell/gene UMI Pearson:
  0.999980266 / 0.999999663.
- Occupancy lambda 2.356086655, cutoff 8; 4,520 removals, zero CR matches.
  Minimum included-export UMIs 114; zero exports below 100. Shared caller
  tests and actual CBQ/BGZF fixtures cover unused deprecated-only low-count
  tags and preserve the primary-floor regression fix.
- Cloud root: `/scratch/full320k_star_deprecated_20260909_v1` on
  `i-06de289faa5d78117`. Durable S3 prefix:
  `s3://star-suite-320k-benchmark-alt-171440768238-us-west-2-20260904/analysis-tools/full320k_star_deprecated_20260909_v1/`.
  Ten binary matrix caches and the compressed probe cache have separate
  SHA-256 archive manifests.
- Benchmark SSM `5cf319cb-dbc2-4d46-a32c-f98109756865`; analysis SSM
  `60cbe7f6-ff96-4a91-a499-cae99bfd19c6`; archive SSM
  `3930a434-dde1-454e-b5e3-264c1692468c`: all Success/exit 0.
  Compact archive SHA-256:
  `16c612747689b44ebad11d46eb3e4a7da98bd356a63b95d58651c38a25141a8f`.
  Installed STAR SHA-256:
  `1b7fc3f961fbccae2ef3b84e67bdaec9c20b487b1d162974a764d7657bc622ec`.
- Existing unrelated edits preserved; no successful dataset/caller execution
  repeated, no commit/merge and no Cell Ranger source inspection.

## Flex cache loader sort removal (2026-09-10)

- Local report, instrumented source, completed cloud profiles, production
  patch, and FASTQ/CBQ loader verification:
  `/mnt/pikachu/star_suite_paper/analysis/flex_cache_startup_20260910/`.
- Serial isolated loader executions on `i-06de289faa5d78117` with the
  316,072,780-record deprecated-complete cache: removing the three loader
  sorts reduced instrumented load from 148.479 to 110.745 seconds (25.41%).
  Both profiles used a warm OS page cache; these are not full STAR timings.
- H0 hash reserve/populate costs about 0.03 seconds for 54,580 unique keys;
  H1/DENY map population remains 87.55 seconds for 315,199,500 entries.
  The persisted file currently stores records, not runtime hash buckets.
- Sorted writer/loader and classification fixtures passed once each for
  FASTQ and CBQ modes. The installed STAR binary is unchanged.
- Completed phase logs, sources, metadata and success markers are under
  `s3://star-suite-320k-benchmark-alt-171440768238-us-west-2-20260904/analysis-tools/flex_cache_startup_20260910_v1/completed/`
  and the sibling `flex_cache_startup_20260910_nosort_v1/completed/` prefix.

## Stored Flex khash and half-probe benchmark (2026-09-10)

- Report: `docs/benchmarks/FLEX_KHASH_HALF_PROBE_20260910.md`.
- Source snapshots, builds, tests, prior binary, completed cloud results and
  command records: `/mnt/pikachu/star_suite_paper/analysis/flex_khash_20260910/`.
- Production uses persisted full-probe khash; half-probe replacement remains
  a benchmark prototype. All 316,072,780 cache records and four million real
  read windows have zero recorded decision differences between methods.
- CBQ classification times (4M windows): old 0.596937 s, stored khash
  0.544574 s, half hashes 0.187824 s. FASTQ: 1.196820 / 1.060840 / 0.566410 s.
  Warm-cache classifier microbenchmarks, not complete STAR timings.
- Full STAR CBQ/BGZF fixtures each ran once with the changed binary and
  packed cache: raw counts and all eight cell calls exactly match prior
  results, without index loading, BAM or decision sidecars.
- New installed STAR SHA256:
  `dca77afeb1d6e57c36d98b24806c2d0962ffb0304a855a7ef0addd9e649e8790`.
- S3 bucket `star-suite-320k-benchmark-alt-171440768238-us-west-2-20260904`,
  `analysis-tools/` prefixes: `flex_khash_20260910_v1`,
  `flex_pair_benchmark_20260910_v2`, `flex_pair_ascii_20260910_v3`, and
  `flex_khash_star_fixture_20260910_v1`. Each has completed output/metadata.

## Production half-probe khash and L004 regression (2026-09-10)

- Report: `docs/benchmarks/FLEX_HALF_KHASH_L004_20260910.md`.
- Local source manifests, clean build, unit tests, launch scripts, completed
  metrics and prior binary: `/mnt/pikachu/star_suite_paper/analysis/flex_half_production_20260910/`.
- Cloud root: `/scratch/flex_half_production_20260910_v1/` on
  `i-06de289faa5d78117`. Instance remains running.
- One execution per arm, 1,823,648,323 L004 read pairs, 48 threads, cold OS
  cache, deprecated-complete model, no genome index/BAM/decision sidecar:
  full-khash CBQ 524.44 s / 93.36 GiB; half-khash CBQ 522.28 s / 75.11 GiB;
  half-khash BGZF 1030.83 s / 75.90 GiB. No full-khash BGZF control was run.
- All raw and per-sample filtered matrix coordinates, axes, aggregate read
  classifications and 249,194 called cell identities match across the arms.
  Global raw matrix: 499,298,264 entries, 809,101,584 UMIs.
- Cold actual-loader initialization: full 2.36048 s versus half 0.148786 s.
  Compact cache: 331,268,096 bytes, SHA256
  `801fc6143a383b6a94c55307f816bf824c7a9c685d3049405b2ffcc4d72db296`.
  Conversion verified all source records and every generated half-variant pair,
  then reopened and compared the stored tables byte-for-byte.
- Existing L004 caller discrepancies are preserved: pooled CR cell Jaccard
  0.934732, LNReactive 0.821884; pooled UMI Pearson 0.999989 and count-weighted
  Jaccard 0.994396 on shared calls. Only CR output data were inspected.
- Installed production STAR SHA256:
  `6d9a3dd888248eeb7c79af021a0aad7562dd62219054831981a89e3323a4f3d1`.
  Backup: local artifact `STAR.before_half` (prior full khash).
- S3 bucket `star-suite-320k-benchmark-alt-171440768238-us-west-2-20260904`,
  prefix `analysis-tools/flex_half_production_20260910_v1/`: compact cache,
  paired configuration, binaries/sources, completed reports and matrices.
  `ARCHIVE_COMPLETE.json` records persistent data artifacts. Filtered STAR/CR
  matrices have compressed H5 caches; one global raw MEX archive covers the
  count-identical STAR outputs.
- The first comparison script expected per-sample raw directories absent from
  this configuration. It resumed after correcting the path list and retained
  the successful global-raw comparison. No STAR execution was repeated.


## Parallel tag-aware Flex sample calling (2026-09-10)

- Report: `docs/benchmarks/FLEX_PARALLEL_CALLER_L004_20260910.md`.
- Local sources, clean build, tests, logs and prior binary:
  `/mnt/pikachu/star_suite_paper/analysis/flex_caller_parallel_20260910/`.
- Cloud root: `/scratch/flex_caller_parallel_20260910_v1/` on
  `i-06de289faa5d78117`; instance retained.
- Eight sample groups run concurrently with six workers each. Paired tags
  remain in one model; all groups finish before joint occupancy. Bootstrap
  random streams are preserved under a separate execution-worker cap.
- Five local test executables and fresh full-STAR CBQ/BGZF fixtures passed.
- L004 CBQ (1,823,648,323 pairs, 48 threads, cold cache): 428.95 s / 75.73 GiB
  versus the saved serial 522.28 s / 75.11 GiB. Caller phase: 328 -> 244 s.
- All nine matrices, 249,194 cell identities, read classifications and stage
  summaries match exactly. All 57 caller diagnostic files match, excluding
  only the changed `mc_threads` JSON field. Occupancy still removes 3,348 calls.
- No BAM, per-read sidecar, alignment or reference loading. Caller diagnostics
  enabled. No whole-L004 BGZF repetition for this caller-only change.
- Completion: `BENCHMARK_COMPLETE.json`, `VALIDATION_COMPLETE.json`.
- S3: existing bucket `star-suite-320k-benchmark-alt-171440768238-us-west-2-20260904`,
  prefix `analysis-tools/flex_caller_parallel_20260910_v1/`. Identical matrices
  reuse the durable `flex_half_production_20260910_v1` archive; new logs,
  diagnostics, manifests, source, binary and hashes are archived separately.
- The validated binary is installed. `STAR.before_parallel` preserves its
  predecessor. Source changes remain uncommitted.


## OrdMag sort reuse and shared caller permits (2026-09-10)

- Report: `docs/benchmarks/FLEX_ORDMAG_SORT_PERMITS_L004_20260910.md`.
- Local: `/mnt/pikachu/star_suite_paper/analysis/flex_ordmag_sort_permits_20260910/`.
- Cloud: `/scratch/flex_ordmag_sort_permits_20260910_v1/`, instance retained.
- Sorting once preserves trial arithmetic and bootstrap draws. Shared permits
  let active samplers borrow returned workers within the 48-thread budget.
- L004 CBQ, 1,823,648,323 pairs: previous fixed caller 428.95 s / caller 244 s;
  sort-once fixed shares 211.72 s / caller 28 s; sort-once + permits
  201.90 s / caller 18 s. Final peak RSS 76.02 GiB.
- Both new arms exactly match all nine matrices, 249,194 cell identities and
  57 caller diagnostics (only MC worker metadata excluded). Stage summaries,
  read classifications and occupancy decisions remain identical.
- Five sort-only and seven final test executables pass. Fresh full-STAR CBQ
  and BGZF fixtures pass for each binary; no full-L004 BGZF repetition.
- Cold cache, runs serialized; no BAM, per-read sidecar, alignment or reference
  loading. Caller diagnostics enabled. No application execution repeated.
- Completion: each arm's `BENCHMARK_COMPLETE.json`, `VALIDATION_COMPLETE.json`.
- S3: existing bucket `star-suite-320k-benchmark-alt-171440768238-us-west-2-20260904`,
  prefix `analysis-tools/flex_ordmag_sort_permits_20260910_v1/`.
- Validated final binary installed; `STAR.before_sort_permits` preserves the
  predecessor. Code remains uncommitted.

## Release 1.9.0 generated-default header regression (2026-09-10)

- Fixture: `python3 tests/test_parameters_default_generation.py`.
- Covers stale headers with equal source-archive timestamps, preserving the
  mtime of matching headers, older-timestamp changed input, and failed-generator
  atomicity/temporary cleanup.
- Local evidence: `/mnt/pikachu/star_suite_paper/analysis/release_v190_20260910/parameters_generation_test.log`
  and `stale_parameter_header_evidence.json`. Regenerated defaults match the
  full-set benchmark build's header byte-for-byte (SHA-256
  `033bba5177e252ebfd8bcf6a4067bd6a4eb14e455670af71d11eb6b86a2886d4`).


## PF native BGZF (2026-09-10)

- Evidence and isolated branch checkout:
  `/mnt/pikachu/star_suite_paper/analysis/cross_module_performance_20260910/`.
- Baseline master: `9e146eef20080108cc075a977938757f90221dbc`.
- `01_pf_bgzf_tests`, `03_pf_cli_gates`, `04_final_validation`,
  `06_cli_multisample_failure`: input hashes, per-arm commands/exit status,
  exact keyed count comparisons, native error/permit tests and CLI coverage.
- `02_a375_pf_100k`: 200,000 pairs; exact counts, no timing improvement.
- `05_a375_pf_full`: all 9,748,584 A375 CRISPR feature pairs;
  exact 3,218,159 UMIs, 110,772 barcodes, 124,871 occupied matrix entries.
  PF API whole-process 28.2722 s baseline / 25.5696 s native BGZF;
  max RSS 1,554,892 / 1,593,580 KiB. Same input files and 8-CPU affinity,
  serialized single runs; conversion excluded. No GEX/BAM/sidecar/cell calling.
- The failed standalone explicit-lane-list baseline is retained separately
  and is not a performance result.
- Reproduction: build `tests/pf_bgzf_harness` with
  `make -C core/features/process_features ../../../tests/pf_bgzf_harness`;
  use `tests/run_pf_bgzf_tests.py --binary ... --baseline ... --out FRESH_DIR`
  and optionally `--cli ...`. The baseline is a harness linked to the frozen
  PF library with `-DPF_BGZF_BASELINE`; do not substitute the changed library.
  `--resume` reuses completed logs and never reruns a completed arm.
- See `docs/HANDOFF_PF_BGZF_PHASE1_20260910.md` and the parent cross-module runbook.

## Cross-module performance runbook (2026-09-10)

- Source: `perf/cross-module-bgzf-callers`, based on `9e146ee`.
- Report: [cross-module results](../docs/benchmarks/CROSS_MODULE_PERFORMANCE_20260910.md).
- Evidence root: `/mnt/pikachu/star_suite_paper/analysis/cross_module_performance_20260910`.
- Full PF library: `05_a375_pf_full` (9,748,584 pairs, raw coordinate/statistic parity).
- Core reader compatibility: `phase3_tests`, `final_gates` (including expected input errors and saved failed fixture commands).
- Shared caller: `phase456_tests/a375_detected` contains a one-time detected-column MEX plus `counts.npz`; `detected_runs` holds exact old/MC8/MC3 comparisons on 7,533,915 entries.
- SLAM caches and component VB: `kernel_gates`, `vb_saved`, `integrated_runs`, `followup_integrated`. Saved full bulk EC input remains at `/storage/fqgzip-public-benchmark/runs/transcriptvb_sidecar_full_3dcbac1_20260806_v1/candidate/SRR4422207.transcriptvb.stvb`.
- OCM materialization: `kernel_gates/ocm_native_*` and `ocm_large`; the larger fixture uses unchanged real A375 counts with explicitly synthetic OCM tag suffixes, not biological OCM assignments.
- Full input/reference provenance, frozen binaries and build logs remain under the same evidence root. Failed comparisons are retained alongside corrected source executions. Read each wrapper's completion record and the final acceptance report; a zero process exit alone did not detect the original nonfatal PF pre-MEX failure.
- No Cell Ranger source was read. No cloud resources or release artifacts were created for this runbook.

## OCM direct count routing (2026-09-10)

- Report: [OCM direct-count results](../docs/benchmarks/OCM_DIRECT_COUNTS_20260910.md).
- Evidence: `/mnt/pikachu/star_suite_paper/analysis/ocm_direct_counts_20260910`.
- `bin/` holds frozen final STAR/OCM harnesses; `regression_accepted/` holds exact-output and malformed-input gates; `STORE_COMPLETE.json` records the ASan/UBSan count-store test.
- `native_accepted`, `native_default_accepted`, `existing_accepted`, and `existing_control` retain native/materialization outputs, commands, binary hashes and wall/CPU/RSS/I/O measurements. `ACCEPTED_LARGE_RESULTS.json` is the final comparison record.
- The large input reuses real A375 counts and explicitly synthetic OCM sample suffixes from the prior cross-module fixture. The existing-call arm uses the prior caller's 1,188 global calls. See `large_inventory.json` and `existing_inventory.json`.
- No reference index, alignment, BAM, sidecar, cloud job or new release was needed. Reuse saved controls; the regression runner accepts `--saved-native`, `--saved-existing`, and `--saved-ordered`.
# A375 hierarchical permit validation (2026-09-11, development)

- Runbook: `docs/RUNBOOK_ADAPTIVE_PERMIT_BALANCING_A375_20260911.md`.
- Historical command/log manifest: `docs/ADAPTIVE_PERMIT_A375_REFERENCE_RUNS_20260911.json`.
- Artifact root: `/home/lhhung/pf_larry_regression_20260911/hierarchy/`.
- `step1/`: clean accounting build and permit tests; `step2/`: initial hierarchy build,
  controller/input tests and pre-worker parameter-conflict rejection.
- `a375_inner_off/`, `a375_inner_on/`: completed full A375 same-binary comparison,
  191.9031/189.6228 s wrapper wall and 25.451/26.2649 s feature API. Each retains
  `execution.json`, exact argv/environment, binary/source hashes and patch, GNU time,
  stdout/stderr, process-tree CPU samples and biological outputs. On arm has
  `out/PermitHierarchy.tsv` at 250 ms resolution.
- `a375_inner_comparison.json`: strict parity failed for one raw feature UMI at
  `IL1B_sg2_HEK / GGGTCAGCACCTCACT`; GEX, filtered matrices and guide calls match.
  This entry was also the residual in the pre-hierarchy March comparison. The later
  zero-N and learning-order diagnostics below identify defects before merge/gather.
- `a375_inner_tail_diagnosis.json`: MAP takes all 32 permits as soon as feature-read
  processing ends; approximately 31 active permits in the subsequent GEX tail. Most
  observed input waiting occurs during read overlap (4.13 s versus 0.032 s later).
- `step2_demand/`: separate clean build and passed unit/input tests for a borrowable
  decoder reservation only under low ordered input with pending decode work. Binary
  SHA256 `adca5d77abab460e9a389c6691d8a5c09cd0047a0fc9e1469bd0a410c7b47d98`.
  Full `a375_demand_off/` and `a375_demand_on/` completed in 191.88/190.40 s;
  `a375_fixed4/` completed in 189.36 s. Six matrices and three guide tables agree exactly.
- `step4/`: clean inner/outer build and passed legacy/new controller, input and CLI tests.
  `a375_outer_{fixed4,inner4,balanced4}/`: same-binary 189.36/191.59/190.86 s full runs.
  GEX, filtered feature matrices and guide tables match; raw feature singletons differ.
  `a375_step4_summary.json` and strict comparisons retain the failed raw parity gate.
- `umi_trace/`, `umi_trace_modes/`: target read ledgers, before/after merge snapshots,
  source-order controls and the negative-shift UBSan failure. Same relevant producer and
  consumer pairs; singleton differences exist before merge and are not deduplication ties.
- `zero_n_fix/`: actual-read regression, clean fixed build, ASan/UBSan and anchor tests.
  One expansion slot for zero-N prevents input corruption and invalid shift arithmetic.
- `learning_order_fix/`: same 200,000 source pairs in two lanes, opposite producer delays.
  Prior zero-N-only implementation differs in 215 raw entries; deterministic round-robin
  learning has identical histograms and 147,638 UMIs under both delays. Exact input and
  source identities, build commands and matrix comparisons retained.
- `a375_corrected_{fixed4,inner4,balanced4}/`: full A375 correctness build
  `ce9d8142f6e8f0f52d4755b669265166f4a08e673c65650be362e8ffe2577a3c`,
  192.10/190.62/190.60 s total wall; all six matrices, three guide-call CSVs and feature
  totals agree exactly. `a375_corrected_summary.json` records phase/CPU/RSS results;
  `a375_correctness_cross_build_impact.json` records the separate effect of the fixes
  versus the older build. See `docs/HANDOFF_A375_HIERARCHY_CORRECTNESS_20260911.md`.
- These are unreleased development runs. Correctness precedes end-to-end wall time,
  full-workload tail (including gathers), then average CPU. March's feature duration is
  a historical diagnostic reference, not an independent performance target.

- A375 exit-table probes: `/home/lhhung/pf_larry_regression_20260911/hierarchy/exit_cleanup_probe/`.
  Same clean CbCorrector object and real 3,686,400-barcode whitelist; 88,270,080 H1 entries,
  42,938,880 ambiguity keys. Construction ~44 s; isolated destruction 11.43 s with no
  threads, 12.00 s after a joined thread. Full STAR's 27–28 s exit remains only partly
  explained; these are component experiments, not new full-set timings. Source, objects,
  binary hashes, manifests and timing files retained. No production change.

- A375 CbCorrector khash/flat-array follow-up (2026-09-11):
  `/home/lhhung/pf_larry_regression_20260911/hierarchy/cbcorrector_flat_hash/` contains preserved
  baseline sources, clean-build logs/frozen STAR, unit/ASan/UBSan tests, component probe and
  `results.json`. The new binary SHA256 is
  `9fcde3060a5d5102831c1450a0d0551bf504933a31d04cae14d443c0c2e156b0`.
  Full outputs are under sibling `a375_flat_hash_fixed4/` and `a375_flat_hash_balanced4/`, with
  completed wrapper manifests, argv/environment/input identities, GNU time and CPU traces.
  Full wall 145.47/146.21 s versus corrected controls 192.10/190.60 s; peak RSS ~39.8 versus ~44.2 GiB;
  exit gap ~1 s versus ~28.4 s. All six matrices, three guide CSVs and biological feature totals
  match in both before/after comparisons and between new scheduler arms. Component construction
  26.44 versus 43.91 s; destruction 0.163 versus 12.00 s; RSS 3.31 versus 7.61 GiB.
  Test runner `tests/run_cb_corrector_storage_test.py` requires a preserved baseline source directory
  and fresh external `--out`; this artifact root retains both ordinary and sanitizer runs.
  Details: `docs/benchmarks/A375_CB_CORRECTOR_FLAT_HASH_20260911.md`. Development work, unreleased.

- MSK ES LARRY quick comparison input (2026-09-11):
  `/home/lhhung/pf_larry_regression_20260911/larry_subset_200k/` contains 200,000 read pairs,
  first 25,000 from each of eight lanes, in 16 ordinary-gzip FASTQs (11,357,278 compressed bytes).
  Full 245,979-feature reference and TRU whitelist are copied unchanged. `manifest.json` retains
  source identities, prefix/output/reference hashes, exact counts and successful paired FASTQ/CRC
  validation. `../create_larry_subset_200k.py` preserves the reproducible creation procedure.
  This is a deterministic prefix regression fixture, not random biological sampling. Baseline/current
  feature assignment has not yet been run on it.

### MSK LARRY search corrections (2026-09-11)

- Root: `/home/lhhung/pf_larry_regression_20260911/larry_fix/`.
- `baseline`, `build`, `build2`: preserved pre-change libraries and two clean correction builds.
- `parity2`, `asan2`: 27 exact assignment/learning-state comparisons, including 1,600 actual reads;
  AddressSanitizer passes on the changed translation unit and differential driver.
- `before_1000`, `after_1000`, `after2_1000`: completed 200,000-pair diagnostic learning controls;
  exact sparse MEX equality, wall 28.76/26.68/16.57 seconds. Threshold 1,000 is diagnostic only.
- `after2_100000`: completed normal-learning run, 279.12 seconds, 159,035 UMIs; no matching completed
  normal-learning baseline. `after_100000` is an intentionally stopped stack diagnostic.
- `../larry_comparison_200k`: clean v1.4.3/current instrumented checkpoint diagnostics; not full timings.
- Fixture `../larry_subset_200k` is now validated against both corrections. Ordinary gzip was selected
  automatically for all eight lanes; zero BGZF inflater workers.
- See `docs/HANDOFF_LARRY_SEARCH_CORRECTIONS_20260911.md` for scope, identities and limitations.
- `../hierarchy/a375_larry_fix_fixed4`: full A375 passed in 146.22 s; all six matrices and
  three guide-call CSVs exactly match `a375_flat_hash_fixed4`. Report: `a375_comparison.json`.

### Allocation audit: whitelist storage and gather (2026-09-11)

- `/home/lhhung/pf_larry_regression_20260911/allocation_audit/`: original audit, source/build
  identities, sanitizer and namespace tests, failed harness attempts retained separately.
- `whitelist_build2/STAR`: clean accepted binary; `a375_whitelist` completed in 142.72 s,
  peak RSS 41,559,480 KiB. Control `../hierarchy/a375_larry_fix_fixed4` is 146.22 s,
  41,816,724 KiB. `whitelist_comparison.json`: all six matrices and three guide tables exact.
- Details and pending audit targets: `docs/ALLOCATION_FIXES_20260911.md`.

### Allocation audit: inline UMI counters (2026-09-11)

- Same `allocation_audit` artifact root: `umi_baseline`, `umi_build`, `umi_asan_build`,
  `umi_probe_{before,after,asan}` preserve build identities and exact count/gather/dedup ledgers.
- `umi_1000`: actual LARRY 200k diagnostic, 15.97 s, exact MEX versus preserved 16.57 s control.
  `umi_larry_comparison.json` records barcode reordering and zero differing entries.
- `a375_umi`: full A375142.78 s, peak RSS40,010,100KiB; six matrices and three guide CSVs
  exactly match `a375_whitelist`, per `umi_a375_comparison.json`.
- PF merge/cleanup9.717→1.775s and sample cleanup2.164→0.182s; whole-job time unchanged.
  Details: `docs/ALLOCATION_FIXES_20260911.md`.

### Allocation audit: bridge counts and output buffers (2026-09-11)

- `allocation_audit/bridge_build`, `bridge_unit`: clean binary and ASan/UBSan map tests.
- `a375_bridge`: full A375140.73s, peak RSS39,941,536KiB. `bridge_a375_comparison.json`
  verifies all six matrices and three guide tables against `a375_umi`.
- Key counts and buffer counts are logged; details in `docs/ALLOCATION_FIXES_20260911.md`.

### Inline barcode allocation parity (2026-09-11)

`/home/lhhung/pf_larry_regression_20260911/allocation_audit/inline_{baseline,probe_before,probe_after,probe_asan,build}`
preserves the old source, commands, ledgers, sanitizer logs and clean-build STAR.
Details: `docs/ALLOCATION_FIXES_20260911.md`.

### Occupancy allocation parity (2026-09-11)

`/home/lhhung/pf_larry_regression_20260911/allocation_audit/occupancy_{baseline,before,after,asan,build}`
contains original sources, exact ledgers, sanitizer logs and the clean-build STAR.
See `docs/ALLOCATION_FIXES_20260911.md`.

### Flex MEX allocation parity (2026-09-11)

`/home/lhhung/pf_larry_regression_20260911/allocation_audit/mex_*` contains the
preserved loader, generated edge fixtures, actual LARRY MEX and input hashes,
before/after data ledgers, sanitizer logs and a clean-build STAR. See the allocation report.

### Merge/import allocation parity (2026-09-11)

`/home/lhhung/pf_larry_regression_20260911/allocation_audit/` directories
`merge_baseline`, `barcode_view_unit`, `merge_table_test`, `merge_build`, `a375_merge`
and `merge_a375_comparison.json` retain sources, sanitizer/fixture logs, the frozen
STAR and full A375 outputs. Six matrices and three guide tables are exact.

### Ambiguity entry layout parity (2026-09-11)

`/home/lhhung/pf_larry_regression_20260911/allocation_audit/ambiguity_*` and
`a375_ambiguity` retain the old header, evidence ledger, sanitizer logs and clean
binary/full A375 results. The initial fixture include failure is retained separately.

### Velocyto pooled-state parity (2026-09-11)

`/home/lhhung/pf_larry_regression_20260911/allocation_audit/velocyto_*` preserves the
old merge source/header, sanitizer oracle test, clean builds, 100K-GEX A375 runs,
full guide outputs and count/layer comparisons. `velocyto_before` exited zero but
has empty layers and is explicitly excluded by its `validation.json`. The valid
controls are `velocyto_before_legacy`, `velocyto_after_legacy` and
`velocyto_after_buckets`. See `docs/ALLOCATION_FIXES_20260911.md` and the separate
no-BAM Velocyto handoff.

### No-BAM bridge Velocyto correction (2026-09-11)

`/home/lhhung/pf_larry_regression_20260911/velocyto_readinfo_fix/` preserves clean
builds/source patches, sanitizer fixtures, 100K A375 GEX/full-guide executions and
strict count/layer comparisons. `build4/STAR` is the corrected frozen binary.
`bridge_final` restores the layers without changing GEX/guide counts, and
`exact_bridge_fixed` matches the preserved `exact_legacy` control on every matrix
and layer. The earlier `bridge` and `exact_bridge` drafts are marked superseded
after the exact-barcode control exposed an unintended no-feature-read admission.
See `docs/HANDOFF_NO_BAM_VELOCYTO_READINFO_20260911.md` for commands, hashes and results.

Final allocation guards: `gex_only_final` has no new per-read replay storage;
`multi_feature_final` retains only the selected Gene source. Their comparison
JSONs, `final_bridge_comparison.json`, `bucket_comparison.json` and
`build_patch_verification.json` complete the correction's provenance.

## FLEX RAM experiments, 2026-09-12

- Local builds, source patches, hashes, unit/fixture outputs and remote execution
  manifests: `/mnt/pikachu/star_suite_paper/analysis/flex_ram_20260912/`.
- Cloud inputs and distinct run outputs: `/scratch/flex_ram_20260912/` on
  `i-037683d7964956c63`; 48 threads, RAM buckets, no BAM/sidecar/index loading.
- S3 archive: `s3://star-suite-320k-benchmark-alt-171440768238-us-west-2-20260904/analysis-tools/flex_ram_20260912/`.
- Runbook: `/mnt/pikachu/star_suite_paper/RUNBOOK_FLEX_RAM_320K_20260912.md`.
- CSR writer and borrowed-barcode tests create unique temporary directories or
  use the local experiment root. Binaries and generated matrices remain untracked.

- R11 eight-byte/overflow fixture and sanitizer build: `analysis/flex_ram_20260912/r11/`
  in the paper workspace. It creates and removes its own `star_compact_bucket_*`
  temporary directories; legacy compatibility fixtures are retained with the
  experiment. These unit checks are separate from the real full-set benchmarks.

## Flex Diagnostic Removal Acceptance (2026-09-27)

- Clean Chromap-enabled build log: `/tmp/star-gdna-removal-build-20260927.log`.
- Serial focused suite, cache compatibility, exact-count scRNA tests, public
  Flex smoke, unit checks and partial-build logs:
  `/tmp/star-flex-removal-20260927/`.
- JAX eight-lane x 100K-pair comparison: `jax-parity/` under that root.
  Compares all non-diagnostic outputs with the pre-removal candidate and
  asserts no withdrawn gDNA reports in the corrected runs.
- New focused runner: `tests/run_flex_diagnostic_removal_acceptance.sh`.
  It defaults to a unique `/tmp/star-flex-removal.*` directory.
- Packed-count unit binary: `core/legacy/test/test_flex_probe_region`;
  generated binaries, matrices, caches and logs are not committed.

## DOGMA-plex pair demux (2026-09-26)

- `tests/multi_feature/test_hash_pair_demux_pf_multi.sh` creates synthetic
  native count/output and pf-multi config fixtures under `/tmp/hash_pair_test.*`
  and removes them on exit. No biological data required.
- Local build, regression and composition validation logs live under
  `/mnt/pikachu/dogmaplex_gse309834/`, outside git.

- `tests/test_ambient_fdr_feature_type.sh` creates and removes
  `/tmp/celltag_ambient_test.*`, testing CellTag selection alongside real guides.

## Host interface tests (1.10.0)

- `tests/test_reproducible_library_builds.py` creates isolated
  `/tmp/star-library-build-test-*` compiler probes and dry-run build inputs;
  they are removed on exit.
- `/mnt/pikachu/star_suite_v1100_gates_20260928/deterministic_build_fix_20260929/`:
  fresh source export, strict compiler launchers, build log and targeted
  EmptyDrops/host API/TranscriptVB validation for the post-rc1 build fixes.

- `tests/host_api/run_host_api_tests.sh` (`make host-api-tests`) writes the
  test host, the synthetic scRNA fixtures and all STAR/host outputs under a
  fresh `/tmp/star-host-api.*`, or under `HOST_API_TEST_OUT` when set. It does
  not remove them; nothing is committed.
# STAR 1.10.0 gate follow-up (2026-09-28)

- `/mnt/pikachu/star_suite_v1100_gates_20260928/acceptance_20260928/`:
  clean same-container candidate, host/Tier A checks, corrected UCSF fixture,
  seeded downstream and strict ordered single-thread TranscriptVB controls.
  `single_thread_acceptance/ordered_parity.json` records all 27 exact checks;
  `binseq_single_thread/` keeps exact one-thread decoded mates/probe records;
  `kept_output_disposition_v2.json` closes the earlier output audit.
  Original failures and multi-thread diagnostics are preserved, not overwritten.
- `/mnt/pikachu/star_suite_v1100_gates_20260928/{gs3_acceptance,gs3_remaining}/`: authorized
  serialized three-repeat performance executions, host-load records and GNU
  time logs. The eighteen output signatures match and all medians meet limits.
  `acceptance_20260928/gs3_report.json` preserves the original strict-policy hold;
  `acceptance_20260928/gs3_report_v2.json` records acceptance under the owner's clarified policy
  that host flags are diagnostic within tolerance. No benchmarks were rerun.
  `G_S3_ACCEPTED.json` and `acceptance_20260928/VALIDATION_STATUS_v3.json` record
  current acceptance. One-off saved-evidence logic and ten synthetic tests:
  `tools/{reassess_gs3,test_reassess_gs3}.py` under the same gate artifact root.
  `gs3_remaining/BATCH_EXIT_DISPOSITION.md` records the trailing shell-driver
  error; `gs3_round3/` records a cancelled resume with no data execution.
  `driver_snapshots/` holds read-only driver/helper copies for future approved
  runs. Completion is not an acceptance verdict.
- `tests/run_transcriptvb_scatter_gather_smoke.sh` accepts `THREADS` (default
  4, use 1 for order-sensitive cross-version controls) and a fresh `OUT_ROOT`.
  The `range_checks/` subdirectory contains the manifest, worker files,
  invalid-input controls and reference quantifications. Only an explicit
  output root retains these files after the test exits.

- `/mnt/pikachu/star_suite_v1100_gates_20260928/fixes_20260928/`: permit stress,
  clean-build logs, historical policy-versioned replay, modern H0/H1X2 100K
  comparison, seeded saved-MEX downstream and five-epoch CUDA/layer smoke.
  Experimental legacy-routing code/binary and failed matrices are retained here,
  not in the release source. See the 1.10.0 handoff for disposition.
- `/mnt/pikachu/star_suite_v1100_gates_20260928/flex_modern_reference_v195a/`:
  preserved completed 1.9.5.a JAX 8 x 100K half-probe reference output; original
  `/tmp/star-flex-removal-20260927/jax-parity/B`. Not a new reference execution.
- `/tmp/star_cellbender_cuda_*/`, `/tmp/star_flex_half_probe_100k_*/`,
  `/tmp/downstream_contract_*/`, `/tmp/flex_mex_compare_*/`: default isolated
  smoke/unit outputs. CUDA smoke outputs are not production denoising releases.

## Launchpad portability (2026-09-29)

- `tests/launchpad_portability_output/`: ignored build/test logs and installed
  Chromium UI screenshots for the 1.9.5.b candidate and its 1.10 merge.
  The 1.10 merge also records `build-v110.log`, `merge-tests-v110.log` and
  `native-v110-check.json` here.
- Pytest temporary directories contain relocated payloads, synthetic reference
  files, tiny fixture executables, recipe previews, and job records. No biological
  dataset was processed by these tests.

## Fresh 1.9.5.b Multiome build and Launchpad instructions (2026-09-29)

- `/mnt/pikachu/star-195b-build-20260929.0YxUk3/`: fresh HTTPS source clones of
  STAR `4f44406`, Chromap v1.1.0 (`a47f077`) and RapidMACS `34df448`; native
  builds, an isolated Launchpad Python environment, and synthetic inputs.
- `evidence/` beneath that directory contains clone/build/setup logs, Python
  package versions, rendered command, browser screenshot, job/runtime record,
  input parameters, and `validation.json` with matrix dimensions and the
  documentation-versus-executed-STAR option comparison.
- `fixture/` contains the generated 120-kb reference and 4,000 RNA/4,000 ATAC
  read pairs across two barcodes. `synthetic-run/` contains the completed native
  Launchpad run, matrices, peak/sidecar outputs and `LOCAL_MEX_READY.txt`.
- These are synthetic functional checks, not biological or performance evidence.
  The user-facing instructions and validation scope are in
  `docs/LAUNCHPAD_MULTIOME.md`.

## Feature FASTQ discovery regression

`make -C core/features/process_features test-fastq-discovery` builds
`core/features/process_features/tests/test_fastq_discovery`. The test creates
and removes temporary `pf-discovery-*` and `pf-triplets-*` directories. Build
products and external validation logs are untracked.

## PIPseq RNA implementation fixtures

- `tests/pipseq_output_*/`: generated synthetic FASTQs, tier lists, small STAR
  index, unit-test binaries, command receipts, BAM files and RNA count outputs
  from `tests/test_pipseq_smoke.py` and `tests/test_pipseq_edges.py`. These
  check implementation behaviour, not biological accuracy.
- Test source: `core/legacy/test/test_pipseq.cpp` and
  `tests/test_pipseq_smoke.py`. Build products and fixture outputs stay untracked.

## SPLiT-seq RNA implementation fixtures

- `tests/splitseq_output_*/`: synthetic FASTQs, per-round allowlists, small STAR
  indexes, decoder test binaries, command receipts and raw/filtered MEX outputs.
  The smoke fixture writes candidate posteriors in `edit2/Splitseq.ties.tsv`. The `edit_bayes/` and `edit_bayes_strict/` traces and raw matrices exercise the 0.95 default and a 0.975 override on the same reads.
  `tests/test_splitseq_frequency_backup.py` writes two synthetic lanes, a tiny
  index, per-read traces and raw UMI matrices under its fresh `--out` directory
  to exercise the million-pair boundary.
- `make -C core/legacy/source test_SplitSeq` builds `core/legacy/test/test_splitseq`
  and writes its small allowlist fixtures to `core/legacy/test/test_splitseq_work/`.
- Test source: `core/legacy/test/test_splitseq.cpp` and
  `tests/test_splitseq_smoke.py`. These test implementation behavior; they do
  not establish Parse agreement or biological cell-calling accuracy.

## Native PIPseq and SPLiT-seq real-read development checks

- `/storage/cc_pip_native_real_validation/<timestamp>/`: bounded public FASTQ
  prefixes, paired subsamples, reference lists, decoder audit binaries,
  flattened-input controls, MEX outputs and count comparisons.
- Runs with a `_pip_trim` suffix retain cDNA preprocessing inputs and outputs
  and a larger-prefix PIP counting check. Dataset-specific scripts, exact
  commands, source snapshots and receipts are retained in the private research
  provenance repository under the host's provenance policy.
- These prefix checks qualify development behaviour. The matched comparison
  for PIP is the GSE295097 entry above; there is none yet for split-seq.

### Cross-assay GRC mask and overlapping gene assignment comparisons

- The 2026-11-26 pikachu run stores paired native results, sampled BAMs, and
  per-read, per-gene and spatial tables under
  `/mnt/pikachu/cc-count-discrepancy-20261122/20261126T005105Z_cross_assay_masks/`.
  The internal runbook and results are retained in the private research
  provenance repository.

## Split-pool internal sample routing validation (2026-11-21)

- General synthetic fixture and real-data functional outputs: `/mnt/pikachu/splitseq-internal-demux-20261121/`. Large reads, native binaries and generated matrices remain untracked.
- Dataset-specific sources, exact commands, frozen source patch, manifests and execution receipts are retained in the private research provenance repository under the host's provenance policy.
- General synthetic coverage lives in `tests/test_splitseq_smoke.py`: aliases, multiple wells per sample, distinct full CBs, unassigned/empty groups, raw conservation, independent default EmptyDrops equivalence, and invalid map/caller guards.

## Full split-pool RNA comparison (2026-11-21)

- `/mnt/pikachu/cc-full-internal-demux-20261121/`: original pooled RNA FASTQs, supplied count matrices, matched reference index, pinned binary, full processing outputs and comparison matrices. These artifacts remain untracked.
- Dataset-specific scripts, reference provenance, exact commands, source snapshots, transfer records, failed attempts and completion receipts remain in the private research provenance repository.
- Processing uses one sublibrary per invocation and retains internal sample assignments. Completion and comparison status must be read from wrapper receipts; a transfer or launch receipt alone does not establish completed parity.

- `/mnt/pikachu/cc-count-discrepancy-20261122/`: bounded independent pre-demultiplexed versus internally routed RNA controls and alignment-length diagnostic outputs. Dataset-specific analysis, original-count audits and receipts remain in private provenance. Diagnostic settings do not replace the full-run results or production defaults.

## SPLiT-seq read-through validation

- `tests/test_splitseq_readthrough.py --out <directory>` creates a synthetic
  reference, paired FASTQs, STAR logs, sample MEX matrices, `commands.json`, and
  `PASS.json`. Use `/tmp/` or an ignored test-output directory.
- Real-data read-through comparison outputs stay in the already registered
  `/mnt/pikachu/cc-count-discrepancy-20261122/` artifact root.

## Runtime alignment exclusion

`test_runtime_alignment_exclusion.py` writes its synthetic FASTA, FASTQ, index,
SAM files, command/exit records and `COMPLETE.json` to the required `--out` path.
Use a fresh `/tmp/` directory or untracked `tests/*_output*/` directory. These
generated artifacts must not be committed.

### Guide quality tie tests

The identical-UMI quality tests create synthetic FASTQs, panels, MEX files
and receipts in temporary directories with prefixes `pf-quality-`, `pf-barcode-prior-`
and `star-feature-umi-`. The tests remove them on exit.

## Fitted guide presence

Run `test_soft_guides.py PATH_TO_ASSIGNBARCODES` from the feature
counter tests. The synthetic reads and fit matrices live in a temporary
directory. Link `test_guide_contexts.c` with the counter and pass the
two-guide reference, a 2,000-cell whitelist including the test barcode,
and two fresh directories. Keep all outputs outside the source tree.

## Corroborated guide counts

`test_corroborated.py PATH_TO_ASSIGNBARCODES` generates paired reads,
references and output matrices in a temporary directory and removes them
after checking order, ties, outright wins and a positive read floor.

## Large feature libraries

Run the feature counter test `test_large_feature_umi.py` with the reference and candidate binaries. Generated tags, reads, matrices and traces use a temporary directory.
