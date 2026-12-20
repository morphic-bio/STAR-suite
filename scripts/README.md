# scripts/

For STAR Suite 1.14.1 feature benchmarks and demos, set
`STAR_FEATURE_UMI_DEDUP=legacy` to enable within-feature UMI correction.
Unset it to preserve existing commands. See the
[mode and verification guide](../docs/feature_barcodes.md#feature-umi-correction).

Version 1.14.1 changes the legacy UMI tie rule. Record the build and
`umiDedupRule`. Selecting legacy alone leaves guide anchors and barcode
evidence at their defaults. See the [separate settings](../docs/feature_barcodes.md#cell-barcode-rescue).

Suite-level helper scripts for STAR-suite. These are standalone tools that
support preflight validation, QC, parity checking, downstream processing, and
fixture management. They are not part of the compiled STAR binary; they run
independently with Python 3 or Bash.

For module-specific scripts see `core/legacy/scripts/README.md` and
`flex/scripts/README.md`.

## Production Recipe Boundary

Morphic/JAX/MSK production launchers and remote downstream/CellBender helpers
are moving to `/mnt/pikachu/morphic-recipes`. The STAR-suite copies of those
entrypoints are compatibility launchers that delegate through
`MORPHIC_RECIPES_ROOT` when present. New production recipe work should be made
in `morphic-recipes`; keep STAR-suite focused on core processing, shared
regression tools, and generic fixtures.

Since 1.10.0 the multiome (RNA + ATAC) scripts, including the ARC-driven
multiome cell-calling runners, the MuData builder and the JAX_Multiome01
wrappers, live in Multiomics Suite (see `docs/HANDOVER_MULTIOMICS_1.10.md`).

## Preflight and QC

| Script | Language | Purpose |
|--------|----------|---------|
| `preflight_library_pairing.py` | Python | FASTQ preflight: detects barcode chemistry (TRU/NXT), infers library type (GEX/GUIDE), and pairs libraries by top-barcode Jaccard overlap. Includes duplicate-file merging, confidence (S/N) tables, and post-hoc name-based sanity checks. Designed for Perturb-seq datasets where filenames may be mislabeled. See `docs/RUNBOOK_FASTQ_PREFLIGHT_LIBRARY_PAIRING_20260317.md` for the full spec and validated results. |
| `preflight_whitelist_family.py` | Python | FASTQ preflight: samples R1 cell barcodes and scores them against multiple whitelist families/namespaces, e.g. February-2018 TRU/NXT vs May-2023 GEM-X TRU/NXT. Emits summary/rates/JSON reports and exits non-zero on expected-whitelist mismatches. |
| `preflight_sample_multiplexing.py` | Python | Advisory check for known sample codes in a barcode-bearing FASTQ. Groups codes by sample, suppresses the warning for one dominant sample or configured demultiplexing, and writes JSON without changing processing. See `docs/SPLITSEQ_RNA.md`. |
| `run_msk_30ko_fastq_preflight.sh` | Bash | MSK 30KO wrapper around `preflight_whitelist_family.py`; validates `docs/MSK_30KO_FASTQ_MANIFEST.tsv` against February-2018 and May-2023/GEM-X whitelist families before STAR production runs. |
| `run_msk_40ko_fastq_preflight.sh` | Bash | MSK 40KO wrapper around `preflight_whitelist_family.py`; validates `docs/MSK_40KO_FASTQ_MANIFEST.tsv` and confirms the February-2018 TRU/NXT chemistry assignment used by the 40KO production wrapper. |
| `compute_adaptive_qc_threshold.py` | Python | Computes an adaptive `max_genes` QC threshold from STAR-called singlets using median + N*MAD. Used in downstream filtering pipelines to avoid hardcoded n_genes cutoffs. |
| `scrna_mt_adaptive.py` | Python | Shared adaptive mitochondrial-percentage QC helpers: computes the MT strict-floor + MAD soft guard and rewrites downstream AnnData filter masks. |
| `apply_adaptive_mt_filter.py` | Python | Applies the adaptive MT percentage guard to `unfiltered_counts.h5ad` after `combineFilters.py`, preserving legacy strict-5% masks for audit. |
| `generate_qc_histogram_mt_adaptive.py` | Python | Builds QC histograms with both MT floor and adaptive MT threshold lines from `adaptive_qc_threshold.json`. |
| `convert_h5ad_mt_adaptive.py` | Python | Retrofitting tool for existing downstream h5ad releases: applies the adaptive MT guard, rebuilds filtered views, and updates threshold JSON. |
| `generate_qc_histogram.py` | Python | Legacy fixed-MT QC histogram generator for non-adaptive downstream runs. |
| `run_trim_qc_fastq.sh` | Bash | Wrapper that runs the `trim_qc_fastq` binary for per-sample FASTQ trimming and quality checks. |
| `run_trim_qc_fastq_batch.sh` | Bash | Batch runner: invokes `run_trim_qc_fastq.sh` on every sample directory under a root path. Logs to timestamped files. |

## Parity and Benchmarking

| Script | Language | Purpose |
|--------|----------|---------|
| `paper/resource_usage.py` | Python | Importable benchmark sampler for concurrent process RSS, swap, scratch disk allocation, and device I/O. Writes per-sample JSONL and a peak summary; see [usage and metric definitions](paper/RESOURCE_USAGE.md). |
| `report_additional_parity_metrics.py` | Python | Computes parity metrics for STAR vs Cell Ranger: gene-level Spearman and Pearson correlations, cell-level correlation, and CRISPR feature-call set-match rates. This is the primary numeric parity tool for the scRNA-seq and Perturb-seq paper benchmarks; the reported gene-level values are `spearman_all_genes` and `pearson_all_genes` (every gene, raw totals), not the `*_filtered_genes` fields or their `pearson`/`spearman` aliases. See `docs/PAPER_BENCHMARK_METHODOLOGY.md` Section 1.5. |
| `compare_barcode_sets.py` | Python | Compares two barcode sets (e.g., STAR vs CR filtered barcodes) and reports overlap, Jaccard, and symmetric-difference statistics. Useful for quick cell-list parity checks. |
| `run_gex_feature_parity_checks.sh` | Bash | End-to-end GEX feature parity: runs STAR and Cell Ranger, then compares gene counts and correlations. |
| `run_visium_hd_gex_sidecar_100k.py` | Python | Frozen source-only 100K Visium HD 3-prime GEX clean-room driver. `--evidence-mode contracts` retains the independent FASTQ producers/rescan oracle; `--evidence-mode fused --producer-mode concurrent` makes STAR the sole paired-FASTQ reader, streams raw R1 to the decoder, and joins by decode-row/sidecar digests without reopening FASTQs. `--cr-evidence-mode compatibility|annotated` selects the established exon-first policy or score-first retained-GTF evidence. It clean-builds tools, runs GEX `MultiGeneUMI_CR`, repeats integer products for determinism, and accepts `--assignment-policy all|strict|soft_expected|hard|gated_hard` for 2/8/16 micrometer materialization. Writes `RUN_COMPLETE.json` only after all gates pass. See `docs/SPATIAL_FEATURE_SIDECAR.md` and `docs/RUNBOOK_VISIUM_HD_GEX_FUSED_READ_PROCESSING_20260724.md`. |
| `run_visium_hd.sh` | Bash | STARgrid from FASTQ to Visium HD count matrices (2, 8 and 16 micrometres, four resolution policies) in `--mode gex` or `--mode flex`. Builds missing barcode inputs from the Space Ranger slide-design file and, in Flex mode, the probe index and half-probe cache from the probe set CSV and GTF; counts read pairs for the capacity options; runs STAR with the manuscript's options. Launchpad recipe `star_visium_hd`. See the README section Visium HD (STARgrid). |
| `run_visium_hd_registration.sh` | Bash | Registration of the Visium HD tissue image to the capture grid, the second stage of STARgrid. A thin wrapper: `--stargrid DIR` (or `STARGRID_REPO`) names a checkout of BioDepot/stargrid, and every other option goes unchanged to its `scripts/run_registration.sh`. Launchpad recipe `star_visium_hd_registration`. |
| `make_visium_hd_contract.py` | Python | Writes the Visium HD barcode inputs (`bc1_full_oligos.txt`, `bc2_full_oligos.txt`, the `barcode_coords.tsv` grid of the `--soloSpatialBarcodeContract` directory and the Flex whitelists `bc1_whitelist.txt`, `bc2_whitelist.txt`) from the `visium_hd_v1.slide` file of a Space Ranger installation, which is not redistributed. Standard library only; `summary.json` reports whether the files match the inputs used for the STARgrid manuscript. |
| `count_splitseq_guides.py` | Python / C++ | Counts guide reads, raw and qualifying UMIs, and calls per cell from paired Parse v3 CRISPR Detect FASTQs; `--mex-dir` also writes the UMI counts as a matrix for `call_features`. [Guide policy and usage](../docs/SPLITSEQ_RNA.md#parse-crispr-detect-guide-libraries) |
| `count_pipseq_guides.py` | Python / C++ | Counts PIP-seq guide reads per cell and guide from paired guide-library FASTQs, decoding R1 as the PIP RNA mode does and locating the spacer by a target and displacement (the published direct-capture reference format); `--mex-dir` writes a matrix for `call_features`. [Guide libraries](../docs/PIPSEQ_RNA.md#guide-libraries) |
| `make_splitseq_lists.py` | Python | Writes the three allowlists for `--soloSplitseqMode Fixed` (`round1.tsv` with the random-hexamer barcode of a well counted as its oligo-dT barcode, `round2.tsv`, `round3.tsv`) and a well crosswalk from a kallisto-bustools on-list and replacement list; `--wells N` keeps the first N round-1 wells; `--label-barcodes` adds well names and `%02d_%02d_%02d` labels for the cell barcodes of a run. The v3 lists it writes are bundled in `share/star-suite/barcode_lists/splitseq_v3/`. See `docs/SPLITSEQ_RNA.md`. |
| `make_pipseq_tier_lists.py` | Python | Writes the four tier allowlists for `--soloPipseqMode Illumina` (`readderived_tier{1..4}.tsv`) from the barcode reads of a library: reads in which the three constant linkers match at exactly one phase, then the most frequent sequence at each tier position (96 by default). No reference list is used. A set read off one public library is bundled in `share/star-suite/barcode_lists/pipseq_readderived/`. Reads gzipped or plain FASTQ and writes nothing when no read can be used. Standard library only; `summary.json` reports how clearly the listed sequences separate from the rest. Test: `tests/test_make_pipseq_tier_lists.py`. See `docs/PIPSEQ_RNA.md`. |
| `make_pipseq_reference_gtf.py` | Python | Writes the annotation for a `--soloPipseqMode Illumina` reference from a GENCODE GTF. Drops the three biotype classes that Illumina documents as ignored for this chemistry (pseudogene, short RNA, rRNA) and, by default, read-through transcripts and the genes made only of them, which share exons with their neighbours and so take their reads out of the count. GENCODE v44 on the reference chromosomes: 62,700 genes in, 39,523 out; `--drop pseudogene,shortRNA,rRNA` writes the documented list of 40,429. Kept records are written unchanged. `--check-features` compares the kept gene identifiers with a features file, and `--report` writes counts by gene type with input and output checksums. Standard library only; reads GENCODE (`gene_type`) and Ensembl (`gene_biotype`) GTFs. Test: `tests/test_make_pipseq_reference_gtf.py`. See [PIPSEQ_RNA.md](../docs/PIPSEQ_RNA.md#reference). |
| `compare_visium_hd_spaceranger.py` | Python | Read-only descriptive sanity comparison between materialized Visium HD policy MEX directories and Space Ranger raw binned H5 matrices. Streams the large H5 arrays, validates feature/coordinate axes, and reports gene/bin overlap and correlations without feeding Space Ranger evidence back into resolution. |
| `run_ucsf_gexonly_gex_parity_vs_cr.sh` | Bash | GEX-only STAR `Solo.out/GeneFull` vs CR9 Gene Expression MEX; calls `report_additional_parity_metrics.py --skip-feature-call-parity` (no STAR `crispr_analysis`). |
| `run_ucsf_call_parity_recovery.sh` | Bash | UCSF CRISPR call-only parity recovery: compares STAR vs Cell Ranger GMM-based guide calling on the UCSF dataset. |
| `a375_feature_sweep.sh` | Bash | Runs `assignBarcodes` parameter sweeps on A375 CRISPR FASTQs with configurable barcode/UMI lengths and search settings. |
| `a375_make_downsample_tiers.sh` | Bash | Builds tiered downsample FASTQ fixtures for A375 GEX and CRISPR via symlinks and the process_features downsample script. |
| `run_jax_scrnaseq02_ocm_oracle_smoke.sh` | Bash | Harness for the JAX scRNAseq02 `25E32-L3` OCM oracle: stages a 2M read-pair downsample or full-depth FASTQ symlinks, renders an existing-binary STAR GeneFull+Velocyto/Y-removal smoke command with Velocyto low-memory spill defaults, and optionally runs the Cell Ranger multi layout validator. |
| `run_jax_scrnaseq02_ocm_composite_smoke.sh` | Bash | Comparator and timing harness for JAX scRNAseq02 OCM: defaults to native STAR `--ocmMultiBarcodeMode flex` (`CB16+OCM_TAG8` before correction/counting, with production `--soloFeatures GeneFull Velocyto` and native per-sample EmptyDrops after OCM split), native streaming `--ocmMultiBamSplit yes` with per-sample unsplit/Y/noY BAMs, Y/noY BAM/FASTQ split outputs (`STAR_YREMOVE=yes`), no barcode/UMI BAM tags or final CB/UB replay (`STAR_BAM_CBUB_TAGS=no`), no `GX/GN` BAM gene tags (`STAR_BAM_GXGN_TAGS=no`), and native OCM GeneFull/Velocyto materialization. Reuses completed Cell Ranger 9 multi artifacts by default for comparison; only runs Cell Ranger when `--run-cr` is explicit. Python materialization is retained for selectable STAR comparison features and fallback production routing. |
| `validate_jax_scrnaseq02_ocm_oracle.py` | Python | Validates STAR OCM multi-compatibility outputs against the `25E32-L3` Cell Ranger oracle bundle: `outs/multi`, `outs/per_sample_outs`, `cells_per_tag.json`, per-sample filtered barcode counts, oracle barcode recall, OCM tag-proportion warnings, and optional oracle-precision overlap. It does not assert GeneFull matrix-value parity because the oracle is exonic `Gene`. |
| `extract_cr_feature_type_mex.py` | Python | Extracts a single `feature_type` surface such as `Gene Expression` from a Cell Ranger `raw_feature_bc_matrix` and rewrites it as a smaller MEX directory. |

## Downstream Processing

| Script | Language | Purpose |
|--------|----------|---------|
| `build_gene_full_velocyto_h5ad.py` | Python | Builds a `counts.h5ad` from GeneFull Cell-Ranger-style MEX output, packaging raw Velocyto spliced/unspliced/ambiguous layers alongside gene counts. |
| `package_star_genefull_mex.py` | Python | Packages STARsolo `Solo.out/GeneFull` raw/filtered MEX into CellRanger-style `outs/raw_feature_bc_matrix` and `outs/filtered_feature_bc_matrix` directories for downstream h5ad/MuData construction. |
| `prepare_velocyto_mex.py` | Python | Legacy repair/backfill packager for older STAR runs. Current STAR binaries write raw/filtered Velocyto `outs/` MEX internally. |
| `compare_velocyto_mex.py` | Python | Exact diff between two STAR runs: `--mode solo` (Velocyto `*.mtx` + mandatory `Solo.out/Gene/raw` axes), `--mode packaged`, `--mode all`, or `--mode genes` (`Solo.out/Gene` + `GeneFull` raw/filtered only; Phase 6). |
| `report_velocyto_sorted_replay_rss.py` | Python | Reads `Log.out` for VmRSS after sorted-replay materialization and integrated-hash spill lines; prints `MAX_VM_RSS_KB` plus `PER_LOG_MAX_VM_RSS_KB[<subdir>]` per input log. |
| `run_star_velocyto_canonical.sh` | Bash | Pinned UCSF perturb STAR for `Gene`/`GeneFull`/`Velocyto` parity; passes through `STAR_VELOCYTO_INTEGRATED_HASH` (Stage 2 CB-bucket path with deterministic replay). Refuses non-fresh `--out-prefix` unless `UCSF_VELOCYTO_REUSE_STAR_OUTDIR=1`. |
| `save_velocyto_baseline.sh` | Bash | Canonical STAR snapshot for `UCSF_VELOCYTO_BASELINE_OUTDIR` / `--mode all` parity; expects native Velocyto `outs/` MEX. |
| `run_ucsf_perturb_yremove_batch.sh` | Bash | Corrected-layout UCSF perturb production runner. Uses `STAR.release` by default, emits Y/noY BAM + FASTQ outputs, verifies native raw/filtered Velocyto MEX, optionally runs downstream h5ad generation + CellBender, and prepares per-sample Globus transfer manifests/helpers. |
| `run_ucsf_downstream_batch.sh` | Bash | Batch wrapper over `run_scrna_downstream_gene_full_velocyto.sh` for existing UCSF production roots. |
| `run_scrna_downstream_gene_full_velocyto.sh` | Bash | Downstream GeneFull + Velocyto packaging: builds `counts.h5ad`, applies adaptive n_genes + MT percentage QC, writes filtered/singlet-filtered h5ads, integrates feature libraries, and optionally adds a CellBender denoised layer plus `final_counts.h5ad`. |
| `run_msk_40ko_pipeline_from_manifest.py` | Python | Manifest-driven MSK 40KO production wrapper modeled on MSK 30KO: stages GEX/PolyIII/LARRY FASTQs, writes `pf_multi_config.csv`, runs CR-compatible STAR GeneFull+Velocyto with native Velocyto MEX output, optionally submits remote downstream/CellBender jobs, and transfers BAMs through Globus. See `docs/RUNBOOK_MSK_40KO_PRODUCTION.md`. |
| `integrate_feature_library.py` | Python | Merges a feature library (e.g., CRISPR guides) into existing downstream h5ads, adding per-library obs annotations. Supports `--ambient-fdr-calls-csv` to import ambient-FDR guide call support columns such as `guide_fdr_num_umis`, `guide_fdr_min_called_umi`, and `guide_fdr_min_qvalue`; also auto-discovers `ambient_fdr/guide_fdr_calls_per_cell.csv` next to compatibility `protospacer_calls_per_cell.csv` when present. |
| `postprocess_downstream_filters.py` | Python | Rewrites downstream filtered outputs to produce both QC-only and default singlet-filtered versions of the AnnData. |
| `propagate_anndata_layer.py` | Python | Copies an AnnData layer from a full source object into a target subset by matching `obs_names`, preserving target cell order. |
| `filter_fastq_by_readnames.py` | Python | Filters paired FASTQ files (R1/R2) to keep only reads whose names appear in a supplied list. Useful for creating targeted test fixtures. |

## Flex

| Script | Language | Purpose |
|--------|----------|---------|
| `flex_h01_pilot.py` | Python | Flex H0/H1/H2 tooling: probe lists/FASTAs, MEX→sequence-cache post-processing, **H2** subcommands (`h2-make-synth-fastq`, `h2-build-cache-from-mex`, `h2-write-binary-cache`) for two-mismatch variants with `cache_class=3` KEEP rows. |
| `run_flex_h02_pilot.sh` | Bash | LEGACY (`--flexLegacy yes`) end-to-end H2 pilot: synthetic FASTQ from H0 seeds in an FH01SEQ1 cache → STAR-Flex (BAM+GX) → MEX-derived TSV → optional `h2_keep_only.bin`. See script header for sharding env vars. |
| `run_flex_cr_config.sh` | Bash | Runs STAR-Flex using a CellRanger-format config, with inputs rendered by `render_flex_inputs_from_cr_config.py`. Defaults to the 1.9.4 half-probe route (no BAM); builds the H1X2 cache at `--hash-cache FILE` when that file is absent (or in the run directory when no path is given) and reuses it otherwise. `--out-samtype bam-unsorted|bam-sorted` selects the legacy alignment route. |

## Fixtures and Utilities

| Script | Language | Purpose |
|--------|----------|---------|
| `download_public_bulk_fixture.sh` | Bash | Downloads a fixed public human bulk RNA-seq paired-end fixture from GEO/SRA (default: GSE88509 / GSM2344101). Used by bulk RNA-seq smoke tests. |
| `check_links.sh` | Bash | Validates a symlink manifest: checks that each link exists, is a symlink, and its target is present. |
| `sync_links.sh` | Bash | Creates symlinks from a tab-separated manifest (`link_path<TAB>target_path`). |

## Subdirectories

| Directory | Purpose |
|-----------|---------|
| `codespaces/` | GitHub Codespaces setup helpers (lightweight FASTQ copy, env config). |
| `docker/` | Docker image build and smoke-test runner scripts. See main `README.md` § Docker. |
| `lib/` | Shared shell library functions sourced by other scripts. |
| `paper/` | Scripts specific to paper figures and benchmark tables. |
| `release/` | Release packaging and distribution helpers. |
| `flex_compat/` | Flex compatibility / migration utilities. |
| `ucsf_parity/` | UCSF-specific parity check scripts. |
