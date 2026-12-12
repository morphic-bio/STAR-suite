# STAR Suite reliability review and refactor plan

Reviewed 2026-12-11 at `abcf0a05a684742c686411fda16e5eba144d4503` on master.

## Repair status

Version 1.13.4 addresses findings 1–6 below. They describe the baseline.
The [required builds](../.github/workflows/ci-partial-builds.yml) exercise
[BAM destination checks](../tests/test_bam_finalization.py), [Flex and matrix
checks](../tests/test_output_integrity.py), CBQ and SLAM output, FASTQ splitting,
feature rescue and build dependencies. The guide wrappers use one
[output writer](../scripts/guide_outputs.py). The following ownership changes are in the working tree after that release.
Synthetic fixtures cannot establish the frequency of these failures in production.

### Consolidation after v1.13.4

| Area | Current owner and compatibility boundary |
|---|---|
| Round A | [Packed feature operations](../core/features/feature_packed.h) and [MEX input validation](../core/legacy/source/MexReader.h) are shared. The [feature contract](feature_barcodes.md#shared-barcode-and-matrix-code) describes each consumer's conversions. |
| Round B, CBQ | [CbqWriter](../core/legacy/source/input/CbqWriter.cpp) owns block sizing, compression, indexing and finalization. The [CLI](../core/legacy/source/input/cbq_ordered_encoder.cpp) still parses FASTQs and checks mate identifiers. |
| Round B, SLAM | [SlamDump.cpp](../slam/source/SlamDump.cpp) owns dump and weight headers, ordered weight records, and per-file, per-read VB normalization. Dump replay still streams records. The [regression](../tests/test_slam_cbq_io.sh) pins the three dump versions and two weight modes to pre-refactor bytes from `de6817f`. |
| Round C, Flex | [libscrna](../core/features/libscrna) owns the cell-calling stages, PCG headers and original Simple Good–Turing header with its license. [libflex](../flex/source/libflex/Makefile) builds the four orchestration objects. The Flex Solo adapter links to [core](../core/legacy/source/SoloFeature_flexfilter.cpp), preserving separate tag-aware and legacy settings. |
| Round C, multi-library | The build, CLI, host archive and test sources use `PfMulti`. No live source, build rule or exported API in this repository referenced the five removed `CrMulti` pairs. Out-of-tree users of those internal headers must migrate to `PfMulti`. The active `CrMultimapRescuePolicy` remains separate. [PfMultiConfig](../core/legacy/source/PfMultiConfig.cpp) now parses a section identically at the next section boundary and at EOF, preserving the existing empty-header exception. |
| Round C, features | The two counters compile the [same queue, memory pool and heatmap sources](../core/features/feature_helpers) through their original paths. Their hash tables, lookup rules, defaults and feature winners remain separate. The [sweep](../scripts/a375_feature_sweep.sh) keeps its historical executable by default. |

The FIFO fix preserves all queued UMI neighbors when a full ring grows.
Before the fix a [256-UMI connected component](../core/features/process_features/tests/test_umi_neighbors.py)
gave 15 or 16 counts on each original binary across UMI lengths 9–16.
After the fix each case gives one. This is a synthetic stress case.
The sweep reporting correction skips Matrix Market dimensions and selects the
filtered output only when the user supplies filtered barcodes.

The findings and proposed actions below describe the original review snapshot.

### Transcriptome records in the genomic noY output

Before the routing repair, `--outSAMtype BAM Unsorted --quantMode TranscriptomeSAM
--emitNoYBAM yes --keepBAM yes` placed 3,150 records in the noY output.
Only 1,050 were genomic non-Y alignments. The other 2,100 were transcriptome
records. The [direct writer](../core/legacy/source/BAMoutput.cpp) now separates
transcriptome output from genomic routing at construction. The test checks
each read name in the genomic partitions and in the transcriptome file.

## 1. Standalone Flex can delete input files

**Reproduced. Critical. Small repair.** Both Docker names, [`flexfilter` and `run_flexfilter_mex`](../docker/Dockerfile#L129), point at the same tool. In a disposable input directory I supplied the three valid `InlineHashDedup_` files, ordinary `barcodes.tsv` and `features.tsv` files, and no ordinary `matrix.mtx`. The process exited 0, reported one cell with 1,209 UMIs and left only the three prefixed files. The two ordinary files were gone. Until repaired, keep prefixed inputs in a separate directory.

The [CLI selects the prefix by probing the matrix](../flex/tools/flexfilter/run_flexfilter_mex.cpp#L369). To satisfy the [library's plain-name loader](../flex/source/libflex/FlexFilter.cpp#L1335), it [unlinks all three plain paths](../flex/tools/flexfilter/run_flexfilter_mex.cpp#L416) before creating temporary links. This also removes regular files. It then [unlinks the paths again and rediscovers the files for export by probing the barcode file](../flex/tools/flexfilter/run_flexfilter_mex.cpp#L444). The separate [FlexFilterIO loader](../flex/source/libflex/FlexFilterIO.cpp#L187) has another prefix fallback. I traced this failure to the standalone tool. I found no evidence that the integrated STAR Flex path runs this CLI.

**Repair and acceptance.** Resolve one complete set of three paths once. Pass those paths to both filtering and export. Keep the existing preference for a complete ordinary set. Reject incomplete or mixed sets if no complete set exists. Remove all input-directory writes. Test ordinary, prefixed, mixed, existing links and read-only inputs. Compare the full directory inventory, file bytes and link targets before and after success and failure. Preserve the filtered counts and sample labels. Cover the [older tool copy](../core/legacy/tools/flexfilter/run_flexfilter_mex.cpp#L416) by forwarding it to the canonical source or retiring it after checking consumers.

## 2. Final BAM failures still report success

**Reproduced. High. Small to medium repair.** Each ordinary single-end control produced 24 readable records. With the final destination linked to Linux's always-failing `/dev/full`, both sorted and unsorted runs returned 0, printed `finished successfully` and created `Log.final.out`. The sorted run used the samtools sorting backend. The earlier sorter repair checks temporary spill reads. Here the error occurs after the sorter hands records to the final writer.

[Sorted output](../core/legacy/source/bamSortByCoordinate.cpp#L300) ignores BGZF write and close status. The ordinary unsorted path has [unchecked writes](../core/legacy/source/BAMoutput.cpp#L762) and [unchecked flush and close](../core/legacy/source/STAR.cpp#L2554). [Tagged unsorted](../core/legacy/source/bamSortByCoordinate.cpp#L584), sample routing, Y/noY and transcriptome handles have related unchecked operations. Those additional destinations were inspected in source only.

**Repair and acceptance.** Share checked BGZF write and finalization helpers. Preserve the first failure and destination name, close all owned handles once, and propagate the failure before reporting completion. Add final-destination faults to the [required BAM tests](../.github/workflows/ci-partial-builds.yml) alongside the existing [dual-output regression](../tests/test_bamsort_dual_output.py). Require nonzero exit and no success marker even when only one output fails. Keep valid record order, tags and counts unchanged. Exercise a late close failure independently of a short write.

## 3. Matrix readers disagree over the same counts

**Reproduced. High. Medium repair in stages.** I changed only the declared entry count from three to two in a 2 × 2 Matrix Market file. The rows were alpha and beta, the columns AAAA and CCGG, and the three records in order were `1 1 11`, `2 2 6`, `1 2 30`. All three consumers accepted both files.

| Consumer | Correct header | Header declares two entries |
|---|---|---|
| [PfMultiMerge::readMex](../core/legacy/source/PfMultiMerge.cpp#L307), direct C++ harness | 3 entries | 3 entries |
| [call_features](../core/features/process_features/src/call_features.c#L248), CCGG with minimum ratio 3 | alpha, 30 | beta, 6 |
| [soloCellFiltering](../core/legacy/source/SoloFeature_loadRawMatrix.cpp#L70), TopCells 1 | CCGG | AAAA |

The merge reader consumes all valid-looking rows. The C reader stops storing at the declared count. Solo reads exactly that many without checking each extraction or trailing data. With three declared and only two present, merge and feature calling also succeeded on plain and gzip input. I did not run the short case through Solo. On a separate Flex fixture the [active two-pass loader](../flex/source/libflex/FlexFilter.cpp#L1430) accepted three entries declared as four. Its storage log reported three and the printed summary reported four. The two passes agree even when both read the same incomplete input.

**Repair and acceptance.** Start with a common set of tiny valid and invalid matrices consumed by all four paths. Validate the header, axis lengths, field parsing, index bounds, input status and exact number of stored records before publishing results. Check declared and parsed records as [Velocyto already does](../core/legacy/source/VelocytoMexWriter.cpp#L189). Include the previously identified [writer consistency issue](../core/legacy/source/MexWriter.cpp) in round-trip tests. Cover extra, missing and malformed rows, damaged gzip, inconsistent axes, empty matrices where supported, explicit zeros and duplicates. Preserve each caller's numeric conversion, ordering and treatment of valid duplicates. Count records independently of the sum of their values.

Share the streaming validation code across C++ readers after the tests pass. Keep the C adapter independently buildable with the same fixtures. Avoid forcing large, two-pass or column-subset workflows to materialize a full matrix. A shared test contract is the first step even if the C and C++ parsers remain separate.

## 4. The two CBQ encoders disagree on write failure

**Reproduced. High. Small immediate fix, medium consolidation.** One synthetic FASTQ record produced byte-identical CBQ files through the [standalone encoder](../core/legacy/source/input/cbq_ordered_encoder.cpp#L819) and the [library writer](../core/legacy/source/input/CbqWriter.cpp#L640). With `/dev/full`, the CLI reported one record encoded and exited 0. The library detected the failed flush. Its [Y/noY caller](../core/legacy/source/input/CbqYNoYWriter.cpp#L93) already checks the return value.

The two source files separately implement packing, compression, block headers, indexes and finalization. The CLI tests stream state before buffered output is flushed. The shared writer flushes explicitly but [does not check the final close](../core/legacy/source/input/CbqWriter.cpp#L763).

**Repair and acceptance.** Check flush and close in both entry points first. Move the CLI onto the shared writer, retaining FASTQ parsing, mate validation, CLI options and header handling in the adapter. Test empty, single, paired, ambiguous-base, multi-block and boundary-sized inputs. Compare bytes under identical codec settings, decoded records and index offsets. Check memory and throughput before removing the CLI's string views.

## 5. Guide outputs can overwrite one another or mix runs

**Reproduced. Medium. Small guard, medium publication change.** Both [PIP](../scripts/count_pipseq_guides.py#L159) and [SPLIT](../scripts/count_splitseq_guides.py#L164) accepted a count table destination equal to `<mex-dir>/matrix.mtx`. Each exited 0 and left TSV text in place of the matrix. In a separate PIP case, a missing parent for the metrics path caused exit 1 after the new matrix had replaced the old one. The previous table remained.

**Repair and acceptance.** Validate all input and output destinations together before writing. Reject collisions including equivalent relative paths and existing aliases. Stage each file on its destination filesystem. Check each destination before publishing, support rollback on a failed replacement and define how readers identify a complete set if a run is interrupted. Separate files on different filesystems cannot be committed atomically with a series of renames. Test preservation of a prior result on early and late errors.

Share the [PIP matrix formatter](../scripts/count_pipseq_guides.py#L84) and [SPLIT formatter](../scripts/count_splitseq_guides.py#L66) with an explicit count column and explicit barcode order. Keep PIP reads or occupied bins and SPLIT qualifying UMIs selected by their existing callers. The [PIP](../core/features/pipseq_guides/count.cpp#L27) and [SPLIT](../core/features/splitseq_guides/count.cpp#L21) FASTQ readers also duplicate record checks and mate matching. First test whether the existing [core reader](../core/legacy/source/input/FastxMateReaders.h) preserves the guide tools' gzip, ID and error behavior. Otherwise extract just their shared reader.

## 6. Tests and build dependencies leave gaps

**Verified by Make dry runs, individual test runs and workflow inspection.** These changes are small enough to precede broader refactors.

| Gap | Evidence | Proposed check |
|---|---|---|
| Native tests built without execution | [process_features Makefile](../core/features/process_features/Makefile#L94) schedules 15 test programs as prerequisites with no command to run them. The discovery, UMI neighbor and shell regression tests do run. I built the 15 and separately ran all 14 self-contained programs. All 14 exited 0. [test_pf_api](../core/features/process_features/tests/test_pf_api.c#L18) requires four paths and was only built. | Create one list of self-contained tests and run each serially, propagating the first failure. Supply a synthetic fixture for the API driver. Add that target to the required feature-tools job. Verify that a deliberately failing test fails the job. |
| Changed headers can leave stale objects | After a clean build, `make -n -W include/call_features.h call_features` and the same check with `include/mex_writer.h` both said up to date. The [manual dependencies](../core/features/process_features/Makefile#L127) recognize `include/common.h`, which triggered recompilation in the control. | Generate per-object dependency files for C and C++ with `-MMD -MP`, include them and clean them. Check that public header changes rebuild the affected objects and relink both standalone and integrated consumers. |
| Duplicate build target | [make all](../Makefile#L17) includes both names. [Both recipes](../build/tools.mk#L46) call the same submake. The dry run issued two `process_features tools` invocations. They can contend under parallel make. I did not reproduce a parallel build failure. | Make `feature-barcodes-tools` depend on `process-features-tools` with no second submake. Preserve both public target names. Check default, all and both explicitly requested in parallel. |
| Guide wrapper edits can skip CI | The [Docker build](../docker/Dockerfile#L89) runs both guide suites. The [PR](../.github/workflows/ci-pr.yml#L5), [dev-release](../.github/workflows/ci-dev-release.yml#L8) and [master](../.github/workflows/ci-master.yml#L7) path lists omit both `scripts/count_*seq_guides.py` wrappers. A wrapper-only edit misses these workflows. | Add both paths and any shared helper to all three lists. Test workflow selection for representative changed paths and compare the shared portions of the lists in CI. Preserve branch-specific release triggers. |

## Where one implementation should own the behavior

The scan considered tracked C, C++, header and Python files in core, flex, slam, scripts and mcp_server, excluding third-party, test, data and archival paths by name. Of 1,388 candidate paths, 588 were symlinks. The remaining 800 files had eight groups of byte-identical contents over 200 bytes. Similarity across normalized 14-line windows guided inspection. These are triage figures, not a count of defects or a complete inventory of build targets. The review followed the active Makefiles, compiler log and dependency file before classifying copies.

| Area | Owner and evidence | Refactor boundary |
|---|---|---|
| Feature UMI neighbors | [process_features](../core/features/process_features/src/assignBarcodes.c#L2481) and [feature_barcodes](../core/features/feature_barcodes/src/assignBarcodes.c#L1225) still have the same corrected neighbor loop. [Docker tests both](../docker/Dockerfile#L86). | **Small.** Share the packed-base enumeration in one C helper. Keep hash lookup, clique handling and counting in their existing callers. Require the existing every-position test on both binaries and test nonmultiples of four. |
| Feature counters | [process_features](../build/tools.mk#L5) owns the public build. The [compatibility copy](../core/features/feature_barcodes/README.md#L1) has different defaults and data structures. [One script](../scripts/a375_feature_sweep.sh#L7) defaults to the older path and [another](../scripts/test_cr_multi.sh#L73) requires it. Heatmap, memory and queue each have identical source and header copies. | **Small in parts, large as a replacement.** Share identical helpers only after testing both builds. Stabilize both interfaces before migrating the scripts. Do not redirect old invocations silently. |
| Flex matrix writer | The clean build compiled [core MexWriter.cpp](../core/legacy/source/MexWriter.cpp). Thirteen object dependency entries referenced [flex/source/MexWriter.h](../flex/source/MexWriter.h), currently identical to the [core header](../core/legacy/source/MexWriter.h). The [standalone link](../flex/tools/flexfilter/Makefile#L16) searches Flex headers first and links the core object. | **Small.** Forward the Flex header to core. Verify both include orders and clean exported builds. Retire the divergent Flex implementation after checking standalone consumers. Keep Flex-only utilities in place. |
| Flex cell calling | [libflex](../flex/source/libflex/Makefile#L18) builds four orchestration objects and uses [libscrna headers](../flex/source/libflex/FlexFilter.h#L6). Historical OrdMag, EmptyDrops and occupancy sources remain beside them. The compiled [Solo adapter](../core/legacy/source/SoloFeature_flexfilter.cpp#L166) distinguishes tag-aware defaults. The [other copy](../flex/source/SoloFeature_flexfilter.cpp#L158) hardcodes 10,000 simulations and 0.001 FDR. | **Small to medium.** Verify standalone, host and packaging builds against libscrna, then remove unused copies or provide forwarding headers. Keep validated tag-aware and legacy settings separate. The duplicate source alone does not establish a runtime policy discrepancy. |
| Multi-library processing | The [core object list](../core/legacy/source/Makefile#L238) selects `PfMultiConfig`, `PfMultiAssign`, `PfMultiMerge`, `PfMultiMexStub` and `PfMultiProcess`. A parallel set of `CrMulti` files remains. | **Medium.** Check downstream builds and exported headers before retiring those five older pairs. Preserve [CrMultimapRescuePolicy](../core/legacy/source/CrMultimapRescuePolicy.cpp), a different active component. |
| Guide versus RNA policy | The [guide targets](../build/tools.mk#L76) already compile the core RNA decoders. The [SPLIT guide adapter](../core/features/splitseq_guides/count.cpp#L311) explicitly sets Edit2, a 10-base UMI, posterior 0.95 and frequency backup. The [guide contract](SPLITSEQ_RNA.md#L347) documents its own settings. [RNA settings](../core/legacy/source/parametersDefault#L1668) can be overridden. | **Keep distinct.** Test shared decoding under matching inputs and document the effective preset. A guide run does not inherit overrides from a separate RNA invocation. Changing thresholds, tie handling, UMI merging or which counts feed a caller requires a separate decision. |

The eighth identical pair is the Simple Good–Turing header in [core](../core/legacy/source/SimpleGoodTuring/sgt.h) and [libscrna](../core/features/libscrna/include/SimpleGoodTuring/sgt.h). Establish their upstream ownership and packaging requirements before deduplicating them. The repository's shared [multi-gene UMI resolver](../core/legacy/source/MultiGeneUmiCr.cpp) and [adapter tests](../docker/Dockerfile#L76) provide a useful model for consolidating a primitive while preserving call-site policy.

## Original suggested order of work

1. **Protect inputs and completion status.** Land standalone Flex input preservation first. Follow with separate final BAM and CBQ failure checks. Pair each repair with its synthetic regression.
2. **Make incomplete results fail consistently.** Add the common matrix cases and harden one reader at a time. Add guide output collision checks and publication tests. Keep scientific output comparisons on valid inputs.
3. **Make the build enforce the tests.** Enable the 14 self-contained programs, add the API fixture, fix path selection and dependency tracking, and remove the duplicate submake. These are independent of the reader work.
4. **Consolidate incrementally.** Start with the Flex writer header, packed UMI helper and guide I/O. Follow with the CBQ writer and shared matrix validation. Defer wholesale feature-counter replacement and historical source removal until there is a consumer inventory and parity coverage.

Effort labels describe scope. Small changes affect a helper or build target. Medium changes span callers or formats and need compatibility tests. See the [v1.13.4 notes](RELEASE_NOTES_v1.13.4.md) for repairs from the earlier module review.

## Evidence and limits

Local results are grouped by finding. See `flexprobe.log` for input preservation, `bam.log` for the four BAM checks, `mex.log` and `flexcount.log` for matrix parsing, `cbq.log` for encoder status, and `guides-probe.log` for the guide outputs. The test and build inventory is in `test-run.log`, `feature-tests.plan`, `headers.log`, `make.plan`, `physical.txt` and `build-owners.log`.

The [artifact index](../tests/ARTIFACTS.md#module-consistency-review-2026-12-11) points to the local probe sources, checksums, control outputs, test logs and build observations. The merge test called the production C++ reader directly. The CBQ comparison used the CLI and a small client of the production writer. BAM, Flex, guide, feature-calling and cell-filtering probes used their actual executables or wrappers. No full datasets, production jobs, performance benchmarks or hosted CI runs were used for this review.
