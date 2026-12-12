# GitHub Actions CI/CD Policy

This document defines when STAR Suite CI should run, what it should execute,
and when artifacts are published.

## Goals

- Keep PR feedback fast.
- Avoid expensive publishes on every push.
- Publish reproducible multi-arch artifacts for stable branches/tags.
- Reuse the Docker multi-stage build already in this repo.

## Trigger Matrix

| Event | Branch/Tag | Build Scope | Tests | Publish |
|---|---|---|---|---|
| Pull Request | any | Docker build sanity (`amd64`) | Tier A | No |
| Push | `dev-release`, `dev-release-*` | integration build (`amd64`) | Tier A + selected fixture-free checks | Optional `dev-release-<sha>` image |
| Push | `master` | full multi-arch build (`amd64`,`arm64`) | required checks | Yes (`latest`, `master-<sha>`) |
| Tag Push | `v*` | release multi-arch build | release gates | Yes (version tags + release assets + PPA source upload) |
| Scheduled (optional) | nightly | drift detection build | extended checks | Optional `nightly` tag |

Branch and tag policy:

- `master` is production/stable. Stable release tags (`vX.Y.Z`) are cut from
  `master` after release-candidate validation.
- `dev-release` is the moving advanced-user preview branch for the next release.
  It should contain only work that is intended for the next production release,
  not raw experimental development.
- `dev-release-vX.Y.Z` is the optional version-scoped release-candidate branch.
  Use it when a candidate needs multiple fixes without moving the general
  `dev-release` pointer unpredictably.
- `vX.Y.Z-rcN` tags are immutable prerelease tags cut from `dev-release` or
  `dev-release-vX.Y.Z`. Use these for reproducible advanced-user testing and
  bug reports.
- After an RC is accepted, merge the version branch to `master` with
  `git merge --no-ff`, then tag `vX.Y.Z`.

Tag policy:

- Release-candidate tags retain the RC suffix in artifact and image names, but
  validate the embedded base product version (for example, `v1.7.0-rc2`
  contains a binary reporting `1.7.0`) and use the base release-notes file.

- Tags matching `v0.*` are treated as prereleases.
- Tags containing `-alpha`, `-beta`, `-rc`, or `-dev` are treated as prereleases.
- Prerelease tags publish versioned container images and GitHub prereleases, but do not move Docker `latest`.
- Stable tags (`v1.0`, `v1.1.0`, etc.) publish versioned images and update Docker `latest`.

## Path Filters (Implemented)

`ci-pr.yml`, `ci-dev-release.yml`, and `ci-master.yml` are path-scoped and trigger only when at least one of these changes:

- `.github/workflows/ci-pr.yml`
- `.github/workflows/ci-partial-builds.yml`
- `.github/workflows/ci-dev-release.yml`
- `.github/workflows/ci-master.yml`
- `.github/workflows/release.yml`
- `docker/**`
- `scripts/count_pipseq_guides.py`, `scripts/count_splitseq_guides.py` and `scripts/guide_outputs.py`
- `scripts/a375_feature_sweep.sh`, `scripts/test_cr_multi.sh` and `tools/feature_barcodes/assignbarcodes_mex_stub.py`
- `scripts/docker/**`
- `scripts/release/**`
- `core/**`
- `flex/**`
- `slam/**`
- `tests/**`
- `debian/**`
- `Makefile`
- `build/**`
- `README.md`
- `docs/Github-actions.md`
- `docs/Star-binary-distribution.md`

`release.yml` is tag-driven (`v*`) and intentionally does not use path filters.

## Test Tiers

### Clean Partial Builds

PR, dev-release, master, and release workflows call `ci-partial-builds.yml`.
Publishing waits for this gate. Each matrix job starts from a fresh source
export and runs **one** target without first building `core` or `all`:
`core`, `core-static`, `core-htslib`, `host-api`, `release-companion-tools`,
`star-feature-call`, `feature-barcodes-tools`, `process-features-lib`, and
`yremove-tools`. Only the standalone feature-tools job installs system HTSlib
headers; the other jobs must use the bundled copy. Logs are retained as
workflow artifacts.

The `host-api` job uses its freshly built STAR and host library for four
mandatory BAM checks. The job installs the `samtools` command for comparison.

- `make -C core/legacy/source test_SamtoolsSorter` checks sorted and FIFO
  spill integrity, shared temporary directories and failures during I/O.
- `bash tests/run_bamsort_samtools_byte_parity.sh` compares single-end and
  paired-end BAMs with `samtools sort` after decompression.
- `python3 tests/test_bamsort_dual_output.py` requests sorted and unsorted
  BAMs with CB/UB tags in one run. It checks each read against the input
  and compares the full records and their order with separate output runs
  and a run that fits in memory.
- `python3 tests/test_bam_finalization.py` sends final BAM output to
  `/dev/full` and requires an error exit without a success marker. It checks
  direct output, both sorting backends and failures in either of two outputs.
  It also verifies that Y and non-Y genomic splits exclude transcriptome
  records with both values of `--keepBAM`.

The host job runs `tests/test_slam_cbq_io.sh` for SLAM dump versions 1–3,
direct and merged output, buffered and streamed VB weights, record limits,
format checksums, short or overfull worker parts and failing destinations.
It compares the CBQ CLI and writer
byte for byte and decodes ordered single-end, paired and gzip input.
The `yremove-tools` job checks incomplete FASTQs and output collisions.
The Launchpad job includes cancellation during startup and with a child
holding a pipe open.

The host job builds `make -C core/legacy/source mex-integrity-harness` and
`make -C flex/tools/flexfilter` after STAR. It runs
`python3 tests/test_output_integrity.py core` to verify that standalone Flex
preserves the input directory, matrix readers reject inconsistent counts
and both COO and CSR writers reject invalid coordinates. The job also builds
`ocm-multi-unit-tests` and runs `python3 tests/test_ocm_mex.py`. The tiny OCM
fixture checks pooled and sample counts, existing filtered matrices,
Velocyto layers, gzip, forced spill and malformed input.
`python3 tests/test_hardening_inputs.py core` covers both mates of the ordered
CBQ encoder, truncated gzip streams, existing outputs, and standalone Flex
sample destinations and summaries. An omitted sample list, a blank
list and named samples with no cells have separate controls. The PfMulti parser test checks the last
library column with LF and CRLF line endings.

The host job also checks archive members, source links and both include
orders with `tests/test_module_ownership.py`. The historical
`scripts/test_cr_multi.sh` now tests the production PfMulti parser using
synthetic configurations. The EmptyDrops suite checks the shared stages.
The tag-aware fixture compares calls and full candidate ledgers between
the in-process Flex caller and `scrna_simpleed` for one and two tags.

The `feature-barcodes-tools` job runs `python3 tests/test_output_integrity.py caller`
and `python3 tests/test_feature_mex.py` on a common set of valid and damaged
matrices. A Linux linker wrapper captures the sparse arrays passed to
EmptyDrops, including offsets for empty columns and explicit zeros.
The tests check plain-file precedence over gzip, preservation of compressed
input during in-place conversion and preservation of prior protein exports
on invalid input, including repeated exports through directory aliases.
`python3 tests/test_hardening_inputs.py caller` checks feature metadata,
duplicate cell–feature totals, representable count totals, small inputs
and guide output failures. The `star-feature-call` job runs
`python3 tests/test_hardening_inputs.py wrapper` to check that a failure
during ambient-FDR leaves the earlier GMM and ambient results together.
The host job also forces a file replacement failure after two successful
installs using `tests/test_output_batch.c`. The tests check recovery of
the original file and removal of newly installed files.
Protein and hash outputs also have end-to-end checks.
The job runs the native feature programs, the saved
feature baseline, packing and decoding checks, both counters' UMI and
offset-aware rescue tests, and the guide publication rollback test.
The UMI test includes 12-base cell barcodes and a component wide enough to
force two FIFO expansions. The rescue checks include configured and inferred
barcode lengths in the CLI and API.
`tests/test_feature_helpers.py` checks FIFO order, pool expansion and
both heatmap formats. `tests/test_feature_sweep.py` checks executable
selection, saved arguments, raw and filtered totals, and rejection of
inconsistent reference matrices, axes and compressed copies.
`tests/test_feature_build_contract.py`
checks the three workflow path lists, incremental builds, the compatibility
alias and propagation of a deliberately failed test. The image build runs
both guide suites, including global PIP guide ties.

`tests/test_htslib_build_discovery.py` also checks custom HTSlib prefixes,
include overrides, missing dependencies, the default bundled includes, switching
between `HTSLIB=bundled` and `HTSLIB=external`, cached scans, and atomic
failure. It compiles and links the HTSlib preflight probe, and compiles an
object with a reported indirect `ParametersSolo.h` -> `htslib/khash.h` include
using a nonstandard HTSlib prefix. `core-external-htslib` is available as a
local partial-build case.

The independently built core binaries also run `tests/test_scrna_gex_counts.py`:
exact synthetic counts for default Solo and every UMI deduplication method,
Gene/GeneFull intron behavior, poly-G-tailed gzip reads, and filtered-cell
identity. The same check runs in Tier A against the packaged binary.
The `core` job then runs `mcp_server/tests/test_star_splitseq_pipseq_recipes.py`
with `STAR_RECIPE_E2E=required`: the two add-on recipes are rendered and their
commands run with the independently built binary on generated reads that use
the packaged barcode lists.
The original Solo smoke also requires exactly two molecules from three known
reads, in addition to BAM validity; a header-only matrix no longer passes.

Run the same regression matrix locally (compiler prerequisites required):

```bash
bash tests/run_partial_make_regression.sh
# Or select cases; each still gets its own fresh tree:
bash tests/run_partial_make_regression.sh release-companion-tools yremove-tools
bash tests/run_partial_make_regression.sh core-external-htslib
```

The runner uses working-tree versions of tracked files and keeps artifacts
under a fresh `/tmp/star-partial-make.*` (or a fresh `OUT_ROOT`). It never cleans
the caller's checkout. Source archives without Git should use the individual
documented Make commands instead.

### Runtime Tests

- Tier A:
  - self-contained smoke tests
  - public-data-only or synthetic surfaces
  - current Docker set: `tests/run_solo_smoke.sh`,
    `tests/test_scrna_gex_counts.py`,
    `tests/run_solo_cell_filtering_contract.sh`,
    `tests/run_perturb_addons_contract.sh`,
    `tests/test_runtime_alignment_exclusion.py`,
    `tests/run_scrna_sidecar_off_golden.sh`,
    `tests/run_spatial_r1_tap_guard.sh`,
    `tests/test_visium_hd_gex_sidecar_concurrency.py`,
    `tests/run_slam_bulk_regression.sh`,
    `tests/slam/test_snp_mask_build_smoke.sh`,
    `tests/run_molecule_first_native_smoke.sh`,
    `tests/run_adapter_clip_synthetic_test.sh`,
    `tests/run_transcriptvb_scatter_gather_smoke.sh`,
    `tests/run_trim_qc_merge_smoke.sh`, and
    `tests/run_star_trim_qc_smoke.sh`
  - Docker image construction also runs
    `make -C core/legacy/source test_MultiGeneUmiCr`, a deterministic
    20,000-case comparison of the shared resolver with both pre-refactor
    conventional-Solo and bridge rules
  - Docker image construction also runs `test_PipSeq`, `test_SplitSeq` and
    `test_SplitSeqTrim`, the decoder, counting and read-through trimming unit
    tests of the experimental split-pool and PIP RNA modes;
    `tests/run_perturb_addons_contract.sh` then runs both modes from FASTQ to
    matrices on generated inputs (including split-pool sample routing and
    read-through trimming) and checks the bundled barcode lists of the image
    against their source files
  - Docker image construction also runs `test-umi-neighbors` in
    `core/features/process_features` and `core/features/feature_barcodes`:
    every single-base substitution of 9- to 16-base feature UMIs, with
    transitive, competing-feature and tied-vote controls, from paired FASTQs
    to the matrix of each standalone counter
  - Docker image construction also runs `tests/test_splitseq_guide_counts.py`:
    guide placement, barcode support, family and call thresholds and the
    three UMI policies of the Parse v3 guide counter, from generated paired
    FASTQs to its count table, and its matrix through `call_features`;
    `tests/test_pipseq_guide_counts.py`: barcode decoding, target and spacer
    matching, BI bins, cell lists and the matrix of the PIP-seq guide
    counter, from generated paired FASTQs; and
    `tests/multi_feature/test_larry_dominant_calling.sh`: the dominance rule of
    `call_features`, its `feature_calls.csv` and `feature_call_details.csv`
    and its settings printout
  - `tests/run_solo_cell_filtering_contract.sh` checks cell filtering of a raw
    matrix (`--runMode soloCellFiltering`) and `--soloCellFilter TopCells` on
    generated matrices
  - the scRNA golden gate omits `--soloSpatialFeatureSidecar` and requires the
    raw GeneFull MEX files to remain byte-identical to feature-branch base
    commit `a996107e271c013e39f9398151deda0017da35d6`
  - the Visium HD producer-scheduler gate proves R1/STAR overlap, the R1-to-H0
    dependency, serial fallback ordering, bounded concurrent thread allocation,
    sibling process-group termination on failure, and that fused evidence mode
    cannot be selected with the historical serial schedule
  - the fused R1 tap is unit-tested as an ordered FIFO writer and its CLI guard
    rejects tap-only invocations before STAR opens ordinary read input
  - the molecule-first native smoke proves `--products` can select the real-valued
    soft policy without materializing an integer-policy directory
  - should run on PRs and all protected branch pipelines
- Tier B:
  - fixture-backed tests (for example `/storage` data)
  - run on self-hosted/manual/scheduled workflows only unless fixtures are
    explicitly available in CI

## Container Publishing Policy

- Image name: `biodepot/star-suite`
- `dev-release` pushes:
  - optional `biodepot/star-suite:dev-release-<sha>`
  - optional `biodepot/star-suite:dev-release-latest`
- `master` pushes:
  - `biodepot/star-suite:latest`
  - `biodepot/star-suite:master-<sha>`
- `v*` tags:
  - `biodepot/star-suite:vX.Y.Z`
  - update `latest` only for stable tags

## Binary Distribution Policy

For Ubuntu discoverability and package updates:

- Build/sign source package from CI release workflow.
- Upload source package to Launchpad PPA.
- Let Launchpad produce architecture-native binaries (`amd64`, `arm64`).
- Also publish release artifacts and checksums in GitHub Releases.

## Workflow Structure (Recommended)

- `ci-pr.yml`
  - trigger: pull_request
  - checks: lint + `amd64` build + Tier A
- `ci-dev-release.yml`
  - trigger: push to `dev-release` and `dev-release-*`
  - checks: integration build + Tier A (+ optional lightweight extras)
  - publish: optional `dev-release-<sha>` and `dev-release-latest`
- `ci-master.yml`
  - trigger: push to `master`
  - checks: required checks
  - publish: multi-arch stable images
- `release.yml`
  - trigger: tags `v*`
  - checks: release gates
  - publish: versioned images, GitHub release artifacts/checksums, PPA source
    upload
  - prerelease logic:
    - `v0.*` and `-alpha|-beta|-rc|-dev` tags are published as prereleases
    - prereleases do not retag Docker `latest`
  - Linux tarball builds:
    - build with Dockerfiles under `scripts/release/docker/`
    - publish an `ubuntu:22.04`-based `glibc234` tarball for broader compatibility
    - publish an `ubuntu:24.04`-based `glibc239` tarball for current systems
    - publish an installer bundle that auto-selects the correct tarball for the host
  - includes:
    - Docker container runtime/version validation for release tarballs on Ubuntu 22.04 and 24.04
    - Docker container installer-bundle selection/version validation on Ubuntu 22.04 and 24.04
    - Docker container smoke execution against installed release artifacts on Ubuntu 24.04
    - runtime dependency manifests captured from the validation containers and uploaded with release artifacts
    - Debian `.deb` builds in pinned Ubuntu 22.04 and 24.04 containers
    - Ubuntu 22.04 `.deb` install/uninstall validation on Ubuntu 22.04 and 24.04
    - Ubuntu 24.04 `.deb` install/uninstall validation on Ubuntu 24.04
    - optional Debian source package signing when signing secrets are configured

## Implemented Workflow Files

- `.github/workflows/ci-pr.yml`
- `.github/workflows/ci-dev-release.yml`
- `.github/workflows/ci-master.yml`
- `.github/workflows/release.yml`

## Local Make Helpers

The top-level Makefile includes release-branch helpers. They create local
branches/tags only; pushing remains a human-controlled step.

```bash
# Show the dev-release workflow commands.
make dev-release-help

# Create local dev-release and version-scoped candidate branches.
make dev-release-branch RELEASE_VERSION=1.1.0
# Optionally set DEV_RELEASE_BASE=<branch-or-sha> to seed the shared branch.

# Run the local build/preflight checks expected before pushing a candidate.
make dev-release-check

# After committing on dev-release-v1.1.0, create an immutable RC tag.
make dev-release-tag RELEASE_VERSION=1.1.0 RC=1
```

## Branch Protection and Release Gates

- Require PR checks before merge to protected branches.
- Require `CI Dev Release` before promoting from `dev-release-vX.Y.Z` to
  `master`.
- Restrict stable release tags to commits reachable from `master`.
- Restrict prerelease tags (`vX.Y.Z-rcN`) to commits reachable from
  `dev-release` or `dev-release-vX.Y.Z`.
- Use immutable tags for release images (`vX.Y.Z`) and keep checksums for all
  published assets.

## Required Secrets (Release Workflows)

- Container registry credentials (for push).
- Debian source-signing key material:
  - `DEB_SIGNING_KEY` (ASCII-armored private key)
  - `DEB_SIGNING_KEY_ID` (fingerprint or key ID)
  - `DEB_SIGNING_KEY_PASSPHRASE` (optional, for encrypted key)
- Launchpad credentials or upload token (PPA source upload).

## Release Validation and Signing Commands

- Local install/uninstall validation of generated `.deb`:
  - `scripts/release/validate_deb_install_uninstall.sh --deb <path-to-deb>`
- Local signing of source package artifacts:
  - `scripts/release/sign_source_package.sh --in-dir dist/release/source --key-id <KEY_ID>`

## Notes

- This policy is intentionally conservative on publish events to control CI
  cost and registry churn.
- It can be tightened further (for example, only publish `latest` on tags) if
  release discipline becomes stricter.

## Launchpad release gate (1.9.5.b)

`ci-launchpad.yml` runs for PRs, master, release candidates, and release tags.
It checks the portable configuration, relocated installed payload, required
Multiome inputs, runtime capabilities, job serialization/cancellation, and the
Chromium form/run/reload flow using tiny fixture processes. No biological
benchmark is run. Browser evidence is uploaded as a workflow artifact.
It also runs the contract part of the add-on recipe tests
(`mcp_server/tests/test_star_splitseq_pipseq_recipes.py`: registration,
required fields, rendered commands, shapes of the packaged lists); their
end-to-end part needs a STAR binary and runs in the `core` partial-build job.

`release.yml` requires both `partial-builds` and `launchpad-checks` before
`build-release-artifacts`, so failing UI tests block tarball and Debian builds
and their publication. Master/dev image publication also depends on this gate.
Launchpad source and launcher paths are included in the CI path filters.
