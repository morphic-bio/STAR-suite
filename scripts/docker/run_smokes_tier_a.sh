#!/bin/bash
# Run Tier A smoke tests in-container (self-contained; no /storage required)
# Usage: ./scripts/docker/run_smokes_tier_a.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
BASE_IMAGE_TAG="${IMAGE_TAG:-biodepot/star-suite:latest}"
TEST_IMAGE_TAG="${TEST_IMAGE_TAG:-biodepot/star-suite:test-tier-a}"
MAKE_JOBS="${MAKE_JOBS:-16}"
STAR_SUITE_COMMIT_SHA="${STAR_SUITE_COMMIT_SHA:-$(git -C "${REPO_ROOT}" rev-parse HEAD)}"

cd "$REPO_ROOT"

# Ensure Tier A test image exists (built from suite-base).
if ! docker image inspect "$TEST_IMAGE_TAG" &>/dev/null; then
    echo "Tier A test image $TEST_IMAGE_TAG not found. Building it..."
    docker build \
        --target test-tier-a \
        -f docker/Dockerfile \
        -t "$TEST_IMAGE_TAG" \
        --build-arg MAKE_JOBS="$MAKE_JOBS" \
        --build-arg STAR_SUITE_COMMIT_SHA="$STAR_SUITE_COMMIT_SHA" \
        .
fi

echo "Running Tier A smoke tests in container..."
echo "  Base image tag: $BASE_IMAGE_TAG"
echo "  Test image tag: $TEST_IMAGE_TAG"
echo ""

# STAR_BIN for tests that use source-relative paths; runtime has STAR in /usr/local/bin
export STAR_BIN="/usr/local/bin/STAR"
export TRANSCRIPTVB_FINALIZE_BIN="/usr/local/bin/transcriptvb_finalize"
export TRIM_QC_FASTQ_BIN="/usr/local/bin/trim_qc_fastq"
export TRIM_QC_MERGE_BIN="/usr/local/bin/trim_qc_merge"

run_test() {
    local name="$1"
    local script="$2"
    echo "=== $name ==="
    if docker run --rm \
        -e STAR_BIN="$STAR_BIN" \
        -e TRANSCRIPTVB_FINALIZE_BIN="$TRANSCRIPTVB_FINALIZE_BIN" \
        -e TRIM_QC_FASTQ_BIN="$TRIM_QC_FASTQ_BIN" \
        -e TRIM_QC_MERGE_BIN="$TRIM_QC_MERGE_BIN" \
        -w /build \
        "$TEST_IMAGE_TAG" \
        bash -c "cd /build && $script"; then
        echo "PASS: $name"
        return 0
    else
        echo "FAIL: $name"
        return 1
    fi
}

failed=0

run_test "run_solo_smoke" "tests/run_solo_smoke.sh" || failed=1
run_test "plain_scrna_exact_counts" "python3 tests/test_scrna_gex_counts.py" || failed=1
run_test "inline_cb_velocyto" "python3 tests/test_inline_cb_velocyto.py" || failed=1
run_test "solo_cell_filtering_contract" "tests/run_solo_cell_filtering_contract.sh" || failed=1
run_test "perturb_addons_contract" "tests/run_perturb_addons_contract.sh" || failed=1
run_test "runtime_alignment_exclusion" 'python3 tests/test_runtime_alignment_exclusion.py --star "$STAR_BIN" --out "$(mktemp -d)/run"' || failed=1
run_test "pf_permit_validation" "python3 -m unittest discover -s tests -p test_pf_dynamic_permit_validation.py -v" || failed=1
run_test "flex_gdna_removed" "python3 tests/test_flex_gdna_removed.py" || failed=1
run_test "run_scrna_sidecar_off_golden" "tests/run_scrna_sidecar_off_golden.sh" || failed=1
run_test "run_spatial_r1_tap_guard" "tests/run_spatial_r1_tap_guard.sh" || failed=1
run_test "test_visium_hd_gex_sidecar_concurrency" "python3 tests/test_visium_hd_gex_sidecar_concurrency.py" || failed=1
run_test "index_junction_routes" "bash tests/run_index_junction_routes_test.sh" || failed=1
run_test "slam_bulk_regression" "SLAM_REQUANT_BIN=/usr/local/bin/slam_requant bash tests/run_slam_bulk_regression.sh" || failed=1
run_test "test_snp_mask_build_smoke" "tests/slam/test_snp_mask_build_smoke.sh" || failed=1
run_test "run_molecule_first_native_smoke" "tests/run_molecule_first_native_smoke.sh" || failed=1
run_test "run_adapter_clip_synthetic_test" "tests/run_adapter_clip_synthetic_test.sh" || failed=1
run_test "run_transcriptvb_scatter_gather_smoke" "tests/run_transcriptvb_scatter_gather_smoke.sh" || failed=1
run_test "run_trim_qc_merge_smoke" "tests/run_trim_qc_merge_smoke.sh" || failed=1
run_test "run_star_trim_qc_smoke" "tests/run_star_trim_qc_smoke.sh" || failed=1

echo ""
if [ $failed -eq 0 ]; then
    echo "All Tier A smoke tests passed."
else
    echo "Some Tier A smoke tests failed."
    exit 1
fi
