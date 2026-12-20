# Shared by the CAT-ATAC and DOGMA-HIV launchers after option parsing.
STAR_SUITE_DIR="$(realpath -m "${STAR_SUITE_DIR}")"
PEAK_SUBCOMMAND=()
if [[ -f "${STAR_SUITE_DIR}/scripts/run_multiomics.py" ]]; then
  if [[ "$STAR_BIN_DEFAULTED" == 1 ]]; then
    STAR_BIN="${STAR_SUITE_DIR}/scripts/run_multiomics.py"
  fi
  if [[ "$ATAC_PEAK_MEX_BIN_DEFAULTED" == 1 ]]; then
    ATAC_PEAK_MEX_BIN="${MULTIOMICS_BIN:-${STAR_SUITE_DIR}/build/native/multiomics}"
    PEAK_SUBCOMMAND=(atac-peak-mex)
  fi
else
  # Older releases shipped these harnesses and the peak helper in STAR Suite.
  if [[ "$STAR_BIN_DEFAULTED" == 1 ]]; then
    STAR_BIN="${STAR_SUITE_DIR}/core/legacy/source/STAR"
  fi
  if [[ "$ATAC_PEAK_MEX_BIN_DEFAULTED" == 1 ]]; then
    ATAC_PEAK_MEX_BIN="${STAR_SUITE_DIR}/core/features/libchromap_contract/star_multiome_atac_peak_mex"
  fi
fi
STAR_BIN="$(realpath -m "${STAR_BIN}")"
ATAC_PEAK_MEX_BIN="$(realpath -m "${ATAC_PEAK_MEX_BIN}")"
case "${STAR_FEATURE_UMI_DEDUP:-}" in
  '') FEATURE_ENV=("STAR_BIN=$STAR_BIN") ;;
  connected|legacy)
    FEATURE_ENV=("STAR_BIN=$SCRIPT_DIR/feature_umi_exec.sh" "STAR_FEATURE_EXECUTABLE=$STAR_BIN"
                 "STAR_FEATURE_UMI_DEDUP=$STAR_FEATURE_UMI_DEDUP")
    ;;
  *) echo "ERROR: --feature-umi-dedup expects connected or legacy" >&2; exit 2 ;;
esac

# Both smoke experiments have a read-based feature library. The HIV state
# table has a namespace receipt, but never enters the feature counter.
verify_feature_umi() {
  local run=$1 record=$2 receipt mode rule
  local -a receipts=()
  [[ -n "${STAR_FEATURE_UMI_DEDUP:-}" ]] || return 0
  for receipt in "$run"/cr_assign/*/*/assignBarcodes.api_run.txt; do
    [[ -f "$receipt" ]] || continue
    grep -qx 'mode=in_process_pf_api' "$receipt" || continue
    mode=$(sed -n 's/^umiDedup=//p' "$receipt")
    rule=$(sed -n 's/^umiDedupRule=//p' "$receipt")
    if [[ "$mode" != "$STAR_FEATURE_UMI_DEDUP" ]]; then
      echo "Unexpected feature UMI mode in $receipt" >&2
      return 1
    fi
    receipts+=("feature_umi_observed=${receipt#"$run"/} $mode ${rule:-unversioned}")
  done
  if (( ! ${#receipts[@]} )); then
    echo "No read-based feature UMI receipt under $run/cr_assign" >&2
    return 1
  fi
  printf '%s\n' "${receipts[@]}" >> "$record"
}
