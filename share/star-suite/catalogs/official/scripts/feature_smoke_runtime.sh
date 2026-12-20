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
