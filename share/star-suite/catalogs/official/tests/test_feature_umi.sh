#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
mkdir -p "$tmp/combined build/scripts"
touch "$tmp/combined build/scripts/run_multiomics.py"
cat > "$tmp/capture" <<'EOF'
#!/usr/bin/env bash
printf '%s\n' "$@"
EOF
chmod +x "$tmp/capture"
export STAR_FEATURE_EXECUTABLE="$tmp/capture"
unset STAR_FEATURE_UMI_DEDUP STAR_BIN ATAC_PEAK_MEX_BIN
for script in scripts/run_{catatac_trimodal,hiv_dogma_four_arm}_downsample_smoke.sh; do
  args=(--star-suite-dir "$tmp/combined build" --atac-to-gex "$tmp/map" --output-root "$tmp/output" --dry-run)
  if [[ $script == *hiv* ]]; then args+=(--full-root "$tmp/full" --downsample-root "$tmp/small"); fi
  preview=$("$script" "${args[@]}")
  [[ $preview == *scripts/run_multiomics.py* && $preview != *feature_umi_exec.sh* ]]
  for mode in connected legacy; do
    preview=$("$script" "${args[@]}" --feature-umi-dedup "$mode")
    [[ $preview == *feature_umi_exec.sh* && $preview == *"STAR_FEATURE_UMI_DEDUP=$mode"* ]]
    actual=$(STAR_FEATURE_UMI_DEDUP=$mode scripts/feature_umi_exec.sh --pfMultiConfig "a b")
    [[ $actual == $'--pfMultiConfig\na b\n--crAssignUmiDedup\n'"$mode" ]]
  done
  if "$script" "${args[@]}" --feature-umi-dedup bogus 2>/dev/null; then exit 1; fi
done
export STAR_FEATURE_UMI_DEDUP=legacy
[[ $(scripts/feature_umi_exec.sh --version) == --version ]]
if scripts/feature_umi_exec.sh --pfMultiConfig data --crAssignUmiDedup connected 2>/dev/null; then exit 1; fi
echo 'PASS: CAT-ATAC and DOGMA-HIV UMI arguments'
