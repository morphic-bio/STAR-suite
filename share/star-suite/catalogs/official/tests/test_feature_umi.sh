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
[[ $(scripts/feature_umi_exec.sh --pfMultiConfig=data) == $'--pfMultiConfig=data\n--crAssignUmiDedup\nlegacy' ]]
STAR_SUITE_DIR="$tmp/combined build" STAR_BIN_DEFAULTED=1 ATAC_PEAK_MEX_BIN_DEFAULTED=1
SCRIPT_DIR="$PWD/scripts"
source scripts/feature_smoke_runtime.sh
check() { verify_feature_umi "$tmp/out" "$tmp/record"; }
mkdir -p "$tmp/out/cr_assign/"{Protein/adt,Custom/table}
echo 'namespace_context.library_id=table' > "$tmp/out/cr_assign/Custom/table/assignBarcodes.api_run.txt"
if check 2>/dev/null; then exit 1; fi
receipt="$tmp/out/cr_assign/Protein/adt/assignBarcodes.api_run.txt"
printf 'mode=in_process_pf_api\numiDedup=connected\n' > "$receipt"
if check 2>/dev/null; then exit 1; fi
printf 'mode=in_process_pf_api\numiDedup=legacy\n' > "$receipt"
check
grep -q 'legacy unversioned$' "$tmp/record"
echo 'umiDedupRule=legacy_one_hop_max_lex_v2' >> "$receipt"
check
grep -q 'legacy legacy_one_hop_max_lex_v2$' "$tmp/record"
