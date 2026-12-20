#!/usr/bin/env bash
# The combined smoke harness accepts a single executable in STAR_BIN.
set -euo pipefail
: "${STAR_FEATURE_EXECUTABLE:?Missing feature executable}"
case "${STAR_FEATURE_UMI_DEDUP:-}" in
  connected|legacy) ;;
  *) echo "Expected connected or legacy" >&2; exit 2 ;;
esac
feature_run=0
for option in "$@"; do
  case "$option" in
    --pfMultiConfig|--pfMultiConfig=*) feature_run=1 ;;
    --crAssignUmiDedup|--crAssignUmiDedup=*) echo "Duplicate UMI policy" >&2; exit 2 ;;
  esac
done
if (( feature_run )); then
  set -- "$@" --crAssignUmiDedup "$STAR_FEATURE_UMI_DEDUP"
fi
exec "$STAR_FEATURE_EXECUTABLE" "$@"
