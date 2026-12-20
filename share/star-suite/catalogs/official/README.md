# STAR Suite Recipes

This public repository is the canonical home for reusable, non-core STAR Suite
recipes. It contains declarative workflows, open orchestration scripts, generic
scatter/gather contracts, and portable storage, site, and executor profiles.

STAR Suite itself owns compiled algorithms, output semantics, release tooling,
and core regression fixtures. Project-specific dataset manifests and delivery
automation belong in project catalogs such as `morphic-recipes`.

## Catalog use

The catalog follows `biodepot.recipe_catalog/v1`. A STAR Suite installation can
load a checkout directly:

```yaml
recipe_catalogs:
  - manifest: /path/to/STAR-suite-recipes/catalog.yaml
    trust: trusted
```

Use STAR Suite's catalog CLI to validate discovery without executing a recipe:

```bash
python3 -m mcp_server.recipe_cli --config /path/to/config.yaml catalog list
python3 -m mcp_server.recipe_cli --config /path/to/config.yaml recipe list
```

Released STAR Suite distributions vendor a reviewed, pinned snapshot so the
official recipes remain available offline. The Git repository is canonical for
development; the installed snapshot is canonical for a locked release run.

## Public boundary

Recipes accept data, reference, profile, and partition-manifest inputs. They do
not publish credentials, private transfer destinations, collaborator delivery
manifests, or any unpublished partition-generation implementation. Scripts in
this repository are open source under the MIT License.

See [CONTRIBUTING.md](CONTRIBUTING.md), [docs/OWNERSHIP.md](docs/OWNERSHIP.md),
and [docs/PARTITION_MANIFEST_CONTRACT.md](docs/PARTITION_MANIFEST_CONTRACT.md).

Reusable execution settings are separate from recipe identity. The profile
index includes generic Lustre, PSC Bridges-2, and Temporal/Slurm policies under
`profiles/`; project catalogs supply private accounts, roots, and delivery
settings without copying the workflows.

## Feature UMI correction in STAR Suite 1.14.1

For CAT-ATAC trimodal and DOGMA-HIV four-arm smoke tests, set
`star_suite_dir` (`--star-suite-dir`) to the **Multiomics** checkout that
contains the harnesses. Use a Multiomics build containing STAR Suite 1.14.0
or later. The recipes use its receipt-checking launcher and
`multiomics atac-peak-mex`. Set `MULTIOMICS_BIN`, `MULTIOMICS_MANIFEST`,
`MULTIOMICS_RECEIPT` and `MULTIOMICS_SOURCES_LOCK` for a nonstandard build.
Historical combined checkouts still use their own executable and peak helper.

Choose `feature_umi_dedup` in the catalog, pass `--feature-umi-dedup legacy`
to the script, or export `STAR_FEATURE_UMI_DEDUP=legacy`. Omission leaves
the executable default in place (connected components in 1.14.0).
Use `--dry-run` to check the executable and mode. The run record stores the
selection. An explicit mode requires a matching `umiDedup` in the read-based
`assignBarcodes.api_run.txt` receipts. The record includes each observed mode
and rule. STAR Suite 1.14.1 breaks legacy depth ties by largest UMI sequence
(`legacy_one_hop_max_lex_v2`). Version 1.14.0 kept the source in a tie and
left the rule unversioned. Reprocess feature reads to apply the change. Imported HIV state counts bypass UMI correction.

For a Multiomics count experiment, add `--crAssignUmiDedup,legacy` under
`[processing-options]`. This also covers read-based ADT, HTO and CellTag
libraries in DOGMA-plex. Gene expression and ATAC-only recipes are unaffected.

STAR Suite 1.14.1 also accepts independent `--crAssignGuideAnchor,exact`,
`--crAssignBarcodePrior,exact` and `--crAssignBarcodePseudocount,0.5`
entries under `[processing-options]`. The guide option checks constant
flanks only on eligible guide libraries. The CAT-ATAC free search and HIV
protein library have no such flank requirement. The barcode options affect
all read-based feature libraries. See the [STAR Suite mode guide](https://github.com/morphic-bio/STAR-suite/blob/v1.14.1/docs/feature_barcodes.md)
for the complete A375 and MSK settings and their limits.
