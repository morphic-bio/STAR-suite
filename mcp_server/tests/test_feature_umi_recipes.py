"""Feature UMI policy in STAR and environment-based recipes."""
from pathlib import Path

import pytest
import yaml

from mcp_server.schemas.workflow import WorkflowSchema
from mcp_server.tools import workflows

ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize("name", ["star_perturb_cr_compat", "cr_parity_100k"])
def test_policy(monkeypatch, name, tmp_path):
    path = ROOT / "mcp_server" / "workflows" / f"{name}.yaml"
    schema = WorkflowSchema(**yaml.safe_load(path.read_text()))
    monkeypatch.setattr(workflows, "get_workflow_schema", lambda _: schema)
    monkeypatch.setattr(workflows, "get_workflow_root", lambda _: ROOT)
    params = {p.name: p.default for p in schema.parameters if p.required and p.default is not None}
    params["genome_dir"] = str(tmp_path)
    if name == "star_perturb_cr_compat":
        params.update(read_files_cdna="rna.fq", read_files_cb_umi="cb.fq", solo_strand="Reverse",
                      pf_multi_config="libraries.csv", solo_cb_whitelist="whitelist.txt",
                      out_file_name_prefix=str(tmp_path / "run"))
    flag = "--crAssignUmiDedup"
    env = "STAR_FEATURE_UMI_DEDUP"
    for mode in (None, "connected", "legacy", "invalid"):
        args = params.copy()
        if mode:
            args["cr_assign_umi_dedup"] = mode
        validation = workflows.validate_workflow_parameters(name, args, check_paths=False)
        if mode == "invalid":
            assert not validation.valid
            assert any(f.field == "cr_assign_umi_dedup" for f in validation.field_errors)
            continue
        assert validation.valid, validation.errors
        result = workflows.render_workflow_command(name, args)
        if name == "star_perturb_cr_compat" and mode == "legacy":
            assert result.argv.count(flag) == 1
            assert result.argv[result.argv.index(flag) + 1] == mode
        else:
            assert flag not in result.argv
        expected = "legacy" if name == "cr_parity_100k" and mode == "legacy" else None
        assert result.env_overrides.get(env) == expected
