"""Keep input files intact when output names alias them."""

import os

import pytest

from folding_demo.optimize import save_outputs
from folding_demo.output_paths import protect_inputs


@pytest.mark.parametrize("alias", ["direct", "symlink", "hardlink"])
def test_export_rejects_input_aliases(tmp_path, alias):
    source = tmp_path / "source.json"
    source.write_text("original", encoding="utf-8")
    output = tmp_path / "history.csv"
    if alias == "direct":
        output = source
    elif alias == "symlink":
        output.symlink_to(source)
    else:
        os.link(source, output)
    with pytest.raises(ValueError, match="must not overwrite"):
        protect_inputs(tmp_path, (output.name,), (source,))
    assert source.read_text(encoding="utf-8") == "original"
    protect_inputs(tmp_path, ("other.csv",), (source,))


def test_nonuniform_export_protects_uniform_baseline(tmp_path):
    source = tmp_path / "report.json"
    source.write_text("saved baseline", encoding="utf-8")
    with pytest.raises(ValueError, match="must not overwrite"):
        save_outputs({"uniform_baseline": {"source_report": str(source)}}, tmp_path)
    assert source.read_text(encoding="utf-8") == "saved baseline"
