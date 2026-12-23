import pytest

from mfc import common
from mfc.packer import pack as pack_module


@pytest.fixture
def pack(monkeypatch):
    """A Pack whose metadata does not need a configured build."""
    monkeypatch.setattr(pack_module.input, "load", lambda *args, **kwargs: None)
    monkeypatch.setattr(pack_module, "get_configured_targets", lambda case: [])
    monkeypatch.setattr(common, "generate_git_tagline", lambda: "git")
    monkeypatch.setattr(common, "get_cpuinfo", lambda: "cpu")

    entry = pack_module.PackEntry("D/prim.1.00.000050.dat", [1.0])
    result = pack_module.Pack()
    result.entries = {entry.filepath: entry}
    return result


@pytest.mark.parametrize(
    "name, metadata",
    [
        ("pack", "pack-metadata.txt"),
        ("out", "out-metadata.txt"),  # "out.txt" ends in characters of ".txt"
        ("context.txt", "context-metadata.txt"),
        ("flux", "flux-metadata.txt"),
    ],
)
def test_save_names_the_metadata_file_after_the_pack_file(pack, tmp_path, name, metadata):
    pack.save(str(tmp_path / name))

    assert sorted(p.name for p in tmp_path.iterdir()) == sorted([name if name.endswith(".txt") else name + ".txt", metadata])
