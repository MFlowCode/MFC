"""Tests for the validation page-tree check in lint_docs.py."""

from mfc.lint_docs import check_validation_tree


def _tree(tmp_path, hub_subs, groups, pages):
    doc = tmp_path / "docs" / "documentation"
    doc.mkdir(parents=True)
    (doc / "validation.md").write_text("@page validation Validation\n\n" + "".join(f"- @subpage {s}\n" for s in hub_subs))
    for name, (gid, subs) in groups.items():
        (doc / name).write_text(f"@page {gid} G\n\nOne line.\n\n" + "".join(f"- @subpage {s}\n" for s in subs))
    for name, (pid, status) in pages.items():
        (doc / name).write_text(f"@page {pid} P\n\n# P\n\n" + ("**Status:** validated.\n" if status else "Text.\n"))
    return tmp_path


def test_complete_tree_passes(tmp_path):
    root = _tree(
        tmp_path,
        ["validation-a"],
        {"validation_group_a.md": ("validation-a", ["validation_x", "ib_accuracy_limits"])},
        {"validation_x.md": ("validation_x", True), "ib_accuracy_limits.md": ("ib_accuracy_limits", True)},
    )
    assert check_validation_tree(root) == []


def test_orphan_page_fails(tmp_path):
    root = _tree(tmp_path, ["validation-a"], {"validation_group_a.md": ("validation-a", [])}, {"validation_x.md": ("validation_x", True)})
    errors = check_validation_tree(root)
    assert len(errors) == 1 and "in no validation group" in errors[0] and "validation_group_a.md" in errors[0]


def test_page_in_two_groups_fails(tmp_path):
    groups = {"validation_group_a.md": ("validation-a", ["validation_x"]), "validation_group_b.md": ("validation-b", ["validation_x"])}
    root = _tree(tmp_path, ["validation-a", "validation-b"], groups, {"validation_x.md": ("validation_x", True)})
    errors = check_validation_tree(root)
    assert len(errors) == 1 and "several validation groups" in errors[0]


def test_group_missing_from_hub_and_family_on_hub_fail(tmp_path):
    root = _tree(tmp_path, ["validation_x"], {"validation_group_a.md": ("validation-a", ["validation_x"])}, {"validation_x.md": ("validation_x", True)})
    errors = check_validation_tree(root)
    assert any("is not listed in validation.md" in e for e in errors)
    assert any("not a group page" in e for e in errors)


def test_missing_status_and_page_id_prefix(tmp_path):
    root = _tree(tmp_path, ["validation-a"], {"validation_group_a.md": ("validation-a", ["validation-y"])}, {"other_name.md": ("validation-y", False), "unrelated.md": ("unrelated", False)})
    errors = check_validation_tree(root)
    assert len(errors) == 1 and "other_name.md" in errors[0] and "**Status:**" in errors[0]
