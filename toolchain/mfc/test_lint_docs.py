"""Tests for the validation page-tree check in lint_docs.py."""

from mfc.lint_docs import _markdown_issues, check_built_html, check_validation_tree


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


# Doxygen markdown pitfalls (check_doxygen_markdown); each case renders wrong under Doxygen 1.16.1


def _issues(text, hand_written=True):
    return [msg for _, msg in _markdown_issues(text, hand_written)]


def test_pipe_in_table_math_or_code_fails():
    assert any("ends the table cell" in m for m in _issues("| a | \\f$|v|\\f$ |"))
    assert any("ends the table cell" in m for m in _issues("| a | `x|y` |"))
    assert not _issues("| a | \\f$\\vert v\\vert\\f$ |")
    assert not _issues("text \\f$|v|\\f$ outside a table")


def test_digit_after_closing_formula_fails():
    assert any("swallowed" in m for m in _issues("over \\f$\\pm\\f$0.5 us"))
    assert not _issues("over \\f$\\pm 0.5\\f$ us and \\f$2\\pi\\f$ and \\f$x\\f$ 2")


def test_misplaced_bold_fails():
    for bad in ("shear-**thickening**", "\\f$\\Sigma\\f$**:**", "a**b**c", "`c`**:**"):
        assert any("literally" in m for m in _issues(bad)), bad
    for good in ("**bold**: text", "(**b**)", "**a**-b", "\\*\\*: legend", "**Q / Q\\***: x"):
        assert not _issues(good), good
    assert any("<b>" in m for m in _issues("**Elliptic PDE for \\f$\\Sigma\\f$:**"))


def test_markup_in_double_quotes_fails():
    assert any("double quotes" in m for m in _issues('the "reads `x`\nstale" bug'))
    assert not _issues('a "quoted" word and `code`')


def test_md_links_flags_and_percent_fail():
    assert any("@ref" in m for m in _issues("see [P](validation_positivity.md)"))
    assert any("@ref" in m for m in _issues("see `docs/documentation/amr.md`"))
    assert any("en-dash" in m for m in _issues("built with --mpi"))
    assert not _issues("built with `--mpi`, or with\n`--gpu` on the next line")
    assert any("breaks across lines" in m for m in _issues("a plain `./mfc.sh\n  build` run"))
    assert any("%%" in m for m in _issues("`bc_x%beg`"))
    assert any("single %" in m for m in _issues("`bub_pp%%` inputs"))
    assert not _issues("`bc_x%%beg` and 50% done")
    # READMEs are escaped by docs/examples.sh, so these rules do not apply there
    assert not _issues("built with --mpi and `bc_x%beg`", hand_written=False)


def test_built_html_check(tmp_path):
    page = '<div class="contents"><p>Sod <b>[Sod1978:]</b> built with &ndash;mpi; | a | b | c |</p><a href="x_8md.html">x</a></div>'
    (tmp_path / "p.html").write_text(page)
    errors = "\n".join(check_built_html(tmp_path))
    for what in ("unresolved \\cite key", "en-dash", "table printed as text", "missing page x_8md.html"):
        assert what in errors, what
    (tmp_path / "p.html").write_text('<div class="contents"><p>Fine text \\(x|y\\) and <span class="tt">--mpi</span>.</p></div>')
    assert check_built_html(tmp_path) == []


def test_ascii_and_readme_names(tmp_path):
    from mfc.lint_docs import check_ascii, check_readme_names

    (tmp_path / "docs" / "documentation").mkdir(parents=True)
    (tmp_path / "docs" / "documentation" / "a.md").write_text("@page a A\n\nplain - text, x^2 and \\f$\\rho\\f$\n")
    assert check_ascii(tmp_path) == []
    (tmp_path / "docs" / "documentation" / "a.md").write_text("@page a A\n\nan em—dash and m³\n")
    errors = check_ascii(tmp_path)
    assert len(errors) == 1 and "U+2014" in errors[0] and "U+00B3" in errors[0]
    case = tmp_path / "examples" / "1D_x"
    case.mkdir(parents=True)
    (case / "readme.md").write_text("# X\n")
    assert len(check_readme_names(tmp_path)) == 1


def test_code_references(tmp_path):
    from mfc.lint_docs import check_code_references

    (tmp_path / "src").mkdir()
    (tmp_path / "src" / "m_a.fpp").write_text("module m_a\n#:def GPU_X(a=None)\n#:enddef\ncontains\n  subroutine s_real()\n  end subroutine\nend module\n")
    (tmp_path / "examples" / "1D_here").mkdir(parents=True)
    doc = tmp_path / "docs" / "documentation"
    doc.mkdir(parents=True)
    (doc / "p.md").write_text("@page p P\n\n`s_real`, `m_a`, `$:GPU_X(...)`, examples/1D_here, examples/1D_prefix_\n")
    assert check_code_references(tmp_path) == []
    (doc / "p.md").write_text("@page p P\n\nexamples/1d_here\n")
    assert len(check_code_references(tmp_path)) == 1  # wrong case, even on a case-insensitive file system
    (doc / "p.md").write_text("@page p P\n\n`s_gone`, `$:GPU_GONE(...)`, examples/1D_gone, `patch_icpp(1)%%no_such_attr`\n")
    errors = "\n".join(check_code_references(tmp_path))
    for what in ("`s_gone`", "GPU_GONE", "examples/1D_gone", "no_such_attr"):
        assert what in errors, what
