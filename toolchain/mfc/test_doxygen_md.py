"""Tests for the Doxygen markdown escaping used by the docs generators."""

from mfc.doxygen_md import escape_cell, escape_document, escape_prose


def test_escape_prose():
    assert escape_prose("requires --mpi; see a%b and `x%y`") == "requires `--mpi`; see a%%b and `x%%y`"
    assert escape_prose("arguments after -- go to run") == "arguments after `--` go to run"
    assert escape_prose("50% and a%%b and `--x`") == "50% and a%%b and `--x`"
    assert escape_prose("write D/x_<rank>.dat, #step and #2502") == "write D/x_\\<rank>.dat, \\#step and #2502"


def test_escape_cell():
    assert escape_cell("max |a|") == "max \\|a\\|"
    assert escape_prose("defaults to $VERROU_HOME/bin/valgrind or $HOME/.local") == "defaults to `$VERROU_HOME/bin/valgrind` or `$HOME/.local`"
    assert escape_prose("skip with --no-* flags") == "skip with `--no-*` flags"


def test_escape_document():
    ids = {"amr": "amr", "case": "case"}
    src = "# Title\n\nSee `docs/documentation/amr.md` and $x_1$, `--flag` and --flag, [l](https://e.org/a%2Fb).\n\n```bash\n# comment --x a%b\n```\n"
    out = escape_document(src, ids, readme=True)
    assert out.startswith("## Title")
    assert "@ref amr" in out and "\\f$x_1\\f$" in out and "`--flag` and `--flag`" in out
    assert "https://e.org/a%2Fb" in out
    assert "# comment --x a%b" in out  # fenced code untouched
