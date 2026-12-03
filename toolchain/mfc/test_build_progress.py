import pytest

from .build import _parse_progress, _progress_filename


@pytest.mark.parametrize(
    "line, expected",
    [
        ("[42/156] Building Fortran object a/b/m_x.fpp.o", ("42", "156", "Building Fortran object a/b/m_x.fpp.o")),
        ("[ 16%] Building Fortran object a/b/m_x.fpp.o", ("16", None, "Building Fortran object a/b/m_x.fpp.o")),
        ("[100%] Linking Fortran executable simulation", ("100", None, "Linking Fortran executable simulation")),
        ("Scanning dependencies of target simulation", None),
        ("[x/y] nope", None),
    ],
)
def test_parse_progress(line, expected):
    assert _parse_progress(line) == expected


def test_progress_filename_strips_extension_and_truncates():
    assert _progress_filename("Building Fortran object a/b/m_x.fpp.o", 30) == "m_x.fpp"
    assert _progress_filename("Building Fortran object a/" + "n" * 50 + ".o", 30) == "n" * 27 + "..."
    assert _progress_filename("Building Fortran object a/" + "n" * 50 + ".o", 40) == "n" * 37 + "..."


def test_progress_filename_needs_three_words():
    assert _progress_filename("Linking simulation", 30) is None
    assert _progress_filename("", 30) is None
