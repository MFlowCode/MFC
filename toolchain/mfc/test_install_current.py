"""Tests for skipping cmake --install when bin/<target> is already the staged build.

cmake --install deletes and rewrites the installed binary even when it is unchanged, so a
concurrent run exec'ing it failed with "Text file busy": in a parallel ./mfc.sh test, each
convergence test's inner ./mfc.sh run reinstalled the binaries the other tests were running.
"""

import os

from mfc.build import _install_is_current


class FakeTarget:
    def __init__(self, root):
        self.root = root
        self.name = "simulation"

    def get_staging_dirpath(self, _case):
        return os.path.join(self.root, "staging")

    def get_install_binpath(self, _case):
        return os.path.join(self.root, "install", "bin", self.name)


def _write(path, data, mtime):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as f:
        f.write(data)
    os.utime(path, ns=(mtime, mtime))


def _setup(tmp_path, staged_mtime=10**18, installed_mtime=10**18, installed_data=b"elf"):
    target = FakeTarget(str(tmp_path))
    _write(os.path.join(target.get_staging_dirpath(None), "simulation"), b"elf", staged_mtime)
    if installed_data is not None:
        _write(target.get_install_binpath(None), installed_data, installed_mtime)
    return target


def test_an_installed_copy_of_the_staged_build_is_current(tmp_path):
    assert _install_is_current(_setup(tmp_path), None)


def test_a_relinked_build_is_reinstalled(tmp_path):
    assert not _install_is_current(_setup(tmp_path, staged_mtime=2 * 10**18), None)


def test_a_partial_copy_is_reinstalled(tmp_path):
    assert not _install_is_current(_setup(tmp_path, installed_data=b"e"), None)


def test_a_missing_install_is_installed(tmp_path):
    assert not _install_is_current(_setup(tmp_path, installed_data=None), None)


def test_a_target_without_a_staged_binary_is_installed(tmp_path):
    target = FakeTarget(str(tmp_path))
    _write(target.get_install_binpath(None), b"elf", 10**18)
    assert not _install_is_current(target, None)
