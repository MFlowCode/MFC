from unittest.mock import MagicMock

import pytest

from ..common import MFCException
from . import run as run_mod


def test_invalid_job_options_abort_before_job_script_is_written(monkeypatch):
    """Validation must precede script generation so a bad invocation leaves no stale job script (#1511)."""
    args = {"verbose": 0, "clean": False, "archive": None, "nodes": 0, "tasks_per_node": 1, "mpi": True, "email": "", "targets": [], "input": "x", "--": []}
    generate = MagicMock()
    monkeypatch.setattr(run_mod, "ARG", lambda k, d=None: args.get(k, d))
    monkeypatch.setattr(run_mod, "get_targets", lambda t: [])
    monkeypatch.setattr(run_mod, "build", MagicMock())
    monkeypatch.setattr(run_mod.queues, "get_system", MagicMock())
    monkeypatch.setattr(run_mod, "__generate_job_script", generate)
    monkeypatch.setattr(run_mod, "__get_template", MagicMock())
    monkeypatch.setattr(run_mod, "__apply_template_defaults", MagicMock())
    with pytest.raises(MFCException, match="At least one node"):
        run_mod.run(targets=[], case=MagicMock(params={}))
    generate.assert_not_called()
