"""A system template's rdma_mpi default (<%! rdma_mpi_default = True %>) reaches GPU runs whose case does not set rdma_mpi."""

import types
import unittest
from unittest.mock import patch

from mako.template import Template

from . import run

OPT_IN = Template("<%! rdma_mpi_default = True %>\n")
PLAIN = Template("")


def _apply(template, gpu, params):
    case = types.SimpleNamespace(params=dict(params))
    with patch.object(run, "ARG", lambda name, *_: gpu if name == "gpu" else None):
        getattr(run, "__apply_template_defaults")(template, case)
    return case.params


class TestTemplateDefaults(unittest.TestCase):
    def test_gpu_run_on_an_opted_in_template_gets_rdma(self):
        self.assertEqual(_apply(OPT_IN, "mp", {})["rdma_mpi"], "T")

    def test_cpu_run_is_left_alone(self):
        self.assertNotIn("rdma_mpi", _apply(OPT_IN, "no", {}))

    def test_the_case_wins(self):
        self.assertEqual(_apply(OPT_IN, "acc", {"rdma_mpi": "F"})["rdma_mpi"], "F")

    def test_a_template_without_the_flag_is_left_alone(self):
        self.assertNotIn("rdma_mpi", _apply(PLAIN, "acc", {}))
