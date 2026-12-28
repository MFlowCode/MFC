"""
The Python cut search (load_balance.py) must keep the Fortran search's settings and place the cuts the simulation wrote for
the "Rank Cuts" regression case, whose golden keeps them, so the two searches cannot drift apart.
"""

import os
import re

import numpy as np

from . import common, load_balance, state
from .packer import pack


def test_settings_match_the_simulation():
    source = common.file_read(os.path.join(common.MFC_ROOT_DIR, "src", "simulation", "m_load_balance.fpp"))
    for name in ("min_width", "particle_cost", "face_cost", "min_gain"):
        value = re.search(rf"parameter\s*::\s*{name}\s*=\s*([0-9.]+)", source).group(1)
        assert float(value) == getattr(load_balance, name.upper()), name


def test_python_cuts_match_the_simulation(tmp_path):
    state.gARG.setdefault("case_optimization", False)
    from .test.case import create_input_graded_particles
    from .test.cases import list_cases

    case = next(b for b in list_cases() if "Rank Cuts" in b.trace).to_case()
    written = [int(v) for v in pack.load(os.path.join(common.MFC_TEST_DIR, case.get_uuid(), "golden.txt")).find("restart_data/lustre_rank_cuts_0.dat").doubles]
    n_ranks, at = written[:3], 3
    expected = []
    for n in n_ranks:
        expected.append(written[at : at + n + 1])
        at += n + 1

    create_input_graded_particles(str(tmp_path))
    edges = [load_balance.cell_edges(case.params, d) for d in range(3)]
    cells, count = load_balance.particle_cells(os.path.join(tmp_path, "input", "particles.dat"), edges, 3)
    cuts, balanced, _ = load_balance.rank_cuts(case.params, case.ppn, cells, count)

    assert balanced
    assert [c.tolist() for c in cuts] == expected
    assert np.prod(n_ranks) == case.ppn


def test_particle_file_follows_the_clouds():
    cloud = {"num_particle_clouds": 1, "particle_cloud(1)%particle_type": "EL_PARTICLE", "particle_cloud(1)%packing_method": "file", "particle_cloud(1)%filepath": "input/cloud.dat"}

    assert load_balance.particle_file({}) == "input/particles.dat"
    assert load_balance.particle_file({"particle_params%input_path": "input/bed.dat"}) == "input/bed.dat"
    assert load_balance.particle_file(cloud) == "input/cloud.dat"
    assert load_balance.particle_file({**cloud, "particle_cloud(1)%packing_method": 2}) is None


def test_particle_cells_skip_blank_and_comment_lines(tmp_path):
    rows = [f"{(i + 0.5) / 50} 0.5 0.5 0 0 0 1e-3" for i in range(50)]
    edges = [np.linspace(0.0, 1.0, 11)] * 3

    def cells(lines):
        path = os.path.join(tmp_path, "particles.dat")
        common.file_write(path, "\n".join(lines) + "\n")
        found, count = load_balance.particle_cells(path, edges, 3)
        return found.tolist(), count.tolist()

    plain = cells(rows)
    assert sum(plain[1]) == 50
    assert cells(["", "# x y z u v w radius", *rows[:20], "  # note", "", *rows[20:]]) == plain
