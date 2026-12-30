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


def test_cells_follow_the_particle_source(tmp_path):
    from .test.case import create_input_graded_particles

    create_input_graded_particles(str(tmp_path))
    rows = np.loadtxt(os.path.join(tmp_path, "input", "particles.dat"))
    os.makedirs(os.path.join(tmp_path, "restart_data"))
    rows.tofile(os.path.join(tmp_path, "restart_data", "el_particles_0.dat"))
    edges = [np.linspace(0.0, 1.0, n + 1) for n in (120, 25, 25)]
    cloud = {"num_particle_clouds": 1, "particle_cloud(1)%particle_type": "EL_PARTICLE", "particle_cloud(1)%num_particles": len(rows)}
    file_cloud = {**cloud, "particle_cloud(1)%packing_method": "file", "particle_cloud(1)%filepath": "input/particles.dat"}
    two_files = {**file_cloud, "num_particle_clouds": 2, **{k.replace("(1)", "(2)"): v for k, v in file_cloud.items() if "(1)" in k}}

    def found(params, case_dir=str(tmp_path)):
        cells, count = load_balance.case_particle_cells(params, case_dir, edges, 3, state_single=False)
        order = np.lexsort(cells.T)
        return cells[order].tolist(), count[order].tolist()

    from_input = found({})
    assert sum(from_input[1]) == len(rows)
    assert found(file_cloud) == from_input
    assert found({**cloud, "particle_cloud(1)%packing_method": 2}) == from_input  # generated cloud: the state file
    assert found(two_files) == (from_input[0], [2 * n for n in from_input[1]])
    assert load_balance.case_particle_cells({**cloud, "particle_cloud(1)%packing_method": 2}, os.path.join(tmp_path, "input"), edges, 3) is None
    stale = {**cloud, "particle_cloud(1)%packing_method": 2, "particle_cloud(1)%num_particles": len(rows) + 1}
    generated = {**cloud, "particle_cloud(1)%packing_method": 2}
    for params, state_single in ((stale, False), (generated, True), (generated, None)):
        assert load_balance.case_particle_cells(params, str(tmp_path), edges, 3, state_single=state_single) is None

    # A sample keeps the particle count, and each x slab's count to a few percent
    shuffled = os.path.join(tmp_path, "shuffled.dat")
    np.random.default_rng(0).permutation(rows).tofile(shuffled)
    slabs = [np.linspace(0.0, 1.0, 5), *edges[1:]]
    _, count = load_balance.cloud_cells(shuffled, len(rows), False, slabs, 1)
    _, sampled = load_balance.cloud_cells(shuffled, len(rows), False, slabs, 1, sample_bytes=rows.nbytes // 4)
    assert np.isclose(sampled.sum(), len(rows))
    assert np.allclose(sampled, count, atol=0.03 * len(rows))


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
