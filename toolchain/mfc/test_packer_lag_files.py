"""Tests for the Lagrangian output files in toolchain/mfc/packer/pack.py.

Each rank writes its own lag_bubble_evol_<rank>.dat and stats_lag_bubbles_<rank>.dat,
starting with a header line. A rank that owns no bubble writes the header and
nothing else, which a one-rank run never produces: with one bubble on two ranks,
the packer failed on that file and the test could not be run.
"""

from mfc.packer import pack, tol


def _case(tmp_path, files):
    for name, text in files.items():
        (tmp_path / "D").mkdir(exist_ok=True)
        (tmp_path / "D" / name).write_text(text)
    return pack.compile(str(tmp_path))


HEADER = " currentTime particleID x y z\n"


def test_a_rank_with_no_bubble_packs_as_an_empty_entry(tmp_path):
    packed, err = _case(tmp_path, {"lag_bubble_evol_0.dat": HEADER, "lag_bubble_evol_1.dat": HEADER + " 0.1 1 0.5 0.5 0.0\n", "stats_lag_bubbles_0.dat": " proc_rank, particleID, x\n"})
    assert err is None, err
    assert packed.find("D/lag_bubble_evol_0.dat").doubles == []
    assert packed.find("D/stats_lag_bubbles_0.dat").doubles == []
    assert packed.find("D/lag_bubble_evol_1.dat").doubles == [0.1, 1.0, 0.5, 0.5, 0.0]


def test_a_malformed_lagrangian_file_is_still_an_error(tmp_path):
    _, err = _case(tmp_path, {"lag_bubble_evol_0.dat": HEADER + " 0.1 nonsense\n"})
    assert err is not None and "lag_bubble_evol_0.dat" in err


def test_an_empty_entry_survives_a_golden_round_trip(tmp_path):
    """The golden is written and read back: an empty entry is written as the path and a trailing space."""
    packed, err = _case(tmp_path, {"lag_bubble_evol_0.dat": HEADER, "lag_bubble_evol_1.dat": HEADER + " 0.1 1 0.5 0.5 0.0\n"})
    assert err is None, err
    golden = tmp_path / "golden.txt"
    golden.write_text("\n".join(str(e) for e in packed.entries.values()))  # the golden lines Pack.save writes
    loaded = pack.load(str(golden))
    assert loaded.find("D/lag_bubble_evol_0.dat").doubles == []
    assert loaded.find("D/lag_bubble_evol_1.dat").doubles == [0.1, 1.0, 0.5, 0.5, 0.0]


def _particle_pack(rows):
    """A particle evolution file with one 16-column row per (time, ID, x)."""
    return pack.Pack([pack.PackEntry("D/lag_particle_evol_0.dat", [v for time, pid, x in rows for v in (time, pid, x, *[0.5] * 13)])])


GOLDEN_ROWS = [(0.0, 1.0, 0.1), (0.0, 2.0, 0.2), (0.1, 1.0, 0.3), (0.1, 2.0, 0.4)]


def test_the_order_of_a_ranks_particles_is_not_compared():
    candidate = _particle_pack([GOLDEN_ROWS[i] for i in (1, 0, 3, 2)])
    _, msg = tol.compare(candidate, _particle_pack(GOLDEN_ROWS), tol.Tolerance(1e-10, 1e-10))
    assert msg is None, msg


def test_a_changed_particle_still_fails():
    wrong_value = GOLDEN_ROWS[:3] + [(0.1, 2.0, 0.41)]
    swapped_particles = GOLDEN_ROWS[:2] + [(0.1, 2.0, 0.3), (0.1, 1.0, 0.4)]
    for rows in (wrong_value, swapped_particles):
        _, msg = tol.compare(_particle_pack(rows), _particle_pack(GOLDEN_ROWS), tol.Tolerance(1e-10, 1e-10))
        assert msg is not None
