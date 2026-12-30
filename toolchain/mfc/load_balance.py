"""
Rank cuts that the simulation places for Lagrangian particles (src/simulation/m_load_balance.fpp), predicted before a run,
and an estimate of the GPU memory each rank needs.

Keep in step with m_load_balance.fpp and s_choose_rank_grid (src/common/m_mpi_common.fpp): a test compares both on the same bed.
"""

import os
import re

import numpy as np

MIN_WIDTH = 10
PARTICLE_COST = 6.6
FACE_COST = 18.0
MIN_GAIN = 0.95
NUM_STCLS_MIN = 5
MAP_CELLS = 3
CHUNK_SIZE = 16777216
SAMPLE_BYTES = 256 * 2**20
STATE_COLUMNS = 7  # values per particle in restart_data/el_particles_0.dat (num_lag_particle_input_vars)

# Memory per rank, measured on one MI300A (amdflang OpenMP; 3D, 1 fluid, WENO5, RK3)
FIXED_BYTES = 3.6 * 2**30
GAS_BYTES = 531.0  # per cell with its halo
EL_BYTES = 35.0  # per cell with its halo once Lagrangian particles are on
FIELD_BYTES = 8.6  # per cell with its halo and Eulerian field of the particles
SLOT_BYTES = 792.0  # per particle array slot: PARTICLE_STATE + PARTICLE_SCRATCH, host and device copies
PACK_SLOT_BYTES = 268  # MPI pack slot of one particle sent to a neighbor; send and receive buffers, written only as far as used
CALIBRATION = "tuo MI300A, amdflang OpenMP; 3D, 1 fluid, WENO5, four-way"
GPU_MEMORY_GB = {"tuo": 128}
GPUS_PER_NODE = {"tuo": 4}


def _flag(params, key):
    return str(params.get(key, "F")).strip().upper() in ("T", "TRUE", ".TRUE.")


def _named(params, key, names, default):
    value = params.get(key, default)
    return names.get(value, value) if isinstance(value, str) else int(value)


def cell_edges(params, d):
    """Cell boundaries along direction d (0, 1, 2) as pre_process writes them to x_cb.dat, y_cb.dat, z_cb.dat."""
    x, size = "xyz"[d], [params["m"], params.get("n", 0), params.get("p", 0)][d]
    beg, end = float(params[f"{x}_domain%beg"]), float(params[f"{x}_domain%end"])
    i = np.arange(size + 1, dtype=np.float64)
    if d == 1 and int(params.get("grid_geometry", 1)) == 2 and beg == 0.0:
        step = (end - beg) / float(2 * size + 1)
        edges = np.concatenate([[beg], beg + step * (2 * i[1:] - 1)])
    else:
        edges = beg + (end - beg) / float(size + 1) * i
    edges[-1] = end
    if _flag(params, f"stretch_{x}"):
        a, length = float(params[f"a_{x}"]), abs(edges[-1] - edges[0])
        lo, hi = float(params[f"{x}_a"]) / length, float(params[f"{x}_b"]) / length
        edges = edges / length
        for _ in range(int(params.get(f"loops_{x}", 1))):
            edges = edges / a * (a + np.log(np.cosh(a * (edges - lo))) + np.log(np.cosh(a * (edges - hi))) - 2.0 * np.log(np.cosh(a * (hi - lo) / 2.0)))
        edges = edges * length
    return edges


def _count_cells(values, edges, n_dims):
    """Cell keys of the particle rows in values that lie in the domain, and the number of particles in each."""
    n_cells = [len(e) - 1 for e in edges]
    cell = np.zeros((len(values), 3), dtype=np.int64)
    inside = np.ones(len(values), dtype=bool)
    for d in range(n_dims):
        x = values[:, d]
        inside &= (x >= edges[d][0]) & (x < edges[d][-1])
        cell[:, d] = np.searchsorted(edges[d], x, side="right") - 1
    cell = cell[inside]
    key = cell[:, 0] + n_cells[0] * (cell[:, 1] + n_cells[1] * cell[:, 2])
    return np.unique(key, return_counts=True)


def _key_cells(key, edges):
    """Cells (k x 3) of the cell keys of _count_cells."""
    n_cells = [len(e) - 1 for e in edges]
    return np.stack([key % n_cells[0], key // n_cells[0] % n_cells[1], key // (n_cells[0] * n_cells[1])], axis=1)


def particle_cells(path, edges, n_dims, sample_bytes=None):
    """
    Cells of the particles in the input file, as unique cells (k x 3) and the number of particles in each.
    With sample_bytes, only that many bytes spread over the file are read and the counts are scaled to the whole file.
    """
    size = os.path.getsize(path)
    if sample_bytes is None or sample_bytes >= size:
        starts, length = range(0, size, CHUNK_SIZE), CHUNK_SIZE
    else:
        n_blocks = max(1, sample_bytes // 65536)
        starts, length = (np.arange(n_blocks) * (size // n_blocks)).tolist(), 65536
    keys, counts, n_parsed, n_cols = [], [], 0, None
    with open(path, "rb") as f:
        tail = b""
        for start in starts:
            f.seek(start)
            block = f.read(length)
            if length == CHUNK_SIZE:
                block, tail = tail + block, b""
                cut = block.rfind(b"\n") + 1 if f.tell() < size else len(block)
                block, tail = block[:cut], block[cut:]
            else:
                first = block.find(b"\n") + 1 if start > 0 else 0
                block = block[first : block.rfind(b"\n") + 1]
            n_bytes = len(block)
            # Cloud files may hold blank and # lines, which pre_process skips
            if b"#" in block:
                block = re.sub(rb"(?m)^[ \t]*#[^\n]*", b"", block)
            lines = block.lstrip().split(b"\n", 1)[0].split()
            if not lines:
                continue
            n_cols = n_cols or len(lines)
            n_parsed += n_bytes
            values = np.fromstring(block, dtype=np.float64, sep=" ")
            k, c = _count_cells(values[: len(values) // n_cols * n_cols].reshape(-1, n_cols), edges, n_dims)
            keys.append(k)
            counts.append(c)
    key, inverse = np.unique(np.concatenate(keys), return_inverse=True)
    count = np.bincount(inverse, weights=np.concatenate(counts).astype(np.float64))
    if length != CHUNK_SIZE:
        count *= size / n_parsed
    return _key_cells(key, edges), count


def cloud_cells(path, n_particles, single, edges, n_dims, sample_bytes=None):
    """
    particle_cells of restart_data/el_particles_0.dat, the n_particles EL cloud particles pre_process wrote; single if --single.
    With sample_bytes, runs of records of about that many bytes are read and the counts are scaled.
    None if the file does not hold n_particles, as one left by an earlier pre_process.
    """
    real = np.float32 if single else np.float64
    if os.path.getsize(path) != n_particles * STATE_COLUMNS * np.dtype(real).itemsize:
        return None
    rows = np.memmap(path, dtype=real, mode="r").reshape(-1, STATE_COLUMNS)

    index = slice(None)
    if sample_bytes and rows.nbytes > sample_bytes:
        # Runs of records: single ones would page in the whole file
        run_length = 1024
        stride = run_length * (rows.nbytes // sample_bytes)
        n_runs = -(-len(rows) // stride)
        # Random start anywhere in each stride, wrapped at the end: lattices are periodic
        runs = np.arange(0, len(rows), stride) + np.random.default_rng(0).integers(0, stride, n_runs)
        index = (runs[:, None] + np.arange(run_length)).ravel() % len(rows)

    # Count the cells, scaled to all rows
    values = np.asarray(rows[index, :3], dtype=np.float64)
    key, count = _count_cells(values, edges, n_dims)
    return _key_cells(key, edges), count * (len(rows) / len(values))


def case_particle_cells(params, case_dir, edges, n_dims, sample_bytes=None, state_single=None):
    """
    Cells of the particles the case starts with and the number in each, or None if they are not written yet.
    Without EL particle clouds they are those of input_path. With clouds they are those of the state file pre_process writes.
    File-packed clouds are read from their own files, which hold the same rows and exist before pre_process runs.
    state_single is whether the state file is single precision, or None when pre_process has yet to write it.
    """

    def named(i, key, name, code):
        value = params.get(f"particle_cloud({i})%{key}")
        return value == code or str(value).lower() == name

    def at(path):
        return path if os.path.isabs(path) else os.path.join(case_dir, path)

    clouds = [i for i in range(1, int(params.get("num_particle_clouds", 0) or 0) + 1) if named(i, "particle_type", "el_particle", 3)]
    state = at(os.path.join("restart_data", "el_particles_0.dat"))

    # Files that hold the particles
    if not clouds:
        files = [at(params.get("particle_params%input_path", "input/particles.dat"))]
    elif all(named(i, "packing_method", "file", 3) for i in clouds):
        files = [at(params[f"particle_cloud({i})%filepath"]) for i in clouds]
    elif state_single is not None and os.path.isfile(state):
        n_particles = sum(int(params[f"particle_cloud({i})%num_particles"]) for i in clouds)
        return cloud_cells(state, n_particles, state_single, edges, n_dims, sample_bytes)
    else:
        return None
    if not all(os.path.isfile(f) for f in files):
        return None

    if len(files) == 1:
        return particle_cells(files[0], edges, n_dims, sample_bytes)

    # Merge the cells of several files
    parts = [particle_cells(f, edges, n_dims, sample_bytes and sample_bytes // len(files)) for f in files]
    cells, inverse = np.unique(np.concatenate([c for c, _ in parts]), axis=0, return_inverse=True)
    return cells, np.bincount(inverse.ravel(), weights=np.concatenate([n for _, n in parts]))


def equal_splits(n_cells, n_parts):
    q, rem = divmod(n_cells, n_parts)
    return np.array([r * q + min(r, rem) for r in range(n_parts + 1)])


def choose_rank_grid(params, num_procs):
    """Ranks along x, y, z of MFC's equal split (s_choose_rank_grid), or None if no layout is allowed."""
    m, n, p = params["m"], params.get("n", 0), params.get("p", 0)
    if _flag(params, "igr"):
        order = int(params["igr_order"])
    elif _named(params, "recon_type", {"weno": 1, "muscl": 2}, 1) == 1:
        order = int(params["weno_order"])
    else:
        order = int(params["muscl_order"])
    w = NUM_STCLS_MIN * order

    def pair(a, b):
        best, fct = None, 10.0 * abs((a + 1) / 1 - (b + 1) / num_procs)
        for i in range(1, num_procs + 1):
            if num_procs % i == 0 and (a + 1) // i >= w:
                g = abs((a + 1) / i - (b + 1) / (num_procs // i))
                if fct >= g and (b + 1) // (num_procs // i) >= w:
                    best, fct = (i, num_procs // i), g
        return best

    if n == 0:
        return (num_procs, 1, 1)
    if p == 0:
        r = pair(m, n)
        return r and (r[0], r[1], 1)
    if _flag(params, "fft_wrt"):
        r = pair(n, p)
        return r and (1, r[0], r[1])
    if _flag(params, "cyl_coord"):
        r = pair(m, n)
        return r and (r[0], r[1], 1)
    best, fct = None, 10.0 * abs((m + 1) / 1 - (n + 1) / 1) + 10.0 * abs((n + 1) / 1 - (p + 1) / num_procs)
    for i in range(1, num_procs + 1):
        if num_procs % i or (m + 1) // i < w:
            continue
        for j in range(1, num_procs // i + 1):
            if (num_procs // i) % j or (n + 1) // j < w:
                continue
            k = num_procs // (i * j)
            g = abs((m + 1) / i - (n + 1) / j) + abs((n + 1) / j - (p + 1) / k)
            if fct >= g and (p + 1) // k >= w:
                best, fct = (i, j, k), g
    return best


class _Search:
    """Cut search of m_load_balance.fpp over a fixed set of particle cells."""

    def __init__(self, cells, count, n_cells, num_procs, periodic):
        self.cells, self.count, self.n_cells, self.num_procs, self.periodic = cells, count, n_cells, num_procs, periodic

    def sum_loads(self, cuts, d):
        e, f = (d + 1) % 3, (d + 2) % 3
        n_line, n_e, n_f = cuts[d][-1], len(cuts[e]) - 1, len(cuts[f]) - 1
        block_e = np.searchsorted(cuts[e], np.arange(cuts[e][-1]), side="right") - 1
        block_f = np.searchsorted(cuts[f], np.arange(cuts[f][-1]), side="right") - 1
        b = block_e[self.cells[:, e]] + n_e * block_f[self.cells[:, f]]
        n_blocks = n_e * n_f
        counts = np.bincount(b * (n_line + 1) + self.cells[:, d] + 1, weights=self.count, minlength=n_blocks * (n_line + 1))
        counts = counts.reshape(n_blocks, n_line + 1).T
        area = np.diff(cuts[e]).astype(np.float64)[np.arange(n_blocks) % n_e] * np.diff(cuts[f]).astype(np.float64)[np.arange(n_blocks) // n_e]
        loads = np.zeros((n_line + 1, n_blocks))
        for i in range(1, n_line + 1):
            loads[i] = loads[i - 1] + area + PARTICLE_COST * counts[i]
        return loads

    @staticmethod
    def fill_blocks(loads, limit, n_parts):
        n_line = loads.shape[0] - 1
        trial = [0]
        for k in range(1, n_parts + 1):
            last, t = n_line - MIN_WIDTH * (n_parts - k), trial[-1]
            if last > t:
                fits = (loads[t + 1 : last + 1] - loads[t]) <= limit
                last = min(last, t + int(fits.sum(axis=0).min()))
            else:
                last = t
            trial.append(last)
            if n_parts > 1 and last - trial[-2] < MIN_WIDTH:
                return trial, False
        return trial, trial[-1] == n_line

    def cut_direction(self, cuts, d, n_parts):
        loads = self.sum_loads(cuts, d)
        lo, hi = 0.0, loads[-1].max()
        for it in range(31):
            limit = hi if it == 0 else 0.5 * (lo + hi)
            trial, fits = self.fill_blocks(loads, limit, n_parts)
            if fits:
                hi, cuts[d] = limit, np.array(trial)
            else:
                lo = limit

    def busiest_load(self, cuts):
        loads = self.sum_loads(cuts, 0)
        n_ranks = [len(c) - 1 for c in cuts]
        busiest = 0.0
        for b in range(loads.shape[1]):
            for k in range(n_ranks[0]):
                coords = [k, b % n_ranks[1], b // n_ranks[1]]
                width = [int(cuts[d][coords[d] + 1] - cuts[d][coords[d]]) for d in range(3)]
                faces = [(int(coords[d] > 0 or self.periodic[d]) + int(coords[d] < n_ranks[d] - 1 or self.periodic[d])) if n_ranks[d] > 1 else 0 for d in range(3)]
                block = float(width[0]) * float(width[1]) * float(width[2])
                load = loads[cuts[0][k + 1], b] - loads[cuts[0][k], b]
                halo = sum(1.0 / width[d] for d in range(3) if n_ranks[d] > 1)
                face = sum(faces[d] / float(width[d]) for d in range(3))
                load = load + (load - block) * halo + FACE_COST * block * face
                busiest = max(busiest, load)
        return busiest

    def search(self, best_load):
        found, n = None, self.num_procs
        for px in range(1, n + 1):
            if n % px:
                continue
            for py in range(1, n // px + 1):
                if (n // px) % py:
                    continue
                n_ranks = [px, py, n // (px * py)]
                if any(r > 1 and c < MIN_WIDTH * r for r, c in zip(n_ranks, self.n_cells)):
                    continue
                cuts = [np.array([0, c]) for c in self.n_cells]
                first = [None, None, None]
                for sweep in range(4):
                    for d in range(3):
                        if sweep == 0:
                            cuts = [np.array([0, c]) for c in self.n_cells]
                        self.cut_direction(cuts, d, n_ranks[d])
                        if sweep == 0:
                            first[d] = cuts[d]
                    if sweep == 0:
                        cuts = list(first)
                    load = self.busiest_load(cuts)
                    if load < best_load:
                        best_load, found = load, [c.copy() for c in cuts]
        return found, best_load


def rank_cuts(params, num_procs, cells, count):
    """
    Cuts along x, y, z (first cell of each rank, then the number of cells) that the simulation uses on a fresh start,
    whether they follow the particles, and the busiest rank's estimated load.
    """
    n_cells = [params["m"] + 1, params.get("n", 0) + 1, params.get("p", 0) + 1]
    grid = choose_rank_grid(params, num_procs)
    if grid is None:
        return None, False, None
    equal = [equal_splits(c, r) for c, r in zip(n_cells, grid)]
    periodic = [int(params.get(f"bc_{x}%beg", 0) or 0) == -1 for x in "xyz"]
    search = _Search(cells, count, n_cells, num_procs, periodic)
    equal_load = search.busiest_load(equal)
    found, load = search.search(MIN_GAIN * equal_load)
    if found is None:
        return equal, False, equal_load
    return found, True, load


def halo_width(params):
    """Ghost cells on each side of a rank's block (s_configure_coordinate_bounds)."""
    if _flag(params, "igr"):
        width = (int(params["igr_order"]) - 1) // 2 + 2
    elif _named(params, "recon_type", {"weno": 1, "muscl": 2}, 1) == 1:
        viscous = any(str(k).endswith("%Re(1)") for k in params)
        width = (2 if viscous else 1) * ((int(params["weno_order"]) - 1) // 2) + 2
    else:
        width = int(params["muscl_order"]) + 2
    fd_number = max(1, int(params.get("fd_order", 2)) // 2)
    width = max(width + fd_number, MAP_CELLS + 1 + fd_number)
    if _flag(params, "ib"):
        width = max(width, 10)
    return width


def particle_fields(params, n_dims):
    """Eulerian fields of the particles on every cell (part_q_idx, part_field_idx, rhs_old in m_global_parameters.fpp)."""
    two_way = _named(params, "particle_params%coupling", {"one_way": 1, "two_way": 2, "four_way": 4}, 1) != 1
    fluct = _flag(params, "particle_params%qs_fluct_force")
    added_mass = int(params.get("particle_params%added_mass_force", 0)) > 0
    projected = 1 + n_dims * ((two_way or fluct) + fluct + two_way) + two_way
    cell_fields = n_dims * ((_flag(params, "particle_params%pressure_gradient_force") or added_mass) + added_mass) + n_dims**2 * added_mass
    cell_fields += (2 * n_dims + 2) * two_way
    return 2 * projected + cell_fields + (int(params.get("num_fluids", 1)) + n_dims) * added_mass


def rank_memory(params, cuts, cells, count, n_dims):
    """Bytes, cells and particles of each rank, ranks numbered with z fastest, then y, then x."""
    n_ranks = [len(c) - 1 for c in cuts]
    width = halo_width(params)
    per_cell = GAS_BYTES + EL_BYTES + FIELD_BYTES * particle_fields(params, n_dims)
    periodic = [int(params.get(f"bc_{x}%beg", 0) or 0) == -1 for x in "xyz"]
    out = []
    for ix in range(n_ranks[0]):
        for iy in range(n_ranks[1]):
            for iz in range(n_ranks[2]):
                lo = [cuts[0][ix], cuts[1][iy], cuts[2][iz]]
                hi = [cuts[0][ix + 1], cuts[1][iy + 1], cuts[2][iz + 1]]
                padded = np.prod([hi[d] - lo[d] + 2 * width * (d < n_dims) for d in range(3)], dtype=np.float64)
                owned = np.ones(len(cells), bool)
                held = np.ones(len(cells), bool)
                for d in range(3):
                    c = cells[:, d]
                    owned &= (c >= lo[d]) & (c < hi[d])
                    if n_ranks[d] > 1:
                        n = cuts[d][-1]
                        shifted = (c - (lo[d] - 1)) % n if periodic[d] else c - (lo[d] - 1)
                        held &= (shifted >= 0) & (shifted < hi[d] - lo[d] + 2)
                    else:
                        held &= (c >= lo[d]) & (c < hi[d])
                n_owned = count[owned].sum()
                inner = owned.copy()
                for d in range(3):
                    if n_ranks[d] > 1:
                        inner &= (cells[:, d] > lo[d]) & (cells[:, d] < hi[d] - 1)
                pack = 2 * PACK_SLOT_BYTES * (n_owned - count[inner].sum())
                out.append(
                    (FIXED_BYTES + per_cell * padded + SLOT_BYTES * _slots(cells, count, held, lo, hi, cuts, n_ranks, n_dims, params) + pack, np.prod([hi[d] - lo[d] for d in range(3)]), n_owned)
                )
    return out


def _slots(cells, count, held, lo, hi, cuts, n_ranks, n_dims, params):
    """Length of a rank's particle arrays: the start-up capacity, or twice the owned, halo (one cell beyond each face to another
    rank) and image particles once s_build_halo_particles reserves room before the images of each direction."""
    n_owned = count[np.all((cells >= lo) & (cells < hi), axis=1)].sum()
    sources, most = count[held].sum(), 0.0
    for d in range(n_dims):
        most = max(most, 2 * sources)
        bc = [int(params.get(f"bc_{'xyz'[d]}%{s}", 0) or 0) for s in ("beg", "end")]
        for side, face in ((0, lo[d]), (1, hi[d] - 1)):
            spans = n_ranks[d] == 1
            if (bc[side] == -1 and spans) or (bc[side] == -2 and face == (0 if side == 0 else cuts[d][-1] - 1)):
                sources += count[held & (cells[:, d] == face)].sum()
    start = max(n_owned, min(n_owned + n_owned // 2 + 16, count.sum()))
    return max(start, most)


def _estimate(params, num_procs, cells, count, n_dims, case_dir):
    hand = os.path.join(case_dir, "rank_cuts.dat")
    on = num_procs > 1 and _flag(params, "particle_params%load_balance")
    if on and os.path.isfile(hand):
        lines = open(hand).read().split("\n")
        cuts, balanced = [np.array(lines[k].split(), int) for k in (1, 2, 3)], True
    elif on:
        cuts, balanced, _ = rank_cuts(params, num_procs, cells, count)
    else:
        grid = choose_rank_grid(params, num_procs)
        n_cells = [params["m"] + 1, params.get("n", 0) + 1, params.get("p", 0) + 1]
        cuts, balanced = (None if grid is None else [equal_splits(c, r) for c, r in zip(n_cells, grid)]), False
    return (cuts, balanced, rank_memory(params, cuts, cells, count, n_dims)) if cuts is not None else (None, False, None)


def _nodes(n_gpus, computer):
    n = -(-n_gpus // GPUS_PER_NODE.get(computer, 1))
    return f"{n} node" + ("s" if n > 1 else "")


def print_memory_estimate(params, case_dir, num_procs, computer, state_single=None):
    """
    Print the estimated GPU memory of the busiest rank; a red panel if it is above the GPU memory of the machine.
    state_single is as in case_particle_cells.
    """
    from rich.panel import Panel

    from .printer import cons

    if not _flag(params, "particles_lagrange"):
        return
    if int(params.get("n_start", 0) or 0) != 0 or int(params.get("t_step_start", 0) or 0) != 0:
        cons.print("[dim]GPU memory estimate: skipped on a restart (the cuts come from the save).[/dim]")
        return
    n_dims = 1 + (params.get("n", 0) > 0) + (params.get("p", 0) > 0)
    edges = [cell_edges(params, d) if d < n_dims else np.array([0.0, 1.0]) for d in range(3)]
    found = case_particle_cells(params, case_dir, edges, n_dims, SAMPLE_BYTES, state_single)
    if found is None:
        cons.print("[dim]GPU memory estimate: skipped (the particles are not written yet).[/dim]")
        return
    cells, count = found
    cuts, balanced, ranks = _estimate(params, num_procs, cells, count, n_dims, case_dir)
    if cuts is None:
        cons.print(f"[dim]GPU memory estimate: MFC has no layout for {num_procs} ranks.[/dim]")
        return
    gb = [r[0] / 2**30 for r in ranks]
    worst, most = int(np.argmax(gb)), int(np.argmax([r[2] for r in ranks]))
    layout = " x ".join(str(len(c) - 1) for c in cuts)
    limit = GPU_MEMORY_GB.get(computer)
    if limit is None or gb[worst] <= limit:
        of = f" of {limit} GB" if limit else ""
        cons.print(f"[dim]GPU memory estimate: busiest GPU {gb[worst]:.0f} GB{of} (rank {worst}, {ranks[worst][1]/1e6:.1f}M cells), {layout} ranks.[/dim]")
        return

    need = None
    lo, hi = num_procs, num_procs
    while hi < 64 * num_procs:
        hi = 2 * hi
        c, _, r = _estimate(params, hi, cells, count, n_dims, case_dir)
        if c is not None and max(x[0] for x in r) / 2**30 <= limit:
            need = hi
            break
        lo = hi
    while need is not None and need - lo > 1:
        mid = (lo + need) // 2
        c, _, r = _estimate(params, mid, cells, count, n_dims, case_dir)
        if c is not None and max(x[0] for x in r) / 2**30 <= limit:
            need = mid
        else:
            lo = mid

    def row(k, label):
        return f"  {label:<20} rank {k}: {ranks[k][1] / 1e6:6.1f}M cells, {ranks[k][2] / 1e6:6.1f}M particles {gb[k]:6.0f} GB"

    text = [
        "",
        f"  The busiest GPU is estimated at {gb[worst]:.0f} GB; one GPU on {computer} has {limit} GB.",
        "  This run will likely fail with out-of-memory at start-up.",
        "",
        f"  Predicted layout     {layout} ranks ({'cuts follow the particles' if balanced else 'equal split'})",
        row(worst, "Busiest memory") + "  ✗",
        *([row(most, "Most particles")] if most != worst else []),
        "",
        f"  By this estimate the case needs at least {need} GPUs ({_nodes(need, computer)} on {computer})." if need else f"  No GPU count up to {hi} fits by this estimate.",
        "",
        f"  Estimate only (calibrated: {CALIBRATION}).",
        "  The run continues as submitted.",
        "",
    ]
    cons.raw.print(Panel("\n".join(text), title="[bold red]⚠  GPU MEMORY: ESTIMATE ABOVE LIMIT ⚠[/bold red]", border_style="bold red", expand=False))
