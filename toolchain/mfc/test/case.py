import binascii
import dataclasses
import glob
import hashlib
import itertools
import json
import math
import os
import random
import shutil
import subprocess
import sys
from typing import Callable, List, Optional, Set, Union

from .. import case, common
from ..build import PRE_PROCESS, SIMULATION, MFCTarget, get_target
from ..run import input
from ..state import ARG, CFG

# Per-test wall limit; also enforced on the launched process so a hung MPI job cannot hold a CI shard to its SLURM limit.
TEST_TIMEOUT_SECONDS = 3600

# Parameters that enable simulation output writing for post_process.
# When post_process is a target, simulation must write field data so
# post_process has something to read.  Used in the generated case.py
# template and by the coverage cache builder.
POST_PROCESS_OUTPUT_PARAMS = {
    "parallel_io": "T",
    "cons_vars_wrt": "T",
    "prim_vars_wrt": "T",
    "alpha_rho_wrt(1)": "T",
    "rho_wrt": "T",
    "mom_wrt(1)": "T",
    "vel_wrt(1)": "T",
    "E_wrt": "T",
    "pres_wrt": "T",
    "alpha_wrt(1)": "T",
    "gamma_wrt": "T",
    "heat_ratio_wrt": "T",
    "pi_inf_wrt": "T",
    "pres_inf_wrt": "T",
    "c_wrt": "T",
}

# Additional output parameters for 3D cases (p != 0).
POST_PROCESS_3D_PARAMS = {
    "fd_order": 1,
    "omega_wrt(1)": "T",
    "omega_wrt(2)": "T",
    "omega_wrt(3)": "T",
}

# Parameters set when post_process is NOT a target.
POST_PROCESS_OFF_PARAMS = {
    "parallel_io": "F",
    "prim_vars_wrt": "F",
}


def get_post_process_mods(case_params: dict) -> dict:
    """Return parameter modifications needed when post_process is a target."""
    mods = dict(POST_PROCESS_OUTPUT_PARAMS)
    if CFG().single:
        # Same --single guard; it must live here because the generated case embeds the post params directly.
        mods.update(POST_PROCESS_3D_PARAMS)
        # Particles and cluster_type = 1 need fd_order 2 or 4, which also suits the vorticity output
        if case_params.get("particles_lagrange", "F") == "T" or case_params.get("lag_params%cluster_type") == 1:
            mods.pop("fd_order")
    return mods


Tend = 0.25
Nt = 50
mydt = 0.0005

BASE_CFG = {
    "run_time_info": "T",
    "m": 0,
    "n": 0,
    "p": 0,
    "dt": mydt,
    "t_step_start": 0,
    "t_step_stop": int(Nt),
    "t_step_save": int(Nt),
    "num_patches": 3,
    "model_eqns": 2,
    "alt_soundspeed": "F",
    "num_fluids": 1,
    "mpp_lim": "F",
    "mixture_err": "F",
    "time_stepper": 3,
    "recon_type": 1,
    "weno_order": 5,
    "weno_eps": 1.0e-16,
    "mapped_weno": "F",
    "null_weights": "F",
    "mp_weno": "F",
    "riemann_solver": 2,
    "wave_speeds": 1,
    "avg_state": 2,
    "format": 1,
    "precision": 2,
    "patch_icpp(1)%pres": 1.0,
    "patch_icpp(1)%alpha_rho(1)": 1.0e00,
    "patch_icpp(1)%alpha(1)": 1.0,
    "patch_icpp(2)%pres": 0.5,
    "patch_icpp(2)%alpha_rho(1)": 0.5,
    "patch_icpp(2)%alpha(1)": 1.0,
    "patch_icpp(3)%pres": 0.1,
    "patch_icpp(3)%alpha_rho(1)": 0.125,
    "patch_icpp(3)%alpha(1)": 1.0,
    "fluid_pp(1)%gamma": 1.0e00 / (1.4 - 1.0e00),
    "fluid_pp(1)%eos": "ideal_gas",
    "fluid_pp(1)%cv": 0.0,
    "fluid_pp(1)%qv": 0.0,
    "fluid_pp(1)%qvp": 0.0,
    "bubbles_euler": "F",
    "bubble_model": 3,
    "polytropic": "T",
    "polydisperse": "F",
    "thermal": 3,
    "patch_icpp(1)%r0": 1,
    "patch_icpp(1)%v0": 0,
    "patch_icpp(2)%r0": 1,
    "patch_icpp(2)%v0": 0,
    "patch_icpp(3)%r0": 1,
    "patch_icpp(3)%v0": 0,
    "qbmm": "F",
    "dist_type": 2,
    "poly_sigma": 0.3,
    "sigR": 0.1,
    "sigV": 0.1,
    "rhoRV": 0.0,
    "acoustic_source": "F",
    "num_source": 1,
    "acoustic(1)%loc(1)": 0.5,
    "acoustic(1)%mag": 0.2,
    "acoustic(1)%length": 0.25,
    "acoustic(1)%dir": 1.0,
    "acoustic(1)%npulse": 1,
    "acoustic(1)%pulse": 1,
    "rdma_mpi": "F",
    "bubbles_lagrange": "F",
    "lag_params%nBubs_glb": 1,
    "lag_params%coupling": 1,
    "lag_params%cluster_type": 2,
    "lag_params%pressure_corrector": "F",
    "lag_params%smooth_type": 1,
    "lag_params%epsilonb": 1.0,
    "lag_params%heatTransfer_model": "F",
    "lag_params%massTransfer_model": "F",
    "lag_params%valmaxvoid": 0.9,
}


def trace_to_uuid(trace: str) -> str:
    return hex(binascii.crc32(hashlib.sha1(str(trace).encode()).digest())).upper()[2:].zfill(8)


# Opt-in (honor_io_keys=True) exemption from the IO-parameter clobber in both directions, so a test can keep its
# explicit parallel_io etc. (including the serial post reader). Not content-based: example-derived goldens were generated under the clobber.
HONOR_IO_SNIPPET = """
# this test opts in to keeping its explicitly-set IO keys (see HONOR_IO_SNIPPET). precision is exempt: it is a BUILD
# guard (the --single guard above), not an IO choice.
mods = {k: v for k, v in mods.items() if k == "precision" or k not in case}"""


@dataclasses.dataclass(init=False)
class TestCase(case.Case):
    ppn: int
    trace: str
    override_tol: Optional[float] = None
    restart_check: Union[bool, str] = False  # "old_ic": the restart goes through pre_process
    kind: str = "golden"
    convergence_spec: Optional[dict] = None
    canary: bool = False
    honor_io_keys: bool = False
    override_tol_single: Optional[float] = None

    def __init__(
        self,
        trace: str,
        mods: dict,
        ppn: int = None,
        override_tol: float = None,
        restart_check: Union[bool, str] = False,
        kind: str = "golden",
        convergence_spec: Optional[dict] = None,
        canary: bool = False,
        honor_io_keys: bool = False,
        override_tol_single: float = None,
    ) -> None:
        self.trace = trace
        self.ppn = ppn or 1
        self.override_tol = override_tol
        self.override_tol_single = override_tol_single
        self.honor_io_keys = honor_io_keys
        self.restart_check = restart_check
        self.kind = kind
        self.convergence_spec = convergence_spec
        self.canary = canary
        merge = {**BASE_CFG.copy(), **mods}
        merge = {key: val for key, val in merge.items() if val is not None}
        super().__init__(merge)

    def run(self, targets: List[Union[str, MFCTarget]], gpus: Set[int], env: dict = None) -> subprocess.CompletedProcess:
        if gpus is not None and len(gpus) != 0:
            gpus_select = ["--gpus"] + [str(_) for _ in gpus]
        else:
            gpus_select = []

        filepath = f"{self.get_dirpath()}/case.py"
        tasks = ["-n", str(self.ppn)]
        jobs = ["-j", str(ARG("jobs"))] if ARG("case_optimization") and ARG("jobs") else []
        case_optimization = ["--case-optimization"] if ARG("case_optimization") else []

        if self.params.get("bubbles_lagrange", "F") == "T":
            input_bubbles_lagrange(self)
        if self.params.get("particles_lagrange", "F") == "T":
            input_particles(self)

        mfc_script = ".\\mfc.bat" if os.name == "nt" else "./mfc.sh"

        target_names = [get_target(t).name for t in targets]

        command = [mfc_script, "run", filepath, "--no-build", *tasks, *case_optimization, *jobs, "-t", *target_names, *gpus_select, *ARG("--")]

        # env is per-subprocess, never os.environ: cases run in worker threads,
        # so a mutated global would leak into every concurrent case.
        return common.system(command, print_cmd=False, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env, timeout=TEST_TIMEOUT_SECONDS)

    def is_cfl_dt(self) -> bool:
        return "T" in (self.params.get("cfl_adap_dt", "F"), self.params.get("cfl_const_dt", "F"))

    def run_restart(self, targets, gpus, env: dict = None):
        """Run a restart roundtrip: simulate to midpoint, then restart to end."""
        if self.is_cfl_dt():
            return self.run_cfl_restarts(targets, gpus, env=env)

        # NOTE: This method overrides t_step_save to produce exactly one save
        # per phase (at the boundary step). Tests using restart_check=True
        # must not rely on custom t_step_save values, as the straight run's
        # save points would not match the restart run's.
        mid_step = (self.params["t_step_start"] + self.params["t_step_stop"]) // 2
        if mid_step <= self.params["t_step_start"]:
            raise common.MFCException(
                f"run_restart: t_step_stop ({self.params['t_step_stop']}) is too close to t_step_start ({self.params['t_step_start']}) for a restart roundtrip (need t_step_stop - t_step_start >= 2)."
            )
        orig = dict(self.params)

        try:
            self.delete_output()

            # Phase 1: Run to midpoint (generates restart data)
            self.params = {**orig, "t_step_stop": mid_step, "t_step_save": mid_step - orig["t_step_start"]}
            self.create_directory()
            result1 = self.run(targets, gpus, env=env)
            if result1.returncode != 0:
                return result1

            # Keep D/ (has steps 0 and mid_step) and p_all/ (restart data).
            dirpath = self.get_dirpath()
            common.delete_directory(os.path.join(dirpath, "silo_hdf5"))

            if self.restart_check == "old_ic":
                return self._restart_through_pre_process(orig, mid_step, gpus, env)

            # Phase 2: Restart simulation from midpoint.  Only the simulation
            # is run — it reads grid + IC directly from p_all/p0/<mid_step>/.
            self.params = {**orig, "t_step_start": mid_step, "t_step_save": orig["t_step_stop"] - mid_step}
            self.create_directory()
            result2 = self.run([SIMULATION], gpus, env=env)

            # Remove intermediate step files from D/ so only step 0 and
            # t_step_stop remain, matching the straight run's output.
            if result2.returncode == 0:
                d_dir = os.path.join(dirpath, "D")
                mid_tag = f"{mid_step:06d}"
                for f in glob.glob(os.path.join(d_dir, f"*.{mid_tag}.dat")):
                    common.delete_file(f)

                # The restarted run writes its own IB force and heat histories; appended to the first run's, each must
                # reproduce the straight run's file.
                for flag, stem in (("ib_force_wrt", "ib_forces"), ("ib_heat_wrt", "ib_heat")):
                    if orig.get(flag, "F") == "T":
                        part = os.path.join(d_dir, f"{stem}_{mid_step}.dat")
                        if not os.path.isfile(part):
                            raise common.MFCException(f"run_restart: the restarted run did not write {part}.")
                        with open(os.path.join(d_dir, f"{stem}.dat"), "a") as whole:
                            whole.write(common.file_read(part))
                        common.delete_file(part)

            return result2
        finally:
            self.params = orig
            try:
                self.create_directory()
            except Exception as exc:
                print(f"Warning: failed to restore test directory: {exc}")

    def _restart_through_pre_process(self, orig, mid_step, gpus, env):
        """Phase 2 of a serial-I/O restart through pre_process (old_ic): pre_process reads p_all/p0/<mid_step>/ and writes it
        back as step 0, and simulation runs the remaining steps from 0. Its last save is renamed to t_step_stop, so D/ holds the
        straight run's steps 0 and t_step_stop. Needs a constant dt and no explicit time dependence (the clock restarts at 0)."""
        dirpath = self.get_dirpath()
        d_dir, keep = os.path.join(dirpath, "D"), os.path.join(dirpath, "D_straight")
        rest = orig["t_step_stop"] - mid_step
        common.delete_directory(keep)  # left by an interrupted run
        os.rename(d_dir, keep)
        no_patches = {k: v for k, v in orig.items() if not k.startswith("patch_icpp")}
        self.params = {**no_patches, "old_grid": "T", "old_ic": "T", "num_patches": 0, "t_step_start": mid_step, "t_step_old": mid_step}
        self.create_directory()
        result = self.run([PRE_PROCESS], gpus, env=env)
        if result.returncode == 0:
            self.params = {**orig, "t_step_start": 0, "t_step_stop": rest, "t_step_save": rest}
            self.create_directory()
            result = self.run([SIMULATION], gpus, env=env)
        if result.returncode == 0:
            for f in glob.glob(os.path.join(keep, f"*.{mid_step:06d}.dat")):
                common.delete_file(f)
            for f in glob.glob(os.path.join(d_dir, f"*.{rest:06d}.dat")):
                os.replace(f, os.path.join(keep, os.path.basename(f).replace(f".{rest:06d}.", f".{orig['t_step_stop']:06d}.")))
        common.delete_directory(d_dir)
        os.rename(keep, d_dir)
        return result

    def run_cfl_restarts(self, targets, gpus, env: dict = None):
        """CFL mode: restart from each interior save index and check that the
        restart checkpoint itself is left untouched by the restarted run."""
        orig = dict(self.params)
        n_last = round(orig["t_stop"] / orig["t_save"])
        if n_last < 2:
            raise common.MFCException(f"run_cfl_restarts: t_stop/t_save ({n_last}) must be >= 2 for a CFL restart check.")

        def snapshot(n):
            files = sorted(glob.glob(os.path.join(self.get_dirpath(), "p_all", "*", str(n), "*")))
            snap = {}
            for f in files:
                with open(f, "rb") as fh:
                    snap[f] = fh.read()
            return snap

        try:
            self.delete_output()
            self.create_directory()
            result = self.run(targets, gpus, env=env)
            if result.returncode != 0:
                return result

            for n in range(1, n_last):
                before = snapshot(n)
                if not before:
                    raise common.MFCException(f"run_cfl_restarts: no checkpoint files found for save index {n}.")
                self.params = {**orig, "n_start": n}
                self.create_directory()
                result = self.run([SIMULATION], gpus, env=env)
                if result.returncode != 0:
                    return result
                if snapshot(n) != before:
                    raise common.MFCException(f"Restart from n_start={n} rewrote its own restart checkpoint p_all/*/{n}.")
                # The restarted run's own force and heat histories are separate files; the straight run's are the reference
                for f in glob.glob(os.path.join(self.get_dirpath(), "D", f"ib_*_n{n}.dat")):
                    common.delete_file(f)

            return result
        finally:
            self.params = orig
            try:
                self.create_directory()
            except Exception as exc:
                print(f"Warning: failed to restore test directory: {exc}")

    def get_trace(self) -> str:
        return self.trace

    def get_uuid(self) -> str:
        return trace_to_uuid(self.trace)

    def coverage_key(self) -> str:
        from .coverage import canonicalize_param_paths, param_hash

        return param_hash(canonicalize_param_paths(self.params, common.MFC_ROOT_DIR))

    def get_dirpath(self):
        return os.path.join(common.MFC_TEST_DIR, self.get_uuid())

    def get_filepath(self):
        filepath = os.path.join(self.get_dirpath(), "case.py")
        if os.name == "nt":
            return filepath.replace("\\", "\\\\")
        return filepath

    def delete_output(self):
        dirpath = self.get_dirpath()

        exts = ["*.inp", "*.1", "*.dat", "*.inf", "*.sh", "*.txt"]
        for f in list(itertools.chain.from_iterable(glob.glob(os.path.join(dirpath, ext)) for ext in exts)):
            if "golden" in f:
                continue

            common.delete_file(f)

        common.delete_directory(os.path.join(dirpath, "D"))
        common.delete_directory(os.path.join(dirpath, "p_all"))
        common.delete_directory(os.path.join(dirpath, "silo_hdf5"))
        common.delete_directory(os.path.join(dirpath, "restart_data"))
        if self.params.get("bubbles_lagrange", "F") == "T":
            common.delete_directory(os.path.join(dirpath, "input"))
            common.delete_directory(os.path.join(dirpath, "lag_bubbles_post_process"))
        if self.params.get("particles_lagrange", "F") == "T":
            common.delete_directory(os.path.join(dirpath, "input"))
            common.delete_directory(os.path.join(dirpath, "lag_particles_post_process"))

        for f in ["pack", "pre_process", "simulation", "post_process"]:
            common.delete_file(os.path.join(dirpath, f"{f}.txt"))

    def create_directory(self):
        dirpath = self.get_dirpath()

        common.create_directory(dirpath)

        common.file_write(
            self.get_filepath(),
            f"""\
#!/usr/bin/env python3
#
# {self.get_filepath()}:
# {self.trace}

import json
import argparse

parser = argparse.ArgumentParser(
    prog="{self.get_filepath()}",
    description="{self.get_filepath()}: {self.trace}",
    formatter_class=argparse.ArgumentDefaultsHelpFormatter)

parser.add_argument("--mfc", type=json.loads, default='{{}}', metavar="DICT",
                    help="MFC's toolchain's internal state.")

ARGS = vars(parser.parse_args())

case = {self.gen_json_dict_str()}
mods = {{}}

if "post_process" in ARGS["mfc"]["targets"]:
    mods = {json.dumps(POST_PROCESS_OUTPUT_PARAMS)}
    if ARGS["mfc"].get("single"):
        # BASE_CFG asks for double post output (precision = 2), which the validator rightly rejects on a
        # --single build. This guard must live HERE: the generated case embeds the post params directly,
        # so a fix in get_post_process_mods (tried first) never reaches the test path.
        mods["precision"] = 1
    if not ARGS["mfc"].get("mpi", True):
        # parallel_io = T requires an MPI build; a --no-mpi lane reads post_process input from the serial files.
        mods["parallel_io"] = "F"
    elif case.get("lag_temp_wrt") == "T":
        # Particle text and Silo output read the MPI restart file.
        mods.update(lag_txt_wrt="T", lag_db_wrt="T", lag_header="T")
    if case['p'] != 0:
        mods.update({json.dumps(POST_PROCESS_3D_PARAMS)})
        # Particles and cluster_type = 1 need fd_order 2 or 4, which also suits the vorticity output
        if case.get('particles_lagrange') == 'T' or case.get('lag_params%cluster_type') == 1:
            mods.pop('fd_order')
else:
    mods = {json.dumps(POST_PROCESS_OFF_PARAMS)}
{HONOR_IO_SNIPPET if self.honor_io_keys else ""}

print(json.dumps({{**case, **mods}}))
""",
        )

    def __str__(self) -> str:
        return f"tests/[bold magenta]{self.get_uuid()}[/bold magenta]: {self.trace}"

    def to_input_file(self) -> input.MFCInputFile:
        return input.MFCInputFile(os.path.basename(self.get_filepath()), self.get_dirpath(), self.get_parameters())

    def compute_tolerance(self) -> float:
        single = ARG("single")
        if self.override_tol:
            # an override tightens the double comparison; single precision cannot honor one below its default floor, and
            # override_tol_single sets the single comparison where single round-off is measured to exceed that floor
            return max(self.override_tol_single or self.override_tol, 1e8 * 1e-12) if single else self.override_tol

        tolerance = 1e-12  # Default

        if "Example" in self.trace.split(" -> "):
            tolerance = 1e-3
        elif "Cylindrical" in self.trace.split(" -> "):
            tolerance = 1e-9
        elif self.params.get("hypoelasticity", "F") == "T":
            tolerance = 1e-6
        elif self.params.get("mixlayer_perturb", "F") == "T":
            tolerance = 1e-7
        elif self.params.get("synthetic_turbulence", "F") == "T":
            # Random-Fourier-mode forcing amplifies roundoff: by t_step 3 the double
            # run still matches the golden to <1e-12, but the single run diverges to
            # ~1e-3. Base 1e-10 keeps double tight (1e-10) while the ARG("single")
            # 1e8 scaling below gives single a 1e-2 tolerance.
            tolerance = 1e-10
        elif any(self.params.get(key, "F") == "T" for key in ["relax", "ib", "qbmm", "bubbles_euler", "bubbles_lagrange", "particles_lagrange"]):
            tolerance = 1e-10
        elif self.params.get("low_Mach") in [1, 2]:
            tolerance = 1e-10
        elif self.params.get("acoustic_source", "F") == "T":
            if self.params.get("acoustic(1)%pulse") == 3:  # Square wave
                return 1e-1 if single else 1e-5
            tolerance = 3e-12
        elif self.params.get("weno_order") == 7:
            tolerance = 1e-9
        elif self.params.get("mhd", "F") == "T":
            tolerance = 1e-8
        elif "Axisymmetric" in self.trace.split(" -> "):
            tolerance = 1e-11
        elif self.params.get("surface_tension", "F") == "T" and self.params.get("bc_x%beg") in (-5, -16):
            tolerance = 1e-11  # contact lines on walls

        return 1e8 * tolerance if single else tolerance


@dataclasses.dataclass
class TestCaseBuilder:
    trace: str
    mods: dict
    path: str
    args: List[str]
    ppn: int
    functor: Optional[Callable]
    override_tol: Optional[float] = None
    restart_check: Union[bool, str] = False
    kind: str = "golden"
    convergence_spec: Optional[dict] = None
    canary: bool = False
    honor_io_keys: bool = False
    override_tol_single: Optional[float] = None

    def get_uuid(self) -> str:
        return trace_to_uuid(self.trace)

    def coverage_key(self) -> str:
        return self.to_case().coverage_key()

    def to_case(self) -> TestCase:
        if self.kind == "convergence":
            # Convergence cases drive their own runs — the BASE_CFG mods/path
            # machinery is unused. Trace + spec are the only inputs.
            return TestCase(self.trace, {}, self.ppn, self.override_tol, self.restart_check, kind=self.kind, convergence_spec=self.convergence_spec, canary=self.canary)

        dictionary = {}
        if self.path:
            dictionary.update(input.load(self.path, self.args, do_print=False).params)

            for key, value in dictionary.items():
                if not isinstance(value, str):
                    continue

                for candidate in [value, os.path.join(os.path.dirname(self.path), value)]:
                    abspath = os.path.abspath(candidate)
                    if os.path.exists(abspath):
                        dictionary[key] = abspath

        if self.mods:
            dictionary.update(self.mods)

        if self.functor:
            self.functor(dictionary)

        return TestCase(
            self.trace,
            dictionary,
            self.ppn,
            self.override_tol,
            self.restart_check,
            kind=self.kind,
            canary=self.canary,
            honor_io_keys=self.honor_io_keys,
            override_tol_single=self.override_tol_single,
        )


@dataclasses.dataclass
class CaseGeneratorStack:
    trace: list  # list of strs
    mods: list  # list of dicts

    def __init__(self) -> None:
        self.trace, self.mods = [], []

    def size(self) -> int:
        return len(self.trace)

    def push(self, trace: str, mods: dict) -> None:
        self.trace.append(trace)
        self.mods.append(mods)

    def pop(self) -> None:
        return (self.mods.pop(), self.trace.pop())


def define_case_f(
    trace: str,
    path: str,
    args: List[str] = None,
    ppn: int = None,
    mods: dict = None,
    functor: Callable = None,
    override_tol: float = None,
    restart_check: Union[bool, str] = False,
    override_tol_single: float = None,
) -> TestCaseBuilder:
    return TestCaseBuilder(trace, mods or {}, path, args or [], ppn or 1, functor, override_tol, restart_check, override_tol_single=override_tol_single)


def define_convergence_case(trace: str, spec: dict, ppn: int = None) -> TestCaseBuilder:
    """Register a convergence-rate test (kind='convergence').

    `spec` must include a `runner` key naming a runner in
    `toolchain/mfc/test/convergence.py` plus runner-specific arguments.
    """
    return TestCaseBuilder(trace, {}, None, None, ppn or 1, None, None, False, kind="convergence", convergence_spec=spec)


def define_case_d(
    stack: CaseGeneratorStack,
    new_trace: str,
    new_mods: dict,
    ppn: int = None,
    functor: Callable = None,
    override_tol: float = None,
    restart_check: Union[bool, str] = False,
    honor_io_keys: bool = False,
    kind: str = "golden",
    override_tol_single: float = None,
) -> TestCaseBuilder:
    mods: dict = {}

    for mod in stack.mods:
        mods.update(mod)

    mods.update(new_mods)

    if isinstance(new_trace, str):
        new_trace = [new_trace]

    traces: list = []
    for trace in stack.trace[:] + new_trace:
        if not common.isspace(trace):
            traces.append(trace)

    return TestCaseBuilder(" -> ".join(traces), mods, None, None, ppn or 1, functor, override_tol, restart_check, kind=kind, honor_io_keys=honor_io_keys, override_tol_single=override_tol_single)


def input_bubbles_lagrange(self):
    if "lagrange_bubblescreen" in self.trace:
        copy_input_lagrange("/3D_lagrange_bubblescreen", f"{self.get_dirpath()}")
    elif "lagrange_shbubcollapse" in self.trace:
        copy_input_lagrange("/3D_lagrange_shbubcollapse", f"{self.get_dirpath()}")
    elif "cloud under block" in self.trace:
        write_input_file(self.get_dirpath(), "lag_bubbles.dat", lag_cloud_bubbles())
    elif "Landing on Faces" in self.trace:
        create_input_face_bubbles(self.get_dirpath(), self.params["x_domain%beg"])
    else:
        create_input_lagrange(f"{self.get_dirpath()}")


def input_particles(self):
    """Example tests run their example's gen_particles.py into the test directory; the other particle tests get the
    PARTICLE_TEST_COUNT test particles."""
    trace = self.trace.split(" -> ")
    gen = os.path.join(common.MFC_EXAMPLE_DIRPATH, f"{trace[0]}_{trace[-1]}", "gen_particles.py")
    if "Example" in trace and os.path.isfile(gen):
        subprocess.run([sys.executable, gen, self.get_dirpath()], check=True)
    elif "Wall Layer" in trace:
        create_input_wall_particles(self.get_dirpath())
    elif "Outflow" in trace:
        create_input_outflow_particles(self.get_dirpath())
    elif "Dense Lattice" in trace:
        create_input_lattice_particles(self.get_dirpath())
    elif "Rank Cuts" in trace:
        create_input_graded_particles(self.get_dirpath())
    elif "Landing on Faces" in trace:
        create_input_face_particles(self.get_dirpath(), self.params["x_domain%beg"])
    elif "Four-way Coupling" in trace and "4 MPI Ranks" in trace:
        create_input_corner_particles(self.get_dirpath())
    elif "Four-way Coupling" in trace:
        create_input_collision_particles(self.get_dirpath())
    elif "cloud under block" in trace:
        write_input_file(self.get_dirpath(), "particles.dat", lag_cloud_particles())
    else:
        create_input_particles(self.get_dirpath(), int(self.params["p"]) > 0)
    if "Uneven Cuts" in trace:
        # 2x1x2 ranks on the 60x30x50 grid: x cut through the moving particles, a 6-cell z block holding the pressure jump
        common.file_write(os.path.join(self.get_dirpath(), "rank_cuts.dat"), "2 1 2\n0 30 60\n0 30\n0 6 50\n")


def create_input_lagrange(path_test):
    folder_path_lagrange = path_test + "/input"
    file_path_lagrange = folder_path_lagrange + "/lag_bubbles.dat"
    if not os.path.exists(folder_path_lagrange):
        os.mkdir(folder_path_lagrange)

    with open(file_path_lagrange, "w") as file:
        file.write("0.5\t0.5\t0.5\t0.0\t0.0\t0.0\t8.0e-03\t0.0\n")


# A Lagrangian cloud along y = 0.5013 across both x faces of the 2D test grid's block LAG_CLOUD_BLOCK (x in [0.44, 0.6], y in
# [0.4, 0.6]): two level-0 entities whose kernels reach into it, four owned by it with kernels past its faces. No entity starts
# on a cell face.
LAG_CLOUD_X = (0.4105, 0.4305, 0.4455, 0.4705, 0.5105, 0.5505, 0.5905)
LAG_CLOUD_COUNT = len(LAG_CLOUD_X)
LAG_CLOUD_BLOCK = {"amr_block_beg(1)": 22, "amr_block_end(1)": 29, "amr_block_beg(2)": 16, "amr_block_end(2)": 23}


def lag_cloud_bubbles(xs=LAG_CLOUD_X, y=0.5013, rdot=0.0, r0=8.0e-3):
    """lag_bubbles.dat rows (x, y, z, u, v, w, R0, Rdot) for bubbles at xs on the line y."""
    return "".join(f"{x}\t{y}\t0.0\t0.0\t0.0\t0.0\t{r0}\t{rdot}\n" for x in xs)


def lag_cloud_particles(xs=LAG_CLOUD_X, y=0.5013, rp=5.0e-3, v=0.5):
    """particles.dat rows (x, y, z, u, v, w, r) for particles at xs on the line y, moving along x in alternating directions; the
    one at 0.4455 crosses the block face x = 0.44 within 25 steps of the test dt."""
    return "".join(f"{x:.6e} {y:.6e} 0.0 {v if i % 2 else -v:.6e} 0.0 0.0 {rp:.6e}\n" for i, x in enumerate(xs))


def write_input_file(path_test: str, name: str, text: str):
    os.makedirs(os.path.join(path_test, "input"), exist_ok=True)
    with open(os.path.join(path_test, "input", name), "w") as f:
        f.write(text)


# Number of particles create_input_particles writes; particle tests set nparticles_glb to it
PARTICLE_TEST_COUNT = 20


def create_input_particles(path_test: str, is_3d: bool):
    """Write PARTICLE_TEST_COUNT particles: 12 at rest straddling the first pressure jump (at 0.1 along the
    last axis), and 8 around the domain center moving across it, so they change ranks for any 2-rank split.
    No particle starts on a cell face or rank boundary of the test grids, where round-off would decide its cell
    and rank and make the goldens compiler- and precision-dependent."""
    rp, v = 5.0e-3, 0.5
    rows = []
    for a in (0.31, 0.41, 0.51, 0.61):
        for s in (0.0825, 0.0975, 0.1125):
            rows.append(((a, 0.517, s) if is_3d else (a, s, 0.0), (0.0, 0.0, 0.0)))
    for sx in (-1, 1):
        for sy in (-1, 1):
            sz = sx * sy
            for off in (0.0043, 0.0087):
                pos = (0.5 + sx * off, 0.5 + sy * off, 0.5 + sz * off if is_3d else 0.0)
                rows.append((pos, (-sx * v, -sy * v, -sz * v if is_3d else 0.0)))  # heads through the center

    write_input_particles(path_test, rows, rp)


# Number of particles create_input_wall_particles writes
PARTICLE_WALL_TEST_COUNT = 6


def create_input_wall_particles(path_test: str):
    """Write PARTICLE_WALL_TEST_COUNT 2D particles in two clusters one radius off the y = 0 and x = 0 walls, moving
    into them: the kernel reaches the wall ghost cells, the wall clamp holds them, and the clusters' host cells
    exceed a volume fraction of 0.1. No particle starts on a cell face of the test grid."""
    rp, v = 5.0e-3, 0.5
    rows = [((x, rp, 0.0), (0.0, -v, 0.0)) for x in (0.305, 0.309, 0.313)]
    rows += [((rp, y, 0.0), (-v, 0.0, 0.0)) for y in (0.5075, 0.5115, 0.5155)]
    write_input_particles(path_test, rows, rp)


# Number of particles create_input_outflow_particles writes
PARTICLE_OUTFLOW_TEST_COUNT = 18


def create_input_outflow_particles(path_test: str):
    """Write PARTICLE_OUTFLOW_TEST_COUNT 2D particles of different sizes: 8 leave through the four outflow faces, 6 cross the
    x = 0.5 rank face in the same steps (about 8 and 20 of the test dt) and 4 stay. The leaving ones come first, so their slots
    are gaps to fill. Opposite crossings pass close by, for a granular temperature that drives the fluctuating force."""
    v, near, far = 0.5, 0.0021, 0.0051  # no face is reached close to the end of a stage
    rows = [(near, 0.1125, -v, 0.0), (far, 0.2125, -v, 0.0), (near, 0.3125, -v, 0.0), (0.2125, 1.0 - far, 0.0, v)]
    rows += [(1.0 - near, 0.1125, v, 0.0), (1.0 - far, 0.2125, v, 0.0), (1.0 - near, 0.3125, v, 0.0), (0.7125, near, 0.0, -v)]
    rows += [(0.5 + s * d, y + 0.01 * s, -s * v, 0.0) for s in (-1, 1) for d, y in ((near, 0.3125), (far, 0.5125), (near, 0.7125))]
    rows += [(0.2625, 0.6125, 0.3, 0.1), (0.3125, 0.8125, -0.2, 0.4), (0.7625, 0.6125, -0.3, 0.2), (0.8125, 0.8125, 0.1, -0.4)]
    text = "".join(f"{x:.6e} {y:.6e} 0.0 {u} {w} 0.0 {4.0e-3 + 1.0e-4 * k:.6e}\n" for k, (x, y, u, w) in enumerate(rows))
    write_input_file(path_test, "particles.dat", text)


# Number of particles create_input_collision_particles writes
PARTICLE_COLLISION_TEST_COUNT = 5


def create_input_collision_particles(path_test: str):
    """Write PARTICLE_COLLISION_TEST_COUNT 2D particles for four-way coupling with periodic x and reflective y: a head-on
    pair meeting on the x = 0.5 rank face, a fast particle wrapping across x = 0 into a slower one, and one hitting the
    y = 0 wall. No particle starts on a cell face of the test grid."""
    rp = 5.0e-3
    rows = [
        ((0.492, 0.5125, 0.0), (0.5, 0.0, 0.0)),
        ((0.508, 0.5125, 0.0), (-0.5, 0.0, 0.0)),
        ((0.992, 0.3125, 0.0), (1.0, 0.0, 0.0)),
        ((0.008, 0.3125, 0.0), (0.4, 0.0, 0.0)),
        ((0.71, 0.0105, 0.0), (0.0, -0.5, 0.0)),
    ]
    write_input_particles(path_test, rows, rp)


# Number of particles create_input_face_particles writes
PARTICLE_FACE_TEST_COUNT = 4


def create_input_face_particles(path_test: str, x_beg: float):
    """Write PARTICLE_FACE_TEST_COUNT 2D particles one step of dt = 2^-8 at speed 2 before a face. These powers of two are exact, so
    three land to the last bit on the x = 1 periodic face, the y = 1 wall and, for x_beg = 0, the rank face in the middle; the fourth
    lands 2^-55 below x_beg, which the shift by the domain length rounds to x = 1."""
    step = 2.0**-7
    rows = [(x_beg + 0.5 * (1.0 - x_beg) - step, 0.2, 2.0, 0.0), (1.0 - step, 0.4, 2.0, 0.0)]
    rows += [(x_beg + 0.7 * (1.0 - x_beg), 1.0 - step, 0.0, 2.0), (x_beg + step - 2.0**-55, 0.6, -2.0, 0.0)]
    write_input_file(path_test, "particles.dat", "".join(f"{x!r} {y!r} 0.0 {u!r} {v!r} 0.0 5.0e-3\n" for x, y, u, v in rows))


# Number of bubbles create_input_face_bubbles writes
BUBBLE_FACE_TEST_COUNT = 3


def create_input_face_bubbles(path_test: str, x_beg: float):
    """Write BUBBLE_FACE_TEST_COUNT 2D bubbles one step of dt = 2^-20 at speed 1 before a face: they land on the rank face in the
    middle (to the last bit for x_beg = 0), on the x = 1 periodic face and just below x_beg (one rounding for x_beg = 0.2)."""
    step = 2.0**-20
    below = 2.0**-26 if CFG().single else 2.0**-55
    rows = [(x_beg + 0.5 * (1.0 - x_beg) - step, 0.2, 1.0), (1.0 - step, 0.4, 1.0), (x_beg + step - below, 0.6, -1.0)]
    write_input_file(path_test, "lag_bubbles.dat", "".join(f"{x!r} {y!r} 0.0 {u!r} 0.0 0.0 8.0e-3 0.0\n" for x, y, u in rows))


# Number of particles create_input_corner_particles writes
PARTICLE_CORNER_TEST_COUNT = 5


def create_input_corner_particles(path_test: str):
    """Write PARTICLE_CORNER_TEST_COUNT 2D particles for a 2x2 rank split of the periodic unit square: one crosses the x = y = 0.5
    rank corner within one stage, a head-on pair meets across the corner of the domain, and another pair across the x = 0.5, y = 0
    corner. Each pair lies on a diagonal, so a contact needs the copy from the diagonal neighbor."""
    rp = 5.0e-3
    rows = [((0.4969, 0.4969, 0.0), (0.5, 0.5, 0.0))]
    for x in (0.0, 0.5):
        for s in (-1, 1):
            rows.append((((x + s * 0.0052) % 1.0, (s * 0.0052) % 1.0, 0.0), (-s * 0.5, -s * 0.5, 0.0)))
    write_input_particles(path_test, rows, rp)


# Number of particles create_input_lattice_particles writes
PARTICLE_LATTICE_TEST_COUNT = 512


def create_input_lattice_particles(path_test: str):
    """Write PARTICLE_LATTICE_TEST_COUNT 3D particles at rest in two FCC blocks of 4x4x4 unit cells with nearest neighbours 0.99
    diameters apart, so each interior particle touches 12 neighbours (2352 pairs): one block across the mid-planes (the 2-rank face) and one
    around the corner (the periodic seams in x, y and z). The jitter keeps every pair overlapping but unequal, so the contact
    forces do not cancel and a missed or doubled pair changes the result."""
    rp = 5.0e-3
    a = 0.99 * 2.0 * rp * math.sqrt(2.0)
    basis = ((0.0, 0.0, 0.0), (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5))
    rng = random.Random(7)
    rows = []
    for centre in ((0.5013, 0.5027, 0.5041), (0.0013, 0.0027, 0.0041)):
        for cell in itertools.product(range(4), repeat=3):
            for b in basis:
                pos = tuple((c + (n + o - 2.0) * a + rng.uniform(-1.5e-5, 1.5e-5)) % 1.0 for c, n, o in zip(centre, cell, b))
                rows.append((pos, (0.0, 0.0, 0.0)))
    write_input_particles(path_test, rows, rp)


# Number of particles create_input_graded_particles writes
PARTICLE_GRADED_TEST_COUNT = 10512


def create_input_graded_particles(path_test: str):
    """Write PARTICLE_GRADED_TEST_COUNT 3D particles at rest in 110 slabs along x whose count falls off with x, densest at x = 0,
    so the 4-rank cuts along x sit near ties and move for a small change of the search's settings. No particle starts on a
    cell face of the 120x25x25 grid."""
    rows = []
    for i in range(110):
        x = (i + 0.37) / 110.0
        for k in range(1000 if i < 4 else round(500 * math.exp(-x / 0.15))):
            rows.append(((x, (k % 29 + 0.43) / 29.0, ((7 * k) % 37 + 0.29) / 37.0), (0.0, 0.0, 0.0)))
    write_input_particles(path_test, rows, 1.0e-3)


def write_input_particles(path_test: str, rows: list, rp: float):
    os.makedirs(os.path.join(path_test, "input"), exist_ok=True)
    with open(os.path.join(path_test, "input", "particles.dat"), "w") as f:
        for pos, vel in rows:
            f.write(" ".join(f"{c:.6e}" for c in (*pos, *vel, rp)) + "\n")


def copy_input_lagrange(path_example_input, path_test):
    folder_path_dest = path_test + "/input/"
    file_path_dest = folder_path_dest + "lag_bubbles.dat"
    file_path_src = common.MFC_EXAMPLE_DIRPATH + path_example_input + "/input/lag_bubbles.dat"
    if not os.path.exists(folder_path_dest):
        os.mkdir(folder_path_dest)

    shutil.copyfile(file_path_src, file_path_dest)
