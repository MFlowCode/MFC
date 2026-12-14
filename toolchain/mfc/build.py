import dataclasses
import hashlib
import os
import queue
import re
import shutil
import subprocess
import sys
import threading
import time
import typing

from rich.panel import Panel
from rich.progress import BarColumn, Progress, SpinnerColumn, TaskProgressColumn, TextColumn, TimeElapsedColumn
from rich.text import Text

from .case import Case
from .common import MFCException, create_directory, debug, delete_directory, format_list_to_string, system
from .printer import cons
from .run import input
from .state import ARG, CFG, gpuConfigOptions
from .thermochem.fingerprint import generator_fingerprint, mechanism_fingerprint, surface_fingerprint

# nvfortran 25.5 through at least 26.9 can segfault (fort2 TERMINATED by signal 11) when its stack
# limit is 128 MB or more, e.g. `ulimit -s unlimited`, the default on some clusters' compute nodes.
# The limit does not change the generated code, so builds run with it capped at 64 MB. Only the
# build subprocess is capped: MFC and the runs it launches keep the user's limit.
_BUILD_STACK_LIMIT = 64 * 1024 * 1024


def _cap_build_stack():
    try:
        import resource  # noqa: PLC0415 (POSIX only)

        soft, hard = resource.getrlimit(resource.RLIMIT_STACK)
        if soft == resource.RLIM_INFINITY or soft > _BUILD_STACK_LIMIT:
            resource.setrlimit(resource.RLIMIT_STACK, (_BUILD_STACK_LIMIT, hard))
    except (ImportError, ValueError, OSError):
        pass


_BUILD_PREEXEC = {"preexec_fn": _cap_build_stack} if os.name == "posix" else {}


def build_jobs() -> int:
    """Parallel build jobs: -j if given, else min(core count, 16) so an unset -j does not compile serially."""
    return ARG("jobs") or min(os.cpu_count() or 1, 16)


# Regex to parse build progress
# Ninja format: [42/156] Building Fortran object ...
_NINJA_PROGRESS_RE = re.compile(r"^\[(\d+)/(\d+)\]\s+(.*)$")
# Make format: [ 16%] Building Fortran object ... or [100%] Linking ...
_MAKE_PROGRESS_RE = re.compile(r"^\[\s*(\d+)%\]\s+(.*)$")


def _parse_progress(line: str) -> typing.Optional[typing.Tuple[str, typing.Optional[str], str]]:
    """Parse a ninja/make progress line into (completed, total, action); total is None for make, where completed is a percent."""
    ninja = _NINJA_PROGRESS_RE.match(line)
    if ninja:
        return ninja.group(1), ninja.group(2), ninja.group(3)
    make = _MAKE_PROGRESS_RE.match(line)
    if make:
        return make.group(1), None, make.group(2)
    return None


def _progress_filename(action: str, max_len: int) -> typing.Optional[str]:
    """Object name (no extension) from a progress action such as 'Building Fortran object path/x.o', or None."""
    parts = action.split()
    if len(parts) < 3:
        return None
    name = os.path.basename(parts[-1]).replace(".o", "").replace(".obj", "")
    return name[: max_len - 3] + "..." if len(name) > max_len else name


def _run_build_with_progress(command: typing.List[str], target_name: str, streaming: bool = False) -> subprocess.CompletedProcess:
    """
    Run a build command with a progress bar that parses ninja output.

    Args:
        command: The cmake build command to run
        target_name: Name of the target being built
        streaming: If True, print [X/Y] lines as they happen instead of progress bar (-v mode)

    Shows:
    - Progress bar with file count (e.g., 42/156)
    - Current file being compiled
    - Elapsed time

    Falls back to spinner with elapsed time if ninja progress can't be parsed.
    """
    cmd = [str(x) for x in command]

    # Check if we're in a TTY (interactive terminal)
    is_tty = sys.stdout.isatty()

    # Collect all output for error reporting
    all_stdout = []
    all_stderr = []

    if streaming:
        # Streaming mode (-v): merge stderr into stdout to avoid pipe deadlock
        process = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,  # Line buffered
            **_BUILD_PREEXEC,
        )

        cons.print(f"  [bold blue]Building[/bold blue] [magenta]{target_name}[/magenta] [dim](-v)[/dim]...")
        start_time = time.time()

        # Read merged stdout+stderr and print matching lines
        for line in iter(process.stdout.readline, ""):
            all_stdout.append(line)
            stripped = line.strip()

            progress = _parse_progress(stripped)
            if progress:
                completed, total, action = progress
                filename = _progress_filename(action, 40)
                if filename is not None:
                    label = f"{completed}/{total}" if total is not None else f"{completed:>3}%"
                    cons.print(f"  [dim][{label}][/dim] {filename}")

        process.wait()

        elapsed = time.time() - start_time
        if elapsed > 5:
            cons.print(f"  [dim](build took {elapsed:.1f}s)[/dim]")

        return subprocess.CompletedProcess(cmd, process.returncode, "".join(all_stdout), "")

    # Start the process for non-streaming modes
    process = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        bufsize=1,  # Line buffered
        **_BUILD_PREEXEC,
    )

    if not is_tty:
        # Non-interactive, non-streaming: show message with elapsed time
        cons.print(f"  [bold blue]Building[/bold blue] [magenta]{target_name}[/magenta]...")
        start_time = time.time()
        stdout, stderr = process.communicate()
        elapsed = time.time() - start_time
        if elapsed > 5:  # Only show time for longer builds
            cons.print(f"  [dim](build took {elapsed:.1f}s)[/dim]")
        return subprocess.CompletedProcess(cmd, process.returncode, stdout, stderr)

    # Interactive: show progress bar
    current_file = ""
    total_files = 0
    completed_files = 0
    progress_detected = False

    # Create a custom progress display
    with Progress(
        SpinnerColumn(),
        TextColumn("[bold blue]Building[/bold blue] [magenta]{task.fields[target]}[/magenta]"),
        BarColumn(bar_width=30),
        TaskProgressColumn(),
        TextColumn("•"),
        TimeElapsedColumn(),
        TextColumn("[dim]{task.fields[current_file]}[/dim]"),
        console=cons.raw,
        transient=True,  # Remove progress bar when done
        refresh_per_second=4,
    ) as progress:
        # Start with indeterminate progress (total=None shows spinner behavior)
        task = progress.add_task("build", total=None, target=target_name, current_file="")

        # Use threads to read stdout and stderr concurrently
        stdout_queue = queue.Queue()
        stderr_queue = queue.Queue()

        def read_stdout():
            for line in iter(process.stdout.readline, ""):
                stdout_queue.put(line)
            stdout_queue.put(None)  # Signal EOF

        def read_stderr():
            for line in iter(process.stderr.readline, ""):
                stderr_queue.put(line)
            stderr_queue.put(None)  # Signal EOF

        stdout_thread = threading.Thread(target=read_stdout, daemon=True)
        stderr_thread = threading.Thread(target=read_stderr, daemon=True)
        stdout_thread.start()
        stderr_thread.start()

        stdout_done = False
        stderr_done = False

        while not (stdout_done and stderr_done):
            # Check stdout
            try:
                line = stdout_queue.get_nowait()
                if line is None:
                    stdout_done = True
                else:
                    all_stdout.append(line)
                    stripped = line.strip()

                    progress_line = _parse_progress(stripped)
                    if progress_line:
                        completed, total, action = progress_line
                        # Ninja reports file counts; make reports percent, so use total=100
                        completed_files = int(completed)
                        total_files = int(total) if total is not None else 100
                        name = _progress_filename(action, 30)
                        if name is not None:
                            current_file = name

                        if not progress_detected:
                            progress_detected = True
                            progress.update(task, total=total_files)

                        progress.update(task, completed=completed_files, current_file=current_file)
            except queue.Empty:
                pass

            # Check stderr
            try:
                line = stderr_queue.get_nowait()
                if line is None:
                    stderr_done = True
                else:
                    all_stderr.append(line)
            except queue.Empty:
                pass

            # Small sleep to avoid busy waiting
            if not stdout_done or not stderr_done:
                time.sleep(0.01)

        # Wait for process to complete
        process.wait()

        # Ensure threads are done
        stdout_thread.join(timeout=1)
        stderr_thread.join(timeout=1)

    return subprocess.CompletedProcess(cmd, process.returncode, "".join(all_stdout), "".join(all_stderr))


def _show_build_error(result: subprocess.CompletedProcess, stage: str):
    """Display build error details from captured subprocess output."""
    cons.print()
    cons.print(f"[bold red]{stage} Failed - Error Details:[/bold red]")

    # Show stdout if available (often contains the actual error for CMake)
    if result.stdout:
        stdout_text = result.stdout if isinstance(result.stdout, str) else result.stdout.decode("utf-8", errors="replace")
        stdout_text = stdout_text.strip()
        if stdout_text:
            cons.raw.print(Panel(Text(stdout_text), title="Output", border_style="yellow"))

    # Show stderr if available
    if result.stderr:
        stderr_text = result.stderr if isinstance(result.stderr, str) else result.stderr.decode("utf-8", errors="replace")
        stderr_text = stderr_text.strip()
        if stderr_text:
            cons.raw.print(Panel(Text(stderr_text), title="Errors", border_style="red"))

    cons.print()


@dataclasses.dataclass
class MFCTarget:
    @dataclasses.dataclass
    class Dependencies:
        all: typing.List
        cpu: typing.List
        gpu: typing.List

        def compute(self) -> typing.Set:
            r = self.all[:]
            r += self.gpu[:] if (ARG("gpu") != gpuConfigOptions.NONE.value) else self.cpu[:]

            return r

    name: str  # Name of the target
    flags: typing.List[str]  # Extra flags to pass to CMakeMFCTarget
    isDependency: bool  # Is it a dependency of an MFC target?
    isDefault: bool  # Should it be built by default? (unspecified -t | --targets)
    isRequired: bool  # Should it always be built? (no matter what -t | --targets is)
    requires: Dependencies  # Build dependencies of the target
    runOrder: int  # For MFC Targets: Order in which targets should logically run

    def __hash__(self) -> int:
        return hash(self.name)

    def get_slug(self, case: Case) -> str:
        if self.isDependency:
            return self.name

        m = hashlib.sha256()
        m.update(self.name.encode())
        m.update(CFG().make_slug().encode())
        m.update(case.get_fpp(self, False).encode())
        m.update(generator_fingerprint().encode())
        m.update(compiler_fingerprint().encode())

        if case.params.get("chemistry", "F") == "T":
            m.update(mechanism_fingerprint(case.get_cantera_solution()).encode())

            # The surface mechanism determines m_surface_thermochem.fpp as the gas mechanism does
            # m_thermochem.fpp, and it is not a case_optimization param, so it does not reach the hash
            # via get_fpp(). Only simulation generates that module; keying pre_process on it would
            # rebuild pre_process for a change it does not see.
            if self.name == "simulation":
                surface = case.get_cantera_surface()
                if surface is not None:
                    m.update(surface_fingerprint(surface).encode())

        cfg = CFG()
        if cfg.gpu == gpuConfigOptions.ACC.value:
            prefix = "gpu-acc"
        elif cfg.gpu == gpuConfigOptions.MP.value:
            prefix = "gpu-mp"
        else:
            prefix = "cpu"

        if cfg.debug:
            prefix += "-debug"
        if cfg.reldebug:
            prefix += "-reldebug"
        if cfg.gcov:
            prefix += "-gcov"
        if cfg.fastmath:
            prefix += "-fastmath"
        if cfg.single:
            prefix += "-single"
        if cfg.mixed:
            prefix += "-mixed"
        if cfg.unified:
            prefix += "-unified"
        if not cfg.mpi:
            prefix += "-nompi"
        if case.params.get("chemistry", "F") == "T":
            prefix += "-chem"

        return f"{prefix}-{m.hexdigest()[:10]}"

    # Get path to directory that will store the build files
    def get_staging_dirpath(self, case: Case) -> str:
        return os.sep.join([os.getcwd(), "build", "staging", self.get_slug(case)])

    # Get the directory that contains the target's CMakeLists.txt
    def get_cmake_dirpath(self) -> str:
        # The CMakeLists.txt file is located:
        #  * Regular:    <root>/CMakelists.txt
        #  * Dependency: <root>/toolchain/dependencies/CMakelists.txt
        return os.sep.join(
            [
                os.getcwd(),
                os.sep.join(["toolchain", "dependencies"]) if self.isDependency else "",
            ]
        )

    def get_install_dirpath(self, case: Case) -> str:
        # The install directory is located <root>/build/install/<slug>
        return os.sep.join([os.getcwd(), "build", "install", self.get_slug(case)])

    def get_home_dirpath(self) -> str:
        return os.sep.join([os.getcwd()])

    def get_install_binpath(self, case: Case) -> str:
        # <root>/install/<slug>/bin/<target>
        return os.sep.join([self.get_install_dirpath(case), "bin", self.name])

    def is_configured(self, case: Case) -> bool:
        # CMake writes CMakeCache.txt before it generates the build system, so the
        # cache alone does not mean the target is ready to build: a configure that
        # was interrupted leaves the cache behind with no Makefile, and skipping
        # configure on that basis fails later with "No rule to make target".
        # Require the generator's build file too, asking the cache which generator
        # it is rather than guessing. An unrecognized generator falls back to the
        # cache alone, so this is never stricter than the old behaviour.
        staging_dirpath = self.get_staging_dirpath(case)
        cache_filepath = os.sep.join([staging_dirpath, "CMakeCache.txt"])
        if not os.path.isfile(cache_filepath):
            return False

        generator = ""
        with open(cache_filepath, "r") as f:
            for line in f:
                if line.startswith("CMAKE_GENERATOR:"):
                    generator = line.split("=", 1)[-1].strip()
                    break

        if "Ninja" in generator:
            return os.path.isfile(os.sep.join([staging_dirpath, "build.ninja"]))
        if "Makefiles" in generator:
            return os.path.isfile(os.sep.join([staging_dirpath, "Makefile"]))

        return True

    def is_installed(self, case: Case) -> bool:
        # CMake writes an install manifest only after a successful install, so unlike
        # CMakeCache.txt it is not left behind by a build that crashed. Multi-config
        # generators name it install_manifest_<config>.txt, so match either form.
        staging_dirpath = self.get_staging_dirpath(case)
        return any(name.startswith("install_manifest") and name.endswith(".txt") for name in os.listdir(staging_dirpath)) if os.path.isdir(staging_dirpath) else False

    def get_configuration_txt(self, case: Case) -> typing.Optional[dict]:
        if not self.is_configured(case):
            return None

        configpath = os.path.join(self.get_staging_dirpath(case), "configuration.txt")
        if not os.path.exists(configpath):
            return None

        with open(configpath) as f:
            return f.read()

    def is_buildable(self) -> bool:
        if ARG("no_build"):
            return False

        if self.isDependency and ARG(f"sys_{self.name}", False):
            return False

        return True

    def configure(self, case: Case):
        if ARG("debug") and ARG("reldebug"):
            raise MFCException("--debug and --reldebug are mutually exclusive.")

        build_dirpath = self.get_staging_dirpath(case)
        cmake_dirpath = self.get_cmake_dirpath()
        install_dirpath = self.get_install_dirpath(case)

        install_prefixes = ";".join([t.get_install_dirpath(case) for t in self.requires.compute()])

        flags: list = self.flags.copy() + [
            # Disable CMake warnings intended for developers (us).
            # See: https://cmake.org/cmake/help/latest/manual/cmake.1.html.
            "-Wno-dev",
            # Disable warnings about unused command line arguments. This is
            # useful for passing arguments to CMake that are not used by the
            # current target.
            "--no-warn-unused-cli",
            # Save a compile_commands.json file with the compile commands used to
            # build the configured targets. This is mostly useful for debugging.
            # See: https://cmake.org/cmake/help/latest/variable/CMAKE_EXPORT_COMPILE_COMMANDS.html.
            "-DCMAKE_EXPORT_COMPILE_COMMANDS=ON",
            # Set build type (Debug, RelDebug, or Release).
            # See: https://cmake.org/cmake/help/latest/variable/CMAKE_BUILD_TYPE.html
            f"-DCMAKE_BUILD_TYPE={'Debug' if ARG('debug') else 'RelDebug' if ARG('reldebug') else 'Release'}",
            # Used by FIND_PACKAGE (/FindXXX) to search for packages, with the
            # second highest level of priority, still letting users manually
            # specify <PackageName>_ROOT, which has precedence over CMAKE_PREFIX_PATH.
            # See: https://cmake.org/cmake/help/latest/command/find_package.html.
            f"-DCMAKE_PREFIX_PATH={install_prefixes}",
            # First directory that FIND_LIBRARY searches.
            # See: https://cmake.org/cmake/help/latest/command/find_library.html.
            f"-DCMAKE_FIND_ROOT_PATH={install_prefixes}",
            # First directory that FIND_PACKAGE searches.
            # See: https://cmake.org/cmake/help/latest/variable/CMAKE_FIND_PACKAGE_REDIRECTS_DIR.html.
            f"-DCMAKE_FIND_PACKAGE_REDIRECTS_DIR={install_prefixes}",
            # Location prefix to install bin/, lib/, include/, etc.
            # See: https://cmake.org/cmake/help/latest/command/install.html.
            f"-DCMAKE_INSTALL_PREFIX={install_dirpath}",
            f"-DMFC_SINGLE_PRECISION={'ON' if (ARG('single') or ARG('mixed')) else 'OFF'}",
            f"-DMFC_MIXED_PRECISION={'ON' if ARG('mixed') else 'OFF'}",
            # -flto-partitions of the amdflang offload link (cmake/MFCTargets.cmake) follows -j as given, not the default job count;
            # without -j (e.g. a build run/test triggers) it is left to amdflang
            f"-DMFC_BUILD_JOBS={ARG('jobs') or ''}",
        ]

        # Verbosity level 3 (-vvv): add cmake debug flags
        if ARG("verbose") >= 3:
            flags.append("--debug-find")

        if not self.isDependency:
            flags.append(f"-DMFC_MPI={'ON' if ARG('mpi') else 'OFF'}")
            flags.append(f"-DMFC_OpenACC={'ON' if (ARG('gpu') == gpuConfigOptions.ACC.value) else 'OFF'}")
            flags.append(f"-DMFC_OpenMP={'ON' if (ARG('gpu') == gpuConfigOptions.MP.value) else 'OFF'}")
            flags.append(f"-DMFC_GCov={'ON' if ARG('gcov') else 'OFF'}")
            flags.append(f"-DMFC_Unified={'ON' if ARG('unified') else 'OFF'}")
            flags.append(f"-DMFC_Fastmath={'ON' if ARG('fastmath') else 'OFF'}")

        command = ["cmake"] + flags + ["-S", cmake_dirpath, "-B", build_dirpath]

        delete_directory(build_dirpath)
        create_directory(build_dirpath)

        case.generate_fpp(self)

        debug(f"Configuring {self.name} in {build_dirpath}")
        debug(f"CMake flags: {' '.join(flags)}")

        verbosity = ARG("verbose")
        if verbosity >= 2:
            # -vv or higher: show raw cmake output
            level_str = "vv" + "v" * (verbosity - 2) if verbosity > 2 else "vv"
            cons.print(f"  [bold blue]Configuring[/bold blue] [magenta]{self.name}[/magenta] [dim](-{level_str})[/dim]...")
            if verbosity >= 2:
                cons.print(f"  [dim]$ {' '.join(str(c) for c in command)}[/dim]")
            cons.print()
            result = system(command, print_cmd=False)
        else:
            # Normal mode: capture output, show on error
            cons.print(f"  [bold blue]Configuring[/bold blue] [magenta]{self.name}[/magenta]...")
            result = system(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, print_cmd=False)

        if result.returncode != 0:
            cons.print(f"  [bold red]✗[/bold red] Configuration failed for [magenta]{self.name}[/magenta]")
            if verbosity < 2:
                _show_build_error(result, "Configuration")
            raise MFCException(f"Failed to configure the [bold magenta]{self.name}[/bold magenta] target.")

        cons.print(f"  [bold green]✓[/bold green] Configured [magenta]{self.name}[/magenta]")
        cons.print(no_indent=True)

    def build(self, case: input.MFCInputFile):
        case.generate_fpp(self)

        command = [
            "cmake",
            "--build",
            self.get_staging_dirpath(case),
            "--target",
            self.name,
            "--parallel",
            build_jobs(),
            "--config",
            "Debug" if ARG("debug") else "RelDebug" if ARG("reldebug") else "Release",
        ]

        verbosity = ARG("verbose")
        # -vv or higher: add cmake --verbose flag for full compiler commands
        if verbosity >= 2:
            command.append("--verbose")

        cons.print(f"  [dim]Building {self.name} with -j {build_jobs()}[/dim]")
        debug(f"Build command: {' '.join(str(c) for c in command)}")

        if verbosity >= 2:
            # -vv or higher: show raw compiler output (full verbose)
            level_str = "vv" + "v" * (verbosity - 2) if verbosity > 2 else "vv"
            cons.print(f"  [bold blue]Building[/bold blue] [magenta]{self.name}[/magenta] [dim](-{level_str})[/dim]...")
            cons.print(f"  [dim]$ {' '.join(str(c) for c in command)}[/dim]")
            cons.print()
            result = system(command, print_cmd=False, **_BUILD_PREEXEC)
        elif verbosity == 1:
            # -v: show ninja [X/Y] lines as they compile (streaming, no progress bar)
            result = _run_build_with_progress(command, self.name, streaming=True)
        else:
            # Default: show progress bar
            result = _run_build_with_progress(command, self.name, streaming=False)

        if result.returncode != 0:
            cons.print(f"  [bold red]✗[/bold red] Build failed for [magenta]{self.name}[/magenta]")
            if verbosity < 2:
                _show_build_error(result, "Build")
            raise MFCException(f"Failed to build the [bold magenta]{self.name}[/bold magenta] target.")

        cons.print(f"  [bold green]✓[/bold green] Built [magenta]{self.name}[/magenta]")
        cons.print(no_indent=True)

    def install(self, case: input.MFCInputFile):
        command = ["cmake", "--install", self.get_staging_dirpath(case)]

        # Show progress indicator during install
        cons.print(f"  [bold blue]Installing[/bold blue] [magenta]{self.name}[/magenta]...")

        # Capture output to show detailed errors on failure
        result = system(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, print_cmd=False)
        if result.returncode != 0:
            cons.print(f"  [bold red]✗[/bold red] Install failed for [magenta]{self.name}[/magenta]")
            _show_build_error(result, "Install")
            raise MFCException(f"Failed to install the [bold magenta]{self.name}[/bold magenta] target.")

        cons.print(f"  [bold green]✓[/bold green] Installed [magenta]{self.name}[/magenta]")
        cons.print(no_indent=True)


#                         name             flags                       isDep  isDef  isReq  dependencies                        run order
FFTW = MFCTarget("fftw", ["-DMFC_FFTW=ON"], True, False, False, MFCTarget.Dependencies([], [], []), -1)
HDF5 = MFCTarget("hdf5", ["-DMFC_HDF5=ON"], True, False, False, MFCTarget.Dependencies([], [], []), -1)
SILO = MFCTarget("silo", ["-DMFC_SILO=ON"], True, False, False, MFCTarget.Dependencies([HDF5], [], []), -1)
LAPACK = MFCTarget("lapack", ["-DMFC_LAPACK=ON"], True, False, False, MFCTarget.Dependencies([], [], []), -1)
HIPFORT = MFCTarget("hipfort", ["-DMFC_HIPFORT=ON"], True, False, False, MFCTarget.Dependencies([], [], []), -1)
PRE_PROCESS = MFCTarget("pre_process", ["-DMFC_PRE_PROCESS=ON"], False, True, False, MFCTarget.Dependencies([], [], []), 0)
SIMULATION = MFCTarget("simulation", ["-DMFC_SIMULATION=ON"], False, True, False, MFCTarget.Dependencies([], [FFTW], [HIPFORT]), 1)
POST_PROCESS = MFCTarget("post_process", ["-DMFC_POST_PROCESS=ON"], False, True, False, MFCTarget.Dependencies([FFTW, HDF5, SILO, LAPACK], [], []), 2)
SYSCHECK = MFCTarget("syscheck", ["-DMFC_SYSCHECK=ON"], False, False, True, MFCTarget.Dependencies([], [], [HIPFORT]), -1)
DOCUMENTATION = MFCTarget("documentation", ["-DMFC_DOCUMENTATION=ON"], False, False, False, MFCTarget.Dependencies([], [], []), -1)

TARGETS = {FFTW, HDF5, SILO, LAPACK, HIPFORT, PRE_PROCESS, SIMULATION, POST_PROCESS, SYSCHECK, DOCUMENTATION}

DEFAULT_TARGETS = {target for target in TARGETS if target.isDefault}
REQUIRED_TARGETS = {target for target in TARGETS if target.isRequired}
DEPENDENCY_TARGETS = {target for target in TARGETS if target.isDependency}

TARGET_MAP = {target.name: target for target in TARGETS}


def get_target(target: typing.Union[str, MFCTarget]) -> MFCTarget:
    if isinstance(target, MFCTarget):
        return target

    if target in TARGET_MAP:
        return TARGET_MAP[target]

    raise MFCException(f"Target '{target}' does not exist.")


def get_targets(targets: typing.List[typing.Union[str, MFCTarget]]) -> typing.List[MFCTarget]:
    return [get_target(t) for t in targets]


def __build_target(target: typing.Union[MFCTarget, str], case: input.MFCInputFile, history: typing.Set[str] = None):
    if history is None:
        history = set()

    target = get_target(target)

    if target.name in history or not target.is_buildable():
        return

    history.add(target.name)

    # Dependencies are pinned to fixed versions, so skip one that a prior
    # --deps-only step already installed, avoiding a re-entry into the superbuild
    # (which may access the network). Gate on the install, not on the configure:
    # a dependency build that crashed leaves CMakeCache.txt behind, and skipping
    # on that would point CMAKE_PREFIX_PATH at an empty install tree forever.
    if target.isDependency and target.is_installed(case):
        return

    if _interrupted_build(target, case):
        cons.print(f"  [bold yellow]Reconfiguring[/bold yellow] [magenta]{target.name}[/magenta] from scratch: an earlier build stopped before installing it")
        delete_directory(target.get_staging_dirpath(case))

    # CI's retry clears only the slugs its own build touched (.github/scripts/retry-build.sh).
    slug_log = os.environ.get("MFC_SLUG_LOG")
    if slug_log:
        with open(slug_log, "a") as f:
            f.write(target.get_slug(case) + "\n")

    for dep in target.requires.compute():
        # If we have already built and installed this target,
        # do not do so again. This can be inferred by whether
        # the target requesting this dependency is already configured.
        if dep.isDependency and target.is_configured(case):
            continue

        build([dep], case, history)

    if not target.is_configured(case):
        try:
            target.configure(case)
        except MFCException:
            # The cache records the compilers even when configure fails, so a
            # dependency built by another toolchain, or one a system library
            # satisfied in a different environment, is still detectable here.
            stale = _stale_dependencies(target, case, include_system_found=True)
            if not stale:
                raise
            _rebuild_dependencies(target, case, history, stale)

    stale = _stale_dependencies(target, case, include_system_found=False)
    if stale:
        _rebuild_dependencies(target, case, history, stale)

    target.build(case)
    if not _install_is_current(target, case):
        target.install(case)


def compiler_fingerprint() -> str:
    """The compilers requested via FC/CC/CXX, resolved on PATH as CMake does.

    CMake caches its compilers at configure time, so without this a slug built with
    one FC would silently reuse the old compiler after FC changes. Unset variables
    contribute nothing, leaving default-compiler slugs unchanged.
    """
    parts = []
    for var in ("FC", "CC", "CXX"):
        value = os.environ.get(var, "").split(maxsplit=1)
        if value:
            value[0] = os.path.realpath(shutil.which(value[0]) or value[0])
            # nvfortran names the build host's CPU (-tp cascadelake); a binary built on one node type must be found on another
            version = re.sub(r"\s+-tp\s+\S+", "", _compiler_version(value[0]))
            parts.append(f"{var}={' '.join(value)}" + (f" ({version})" if version else ""))
    return ";".join(parts)


_COMPILER_VERSIONS: typing.Dict[tuple, str] = {}


def _compiler_version(exe: str) -> str:
    """First line of `exe --version`, or "" if it does not answer.

    Wrappers (Cray ftn/cc/CC under another PrgEnv, OpenMPI mpifort with OMPI_FC) resolve to the same path while selecting a
    different compiler, so the path alone cannot tell them apart. Probed once per environment: a slug is computed many times
    per case.
    """
    key = (exe, tuple(sorted(os.environ.items())))
    if key not in _COMPILER_VERSIONS:
        try:
            out = subprocess.run([exe, "--version"], capture_output=True, text=True, timeout=10, check=False).stdout
        except (OSError, subprocess.SubprocessError):
            out = ""
        _COMPILER_VERSIONS[key] = next((line.strip() for line in out.splitlines() if line.strip()), "")
    return _COMPILER_VERSIONS[key]


_CMAKE_COMPILER_RE = re.compile(r"^CMAKE_(C|CXX|Fortran)_COMPILER:[A-Z]+=(.+)$")


def cmake_cache_compilers(staging_dirpath: str) -> typing.Dict[str, str]:
    """Map each language to the compiler path recorded in a CMakeCache.txt."""
    cache_path = os.path.join(staging_dirpath, "CMakeCache.txt")
    if not os.path.isfile(cache_path):
        return {}

    compilers = {}
    with open(cache_path, errors="replace") as f:
        for line in f:
            match = _CMAKE_COMPILER_RE.match(line.strip())
            if match and not match.group(2).endswith("-NOTFOUND"):
                compilers[match.group(1)] = match.group(2)
    return compilers


def compiler_mismatches(ours: typing.Dict[str, str], theirs: typing.Dict[str, str]) -> typing.List[str]:
    # Compare resolved paths: module systems often reach one compiler through several symlinks.
    return [lang for lang in ("Fortran", "C", "CXX") if lang in ours and lang in theirs and os.path.realpath(ours[lang]) != os.path.realpath(theirs[lang])]


def _install_is_current(target: MFCTarget, case: input.MFCInputFile) -> bool:
    """Whether bin/<target> is already a copy of the staged binary (CMake's install gives it the build's mtime).

    cmake --install replaces the binary even when it is unchanged, so a concurrent run exec'ing it
    fails with ETXTBSY or ENOENT: each convergence test's inner ./mfc.sh run reinstalled the binaries
    the other tests of a parallel ./mfc.sh test were running.
    """
    try:
        staged = os.stat(os.path.join(target.get_staging_dirpath(case), target.name))
        installed = os.stat(target.get_install_binpath(case))
    except OSError:
        return False
    return (staged.st_mtime_ns, staged.st_size) == (installed.st_mtime_ns, installed.st_size)


def _interrupted_build(target: MFCTarget, case: input.MFCInputFile) -> bool:
    """A dependency whose staging directory holds a configure but no install manifest.

    A build stopped before install leaves CMakeCache.txt behind, and CMake keeps the cached
    compilers whatever FC/CC/CXX now say (or the module default when they are unset), so
    reconfiguring over it can reuse the old toolchain (#2501). Such a dependency is rebuilt
    from scratch. Installed dependencies are _stale_dependencies' concern.
    """
    return target.isDependency and not target.is_installed(case) and os.path.isfile(os.path.join(target.get_staging_dirpath(case), "CMakeCache.txt"))


def _all_dependencies(target: MFCTarget) -> typing.List[MFCTarget]:
    """Every dependency target reachable from target, each once; safe against cycles."""
    deps, seen, stack = [], set(), list(target.requires.compute())
    while stack:
        dep = stack.pop()
        if dep.name in seen:
            continue
        seen.add(dep.name)
        if dep.isDependency:
            deps.append(dep)
        stack.extend(dep.requires.compute())
    return deps


def _install_is_empty(target: MFCTarget, case: input.MFCInputFile) -> bool:
    return not any(files for _, _, files in os.walk(target.get_install_dirpath(case)))


def _stale_dependencies(target: MFCTarget, case: input.MFCInputFile, include_system_found: bool) -> typing.List[typing.Tuple[MFCTarget, str]]:
    """Installed dependencies that cannot serve this configured target.

    Dependencies are keyed by name alone, so one built under another environment
    (say, a different compiler module) is reused as-is and fails at link time.
    A dependency the superbuild satisfied with a system library installs nothing,
    and that library may not be visible from the current environment.
    """
    ours = cmake_cache_compilers(target.get_staging_dirpath(case))
    stale = []
    for dep in _all_dependencies(target):
        if not dep.is_buildable() or not dep.is_installed(case):
            continue
        theirs = cmake_cache_compilers(dep.get_staging_dirpath(case))
        langs = compiler_mismatches(ours, theirs)
        if langs:
            stale.append((dep, "; ".join(f"{lang} compiler was {theirs[lang]}, now {ours[lang]}" for lang in langs)))
        elif include_system_found and _install_is_empty(dep, case):
            stale.append((dep, "it was satisfied by a system library when it was configured"))
    return stale


def _rebuild_dependencies(target: MFCTarget, case: input.MFCInputFile, history: typing.Set[str], stale: typing.List[typing.Tuple[MFCTarget, str]]):
    for dep, reason in stale:
        cons.print(f"  [bold yellow]Rebuilding[/bold yellow] [magenta]{dep.name}[/magenta] for [magenta]{target.name}[/magenta]: {reason}")
        delete_directory(dep.get_staging_dirpath(case))
        delete_directory(dep.get_install_dirpath(case))
        history.discard(dep.name)

    for dep, _ in stale:
        __build_target(dep, case, history)

    target.configure(case)


def get_configured_targets(case: input.MFCInputFile) -> typing.List[MFCTarget]:
    return [target for target in TARGETS if target.is_configured(case)]


def __generate_header(case: input.MFCInputFile, targets: typing.List):
    feature_flags = ["Build", format_list_to_string([t.name for t in get_targets(targets)], "magenta")]
    if ARG("case_optimization"):
        feature_flags.append(f"Case Optimized: [magenta]{ARG('input')}[/magenta]")
    if case.params.get("chemistry", "F") == "T":
        feature_flags.append(f"Chemistry: [magenta]{case.get_cantera_solution().source}[/magenta]")

    return f"[bold]{' | '.join(feature_flags or ['Generic'])}[/bold]"


def build(targets=None, case: input.MFCInputFile = None, history: typing.Set[str] = None):
    if history is None:
        history = set()
    if isinstance(targets, (MFCTarget, str)):
        targets = [targets]
    if targets is None:
        targets = ARG("targets")

    targets = get_targets(list(REQUIRED_TARGETS) + targets)
    case = case or input.load(ARG("input"), ARG("--"), {})
    case.validate_params()

    if ARG("deps_only", False) and len(history) == 0:
        all_deps = set()
        for t in targets:
            resolved = get_target(t)
            for dep in resolved.requires.compute():
                all_deps.add(dep)

        cons.print(f"[bold]Fetch Dependencies | {format_list_to_string([d.name for d in all_deps], 'magenta', 'None')}[/bold]")
        cons.print(no_indent=True)

        if not all_deps:
            cons.print("[yellow]No dependencies to build for the requested targets.[/yellow]")
            return

        for dep in all_deps:
            __build_target(dep, case, history)

        return

    if len(history) == 0:
        cons.print(__generate_header(case, targets))
        cons.print(no_indent=True)

    for target in targets:
        __build_target(target, case, history)

    if len(history) == 0:
        cons.print(no_indent=True)
