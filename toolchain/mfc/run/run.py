import dataclasses
import os
import re
import shlex
import sys
import typing
from glob import glob

from mako.lookup import TemplateLookup
from mako.template import Template

from ..build import PRE_PROCESS, REQUIRED_TARGETS, SIMULATION, build, get_targets
from ..common import MFC_ROOT_DIR, MFC_TEMPLATE_DIR, MFCException, does_command_exist, file_dump_yaml, file_read, file_write, format_list_to_string, isspace, system
from ..printer import cons
from ..state import ARG, ARGS, CFG, gpuConfigOptions
from . import archive as archive_mod
from . import input, queues


def __validate_job_options() -> None:
    if not ARG("mpi") and any({ARG("nodes") > 1, ARG("tasks_per_node") > 1}):
        raise MFCException("RUN: Cannot run on more than one rank with --no-mpi.")

    if ARG("nodes") <= 0:
        raise MFCException("RUN: At least one node must be requested.")

    if ARG("tasks_per_node") <= 0:
        raise MFCException("RUN: At least one task per node must be requested.")

    if not isspace(ARG("email")):
        # https://stackoverflow.com/questions/8022530/how-to-check-for-valid-email-address
        if not re.match(r"\"?([-a-zA-Z0-9.`?{}]+@\w+\.\w+)\"?", ARG("email")):
            raise MFCException(f"RUN: {ARG('email')} is not a valid e-mail address.")


_PROFILERS = [
    ("ncu", "ncu", "[bold green]NVIDIA Nsight Compute[/bold green]", lambda: ["ncu", "--nvtx", "--mode=launch-and-attach", "--cache-control=none", "--clock-control=none"] + ARG("ncu")),
    ("nsys", "nsys", "[bold green]NVIDIA Nsight Systems[/bold green]", lambda: ["nsys", "profile", "--stats=true", "--trace=mpi,nvtx,openacc"] + ARG("nsys")),
    ("rcu", "rocprof-compute", "[bold red]ROCM rocprof-compute[/bold red]", lambda: ["rocprof-compute", "profile", "-n", ARG("name").replace("-", "_").replace(".", "_")] + ARG("rcu") + ["--"]),
    ("rsys", "rocprof", "[bold red]ROCM rocprof-systems[/bold red]", lambda: ["rocprof"] + ARG("rsys")),
]


def __profiler_prepend() -> typing.List[str]:
    for arg, cmd, label, build_args in _PROFILERS:
        if ARG(arg) is not None:
            if not does_command_exist(cmd):
                raise MFCException(f"Failed to locate {label} ({cmd}).")
            return build_args()
    return []


def __rsys_profiler_str() -> str:
    if not does_command_exist("rocprof"):
        raise MFCException("Failed to locate [bold red]ROCM rocprof-systems[/bold red] (rocprof-systems).")

    # Write a wrapper script so $SLURM_PROCID is expanded inside each srun task
    # rather than by the calling shell (which would give every rank rank 0's value).
    extra = shlex.join(ARG("rsys")) if ARG("rsys") else ""
    wrapper_path = os.path.abspath(os.path.join(os.path.dirname(ARG("input")), "rocprof_wrapper.sh"))
    wrapper_lines = [
        "#!/bin/bash",
        "RANK=${SLURM_PROCID:-${FLUX_TASK_RANK:-${OMPI_COMM_WORLD_RANK:-0}}}",
        f'exec rocprof -o "rocprof_rank_${{RANK}}.csv" {extra} "$@"',
    ]
    file_write(wrapper_path, "\n".join(wrapper_lines) + "\n")
    os.chmod(wrapper_path, 0o755)
    return wrapper_path


def get_baked_templates() -> dict:
    return {os.path.splitext(os.path.basename(f))[0]: file_read(f) for f in glob(os.path.join(MFC_TEMPLATE_DIR, "*.mako"))}


def __job_script_filepath() -> str:
    return os.path.abspath(os.sep.join([os.path.dirname(ARG("input")), f"{ARG('name')}.{'bat' if os.name == 'nt' else 'sh'}"]))


def __get_template() -> Template:
    computer = ARG("computer")
    lookup = TemplateLookup(directories=[MFC_TEMPLATE_DIR, os.path.join(MFC_TEMPLATE_DIR, "include")])
    baked = get_baked_templates()

    if (content := baked.get(computer)) is not None:
        cons.print(f"Using baked-in template for [magenta]{computer}[/magenta].")
        return Template(content, lookup=lookup)

    if os.path.isfile(computer):
        cons.print(f"Using template from [magenta]{computer}[/magenta].")
        return Template(file_read(computer), lookup=lookup)

    renamed = {"frontier_amd": "frontier", "tamd": "tuo"}  # templates are named after the compiler; Cray CCE's take _cce
    if computer in renamed:
        raise MFCException(f"The {computer} template is now '{renamed[computer]}' (Cray CCE is '{renamed[computer]}_cce').")

    raise MFCException(f"Failed to find a template for --computer '{computer}'. Baked-in templates are: {format_list_to_string(list(baked.keys()), 'magenta')}.")


def __apply_template_defaults(template: Template, case: input.MFCInputFile) -> None:
    # A template that sets rdma_mpi_default (<%! rdma_mpi_default = True %>) runs on GPU-aware MPI unless the case says otherwise
    if ARG("gpu") != gpuConfigOptions.NONE.value and "rdma_mpi" not in case.params and getattr(template.module, "rdma_mpi_default", False):
        cons.print("Template enables GPU-aware MPI: [magenta]rdma_mpi = T[/magenta] (set rdma_mpi in the case to override).")
        case.params["rdma_mpi"] = "T"


def __generate_job_script(targets, case: input.MFCInputFile, template: Template):
    env = {}
    if ARG("gpus") is not None:
        gpu_ids = ",".join([str(_) for _ in ARG("gpus")])
        env.update({"CUDA_VISIBLE_DEVICES": gpu_ids, "HIP_VISIBLE_DEVICES": gpu_ids, "ZE_AFFINITY_MASK": gpu_ids})

    # Compute GPU mode booleans for templates
    gpu_mode = ARG("gpu")

    # Validate gpu_mode is one of the expected values
    valid_gpu_modes = {e.value for e in gpuConfigOptions}
    if gpu_mode not in valid_gpu_modes:
        raise MFCException(f"Invalid GPU mode '{gpu_mode}'. Must be one of: {', '.join(sorted(valid_gpu_modes))}")

    gpu_enabled = gpu_mode != gpuConfigOptions.NONE.value
    gpu_acc = gpu_mode == gpuConfigOptions.ACC.value
    gpu_mp = gpu_mode == gpuConfigOptions.MP.value

    content = template.render(
        **{**ARGS(), "targets": targets},
        ARG=ARG,
        env=env,
        case=case,
        MFC_ROOT_DIR=MFC_ROOT_DIR,
        SIMULATION=SIMULATION,
        qsystem=queues.get_system(),
        profiler=__rsys_profiler_str() if ARG("rsys") is not None else shlex.join(__profiler_prepend()),
        gpu_enabled=gpu_enabled,
        gpu_acc=gpu_acc,
        gpu_mp=gpu_mp,
    )

    file_write(__job_script_filepath(), content)


def __generate_input_files(targets, case: input.MFCInputFile):
    for target in targets:
        cons.print(f"Generating input files for [magenta]{target.name}[/magenta]...")
        cons.indent()
        case.generate(target)
        cons.unindent()


def __execute_job_script(qsystem: queues.QueueSystem):
    # We CD to the case directory before executing the batch file so that
    # any files the queue system generates (like .err and .out) are created
    # in the correct directory.
    cmd = qsystem.gen_submit_cmd(__job_script_filepath())

    verbosity = ARG("verbose")

    # At verbosity >= 1, show the command being executed
    if verbosity >= 1:
        cons.print(f"  [dim]$ {' '.join(str(c) for c in cmd)}[/dim]")
        cons.print()

    # Execute the job script with appropriate output handling
    # At verbosity >= 2, show print_cmd=True for system() calls
    print_cmd = verbosity >= 2

    if system(cmd, cwd=os.path.dirname(ARG("input")), print_cmd=print_cmd).returncode != 0:
        raise MFCException(f"Submitting batch file for {qsystem.name} failed. It can be found here: {__job_script_filepath()}. Please check the file for errors.")


def run(targets=None, case=None):
    targets_explicit = targets is not None or ARG("targets_explicit", False)
    targets = get_targets(list(REQUIRED_TARGETS) + (targets or ARG("targets")))
    case = case or input.load(ARG("input"), ARG("--"))

    if not targets_explicit and PRE_PROCESS in targets and (int(case.params.get("t_step_start", 0)) > 0 or int(case.params.get("n_start", 0)) > 0):
        cons.print("[yellow]t_step_start > 0: skipping pre_process so it doesn't overwrite the restart data being resumed from. Pass -t pre_process explicitly to force it.[/yellow]")
        targets = [t for t in targets if t is not PRE_PROCESS]

    build(targets)

    verbosity = ARG("verbose")

    cons.print("[bold]Run[/bold]")
    cons.indent()

    if ARG("clean"):
        cons.print("Cleaning up previous run...")
        cons.indent()
        case.clean(targets)
        cons.unindent()

    qsystem = queues.get_system()
    cons.print(f"Using queue system [magenta]{qsystem.name}[/magenta].")

    # Pre-flight --archive: validate the path, format, and reserve a
    # unique destination BEFORE pre_process runs. Failing here saves
    # the user a full simulation if the archive settings are bad.
    # Batch jobs skip archiving entirely (outputs land asynchronously).
    archive_plan = None
    if ARG("archive") is not None:
        if isinstance(qsystem, queues.InteractiveSystem):
            archive_plan = archive_mod.plan_archive(case)
            if verbosity >= 1:
                cons.print(f"  [dim]Archive destination: {archive_plan.dest}[/dim]")
        else:
            cons.print("[yellow]--archive is ignored for batch submissions (outputs are produced asynchronously).[/yellow]")

    # At verbosity >= 1, show more details about what's happening
    if verbosity >= 1:
        cons.print(f"  [dim]Targets: {', '.join(t.name for t in targets)}[/dim]")
        cons.print(f"  [dim]Input file: {ARG('input')}[/dim]")
        if ARG("nodes") > 1 or ARG("tasks_per_node") > 1:
            cons.print(f"  [dim]MPI: {ARG('nodes')} nodes × {ARG('tasks_per_node')} tasks/node = {ARG('nodes') * ARG('tasks_per_node')} total ranks[/dim]")

    template = __get_template()
    __apply_template_defaults(template, case)
    __validate_job_options()
    __generate_job_script(targets, case, template)
    __generate_input_files(targets, case)

    if verbosity >= 2:
        cons.print(f"  [dim]Job script: {__job_script_filepath()}[/dim]")

    if not ARG("dry_run"):
        if ARG("output_summary") is not None:
            file_dump_yaml(ARG("output_summary"), {"invocation": sys.argv[1:], "lock": dataclasses.asdict(CFG())})

        if verbosity >= 1:
            cons.print()
            cons.print("[bold]Executing simulation...[/bold]")

        __execute_job_script(qsystem)

        if archive_plan is not None:
            archive_mod.archive(archive_plan, case, targets)
