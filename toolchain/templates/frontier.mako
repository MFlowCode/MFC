#!/usr/bin/env bash

<%namespace name="helpers" file="helpers.mako"/>
<%! rdma_mpi_default = True %>

% if engine == 'batch':
#SBATCH --nodes=${nodes}
#SBATCH --ntasks-per-node=${tasks_per_node}
#SBATCH --job-name="${name}"
#SBATCH --output="${name}.out"
#SBATCH --time=${walltime}
#SBATCH --cpus-per-task=7
#SBATCH -C nvme
% if gpu_enabled:
#SBATCH --gpus-per-task=1
#SBATCH --gpu-bind=closest
% endif
% if account:
#SBATCH --account=${account}
% endif
% if partition:
#SBATCH --partition=${partition}
% endif
% if quality_of_service:
#SBATCH --qos=${quality_of_service}
% endif
% if email:
#SBATCH --mail-user=${email}
#SBATCH --mail-type="BEGIN, END, FAIL"
% endif
% endif

${helpers.template_prologue()}

ok ":) Loading modules:\n"
cd "${MFC_ROOT_DIR}"
% if engine == 'batch':
. ./mfc.sh load -c f -m ${'g' if gpu_enabled else 'c'}
% endif
cd - > /dev/null
echo

% if gpu_enabled:
    export MPICH_GPU_SUPPORT_ENABLED=${'$'}{MPICH_GPU_SUPPORT_ENABLED:-1}
% else:
    export MPICH_GPU_SUPPORT_ENABLED=0
% endif

ulimit -s unlimited

% for target in targets:
    ${helpers.run_prologue(target)}

    % if engine == 'batch':
        # Broadcast binary to compute nodes; libraries load from their install paths, since an HSA runtime loaded from a
        # --send-libs copy breaks multi-node GPU runs (OpenMP image load, GPU-aware MPI)
        sbcast --send-libs=no -pf ${target.get_install_binpath(case)} /mnt/bb/$USER/${target.name}
    % endif

    % if not mpi:
        (set -x; ${profiler} "${target.get_install_binpath(case)}")
    % else:
        (set -x; srun --unbuffered \
        % if engine == 'interactive':
                --unbuffered --nodes ${nodes} --ntasks-per-node ${tasks_per_node} \
                --cpus-per-task 7                                    \
            % if gpu_enabled:
                --gpus-per-task 1 --gpu-bind closest                 \
            % endif
            ${profiler} "${target.get_install_binpath(case)}")
        % else:
            ${profiler} "/mnt/bb/$USER/${target.name}")
        % endif
    % endif

    ${helpers.run_epilogue(target)}

    echo
% endfor

${helpers.template_epilogue()}
