#!/usr/bin/env bash

<%namespace name="helpers" file="helpers.mako"/>

% if engine == 'batch':
# flux: -N ${nodes}
# flux: -n ${tasks_per_node*nodes}
# flux: --job-name="${name}"
# flux: --output="${name}.out"
# flux: --error="${name}.err"
# flux: --time-limit=${sum(int(t) * 60**i for i, t in enumerate(reversed(walltime.split(":"))))}s
# flux: --exclusive
# flux: --setattr=thp=always
% if account:
# flux: --bank=${account}
% endif
% if partition:
# flux: --queue=${partition}
% endif
% endif

${helpers.template_prologue()}

ok ":) Loading modules:\n"
cd "${MFC_ROOT_DIR}"
% if engine == 'batch':
. ./mfc.sh load -c tcce -m ${'g' if gpu_enabled else 'c'}
% endif
cd - > /dev/null
echo

% if gpu_enabled:
    export MPICH_GPU_SUPPORT_ENABLED=${'$'}{MPICH_GPU_SUPPORT_ENABLED:-1}
% else:
    export MPICH_GPU_SUPPORT_ENABLED=0
% endif

export HSA_XNACK=0

% if mpi and engine == 'interactive':
    ${helpers.require_flux_allocation()}
% endif

% for target in targets:
    ${helpers.run_prologue(target)}

    % if not mpi:
        (set -x; ${profiler} "${target.get_install_binpath(case)}")
    % else:
        ## greedy:0: with fewer ranks than sockets, mpibind otherwise lets a rank run on a socket away from its GPU.
        (set -x; flux run \
            --nodes=${nodes} --ntasks=${tasks_per_node * nodes} \
            -o spindle.level=off --exclusive \
            % if gpu_enabled:
                --gpus-per-task 1 \
                -o mpibind=greedy:0 \
            % endif
            ${profiler} "${target.get_install_binpath(case)}")
    % endif

    ${helpers.run_epilogue(target)}

    echo
% endfor

${helpers.template_epilogue()}
