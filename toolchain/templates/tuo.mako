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
. ./mfc.sh load -c t -m ${'g' if gpu_enabled else 'c'}
% endif
cd - > /dev/null
echo

export HSA_XNACK=0

% for target in targets:
    ${helpers.run_prologue(target)}

    % if not mpi:
        (set -x; ${profiler} "${target.get_install_binpath(case)}")
    % else:
        ## greedy:0: with fewer ranks than sockets, mpibind otherwise lets a rank run on a socket away from its GPU.
        run_${target.name}() {
            (set -x; flux run \
                --nodes=${nodes} --ntasks=${tasks_per_node * nodes} \
                -o spindle.level=off --exclusive \
                % if gpu_enabled:
                    --gpus-per-task 1 \
                    -o mpibind=greedy:0 \
                % endif
                ${profiler} "${target.get_install_binpath(case)}")
        }
        % if target == SIMULATION:
            ${helpers.run_with_recuts(target)}
        % else:
            run_${target.name}
        % endif
    % endif

    ${helpers.run_epilogue(target)}

    echo
% endfor

${helpers.template_epilogue()}
