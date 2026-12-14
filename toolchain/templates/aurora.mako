#!/usr/bin/env bash

<%namespace name="helpers" file="helpers.mako"/>

% if engine == 'batch':
#PBS -l select=${nodes}
#PBS -l walltime=${walltime}
#PBS -l filesystems=home:flare
#PBS -N "${name}"
% if partition:
#PBS -q ${partition}
% endif
% if account:
#PBS -A ${account}
% endif
% if email:
#PBS -M ${email}
#PBS -m abe
% endif
#PBS -o "${name}.out"
#PBS -e "${name}.err"
% endif

${helpers.template_prologue()}

ok ":) Loading modules:\n"
cd "${MFC_ROOT_DIR}"
. ./mfc.sh load -c aurora -m ${'g' if gpu_enabled else 'c'}
cd - > /dev/null
echo

% for target in targets:
    ${helpers.run_prologue(target)}

    % if not mpi:
        (set -x; ${profiler} "${target.get_install_binpath(case)}")
    % else:
        ## MFC binds local rank i to OpenMP device i mod (devices per node: 6 GPUs by default). depth 8 spreads ranks over the cores.
        (set -x; ${profiler}                                       \
            mpiexec -n ${nodes*tasks_per_node} --ppn ${tasks_per_node} \
                    --cpu-bind depth --depth 8                     \
                    "${target.get_install_binpath(case)}")
    % endif

    ${helpers.run_epilogue(target)}

    echo
% endfor

${helpers.template_epilogue()}
