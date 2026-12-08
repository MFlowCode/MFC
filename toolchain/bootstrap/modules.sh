#!/bin/bash

# Function to display help message
show_help() {
  echo "Usage: $(basename "$0") [OPTIONS]"
  echo "This function loads in modules for a specific computer and mode"
  echo ""
  echo "Options:"
  echo "  -h, --help                  Display this help message and exit."
  echo "  -c, --computer COMPUTER     Configures for COMPUTER environment."
  echo "                              Omit to be shown the list of supported systems."
  echo "  -m, --mode MODE             Configures into MODE."
  echo "                 Options:     gpu (g) | cpu (c)"
  echo ""
  exit 0
}

unset u_c
unset u_cg

# Reset u_computer & u_cg to known values since this script is run with "source"
# Therefore, values of variables defined here are kept when the script runs again.
u_computer=""; u_cg=""

# If there are command-line arguments, parse them:
while [ $# -gt 0 ]; do
    case $1 in
        -c|--computer) u_c="$2";  shift; shift; ;;
        -m|--mode)     u_cg="$2"; shift; shift; ;;
        -h|--help)     show_help; shift; shift; ;;
        -*|--*)        echo "Unknown option $1"; return; ;;
    esac
done

# Get computer (if not supplied in command line)
# The slugs advertised below must match the cluster definitions in
# toolchain/modules; check_cluster_menu_slugs in toolchain/mfc/lint_source.py
# enforces that and keys on these two markers.
# lint: cluster-menu-begin
if [ -z "$u_c" ]; then
    log   "Select a system:"
    log   "$G""ORNL$W:    Ascent     (a) | Frontier (f) | Frontier CCE (fcce)"
    log   "$R""ANL$W:     Aurora     (aurora)"
    log   "$B""LLNL $W:   Tuolumne   (t) | Tuolumne CCE (tcce)"
    log   "$C""ACCESS$W:  Bridges2   (b) | Expanse (e) | Delta  (d) | DeltaAI (dai)"
    log   "$Y""Gatech$W:  Phoenix    (p) | Phoenix IFX (pifx)"
    log   "$C""CSCS$W:    Santis     (san)"
    log   "$R""Caltech$W: Richardson (r)"
    log   "$BR""Brown$W: Oscar (o)"
    log   "$B""DoD$W:     Carpenter Cray (cc) | Carpenter GNU (c) |  Nautilus (n)"
    log   "$OR""Florida$W: HiPerGator (h)"
    log   "$C""WPI $W:   Turing   (turing)"
    log   "$R""AMD$W:     HPCFund  (amdfund)"
    log_n "(${G}a${W}/${G}f${W}/${G}fcce${W}/${R}aurora${W}/${B}t${W}/${B}tcce${W}/${C}b${W}/${C}e${CR}/${C}d/${C}dai${CR}/${Y}p${CR}/${Y}pifx${CR}/${C}san${CR}/${R}r${CR}/${B}cc${CR}/${B}c${CR}/${B}n${CR}/${BR}o${CR}/${OR}h${CR}/${C}turing${CR}/${R}amdfund${CR}): "
    read u_c
    log
fi
# lint: cluster-menu-end

# Get CPU/GPU (if not supplied in command-line)
if [ -z "$u_cg" ]; then
    log   "Select configuration:"
    log   " - CPU (c | cpu)"
    log   " - GPU (g | gpu)"
    log_n "(c/cpu/g/gpu): "
    read u_cg
    log
fi

# User input to lowercase
u_c=$(echo "$u_c" | tr '[:upper:]' '[:lower:]')
u_cg=$(echo "$u_cg" | tr '[:upper:]' '[:lower:]')

if [ "$u_cg" '=' 'c' ] || [ "$u_cg" '=' 'cpu' ]; then
    CG='CPU'; cg='cpu'
elif [ "$u_cg" '=' "g" ] || [ "$u_cg" '=' 'gpu' ]; then
    CG='GPU'; cg='gpu'
fi

__combine() {
    echo -n $@ | sed 's/\[\n\r\s\]\+/\ /'
}

__extract() {
    __combine "$(grep -E "^$1\s+" toolchain/modules | sed "s/^$1\s\+//")"
}

# A toolchain/modules line is a list of module names optionally followed by
# KEY=value assignments. Two shapes pull in opposite directions:
#
#   * several assignments on one line -- CC=nvc CXX=nvc++ FC=nvfortran
#   * a single value that itself contains spaces -- linker/compiler flags
#
# Splitting on whitespace truncates the latter; splitting on the first '='
# merges the former. Both readers below therefore share one rule: a word shaped
# like an identifier followed by '=' opens a new assignment, and every word
# after it belongs to that assignment's value until the next such word. Words
# ahead of the first assignment are module names.

# Suppress globbing while a line is word-split, so a value such as -Wl,* cannot
# pick up filenames from the working directory. Records the caller's setting.
__noglob_push() {
    __noglob_prev=0
    case "$-" in *f*) __noglob_prev=1 ;; esac
    set -f
}

__noglob_pop() {
    [ "$__noglob_prev" -eq 0 ] && set +f
    unset __noglob_prev
    return 0
}

# True if the word looks like KEY=value (an identifier followed by '=').
__is_assignment() {
    case "$1" in
        [A-Za-z_]*=*) ;;
        *) return 1 ;;
    esac
    case "${1%%=*}" in
        *[!A-Za-z0-9_]*) return 1 ;;
    esac
}

# Echo the toolchain/modules entries of one section (all/cpu/gpu) for this computer.
__section_lines() {
    grep -E "^$u_c-$1\s+" toolchain/modules | sed "s/^$u_c-$1\s\+//"
}

# Echo only the module names on a line, dropping assignments and their values.
__module_words() {
    local _word _out="" _in_assignment=0

    __noglob_push
    for _word in $1; do
        __is_assignment "$_word" && _in_assignment=1
        [ "$_in_assignment" -eq 0 ] && _out="$_out $_word"
    done
    __noglob_pop

    echo "${_out# }"
}

# Export the KEY=value assignments on one toolchain/modules line.
#
# Values are still passed through eval so that "$VAR" references to previously
# exported variables keep expanding, as they always have.
__export_assignments() {
    local _entry="$1" _word _acc="" _key _val

    __noglob_push

    __flush() {
        [ -z "$_acc" ] && return 0
        _key="${_acc%%=*}"
        _val="${_acc#*=}"
        # One round of expansion (so "$VAR" references still work), then export
        # the result directly -- re-evaluating it would word-split the value
        # again, which is the bug this function exists to avoid. The expansion
        # goes through the positional parameters rather than echo, so a value
        # such as -n or -e is not mistaken for an option to echo.
        eval "set -- $_val"
        _val="$*"
        log " \$ export $_key=$_val"
        export "$_key=$_val"
        _acc=""
    }

    for _word in $_entry; do
        if __is_assignment "$_word"; then
            __flush
            _acc="$_word"
        elif [ -n "$_acc" ]; then
            _acc="$_acc $_word"
        fi
    done
    __flush
    unset -f __flush

    __noglob_pop
}

COMPUTER="$(__extract "$u_c")"

if [ -z "$COMPUTER" ]; then
    error "Computer $M$u_c$CR not recognized."
    case "$u_c" in  # renamed slugs
        famd) error "Frontier amdflang is now $M""f$CR (Cray CCE is $M""fcce$CR)." ;;
        tamd) error "Tuolumne amdflang is now $M""t$CR (Cray CCE is $M""tcce$CR)." ;;
        tuo)  error "Tuolumne Cray CCE is now $M""tcce$CR (amdflang is $M""t$CR)." ;;
    esac
    return
fi

log "Loading modules (& env variables) for $M$COMPUTER$CR on $M$CG$CR"'s:'

# Reset modules to default system configuration (unless Carpenter)
if [ "$u_c" '!=' 'cc' ] && [ "$u_c" '!=' 'c' ]; then
    module reset > /dev/null 2>&1
    code="$?"

    # Purge if reset is not available
    if [ "$code" -ne '0' ]; then
        module purge > /dev/null 2>&1
    fi
else
    module purge > /dev/null 2>&1
fi

# Module directories outside the system tree (e.g. a group-shared install); after the reset, which drops them
USE_DIRS="$(__extract "$u_c-all-use") $(__extract "$u_c-$cg-use")"
for _dir in $USE_DIRS; do
    log " $ module use $_dir"
    module use "$_dir"
done
unset _dir USE_DIRS

# Collect the module names a line at a time. __extract() concatenates every
# matching line, which would let one line's assignments swallow the next line's
# module names, so the assignment-aware split has to happen per line.
MODULES=""
for _suffix in "all" "$cg"; do
    while IFS= read -r _entry; do
        _entry="$(__module_words "$_entry")"
        [ -n "$_entry" ] && MODULES="$MODULES $_entry"
    done <<EOF
$(__section_lines "$_suffix")
EOF
done
MODULES="$(echo "$MODULES" | xargs)"
unset _suffix _entry

log " $ module load $MODULES"
if ! module load $MODULES; then
    error "Failed to load modules."

    return
fi

# Export variables one line at a time so each can reference previously exported vars
# (e.g. PATH="${OLCF_AFAR_ROOT}/..." requires OLCF_AFAR_ROOT to already be set)
for _suffix in "all" "$cg"; do
    while IFS= read -r _entry; do
        if echo "$_entry" | grep -q '='; then
            __export_assignments "$_entry"
        fi
    done <<EOF
$(__section_lines "$_suffix")
EOF
done
unset _suffix _entry

UNLOAD_MODULES="$(__extract "$u_c-all-unload") $(__extract "$u_c-$cg-unload")"
UNLOAD_MODULES=$(echo "$UNLOAD_MODULES" | xargs)
if [ -n "$UNLOAD_MODULES" ]; then
    log " $ module unload $UNLOAD_MODULES"
    module unload $UNLOAD_MODULES
fi

# Don't check for Cray paths on Carpenter, otherwise do check if they exist
if [ ! -z ${CRAY_LD_LIBRARY_PATH+x} ] && [ "$u_c" '!=' 'c' ] &&  [ "$u_c" '!=' 'f' ] && [ "$u_c" '!=' 't' ] ; then
    ok "Found $M\$CRAY_LD_LIBRARY_PATH$CR. Prepending to $M\$LD_LIBRARY_PATH$CR."
    export LD_LIBRARY_PATH="$CRAY_LD_LIBRARY_PATH:$LD_LIBRARY_PATH"
fi

# Frontier (f) and Tuolumne (t): AFAR LLVM Flang (amdflang) + Cray MPICH.
if [ "$u_c" '=' 'f' ] || [ "$u_c" '=' 't' ]; then
    if [ "$u_c" '=' 'f' ]; then
        export OLCF_AFAR_ROOT="${OLCF_AFAR_ROOT:-/ccs/proj/cfd154/sw/therock-afar-24.4.0-multiarch-10.3.0-a71da8f}"
    else
        export OLCF_AFAR_ROOT="${OLCF_AFAR_ROOT:-/p/lustre5/bryngelson1/afar/therock-afar-24.4.0-multiarch-10.3.0-a71da8f}"
    fi

    export PATH=${OLCF_AFAR_ROOT}/lib/llvm/bin:${PATH}
    export LD_LIBRARY_PATH=${OLCF_AFAR_ROOT}/lib:${OLCF_AFAR_ROOT}/lib/llvm/lib:${LD_LIBRARY_PATH}
    # cpe/26.03's amd/7.0.2 supplies the classic-flang runtimes that
    # cray-mpich 9.1.0's libmpifort_amd.so needs (libpgmath/libflang/...).

    # AFAR >= 23.2: no mpich3.4a2, hipfort moved under lib/llvm.
    # AFAR >= 24.3: hipfort is per-compiler, under lib/llvm/{include,lib}/fortran/flang.
    # AFAR >= 24.4: no bundled MPICH modules (set AFAR_MPICH_INCDIR to the include dir of MPICH 4.3.1 built with
    # that amdflang); hipfort library is under lib/llvm/lib64.
    export CRAY_MPICH_INC="-I${AFAR_MPICH_INCDIR:-${OLCF_AFAR_ROOT}/include/mpich4.3.1}"
    export CRAY_HIPFORT_INC="-I${OLCF_AFAR_ROOT}/lib/llvm/include/fortran/flang/hipfort/amdgcn -I${OLCF_AFAR_ROOT}/lib/llvm/include/hipfort/amdgcn"
    export CRAY_HIPFORT_LIB="-L${OLCF_AFAR_ROOT}/lib -L${OLCF_AFAR_ROOT}/lib/llvm/lib64/fortran/flang -L${OLCF_AFAR_ROOT}/lib/llvm/lib/fortran/flang -L${OLCF_AFAR_ROOT}/lib/llvm/lib -lhipfort-amdgcn -lhipfft -lamdhip64"
    export CRAY_HIP_INC="-I${OLCF_AFAR_ROOT}/include/hip"
    export CRAY_MPICH_LIB="-L${CRAY_MPICH_PREFIX}/lib \
                        ${CRAY_PMI_POST_LINK_OPTS} \
                        -lmpifort_amd -lmpi_amd -lmpi -lpmi -lpmi2"
    # GPU-aware MPI (rdma_mpi): GTL, set by craype-accel-amd-gfx90a on Frontier GPU loads
    if [ "$u_c" '=' 'f' ] && [ "$cg" '=' 'gpu' ]; then
        export CRAY_MPICH_LIB="${CRAY_MPICH_LIB} ${PE_MPICH_GTL_DIR_amd_gfx90a} ${PE_MPICH_GTL_LIBS_amd_gfx90a}"
    fi
    export LD_LIBRARY_PATH="${LD_LIBRARY_PATH}:${CRAY_LD_LIBRARY_PATH}"
    export CMAKE_PREFIX_PATH="${OLCF_AFAR_ROOT}:${CMAKE_PREFIX_PATH}"
    export FC="${OLCF_AFAR_ROOT}/bin/amdflang"

    # Keep a user's MPICH_GPU_SUPPORT_ENABLED (run scripts set it per run). Non-zero aborts MPI_Init in binaries without the GTL.
    if [ "$cg" '!=' 'gpu' ] && [ "${MPICH_GPU_SUPPORT_ENABLED:-0}" '!=' '0' ]; then
        warn "MPICH_GPU_SUPPORT_ENABLED=$MPICH_GPU_SUPPORT_ENABLED: CPU builds launched by hand abort in MPI_Init (./mfc.sh run sets 0)."
    fi
fi

# AMD HPCFund: AFAR LLVM Flang (amdflang) + system GNU-built OpenMPI, gfx90a.
# The stock mpi.mod is GNU-built and binary-incompatible with amdflang, so we
# point at a pre-generated flang-compatible one under $OLCF_AFAR_ROOT/include/mpi.
# amdflang is only supported for OpenMP-offload GPU builds; CPU-mode (-m c) builds
# use the gfortran + OpenMPI provided by the amdfund-all modules, so gate on GPU.
if [ "$u_c" '=' 'amdfund' ] && [ "$cg" '=' 'gpu' ]; then
    # Direct WORK-filesystem path (mounted at the same /work1 point on login and
    # compute nodes); override OLCF_AFAR_ROOT before loading to use another drop.
    export OLCF_AFAR_ROOT="${OLCF_AFAR_ROOT:-/work1/spencerbryngelson/sbryngelson/software/therock-afar-24.3.0-multiarch-10.1.0-592954c}"
    # Track the loaded openmpi4 module's prefix (OpenHPC sets MPI_DIR) instead of
    # pinning a path that can drift from the module.
    _mfc_mpi_lib="${MPI_DIR:-/opt/ohpc/pub/mpi/openmpi4-gnu12/4.1.8}/lib"

    export PATH="${OLCF_AFAR_ROOT}/lib/llvm/bin:${OLCF_AFAR_ROOT}/bin:${PATH}"
    export LD_LIBRARY_PATH="${OLCF_AFAR_ROOT}/lib:${OLCF_AFAR_ROOT}/lib/llvm/lib:${_mfc_mpi_lib}:${LD_LIBRARY_PATH}"
    export CMAKE_PREFIX_PATH="${OLCF_AFAR_ROOT}:${CMAKE_PREFIX_PATH}"

    export MFC_FLANG_MPI_INC="-I${OLCF_AFAR_ROOT}/include/mpi"
    export MFC_FLANG_MPI_LIB="${_mfc_mpi_lib}/libmpi.so;${_mfc_mpi_lib}/libmpi_mpifh.so"
    # AFAR >= 24.3 moved hipfort to lib/llvm/lib/fortran/flang; fall back to the
    # 23.x layout so older drops still load via OLCF_AFAR_ROOT.
    _mfc_hipfort_lib="${OLCF_AFAR_ROOT}/lib/llvm/lib/fortran/flang/libhipfort-amdgcn.a"
    [ -f "$_mfc_hipfort_lib" ] || _mfc_hipfort_lib="${OLCF_AFAR_ROOT}/lib/llvm/lib/libhipfort-amdgcn.a"
    export MFC_FLANG_HIPFORT_LIB="${_mfc_hipfort_lib};${OLCF_AFAR_ROOT}/lib/libhipfft.so"

    export FC="${OLCF_AFAR_ROOT}/bin/amdflang"

    unset _mfc_mpi_lib _mfc_hipfort_lib

    if [ ! -x "$FC" ]; then
        error "amdfund: amdflang not found at $M$FC$CR."
        error "Set $M\$OLCF_AFAR_ROOT$CR to your AFAR drop, then reload, e.g.:"
        error "  export OLCF_AFAR_ROOT=/path/to/therock-afar-<ver>-...; source ./mfc.sh load -c amdfund -m g"
        return
    fi
fi

ok 'All modules and environment variables have been loaded.'

return
