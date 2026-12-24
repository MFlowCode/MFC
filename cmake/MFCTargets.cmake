# cmake/MFCTargets.cmake — MFC_SETUP_TARGET macro and related

# MFC_SETUP_TARGET: Given a target (herein <target>), this macro creates a new
# executable <target> with the appropriate sources, compiler definitions, and
# linked libraries (assuming HANDLE_SOURCES was called on <target>).
#
# Inputs:
#  * TARGET   Target name (<target>)
#  * SOURCES  List of source files (.f90)
#  * OpenACC  (optional) Can be compiled with OpenACC.
#  * MPI      (optional) Can be compiled with MPI.
#  * SILO     (optional) Should be linked with SILO.
#  * HDF5     (optional) Should be linked with HDF5.
#  * FFTW     (optional) Should be linked with an FFTW-like library (fftw/cufftw),
#             depending on whether OpenACC is enabled and which compiler is
#             being used.
#  * LAPACK   (optional) Should be linked with LAPACK

function(MFC_SETUP_TARGET)
    cmake_parse_arguments(ARGS "OpenACC;MPI;SILO;HDF5;FFTW;LAPACK;OpenMP" "TARGET" "SOURCES" ${ARGN})

    add_executable(${ARGS_TARGET} ${ARGS_SOURCES})
    set(IPO_TARGETS ${ARGS_TARGET})
    # Here we need to split into "library" and "executable" to perform IPO on the NVIDIA compiler.
    # A little hacky, but it *is* an edge-case for *one* compiler.
    if (NVHPC_USE_TWO_PASS_IPO AND NOT(MFC_OpenMP AND ARGS_OpenMP))
        # nvfortran -Mextract does not produce .o files, only inline library
        # data. An OBJECT library with -Mextract causes CMake to rebuild
        # everything on every build because the expected .o outputs never
        # exist. We use a wrapper script as RULE_LAUNCH_COMPILE that runs
        # the compiler and then touches the expected .o output file.
        set(_ipo_wrapper "${CMAKE_BINARY_DIR}/${ARGS_TARGET}_extract_wrapper.sh")
        file(WRITE "${_ipo_wrapper}" [=[#!/bin/sh
# Find the -o argument (the object file CMake expects)
out=
prev=
for arg do
  if [ "$prev" = "-o" ]; then out="$arg"; break; fi
  prev="$arg"
done
# Run the compiler; propagate its exit status on failure
"$@"
status=$?
[ "$status" -eq 0 ] || exit "$status"
# Touch the .o so CMake's dependency tracking sees it
[ -n "$out" ] && touch "$out"
exit 0
]=])
        file(CHMOD "${_ipo_wrapper}" PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE)
        add_library(${ARGS_TARGET}_lib OBJECT ${ARGS_SOURCES})
        set_target_properties(${ARGS_TARGET}_lib PROPERTIES
            RULE_LAUNCH_COMPILE "${_ipo_wrapper}")
        set_target_properties(${ARGS_TARGET}_lib PROPERTIES MFC_IPO_EXTRACT ON)
        target_compile_options(${ARGS_TARGET}_lib PRIVATE
            $<$<COMPILE_LANGUAGE:Fortran>:-Minline>
        )
        add_dependencies(${ARGS_TARGET} ${ARGS_TARGET}_lib)
        # s_prng_splitmix32: inlined, consecutive calls can all return the last draw (seen with the former xorshift, NVHPC CPU)
        # s_projection_body_force: inlined into s_projection_apply, its kernel sums a wrong pressure force (NVHPC 26.3 OpenACC)
        target_compile_options(${ARGS_TARGET} PRIVATE -Minline=lib:${ARGS_TARGET}_lib,except:f_is_default,except:s_compute_dt,except:my_inquire,except:s_mpi_abort,except:s_mpi_barrier,except:s_prohibit_abort,except:s_int_to_str,except:s_associate_cbc_coefficients_pointers,except:s_prng_splitmix32,except:s_projection_body_force)

        # Exclude these files from cross-file inlining. GPU hot-path files
        # (m_rhs, m_riemann_solvers, m_viscous, m_weno, etc.) keep full IPO.
        #
        #   m_start_up, m_cbc      initialization/boundary code that trigger
        #                          NVHPC 25.x fort2 ICEs when too many functions
        #                          are cross-inlined into them.
        #   m_pressure_relaxation  worse than an ICE, because it compiles: inlining
        #                          the equation-of-state chain (s_phase_coefficients
        #                          -> s_eos_coefficients -> s_reference_curve,
        #                          s_phase_internal_energy, f_pressure) into the
        #                          six-equation relaxation kernel silently drops the
        #                          internal-energy update, leaving alpha and
        #                          alpha_rho correct and int_en zero.
        #   m_multigrid            likewise: inlining its device helpers into the
        #                          PCG and preconditioner kernels drops their
        #                          stores, and PCG diverges.
        #   m_multigrid_exchange   likewise: inlining drops the receive offsets
        #                          of its message layout, and MPI truncates.
        foreach(_no_inline_file m_start_up m_cbc m_pressure_relaxation m_multigrid m_multigrid_exchange)
            set_source_files_properties(
                "${CMAKE_BINARY_DIR}/fypp/${ARGS_TARGET}/${_no_inline_file}.fpp.f90"
                TARGET_DIRECTORY ${ARGS_TARGET}
                PROPERTIES COMPILE_OPTIONS "-Mnoinline"
            )
        endforeach()

        # -Mextract is set per source, and only when compiling for the _lib target, so one file can skip it.
        #   m_time_steppers  compiled in the extraction pass (others need its .mod) but not extracted:
        #                    with m_projection imported, fort1 segfaults under -Mextract (NVHPC 25.5, 26.3).
        foreach(_src ${ARGS_SOURCES})
            if (_src MATCHES "\\.f90$" AND NOT _src MATCHES "m_time_steppers\\.fpp\\.f90$")
                set_property(SOURCE "${_src}" TARGET_DIRECTORY ${ARGS_TARGET} APPEND PROPERTY COMPILE_OPTIONS
                    "$<$<BOOL:$<TARGET_PROPERTY:MFC_IPO_EXTRACT>>:-Mextract=lib:${ARGS_TARGET}_lib>")
            endif()
        endforeach()

        list(PREPEND IPO_TARGETS ${ARGS_TARGET}_lib)
    endif()

    foreach (a_target ${IPO_TARGETS})
        set_target_properties(${a_target} PROPERTIES Fortran_PREPROCESS ON)

        target_include_directories(${a_target} PRIVATE
            "${CMAKE_SOURCE_DIR}/src/common"
            "${CMAKE_SOURCE_DIR}/src/common/include"
            "${CMAKE_SOURCE_DIR}/src/${ARGS_TARGET}")

        if (EXISTS "${CMAKE_SOURCE_DIR}/src/${ARGS_TARGET}/include")
            target_include_directories(${a_target} PRIVATE
                "${CMAKE_SOURCE_DIR}/src/${ARGS_TARGET}/include")
        endif()

        string(TOUPPER "${ARGS_TARGET}" ${ARGS_TARGET}_UPPER)
        target_compile_definitions(
            ${a_target} PRIVATE MFC_${CMAKE_Fortran_COMPILER_ID}
                                MFC_${${ARGS_TARGET}_UPPER}
        )

        if (MFC_MPI AND ARGS_MPI)
            find_package(MPI COMPONENTS Fortran REQUIRED)

            target_compile_definitions(${a_target} PRIVATE MFC_MPI)
            # amdflang (LLVMFlang) needs MPI include/link paths passed explicitly, as
            # its mpi.mod must match the compiler ABI. Prefer the compiler-neutral
            # MFC_FLANG_MPI_* vars; fall back to the legacy CRAY_MPICH_* names (Frontier).
            set(_flang_mpi_inc "$ENV{MFC_FLANG_MPI_INC}")
            set(_flang_mpi_lib "$ENV{MFC_FLANG_MPI_LIB}")
            if("${_flang_mpi_inc}" STREQUAL "")
                set(_flang_mpi_inc "$ENV{CRAY_MPICH_INC}")
                set(_flang_mpi_lib "$ENV{CRAY_MPICH_LIB}")
            endif()
            if(CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang" AND NOT "${_flang_mpi_inc}" STREQUAL "")
                if("${_flang_mpi_lib}" STREQUAL "")
                    message(FATAL_ERROR "amdflang MPI include path is set but its link libraries are not. "
                        "Set both MFC_FLANG_MPI_INC and MFC_FLANG_MPI_LIB (or both CRAY_MPICH_INC and CRAY_MPICH_LIB).")
                endif()
                target_compile_options(${a_target} PRIVATE "${_flang_mpi_inc}")
                target_link_libraries(${a_target} PRIVATE ${_flang_mpi_lib})
            else()
                target_link_libraries(${a_target} PRIVATE MPI::MPI_Fortran)
            endif()
        endif()

        if (ARGS_SILO)
            find_package(SILO REQUIRED)
            target_link_libraries(${a_target} PRIVATE SILO::SILO stdc++)
        endif()

        if (ARGS_HDF5)
            find_package(HDF5 REQUIRED)
            target_link_libraries(${a_target} PRIVATE HDF5::HDF5)
        endif()

        if (ARGS_FFTW)
            if ((MFC_OpenACC AND ARGS_OpenACC) OR (MFC_OpenMP AND ARGS_OpenMP))
                if (CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC" OR CMAKE_Fortran_COMPILER_ID STREQUAL "PGI")
                    find_package(CUDAToolkit REQUIRED)
                    target_link_libraries(${a_target} PRIVATE CUDA::cudart CUDA::cufft)
                elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang")
                    # Prefer the neutral MFC_FLANG_HIPFORT_LIB; fall back to CRAY_HIPFORT_LIB (Frontier).
                    set(_flang_hipfort_lib "$ENV{MFC_FLANG_HIPFORT_LIB}")
                    if("${_flang_hipfort_lib}" STREQUAL "")
                        set(_flang_hipfort_lib "$ENV{CRAY_HIPFORT_LIB}")
                    endif()
                    if(NOT "${_flang_hipfort_lib}" STREQUAL "")
                        target_link_libraries(${a_target} PRIVATE ${_flang_hipfort_lib})
                    else()
                        find_library(HIPFFT_LIB hipfft
                            HINTS "$ENV{OLCF_AFAR_ROOT}/lib" REQUIRED)
                        target_link_libraries(${a_target} PRIVATE ${HIPFFT_LIB})
                    endif()
                elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
                    # oneMKL DFTI with OpenMP offload (Intel GPUs); lp64 matches default integers
                    set(ENABLE_OMP_OFFLOAD ON)
                    set(MKL_INTERFACE lp64)
                    find_package(MKL CONFIG REQUIRED)
                    target_link_libraries(${a_target} PRIVATE MKL::MKL)
                else()
                    find_package(hipfort COMPONENTS hipfft CONFIG REQUIRED)
                    target_link_libraries(${a_target} PRIVATE hipfort::hipfft)
                endif()
            else()
                find_package(FFTW REQUIRED)
                target_link_libraries(${a_target} PRIVATE FFTW::FFTW)
            endif()
        endif()

        if (ARGS_LAPACK)
            find_package(LAPACK REQUIRED)
            target_link_libraries(${a_target} PRIVATE LAPACK::LAPACK)
        endif()

        if ((MFC_OpenACC AND ARGS_OpenACC) OR (MFC_OpenMP AND ARGS_OpenMP))
            if ((MFC_OpenACC AND ARGS_OpenACC))
                find_package(OpenACC)

                # This should be equivalent to if (NOT OpenACC_FC_FOUND)
                if (NOT TARGET OpenACC::OpenACC_Fortran)
                    message(FATAL_ERROR "OpenACC + Fortran is unsupported.")
                endif()

                target_link_libraries(${a_target} PRIVATE OpenACC::OpenACC_Fortran)
                target_compile_definitions(${a_target} PRIVATE MFC_OpenACC MFC_GPU)
            elseif((MFC_OpenMP AND ARGS_OpenMP))
                find_package(OpenMP)

                # This should be equivalent to if (NOT OpenACC_FC_FOUND)
                if (NOT TARGET OpenMP::OpenMP_Fortran)
                    message(FATAL_ERROR "OpenMP + Fortran is unsupported.")
                endif()
                # target_link_libraries(${a_target} PRIVATE OpenMP::OpenMP_Fortran)
                target_compile_definitions(${a_target} PRIVATE MFC_OpenMP MFC_GPU)

                if(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC" OR CMAKE_Fortran_COMPILER_ID STREQUAL "PGI")
                    target_compile_options(${a_target} PRIVATE "-mp=gpu" "-Minfo=mp")
                    target_link_options(${a_target} PRIVATE "-mp=gpu")
                elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "Intel" OR CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
                    # $MFC_INTEL_GPU_DEVICE (e.g. pvc) compiles ahead of time; otherwise SPIR-V is JIT-compiled at each launch
                    if (DEFINED ENV{MFC_INTEL_GPU_DEVICE})
                        target_compile_options(${a_target} PRIVATE -fopenmp -fopenmp-targets=spir64_gen)
                        # ocloc compiles one device module on one thread; per-kernel modules compile in parallel (2x faster link)
                        include(ProcessorCount)
                        ProcessorCount(_mfc_ncpu)
                        target_link_options(${a_target} PRIVATE -fopenmp -fopenmp-targets=spir64_gen
                            "SHELL:-Xopenmp-target-backend \"-device $ENV{MFC_INTEL_GPU_DEVICE}\""
                            -fopenmp-device-code-split=per_kernel -fopenmp-max-parallel-link-jobs=${_mfc_ncpu})
                    else()
                        target_compile_options(${a_target} PRIVATE -fopenmp -fopenmp-targets=spir64)
                        target_link_options(${a_target} PRIVATE -fopenmp -fopenmp-targets=spir64)
                    endif()
                    # ifx defaults to -fp-model=fast, which on the GPU moves 6-equation relaxation results by 4e-11 (CPU: 4e-15)
                    if (NOT MFC_Fastmath)
                        target_compile_options(${a_target} PRIVATE -fp-model=precise)
                    endif()
                elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "Cray")
                    target_compile_options(${a_target} PRIVATE -fopenmp)
                    target_link_options(${a_target} PRIVATE -fopenmp)
                elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang")
                    # GPU architecture: gfx90a (MI250X) unless MFC_AMD_GPU_ARCH overrides it.
                    set(_amd_gpu_arch "gfx90a")
                    if (DEFINED ENV{MFC_AMD_GPU_ARCH})
                        set(_amd_gpu_arch "$ENV{MFC_AMD_GPU_ARCH}")
                    endif()
                    # assume-no-nested-parallelism is for correctness, not speed: the two
                    # oversubscription flags are the trigger for llvm/llvm-project#198621
                    # (a suffix of loop iterations silently skipped), which -O3 happens to
                    # mask today. Codegen is unchanged on amdflang; it is a win on upstream
                    # flang.
                    # assume-no-thread-state: no kernel changes OpenMP ICVs on the device, so
                    # the per-kernel thread-state bookkeeping is dropped (~1.2x on AFAR 24.3).
                    target_compile_options(${a_target} PRIVATE
                        -fopenmp
                        --offload-arch=${_amd_gpu_arch}
                        -O3
                        -fopenmp-assume-threads-oversubscription
                        -fopenmp-assume-teams-oversubscription
                        -fopenmp-assume-no-nested-parallelism
                        -fopenmp-assume-no-thread-state)
                    # attributor-max-pi-accesses: amdflang generates device code for the WHOLE
                    # image at link time, and once the image carries enough target regions the
                    # device link's Attributor exceeds its AAPointerInfo access cap on a
                    # heavily-shared object. Pointer information then goes pessimistic and
                    # OpenMPOpt's __kmpc_parallel cleanup fails module-wide: UNTOUCHED kernels
                    # regenerate with 2.4-4.5x worse ISA (register spills, +512 B LDS in every
                    # kernel) whenever ANY kernel is added or removed anywhere in the code.
                    # Raising the cap restores full pointer precision for the whole image and
                    # makes kernel quality independent of unrelated edits, at the price of a
                    # longer device link. See docs/documentation/gpuParallelization.md
                    # ("AMD flang known issues") for the failure signature. Still needed on AFAR 24.3
                    # (cap unchanged; ROCm/llvm-project#4070).
                    set(_lto_partitions "")
                    if (MFC_BUILD_JOBS MATCHES "^[1-9][0-9]*$")
                        set(_lto_partitions -flto-partitions=${MFC_BUILD_JOBS})
                    endif()
                    target_link_options(${a_target} PRIVATE -fopenmp --offload-arch=${_amd_gpu_arch} ${_lto_partitions}
                        "SHELL:-Xoffload-linker -mllvm -Xoffload-linker -attributor-max-pi-accesses=16384")

                endif()
            endif()

            if(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC" OR CMAKE_Fortran_COMPILER_ID STREQUAL "PGI")
                foreach (cc ${MFC_CUDA_CC})
                    target_compile_options(${a_target}
                        PRIVATE -gpu=cc${cc}
                    )
                endforeach()

                target_compile_options(${a_target}
                    PRIVATE -gpu=keep,ptxinfo,lineinfo
                )

                # NVHPC 26 computes collapsed-loop trip counts on the device by default and then launches a grid that only
                # fills the GPU once (560 blocks on a V100), each thread striding through the loop: WENO kernels ran 2-3x
                # slower. Host trip counts (the 25.5 default) size the grid to the loop
                if (CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL 25.5)
                    target_compile_options(${a_target}
                        PRIVATE -gpu=tripcount:host
                    )
                endif()

                if (MFC_Fastmath)
                    target_compile_options(${a_target}
                        PRIVATE -gpu=fastmath
                    )
                endif()

                # GH-200 Unified Memory Support
                if (MFC_Unified)
                    target_compile_options(${a_target}
                        PRIVATE -gpu=mem:unified:managedalloc -cuda
                    )
                    # "This option must appear in both the compile and link lines" -- NVHPC Docs
                    target_link_options(${a_target}
                        PRIVATE -gpu=mem:unified:managedalloc -cuda
                    )
                endif()

                if (CMAKE_BUILD_TYPE STREQUAL "Debug" OR CMAKE_BUILD_TYPE STREQUAL "RelDebug")
                    target_compile_options(${a_target}
                        PRIVATE -gpu=debug
                    )
                endif()
            elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "Cray")
                # Frontier Unified Memory Support
                if (MFC_Unified)
                    target_compile_options(${a_target}
                        PRIVATE -DFRONTIER_UNIFIED)
                endif()

                if (MFC_Fastmath)
                    message(WARNING "--fastmath has no effect with the CCE")
                endif()

                find_package(hipfort COMPONENTS hip CONFIG REQUIRED)
                target_link_libraries(${a_target} PRIVATE hipfort::hip hipfort::hipfort-amdgcn)
            elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang")

                if (MFC_Unified)
                    target_compile_options(${a_target}
                        PRIVATE -DFRONTIER_UNIFIED)
                endif()

                # Search the AFAR drop first: the ROCm module also ships
                # libhipfort-amdgcn.a, and HINTS lose to CMAKE_PREFIX_PATH, which
                # would pair the drop's .mod files with another flang's archive.
                find_library(HIP_LIB amdhip64
                    PATHS "$ENV{OLCF_AFAR_ROOT}/lib" "$ENV{OLCF_AFAR_ROOT}/lib/llvm/lib"
                    NO_DEFAULT_PATH)
                find_library(HIP_LIB amdhip64 REQUIRED)
                find_library(HIPFORT_AMDGCN_LIB hipfort-amdgcn
                    PATHS "$ENV{OLCF_AFAR_ROOT}/lib/llvm/lib/fortran/flang"
                          "$ENV{OLCF_AFAR_ROOT}/lib/llvm/lib64/fortran/flang"
                          "$ENV{OLCF_AFAR_ROOT}/lib" "$ENV{OLCF_AFAR_ROOT}/lib/llvm/lib"
                    NO_DEFAULT_PATH)
                find_library(HIPFORT_AMDGCN_LIB hipfort-amdgcn REQUIRED)
                # The hipfort module dir moved to lib/llvm/include in AFAR 23.x and
                # to lib/llvm/include/fortran/flang in 24.3; keep all three layouts.
                target_include_directories(${a_target} PRIVATE
                    "$ENV{OLCF_AFAR_ROOT}/include/hipfort/amdgcn"
                    "$ENV{OLCF_AFAR_ROOT}/lib/llvm/include/hipfort/amdgcn"
                    "$ENV{OLCF_AFAR_ROOT}/lib/llvm/include/fortran/flang/hipfort/amdgcn")
                target_link_libraries(${a_target} PRIVATE
                    ${HIP_LIB} ${HIPFORT_AMDGCN_LIB})

            endif()
        elseif (CMAKE_Fortran_COMPILER_ID STREQUAL "Cray")
            target_compile_options(${a_target} PRIVATE "SHELL:-h noacc" "SHELL:-x acc")
            if (MFC_Fastmath)
                message(WARNING "--fastmath has no effect with the CCE")
            endif()
        endif()

        if (CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC" OR CMAKE_Fortran_COMPILER_ID STREQUAL "PGI")
            find_package(CUDAToolkit REQUIRED)
            if (TARGET CUDA::nvToolsExt) # CUDA <= 12.8
                target_link_libraries(${a_target} PRIVATE CUDA::nvToolsExt)
            else() # CUDA >= 12.9
                # -cudalib=nvtx3 lets the NVHPC driver link its NVTX wrapper, whose name changes between releases.
                # Only nvfortran understands the flag, so it must drive the link.
                target_link_options(${a_target} PRIVATE "-cudalib=nvtx3")
                set_target_properties(${a_target} PROPERTIES LINKER_LANGUAGE Fortran)
            endif()
        endif()
    endforeach()

    install(TARGETS ${ARGS_TARGET} RUNTIME DESTINATION bin)
endfunction()
