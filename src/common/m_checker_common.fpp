!>
!!@file
!!@brief Contains module m_checker_common

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief Shared input validation checks for grid dimensions and the fixed-bound limits (amdflang, Intel GPUs)
module m_checker_common

    use m_global_parameters
    use m_mpi_proxy
    use m_helper_basic
    use m_helper

    implicit none

    private; public :: s_check_inputs_common

contains

    !> Checks compatibility of parameters in the input file. Used by all three stages
    impure subroutine s_check_inputs_common(check_total_cells, n_global)

        logical, intent(in)         :: check_total_cells
        integer(kind=8), intent(in) :: n_global

        if (check_total_cells) call s_check_total_cells(n_global)
        #:if FIXED_BOUNDS
            call s_check_fixed_bounds
        #:endif

    end subroutine s_check_inputs_common

    !> Verify that the total number of grid cells meets the minimum required by the number of dimensions and MPI ranks.
    impure subroutine s_check_total_cells(n_global)

        character(len=18)           :: numStr  !< for int to string conversion
        integer(kind=8)             :: min_cells
        integer(kind=8), intent(in) :: n_global

        min_cells = int(2, kind=8)**int(min(1, m) + min(1, n) + min(1, p), kind=8)*int(num_procs, kind=8)
        call s_int_to_str(2**(min(1, m) + min(1, n) + min(1, p))*num_procs, numStr)

        @:PROHIBIT(n_global < min_cells, &
                   & "Total number of cells must be at least (2^[number of dimensions])*num_procs, " // "which is currently " &
                   & // trim(numStr))

    end subroutine s_check_total_cells

    !> Check that parameters fit the fixed array bounds (FIXED_BOUNDS: amdflang, Intel GPU) when case optimization is disabled.
    impure subroutine s_check_fixed_bounds

        #:if not MFC_CASE_OPTIMIZATION
            @:PROHIBIT(num_fluids > 3, "num_fluids <= 3 on this compiler when Case optimization is off")
            @:PROHIBIT((bubbles_euler .or. bubbles_lagrange) .and. nb > 3, "nb <= 3 on this compiler when Case optimization is off")
            ! HLLC's star states and the CBC L vectors have no other bound.
            @:PROHIBIT(sys_size > ${AMD_SYS_SIZE_MAX}$, &
                       & "sys_size <= ${AMD_SYS_SIZE_MAX}$ on this compiler when Case optimization is off")
        #:endif

    end subroutine s_check_fixed_bounds

end module m_checker_common
