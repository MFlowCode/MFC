!>
!!@file
!!@brief Contains module m_amr_rk_update

#:include 'macros.fpp'

!> @brief The batched fine RK stage update. Its own module: NVHPC 25.5 -mp (fort2 signal 11) crashes on these kernels inside
!! m_amr_advance, at -march=sapphirerapids and, case-optimized, at cascadelake.
module m_amr_rk_update

    use m_derived_types  ! scalar_field
    use m_global_parameters
    use m_amr_state, only: amr_cons_st, amr_stor_st, amr_bat_loc, amr_rhs_pb, amr_rhs_mv

    implicit none

    private
    public :: s_amr_fine_rk_update_batch

contains

    !> Device RK stage update over the batch: q = (c1*q + c2*q_stor + c3*dt_in*rhs)/c4 (compute in wp, store stp), reading each
    !! member's rhs at its slab offset; the pb/mv columns (non-polytropic QBMM) take amr_rhs_pb/amr_rhs_mv. Keep in lockstep with
    !! the non-IGR rk_coef form in s_tvd_rk (m_time_steppers).
    impure subroutine s_amr_fine_rk_update_batch(nbat, q_rhs, c1, c2, c3, c4, dt_in)

        integer, intent(in)                                 :: nbat
        type(scalar_field), dimension(sys_size), intent(in) :: q_rhs
        real(wp), intent(in)                                :: c1, c2, c3, c4, dt_in
        integer                                             :: ibm, i, fi, fj, fk, fm, fn, fp, loc

        fm = amr_bat_ext(1); fn = amr_bat_ext(2); fp = amr_bat_ext(3)
        $:GPU_PARALLEL_LOOP(collapse=5, private='[loc]', copyin='[nbat, fm, fn, fp]')
        do ibm = 1, nbat
            do i = 1, sys_size
                do fk = 0, fp
                    do fj = 0, fn
                        do fi = 0, fm
                            ! padding
                            if (fi > amr_bat_mext(1, ibm) .or. fj > amr_bat_mext(2, ibm) .or. fk > amr_bat_mext(3, ibm)) cycle
                            loc = amr_bat_loc(ibm)
                            amr_cons_st(fi, fj, fk, i, loc) = (c1*real(amr_cons_st(fi, fj, fk, i, loc), &
                                        & wp) + c2*real(amr_stor_st(fi, fj, fk, i, loc), &
                                        & wp) + c3*dt_in*real(q_rhs(i)%sf(fi + amr_bat_off(1, ibm), fj + amr_bat_off(2, ibm), &
                                        & fk + amr_bat_off(3, ibm)), wp))/c4
                        end do
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        if (amr_npb > 0) call s_amr_fine_rk_update_pbmv(nbat, c1, c2, c3, c4, dt_in)

    end subroutine s_amr_fine_rk_update_batch

    !> The same update for the QBMM pb/mv columns (its own procedure: NVHPC 25.5 -mp crashes on both kernels in one)
    impure subroutine s_amr_fine_rk_update_pbmv(nbat, c1, c2, c3, c4, dt_in)

        integer, intent(in)  :: nbat
        real(wp), intent(in) :: c1, c2, c3, c4, dt_in
        integer              :: ibm, fi, fj, fk, fm, fn, fp, loc, ib, q, ip, im, o1, o2, o3

        fm = amr_bat_ext(1); fn = amr_bat_ext(2); fp = amr_bat_ext(3)
        ! store column of pb(q, ib): sys_size + (ib - 1)*nnode + q; mv's follow nnode*nb columns later
        $:GPU_PARALLEL_LOOP(collapse=4, private='[loc, o1, o2, o3, ip, im, ib, q]', copyin='[nbat, fm, fn, fp]')
        do ibm = 1, nbat
            do fk = 0, fp
                do fj = 0, fn
                    do fi = 0, fm
                        if (fi > amr_bat_mext(1, ibm) .or. fj > amr_bat_mext(2, ibm) .or. fk > amr_bat_mext(3, ibm)) cycle
                        loc = amr_bat_loc(ibm)
                        o1 = fi + amr_bat_off(1, ibm); o2 = fj + amr_bat_off(2, ibm); o3 = fk + amr_bat_off(3, ibm)
                        $:GPU_LOOP(parallelism='[seq]')
                        do ib = 1, nb
                            $:GPU_LOOP(parallelism='[seq]')
                            do q = 1, nnode
                                ip = sys_size + (ib - 1)*nnode + q; im = ip + nnode*nb
                                amr_cons_st(fi, fj, fk, ip, loc) = (c1*real(amr_cons_st(fi, fj, fk, ip, loc), &
                                            & wp) + c2*real(amr_stor_st(fi, fj, fk, ip, loc), wp) + c3*dt_in*amr_rhs_pb(o1, o2, &
                                            & o3, q, ib))/c4
                                amr_cons_st(fi, fj, fk, im, loc) = (c1*real(amr_cons_st(fi, fj, fk, im, loc), &
                                            & wp) + c2*real(amr_stor_st(fi, fj, fk, im, loc), wp) + c3*dt_in*amr_rhs_mv(o1, o2, &
                                            & o3, q, ib))/c4
                            end do
                        end do
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_amr_fine_rk_update_pbmv

end module m_amr_rk_update
