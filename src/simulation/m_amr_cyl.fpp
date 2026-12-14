!>
!!@file
!!@brief Contains module m_amr_cyl

#:include 'macros.fpp'

!> @brief Cylindrical AMR state, set in m_amr and read by the AMR modules and the azimuthal filter. Kept out of m_global_parameters
!! so that modules not using it import no extra symbols (the NVHPC 25.5 -mp=gpu hlscrub segfault in gpuParallelization.md).
module m_amr_cyl

    use m_precision_select

    implicit none

    !> 2D axisymmetric AMR (amr_cyl = amr with cyl_coord): the y-beg BC code of the axis (BC_REFLECTIVE or BC_AXIS; 0 when y_cb(-1)
    !! /= 0, an annulus), whether this rank's coarse subdomain holds the axis, and amr_cyl_g(j) = y_cc/dy of global level-0 row j
    !! (ghost rows mirrored at the axis). A level-1 child's volume r*dr is proportional to amr_cyl_g + its offset in parent widths,
    !! which sets the restriction, prolongation and fine x-face reflux weights on every level (f_amr_cyl_g; m_amr_exchange,
    !! m_amr_transfer, m_amr_ghost, m_amr_registers).
    logical :: amr_cyl = .false., amr_axis_rank = .false.
    integer :: amr_axis_bc = 0
    !> 3D cylindrical AMR (amr_cyl3 = amr_cyl with p > 0): every block spans the whole azimuth, so the periodic theta seam and the
    !! theta+pi axis partner lie inside it. A fine frame's global radial row of its row 0 (amr_cyl_j0) and level ratio (amr_cyl_rl)
    !! place its rings for the azimuthal filter (s_apply_fourier_filter_block); 0 and 1 on level 0.
    logical               :: amr_cyl3 = .false.
    integer               :: amr_cyl_j0 = 0, amr_cyl_rl = 1
    real(wp), allocatable :: amr_cyl_g(:), amr_cyl_h(:)  !< and amr_cyl_h(j) = its dy
    $:GPU_DECLARE(create='[amr_cyl, amr_cyl_g, amr_cyl_h]')
end module m_amr_cyl
