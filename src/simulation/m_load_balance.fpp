!>
!! @file
!! @brief Contains module m_load_balance

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief Places the cuts between ranks so that each one gets a similar number of Lagrangian particles and cells
module m_load_balance

#ifdef MFC_MPI
    use mpi
#endif
    use m_derived_types
    use m_global_parameters
    use m_mpi_common
    use m_box, only: f_equal_splits

    implicit none

    private
    public :: s_balance_rank_cuts

    integer, parameter  :: min_width = 10          !< Fewest cells between two cuts
    real(dp), parameter :: particle_cost = 6.6_dp  !< Cost of a particle in units of a cell's (3D, four-way, MI300A)
    real(dp), parameter :: face_cost = 18._dp      !< Cost of a cell on a face with another rank, in the same units
    real(dp), parameter :: min_gain = 0.95_dp      !< Keep the equal split unless the busiest rank's load falls below this share
    integer, parameter  :: chunk_size = 16777216   !< Bytes of the particle file read at once

    type cuts_info
        integer, allocatable :: at(:)  !< First cell of each rank, then the number of cells
    end type cuts_info

    integer, allocatable :: cells(:,:)  !< Cells of the particles in this rank's share of the file
    integer              :: n_share     !< Number of those particles

contains

    !> Choose the cuts along x, y and z from the particles in the input file. They stay unallocated if the equal split is as good.
    impure subroutine s_balance_rank_cuts(cuts_x, cuts_y, cuts_z)

        integer, allocatable, dimension(:), intent(out) :: cuts_x, cuts_y, cuts_z
        type(cuts_info)                                 :: cuts(3), best(3)
        integer                                         :: n_cells(3), n_ranks(3), px, py, d, sweep
        real(dp)                                        :: load, best_load, equal_load
        logical                                         :: improved
        integer                                         :: ierr

#ifdef MFC_MPI
        n_cells = [m_glb, n_glb, p_glb] + 1
        call s_choose_rank_grid(ierr)
        if (ierr == -1) return
        n_ranks = [num_procs_x, num_procs_y, 1]
        if (num_dims == 3) n_ranks(3) = num_procs_z
        call s_read_particle_cells(n_cells)
        do d = 1, 3
            cuts(d)%at = f_equal_splits(n_cells(d), n_ranks(d))
        end do
        equal_load = f_busiest_load(cuts)
        best_load = min_gain*equal_load
        improved = .false.

        do px = 1, num_procs
            if (mod(num_procs, px) /= 0) cycle
            do py = 1, num_procs/px
                if (mod(num_procs/px, py) /= 0) cycle
                n_ranks = [px, py, num_procs/(px*py)]
                if (any(n_ranks > 1 .and. n_cells < min_width*n_ranks)) cycle

                ! Each direction is first cut on its own, then again for the blocks the other two make
                do sweep = 0, 3
                    do d = 1, 3
                        if (sweep == 0) then
                            cuts(1)%at = [0, n_cells(1)]
                            cuts(2)%at = [0, n_cells(2)]
                            cuts(3)%at = [0, n_cells(3)]
                        end if
                        call s_cut_direction(cuts, d, n_ranks(d))
                        if (sweep == 0) best(d)%at = cuts(d)%at
                    end do
                    if (sweep == 0) cuts = best
                    load = f_busiest_load(cuts)
                    if (load < best_load) then
                        best_load = load
                        improved = .true.
                        cuts_x = cuts(1)%at
                        cuts_y = cuts(2)%at
                        cuts_z = cuts(3)%at
                    end if
                end do
            end do
        end do
        deallocate (cells)

        if (proc_rank == 0 .and. improved) then
            print '(A,I0,A,I0,A,I0,A,F6.2,A)', ' Rank cuts follow the particles: ', size(cuts_x) - 1, 'x', size(cuts_y) - 1, 'x', &
                & size(cuts_z) - 1, ' ranks, estimated load on the busiest ', best_load/equal_load, ' of the equal split'
        end if
#endif

    end subroutine s_balance_rank_cuts

#ifdef MFC_MPI
    !> Load between two cuts along direction d, as running sums over its cells, for each block of the other two directions
    impure subroutine s_sum_loads(cuts, d, loads)

        type(cuts_info), intent(in)                        :: cuts(3)
        integer, intent(in)                                :: d
        real(dp), allocatable, dimension(:,:), intent(out) :: loads
        integer(8), allocatable                            :: counts(:,:)
        integer, allocatable                               :: block_e(:), block_f(:)
        integer                                            :: e, f, n_line, n_e, n_f, i, b, ierr
        real(dp)                                           :: area

        e = mod(d, 3) + 1
        f = mod(d + 1, 3) + 1
        n_line = cuts(d)%at(ubound(cuts(d)%at, 1))
        call s_list_blocks(cuts(e)%at, block_e, n_e)
        call s_list_blocks(cuts(f)%at, block_f, n_f)

        allocate (counts(0:n_line,0:n_e*n_f - 1), loads(0:n_line,0:n_e*n_f - 1))
        counts = 0
        do i = 1, n_share
            b = block_e(cells(e, i)) + n_e*block_f(cells(f, i))
            counts(cells(d, i) + 1, b) = counts(cells(d, i) + 1, b) + 1
        end do
        call MPI_ALLREDUCE(MPI_IN_PLACE, counts, size(counts), MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, ierr)

        do b = 0, n_e*n_f - 1
            area = real(count(block_e == mod(b, n_e)), dp)*real(count(block_f == b/n_e), dp)
            loads(0, b) = 0._dp
            do i = 1, n_line
                loads(i, b) = loads(i - 1, b) + area + particle_cost*real(counts(i, b), dp)
            end do
        end do

    end subroutine s_sum_loads

    !> Block number, from 0, of every cell between the cuts at
    subroutine s_list_blocks(at, blocks, n_blocks)

        integer, allocatable, intent(in)  :: at(:)
        integer, allocatable, intent(out) :: blocks(:)
        integer, intent(out)              :: n_blocks
        integer                           :: lb, b

        lb = lbound(at, 1)
        n_blocks = size(at) - 1
        allocate (blocks(0:at(lb + n_blocks) - 1))
        do b = 0, n_blocks - 1
            blocks(at(lb + b):at(lb + b + 1) - 1) = b
        end do

    end subroutine s_list_blocks

    !> Place n_parts - 1 cuts along d that make the busiest block's load smallest, the cuts of the other directions being fixed
    impure subroutine s_cut_direction(cuts, d, n_parts)

        type(cuts_info), intent(inout) :: cuts(3)
        integer, intent(in)            :: d, n_parts
        real(dp), allocatable          :: loads(:,:)
        integer, allocatable           :: trial(:)
        integer                        :: n_line, iter
        real(dp)                       :: lo, hi, limit
        logical                        :: fits

        call s_sum_loads(cuts, d, loads)
        n_line = ubound(loads, 1)
        allocate (trial(0:n_parts))
        lo = 0._dp
        hi = maxval(loads(n_line,:))
        do iter = 0, 30
            limit = merge(hi, 0.5_dp*(lo + hi), iter == 0)
            call s_fill_blocks(loads, limit, trial, fits)
            if (fits) then
                hi = limit
                cuts(d)%at = trial
            else
                lo = limit
            end if
        end do

    end subroutine s_cut_direction

    !> Fill the blocks one after another up to the load limit; fits is false if cells are left over
    pure subroutine s_fill_blocks(loads, limit, trial, fits)

        real(dp), intent(in) :: loads(0:,0:), limit
        integer, intent(out) :: trial(0:)
        logical, intent(out) :: fits
        integer              :: n_line, n_parts, k, b, lo, hi, mid, last

        n_line = ubound(loads, 1)
        n_parts = ubound(trial, 1)
        trial(0) = 0
        fits = .true.
        do k = 1, n_parts
            last = n_line - min_width*(n_parts - k)
            do b = 0, ubound(loads, 2)
                lo = trial(k - 1)
                hi = last + 1
                do while (hi - lo > 1)
                    mid = (lo + hi)/2
                    if (loads(mid, b) - loads(trial(k - 1), b) <= limit) then
                        lo = mid
                    else
                        hi = mid
                    end if
                end do
                last = lo
            end do
            trial(k) = last
            if (n_parts > 1 .and. last - trial(k - 1) < min_width) then
                fits = .false.
                return
            end if
        end do
        fits = trial(n_parts) == n_line

    end subroutine s_fill_blocks

    !> Load of the busiest block, counting its faces with other ranks and half the cost of a particle for each copy a neighbor holds
    impure real(dp) function f_busiest_load(cuts) result(busiest)
        type(cuts_info), intent(in) :: cuts(3)
        real(dp), allocatable       :: loads(:,:)
        integer                     :: n_ranks(3), coords(3), width(3), n_faces(3), b, k, d
        logical                     :: periodic(3)
        real(dp)                    :: n_cells_block, load

        call s_sum_loads(cuts, 1, loads)
        periodic = [bc_x%beg, bc_y%beg, bc_z%beg] == BC_PERIODIC
        do d = 1, 3
            n_ranks(d) = size(cuts(d)%at) - 1
        end do

        busiest = 0._dp
        do b = 0, ubound(loads, 2)
            do k = 0, n_ranks(1) - 1
                coords = [k, mod(b, n_ranks(2)), b/n_ranks(2)]
                do d = 1, 3
                    associate (at => cuts(d)%at, first => lbound(cuts(d)%at, 1) + coords(d))
                        width(d) = at(first + 1) - at(first)
                    end associate
                    n_faces(d) = 0
                    if (n_ranks(d) > 1) n_faces(d) = count([coords(d) > 0 .or. periodic(d), &
                        & coords(d) < n_ranks(d) - 1 .or. periodic(d)])
                end do
                n_cells_block = product(real(width, dp))
                associate (at => cuts(1)%at, first => lbound(cuts(1)%at, 1) + k)
                    load = loads(at(first + 1), b) - loads(at(first), b)
                end associate
                load = load + (load - n_cells_block)*sum(1._dp/width, &
                               & n_ranks > 1) + face_cost*n_cells_block*sum(n_faces/real(width, dp))
                busiest = max(busiest, load)
            end do
        end do

    end function f_busiest_load

    !> Read this rank's share of the particle file, by bytes, and store the cells of the particles in it
    impure subroutine s_read_particle_cells(n_cells)

        integer, intent(in)                    :: n_cells(3)
        real(wp), allocatable                  :: edges(:,:)
        character(len=chunk_size), allocatable :: chunk
        integer, allocatable                   :: grown(:,:)
        integer(MPI_OFFSET_KIND)               :: file_size, share_end, pos
        integer                                :: ifile, ierr, d, n_read, first, length, ios, cell(3)
        integer, dimension(MPI_STATUS_SIZE)    :: status
        real(wp)                               :: coords(3)

        allocate (edges(0:maxval(n_cells),3))
        #:for D, X in [(1, 'x'), (2, 'y'), (3, 'z')]
            if (num_dims >= ${D}$) call s_read_cell_edges('${X}$_cb.dat', edges(0:n_cells(${D}$),${D}$))
        #:endfor

        call MPI_FILE_OPEN(MPI_COMM_WORLD, trim(particle_params%input_path), MPI_MODE_RDONLY, MPI_INFO_NULL, ifile, ierr)
        call s_check_mpi_file_open(ierr, particle_params%input_path)
        call MPI_FILE_GET_SIZE(ifile, file_size, ierr)
        pos = file_size/num_procs*proc_rank
        share_end = file_size/num_procs*(proc_rank + 1)
        if (proc_rank == num_procs - 1) share_end = file_size

        allocate (chunk, cells(3, max(1, particle_params%nParticles_glb/num_procs)))
        n_share = 0

        ! A line belongs to the rank whose share holds its first byte
        if (proc_rank > 0) then
            pos = pos - 1
            call MPI_FILE_READ_AT(ifile, pos, chunk, int(min(int(chunk_size, MPI_OFFSET_KIND), file_size - pos)), MPI_CHARACTER, &
                                  & status, ierr)
            pos = pos + max(1, index(chunk, new_line('a')))
        end if

        do while (pos < share_end)
            n_read = int(min(int(chunk_size, MPI_OFFSET_KIND), file_size - pos))
            call MPI_FILE_READ_AT(ifile, pos, chunk, n_read, MPI_CHARACTER, status, ierr)
            first = 1
            do while (first <= n_read .and. pos + first - 1 < share_end)
                length = index(chunk(first:n_read), new_line('a')) - 1
                if (length < 0) then
                    if (pos + n_read < file_size) exit
                    length = n_read - first + 1
                end if
                read (chunk(first:first + length - 1), *, iostat=ios) coords
                first = first + length + 1
                if (ios /= 0) cycle

                cell = 0
                do d = 1, num_dims
                    cell(d) = f_find_cell(edges(0:n_cells(d),d), coords(d))
                end do
                if (any(cell < 0)) cycle
                if (n_share == size(cells, 2)) then
                    allocate (grown(3, n_share + n_share/4 + 1024))
                    grown(:,1:n_share) = cells
                    call move_alloc(grown, cells)
                end if
                n_share = n_share + 1
                cells(:,n_share) = cell
            end do
            if (first == 1) call s_mpi_abort('A line of ' // trim(particle_params%input_path) // ' is too long')
            pos = pos + first - 1
        end do
        call MPI_FILE_CLOSE(ifile, ierr)

    end subroutine s_read_particle_cells

    !> Read the cell boundaries of one direction written by pre_process
    impure subroutine s_read_cell_edges(file_name, edges)

        character(len=*), intent(in)         :: file_name
        real(wp), intent(out)                :: edges(:)
        character(len=path_len + 2*name_len) :: file_loc
        integer                              :: ifile, ierr
        integer, dimension(MPI_STATUS_SIZE)  :: status

        file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // file_name
        call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
        call s_check_mpi_file_open(ierr, file_loc)
        call MPI_FILE_READ_ALL(ifile, edges, size(edges), mpi_p, status, ierr)
        call MPI_FILE_CLOSE(ifile, ierr)

    end subroutine s_read_cell_edges

    !> Cell, from 0, that holds x, or -1 if x is outside the domain
    pure integer function f_find_cell(edges, x) result(cell)

        real(wp), intent(in) :: edges(0:), x
        integer              :: hi, mid

        cell = -1
        if (.not. (x >= edges(0) .and. x < edges(ubound(edges, 1)))) return
        cell = 0
        hi = ubound(edges, 1)
        do while (hi - cell > 1)
            mid = (cell + hi)/2
            if (x >= edges(mid)) then
                cell = mid
            else
                hi = mid
            end if
        end do

    end function f_find_cell
#endif
end module m_load_balance
