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
    use m_helper, only: f_num_cloud_particles
    use m_box, only: f_equal_splits

    implicit none

    private
    public :: f_load_balance_on, s_balance_rank_cuts, s_save_rank_cuts, s_record_step_time, f_steps_slowed, s_move_rank_cuts, &
        & f_cuts_path, fastest_step

    integer, parameter  :: min_width = 10            !< Fewest cells between two cuts
    real(dp), parameter :: particle_cost = 6.6_dp    !< Cost of a particle in units of a cell's (3D, four-way, MI300A)
    real(dp), parameter :: face_cost = 18._dp        !< Cost of a cell on a face with another rank, in the same units
    real(dp), parameter :: min_gain = 0.95_dp        !< Keep the equal split unless the busiest rank's load falls below this share
    integer, parameter  :: chunk_size = 16777216     !< Bytes of the particle file read at once
    real(wp), parameter :: slowdown_limit = 1.25_wp  !< Look for new cuts when the step time is this many times fastest_step
    real(dp), parameter :: recut_gain = 0.9_dp       !< Move the cuts only if the busiest rank's load falls below this share
    integer, parameter  :: n_recent = 50             !< Number of recent steps whose median is the step time

    type cuts_info
        integer, allocatable :: at(:)  !< First cell of each rank, then the number of cells
    end type cuts_info

    integer, allocatable :: cells(:,:)                      !< Cells of the particles in this rank's share of the particles
    integer              :: n_share                         !< Number of those particles
    real(wp)             :: recent_steps(n_recent) = 0._wp  !< Wall times of the last steps
    integer              :: n_steps = 0                     !< Steps recorded since the start of the run
    real(wp)             :: fastest_step = huge(1._wp)      !< Fastest step time since the cuts were placed

contains

    !> Whether the rank cuts follow the Lagrangian particles
    pure logical function f_load_balance_on()

        f_load_balance_on = particles_lagrange .and. particle_params%load_balance .and. num_procs > 1

    end function f_load_balance_on

    !> Choose the cuts along x, y and z from the particles the run starts with. They stay unallocated if the equal split is as good.
    impure subroutine s_balance_rank_cuts(cuts_x, cuts_y, cuts_z)

        integer, allocatable, dimension(:), intent(out) :: cuts_x, cuts_y, cuts_z
        type(cuts_info)                                 :: cuts(3), best(3)
        integer                                         :: n_cells(3), n_ranks(3), d
        real(dp)                                        :: best_load, equal_load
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
        call s_search_cuts(n_cells, best, best_load, improved)
        if (.not. improved) return

        cuts_x = best(1)%at
        cuts_y = best(2)%at
        cuts_z = best(3)%at
        if (proc_rank == 0) then
            print '(A,I0,A,I0,A,I0,A,F6.2,A)', ' Rank cuts follow the particles: ', size(cuts_x) - 1, 'x', size(cuts_y) - 1, 'x', &
                & size(cuts_z) - 1, ' ranks, estimated load on the busiest ', best_load/equal_load, ' of the equal split'
        end if
#endif

    end subroutine s_balance_rank_cuts

    !> Store the wall time of the step that just ended
    impure subroutine s_record_step_time()

        recent_steps(mod(n_steps, n_recent) + 1) = wall_time
        n_steps = n_steps + 1
        if (n_steps >= n_recent) fastest_step = min(fastest_step, f_median_step())

    end subroutine s_record_step_time

    !> Median wall time of the last steps, so a few slow steps do not count as a slowdown
    pure real(wp) function f_median_step() result(median)
        real(wp) :: sorted(n_recent), held
        integer  :: i, j

        sorted = recent_steps
        do i = 2, n_recent
            held = sorted(i)
            j = i - 1
            do while (j >= 1)
                if (sorted(j) <= held) exit
                sorted(j + 1) = sorted(j)
                j = j - 1
            end do
            sorted(j + 1) = held
        end do
        median = 0.5_wp*(sorted(n_recent/2) + sorted(n_recent/2 + 1))

    end function f_median_step

    !> Whether steps have become slow enough since the cuts were placed to look for new ones. The launcher sets MFC_RECUT=1 if it
    !! restarts a run that stops to move its cuts.
    impure logical function f_steps_slowed() result(slowed)

        character(len=8) :: recut_env
        integer          :: ierr

        slowed = .false.
#ifdef MFC_MPI
        if (.not. f_load_balance_on()) return
        if (proc_rank == 0) then
            call get_environment_variable('MFC_RECUT', recut_env)
            slowed = recut_env == '1' .and. n_steps >= n_recent .and. f_median_step() > slowdown_limit*fastest_step
        end if
        call MPI_BCAST(slowed, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
#endif

    end function f_steps_slowed

    !> Choose new cuts from the cells of this rank's particles at save save_count. If they lower the busiest load enough, write them
    !! for the restart and the input line that restarts from this save in recut_save.dat.
    impure subroutine s_move_rank_cuts(particle_cells, save_count, moved)

        integer, intent(in)  :: particle_cells(:,:), save_count
        logical, intent(out) :: moved
        type(cuts_info)      :: cuts(3), best(3)
        real(dp)             :: load, best_load
        integer              :: iunit

        moved = .false.
#ifdef MFC_MPI
        cells = particle_cells
        n_share = size(cells, 2)
        call s_gather_rank_cuts(cuts)
        load = f_busiest_load(cuts)
        best_load = recut_gain*load
        call s_search_cuts([m_glb, n_glb, p_glb] + 1, best, best_load, moved)
        if (proc_rank /= 0) return

        print '(A,F6.2,A)', ' Steps take ', f_median_step()/fastest_step, ' times the fastest since the last rank cuts'
        if (.not. moved) then
            print '(A)', ' No better rank cuts found, the run goes on'
            return
        end if
        print '(A,I0,A,I0,A,I0,A,F6.2,A,I0)', ' New rank cuts: ', size(best(1)%at) - 1, 'x', size(best(2)%at) - 1, 'x', &
            & size(best(3)%at) - 1, ' ranks, estimated load on the busiest ', best_load/load, &
            & ' of now. Stopping to restart from save ', save_count
        call s_write_rank_cuts('rank_cuts_new_', save_count, best, .false.)
        open (newunit=iunit, file=trim(case_dir) // '/recut_save.dat', status='replace', action='write')
        write (iunit, '(A,I0)') trim(merge('n_start     ', 't_step_start', cfl_dt)) // ' = ', save_count
        close (iunit)
#endif

    end subroutine s_move_rank_cuts

    !> Write restart_data/rank_cuts_<save_count>.dat, the cuts this run uses and its fastest step, for a restart, and delete new
    !! cuts an earlier run left for this save
    impure subroutine s_save_rank_cuts(save_count)

        integer, intent(in) :: save_count
        type(cuts_info)     :: cuts(3)
        integer             :: iunit, ios

#ifdef MFC_MPI
        if (.not. f_load_balance_on()) return
        call s_gather_rank_cuts(cuts)
        if (proc_rank /= 0) return
        call s_write_rank_cuts('rank_cuts_', save_count, cuts, fastest_step < huge(1._wp))
        open (newunit=iunit, file=f_cuts_path('rank_cuts_new_', save_count), status='old', iostat=ios)
        if (ios == 0) close (iunit, status='delete')
#endif

    end subroutine s_save_rank_cuts

    !> Path of restart_data/<prefix><save_count>.dat
    impure function f_cuts_path(prefix, save_count) result(path)

        character(len=*), intent(in)  :: prefix
        integer, intent(in)           :: save_count
        character(len=:), allocatable :: path
        character(len=12)             :: digits

        write (digits, '(I0)') save_count
        path = trim(case_dir) // '/restart_data' // trim(mpiiofs) // prefix // trim(digits) // '.dat'

    end function f_cuts_path

#ifdef MFC_MPI
    !> Cuts this run uses
    impure subroutine s_gather_rank_cuts(cuts)

        type(cuts_info), intent(out)          :: cuts(3)
        integer                               :: n_ranks(3), first_cell(3), i, ierr
        integer, dimension(3,0:num_procs - 1) :: first_cells

        first_cell = 0
        first_cell(1:num_dims) = start_idx
        call MPI_ALLGATHER(first_cell, 3, MPI_INTEGER, first_cells, 3, MPI_INTEGER, MPI_COMM_WORLD, ierr)

        n_ranks = 1
        if (num_procs > 1) then
            n_ranks(1:2) = [num_procs_x, num_procs_y]
            if (num_dims == 3) n_ranks(3) = num_procs_z
        end if

        ! Ranks are numbered with z fastest, then y, then x
        cuts(1)%at = [(first_cells(1, i*n_ranks(2)*n_ranks(3)), i=0, n_ranks(1) - 1), m_glb + 1]
        cuts(2)%at = [(first_cells(2, i*n_ranks(3)), i=0, n_ranks(2) - 1), n_glb + 1]
        cuts(3)%at = [(first_cells(3, i), i=0, n_ranks(3) - 1), p_glb + 1]

    end subroutine s_gather_rank_cuts

    !> Write restart_data/<prefix><save_count>.dat for s_read_rank_cuts: the rank counts, the cuts along x, y and z, and the fastest
    !! step if with_step
    impure subroutine s_write_rank_cuts(prefix, save_count, cuts, with_step)

        character(len=*), intent(in) :: prefix
        integer, intent(in)          :: save_count
        type(cuts_info), intent(in)  :: cuts(3)
        logical, intent(in)          :: with_step
        integer                      :: iunit, d

        open (newunit=iunit, file=f_cuts_path(prefix, save_count), status='replace', action='write')
        write (iunit, '(*(I0,1X))') (size(cuts(d)%at) - 1, d=1, 3)
        do d = 1, 3
            write (iunit, '(*(I0,1X))') cuts(d)%at
        end do
        if (with_step) write (iunit, '(ES12.5)') fastest_step
        close (iunit)

    end subroutine s_write_rank_cuts

    !> Try every number of ranks along x, y and z and return the cuts whose busiest load is smallest, if it is below best_load.
    !! Frees the particle cells.
    impure subroutine s_search_cuts(n_cells, found, best_load, improved)

        integer, intent(in)          :: n_cells(3)
        type(cuts_info), intent(out) :: found(3)
        real(dp), intent(inout)      :: best_load
        logical, intent(out)         :: improved
        type(cuts_info)              :: cuts(3), first(3)
        integer                      :: n_ranks(3), px, py, d, sweep
        real(dp)                     :: load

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
                        if (sweep == 0) first(d)%at = cuts(d)%at
                    end do
                    if (sweep == 0) cuts = first
                    load = f_busiest_load(cuts)
                    if (load < best_load) then
                        best_load = load
                        improved = .true.
                        found = cuts
                    end if
                end do
            end do
        end do
        deallocate (cells)

    end subroutine s_search_cuts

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

    !> Store the cells of this rank's share of the starting particles: the EL clouds pre_process wrote, else the input file
    impure subroutine s_read_particle_cells(n_cells)

        integer, intent(in)   :: n_cells(3)
        real(wp), allocatable :: edges(:,:)

        allocate (edges(0:maxval(n_cells),3), cells(3, max(1, particle_params%nParticles_glb/num_procs)))
        #:for D, X in [(1, 'x'), (2, 'y'), (3, 'z')]
            if (num_dims >= ${D}$) call s_read_cell_edges('${X}$_cb.dat', edges(0:n_cells(${D}$),${D}$))
        #:endfor

        ! Clouds replace the input file
        n_share = 0
        if (f_num_cloud_particles(PARTICLE_TYPE_EL_PARTICLE) > 0) then
            call s_read_cloud_cells(edges, n_cells)
        else
            call s_read_input_cells(edges, n_cells)
        end if

    end subroutine s_read_particle_cells

    !> Read this rank's share of restart_data/el_particles_0.dat, by records, and store the cells of the particles in it
    impure subroutine s_read_cloud_cells(edges, n_cells)

        real(wp), intent(in)                 :: edges(0:,:)
        integer, intent(in)                  :: n_cells(3)
        character(len=path_len + 2*name_len) :: file_loc
        real(wp)                             :: vals(num_lag_particle_input_vars)
        integer(8)                           :: n_cloud, record, record_bytes
        integer                              :: iunit, ios

        n_cloud = f_num_cloud_particles(PARTICLE_TYPE_EL_PARTICLE)
        record_bytes = storage_size(vals)/8*size(vals)

        file_loc = trim(case_dir) // '/restart_data/el_particles_0.dat'
        open (newunit=iunit, file=trim(file_loc), form='unformatted', access='stream', status='old', action='read', iostat=ios)
        if (ios /= 0) call s_mpi_abort('Cannot open the EL particle cloud state file ' // trim(file_loc) // '. Run pre_process.')

        ! Equal share of the records
        do record = n_cloud*proc_rank/num_procs, n_cloud*(proc_rank + 1)/num_procs - 1
            read (iunit, pos=1 + record*record_bytes, iostat=ios) vals
            if (ios /= 0) call s_mpi_abort('EL particle cloud state file ' // trim(file_loc) // ' is shorter than the cloud ' &
                & // 'particle count. Rerun pre_process.')
            call s_store_particle_cell(edges, n_cells, vals(1:3))
        end do
        close (iunit)

    end subroutine s_read_cloud_cells

    !> Read this rank's share of the particle input file, by bytes, and store the cells of the particles in it
    impure subroutine s_read_input_cells(edges, n_cells)

        real(wp), intent(in)                   :: edges(0:,:)
        integer, intent(in)                    :: n_cells(3)
        character(len=chunk_size), allocatable :: chunk
        integer(MPI_OFFSET_KIND)               :: file_size, share_end, pos
        integer                                :: ifile, ierr, n_read, first, length, ios
        integer, dimension(MPI_STATUS_SIZE)    :: status
        real(wp)                               :: coords(3)

        call MPI_FILE_OPEN(MPI_COMM_WORLD, trim(particle_params%input_path), MPI_MODE_RDONLY, MPI_INFO_NULL, ifile, ierr)
        call s_check_mpi_file_open(ierr, particle_params%input_path)
        call MPI_FILE_GET_SIZE(ifile, file_size, ierr)
        pos = file_size/num_procs*proc_rank
        share_end = file_size/num_procs*(proc_rank + 1)
        if (proc_rank == num_procs - 1) share_end = file_size

        allocate (chunk)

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
                if (ios == 0) call s_store_particle_cell(edges, n_cells, coords)
            end do
            if (first == 1) call s_mpi_abort('A line of ' // trim(particle_params%input_path) // ' is too long')
            pos = pos + first - 1
        end do
        call MPI_FILE_CLOSE(ifile, ierr)

    end subroutine s_read_input_cells

    !> Append the cell of a particle at coords to cells, unless it is outside the domain
    subroutine s_store_particle_cell(edges, n_cells, coords)

        real(wp), intent(in) :: edges(0:,:), coords(3)
        integer, intent(in)  :: n_cells(3)
        integer, allocatable :: grown(:,:)
        integer              :: d, cell(3)

        cell = 0
        do d = 1, num_dims
            cell(d) = f_find_cell(edges(0:n_cells(d),d), coords(d))
        end do
        if (any(cell < 0)) return

        ! Grow cells when full
        if (n_share == size(cells, 2)) then
            allocate (grown(3, n_share + n_share/4 + 1024))
            grown(:,1:n_share) = cells
            call move_alloc(grown, cells)
        end if
        n_share = n_share + 1
        cells(:,n_share) = cell

    end subroutine s_store_particle_cell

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
