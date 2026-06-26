!
! cchaps_surge_stats.F90
!
! Yearly storm surge statistics with a Ron's high-pass filter applied to the surge before computing the statistics.
!
! Pipeline per (node, year):
!   1. surge(t) = zos(t) - tide(t)
!   2. LP(t)    = rolling_median( surge[t-HW : t+HW-1] )  (W = 360 h)
!   3. HP(t)    = surge(t) - LP(t)                  (meteorological surge)
!
! Statistics are computed on HP, NOT on surge.
!
! The LP signal removes the slow seasonal / interannual background variability that is not actually weather-driven, 
! isolating the meteorological component.
! Yearly files distributed across MPI ranks, use as many ntasks as files
!
! Output files: stats_<basename_of_input>.nc
!   surge_mean / surge_std / surge_p995 / surge_max of the HP (high-pass filtered) surge
!
! Usage:
!   mpirun -n 20 ./cchaps_surge_stats tidal_magnitudes.nc zos*.nc
!   mpirun -n 20 ./cchaps_surge_stats tidal_magnitudes.nc --file-list zos_list.txt
!

program cchaps_surge_stats
    use netcdf
    use mpi
    implicit none

    ! MPI 
    integer :: mpi_rank, mpi_size, mpi_ierr
    integer :: nfiles_local

    integer, parameter :: dp      = kind(1.0d0)
    real(dp), parameter :: pi     = 3.141592653589793d0
    real(dp), parameter :: twopi  = 2.0d0 * pi
    real(dp), parameter :: deg2rad = pi / 180.0d0

    integer,  parameter :: chunk_size = 5000
    real(dp), parameter :: HIST_LO = -5.0d0
    real(dp), parameter :: HIST_HI = 12.0d0
    real(dp), parameter :: HIST_DW = 0.01d0
    integer,  parameter :: NHIST   = 1700

    ! Filter parameters 
    ! 720 hours = 30 days at hourly resolution
    integer,  parameter :: FILTER_W      = 720
    integer,  parameter :: FILTER_HW     = FILTER_W / 2
    integer,  parameter :: FILTER_MIN_OK = FILTER_W / 4   ! min valid pts in window

    ! Constituent data 
    integer :: ncon
    character(len=4), allocatable :: con_names(:)
    integer,          allocatable :: con_doodson(:,:)
    real(4),          allocatable :: amplitude(:,:)   ! (ncon, nnodes)
    real(4),          allocatable :: phase(:,:)       ! (ncon, nnodes) degrees
    real(4),          allocatable :: mean_wl(:)
    real(4)                       :: amp_fill

    real(dp), allocatable :: Acos_chunk(:,:), Asin_chunk(:,:)  ! (chunk, ncon)

    integer :: nnodes
    real(4), allocatable :: x_coord(:), y_coord(:)

    character(len=512) :: tidal_file
    character(len=512), allocatable :: zos_files(:)
    integer :: nzos_files

    real(dp), allocatable :: pcos(:,:), psin(:,:)   ! (ncon, ntime)
    integer :: ntime_max

    ! Per-chunk accumulators 
    integer(8), allocatable :: n_obs(:)
    real(dp),   allocatable :: wl_mean(:), wl_M2(:)
    real(4),    allocatable :: surge_max(:)
    integer(4), allocatable :: hist(:,:)             ! (NHIST, chunk_size)

    ! Working arrays 
    integer(2), allocatable :: zos_raw(:,:)          ! (chunk_size, ntime)
    real(dp),   allocatable :: f_t(:,:), u_t(:,:), V0_t(:,:)

    ! full surge time series for the chunk (needed by filter) 
    real(4),    allocatable :: surge_chunk(:,:)      ! (chunk_size, ntime)
    integer(1), allocatable :: surge_valid(:,:)      ! 0 = fill, 1 = valid
    integer,    allocatable :: filter_hist(:)        ! (NHIST), reused per node

    ! Output arrays 
    real(4), allocatable :: out_mean(:), out_std(:), out_p995(:), out_max(:)
    integer, allocatable :: out_nobs(:)

    integer :: ncid_out, o_node_dimid
    integer :: o_mean_varid, o_std_varid, o_p995_varid
    integer :: o_max_varid,  o_nobs_varid
    integer :: o_x_varid,    o_y_varid

    real(dp) :: sf, ao
    integer(2) :: fvs

    integer :: ifile, i, n, k, itime, ibin, varid, dimid
    integer :: chunk_start, chunk_end, this_chunk
    integer :: ntime
    integer :: base_yr, base_mo, base_dy, base_hr, base_mn
    real(dp) :: base_sc, jd_base, time_to_days, jd_t, theta_k
    real(dp) :: tide_val, zos_v
    integer(8) :: running_obs
    real :: t_file, t0, t1
    real(4), parameter :: fill_real = 9.96921e36
    character(len=256) :: time_units
    character(len=64)  :: cname
    real(dp), allocatable :: time_sec(:)
    integer :: ncid_zos, zos_varid, time_varid, time_dimid
    character(len=512) :: out_file

    real(dp), parameter :: M2_REF = 0.9154d0
    real(dp), parameter :: O1_REF = 0.3800d0
    real(dp), parameter :: Mf_REF = 0.1565d0
    real(dp), parameter :: Mm_REF = 0.5021d0

    !----------------
    !  Initialise MPI
    !----------------
    call MPI_Init(mpi_ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, mpi_ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, mpi_size, mpi_ierr)

    !--------------------
    !  Parse command line
    !--------------------
    call parse_command_line(tidal_file, zos_files, nzos_files)

    if (mpi_rank == 0) then
        write(*,'(A,I0)')   'MPI ranks    : ', mpi_size
        write(*,'(A,A)')    'Tidal file   : ', trim(tidal_file)
        write(*,'(A,I0)')   'zos files    : ', nzos_files
        write(*,'(A,I0,A)') 'Filter window: ', FILTER_W, ' hours (centred)'
    end if

    !------------------------------
    !  Read tidal constituents file
    !------------------------------
    block
        integer :: ncid_tidal
        call check(nf90_open(trim(tidal_file), NF90_NOWRITE, ncid_tidal))
        call check(nf90_inq_dimid(ncid_tidal, 'nSCHISM_hgrid_node', dimid))
        call check(nf90_inquire_dimension(ncid_tidal, dimid, len=nnodes))
        call check(nf90_inq_dimid(ncid_tidal, 'constituent', dimid))
        call check(nf90_inquire_dimension(ncid_tidal, dimid, len=ncon))

        allocate(con_names(ncon), con_doodson(6, ncon))
        allocate(amplitude(ncon, nnodes), phase(ncon, nnodes))
        allocate(mean_wl(nnodes), x_coord(nnodes), y_coord(nnodes))

        call check(nf90_inq_varid(ncid_tidal, 'constituent_name', varid))
        do k = 1, ncon
            call check(nf90_get_var(ncid_tidal, varid, cname, start=[1,k], count=[4,1]))
            con_names(k) = cname(1:4)
        end do
        call build_doodson_table(con_names, ncon, con_doodson)

        block
            real(4), allocatable :: tmp_amp(:,:), tmp_pha(:,:)
            allocate(tmp_amp(nnodes, ncon), tmp_pha(nnodes, ncon))
            call check(nf90_inq_varid(ncid_tidal, 'amplitude', varid))
            call check(nf90_get_var(ncid_tidal, varid, tmp_amp))
            if (nf90_get_att(ncid_tidal, varid, '_FillValue', amp_fill) /= NF90_NOERR) amp_fill = 9.96921e36
            call check(nf90_inq_varid(ncid_tidal, 'phase', varid))
            call check(nf90_get_var(ncid_tidal, varid, tmp_pha))
            do k = 1, ncon
                do n = 1, nnodes
                    amplitude(k, n) = tmp_amp(n, k)
                    phase(k, n)     = tmp_pha(n, k)
                end do
            end do
            deallocate(tmp_amp, tmp_pha)
        end block

        call check(nf90_inq_varid(ncid_tidal, 'mean_water_level', varid))
        call check(nf90_get_var(ncid_tidal, varid, mean_wl))
        call check(nf90_inq_varid(ncid_tidal, 'SCHISM_hgrid_node_x', varid))
        call check(nf90_get_var(ncid_tidal, varid, x_coord))
        call check(nf90_inq_varid(ncid_tidal, 'SCHISM_hgrid_node_y', varid))
        call check(nf90_get_var(ncid_tidal, varid, y_coord))

        call check(nf90_close(ncid_tidal))
    end block

    if (mpi_rank == 0) write(*,'(A,I0,A,I0)') 'nnodes = ', nnodes, '   ncon = ', ncon

    !--------------------------
    !  Scan files for ntime_max
    !--------------------------
    ntime_max = 0
    do ifile = 1, nzos_files
        call check(nf90_open(trim(zos_files(ifile)), NF90_NOWRITE, ncid_zos))
        call check(nf90_inq_dimid(ncid_zos, 'time', time_dimid))
        call check(nf90_inquire_dimension(ncid_zos, time_dimid, len=ntime))
        ntime_max = max(ntime_max, ntime)
        call check(nf90_close(ncid_zos))
    end do

    if (ntime_max < FILTER_W + 1) then
        if (mpi_rank == 0) write(*,'(A,I0,A,I0)') 'ERROR: file too short for filter window. ', &
            'ntime_max=', ntime_max, ' < FILTER_W+1=', FILTER_W+1
        call MPI_Abort(MPI_COMM_WORLD, 1, mpi_ierr)
    end if

    !------------------------
    !  Allocate working space
    !------------------------
    allocate(out_mean(nnodes), out_std(nnodes), out_p995(nnodes))
    allocate(out_max(nnodes), out_nobs(nnodes))

    allocate(n_obs(chunk_size), wl_mean(chunk_size), wl_M2(chunk_size))
    allocate(surge_max(chunk_size))
    allocate(hist(NHIST, chunk_size))
    allocate(Acos_chunk(chunk_size, ncon), Asin_chunk(chunk_size, ncon))

    allocate(zos_raw(chunk_size, ntime_max))
    allocate(f_t(ncon, ntime_max), u_t(ncon, ntime_max), V0_t(ncon, ntime_max))
    allocate(pcos(ncon, ntime_max), psin(ncon, ntime_max))
    allocate(time_sec(ntime_max))

    ! surge_chunk and filter_hist for the rolling median
    allocate(surge_chunk(chunk_size, ntime_max))
    allocate(surge_valid(chunk_size, ntime_max))
    allocate(filter_hist(NHIST))

    if (mpi_rank == 0) write(*,'(A,F6.0,A)') 'Approx memory per rank: ', &
        real(chunk_size, dp) * real(ntime_max, dp) * (2.0d0 + 4.0d0 + 1.0d0) / 1.0d6, ' MB'

    call cpu_time(t0)
    nfiles_local = 0


    !  Main loop: OUTER = files (distributed across MPI ranks), INNER = chunks
    do ifile = 1, nzos_files

        ! Round-robin file distribution across ranks 
        if (mod(ifile - 1, mpi_size) /= mpi_rank) cycle
        nfiles_local = nfiles_local + 1

        call cpu_time(t_file)
        write(*,'(/,A,I0,A,A)') '[rank ', mpi_rank, '] Processing: ', trim(zos_files(ifile))

        out_mean = fill_real;  out_std  = fill_real
        out_p995 = fill_real;  out_max  = fill_real
        out_nobs = 0

        call check(nf90_open(trim(zos_files(ifile)), NF90_NOWRITE, ncid_zos))
        call check(nf90_inq_dimid(ncid_zos, 'time', time_dimid))
        call check(nf90_inquire_dimension(ncid_zos, time_dimid, len=ntime))
        call check(nf90_inq_varid(ncid_zos, 'time', time_varid))
        call check(nf90_inq_varid(ncid_zos, 'zos',  zos_varid))

        call check(nf90_get_att(ncid_zos, zos_varid, 'scale_factor', sf))
        if (nf90_get_att(ncid_zos, zos_varid, 'add_offset', ao) /= NF90_NOERR) ao = 0.0d0
        block
            integer(2) :: fill_s
            if (nf90_get_att(ncid_zos, zos_varid, '_FillValue', fill_s) /= NF90_NOERR) fill_s = -32767_2
            fvs = fill_s
        end block

        call check(nf90_get_var(ncid_zos, time_varid, time_sec(1:ntime)))
        call check(nf90_get_att(ncid_zos, time_varid, 'units', time_units))
        call parse_time_units(time_units, base_yr, base_mo, base_dy, base_hr, base_mn, base_sc)
        time_to_days = time_units_to_days(time_units)
        jd_base = julian_day(base_yr, base_mo, base_dy, base_hr, base_mn, base_sc)

        if (ntime < FILTER_W + 1) then
            write(*,'(A,I0,A,I0)') '[rank ', mpi_rank, ']   SKIP (ntime too short for filter): ', ntime
            call check(nf90_close(ncid_zos))
            cycle
        end if

        ! Nodal factors (once per file) 
        do itime = 1, ntime
            jd_t = jd_base + time_sec(itime) * time_to_days
            call compute_nodal_factors_local(jd_t, con_names, con_doodson, ncon, f_t(:,itime), u_t(:,itime), V0_t(:,itime))
        end do
        do itime = 1, ntime
            do k = 1, ncon
                theta_k        = V0_t(k, itime) + u_t(k, itime)
                pcos(k, itime) = f_t(k, itime) * cos(theta_k)
                psin(k, itime) = f_t(k, itime) * sin(theta_k)
            end do
        end do

        ! Chunk loop 
        chunk_start = 1
        do while (chunk_start <= nnodes)
            chunk_end  = min(chunk_start + chunk_size - 1, nnodes)
            this_chunk = chunk_end - chunk_start + 1

            n_obs(1:this_chunk)     = 0_8
            wl_mean(1:this_chunk)   = 0.0d0
            wl_M2(1:this_chunk)     = 0.0d0
            surge_max(1:this_chunk) = -1.0e30
            hist(:, 1:this_chunk)   = 0

            ! Precompute Acos/Asin for this chunk
            do k = 1, ncon
                do n = 1, this_chunk
                    if (amplitude(k, chunk_start+n-1) >= 0.9*amp_fill) then
                        Acos_chunk(n,k) = 0.0d0
                        Asin_chunk(n,k) = 0.0d0
                    else
                        Acos_chunk(n,k) = real(amplitude(k,chunk_start+n-1),dp) * cos(real(phase(k,chunk_start+n-1),dp) * deg2rad)
                        Asin_chunk(n,k) = real(amplitude(k,chunk_start+n-1),dp) * sin(real(phase(k,chunk_start+n-1),dp) * deg2rad)
                    end if
                end do
            end do

            ! Read packed zos for this chunk from current file
            call check(nf90_get_var(ncid_zos, zos_varid, &
                                    zos_raw(1:this_chunk, 1:ntime), &
                                    start=[chunk_start, 1], &
                                    count=[this_chunk,   ntime]))


            !  PASS 1: compute and store full surge time series for every node in this chunk
            do itime = 1, ntime
                do n = 1, this_chunk
                    if (zos_raw(n, itime) == fvs) then
                        surge_chunk(n, itime) = 0.0
                        surge_valid(n, itime) = 0_1
                    else
                        zos_v = real(zos_raw(n, itime), dp) * sf + ao
                        tide_val = real(mean_wl(chunk_start + n - 1), dp)
                        do k = 1, ncon
                            tide_val = tide_val &
                                     + pcos(k, itime) * Acos_chunk(n, k) &
                                     + psin(k, itime) * Asin_chunk(n, k)
                        end do
                        surge_chunk(n, itime) = real(zos_v - tide_val, 4)
                        surge_valid(n, itime) = 1_1
                    end if
                end do
            end do


            !  PASS 2: per node, compute HP, accumulate stats on HP.
            do n = 1, this_chunk
                call sliding_median_stats( &
                    surge_chunk(n, 1:ntime), surge_valid(n, 1:ntime), ntime, &
                    filter_hist,                                              &
                    n_obs(n), wl_mean(n), wl_M2(n),                           &
                    surge_max(n), hist(:, n))
            end do

            ! Finalise statistics for this chunk
            do n = 1, this_chunk
                i = chunk_start + n - 1
                out_nobs(i) = int(min(n_obs(n), int(huge(out_nobs(1)), 8)))
                if (n_obs(n) < 2_8) cycle

                out_mean(i) = real(wl_mean(n), 4)
                out_std(i)  = real(sqrt(wl_M2(n) / real(n_obs(n)-1_8, dp)), 4)
                out_max(i)  = surge_max(n)

                block
                    integer(8) :: cum, target_cnt
                    integer    :: b
                    target_cnt = nint(0.995d0 * real(n_obs(n), dp), 8)
                    cum = 0_8
                    out_p995(i) = real(HIST_HI, 4)
                    do b = 1, NHIST
                        cum = cum + int(hist(b, n), 8)
                        if (cum >= target_cnt) then
                            out_p995(i) = real(HIST_LO + (real(b,dp) - 0.5d0)*HIST_DW, 4)
                            exit
                        end if
                    end do
                end block
            end do

            if (mod(chunk_start-1, 10*chunk_size) == 0 .or. chunk_end == nnodes) then
                call cpu_time(t1)
                running_obs = sum(n_obs(1:this_chunk))
                write(*,'(A,I0,A,I8,A,I8,A,I12,A,F7.1,A)') &
                    '[rank ', mpi_rank, ']   nodes ', chunk_start, ' - ', chunk_end, &
                    '   obs=', running_obs, '   elapsed=', t1-t_file, ' s'
            end if

            chunk_start = chunk_end + 1
        end do   ! chunk

        call check(nf90_close(ncid_zos))

        ! Write output for this file 
        out_file = stats_name(trim(zos_files(ifile)))
        write(*,'(A,I0,A,A)') '[rank ', mpi_rank, ']   -> ', trim(out_file)

        call check(nf90_create(trim(out_file), NF90_NETCDF4, ncid_out))
        call check(nf90_def_dim(ncid_out, 'nSCHISM_hgrid_node', nnodes, o_node_dimid))

        call def_var_1d(ncid_out, 'surge_mean', NF90_FLOAT, o_node_dimid, o_mean_varid, &
            'Mean HP-filtered storm surge', 'metre')
        call def_var_1d(ncid_out, 'surge_std',  NF90_FLOAT, o_node_dimid, o_std_varid, &
            'Standard deviation of HP-filtered storm surge', 'metre')
        call def_var_1d(ncid_out, 'surge_p995', NF90_FLOAT, o_node_dimid, o_p995_varid, &
            '99.5th percentile of HP-filtered storm surge (histogram, 0.01 m bins)', 'metre')
        call def_var_1d(ncid_out, 'surge_max',  NF90_FLOAT, o_node_dimid, o_max_varid, &
            'Maximum HP-filtered storm surge', 'metre')

        call check(nf90_def_var(ncid_out, 'n_valid_obs', NF90_INT, [o_node_dimid], o_nobs_varid))
        call check(nf90_put_att(ncid_out, o_nobs_varid, 'long_name', &
            'Number of valid (non-fill, non-edge) time steps used'))

        call check(nf90_def_var(ncid_out, 'SCHISM_hgrid_node_x', NF90_FLOAT, &
            [o_node_dimid], o_x_varid))
        call check(nf90_put_att(ncid_out, o_x_varid, 'units', 'degrees_east'))
        call check(nf90_put_att(ncid_out, o_x_varid, 'standard_name', 'longitude'))
        call check(nf90_def_var(ncid_out, 'SCHISM_hgrid_node_y', NF90_FLOAT, [o_node_dimid], o_y_varid))
        call check(nf90_put_att(ncid_out, o_y_varid, 'units', 'degrees_north'))
        call check(nf90_put_att(ncid_out, o_y_varid, 'standard_name', 'latitude'))

        call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'source', &
            'cchaps_surge_stats_yearly_filt.f90 - yearly HP-filtered surge statistics'))
        call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'tidal_file', trim(tidal_file)))
        call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'zos_file', trim(zos_files(ifile))))
        call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'filter_type', &
            'Rolling median high-pass filter (centred, sliding window)'))
        call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'filter_window_hours', FILTER_W))
        call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'filter_min_valid', FILTER_MIN_OK))
        call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'hist_lo_m', real(HIST_LO)))
        call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'hist_hi_m', real(HIST_HI)))
        call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'hist_bin_m', real(HIST_DW)))
        call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'pipeline', &
            'surge = zos - tide; LP = rolling_median(surge, W); HP = surge - LP; stats are of HP'))

        call check(nf90_enddef(ncid_out))

        call check(nf90_put_var(ncid_out, o_mean_varid, out_mean))
        call check(nf90_put_var(ncid_out, o_std_varid,  out_std))
        call check(nf90_put_var(ncid_out, o_p995_varid, out_p995))
        call check(nf90_put_var(ncid_out, o_max_varid,  out_max))
        call check(nf90_put_var(ncid_out, o_nobs_varid, out_nobs))
        call check(nf90_put_var(ncid_out, o_x_varid,    x_coord))
        call check(nf90_put_var(ncid_out, o_y_varid,    y_coord))
        call check(nf90_close(ncid_out))

        call cpu_time(t1)
        write(*,'(A,I0,A,A,A,F7.1,A)') '[rank ', mpi_rank, '] Done: ', trim(out_file), &
            '   (', t1-t_file, ' s)'

    end do   ! ifile

    call cpu_time(t1)
    write(*,'(A,I0,A,I0,A,F8.1,A)') '[rank ', mpi_rank, '] processed ', nfiles_local, &
        ' file(s), CPU time = ', t1-t0, ' s'

    !--------------
    !  Finalise MPI
    !--------------
    call MPI_Barrier(MPI_COMM_WORLD, mpi_ierr)
    if (mpi_rank == 0) write(*,'(/,A)') 'All ranks finished.'
    call MPI_Finalize(mpi_ierr)

contains

    !-------------------------------------
    ! Sliding-window rolling median + HP stats accumulation.
    !
    ! For each centre time step t in [HW+1, nt-HW], the window covers [t-HW, t+HW-1] 
    ! (W = 2*HW values centred on t, matching the Python convention res[j-n/2 : j+n/2]) 
    ! HP(t) = surge(t) - median.
    !
    !-------------------------------------
    subroutine sliding_median_stats(surge, valid, nt, fhist, &
                                    no, wmean, wM2, smax, ohist)
        real(4),    intent(in)    :: surge(nt)
        integer(1), intent(in)    :: valid(nt)
        integer,    intent(in)    :: nt
        integer,    intent(inout) :: fhist(NHIST)
        integer(8), intent(inout) :: no
        real(dp),   intent(inout) :: wmean, wM2
        real(4),    intent(inout) :: smax
        integer(4), intent(inout) :: ohist(NHIST)

        integer  :: t, ibin, n_in_win, target_half, cum_at_med, median_bin
        integer  :: old_bin, new_bin
        real(dp) :: median_val, hp_val, da, da2

        if (nt < FILTER_W + 1) return

        !  Initialise window: indices 1..FILTER_W 
        fhist = 0
        n_in_win = 0
        do t = 1, FILTER_W
            if (valid(t) == 1_1) then
                ibin = int((real(surge(t), dp) - HIST_LO) / HIST_DW) + 1
                ibin = max(1, min(NHIST, ibin))
                fhist(ibin) = fhist(ibin) + 1
                n_in_win = n_in_win + 1
            end if
        end do

        !  Find initial median bin from full walk 
        median_bin = 0
        cum_at_med = 0
        if (n_in_win >= FILTER_MIN_OK) then
            target_half = (n_in_win + 1) / 2
            do ibin = 1, NHIST
                cum_at_med = cum_at_med + fhist(ibin)
                if (cum_at_med >= target_half) then
                    median_bin = ibin
                    exit
                end if
            end do
        end if

        !  Process first centre: t = FILTER_HW + 1 
        t = FILTER_HW + 1
        if (valid(t) == 1_1 .and. median_bin > 0) then
            median_val = HIST_LO + (real(median_bin, dp) - 0.5d0) * HIST_DW
            hp_val = real(surge(t), dp) - median_val
            no = no + 1_8
            da  = hp_val - wmean
            wmean = wmean + da / real(no, dp)
            da2 = hp_val - wmean
            wM2 = wM2 + da * da2
            if (real(hp_val, 4) > smax) smax = real(hp_val, 4)
            ibin = int((hp_val - HIST_LO) / HIST_DW) + 1
            ibin = max(1, min(NHIST, ibin))
            ohist(ibin) = ohist(ibin) + 1
        end if

        !  Slide window: new centre = t = HW+2 .. nt-HW 
        ! At new centre t, window is [t-HW, t+HW-1]:
        !   leaving  : index t - HW - 1   (was in old window, not new)
        !   entering : index t + HW - 1   (in new window, was not in old)
        do t = FILTER_HW + 2, nt - FILTER_HW

            ! remove value at index (t - HW - 1) 
            if (valid(t - FILTER_HW - 1) == 1_1) then
                old_bin = int((real(surge(t - FILTER_HW - 1), dp) - HIST_LO) / HIST_DW) + 1
                old_bin = max(1, min(NHIST, old_bin))
                fhist(old_bin) = fhist(old_bin) - 1
                n_in_win = n_in_win - 1
                if (median_bin > 0 .and. old_bin <= median_bin) cum_at_med = cum_at_med - 1
            end if

            ! add value at index (t + HW - 1) 
            if (valid(t + FILTER_HW - 1) == 1_1) then
                new_bin = int((real(surge(t + FILTER_HW - 1), dp) - HIST_LO) / HIST_DW) + 1
                new_bin = max(1, min(NHIST, new_bin))
                fhist(new_bin) = fhist(new_bin) + 1
                n_in_win = n_in_win + 1
                if (median_bin > 0 .and. new_bin <= median_bin) cum_at_med = cum_at_med + 1
            end if

            ! update median position 
            if (n_in_win >= FILTER_MIN_OK) then
                target_half = (n_in_win + 1) / 2

                if (median_bin == 0) then
                    ! Re-initialise: full walk from bin 1
                    cum_at_med = 0
                    do ibin = 1, NHIST
                        cum_at_med = cum_at_med + fhist(ibin)
                        if (cum_at_med >= target_half) then
                            median_bin = ibin
                            exit
                        end if
                    end do
                else
                    ! Walk forward if median is now too low
                    do while (median_bin < NHIST .and. cum_at_med < target_half)
                        median_bin = median_bin + 1
                        cum_at_med = cum_at_med + fhist(median_bin)
                    end do
                    ! Walk backward if median is now too high
                    do while (median_bin > 1)
                        if (cum_at_med - fhist(median_bin) < target_half) exit
                        cum_at_med = cum_at_med - fhist(median_bin)
                        median_bin = median_bin - 1
                    end do
                end if
            else
                median_bin = 0
            end if

            ! compute HP and update stats 
            if (valid(t) == 1_1 .and. median_bin > 0) then
                median_val = HIST_LO + (real(median_bin, dp) - 0.5d0) * HIST_DW
                hp_val = real(surge(t), dp) - median_val
                no = no + 1_8
                da  = hp_val - wmean
                wmean = wmean + da / real(no, dp)
                da2 = hp_val - wmean
                wM2 = wM2 + da * da2
                if (real(hp_val, 4) > smax) smax = real(hp_val, 4)
                ibin = int((hp_val - HIST_LO) / HIST_DW) + 1
                ibin = max(1, min(NHIST, ibin))
                ohist(ibin) = ohist(ibin) + 1
            end if
        end do

    end subroutine sliding_median_stats

    !-------------------------------------
    subroutine compute_nodal_factors_local(jd, names, doodson, nc, f, u, V0)
        real(dp),         intent(in)  :: jd
        character(len=4), intent(in)  :: names(nc)
        integer,          intent(in)  :: doodson(6, nc)
        integer,          intent(in)  :: nc
        real(dp),         intent(out) :: f(nc), u(nc), V0(nc)

        real(dp) :: s, h, p_a, Np, pp
        real(dp) :: II, xi, nu, nu_prime, nu_sec
        real(dp) :: sinI, cosI2, sin2I, sinIsq
        real(dp) :: f_M2, u_M2, f_O1, u_O1, f_K1, u_K1, f_K2, u_K2
        real(dp) :: f_Mf, u_Mf, f_Mm, tau, ut_hours
        real(dp) :: T, cN, sN, N_r, cosI
        real(dp), parameter :: omega_deg = 23.4458d0
        real(dp), parameter :: i_lun_deg = 5.14540d0
        real(dp), save :: c_omega, s_omega, c_ilun, s_ilun
        logical,  save :: init = .false.
        integer :: k_

        if (.not. init) then
            c_omega = cos(omega_deg*deg2rad); s_omega = sin(omega_deg*deg2rad)
            c_ilun  = cos(i_lun_deg*deg2rad); s_ilun  = sin(i_lun_deg*deg2rad)
            init = .true.
        end if

        T   = (jd - 2451545.0d0) / 36525.0d0
        s   = modulo(218.3164477d0   + 481267.88123421d0*T - 0.0015786d0*T*T, 360.0d0)
        h   = modulo(280.46645683d0  +  36000.76982779d0*T + 0.0003032d0*T*T, 360.0d0)
        p_a = modulo( 83.35324312d0  +   4069.01337087d0*T - 0.01032d0*T*T,   360.0d0)
        Np  = modulo(-(125.04452222d0 - 1934.13626197d0*T + 0.0020708d0*T*T), 360.0d0)
        pp  = modulo(282.93736680d0  +      1.71953575d0*T + 0.000453d0*T*T,  360.0d0)

        N_r = -Np * deg2rad
        cN = cos(N_r); sN = sin(N_r)
        cosI  = c_ilun*c_omega - s_ilun*s_omega*cN
        II    = acos(cosI)
        sinI  = sin(II); sin2I = sin(2.0d0*II); sinIsq = sinI*sinI
        cosI2 = sqrt(0.5d0*(1.0d0 + cosI))

        nu  = atan2(s_ilun*sN, c_ilun*s_omega + s_ilun*c_omega*cN)
        xi  = N_r - atan2(s_omega*sN, c_omega*s_ilun + s_omega*c_ilun*cN)
        xi  = atan2(sin(xi), cos(xi))
        nu_prime = atan2(sin2I*sin(nu), sin2I*cos(nu) + 0.3347d0)
        nu_sec   = 0.5d0*atan2(sinIsq*sin(2.0d0*nu), sinIsq*cos(2.0d0*nu) + 0.0727d0)

        f_M2 = (cosI2*cosI2)*(cosI2*cosI2) / M2_REF;  u_M2 = 2.0d0*(xi-nu)
        f_O1 = sinI*cosI2*cosI2 / O1_REF;              u_O1 = 2.0d0*xi - nu
        f_K1 = sqrt(0.8965d0*sin2I*sin2I + 0.6001d0*sin2I*cos(nu) + 0.1006d0)
        u_K1 = -nu_prime
        f_K2 = sqrt(19.0444d0*sinIsq*sinIsq + 2.7702d0*sinIsq*cos(2.0d0*nu) + 0.0981d0)
        u_K2 = -2.0d0*nu_sec
        f_Mf = sinIsq / Mf_REF;  u_Mf = -2.0d0*xi
        f_Mm = (2.0d0/3.0d0 - sinIsq) / Mm_REF

        ut_hours = 24.0d0 * modulo(jd + 0.5d0, 1.0d0)
        tau = 15.0d0*ut_hours - s + h

        do k_ = 1, nc
            select case (trim(adjustl(names(k_))))
            case ('M2','N2','2N2'); f(k_)=f_M2; u(k_)=u_M2
            case ('S2','P1','S1'); f(k_)=1.0d0; u(k_)=0.0d0
            case ('K2');           f(k_)=f_K2;  u(k_)=u_K2
            case ('K1');           f(k_)=f_K1;  u(k_)=u_K1
            case ('O1','Q1');      f(k_)=f_O1;  u(k_)=u_O1
            case ('M4','MN4');     f(k_)=f_M2*f_M2; u(k_)=2.0d0*u_M2
            case ('MS4');          f(k_)=f_M2;  u(k_)=u_M2
            case ('Mf');           f(k_)=f_Mf;  u(k_)=u_Mf
            case ('Mm');           f(k_)=f_Mm;  u(k_)=0.0d0
            case default;          f(k_)=1.0d0; u(k_)=0.0d0
            end select
            u(k_) = atan2(sin(u(k_)), cos(u(k_)))
            V0(k_) = modulo(( real(doodson(1,k_),dp)*tau  &
                             + real(doodson(2,k_),dp)*s    &
                             + real(doodson(3,k_),dp)*h    &
                             + real(doodson(4,k_),dp)*p_a  &
                             + real(doodson(5,k_),dp)*Np   &
                             + real(doodson(6,k_),dp)*pp ) * deg2rad, twopi)
        end do
    end subroutine compute_nodal_factors_local

    !-------------------------------------
    subroutine build_doodson_table(names, n, doodson)
        character(len=4), intent(in)  :: names(n)
        integer,          intent(in)  :: n
        integer,          intent(out) :: doodson(6, n)
        integer :: k_
        do k_ = 1, n
            select case (trim(adjustl(names(k_))))
            case ('M2');  doodson(:,k_) = [ 2,  0,  0,  0, 0, 0]
            case ('S2');  doodson(:,k_) = [ 2,  2, -2,  0, 0, 0]
            case ('N2');  doodson(:,k_) = [ 2, -1,  0,  1, 0, 0]
            case ('K2');  doodson(:,k_) = [ 2,  2,  0,  0, 0, 0]
            case ('K1');  doodson(:,k_) = [ 1,  1,  0,  0, 0, 0]
            case ('O1');  doodson(:,k_) = [ 1, -1,  0,  0, 0, 0]
            case ('P1');  doodson(:,k_) = [ 1,  1, -2,  0, 0, 0]
            case ('Q1');  doodson(:,k_) = [ 1, -2,  0,  1, 0, 0]
            case ('M4');  doodson(:,k_) = [ 4,  0,  0,  0, 0, 0]
            case ('MS4'); doodson(:,k_) = [ 4,  2, -2,  0, 0, 0]
            case ('MN4'); doodson(:,k_) = [ 4, -1,  0,  1, 0, 0]
            case ('Mf');  doodson(:,k_) = [ 0,  2,  0,  0, 0, 0]
            case ('Mm');  doodson(:,k_) = [ 0,  1,  0, -1, 0, 0]
            case ('S1');  doodson(:,k_) = [ 1,  1, -1,  0, 0, 0]
            case ('2N2'); doodson(:,k_) = [ 2, -2,  0,  2, 0, 0]
            case default; doodson(:,k_) = 0
            end select
        end do
    end subroutine build_doodson_table

    !-------------------------------------
    function stats_name(zos_path) result(out)
        character(len=*),  intent(in) :: zos_path
        character(len=512) :: out
        integer :: slash_pos, len_p
        len_p     = len_trim(zos_path)
        slash_pos = 0
        do n = len_p, 1, -1
            if (zos_path(n:n) == '/' .or. zos_path(n:n) == '\') then
                slash_pos = n; exit
            end if
        end do
        out = 'stats_filt_' // zos_path(slash_pos+1:len_p)
    end function stats_name

    !-------------------------------------
    subroutine def_var_1d(ncid, vname, xtype, dimid, varid, long_name, units)
        integer,          intent(in)  :: ncid, xtype, dimid
        character(len=*), intent(in)  :: vname, long_name, units
        integer,          intent(out) :: varid
        call check(nf90_def_var(ncid, vname, xtype, [dimid], varid, &
                                deflate_level=2, shuffle=.true.))
        call check(nf90_put_att(ncid, varid, 'long_name', long_name))
        call check(nf90_put_att(ncid, varid, 'units',     units))
        call check(nf90_put_att(ncid, varid, '_FillValue', 9.96921e36))
    end subroutine def_var_1d

    !-------------------------------------
    subroutine parse_command_line(tidal_f, zos_f, nzos)
        character(len=512), intent(out) :: tidal_f
        character(len=512), allocatable, intent(out) :: zos_f(:)
        integer, intent(out) :: nzos
        integer :: argc, a
        character(len=512) :: arg2, list_file
        argc = command_argument_count()
        if (argc < 2) then
            write(*,'(A)') 'Usage:'
            write(*,'(A)') '  ./cchaps_surge_stats tidal.nc zos1.nc [zos2.nc ...]'
            write(*,'(A)') '  ./cchaps_surge_stats tidal.nc --file-list list.txt'
            stop 1
        end if
        call get_command_argument(1, tidal_f)
        call get_command_argument(2, arg2)
        if (trim(arg2) == '--file-list') then
            call get_command_argument(3, list_file)
            call read_file_list(trim(list_file), zos_f, nzos)
        else
            nzos = argc - 1
            allocate(zos_f(nzos))
            do a = 1, nzos
                call get_command_argument(a+1, zos_f(a))
            end do
        end if
    end subroutine parse_command_line

    !-------------------------------------
    subroutine read_file_list(list_file, files, nfiles_out)
        character(len=*), intent(in) :: list_file
        character(len=512), allocatable, intent(out) :: files(:)
        integer, intent(out) :: nfiles_out
        character(len=512) :: line
        integer :: unit, ios, cnt
        open(newunit=unit, file=list_file, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            write(*,'(A,A)') 'ERROR: cannot open ', trim(list_file); stop 1
        end if
        cnt = 0
        do; read(unit,'(A)',iostat=ios) line; if (ios/=0) exit
            line = adjustl(line)
            if (len_trim(line)>0 .and. line(1:1)/='#') cnt = cnt+1
        end do
        rewind(unit); allocate(files(cnt)); nfiles_out = 0
        do; read(unit,'(A)',iostat=ios) line; if (ios/=0) exit
            line = adjustl(line)
            if (len_trim(line)>0 .and. line(1:1)/='#') then
                nfiles_out = nfiles_out+1; files(nfiles_out) = trim(line)
            end if
        end do
        close(unit)
    end subroutine read_file_list

    !-------------------------------------
    subroutine parse_time_units(s, yr, mo, dy, hr, mn, sc)
        character(len=*), intent(in) :: s
        integer, intent(out) :: yr, mo, dy, hr, mn
        real(dp), intent(out) :: sc
        integer :: pos; character(len=128) :: ds
        pos = index(s,'since'); if (pos==0) stop 'ERROR: cannot parse time units'
        ds = adjustl(s(pos+5:))
        hr=0; mn=0; sc=0.0d0
        read(ds(1:4),'(I4)') yr; read(ds(6:7),'(I2)') mo; read(ds(9:10),'(I2)') dy
        if (len_trim(ds)>=19) then
            read(ds(12:13),'(I2)') hr; read(ds(15:16),'(I2)') mn
            read(ds(18:19),'(F2.0)') sc
        end if
    end subroutine parse_time_units

    !-------------------------------------
    pure function time_units_to_days(s) result(mult)
        character(len=*), intent(in) :: s; real(dp) :: mult
        if     (index(s,'seconds since')>0 .or. index(s,'second since')>0) then; mult=1.0d0/86400.0d0
        else if (index(s,'hours since')>0  .or. index(s,'hour since')>0)  then;  mult=1.0d0/24.0d0
        else if (index(s,'days since')>0   .or. index(s,'day since')>0)   then;  mult=1.0d0
        else;                                                                    mult=1.0d0/86400.0d0
        end if
    end function time_units_to_days

    !-------------------------------------
    pure function julian_day(yr, mo, dy, hr, mn, sc) result(jd)
        integer, intent(in) :: yr, mo, dy, hr, mn; real(dp), intent(in) :: sc; real(dp) :: jd
        integer :: y, m, a, b
        if (mo<=2) then; y=yr-1; m=mo+12; else; y=yr; m=mo; end if
        a=y/100; b=2-a+a/4
        jd = floor(365.25d0*(y+4716)) + floor(30.6001d0*(m+1)) &
           + real(dy,dp) + real(b,dp) - 1524.5d0 &
           + (real(hr,dp) + real(mn,dp)/60.0d0 + sc/3600.0d0)/24.0d0
    end function julian_day

    !-------------------------------------
    subroutine check(status)
        integer, intent(in) :: status
        integer :: ierr_mpi
        if (status /= NF90_NOERR) then
            write(*,'(A,I0,A,A)') '[rank ', mpi_rank, '] NetCDF error: ', &
                trim(nf90_strerror(status))
            call MPI_Abort(MPI_COMM_WORLD, 1, ierr_mpi)
        end if
    end subroutine check

end program cchaps_surge_stats
