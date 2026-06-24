!
! Least-squares harmonic analysis of tidal constituents from CCHaPS sea level (zos) output. 
!
! Model:
!   eta(t_i, x_j) = Z0(x_j) + sum_k f_k(t_i) H_k(x_j) cos(V_k(t_i) + u_k(t_i) - G_k(x_j))
!
! Run:
!   ./cchaps_tidal_analysis input_zos_*.nc output_amplitudes.nc
!   ./cchaps_tidal_analysis --file-list yearly_files.txt output_amplitudes.nc
!
! Notes:
!   * Exact closed-form Schureman (1958) nodal factors are used, built on the auxiliary angles I, xi, nu, nu', nu'' (subroutine schureman_aux)
!   * Amplitudes returned in metres, Greenwich phases in degrees.
!   * Constituent list is hard-coded in module tidal_constituents below. Edit con_names / con_omega / con_doodson to add or remove members, and add a matching case in compute_nodal_factors.
!

module tidal_constituents
    implicit none
    public

    integer, parameter :: dp      = kind(1.0d0)
    real(dp), parameter :: pi     = 3.141592653589793d0
    real(dp), parameter :: twopi  = 2.0d0 * pi
    real(dp), parameter :: deg2rad = pi / 180.0d0

    ! Constituents to fit
    integer, parameter :: ncon = 15

    character(len=4), parameter :: con_names(ncon) = [ character(len=4) :: &
        'M2  ', 'S2  ', 'N2  ', 'K2  ', &
        'K1  ', 'O1  ', 'P1  ', 'Q1  ', &
        'M4  ', 'MS4 ', 'MN4 ', &
        'Mf  ', 'Mm  ', 'S1  ', '2N2 ' ]

    ! Angular frequencies (rad / hour). Schureman (1958) Table 2
    real(dp), parameter :: con_omega(ncon) = [ &
        0.50586805d0,  &  ! M2   28.9841042 deg/hr
        0.52359878d0,  &  ! S2   30.0000000 deg/hr
        0.49636693d0,  &  ! N2   28.4397295 deg/hr
        0.52504924d0,  &  ! K2   30.0821373 deg/hr
        0.26251618d0,  &  ! K1   15.0410686 deg/hr
        0.24335150d0,  &  ! O1   13.9430356 deg/hr
        0.26107898d0,  &  ! P1   14.9589314 deg/hr
        0.23850432d0,  &  ! Q1   13.3986609 deg/hr
        1.01173610d0,  &  ! M4   = 2*M2
        1.02946683d0,  &  ! MS4  = M2 + S2
        1.00223498d0,  &  ! MN4  = M2 + N2
        0.01916208d0,  &  ! Mf    1.0980331 deg/hr  (lunar fortnightly)
        0.00950519d0,  &  ! Mm    0.5443747 deg/hr  (lunar monthly)
        0.26179939d0,  &  ! S1   15.0000000 deg/hr  (solar diurnal)
        0.48696885d0   ]  ! 2N2  27.8953548 deg/hr  (2nd lunar elliptic semidiurnal)

    ! Doodson multipliers (tau, s, h, p, N', pp) for V0 calculation.
    ! V0 = i1*tau + i2*s + i3*h + i4*p + i5*Np + i6*pp
    ! tau = 15*UT - s + h  (lunar mean time, degrees)
    integer, parameter :: con_doodson(6, ncon) = reshape([ &
        2, 0, 0, 0, 0, 0,  &  ! M2
        2, 2,-2, 0, 0, 0,  &  ! S2
        2,-1, 0, 1, 0, 0,  &  ! N2
        2, 2, 0, 0, 0, 0,  &  ! K2
        1, 1, 0, 0, 0, 0,  &  ! K1
        1,-1, 0, 0, 0, 0,  &  ! O1
        1, 1,-2, 0, 0, 0,  &  ! P1
        1,-2, 0, 1, 0, 0,  &  ! Q1
        4, 0, 0, 0, 0, 0,  &  ! M4
        4, 2,-2, 0, 0, 0,  &  ! MS4
        4,-1, 0, 1, 0, 0,  &  ! MN4
        0, 2, 0, 0, 0, 0,  &  ! Mf   V = 2s
        0, 1, 0,-1, 0, 0,  &  ! Mm   V = s - p
        1, 1,-1, 0, 0, 0,  &  ! S1   V = tau + s - h = 15*UT
        2,-2, 0, 2, 0, 0   &  ! 2N2  V = 2*tau - 2s + 2p
        ], [6, ncon])

contains

    !-------------------------------------------------------------------
    subroutine compute_astron(jd, s, h, p, Np, pp)
        ! Astronomical longitudes (degrees) at Julian Date jd.
        ! Np is Doodson's N', i.e. longitude of lunar ascending node
        ! Coefficients from Meeus / Schureman, J2000-referenced polynomials
        real(dp), intent(in)  :: jd
        real(dp), intent(out) :: s, h, p, Np, pp
        real(dp) :: T
        T = (jd - 2451545.0d0) / 36525.0d0      ! Julian centuries from J2000
        s  = 218.3164477d0 + 481267.88123421d0*T - 0.0015786d0*T*T
        h  = 280.46645683d0 + 36000.76982779d0*T + 0.0003032d0*T*T
        p  =  83.35324312d0 +  4069.01337087d0*T - 0.01032d0*T*T
        Np = -(125.04452222d0 - 1934.13626197d0*T + 0.0020708d0*T*T)
        pp = 282.93736680d0 +     1.71953575d0*T + 0.000453d0*T*T
        s  = modulo(s,  360.0d0)
        h  = modulo(h,  360.0d0)
        p  = modulo(p,  360.0d0)
        Np = modulo(Np, 360.0d0)
        pp = modulo(pp, 360.0d0)
    end subroutine compute_astron

    !-------------------------------------------------------------------
    subroutine schureman_aux(N_deg, II, xi, nu, nu_prime, nu_sec)
        ! Compute Schureman auxiliary angles at given N (longitude of lunar ascending node, degrees, positive convention)
        !
        ! Returns (all radians):
        !   II       = inclination of moon's orbit to celestial equator
        !   xi       = longitude in moon's orbit of equatorial intersection
        !   nu       = right ascension of equatorial intersection
        !   nu_prime = correction angle for K1   (Schureman eq 224)
        !   nu_sec   = correction angle for K2   (Schureman eq 232)
        !
        ! References:
        !   Schureman (1958), Special Publication 98, NOAA
        !   Foreman (1977), Pacific Marine Science Report 77-10
        real(dp), intent(in)  :: N_deg
        real(dp), intent(out) :: II, xi, nu, nu_prime, nu_sec

        ! Astronomical constants
        real(dp), parameter :: omega_deg = 23.4458d0   ! obliquity of ecliptic
        real(dp), parameter :: i_lun_deg = 5.14540d0   ! inclination of moon's orbit
        real(dp), save :: c_omega, s_omega, c_ilun, s_ilun
        logical,  save :: init = .false.

        real(dp) :: N_r, cN, sN, cosI, sinI, sin2I, sinIsq

        if (.not. init) then
            c_omega = cos(omega_deg * deg2rad)
            s_omega = sin(omega_deg * deg2rad)
            c_ilun  = cos(i_lun_deg * deg2rad)
            s_ilun  = sin(i_lun_deg * deg2rad)
            init    = .true.
        end if

        N_r = N_deg * deg2rad
        cN  = cos(N_r);  sN = sin(N_r)

        ! cos(I): Schureman eq 65
        cosI   = c_ilun*c_omega - s_ilun*s_omega*cN
        II     = acos(cosI)
        sinI   = sin(II)
        sin2I  = sin(2.0d0 * II)
        sinIsq = sinI * sinI

        ! nu: right ascension of intersection of moon's orbit with celestial equator, measured from vernal equinox.
        !     Derived from spherical law of sines applied to the (vernal equinox, ecliptic node, equatorial node) triangle.
        !     This matches Schureman eq 73/74
        nu = atan2( s_ilun*sN, c_ilun*s_omega + s_ilun*c_omega*cN )

        ! xi: longitude in moon's orbit measured from ecliptic ascending node to the equatorial intersection. The analogous spherical
        !     relation gives N - xi via the same triangle with omega and i_lun swapped. Sanity check: 2*(xi - nu) -> u_M2
        xi = N_r - atan2( s_omega*sN, c_omega*s_ilun + s_omega*c_ilun*cN )
        ! Wrap xi to (-pi, pi] so downstream u = 2*(xi-nu) etc. stay small
        xi = atan2(sin(xi), cos(xi))

        ! nu' for K1-class constituents (Schureman eq 224)
        nu_prime = atan2( sin2I*sin(nu), sin2I*cos(nu) + 0.3347d0 )

        ! nu'' for K2-class constituents (Schureman eq 232)
        nu_sec = 0.5d0 * atan2( sinIsq*sin(2.0d0*nu), &
                                sinIsq*cos(2.0d0*nu) + 0.0727d0 )
    end subroutine schureman_aux

    !-------------------------------------------------------------------
    subroutine compute_nodal_factors(jd, f, u, V0)
        ! Compute nodal amplitude factor f, nodal phase correction u (rad), and equilibrium argument V0 (rad) at Julian Date jd for each constituent. 
        !
        ! Reference normalisations (Schureman 1958):
        !   cos^4(I_ref/2) = 0.9154   for M2 family
        !   sin(I_ref)*cos^2(I_ref/2) = 0.3800   for O1 family
        ! These set f = 1 at the nodal-cycle average inclination.
        real(dp), intent(in)  :: jd
        real(dp), intent(out) :: f(ncon), u(ncon), V0(ncon)

        real(dp) :: s, h, p, Np, pp
        real(dp) :: II, xi, nu, nu_prime, nu_sec
        real(dp) :: sinI, cosI2, sin2I, sinIsq
        real(dp) :: ut_hours, tau
        real(dp) :: f_M2, u_M2, f_O1, u_O1, f_K1, u_K1, f_K2, u_K2
        real(dp) :: f_Mf, u_Mf, f_Mm
        integer  :: k

        real(dp), parameter :: M2_REF = 0.9154d0
        real(dp), parameter :: O1_REF = 0.3800d0
        ! Long-period references: long-term nodal-cycle averages (Foreman 1977, Table A1)
        real(dp), parameter :: Mf_REF = 0.1565d0   ! <sin^2(I)>
        real(dp), parameter :: Mm_REF = 0.5021d0   ! <2/3 - sin^2(I)>

        ! Astronomical longitudes at jd
        call compute_astron(jd, s, h, p, Np, pp)

        ! Schureman auxiliary angles. Np is Doodson convention = -N_asc
        call schureman_aux(-Np, II, xi, nu, nu_prime, nu_sec)

        sinI   = sin(II)
        sin2I  = sin(2.0d0 * II)
        sinIsq = sinI * sinI
        cosI2  = sqrt(0.5d0 * (1.0d0 + cos(II)))     ! cos(I/2)

        ! Lunar semidiurnals (M2, N2): Schureman eq 78
        f_M2 = (cosI2*cosI2)*(cosI2*cosI2) / M2_REF  ! cos^4(I/2) / 0.9154
        u_M2 = 2.0d0 * (xi - nu)

        ! Lunar diurnals (O1, Q1): Schureman eq 75
        f_O1 = sinI * cosI2 * cosI2 / O1_REF         ! sin(I) cos^2(I/2) / 0.38
        u_O1 = 2.0d0 * xi - nu

        ! K1: Schureman page 45, eq 227
        f_K1 = sqrt(0.8965d0 * sin2I*sin2I &
                  + 0.6001d0 * sin2I * cos(nu) &
                  + 0.1006d0)
        u_K1 = -nu_prime

        ! K2: Schureman page 45, eq 235 
        f_K2 = sqrt(19.0444d0 * sinIsq*sinIsq &
                  +  2.7702d0 * sinIsq * cos(2.0d0*nu) &
                  +  0.0981d0)
        u_K2 = -2.0d0 * nu_sec

        ! Mf: Schureman eq 144 / Foreman (1977) Table A1 
        ! f proportional to sin^2(I); u = -2*xi (longitude correction)
        f_Mf = sinIsq / Mf_REF
        u_Mf = -2.0d0 * xi

        ! Mm: Foreman (1977) Table A1 
        ! f proportional to (2/3 - sin^2(I)), no phase correction
        f_Mm = (2.0d0/3.0d0 - sinIsq) / Mm_REF

        ! Map main-line and compound constituents to their f, u
        do k = 1, ncon
            select case (trim(adjustl(con_names(k))))
            case ('M2', 'N2', '2N2')
                f(k) = f_M2;        u(k) = u_M2
            case ('S2', 'P1', 'S1')
                f(k) = 1.0d0;       u(k) = 0.0d0
            case ('K2')
                f(k) = f_K2;        u(k) = u_K2
            case ('K1')
                f(k) = f_K1;        u(k) = u_K1
            case ('O1', 'Q1')
                f(k) = f_O1;        u(k) = u_O1
            ! Shallow-water / compound: product/sum of parents
            case ('M4', 'MN4')
                f(k) = f_M2 * f_M2; u(k) = 2.0d0 * u_M2
            case ('MS4')
                f(k) = f_M2;        u(k) = u_M2
            ! Long-period lunar
            case ('Mf')
                f(k) = f_Mf;        u(k) = u_Mf
            case ('Mm')
                f(k) = f_Mm;        u(k) = 0.0d0
            case default
                f(k) = 1.0d0;       u(k) = 0.0d0
            end select
            ! Wrap u to (-pi, pi] (handles 2*M2 doublings etc. cleanly)
            u(k) = atan2(sin(u(k)), cos(u(k)))
        end do

        ! Equilibrium arguments V0 at jd (Greenwich-referenced) 
        ! tau = 15 deg/hr * UT_hours - s + h
        ut_hours = 24.0d0 * modulo(jd + 0.5d0, 1.0d0)
        tau = 15.0d0 * ut_hours - s + h

        do k = 1, ncon
            V0(k) = ( real(con_doodson(1,k), dp) * tau &
                    + real(con_doodson(2,k), dp) * s   &
                    + real(con_doodson(3,k), dp) * h   &
                    + real(con_doodson(4,k), dp) * p   &
                    + real(con_doodson(5,k), dp) * Np  &
                    + real(con_doodson(6,k), dp) * pp ) * deg2rad
            V0(k) = modulo(V0(k), twopi)
        end do
    end subroutine compute_nodal_factors

end module tidal_constituents



program schism_tidal_analysis
    use netcdf
    use tidal_constituents
    implicit none

    ! Tunable parameters 
    integer, parameter :: chunk_size = 5000    ! nodes per chunk

    ! File / NetCDF handles 
    character(len=512) :: output_file
    character(len=512), allocatable :: input_files(:)
    integer, allocatable :: ncid_in(:), zos_varid(:), time_varid(:)
    integer :: ncid_out
    integer :: time_dimid, node_dimid, x_varid, y_varid

    integer :: o_node_dimid, o_con_dimid, o_strlen_dimid
    integer :: o_con_index_varid, o_name_varid, o_freq_varid
    integer :: o_nodal_f_varid, o_nodal_u_varid, o_v0_varid
    integer :: o_amp_varid, o_phase_varid, o_mean_varid, o_trend_varid, o_nobs_varid
    integer :: o_x_varid, o_y_varid

    ! Sizes 
    integer :: nfiles, ntime_total, ntime_max, nnodes, ncols
    integer, allocatable :: ntime_file(:), time_row0(:)

    ! Time 
    real(dp), allocatable :: time_sec(:), all_jd(:)
    real(dp) :: jd_base, jd_mid, jd_start, jd_end, time_to_days, record_span_days
    character(len=256) :: time_units
    integer :: base_yr, base_mo, base_dy, base_hr, base_mn
    real(dp) :: base_sc

    ! Nodal corrections 
    real(dp), dimension(ncon) :: f_corr, u_corr, V0_arg
    real(dp), dimension(ncon) :: u_corr_deg, V0_arg_deg
    integer,  dimension(ncon) :: con_index

    ! Design matrix and Cholesky factor 
    real(dp), allocatable :: Amat(:,:)         ! (ntime_total, ncols)
    real(dp), allocatable :: AtA(:,:)          ! (ncols, ncols)
    real(dp), allocatable :: AtA_chol(:,:)     ! upper-triangular Cholesky

    ! Per-chunk working arrays 
    integer(2), allocatable :: zos_raw(:,:)    ! (chunk_size, ntime_max)
    real(dp),   allocatable :: zos_chunk(:,:)  ! (chunk_size, ntime_max) unpacked
    real(dp),   allocatable :: AtB(:,:)        ! (ncols, chunk_size)
    logical,    allocatable :: node_valid(:)   ! (chunk_size)

    ! Persistent output arrays 
    real(4), allocatable :: amplitude(:,:)     ! (nnodes, ncon) in Fortran order
    real(4), allocatable :: phase(:,:)         ! (nnodes, ncon) in Fortran order
    real(4), allocatable :: mean_wl(:)         ! (nnodes)
    real(4), allocatable :: linear_trend(:)    ! (nnodes), metres day-1
    real(4), allocatable :: x_coord(:), y_coord(:)
    integer, allocatable :: n_observations(:)  ! (nnodes)
    real(4), parameter   :: fill_real = 9.96921e36

    ! Packing metadata 
    real(dp), allocatable :: scale_factor(:), add_offset(:)
    integer,  allocatable :: fill_int(:)
    integer(2), allocatable :: fill_val_short(:)

    ! Misc 
    integer :: info, i, j, k, n, ifile
    integer :: chunk_start, chunk_end, this_chunk
    real(dp) :: theta_k, a_k, b_k, ph_deg
    real :: t_wall_start, t_wall_now
    character(len=32) :: attr_name

    external :: dgemm, dpotrf, dpotrs

    !---------------------------
    !  Command-line arguments
    !---------------------------
    call parse_command_line(input_files, nfiles, output_file)

    write(*,'(A,A)') 'Output : ', trim(output_file)
    write(*,'(A,I0)') 'Input files: ', nfiles
    do ifile = 1, nfiles
        write(*,'(2X,I3,2X,A)') ifile, trim(input_files(ifile))
    end do

    !------------------------------------------------------
    !  Open inputs, read dimensions and global time axis
    !------------------------------------------------------
    allocate(ncid_in(nfiles), zos_varid(nfiles), time_varid(nfiles))
    allocate(ntime_file(nfiles), time_row0(nfiles))
    allocate(scale_factor(nfiles), add_offset(nfiles), fill_int(nfiles), fill_val_short(nfiles))

    ntime_total = 0
    ntime_max   = 0

    do ifile = 1, nfiles
        call check(nf90_open(trim(input_files(ifile)), NF90_NOWRITE, ncid_in(ifile)))

        call check(nf90_inq_dimid(ncid_in(ifile), 'time', time_dimid))
        call check(nf90_inquire_dimension(ncid_in(ifile), time_dimid, len=ntime_file(ifile)))

        call check(nf90_inq_dimid(ncid_in(ifile), 'nSCHISM_hgrid_node', node_dimid))
        if (ifile == 1) then
            call check(nf90_inquire_dimension(ncid_in(ifile), node_dimid, len=nnodes))
        else
            call validate_node_count(ncid_in(ifile), node_dimid, nnodes, input_files(ifile))
        end if

        call check(nf90_inq_varid(ncid_in(ifile), 'time', time_varid(ifile)))
        call check(nf90_inq_varid(ncid_in(ifile), 'zos',  zos_varid(ifile)))

        call check(nf90_get_att(ncid_in(ifile), zos_varid(ifile), 'scale_factor', scale_factor(ifile)))
        if (nf90_get_att(ncid_in(ifile), zos_varid(ifile), 'add_offset', &
                         add_offset(ifile)) /= NF90_NOERR) add_offset(ifile) = 0.0d0
        call check(nf90_get_att(ncid_in(ifile), zos_varid(ifile), '_FillValue', fill_int(ifile)))
        fill_val_short(ifile) = int(fill_int(ifile), 2)

        time_row0(ifile) = ntime_total
        ntime_total = ntime_total + ntime_file(ifile)
        ntime_max = max(ntime_max, ntime_file(ifile))
    end do

    write(*,'(A,I0,A,I0,A,I0)') 'ntime_total = ', ntime_total, &
        '   ntime_max = ', ntime_max, '   nnodes = ', nnodes

    allocate(all_jd(ntime_total))
    allocate(time_sec(ntime_max))

    do ifile = 1, nfiles
        call check(nf90_get_var(ncid_in(ifile), time_varid(ifile), time_sec(1:ntime_file(ifile))))
        call check(nf90_get_att(ncid_in(ifile), time_varid(ifile), 'units', time_units))
        call parse_time_units(time_units, base_yr, base_mo, base_dy, base_hr, base_mn, base_sc)
        time_to_days = time_units_to_days(time_units)
        jd_base = julian_day(base_yr, base_mo, base_dy, base_hr, base_mn, base_sc)
        do i = 1, ntime_file(ifile)
            all_jd(time_row0(ifile) + i) = jd_base + time_sec(i) * time_to_days
        end do
    end do

    jd_start = minval(all_jd)
    jd_end   = maxval(all_jd)
    jd_mid   = 0.5d0 * (jd_start + jd_end)
    record_span_days = jd_end - jd_start
    if (record_span_days <= 0.0d0) then
        write(*,'(A)') 'ERROR: non-positive time span.'
        stop 1
    end if

    write(*,'(A,F14.5)') 'JD (start): ', jd_start
    write(*,'(A,F14.5)') 'JD (end)  : ', jd_end
    write(*,'(A,F14.5)') 'JD (mid)  : ', jd_mid

    !----------------------------------------------------------
    !  Compute central-time diagnostics for the output metadata
    !----------------------------------------------------------
    call compute_nodal_factors(jd_mid, f_corr, u_corr, V0_arg)
    u_corr_deg = u_corr / deg2rad
    V0_arg_deg = V0_arg / deg2rad

    write(*,'(/,A)') 'Constituent diagnostics at central time:'
    write(*,'(A)') '  name     omega(rad/hr)      f         u(deg)     V0(deg)'
    do k = 1, ncon
        write(*,'(2X,A4,2X,F14.10,2X,F8.5,2X,F9.4,2X,F9.4)') &
            con_names(k), con_omega(k), f_corr(k), u_corr_deg(k), V0_arg_deg(k)
    end do

    !----------------------------------------------
    !  Build design matrix and factorise (A^T A)
    !----------------------------------------------
    ncols = 2*ncon + 2
    if (ntime_total < ncols) then
        write(*,'(A)') 'ERROR: ntime_total < 2*ncon+2, system under-determined.'
        stop 1
    end if

    allocate(Amat(ntime_total, ncols))
    do i = 1, ntime_total
        call compute_nodal_factors(all_jd(i), f_corr, u_corr, V0_arg)
        Amat(i, 1) = 1.0d0
        do k = 1, ncon
            theta_k = V0_arg(k) + u_corr(k)
            Amat(i, 2*k)     = f_corr(k) * cos(theta_k)
            Amat(i, 2*k + 1) = f_corr(k) * sin(theta_k)
        end do
        Amat(i, ncols) = (all_jd(i) - jd_mid) / record_span_days
    end do

    call compute_nodal_factors(jd_mid, f_corr, u_corr, V0_arg)
    u_corr_deg = u_corr / deg2rad
    V0_arg_deg = V0_arg / deg2rad

    allocate(AtA(ncols, ncols), AtA_chol(ncols, ncols))
    call dgemm('T', 'N', ncols, ncols, ntime_total, 1.0d0, &
               Amat, ntime_total, Amat, ntime_total, 0.0d0, AtA, ncols)
    AtA_chol = AtA
    call dpotrf('U', ncols, AtA_chol, ncols, info)
    if (info /= 0) then
        write(*,'(A,I0)') 'ERROR: DPOTRF failed, info = ', info
        write(*,'(A)')    '  Likely: record too short to resolve constituent set.'
        stop 1
    end if

    !---------------------------------------
    !  Read coordinates and allocate outputs
    !---------------------------------------
    call check(nf90_inq_varid(ncid_in(1), 'SCHISM_hgrid_node_x', x_varid))
    call check(nf90_inq_varid(ncid_in(1), 'SCHISM_hgrid_node_y', y_varid))
    allocate(x_coord(nnodes), y_coord(nnodes))
    call check(nf90_get_var(ncid_in(1), x_varid, x_coord))
    call check(nf90_get_var(ncid_in(1), y_varid, y_coord))

    allocate(amplitude(nnodes, ncon), phase(nnodes, ncon), mean_wl(nnodes))
    allocate(linear_trend(nnodes))
    allocate(n_observations(nnodes))
    amplitude = fill_real
    phase     = fill_real
    mean_wl   = fill_real
    linear_trend = fill_real
    n_observations = 0

    allocate(zos_raw  (chunk_size, ntime_max))
    allocate(zos_chunk(chunk_size, ntime_max))
    allocate(AtB      (ncols, chunk_size))
    allocate(node_valid(chunk_size))

    !---------------------------
    ! Main loop over node chunks
    !---------------------------
    call cpu_time(t_wall_start)
    chunk_start = 1
    do while (chunk_start <= nnodes)
        chunk_end  = min(chunk_start + chunk_size - 1, nnodes)
        this_chunk = chunk_end - chunk_start + 1

        AtB(:, 1:this_chunk) = 0.0d0
        node_valid(1:this_chunk) = .true.

        do ifile = 1, nfiles
            ! Read packed shorts: zos is stored as (time, node) in CDL, which is (node, time) in Fortran order
            call check(nf90_get_var(ncid_in(ifile), zos_varid(ifile), &
                                    zos_raw(1:this_chunk, 1:ntime_file(ifile)), &
                                    start = [chunk_start, 1], &
                                    count = [this_chunk,  ntime_file(ifile)]))

            ! Unpack this file, flag any node that contains a fill value.
            do j = 1, ntime_file(ifile)
                do n = 1, this_chunk
                    if (zos_raw(n, j) == fill_val_short(ifile)) then
                        zos_chunk(n, j) = 0.0d0
                        node_valid(n)   = .false.
                    else
                        zos_chunk(n, j) = real(zos_raw(n, j), dp) * scale_factor(ifile) + add_offset(ifile)
                    end if
                end do
            end do

            ! Accumulate AtB = sum_file A_file^T * B_file
            call dgemm('T', 'T', ncols, this_chunk, ntime_file(ifile), 1.0d0, &
                       Amat(time_row0(ifile)+1, 1), ntime_total,              &
                       zos_chunk,                  chunk_size,                &
                       1.0d0,                                                 &
                       AtB,                        ncols)
        end do

        ! Solve (A^T A) X = A^T B for all chunk columns at once
        call dpotrs('U', ncols, this_chunk, AtA_chol, ncols, AtB, ncols, info)
        if (info /= 0) then
            write(*,'(A,I0)') 'ERROR: DPOTRS failed, info = ', info
            stop 1
        end if

        ! Convert exact-time Greenwich coefficients (C, S) -> (H, G)
        do n = 1, this_chunk
            i = chunk_start + n - 1
            if (.not. node_valid(n)) cycle
            mean_wl(i) = real(AtB(1, n), 4)
            linear_trend(i) = real(AtB(ncols, n) / record_span_days, 4)
            n_observations(i) = ntime_total
            do k = 1, ncon
                a_k = AtB(2*k,     n)
                b_k = AtB(2*k + 1, n)
                amplitude(i, k) = real(sqrt(a_k*a_k + b_k*b_k), 4)
                ph_deg = atan2(b_k, a_k) / deg2rad
                phase(i, k) = real(modulo(ph_deg, 360.0d0), 4)
            end do
        end do

        if (mod(chunk_start - 1, 10*chunk_size) == 0 .or. chunk_end == nnodes) then
            call cpu_time(t_wall_now)
            write(*,'(A,I8,A,I8,A,F8.1,A)') &
                '  nodes ', chunk_start, ' - ', chunk_end, &
                '   elapsed = ', t_wall_now - t_wall_start, ' s'
        end if

        chunk_start = chunk_end + 1
    end do

    !---------------------------------------
    !  Quick sanity report (mid-domain node)
    !---------------------------------------
    i = nnodes / 2
    write(*,'(/,A,I0,A,F8.3,A,F8.3,A)') 'Sample node ', i, '   (lon=', x_coord(i), ', lat=', y_coord(i), ')'
    do k = 1, ncon
        write(*,'(2X,A4,2X,A,F8.4,A,F8.2,A)') con_names(k), 'H = ', amplitude(i, k), ' m   G = ', phase(i, k), ' deg'
    end do

    !---------------------
    !  Write output NetCDF
    !---------------------
    call check(nf90_create(trim(output_file), NF90_NETCDF4, ncid_out))

    call check(nf90_def_dim(ncid_out, 'nSCHISM_hgrid_node', nnodes, o_node_dimid))
    call check(nf90_def_dim(ncid_out, 'constituent',        ncon,   o_con_dimid))
    call check(nf90_def_dim(ncid_out, 'name_strlen',        4,      o_strlen_dimid))

    call check(nf90_def_var(ncid_out, 'constituent', NF90_INT, [o_con_dimid], o_con_index_varid))
    call check(nf90_put_att(ncid_out, o_con_index_varid, 'long_name', 'Tidal constituent index'))

    call check(nf90_def_var(ncid_out, 'constituent_name', NF90_CHAR, [o_strlen_dimid, o_con_dimid], o_name_varid))

    call check(nf90_def_var(ncid_out, 'frequency', NF90_DOUBLE, [o_con_dimid], o_freq_varid))
    call check(nf90_put_att(ncid_out, o_freq_varid, 'units', 'radians hour-1'))
    call check(nf90_put_att(ncid_out, o_freq_varid, 'long_name', 'Angular frequency of tidal constituent'))

    call check(nf90_def_var(ncid_out, 'nodal_amplitude_factor', NF90_DOUBLE, [o_con_dimid], o_nodal_f_varid))
    call check(nf90_put_att(ncid_out, o_nodal_f_varid, 'long_name', 'Schureman nodal amplitude factor f at central_julian_date; diagnostic only'))

    call check(nf90_def_var(ncid_out, 'nodal_phase_correction', NF90_DOUBLE, [o_con_dimid], o_nodal_u_varid))
    call check(nf90_put_att(ncid_out, o_nodal_u_varid, 'units', 'degree'))
    call check(nf90_put_att(ncid_out, o_nodal_u_varid, 'long_name', 'Schureman nodal phase correction u at central_julian_date; diagnostic only'))

    call check(nf90_def_var(ncid_out, 'equilibrium_argument', NF90_DOUBLE, [o_con_dimid], o_v0_varid))
    call check(nf90_put_att(ncid_out, o_v0_varid, 'units', 'degree'))
    call check(nf90_put_att(ncid_out, o_v0_varid, 'long_name', 'Equilibrium argument V0 at central_julian_date; diagnostic only'))

    call check(nf90_def_var(ncid_out, 'amplitude', NF90_FLOAT,                 &
                            [o_node_dimid, o_con_dimid], o_amp_varid,           &
                            chunksizes = [min(nnodes, 8192), ncon],             &
                            deflate_level = 2, shuffle = .true.))
    call check(nf90_put_att(ncid_out, o_amp_varid, 'units',     'metre'))
    call check(nf90_put_att(ncid_out, o_amp_varid, 'long_name', 'Tidal constituent amplitude'))
    call check(nf90_put_att(ncid_out, o_amp_varid, '_FillValue', fill_real))
    call check(nf90_put_att(ncid_out, o_amp_varid, 'mesh',       'SCHISM_hgrid'))
    call check(nf90_put_att(ncid_out, o_amp_varid, 'coordinates', 'SCHISM_hgrid_node_x SCHISM_hgrid_node_y'))

    call check(nf90_def_var(ncid_out, 'phase', NF90_FLOAT,                     &
                            [o_node_dimid, o_con_dimid], o_phase_varid,         &
                            chunksizes = [min(nnodes, 8192), ncon],             &
                            deflate_level = 2, shuffle = .true.))
    call check(nf90_put_att(ncid_out, o_phase_varid, 'units',     'degree'))
    call check(nf90_put_att(ncid_out, o_phase_varid, 'long_name', 'Greenwich phase lag of tidal constituent'))
    call check(nf90_put_att(ncid_out, o_phase_varid, '_FillValue', fill_real))
    call check(nf90_put_att(ncid_out, o_phase_varid, 'mesh',       'SCHISM_hgrid'))
    call check(nf90_put_att(ncid_out, o_phase_varid, 'coordinates', 'SCHISM_hgrid_node_x SCHISM_hgrid_node_y'))

    call check(nf90_def_var(ncid_out, 'mean_water_level', NF90_FLOAT, &
                            [o_node_dimid], o_mean_varid,             &
                            deflate_level = 2, shuffle = .true.))
    call check(nf90_put_att(ncid_out, o_mean_varid, 'units',     'metre'))
    call check(nf90_put_att(ncid_out, o_mean_varid, 'long_name', 'Z0 - mean water level over the analysis period'))
    call check(nf90_put_att(ncid_out, o_mean_varid, '_FillValue', fill_real))

    call check(nf90_def_var(ncid_out, 'linear_trend', NF90_FLOAT, &
                            [o_node_dimid], o_trend_varid,        &
                            deflate_level = 2, shuffle = .true.))
    call check(nf90_put_att(ncid_out, o_trend_varid, 'units',     'metre day-1'))
    call check(nf90_put_att(ncid_out, o_trend_varid, 'long_name', 'Linear trend coefficient included in the least-squares fit'))
    call check(nf90_put_att(ncid_out, o_trend_varid, '_FillValue', fill_real))

    call check(nf90_def_var(ncid_out, 'n_observations_used', NF90_INT, &
                            [o_node_dimid], o_nobs_varid,              &
                            deflate_level = 2, shuffle = .true.))
    call check(nf90_put_att(ncid_out, o_nobs_varid, 'long_name', 'Number of time samples used for this node; zero if any sample is missing'))

    call check(nf90_def_var(ncid_out, 'SCHISM_hgrid_node_x', NF90_FLOAT, [o_node_dimid], o_x_varid))
    call check(nf90_put_att(ncid_out, o_x_varid, 'units',         'degrees_east'))
    call check(nf90_put_att(ncid_out, o_x_varid, 'standard_name', 'longitude'))

    call check(nf90_def_var(ncid_out, 'SCHISM_hgrid_node_y', NF90_FLOAT, [o_node_dimid], o_y_varid))
    call check(nf90_put_att(ncid_out, o_y_varid, 'units',         'degrees_north'))
    call check(nf90_put_att(ncid_out, o_y_varid, 'standard_name', 'latitude'))

    ! Global attributes
    call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'source', 'schism_tidal_analysis.f90 - least-squares harmonic analysis of SCHISM zos'))
    call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'input_file_count',    nfiles))
    do ifile = 1, nfiles
        write(attr_name, '(A,I3.3)') 'input_file_', ifile
        call check(nf90_put_att(ncid_out, NF90_GLOBAL, trim(attr_name), trim(input_files(ifile))))
    end do
    call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'central_julian_date', jd_mid))
    call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'start_julian_date',   jd_start))
    call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'end_julian_date',     jd_end))
    call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'nodal_correction',   &
        'Schureman (1958) f and u evaluated at every input time in the least-squares matrix'))
    call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'phase_convention',   &
        'Greenwich phase lag G from eta = Z0 + sum f*H*cos(V+u-G), degrees in [0, 360)'))
    call check(nf90_put_att(ncid_out, NF90_GLOBAL, 'trend',   &
        'Included as centered dimensionless column (JD-central_julian_date)/(end-start), like UTide default trend=True'))

    call check(nf90_enddef(ncid_out))

    ! Write data
    do k = 1, ncon
        con_index(k) = k
    end do
    call check(nf90_put_var(ncid_out, o_con_index_varid, con_index))
    do k = 1, ncon
        call check(nf90_put_var(ncid_out, o_name_varid, con_names(k), start=[1, k], count=[4, 1]))
    end do
    call check(nf90_put_var(ncid_out, o_freq_varid,  con_omega))
    call check(nf90_put_var(ncid_out, o_nodal_f_varid, f_corr))
    call check(nf90_put_var(ncid_out, o_nodal_u_varid, u_corr_deg))
    call check(nf90_put_var(ncid_out, o_v0_varid,      V0_arg_deg))
    call check(nf90_put_var(ncid_out, o_amp_varid,   amplitude))
    call check(nf90_put_var(ncid_out, o_phase_varid, phase))
    call check(nf90_put_var(ncid_out, o_mean_varid,  mean_wl))
    call check(nf90_put_var(ncid_out, o_trend_varid, linear_trend))
    call check(nf90_put_var(ncid_out, o_nobs_varid,  n_observations))
    call check(nf90_put_var(ncid_out, o_x_varid,     x_coord))
    call check(nf90_put_var(ncid_out, o_y_varid,     y_coord))

    call check(nf90_close(ncid_out))
    do ifile = 1, nfiles
        call check(nf90_close(ncid_in(ifile)))
    end do

    call cpu_time(t_wall_now)
    write(*,'(/,A,F8.1,A)') 'Total time : ', t_wall_now - t_wall_start, ' s'
    write(*,'(A,A)') 'Wrote      : ', trim(output_file)

    deallocate(input_files, ncid_in, zos_varid, time_varid)
    deallocate(ntime_file, time_row0, scale_factor, add_offset, fill_int, fill_val_short)
    deallocate(time_sec, all_jd, Amat, AtA, AtA_chol)
    deallocate(zos_raw, zos_chunk, AtB, node_valid)
    deallocate(amplitude, phase, mean_wl, linear_trend, n_observations, x_coord, y_coord)

contains

    !-------------------------------------------------------------------
    subroutine parse_command_line(files, nfiles_out, out_file)
        character(len=512), allocatable, intent(out) :: files(:)
        integer, intent(out) :: nfiles_out
        character(len=512), intent(out) :: out_file

        integer :: argc_local, a
        character(len=512) :: arg1, list_file

        argc_local = command_argument_count()
        if (argc_local < 2) then
            call print_usage()
            stop 1
        end if

        call get_command_argument(1, arg1)

        if (trim(arg1) == '--file-list') then
            if (argc_local /= 3) then
                call print_usage()
                stop 1
            end if
            call get_command_argument(2, list_file)
            call get_command_argument(3, out_file)
            call read_file_list(trim(list_file), files, nfiles_out)
            return
        end if

        if (argc_local >= 2) then
            ! input1.nc [input2.nc ...] output.nc
            call get_command_argument(argc_local, out_file)
            nfiles_out = argc_local - 1
            allocate(files(nfiles_out))
            do a = 1, nfiles_out
                call get_command_argument(a, files(a))
            end do
        end if
    end subroutine parse_command_line

    !-------------------------------------------------------------------
    subroutine print_usage()
        write(*,'(A)') 'Usage:'
        write(*,'(A)') '  ./cchaps_tidal_analysis input1.nc [input2.nc ...] output.nc'
        write(*,'(A)') '  ./cchaps_tidal_analysis --file-list yearly_files.txt output.nc'
    end subroutine print_usage

    !-------------------------------------------------------------------
    subroutine read_file_list(list_file, files, nfiles_out)
        character(len=*), intent(in) :: list_file
        character(len=512), allocatable, intent(out) :: files(:)
        integer, intent(out) :: nfiles_out

        character(len=512) :: line
        integer :: unit, ios, count_lines

        open(newunit=unit, file=list_file, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            write(*,'(A,A)') 'ERROR: cannot open file list: ', trim(list_file)
            stop 1
        end if

        count_lines = 0
        do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if (len_trim(line) > 0 .and. line(1:1) /= '#') count_lines = count_lines + 1
        end do

        if (count_lines == 0) then
            write(*,'(A,A)') 'ERROR: empty file list: ', trim(list_file)
            stop 1
        end if

        rewind(unit)
        allocate(files(count_lines))
        nfiles_out = 0
        do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if (len_trim(line) > 0 .and. line(1:1) /= '#') then
                nfiles_out = nfiles_out + 1
                files(nfiles_out) = trim(line)
            end if
        end do
        close(unit)
    end subroutine read_file_list

    !-------------------------------------------------------------------
    subroutine validate_node_count(ncid, node_dim, expected_nnodes, file_name)
        integer, intent(in) :: ncid, node_dim, expected_nnodes
        character(len=*), intent(in) :: file_name
        integer :: this_nnodes

        call check(nf90_inquire_dimension(ncid, node_dim, len=this_nnodes))
        if (this_nnodes /= expected_nnodes) then
            write(*,'(A,A)') 'ERROR: node count mismatch in ', trim(file_name)
            write(*,'(A,I0,A,I0)') '  expected ', expected_nnodes, ' but found ', this_nnodes
            stop 1
        end if
    end subroutine validate_node_count

    !-------------------------------------------------------------------
    subroutine check(status)
        integer, intent(in) :: status
        if (status /= NF90_NOERR) then
            write(*,'(A,A)') 'NetCDF error: ', trim(nf90_strerror(status))
            stop 1
        end if
    end subroutine check

    !-------------------------------------------------------------------
    subroutine parse_time_units(s, yr, mo, dy, hr, mn, sc)
        ! Parse "<units> since YYYY-MM-DD[Thh:mm:ss][+...]"
        ! Only the date/time portion after "since" is interpreted.
        character(len=*), intent(in)  :: s
        integer,          intent(out) :: yr, mo, dy, hr, mn
        real(dp),         intent(out) :: sc

        integer :: pos
        character(len=128) :: ds

        pos = index(s, 'since')
        if (pos == 0) then
            write(*,'(A,A)') 'ERROR: cannot parse time:units = ', trim(s)
            stop 1
        end if
        ds = adjustl(s(pos+5:))           ! skip "since"

        ! Accept "YYYY-MM-DD" or "YYYY-MM-DDThh:mm:ss" or with space
        hr = 0; mn = 0; sc = 0.0d0
        read(ds(1:4),  '(I4)') yr
        read(ds(6:7),  '(I2)') mo
        read(ds(9:10), '(I2)') dy
        if (len_trim(ds) >= 19) then
            read(ds(12:13), '(I2)') hr
            read(ds(15:16), '(I2)') mn
            read(ds(18:19), '(F2.0)') sc
        end if
    end subroutine parse_time_units

    !-------------------------------------------------------------------
    pure function time_units_to_days(s) result(mult)
        character(len=*), intent(in) :: s
        real(dp) :: mult

        if (index(s, 'seconds since') > 0 .or. index(s, 'second since') > 0) then
            mult = 1.0d0 / 86400.0d0
        else if (index(s, 'hours since') > 0 .or. index(s, 'hour since') > 0) then
            mult = 1.0d0 / 24.0d0
        else if (index(s, 'days since') > 0 .or. index(s, 'day since') > 0) then
            mult = 1.0d0
        else
            mult = 1.0d0 / 86400.0d0
        end if
    end function time_units_to_days

    !-------------------------------------------------------------------
    pure function julian_day(yr, mo, dy, hr, mn, sc) result(jd)
        ! Proleptic Gregorian Julian Date.
        integer,  intent(in) :: yr, mo, dy, hr, mn
        real(dp), intent(in) :: sc
        real(dp) :: jd
        integer  :: y, m, a, b
        if (mo <= 2) then
            y = yr - 1;  m = mo + 12
        else
            y = yr;      m = mo
        end if
        a  = y / 100
        b  = 2 - a + a/4
        jd = floor(365.25d0 * (y + 4716)) + floor(30.6001d0 * (m + 1)) &
             + real(dy, dp) + real(b, dp) - 1524.5d0 &
             + (real(hr, dp) + real(mn, dp)/60.0d0 + sc/3600.0d0) / 24.0d0
    end function julian_day

end program schism_tidal_analysis
