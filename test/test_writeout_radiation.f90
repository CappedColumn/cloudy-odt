program test_writeout_radiation
    ! Regression test for write_netcdf_profiles when both do_microphysics and
    ! do_radiation are enabled.
    !
    ! Inside write_netcdf_profiles, the do_microphysics block overwrites
    ! count_dim = (/ bin_len, time_len /) to write DSD(radius, time). If
    ! count_dim is not reset to (/ z_len, time_len /) before the do_radiation
    ! block, rad_F_net(z, time) and rad_heating_rate(z, time) are written with
    ! the DSD bin count instead of N:
    !   - when n_DSD_bins < N, cells n_DSD_bins+1..N remain at fill value and
    !     buffered steps > 1 read across column boundaries of buffer_rad_*;
    !   - when n_DSD_bins > N, nf90_put_var fails with NF90_EEDGE.
    use netcdf
    use globals
    use droplets, only: n_DSD_bins, n_aer_category, dsd_varid, size_distribution
    use parcel, only: do_parcel_ascent
    use radiation, only: rad_F_net, rad_heating_rate
    use writeout, only: create_netcdf, initialize_buffers, deallocate_buffers, &
                        add_to_profile_buffer, flush_buffer, close_netcdf
    implicit none

    integer :: n_passed, n_failed

    n_passed = 0
    n_failed = 0

    call run_case('test_writeout_rad_lt.nc', n_grid=10_i4, n_bins=4_i4, label='n_DSD_bins < N')
    call run_case('test_writeout_rad_gt.nc', n_grid=6_i4,  n_bins=12_i4, label='n_DSD_bins > N')

    print *
    if (n_failed > 0) then
        print '(a,i0,a,i0,a)', ' FAIL: ', n_failed, ' of ', n_passed + n_failed, ' checks failed'
        error stop 1
    end if
    print '(a,i0,a)', ' PASS: all ', n_passed, ' checks passed'

contains

    subroutine check(name, cond)
        character(*), intent(in) :: name
        logical, intent(in) :: cond

        if (cond) then
            n_passed = n_passed + 1
            print '(a,a)', '  PASS  ', name
        else
            n_failed = n_failed + 1
            print '(a,a)', '  FAIL  ', name
        end if
    end subroutine check

    subroutine delete_if_exists(fname)
        character(*), intent(in) :: fname
        integer :: u, ios
        logical :: ex

        inquire(file=fname, exist=ex)
        if (ex) then
            open(newunit=u, file=fname, status='old', iostat=ios)
            if (ios == 0) close(u, status='delete', iostat=ios)
        end if
    end subroutine delete_if_exists

    subroutine run_case(fname, n_grid, n_bins, label)
        character(*), intent(in) :: fname, label
        integer(i4), intent(in) :: n_grid, n_bins

        integer :: r_dimid, t_dimid, vid_f, vid_h, rd_id, k, s
        real(sp), allocatable :: got_f(:,:), got_h(:,:)
        real(dp) :: exp_f, exp_h, max_err_f, max_err_h

        call delete_if_exists(fname)

        N = n_grid
        H = 1.0_dp
        simulation_mode = 'chamber'
        do_turbulence = .false.
        do_microphysics = .true.
        do_radiation = .true.
        do_entrainment = .false.
        do_special_effects = .false.
        do_parcel_ascent = .false.
        write_eddies = .false.

        n_DSD_bins = n_bins
        n_aer_category = 1

        if (allocated(z)) deallocate(z, T, WV, Tv, SS)
        if (allocated(rad_F_net)) deallocate(rad_F_net, rad_heating_rate)
        if (allocated(size_distribution)) deallocate(size_distribution)

        allocate(z(N), T(N), WV(N), Tv(N), SS(N))
        allocate(rad_F_net(N), rad_heating_rate(N))
        allocate(size_distribution(1, n_DSD_bins))

        do k = 1, N
            z(k) = real(k, dp) * (H / real(N, dp))
        end do
        T  = 290.0_dp
        WV = 0.01_dp
        Tv = 291.0_dp
        SS = 0.1_dp
        statistics = 0.0_dp
        size_distribution = 3

        call create_netcdf(fname, z, ncid, 'rad_test', 2_i4)

        ! Define DSD(radius, time) as droplets::netcdf_add_DSD does at init.
        call nc_verify(nf90_inq_dimid(ncid, 'time', t_dimid), 'inq time dim')
        call nc_verify(nf90_redef(ncid), 'redef DSD')
        call nc_verify(nf90_def_dim(ncid, 'radius', n_DSD_bins, r_dimid), 'def radius dim')
        call nc_verify(nf90_def_var(ncid, 'DSD', NF90_INT, (/ r_dimid, t_dimid /), dsd_varid), &
                       'def DSD var')
        call nc_verify(nf90_enddef(ncid), 'enddef DSD')

        call initialize_buffers(2_i4, N)

        do s = 1, 2
            do k = 1, N
                rad_F_net(k) = 100.0_dp * real(s, dp) + real(k, dp)
                rad_heating_rate(k) = -0.01_dp * real(s, dp) - 1.0e-3_dp * real(k, dp)
            end do
            budget_radiation_delta_T = -0.5_dp * real(s, dp)
            call add_to_profile_buffer(real(s - 1, dp), T, WV, Tv, SS)
        end do

        call flush_buffer()
        call close_netcdf(ncid)
        call deallocate_buffers()

        ! Read back and verify every (z, time) entry of rad_F_net and rad_heating_rate
        allocate(got_f(N, 2), got_h(N, 2))
        call nc_verify(nf90_open(fname, NF90_NOWRITE, rd_id), 'open verify')
        call nc_verify(nf90_inq_varid(rd_id, 'rad_F_net', vid_f), 'inq rad_F_net')
        call nc_verify(nf90_inq_varid(rd_id, 'rad_heating_rate', vid_h), 'inq rad_heating_rate')
        call nc_verify(nf90_get_var(rd_id, vid_f, got_f), 'get rad_F_net')
        call nc_verify(nf90_get_var(rd_id, vid_h, got_h), 'get rad_heating_rate')
        call nc_verify(nf90_close(rd_id), 'close verify')

        max_err_f = 0.0_dp
        max_err_h = 0.0_dp
        do s = 1, 2
            do k = 1, N
                exp_f = 100.0_dp * real(s, dp) + real(k, dp)
                exp_h = -0.01_dp * real(s, dp) - 1.0e-3_dp * real(k, dp)
                max_err_f = max(max_err_f, abs(real(got_f(k, s), dp) - exp_f))
                max_err_h = max(max_err_h, abs(real(got_h(k, s), dp) - exp_h))
            end do
        end do

        call check(label // ': rad_F_net(1:N, 1:2) matches', max_err_f < 1.0e-4_dp)
        call check(label // ': rad_heating_rate(1:N, 1:2) matches', max_err_h < 1.0e-6_dp)

        deallocate(got_f, got_h)
        call delete_if_exists(fname)
    end subroutine run_case

end program test_writeout_radiation
