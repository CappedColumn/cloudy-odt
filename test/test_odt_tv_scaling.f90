program test_odt_tv_scaling
    ! Regression test for Tv_nd nondimensionalization in ODT::update_dim_scalars.
    !
    ! initialize_ODT scales buoy_nd with Tvdiff (= Tvref - Tvtop), and
    ! update_nondim_scalars maps dimensional Tv to nondimensional Tv_nd via
    ! (Tvref - Tv) / Tvdiff so Tv_nd spans [0, 1] matching Tv_nd(N+1) = 1.
    ! update_dim_scalars (documented as the exact inverse of update_nondim_scalars)
    ! previously divided by Tdiff instead of Tvdiff, inflating Tv_nd by
    ! Tvdiff / Tdiff (~16% at warm-chamber conditions) after odt_init_arrays and
    ! odt_diffuse_step.
    !
    ! With max_accept_prob set tiny (1e-20) and ZC2 = 0, eddy_acceptance_method
    ! rescales ldt = ldt_in * max_accept_prob / prob without accepting the eddy
    ! (when rand_num(3) >= 1e-20), providing an exact public readout of the
    ! buoyancy acceptance rate before vs. after odt_sync_after_physics() on the
    ! identical dimensional state (T, WV, Tv).
    use globals
    use ODT, only: initialize_ODT, odt_init_arrays, odt_diffuse_step, &
                   odt_sync_after_physics, eddy_acceptance_method, Tdiff, Tvdiff
    implicit none

    character(*), parameter :: nml_file = 'test_odt_tv_scaling.nml'
    integer :: n_passed, n_failed, seed_n, u, ios
    integer, allocatable :: seed_saved(:)
    integer(i4) :: M1, L1, M2, L2
    logical :: acc1, acc2
    real(dp) :: dt1, dt2, rel_diff

    n_passed = 0
    n_failed = 0

    ! Write minimal chamber namelist with ZC2 = 0 and tiny max_accept_prob so any
    ! candidate eddy on the unstable profile has p > 0 and triggers lower_dt
    ! deterministically without mutating fields.
    open(newunit=u, file=nml_file, status='replace', action='write')
    write(u, '(a)') '&TURBULENCE_ODT'
    write(u, '(a)') '  Tdiff = 12.0'
    write(u, '(a)') '  Lmin = 6'
    write(u, '(a)') '  Lprob = 6'
    write(u, '(a)') '  max_accept_prob = 1.0d-20'
    write(u, '(a)') '  C2 = 1.5d3'
    write(u, '(a)') '  ZC2 = 0.0d0'
    write(u, '(a)') '/'
    close(u)

    namelist_path = nml_file
    N = 30
    H = 1.0_dp
    Tref = 293.15_dp   ! 20 C in K (as initialize_params sets before initialize_ODT)
    pres = 1.0e5_dp
    simulation_mode = 'chamber'
    do_turbulence = .true.
    do_microphysics = .false.

    allocate(z(N), T(N), WV(N), Tv(N), SS(N))
    z = 0.0_dp; T = 0.0_dp; WV = 0.0_dp; Tv = 0.0_dp; SS = 0.0_dp

    call random_seed(size=seed_n)
    allocate(seed_saved(seed_n))
    seed_saved = 3959
    call random_seed(put=seed_saved)

    call initialize_ODT(H)
    call odt_init_arrays()

    ! Moisture makes Tvdiff strictly larger than Tdiff at warm temperatures.
    call check('moist chamber has Tvdiff > Tdiff', Tvdiff > Tdiff + 1.0_dp)

    ! 1. Right after odt_init_arrays (which ends with update_dim_scalars):
    !    calling odt_sync_after_physics() on the unchanged dimensional (T, WV, Tv)
    !    must leave Tv_nd unchanged, producing the identical eddy rate.
    call random_seed(get=seed_saved)

    dt1 = 1.0_dp
    call eddy_acceptance_method(dt1, M1, L1, acc1)

    call odt_sync_after_physics()
    call random_seed(put=seed_saved)
    dt2 = 1.0_dp
    call eddy_acceptance_method(dt2, M2, L2, acc2)

    rel_diff = abs(dt1 - dt2) / max(abs(dt2), 1.0e-300_dp)
    print '(a,es12.4,a,es12.4,a,es12.4)', &
        '  init:    dt_before_sync=', dt1, '  dt_after_sync=', dt2, '  rel_diff=', rel_diff
    call check('init: same candidate eddy sampled', M1 == M2 .and. L1 == L2 .and. .not. acc1 .and. .not. acc2)
    call check('init: eddy rate occurred on active buoyancy (dt lowered)', dt2 < 1.0_dp)
    call check('init: update_dim_scalars matches update_nondim_scalars (rel_diff < 1e-12)', &
               rel_diff < 1.0e-12_dp)

    ! 2. Right after odt_diffuse_step (which also calls update_dim_scalars):
    call odt_diffuse_step(diffusion_step)
    call random_seed(get=seed_saved)

    dt1 = 1.0_dp
    call eddy_acceptance_method(dt1, M1, L1, acc1)

    call odt_sync_after_physics()
    call random_seed(put=seed_saved)
    dt2 = 1.0_dp
    call eddy_acceptance_method(dt2, M2, L2, acc2)

    rel_diff = abs(dt1 - dt2) / max(abs(dt2), 1.0e-300_dp)
    print '(a,es12.4,a,es12.4,a,es12.4)', &
        '  diffuse: dt_before_sync=', dt1, '  dt_after_sync=', dt2, '  rel_diff=', rel_diff
    call check('diffuse: update_dim_scalars matches update_nondim_scalars (rel_diff < 1e-12)', &
               rel_diff < 1.0e-12_dp)

    open(newunit=u, file=nml_file, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')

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

end program test_odt_tv_scaling
