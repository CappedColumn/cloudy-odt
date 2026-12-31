program test_nc_verify
    ! Unit test for globals::nc_verify with error_msg both present and omitted.
    !
    ! nc_verify declares error_msg optional, and write_netcdf_profiles calls
    ! nc_verify(nf90_put_var(...)) without it. On failure (status /= nf90_noerr),
    ! reading an absent optional dummy argument aborts under -fcheck=all or
    ! dereferences an absent descriptor in release builds before nf90_strerror
    ! can be printed.
    !
    ! Because nc_verify terminates via exit(1) on error, error paths are tested
    ! across the real process boundary by re-invoking this test binary with a
    ! child mode flag and checking both the exit code (1) and stderr contents.
    use netcdf, only: nf90_noerr, nf90_ebadid, nf90_strerror
    use globals, only: nc_verify
    implicit none

    character(512) :: arg, self_exe
    integer :: n_passed, n_failed

    if (command_argument_count() >= 1) then
        call get_command_argument(1, arg)
        if (trim(arg) == '--child-fail-no-msg') then
            call nc_verify(nf90_ebadid)
            stop 99
        else if (trim(arg) == '--child-fail-with-msg') then
            call nc_verify(nf90_ebadid, 'test_context_label')
            stop 99
        end if
    end if

    n_passed = 0
    n_failed = 0

    ! 1. Success paths (must not exit or write errors)
    call nc_verify(nf90_noerr)
    call check('nf90_noerr with omitted error_msg returns normally', .true.)

    call nc_verify(nf90_noerr, 'explicit_ok_msg')
    call check('nf90_noerr with present error_msg returns normally', .true.)

    ! 2. Failure paths via child process
    call get_command_argument(0, self_exe)
    call check_child_failure(trim(self_exe), '--child-fail-no-msg', &
                             expected_substr='status :: ', &
                             label='failure with omitted error_msg')
    call check_child_failure(trim(self_exe), '--child-fail-with-msg', &
                             expected_substr='test_context_label :: ', &
                             label='failure with present error_msg')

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

    subroutine check_child_failure(exe_path, flag, expected_substr, label)
        character(*), intent(in) :: exe_path, flag, expected_substr, label
        character(*), parameter :: log_file = 'test_nc_verify_stderr.tmp'
        character(1024) :: cmd, line, captured
        integer :: exit_stat, cmd_stat, u, ios

        cmd = '"' // trim(exe_path) // '" ' // trim(flag) // ' > ' // log_file // ' 2>&1'
        call execute_command_line(trim(cmd), exitstat=exit_stat, cmdstat=cmd_stat)

        captured = ''
        open(newunit=u, file=log_file, status='old', action='read', iostat=ios)
        if (ios == 0) then
            do
                read(u, '(a)', iostat=ios) line
                if (ios /= 0) exit
                captured = trim(captured) // ' | ' // trim(line)
            end do
            close(u, status='delete')
        end if

        call check(label // ': exits with code 1 (not crash/runtime abort)', &
                   cmd_stat == 0 .and. exit_stat == 1)
        call check(label // ': prints expected diagnostic (' // expected_substr // ')', &
                   index(captured, expected_substr) > 0)
        call check(label // ': prints nf90_strerror message', &
                   index(captured, trim(nf90_strerror(nf90_ebadid))) > 0)
    end subroutine check_child_failure

end program test_nc_verify
