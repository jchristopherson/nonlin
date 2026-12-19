module custom_sparse_solver_test
    !! Test implementation of the extensible sparse linear solver contract.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use nonlin_sparse_solve, only : sparse_linear_solver
    use linalg, only : csr_matrix
    implicit none

    type, extends(sparse_linear_solver) :: diagonal_solver
        !! Diagonal test solver with configurable failure modes and call state.
        integer :: calls = 0
            !! Number of linear solves.
        integer :: last_size = 0
            !! Size passed to the most recent solve.
        integer :: mode = 0
            !! Selects a successful solve or a test failure mode.
        real(real64) :: last_tolerance = 0.0d0
            !! Tolerance passed to the most recent solve.
        real(real64) :: tolerance_history(256) = 0.0d0
            !! Requested tolerances, in solve order.
        real(real64) :: rhs_history(256) = 0.0d0
            !! Right-hand-side norms, in solve order.
    contains
        procedure :: solve => diagonal_solve
    end type
contains
    subroutine diagonal_solve(this, a, b, x, tol, flag)
        !! Solves the diagonal test system or produces a configured failure.
        class(diagonal_solver), intent(inout) :: this
            !! Test solver and call counters.
        type(csr_matrix), intent(in) :: a
            !! Diagonal CSR matrix.
        real(real64), intent(in), dimension(:) :: b
            !! Right-hand side.
        real(real64), intent(out), dimension(:) :: x
            !! Solution or deliberately inaccurate test result.
        real(real64), intent(in) :: tol
            !! Requested relative residual tolerance.
        integer, intent(out) :: flag
            !! Zero for success; nonzero for the configured failure.
        integer :: i

        this%calls = this%calls + 1
        if (this%calls > size(this%tolerance_history)) &
            error stop "Test solver history exhausted"
        this%last_size = size(b)
        this%last_tolerance = tol
        this%tolerance_history(this%calls) = tol
        this%rhs_history(this%calls) = norm2(b)
        flag = 0
        if (this%mode == 1) then
            flag = 1
            return
        end if
        do i = 1, size(b)
            x(i) = b(i) / a%values(a%row_indices(i))
        end do
        if (this%mode == 2) x = 0.5d0 * x
        if (this%mode == 3) x = ieee_value(0.0d0, ieee_quiet_nan)
        if (this%mode == 4) x = (1.0d0 - 0.5d0 * tol) * x
        if (this%mode == 5) x = (1.0d0 - 2.0d0 * tol) * x
    end subroutine
end module

program nonlin_test_sparse_solver
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
    use nonlin_sparse_solve, only : sparse_newton_solver, &
        sparse_linear_solver, sparse_system_solver, sparse_gmres_solver
    use custom_sparse_solver_test, only : diagonal_solver
    use nonlin_multi_eqn_mult_var, only : vecfcn_helper, vecfcn
    use nonlin_types, only : iteration_behavior
    use nonlin_linesearch, only : line_search
    use linalg, only : csr_matrix, create_empty_csr_matrix, &
        iterative_solver_info
    implicit none

    type problem_data
        integer :: kind
        real(real64) :: target = 1.0d0
    end type

    type(sparse_newton_solver) :: solver
    type(diagonal_solver) :: custom
    class(sparse_linear_solver), allocatable :: stored
    class(sparse_system_solver), allocatable :: base
    type(vecfcn_helper) :: fcn
    type(iteration_behavior) :: ib
    type(iterative_solver_info) :: linear_info
    type(line_search) :: ls
    type(problem_data) :: data
    procedure(vecfcn), pointer :: residual
    procedure(sparse_jacobian), pointer :: jac
    character(32) :: test_name
    real(real64), allocatable :: x(:), f(:)
    integer :: n, nfcn, njac, i, first_calls
    real(real64) :: initial, minimum, maximum, expected

    call get_command_argument(1, test_name)
    n = 2
    data%kind = 1
    data%target = 4.0d0
    nfcn = 0
    njac = 0
    if (test_name == "linear" .or. test_name == "large_sparse") then
        n = 64
        if (test_name == "large_sparse") n = 10000
        data%kind = 2
    else if (test_name == "singular") then
        data%kind = 3
    else if (test_name == "zero_jacobian") then
        data%kind = 4
    else if (test_name == "nonfinite_jacobian") then
        data%kind = 5
    else if (test_name == "nonfinite_residual") then
        data%kind = 6
    else if (test_name == "scaled" .or. &
        test_name == "adaptive_exact_step") then
        data%kind = 7
    else if (test_name == "ill_conditioned") then
        data%kind = 8
    else if (test_name == "large_residual") then
        data%kind = 9
    else if (test_name == "nonfinite_trial") then
        data%kind = 10
    else if (test_name == "unallocated_jacobian") then
        data%kind = 11
    else if (test_name == "wrong_jacobian_shape") then
        data%kind = 12
    else if (test_name == "malformed_jacobian") then
        data%kind = 13
    end if
    allocate(x(n), f(n))
    x = 1.0d0
    residual => residual_fcn
    jac => sparse_jacobian
    call fcn%set_fcn(residual, n, n)
    call fcn%set_sparse_jacobian(jac)

    select case (test_name)
    case ("root")
        x = 2.0d0
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn .and. ib%iter_count == 0, "initial root not recognized")
        call require(nfcn == 1 .and. njac == 0, "initial root performed extra evaluations")
        call require(all(f == 0.0d0), "initial root residual incorrect")
    case ("nonlinear", "no_line_search")
        if (test_name == "no_line_search") call solver%set_use_line_search(.false.)
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn, "nonlinear solve did not converge on residual")
        call require(maxval(abs(x - 2.0d0)) < 1.0d-7, "incorrect nonlinear solution")
        call require(maxval(abs(f)) < 1.0d-8, "incorrect nonlinear residual")
        call require(ib%fcn_count == nfcn .and. ib%jacobian_count == njac, "incorrect evaluation counts")
    case ("backtrack")
        x = 0.1d0
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn, "backtracking solve did not converge")
        call require(maxval(abs(x - 2.0d0)) < 1.0d-7, "backtracking solution incorrect")
        call require(nfcn > ib%iter_count + 1, "expected backtracking did not occur")
        call require(ib%fcn_count == nfcn, "backtracking function count incorrect")
    case ("linear", "large_sparse")
        x = 0.0d0
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn, "sparse linear solve did not converge")
        call require(maxval(abs(x - 1.0d0)) < 1.0d-8, "sparse linear solution incorrect")
        call require(maxval(abs(f)) < 1.0d-8, "sparse linear residual incorrect")
        call require(ib%jacobian_count == njac .and. ib%fcn_count == nfcn, "incorrect evaluation counts")
    case ("optional_arguments")
        residual => noargs_residual
        jac => noargs_jacobian
        call fcn%set_fcn(residual, n, n)
        call fcn%set_sparse_jacobian(jac)
        call solver%solve(fcn, x, f)
        call require(maxval(abs(x - 2.0d0)) < 1.0d-7 .and. maxval(abs(f)) < 1.0d-8, &
            "solve without optional arguments failed")
    case ("scaled")
        x = 0.0d0
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn, "scaled system did not converge on residual")
        call require(maxval(abs(x - 1.0d0)) < 1.0d-6, "scaled system solution inaccurate")
        call require(maxval(abs(f)) < 1.0d-8, "scaled system true residual too large")
    case ("ill_conditioned")
        x = 0.0d0
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn, "ill-conditioned system did not converge on residual")
        call require(maxval(abs(x - 1.0d0)) < 1.0d-5, "ill-conditioned system solution inaccurate")
        call require(maxval(abs(f)) < 1.0d-8, "ill-conditioned system true residual too large")
    case ("large_residual")
        x = 0.0d0
        call solver%solve(fcn, x, f, ib, data)
        if (ib%converge_on_fcn) then
            call require(all(ieee_is_finite(x)) .and. all(ieee_is_finite(f)), &
                "large-residual solve returned nonfinite solution")
            call require(maxval(abs(x - 1.0d0)) < 1.0d-8, "large-residual solution inaccurate")
        else
            call require(all(ieee_is_nan(f)), "large-residual failure not reported")
        end if
    case ("reuse")
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn, "first solve failed")
        deallocate(x, f)
        n = 7
        allocate(x(n), f(n))
        x = 0.0d0
        data%kind = 2
        call fcn%set_fcn(residual, n, n)
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn .and. maxval(abs(x - 1.0d0)) < 1.0d-8, &
            "reused solver failed after resize")
    case ("base_linear")
        block
            type(csr_matrix) :: a
            real(real64) :: b(2), solution(2)
            integer :: flag
            allocate(base, source = solver)
            a = create_empty_csr_matrix(2, 2, 2)
            a%row_indices = [1, 2, 3]
            a%column_indices = [1, 2]
            a%values = [2.0d0, 4.0d0]
            b = [2.0d0, 8.0d0]
            call base%solve_linear_system(a, b, solution, 1.0d-8, flag)
            call require(flag == 0, "default linear solver returned failure")
            call require( &
                maxval(abs(solution - [1.0d0, 2.0d0])) < 1.0d-8, &
                "base failed to use the default linear solver")
            call require(base%is_linear_solver_defined(), &
                "default linear solver was not retained")
            call base%get_linear_solver(stored)
            select type (stored)
            type is (sparse_gmres_solver)
                call stored%get_last_solve_info(linear_info)
                call require(linear_info%converged .and. &
                    linear_info%matvecs > 0 .and. &
                    linear_info%preconditioner_applications > 0, &
                    "default GMRES diagnostics were not retained")
            class default
                call require(.false., "wrong default linear solver type")
            end select
            call base%set_linear_solver(custom)
            call base%solve_linear_system(a, b, solution, 1.0d-8, flag)
            call require(flag == 0, "custom linear solver returned failure")
            call require( &
                maxval(abs(solution - [1.0d0, 2.0d0])) < 1.0d-8, &
                "base failed to use the custom linear solver")
        end block
    case ("custom_solver")
        allocate(base, source = solver)
        call require( &
            .not.base%is_linear_solver_defined(), &
            "unexpected initial linear solver" &
        )
        deallocate(base)
        call solver%set_linear_solver(custom)
        custom%mode = 1
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn .and. maxval(abs(x - 2.0d0)) < 1.0d-7, &
            "custom linear solver failed")
        call solver%get_linear_solver(stored)
        select type (stored)
        type is (diagonal_solver)
            call require( &
                stored%calls == njac .and. stored%calls > 1, &
                "solver state not retained" &
            )
            call require(stored%mode == 0, "setter did not copy solver")
            call require( &
                stored%last_tolerance == sqrt(epsilon(1.0d0)), &
                "incorrect linear tolerance" &
            )
        class default
            call require(.false., "wrong stored solver type")
        end select
        deallocate(x, f)
        n = 7
        allocate(x(n), f(n))
        x = 1.0d0
        call fcn%set_fcn(residual, n, n)
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn .and. maxval(abs(x - 2.0d0)) < 1.0d-7, &
            "custom solver failed after resize")
        call solver%get_linear_solver(stored)
        select type (stored)
        type is (diagonal_solver)
            call require( &
                stored%calls == njac .and. stored%last_size == n, &
                "solver state lost on resize" &
            )
        class default
            call require(.false., "wrong stored solver type after resize")
        end select
        call solver%set_default_linear_solver()
        call solver%get_linear_solver(stored)
        select type (stored)
        type is (sparse_gmres_solver)
        class default
            call require(.false., "default solver was not restored")
        end select
    case ("custom_accurate")
        custom%mode = 4
        call solver%set_linear_solver(custom)
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn .and. maxval(abs(x - 2.0d0)) < 1.0d-7, &
            "custom solver within tolerance was rejected")
    case ("adaptive", "adaptive_backtrack", "adaptive_no_search")
        call require(.not.solver%get_use_adaptive_forcing(), &
            "adaptive forcing unexpectedly enabled")
        call solver%set_forcing_parameters(0.2d0, 0.01d0, 0.7d0)
        call solver%get_forcing_parameters(initial, minimum, maximum)
        call require(initial == 0.2d0 .and. minimum == 0.01d0 .and. &
            maximum == 0.7d0, "forcing parameters not retained")
        call solver%set_use_adaptive_forcing(.true.)
        call require(solver%get_use_adaptive_forcing(), &
            "adaptive forcing not enabled")
        custom%mode = 4
        call solver%set_linear_solver(custom)
        if (test_name == "adaptive_backtrack" .or. &
            test_name == "adaptive_no_search") x = 0.1d0
        if (test_name == "adaptive_no_search") &
            call solver%set_use_line_search(.false.)
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn .and. maxval(abs(f)) < 1.0d-8, &
            "adaptive solve did not converge on residual")
        if (test_name == "adaptive_backtrack") &
            call require(nfcn > ib%iter_count + 1, &
                "adaptive solve did not exercise backtracking")
        call solver%get_linear_solver(stored)
        select type (stored)
        type is (diagonal_solver)
            first_calls = stored%calls
            call require(first_calls >= 3, "insufficient forcing updates")
            call require(stored%tolerance_history(1) == initial, &
                "incorrect initial forcing")
            if (test_name == "adaptive_no_search") &
                call require(stored%tolerance_history(2) == maximum, &
                    "forcing cap was not applied after residual growth")
            do i = 2, first_calls
                expected = min(maximum, max(minimum, 0.9d0 * &
                    (stored%rhs_history(i) / &
                    stored%rhs_history(i-1))**1.5d0))
                call require(abs(stored%tolerance_history(i) - expected) < &
                    1.0d-14, "incorrect adaptive forcing update")
            end do
        class default
            call require(.false., "wrong adaptive linear solver type")
        end select
        x = 1.0d0
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn, "reused adaptive solver failed")
        call solver%get_linear_solver(stored)
        select type (stored)
        type is (diagonal_solver)
            call require(stored%tolerance_history(first_calls+1) == initial, &
                "forcing history was not reset between solves")
        class default
            call require(.false., "wrong reused linear solver type")
        end select
    case ("adaptive_stagnation")
        custom%mode = 4
        call solver%set_linear_solver(custom)
        call solver%set_var_tolerance(1.0d0)
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_chng .and. .not.ib%converge_on_fcn &
            .and. all(ieee_is_finite(f)), &
            "fixed mode changed its small-step behavior")
        x = 1.0d0
        call solver%set_use_adaptive_forcing(.true.)
        call solver%solve(fcn, x, f, ib, data)
        call require(all(ieee_is_nan(f)) .and. &
            .not.ib%converge_on_chng .and. .not.ib%converge_on_fcn, &
            "adaptive stagnation reported convergence")
    case ("adaptive_zero_root")
        x = 2.0d0
        call solver%set_fcn_tolerance(0.0d0)
        call solver%set_use_adaptive_forcing(.true.)
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn .and. ib%iter_count == 0 &
            .and. all(f == 0.0d0), "adaptive zero root not recognized")
    case ("adaptive_exact_step")
        x = 0.0d0
        call solver%set_linear_solver(custom)
        call solver%set_fcn_tolerance(0.0d0)
        call solver%set_use_adaptive_forcing(.true.)
        call solver%solve(fcn, x, f, ib, data)
        call require(ib%converge_on_fcn .and. ib%iter_count == 1 &
            .and. all(f == 0.0d0), "adaptive exact step not recognized")
    case ("adaptive_reject")
        custom%mode = 5
        call solver%set_linear_solver(custom)
        call solver%set_use_adaptive_forcing(.true.)
        call solver%solve(fcn, x, f, ib, data)
        call require(all(ieee_is_nan(f)) .and. nfcn == 1 .and. njac == 1, &
            "inaccurate adaptive linear solve was accepted")
        call require(.not.ib%converge_on_fcn .and. .not.ib%converge_on_chng, &
            "inaccurate adaptive linear solve reported convergence")
    case ("adaptive_bad_min", "adaptive_bad_initial", "adaptive_bad_max", &
        "adaptive_nan")
        initial = 0.1d0
        minimum = 0.01d0
        maximum = 0.9d0
        if (test_name == "adaptive_bad_min") minimum = 0.0d0
        if (test_name == "adaptive_bad_initial") initial = 0.001d0
        if (test_name == "adaptive_bad_max") maximum = 1.0d0
        if (test_name == "adaptive_nan") &
            initial = ieee_value(0.0d0, ieee_quiet_nan)
        call solver%set_forcing_parameters(initial, minimum, maximum)
    case ("custom_failure", "custom_inaccurate", "custom_nonfinite", &
        "custom_over_tolerance")
        if (test_name == "custom_failure") custom%mode = 1
        if (test_name == "custom_inaccurate") custom%mode = 2
        if (test_name == "custom_nonfinite") custom%mode = 3
        if (test_name == "custom_over_tolerance") custom%mode = 5
        call solver%set_linear_solver(custom)
        call solver%solve(fcn, x, f, ib, data)
        call require( &
            all(ieee_is_nan(f)), &
            "invalid custom solver result not reported" &
        )
        call require(.not.ib%converge_on_fcn .and. .not.ib%converge_on_chng, &
            "invalid custom solver result reported convergence")
        call require( &
            nfcn == 1 .and. njac == 1, &
            "invalid custom result was used" &
        )
    case ("zero_jacobian", "nonfinite_jacobian", "nonfinite_residual", "singular", &
        "unallocated_jacobian", "wrong_jacobian_shape", "malformed_jacobian")
        call solver%solve(fcn, x, f, ib, data)
        call require(all(ieee_is_nan(f)), "failed solve did not return NaN residual")
        call require(.not.ib%converge_on_fcn .and. .not.ib%converge_on_chng, &
            "failed solve reported convergence")
        if (test_name == "singular") then
            call solver%get_linear_solver(stored)
            select type (stored)
            type is (sparse_gmres_solver)
                call stored%get_last_solve_info(linear_info)
                call require(linear_info%status /= 0 .and. &
                    .not.linear_info%converged, &
                    "failed linear solve diagnostics reported success")
            class default
                call require(.false., "wrong default linear solver type")
            end select
        end if
    case ("nonfinite_initial")
        x(1) = ieee_value(0.0d0, ieee_quiet_nan)
        call solver%solve(fcn, x, f, ib, data)
        call require(all(ieee_is_nan(f)), "nonfinite initial point did not fail")
        call require(.not.ib%converge_on_fcn .and. njac == 0, "nonfinite initial point continued")
    case ("nonfinite_trial")
        x = 0.1d0
        call solver%solve(fcn, x, f, ib, data)
        call require(all(ieee_is_nan(f)), "nonfinite trial did not produce failure")
        call require(.not.ib%converge_on_fcn .and. .not.ib%converge_on_chng, &
            "nonfinite trial reported convergence")
        call require(ib%fcn_count == nfcn .and. nfcn <= solver%get_max_fcn_evals(), &
            "nonfinite trial exceeded the evaluation budget")
        call require(nfcn == 2, "nonfinite trial was repeatedly evaluated")
    case ("max_evaluations", "backtrack_budget")
        if (test_name == "backtrack_budget") then
            x = 0.1d0
            call solver%set_max_fcn_evals(2)
        else
            call solver%set_max_fcn_evals(1)
        end if
        call solver%solve(fcn, x, f, ib, data)
        call require(nfcn <= solver%get_max_fcn_evals() .and. ib%fcn_count == nfcn, &
            "function evaluation budget exceeded")
        call require(all(ieee_is_nan(f)), "budget exhaustion did not return NaNs")
    case ("missing_fcn")
        block
            type(vecfcn_helper) :: empty
            call solver%solve(empty, x, f)
        end block
    case ("sparse_disabled")
        call fcn%set_use_sparse(.false.)
        call solver%solve(fcn, x, f)
    case ("missing_jacobian")
        nullify(jac)
        call fcn%set_sparse_jacobian(jac)
        call fcn%set_use_sparse(.true.)
        call solver%solve(fcn, x, f)
    case ("nonsquare")
        call fcn%set_fcn(residual, n, n + 1)
        call solver%solve(fcn, x, f)
    case ("empty")
        call fcn%set_fcn(residual, 0, 0)
        call solver%solve(fcn, x(:0), f(:0))
    case ("bad_x")
        call solver%solve(fcn, x(:1), f)
    case ("bad_f")
        call solver%solve(fcn, x, f(:1))
    case ("bad_budget")
        call solver%set_max_fcn_evals(0)
        call solver%solve(fcn, x, f)
    case ("bad_search_budget")
        call ls%set_max_fcn_evals(0)
        call solver%set_line_search(ls)
        call solver%solve(fcn, x, f)
    case default
        print *, "Unknown case: ", trim(test_name)
        stop 1
    end select

    if (test_name == "missing_fcn" .or. test_name == "sparse_disabled" .or. &
        test_name == "missing_jacobian" .or. test_name == "nonsquare" .or. &
        test_name == "empty" .or. &
        test_name == "bad_x" .or. test_name == "bad_f" .or. &
        test_name == "bad_budget" .or. test_name == "bad_search_budget" .or. &
        test_name == "adaptive_bad_min" .or. &
        test_name == "adaptive_bad_initial" .or. &
        test_name == "adaptive_bad_max" .or. test_name == "adaptive_nan") then
        print *, "Invalid input unexpectedly returned"
        stop 1
    end if

contains
    subroutine require(condition, message)
        logical, intent(in) :: condition
        character(*), intent(in) :: message
        if (.not.condition) then
            print *, trim(message)
            stop 1
        end if
    end subroutine

    subroutine residual_fcn(x, f, args)
        real(real64), intent(in) :: x(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        integer :: i
        nfcn = nfcn + 1
        select type (args)
        type is (problem_data)
            select case (args%kind)
            case (1, 4, 5, 10, 11, 12, 13)
                f = x**2 - args%target
                if (args%kind == 10 .and. any(x > 1.0d0)) &
                    f = ieee_value(0.0d0, ieee_quiet_nan)
            case (2)
                do i = 1, size(x)
                    f(i) = 2.0d0 * (x(i) - 1.0d0)
                    if (i > 1) f(i) = f(i) - 0.5d0 * (x(i-1) - 1.0d0)
                    if (i < size(x)) f(i) = f(i) - 0.5d0 * (x(i+1) - 1.0d0)
                end do
            case (3)
                f = [x(1) + x(2) - 1.0d0, x(1) + x(2) - 2.0d0]
            case (6)
                f = ieee_value(0.0d0, ieee_quiet_nan)
            case (7)
                f = [1.0d-4 * (x(1) - 1.0d0), 1.0d4 * (x(2) - 1.0d0)]
            case (8)
                f = [x(1) + x(2) - 2.0d0, &
                    x(1) + (1.0d0 + 1.0d-6) * x(2) - (2.0d0 + 1.0d-6)]
            case (9)
                f = 1.0d155 * (x - 1.0d0)
            end select
        class default
            error stop 1
        end select
    end subroutine

    subroutine sparse_jacobian(x, matrix, args)
        real(real64), intent(in) :: x(:)
        type(csr_matrix), intent(out) :: matrix
        class(*), intent(in), optional :: args
        integer :: i, k, n
        njac = njac + 1
        n = size(x)
        select type (args)
        type is (problem_data)
            select case (args%kind)
            case (1, 4, 5, 10)
                matrix = create_empty_csr_matrix(n, n, n)
                do i = 1, n
                    matrix%row_indices(i) = i
                    matrix%column_indices(i) = i
                end do
                matrix%row_indices(n+1) = n+1
                matrix%values = 2.0d0 * x
                if (args%kind == 4) matrix%values = 0.0d0
                if (args%kind == 5) matrix%values = ieee_value(0.0d0, ieee_quiet_nan)
            case (2)
                matrix = create_empty_csr_matrix(n, n, 3*n-2)
                k = 1
                do i = 1, n
                    matrix%row_indices(i) = k
                    if (i > 1) then
                        matrix%column_indices(k) = i-1
                        matrix%values(k) = -0.5d0
                        k = k + 1
                    end if
                    matrix%column_indices(k) = i
                    matrix%values(k) = 2.0d0
                    k = k + 1
                    if (i < n) then
                        matrix%column_indices(k) = i+1
                        matrix%values(k) = -0.5d0
                        k = k + 1
                    end if
                end do
                matrix%row_indices(n+1) = k
            case (3)
                matrix = create_empty_csr_matrix(2, 2, 4)
                matrix%row_indices = [1, 3, 5]
                matrix%column_indices = [1, 2, 1, 2]
                matrix%values = 1.0d0
            case (7)
                matrix = create_empty_csr_matrix(2, 2, 2)
                matrix%row_indices = [1, 2, 3]
                matrix%column_indices = [1, 2]
                matrix%values = [1.0d-4, 1.0d4]
            case (8)
                matrix = create_empty_csr_matrix(2, 2, 4)
                matrix%row_indices = [1, 3, 5]
                matrix%column_indices = [1, 2, 1, 2]
                matrix%values = [1.0d0, 1.0d0, 1.0d0, 1.0d0 + 1.0d-6]
            case (9)
                matrix = create_empty_csr_matrix(n, n, n)
                do i = 1, n
                    matrix%row_indices(i) = i
                    matrix%column_indices(i) = i
                end do
                matrix%row_indices(n+1) = n+1
                matrix%values = 1.0d155
            case (11)
                return
            case (12)
                matrix = create_empty_csr_matrix(2, 3, 2)
                matrix%row_indices = [1, 2, 3]
                matrix%column_indices = [1, 2]
                matrix%values = 2.0d0
            case (13)
                matrix = create_empty_csr_matrix(2, 2, 2)
                matrix%row_indices = [1, 4, 3]
                matrix%column_indices = [1, 2]
                matrix%values = 2.0d0
            end select
        class default
            error stop 1
        end select
    end subroutine

    subroutine noargs_residual(x, f, args)
        real(real64), intent(in) :: x(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        f = x**2 - 4.0d0
    end subroutine

    subroutine noargs_jacobian(x, matrix, args)
        real(real64), intent(in) :: x(:)
        type(csr_matrix), intent(out) :: matrix
        class(*), intent(in), optional :: args
        integer :: i
        matrix = create_empty_csr_matrix(size(x), size(x), size(x))
        do i = 1, size(x)
            matrix%row_indices(i) = i
            matrix%column_indices(i) = i
        end do
        matrix%row_indices(size(x)+1) = size(x)+1
        matrix%values = 2.0d0 * x
    end subroutine
end program
