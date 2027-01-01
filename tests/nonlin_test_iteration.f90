! MIT License
!
! Copyright (c) 2017-2027 Jason Christopherson
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to deal
! in the Software without restriction, including without limitation the rights
! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is
! furnished to do so, subject to the following conditions:
!
! The above copyright notice and this permission notice shall be included in all
! copies or substantial portions of the Software.
!
! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
! IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
! SOFTWARE.
!
! nonlin_test_iteration.f90

! Tests that the iter_count, fcn_count, jacobian_count, and gradient_count
! fields of the iteration_behavior type agree with the number of times the
! solver actually evaluated the user-supplied function, Jacobian, derivative,
! or gradient.
module nonlin_test_iteration
    use iso_fortran_env
    use ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, ieee_is_negative, &
        ieee_value, ieee_quiet_nan
    use nonlin
    implicit none
    private
    public :: test_iteration_brent
    public :: test_iteration_newton_1var
    public :: test_newton_1var_returned_residual
    public :: test_iteration_newton
    public :: test_iteration_quasi_newton
    public :: test_iteration_least_squares
    public :: test_iteration_constrained_least_squares
    public :: test_iteration_nelder_mead
    public :: test_iteration_bfgs
    public :: test_convergence_history_storage
    public :: test_evaluation_budgets
    public :: test_fd_evaluation_budgets

    ! Number of times each user routine has been called since the last reset
    integer, save :: n_fcn = 0
    integer, save :: n_diff = 0
    integer, save :: n_jac = 0
    integer, save :: n_grad = 0
contains
    subroutine budget_residual(x, f, args)
        real(real64), intent(in) :: x(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        n_fcn = n_fcn + 1
        f(1) = x(1)**2 - 1.0d0
    end subroutine

    subroutine budget_jacobian(x, j, args)
        real(real64), intent(in) :: x(:)
        real(real64), intent(out) :: j(:,:)
        class(*), intent(in), optional :: args
        j(1,1) = 2.0d0 * x(1)
    end subroutine

    function budget_quadratic(x, args) result(f)
        real(real64), intent(in) :: x(:)
        class(*), intent(in), optional :: args
        real(real64) :: f
        n_fcn = n_fcn + 1
        f = 0.5d0 * sum((x - 1.0d0)**2)
    end function

    subroutine budget_gradient(x, g, args)
        real(real64), intent(in) :: x(:)
        real(real64), intent(out) :: g(:)
        class(*), intent(in), optional :: args
        g = x - 1.0d0
    end subroutine

    function budget_plateau(x, args) result(f)
        real(real64), intent(in) :: x(:)
        class(*), intent(in), optional :: args
        real(real64) :: f
        n_fcn = n_fcn + 1
        f = 1.0d0
        if (all(x == 0.0d0)) f = 0.0d0
    end function

    function test_evaluation_budgets() result(check)
        type(bfgs) :: optimizer
        type(nelder_mead) :: simplex, shrinking
        type(newton_solver) :: newton
        type(quasi_newton_solver) :: quasi
        type(least_squares_solver) :: least
        type(brent_solver) :: brent
        type(newton_1var_solver) :: scalar_newton
        type(fcnnvar_helper) :: objective
        type(vecfcn_helper) :: equations
        type(fcn1var_helper) :: scalar
        type(line_search) :: search
        class(line_search), allocatable :: saved_search
        type(iteration_behavior) :: ib
        type(value_pair) :: limits
        procedure(fcnnvar), pointer :: objective_fcn
        procedure(gradientfcn), pointer :: gradient
        procedure(vecfcn), pointer :: residual
        procedure(jacobianfcn), pointer :: jacobian
        procedure(fcn1var), pointer :: scalar_fcn, derivative
        real(real64) :: x(2), xv(1), fv(1), f, xs, trial(2)
        integer :: budget, mode
        logical :: check

        check = .false.
        objective_fcn => rosenbrock
        gradient => rosenbrock_grad
        call objective%set_fcn(objective_fcn, 2)
        call objective%set_gradient_fcn(gradient)
        call search%set_max_fcn_evals(10)
        call optimizer%set_line_search(search)
        do budget = 1, 3
            call optimizer%set_max_fcn_evals(budget)
            x = [-1.2d0, 1.0d0]
            call reset_counts()
            call optimizer%solve(objective, x, f, ib)
            if (n_fcn /= budget .or. ib%fcn_count /= n_fcn .or. &
                .not.ieee_is_nan(f)) then
                print *, "BFGS evaluation budget exceeded or misreported", budget, n_fcn, ib%fcn_count
                return
            end if
        end do
        call optimizer%get_line_search(saved_search)
        if (saved_search%get_max_fcn_evals() /= 10) return
        call search%set_max_fcn_evals(1)
        call optimizer%set_line_search(search)
        call optimizer%set_max_fcn_evals(10)
        x = [-1.2d0, 1.0d0]
        call reset_counts()
        call optimizer%solve(objective, x, f, ib)
        if (n_fcn /= 2 .or. ib%fcn_count /= 2 .or. &
            .not.ieee_is_nan(f)) return

        objective_fcn => budget_quadratic
        gradient => budget_gradient
        call objective%set_fcn(objective_fcn, 2)
        call objective%set_gradient_fcn(gradient)
        call optimizer%set_max_fcn_evals(2)
        x = 2.0d0
        call reset_counts()
        call optimizer%solve(objective, x, f, ib)
        if (n_fcn /= 2 .or. ib%fcn_count /= 2 .or. &
            .not.ib%converge_on_zero_diff .or. f /= 0.0d0) return
        call optimizer%set_use_line_search(.false.)
        call optimizer%set_max_fcn_evals(1)
        x = 2.0d0
        call reset_counts()
        call optimizer%solve(objective, x, f, ib)
        if (n_fcn /= 1 .or. ib%fcn_count /= 1 .or. &
            .not.ieee_is_nan(f)) return

        ! The initial value itself can exhaust a standalone search's budget.
        call search%set_max_fcn_evals(1)
        x = [-1.2d0, 1.0d0]
        call reset_counts()
        call search%search(objective, x, [1.0d0, 1.0d0], &
            [-1.0d0, -1.0d0], trial, fx = f, ib = ib)
        if (n_fcn /= 1 .or. ib%fcn_count /= 1 .or. &
            .not.ieee_is_nan(f) .or. any(trial /= x)) return
        call reset_counts()
        call search%search(objective, x, [1.0d0, 1.0d0], &
            [1.0d0, 1.0d0], trial, fx = f, ib = ib)
        if (n_fcn /= 1 .or. ib%fcn_count /= 1 .or. &
            .not.ieee_is_nan(f)) return

        objective_fcn => rosenbrock
        call objective%set_fcn(objective_fcn, 2)
        do budget = 1, 8
            call simplex%set_max_fcn_evals(budget)
            x = [-1.2d0, 1.0d0]
            call reset_counts()
            call simplex%solve(objective, x, f, ib)
            if (n_fcn /= budget .or. ib%fcn_count /= n_fcn) then
                print *, "Nelder-Mead evaluation budget exceeded or misreported", budget, n_fcn, ib%fcn_count
                return
            end if
        end do
        objective_fcn => budget_plateau
        call objective%set_fcn(objective_fcn, 2)
        call shrinking%set_tolerance(0.0d0)
        call shrinking%set_max_fcn_evals(7)
        x = 0.0d0
        call reset_counts()
        call shrinking%solve(objective, x, f, ib)
        if (n_fcn /= 7 .or. ib%fcn_count /= n_fcn) then
            print *, "Nelder-Mead shrink evaluation count is incorrect", n_fcn, ib%fcn_count
            return
        end if

        residual => budget_residual
        jacobian => budget_jacobian
        call equations%set_fcn(residual, 1, 1)
        call equations%set_jacobian(jacobian)
        do mode = 1, 3
            do budget = 1, 3
                xv = 0.1d0
                call reset_counts()
                select case (mode)
                case (1)
                    call newton%set_max_fcn_evals(budget)
                    call newton%solve(equations, xv, fv, ib)
                case (2)
                    call quasi%set_max_fcn_evals(budget)
                    call quasi%solve(equations, xv, fv, ib)
                case (3)
                    call least%set_max_fcn_evals(budget)
                    call least%solve(equations, xv, fv, ib)
                end select
                if (n_fcn > budget .or. ib%fcn_count /= n_fcn) then
                    print *, "Dense solver evaluation budget exceeded", mode, budget, n_fcn, ib%fcn_count
                    return
                end if
            end do
        end do
        do mode = 1, 2
            call newton%set_use_line_search(.false.)
            call quasi%set_use_line_search(.false.)
            xv = 0.1d0
            call reset_counts()
            if (mode == 1) then
                call newton%set_max_fcn_evals(1)
                call newton%solve(equations, xv, fv, ib)
            else
                call quasi%set_max_fcn_evals(1)
                call quasi%solve(equations, xv, fv, ib)
            end if
            if (n_fcn /= 1 .or. ib%fcn_count /= 1 .or. &
                .not.ieee_is_nan(fv(1))) return
        end do

        scalar_fcn => f_cubic
        derivative => df_cubic
        call scalar%set_fcn(scalar_fcn)
        call scalar%set_diff(derivative)
        limits = value_pair(0.0d0, 2.0d0)
        do budget = 1, 6
            call brent%set_max_fcn_evals(budget)
            call reset_counts()
            call brent%solve(scalar, xs, limits, f, ib)
            if (n_fcn > budget .or. ib%fcn_count /= n_fcn) return
            call scalar_newton%set_max_fcn_evals(budget)
            call reset_counts()
            call scalar_newton%solve(scalar, xs, limits, f, ib)
            if (n_fcn > budget .or. ib%fcn_count /= n_fcn) return
        end do
        limits = value_pair(2.0d0**(1.0d0 / 3.0d0), 2.0d0)
        call brent%set_max_fcn_evals(1)
        call reset_counts()
        call brent%solve(scalar, xs, limits, f, ib)
        if (n_fcn /= 1 .or. .not.ib%converge_on_fcn .or. &
            .not.ieee_is_finite(f)) return
        call scalar_newton%set_max_fcn_evals(1)
        call reset_counts()
        call scalar_newton%solve(scalar, xs, limits, f, ib)
        if (n_fcn /= 1 .or. .not.ib%converge_on_fcn .or. &
            .not.ieee_is_finite(f)) return
        limits = value_pair(0.0d0, 2.0d0 * 2.0d0**(1.0d0 / 3.0d0))
        call scalar_newton%set_max_fcn_evals(3)
        call reset_counts()
        call scalar_newton%solve(scalar, xs, limits, f, ib)
        if (n_fcn /= 3 .or. .not.ib%converge_on_fcn .or. &
            .not.ieee_is_finite(f)) return
        check = .true.
    end function

    function test_fd_evaluation_budgets() result(check)
        type(bfgs) :: optimizer
        type(newton_solver) :: newton
        type(quasi_newton_solver) :: quasi
        type(least_squares_solver) :: least
        type(constrained_least_squares_solver) :: constrained
        type(continuation_solver) :: continuation
        type(newton_1var_solver) :: scalar_newton
        type(fcnnvar_helper) :: objective
        type(vecfcn_helper) :: equations
        type(fcn1var_helper) :: scalar
        type(iteration_behavior) :: ib
        type(value_pair) :: limits
        procedure(fcnnvar), pointer :: objective_fcn
        procedure(vecfcn), pointer :: residual
        procedure(fcn1var), pointer :: scalar_fcn
        real(real64) :: x(2), f(2), value, xs, grad(2), jac(2,2)
        integer :: budget, mode, threads, count
        logical :: check, completed, exhausted

        check = .false.
        objective_fcn => budget_quadratic
        call objective%set_fcn(objective_fcn, 2)
        call optimizer%set_tolerance(1.0d-6)
        do budget = 1, 8
            call optimizer%set_max_fcn_evals(budget)
            x = 2.0d0
            call reset_counts()
            call optimizer%solve(objective, x, value, ib)
            if (n_fcn > budget .or. ib%fcn_count /= n_fcn) then
                print *, "BFGS FD count or budget incorrect", budget, n_fcn, ib%fcn_count
                return
            end if
            if (budget < 3 .and. (n_fcn /= 1 .or. ib%gradient_count /= 0)) return
            if (budget == 5 .and. (n_fcn /= 4 .or. &
                .not.ieee_is_nan(value))) return
            if (budget == 6 .and. (.not.ib%converge_on_zero_diff .or. &
                .not.ieee_is_finite(value))) return
        end do
        call optimizer%set_max_fcn_evals(2)
        x = 2.0d0
        call reset_counts()
        call optimizer%solve(objective, x)
        if (n_fcn /= 1) return
        objective_fcn => rosenbrock
        call objective%set_fcn(objective_fcn, 2)
        call optimizer%set_max_fcn_evals(20)
        x = [-1.2d0, 1.0d0]
        call reset_counts()
        call optimizer%solve(objective, x, value, ib)
        if (n_fcn /= ib%fcn_count .or. n_fcn > 20 .or. &
            n_fcn - 1 - 2 * ib%gradient_count < 2) then
            print *, "FD BFGS line-search trials were not counted", &
                n_fcn, ib%fcn_count, ib%gradient_count
            return
        end if

        objective_fcn => budget_quadratic
        call objective%set_fcn(objective_fcn, 2)
        x = 2.0d0
        call reset_counts()
        call objective%gradient(x, grad, max_fcn_evals = 2, &
            fcn_count = count, completed = completed)
        if (completed .or. count /= 0 .or. n_fcn /= 0) return
        call objective%gradient(x, grad, max_fcn_evals = 3, &
            fcn_count = count, completed = completed)
        if (.not.completed .or. count /= 3 .or. n_fcn /= 3) return

        residual => f_system
        call equations%set_fcn(residual, 2, 2)
        do threads = 1, 2
            call equations%set_thread_count(threads)
            x = [4.0d0, 2.0d0]
            call reset_counts()
            call equations%begin_evaluation_counting(2)
            call equations%jacobian(x, jac)
            call equations%end_evaluation_counting(count, exhausted)
            if (.not.exhausted .or. count /= 0 .or. n_fcn /= 0) return
            call equations%begin_evaluation_counting(3)
            call equations%jacobian(x, jac)
            call equations%end_evaluation_counting(count, exhausted)
            if (exhausted .or. count /= 3 .or. n_fcn /= 3) return

            do mode = 1, 6
                do budget = 1, 9
                    x = [4.0d0, 2.0d0]
                    call reset_counts()
                    select case (mode)
                    case (1)
                        call newton%set_max_fcn_evals(budget)
                        call newton%solve(equations, x, f, ib)
                    case (2)
                        call quasi%set_max_fcn_evals(budget)
                        call quasi%solve(equations, x, f, ib)
                    case (3)
                        call least%set_max_fcn_evals(budget)
                        call least%solve(equations, x, f, ib)
                    case (4)
                        call constrained%set_max_fcn_evals(budget)
                        call constrained%solve(equations, x, f, ib)
                    case (5, 6)
                        call continuation%set_use_pseudo_arclength(mode == 6)
                        call continuation%set_max_fcn_evals(budget)
                        call continuation%solve(equations, x, f, ib)
                    end select
                    if (n_fcn > budget .or. ib%fcn_count /= n_fcn) then
                        print *, "FD solver count or budget incorrect", &
                            threads, mode, budget, n_fcn, ib%fcn_count
                        return
                    end if
                    if (mode <= 4 .and. budget < 3 .and. n_fcn /= 1) return
                end do
            end do
        end do
        call equations%set_thread_count(1)
        do mode = 1, 4
            x = [4.0d0, 2.0d0]
            call reset_counts()
            select case (mode)
            case (1)
                call newton%set_max_fcn_evals(1000)
                call newton%solve(equations, x, f, ib)
            case (2)
                call quasi%set_max_fcn_evals(1000)
                call quasi%solve(equations, x, f, ib)
            case (3)
                call least%set_max_fcn_evals(1000)
                call least%solve(equations, x, f, ib)
            case (4)
                call constrained%set_max_fcn_evals(1000)
                call constrained%solve(equations, x, f, ib)
            end select
            if (n_fcn /= ib%fcn_count .or. n_fcn > 1000 .or. &
                .not.all(ieee_is_finite(f)) .or. maxval(abs(f)) > 1.0d-5) then
                print *, "FD solver failed with sufficient budget", mode, n_fcn, f
                return
            end if
        end do
        call newton%set_max_fcn_evals(2)
        x = [4.0d0, 2.0d0]
        call reset_counts()
        call newton%solve(equations, x, f)
        if (n_fcn /= 1 .or. .not.all(ieee_is_nan(f))) return

        scalar_fcn => f_cubic
        call scalar%set_fcn(scalar_fcn)
        limits = value_pair(0.0d0, 2.0d0)
        do budget = 1, 14
            call scalar_newton%set_max_fcn_evals(budget)
            call reset_counts()
            call scalar_newton%solve(scalar, xs, limits, value, ib)
            if (n_fcn > budget .or. ib%fcn_count /= n_fcn) then
                print *, "Scalar FD count or budget incorrect", budget, n_fcn, ib%fcn_count
                return
            end if
        end do
        call scalar_newton%set_max_fcn_evals(100)
        call reset_counts()
        call scalar_newton%solve(scalar, xs, limits, value, ib)
        if (n_fcn /= ib%fcn_count .or. n_fcn > 100 .or. &
            .not.ieee_is_finite(value) .or. abs(value) > 1.0d-6) return
        check = .true.
    end function

! ******************************************************************************
! USER ROUTINES
! ------------------------------------------------------------------------------
    ! f(x) = x**3 - 2, SOLUTION: x = 2**(1/3)
    function f_cubic(x, args) result(f)
        real(real64), intent(in) :: x
        class(*), intent(in), optional :: args
        real(real64) :: f
        n_fcn = n_fcn + 1
        f = x**3 - 2.0d0
    end function

    ! f'(x) = 3x**2
    function df_cubic(x, args) result(df)
        real(real64), intent(in) :: x
        class(*), intent(in), optional :: args
        real(real64) :: df
        n_diff = n_diff + 1
        df = 3.0d0 * x**2
    end function

    function df_zero(x, args) result(df)
        !! Forces the safeguarded solver to use bisection.
        real(real64), intent(in) :: x
            !! Scalar argument.
        class(*), intent(in), optional :: args
            !! Unused callback context.
        real(real64) :: df
            !! Zero derivative.
        n_diff = n_diff + 1
        df = 0.0d0
    end function

    ! Two-equation system, SOLUTION: (5, 3)
    subroutine f_system(x, f, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
!$omp atomic update
        n_fcn = n_fcn + 1
        f(1) = x(1)**2 + x(2)**2 - 34.0d0
        f(2) = x(1)**2 - 2.0d0 * x(2)**2 - 7.0d0
    end subroutine

    ! Jacobian of f_system
    subroutine j_system(x, j, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:,:) :: j
        class(*), intent(in), optional :: args
        n_jac = n_jac + 1
        j = 2.0d0 * reshape([x(1), x(1), x(2), -2.0d0 * x(2)], [2, 2])
    end subroutine

    ! Rosenbrock function, SOLUTION: (1, 1)
    function rosenbrock(x, args) result(f)
        real(real64), intent(in), dimension(:) :: x
        class(*), intent(in), optional :: args
        real(real64) :: f
        n_fcn = n_fcn + 1
        f = 1.0d2 * (x(2) - x(1)**2)**2 + (x(1) - 1.0d0)**2
    end function

    ! Gradient of the Rosenbrock function
    subroutine rosenbrock_grad(x, g, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:) :: g
        class(*), intent(in), optional :: args
        n_grad = n_grad + 1
        g(1) = -4.0d2 * x(1) * (x(2) - x(1)**2) - 2.0d0 * (1.0d0 - x(1))
        g(2) = 2.0d2 * (x(2) - x(1)**2)
    end subroutine

! ******************************************************************************
! HELPER ROUTINES
! ------------------------------------------------------------------------------
    ! Resets all call counters.
    subroutine reset_counts()
        n_fcn = 0
        n_diff = 0
        n_jac = 0
        n_grad = 0
    end subroutine

    ! Checks the iteration_behavior fields against the number of calls made to
    ! the user routines.
    function counts_ok(ib, nfcn, njac, ngrad) result(ok)
        type(iteration_behavior), intent(in) :: ib
        integer, intent(in) :: nfcn, njac, ngrad
        logical :: ok
        type(convergence_history) :: history

        history = ib%get_convergence_history()
        ok = ib%fcn_count == nfcn .and. ib%jacobian_count == njac .and. &
            ib%gradient_count == ngrad .and. ib%iter_count >= 1
        ok = ok .and. allocated(history%log_residual) .and. &
            allocated(history%log_step_change) .and. allocated(history%log_gradient)
        if (ok) then
            ok = size(history%log_residual) > 0
            ok = ok .and. size(history%log_residual) == size(history%log_step_change)
            ok = ok .and. size(history%log_residual) == size(history%log_gradient)
            ok = ok .and. .not.any(ieee_is_nan(history%log_residual))
        end if
    end function

    subroutine report(name, ib)
        character(len = *), intent(in) :: name
        type(iteration_behavior), intent(in) :: ib
        print *, "Iteration count check failed: ", name
        print *, "  ib iter/fcn/jac/grad: ", ib%iter_count, ib%fcn_count, &
            ib%jacobian_count, ib%gradient_count
        print *, "  calls fcn/diff/jac/grad: ", n_fcn, n_diff, n_jac, n_grad
    end subroutine

! ******************************************************************************
! TESTS
! ------------------------------------------------------------------------------
    function test_iteration_brent() result(check)
        ! Local Variables
        type(brent_solver) :: solver
        type(fcn1var_helper) :: obj
        procedure(fcn1var), pointer :: fcn
        type(iteration_behavior) :: ib
        type(value_pair) :: limits
        real(real64) :: x, f
        logical :: check

        ! Parameters
        real(real64), parameter :: root = 1.2599210498948732d0
        real(real64), parameter :: tol = 1.0d-6

        ! Initialization
        fcn => f_cubic
        call obj%set_fcn(fcn)
        limits%x1 = 0.0d0
        limits%x2 = 2.0d0
        call reset_counts()

        ! Solve
        call solver%solve(obj, x, limits, f, ib)

        ! Test
        check = abs(x - root) < tol .and. counts_ok(ib, n_fcn, n_jac, n_grad)
        if (.not.check) then
            call report("Brent", ib)
            print *, "  root: ", x
        end if
    end function

! ------------------------------------------------------------------------------
    function test_iteration_newton_1var() result(check)
        ! Local Variables
        type(newton_1var_solver) :: solver
        type(fcn1var_helper) :: obj
        procedure(fcn1var), pointer :: fcn, diff
        type(iteration_behavior) :: ib
        type(value_pair) :: limits
        real(real64) :: x, f
        logical :: check

        ! Parameters
        real(real64), parameter :: root = 1.2599210498948732d0
        real(real64), parameter :: tol = 1.0d-6

        ! Initialization
        fcn => f_cubic
        diff => df_cubic
        call obj%set_fcn(fcn)
        call obj%set_diff(diff)
        limits%x1 = 0.0d0
        limits%x2 = 2.0d0
        call reset_counts()

        ! Solve
        call solver%solve(obj, x, limits, f, ib)

        ! Test - the derivative routine is the Jacobian for a 1-variable problem
        check = abs(x - root) < tol .and. counts_ok(ib, n_fcn, n_diff, n_grad)
        if (.not.check) then
            call report("Newton (1 variable)", ib)
            print *, "  root: ", x
        end if
    end function

! ------------------------------------------------------------------------------
    function test_newton_1var_returned_residual() result(check)
        !! Checks the final residual on both small-step exit paths.
        type(newton_1var_solver) :: solver
        type(fcn1var_helper) :: obj, fd_obj
        procedure(fcn1var), pointer :: fcn, diff
        type(iteration_behavior) :: ib
        type(value_pair) :: limits
        real(real64) :: x, f
        integer :: mode
        logical :: check

        check = .true.
        fcn => f_cubic
        diff => df_cubic
        call obj%set_fcn(fcn)
        call obj%set_diff(diff)
        call fd_obj%set_fcn(fcn)
        call solver%set_fcn_tolerance(1.0d-14)
        call solver%set_var_tolerance(1.0d-2)
        limits%x1 = 0.0d0
        limits%x2 = 2.0d0
        do mode = 1, 2
            call reset_counts()
            if (mode == 1) then
                call solver%solve(obj, x, limits, f, ib)
            else
                call solver%solve(fd_obj, x, limits, f, ib)
            end if
            if (.not.ib%converge_on_chng .or. .not.ieee_is_finite(f) .or. &
                abs(f - (x**3 - 2.0d0)) > 1.0d-14) then
                check = .false.
                print *, "Scalar Newton returned a stale small-step residual"
            end if
            if (mode == 1) then
                if (ib%fcn_count /= n_fcn .or. &
                    ib%jacobian_count /= n_diff) check = .false.
            else
                if (ib%fcn_count /= n_fcn) check = .false.
            end if
        end do

        call solver%solve(obj, x, limits, f)
        if (.not.ieee_is_finite(f) .or. &
            abs(f - (x**3 - 2.0d0)) > 1.0d-14) then
            check = .false.
            print *, "Scalar Newton residual is stale without statistics"
        end if

        diff => df_zero
        call obj%set_diff(diff)
        call solver%set_var_tolerance(1.1d0)
        call solver%set_diff_tolerance(0.0d0)
        limits%x1 = -2.0d0
        limits%x2 = 2.0d0
        call reset_counts()
        call solver%solve(obj, x, limits, f, ib)
        if (.not.ib%converge_on_chng .or. .not.ieee_is_finite(f) .or. &
            abs(x - 1.0d0) > 1.0d-14 .or. &
            abs(f - (x**3 - 2.0d0)) > 1.0d-14 .or. &
            ib%fcn_count /= n_fcn .or. ib%jacobian_count /= n_diff) then
            check = .false.
            print *, "Scalar Newton returned a stale bisection residual"
        end if
    end function

! ------------------------------------------------------------------------------
    function test_iteration_newton() result(check)
        ! Local Variables
        type(newton_solver) :: solver
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2)
        logical :: check, good
        integer :: i

        ! Parameters
        real(real64), parameter :: tol = 1.0d-6

        ! Initialization
        check = .true.
        fcn => f_system
        jac => j_system
        call obj%set_fcn(fcn, 2, 2)
        call obj%set_jacobian(jac)

        ! Solve with and without a line search
        do i = 1, 2
            call solver%set_use_line_search(i == 1)
            x = [4.0d0, 2.0d0]
            call reset_counts()
            call solver%solve(obj, x, f, ib)
            good = maxval(abs(x - [5.0d0, 3.0d0])) < tol
            good = good .and. counts_ok(ib, n_fcn, n_jac, n_grad)
            if (.not.good) then
                check = .false.
                call report("Newton, line search = " // merge("on ", "off", i == 1), ib)
            end if
        end do
    end function

! ------------------------------------------------------------------------------
    function test_iteration_quasi_newton() result(check)
        ! Local Variables
        type(quasi_newton_solver) :: solver
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2)
        logical :: check, good
        integer :: i

        ! Parameters
        real(real64), parameter :: tol = 1.0d-6

        ! Initialization
        check = .true.
        fcn => f_system
        jac => j_system
        call obj%set_fcn(fcn, 2, 2)
        call obj%set_jacobian(jac)

        ! Solve with and without a line search
        do i = 1, 2
            call solver%set_use_line_search(i == 1)
            x = [4.0d0, 2.0d0]
            call reset_counts()
            call solver%solve(obj, x, f, ib)
            good = maxval(abs(x - [5.0d0, 3.0d0])) < tol
            good = good .and. counts_ok(ib, n_fcn, n_jac, n_grad)
            if (.not.good) then
                check = .false.
                call report("Quasi-Newton, line search = " // merge("on ", "off", i == 1), ib)
            end if
        end do
    end function

! ------------------------------------------------------------------------------
    function test_iteration_least_squares() result(check)
        ! Local Variables
        type(least_squares_solver) :: solver
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2)
        logical :: check

        ! Parameters
        real(real64), parameter :: tol = 1.0d-6

        ! Initialization
        fcn => f_system
        jac => j_system
        call obj%set_fcn(fcn, 2, 2)
        call obj%set_jacobian(jac)
        x = [4.0d0, 2.0d0]
        call reset_counts()

        ! Solve
        call solver%solve(obj, x, f, ib)

        ! Test
        check = maxval(abs(x - [5.0d0, 3.0d0])) < tol
        check = check .and. counts_ok(ib, n_fcn, n_jac, n_grad)
        if (.not.check) then
            call report("Least squares", ib)
            print *, "  solution: ", x
        end if
    end function

! ------------------------------------------------------------------------------
    function test_iteration_constrained_least_squares() result(check)
        ! Local Variables
        type(constrained_least_squares_solver) :: solver
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2)
        logical :: check

        ! Parameters
        real(real64), parameter :: tol = 1.0d-6

        ! Initialization
        fcn => f_system
        jac => j_system
        call obj%set_fcn(fcn, 2, 2)
        call obj%set_jacobian(jac)
        call solver%set_lower_limits([0.0d0, 0.0d0])
        call solver%set_upper_limits([10.0d0, 10.0d0])
        x = [4.0d0, 2.0d0]
        call reset_counts()

        ! Solve
        call solver%solve(obj, x, f, ib)

        ! Test
        check = maxval(abs(x - [5.0d0, 3.0d0])) < tol
        check = check .and. counts_ok(ib, n_fcn, n_jac, n_grad)
        if (.not.check) then
            call report("Constrained least squares", ib)
            print *, "  solution: ", x
        end if
    end function

! ------------------------------------------------------------------------------
    function test_iteration_nelder_mead() result(check)
        ! Local Variables
        type(nelder_mead) :: solver
        type(fcnnvar_helper) :: obj
        procedure(fcnnvar), pointer :: fcn
        type(iteration_behavior) :: ib
        real(real64) :: x(2), fout
        logical :: check

        ! Parameters
        real(real64), parameter :: tol = 1.0d-3

        ! Initialization
        fcn => rosenbrock
        call obj%set_fcn(fcn, 2)
        x = [-1.2d0, 1.0d0]
        call reset_counts()

        ! Solve
        call solver%solve(obj, x, fout, ib)

        ! Test - Nelder-Mead uses no derivative information
        check = maxval(abs(x - [1.0d0, 1.0d0])) < tol
        check = check .and. counts_ok(ib, n_fcn, 0, 0)
        if (.not.check) then
            call report("Nelder-Mead", ib)
            print *, "  solution: ", x
        end if
    end function

! ------------------------------------------------------------------------------
    function test_iteration_bfgs() result(check)
        ! Local Variables
        type(bfgs) :: solver
        type(fcnnvar_helper) :: obj
        procedure(fcnnvar), pointer :: fcn
        procedure(gradientfcn), pointer :: grad
        type(iteration_behavior) :: ib
        real(real64) :: x(2), fout
        logical :: check

        ! Parameters
        real(real64), parameter :: tol = 1.0d-5

        ! Initialization
        fcn => rosenbrock
        grad => rosenbrock_grad
        call obj%set_fcn(fcn, 2)
        call obj%set_gradient_fcn(grad)
        x = 0.0d0
        call reset_counts()

        ! Solve
        call solver%solve(obj, x, fout, ib)

        ! Test - BFGS uses gradient information but no Jacobian
        check = maxval(abs(x - [1.0d0, 1.0d0])) < tol
        check = check .and. counts_ok(ib, n_fcn, 0, n_grad)
        if (.not.check) then
            call report("BFGS", ib)
            print *, "  solution: ", x
        end if
    end function

! ------------------------------------------------------------------------------
    function test_convergence_history_storage() result(check)
        type(iteration_behavior) :: ib
        type(convergence_history) :: history, copy
        real(real64) :: nan
        integer :: i
        logical :: check

        nan = ieee_value(0.0d0, ieee_quiet_nan)
        check = .true.

        ! History access before initialization should safely return empty arrays.
        history = ib%get_convergence_history()
        check = allocated(history%log_residual) .and. &
            allocated(history%log_step_change) .and. allocated(history%log_gradient)
        check = check .and. size(history%log_residual) == 0
        check = check .and. size(history%log_step_change) == 0
        check = check .and. size(history%log_gradient) == 0

        ! Exceed the initial capacity and verify that growth preserves prior
        ! records. Zero metrics map to negative infinity; missing metrics stay NaN.
        call ib%initialize(2)
        call ib%log_iteration(100.0d0, 10.0d0, 1.0d0)
        call ib%log_iteration(0.0d0, 0.0d0, nan)
        do i = 3, 5
            call ib%log_iteration(real(i, real64), real(i, real64), real(i, real64))
        end do
        history = ib%get_convergence_history()
        check = check .and. size(history%log_residual) == 5
        check = check .and. all(shape(history%log_residual) == [5])
        check = check .and. abs(history%log_residual(1) - 2.0d0) < 1.0d-12
        check = check .and. abs(history%log_step_change(1) - 1.0d0) < 1.0d-12
        check = check .and. abs(history%log_gradient(1)) < 1.0d-12
        check = check .and. ieee_is_negative(history%log_residual(2)) .and. &
            .not.ieee_is_finite(history%log_residual(2))
        check = check .and. ieee_is_negative(history%log_step_change(2)) .and. &
            .not.ieee_is_finite(history%log_step_change(2))
        check = check .and. ieee_is_nan(history%log_gradient(2))

        ! The getter returns an independent snapshot rather than exposing the
        ! solver's private backing arrays.
        history%log_residual(1) = -99.0d0
        copy = ib%get_convergence_history()
        check = check .and. abs(copy%log_residual(1) - 2.0d0) < 1.0d-12

        ! Explicit initialization resets the record count and reallocates.
        call ib%initialize(1)
        history = ib%get_convergence_history()
        check = check .and. size(history%log_residual) == 0
        call ib%log_iteration(1.0d0, 1.0d0, 1.0d0)
        history = ib%get_convergence_history()
        check = check .and. size(history%log_residual) == 1
        if (.not.check) print *, "Convergence history storage test failed."
    end function

! ------------------------------------------------------------------------------
end module
