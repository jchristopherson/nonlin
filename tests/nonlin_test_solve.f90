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
! nonlin_test_solve.f90

module nonlin_test_solve
    use iso_fortran_env
    use nonlin
    use, intrinsic :: ieee_arithmetic
    use autodiff, only : dual, vector_function, assignment(=), &
        operator(+), operator(-), operator(*), operator(**)
    implicit none
    private
    public :: test_quasinewton_1
    public :: test_quasinewton_2
    public :: test_quasinewton_3
    public :: test_quasinewton_4
    public :: test_newton_1
    public :: test_newton_2
    public :: test_newton_3
    public :: test_newton_4
    public :: test_least_squares_1
    public :: test_least_squares_2
    public :: test_least_squares_3
    public :: test_least_squares_4
    public :: test_least_squares_damped_step
    public :: test_least_squares_qr
    public :: test_least_squares_empty
    public :: test_brent_1
    public :: test_brent_2
    public :: test_newton_1var_1
    public :: test_newton_1var_2
    public :: test_scalar_solver_edge_cases
    public :: test_constrained_least_squares_1
    public :: test_constrained_least_squares_2
    public :: test_constrained_least_squares_3
    public :: test_constrained_least_squares_4
    public :: test_constrained_least_squares_bounds
    public :: test_constrained_trust_region
    public :: test_constrained_projected_gradient
    public :: test_vector_solvers_ad
    public :: test_vector_solver_robustness
    public :: test_newton_line_search
    public :: test_newton_line_search_invalid
    integer :: vector_ad_calls = 0, vector_jac_calls = 0
    integer :: newton_line_search_calls = 0
    integer :: constrained_trial_count = 0
    real(real64) :: constrained_first_trial(2), constrained_later_trial
    type :: least_squares_linear_problem
        real(real64) :: a(5,3), b(5)
    end type
contains
    subroutine constrained_gradient_fcn(x, f, args)
        !! Evaluates a linear residual with an optional constant residual.
        real(real64), intent(in), dimension(:) :: x
            !! Current solution estimate.
        real(real64), intent(out), dimension(:) :: f
            !! Residual vector.
        class(*), intent(in), optional :: args
            !! Real-valued target for the linear residual.

        select type (args)
        type is (real(real64))
            f(1) = x(1) - args
        class default
            error stop "Missing projected-gradient test target"
        end select
        if (size(f) > 1) f(2) = 1.0d0
    end subroutine

! ------------------------------------------------------------------------------
    subroutine constrained_gradient_jac(x, jac, args)
        !! Evaluates the Jacobian of the projected-gradient test problem.
        real(real64), intent(in), dimension(:) :: x
            !! Current solution estimate.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Residual Jacobian.
        class(*), intent(in), optional :: args
            !! Unused callback data.

        jac = 0.0d0
        jac(1,1) = 1.0d0
    end subroutine

! ------------------------------------------------------------------------------
    function test_constrained_projected_gradient() result(rst)
        !! Checks projected stationarity and nonstationary small reductions.
        type(vecfcn_helper) :: equations
        type(constrained_least_squares_solver) :: solver
        type(iteration_behavior) :: ib
        procedure(vecfcn), pointer :: callback
        procedure(jacobianfcn), pointer :: jacobian_callback
        real(real64) :: x(1), f(2)
        logical :: rst

        rst = .false.
        callback => constrained_gradient_fcn
        jacobian_callback => constrained_gradient_jac
        call equations%set_fcn(callback, 1, 1)
        call equations%set_jacobian(jacobian_callback)
        call solver%set_lower_limits([0.0d0])
        call solver%set_upper_limits([1.0d0])
        call solver%set_max_fcn_evals(2)

        ! A tiny accepted reduction must not certify a nonstationary point.
        call solver%set_trust_region_radius(1.0d-9)
        x = 0.5d0
        call solver%solve(equations, x, f(1:1), ib, args = 2.0d0)
        if (ib%converge_on_fcn .or. ib%converge_on_chng .or. &
            ib%converge_on_zero_diff .or. .not.ieee_is_nan(f(1))) then
            print *, "Nonstationary small reduction reported convergence"
            return
        end if

        ! A small accepted step also requires projected stationarity.
        call solver%set_trust_region_radius(0.1d0)
        call solver%set_var_tolerance(1.0d0)
        x = 0.5d0
        call solver%solve(equations, x, f(1:1), ib, args = 2.0d0)
        if (ib%converge_on_fcn .or. ib%converge_on_chng .or. &
            ib%converge_on_zero_diff .or. .not.ieee_is_nan(f(1))) then
            print *, "Nonstationary small step reported convergence"
            return
        end if
        call solver%set_var_tolerance(1.0d-12)

        ! The final accepted step reaches an upper-bound minimum with f /= 0.
        call solver%set_trust_region_radius(1.0d0)
        x = 0.5d0
        call solver%solve(equations, x, f(1:1), ib, args = 2.0d0)
        if (.not.(ib%converge_on_fcn .or. ib%converge_on_chng .or. &
            ib%converge_on_zero_diff) .or. abs(x(1) - 1.0d0) > 1.0d-12 &
            .or. abs(f(1) + 1.0d0) > 1.0d-12) then
            print *, "Upper-bound stationarity was not detected"
            return
        end if

        ! A lower-bound minimum can be stationary before taking any step.
        x = 0.0d0
        call solver%solve(equations, x, f(1:1), ib, args = -1.0d0)
        if (.not.ib%converge_on_zero_diff .or. abs(f(1) - 1.0d0) > &
            1.0d-12) then
            print *, "Lower-bound stationarity was not detected"
            return
        end if

        ! An interior least-squares minimum need not have zero residual.
        call equations%set_fcn(callback, 2, 1)
        call equations%set_jacobian(jacobian_callback)
        x = 0.5d0
        call solver%solve(equations, x, f, ib, args = 0.5d0)
        if (.not.ib%converge_on_zero_diff .or. &
            maxval(abs(f - [0.0d0, 1.0d0])) > 1.0d-12) then
            print *, "Interior stationarity was not detected"
            return
        end if

        ! Gradient components use the documented variable scale.
        call equations%set_fcn(callback, 1, 1)
        call equations%set_jacobian(jacobian_callback)
        call solver%set_lower_limits([-2000.0d0])
        call solver%set_upper_limits([2000.0d0])
        call solver%set_max_fcn_evals(1)
        call solver%set_gradient_tolerance(5.0d-4)
        x = 1000.0d0
        call solver%solve(equations, x, f(1:1), ib, args = 1001.0d0)
        if (ib%converge_on_fcn .or. ib%converge_on_chng .or. &
            ib%converge_on_zero_diff .or. .not.ieee_is_nan(f(1))) then
            print *, "Projected gradient exceeded tolerance"
            return
        end if
        call solver%set_gradient_tolerance(2.0d-3)
        x = 1000.0d0
        call solver%solve(equations, x, f(1:1), ib, args = 1001.0d0)
        if (.not.ib%converge_on_zero_diff .or. ib%fcn_count /= 1 .or. &
            abs(f(1) + 1.0d0) > 1.0d-12) then
            print *, "Scaled projected gradient was not detected"
            return
        end if
        rst = .true.
    end function

! ------------------------------------------------------------------------------
    subroutine constrained_trust_fcn(x, f, args)
        !! Evaluates the linear dogleg and narrow-valley test problems.
        real(real64), intent(in), dimension(:) :: x
            !! Current solution estimate.
        real(real64), intent(out), dimension(:) :: f
            !! Residual vector.
        class(*), intent(in), optional :: args
            !! Unused callback data.

        constrained_trial_count = constrained_trial_count + 1
        if (size(x) == 2) then
            if (constrained_trial_count == 2) constrained_first_trial = x
            f = [x(1) - 1.0d0, 3.0d0 * (x(2) - 1.5d0)]
        else
            if (constrained_trial_count == 13) constrained_later_trial = x(1)
            f(1) = 1.0d0 - x(1) + 50000.0d0 * x(1)**2
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine constrained_trust_jac(x, jac, args)
        !! Evaluates the exact Jacobian of the trust-region test problems.
        real(real64), intent(in), dimension(:) :: x
            !! Current solution estimate.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Residual Jacobian.
        class(*), intent(in), optional :: args
            !! Unused callback data.

        jac = 0.0d0
        if (size(x) == 2) then
            jac(1,1) = 1.0d0
            jac(2,2) = 3.0d0
        else
            jac(1,1) = -1.0d0 + 100000.0d0 * x(1)
        end if
    end subroutine

! ------------------------------------------------------------------------------
    function test_constrained_trust_region() result(rst)
        !! Checks scaled dogleg interpolation and rejected-step radius updates.
        type(vecfcn_helper) :: equations
        type(constrained_least_squares_solver) :: solver
        procedure(vecfcn), pointer :: callback
        procedure(jacobianfcn), pointer :: jacobian_callback
        real(real64) :: x(2), f(2), step(2)
        real(real64) :: x1(1), f1(1)
        type(iteration_behavior) :: ib
        integer :: budget
        logical :: rst

        rst = .false.
        callback => constrained_trust_fcn
        jacobian_callback => constrained_trust_jac
        call equations%set_fcn(callback, 2, 2)
        call equations%set_jacobian(jacobian_callback)
        call solver%set_lower_limits([0.0d0, 0.0d0])
        call solver%set_upper_limits([10.0d0, 10.0d0])
        call solver%set_trust_region_radius(2.5d0)
        call solver%set_max_fcn_evals(2)
        x = [0.25d0, 0.5d0]
        constrained_trial_count = 0
        constrained_first_trial = -1.0d0
        call solver%solve(equations, x, f)
        step = constrained_first_trial - [0.25d0, 0.5d0]
        if (constrained_trial_count < 2 .or. &
            abs(norm2(step * [4.0d0, 2.0d0]) - 2.5d0) > 1.0d-10 .or. &
            maxval(abs(step - [0.3726593629321158d0, &
                1.0034938947876655d0])) > 1.0d-10) then
            print *, "Scaled dogleg step is incorrect:", step
            return
        end if

        call equations%set_fcn(callback, 1, 1)
        call equations%set_jacobian(jacobian_callback)
        call solver%set_lower_limits([-1.0d0])
        call solver%set_upper_limits([1.0d0])
        call solver%set_trust_region_radius(0.05d0)
        do budget = 2, 3
            call solver%set_max_fcn_evals(budget)
            x1 = 0.0d0
            constrained_trial_count = 0
            call solver%solve(equations, x1, f1, ib)
            if (constrained_trial_count /= budget .or. &
                ib%fcn_count /= constrained_trial_count .or. &
                .not.ieee_is_nan(f1(1))) then
                print *, "Constrained backtracking exceeded its budget", budget, &
                    constrained_trial_count, ib%fcn_count
                return
            end if
        end do
        call solver%set_max_fcn_evals(13)
        x1 = 0.0d0
        constrained_trial_count = 0
        constrained_later_trial = -1.0d0
        call solver%solve(equations, x1, f1)
        if (constrained_trial_count < 13 .or. &
            abs(constrained_later_trial - 0.00625d0) > 1.0d-12) then
            print *, "Rejected step did not shrink radius:", &
                constrained_later_trial
            return
        end if
        rst = .true.
    end function

! ------------------------------------------------------------------------------
    subroutine newton_line_search_fcn(x, f, args)
        real(real64), intent(in) :: x(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        real(real64) :: target

        target = 1.0d0
        if (present(args)) then
            select type (args)
            type is (real(real64))
                target = args
            end select
        end if
        newton_line_search_calls = newton_line_search_calls + 1
        f(1) = x(1)**2 - target
    end subroutine

    function test_newton_line_search() result(rst)
        type(line_search) :: ls
        type(vecfcn_helper) :: fcn
        type(iteration_behavior) :: general_ib, newton_ib
        procedure(vecfcn), pointer :: callback
        real(real64) :: xold(1), dir(1), grad(1), x(1), xref(1), &
            fvec(1), fref(1), fx, fxref, fold, beta
        logical :: rst
        integer :: calls

        rst = .false.
        callback => newton_line_search_fcn
        call fcn%set_fcn(callback, 1, 1)
        call ls%set_scaling_factor(0.5d0)
        xold = [0.1d0]
        dir = [4.95d0]
        grad = [-0.198d0]

        call ls%set_max_fcn_evals(1)
        newton_line_search_calls = 0
        call ls%search(fcn, xold, grad, dir, x, fvec, fx = fx, &
            ib = newton_ib)
        if (newton_line_search_calls /= 1 .or. newton_ib%fcn_count /= 1 .or. &
            .not.ieee_is_nan(fx) .or. any(x /= xold)) then
            print *, "Vector line search exceeded its initial-value budget"
            return
        end if
        call ls%set_max_fcn_evals(100)
        newton_line_search_calls = 0
        call ls%search(fcn, xold, grad, dir, xref, fref, fx = fxref, &
            ib = general_ib, args = 1.0d0)
        if (general_ib%iter_count <= 1 .or. &
            general_ib%fcn_count /= newton_line_search_calls) then
            print *, "General line search did not backtrack as expected"
            return
        end if
        newton_line_search_calls = 0
        call ls%search_newton(fcn, xold, dir, x, fvec, fx = fx, &
            ib = newton_ib, args = 1.0d0)
        if (newton_ib%fcn_count /= newton_line_search_calls .or. &
            newton_ib%iter_count /= general_ib%iter_count .or. &
            newton_ib%fcn_count /= general_ib%fcn_count .or. &
            maxval(abs(x - xref)) > 1.0d-12 .or. &
            maxval(abs(fvec - fref)) > 1.0d-12 .or. &
            abs(fx - fxref) > 1.0d-12) then
            print *, "Exact Newton backtracking differs from general search"
            return
        end if

        beta = 0.1d0
        dir = beta * dir
        fold = 0.5d0 * (xold(1)**2 - 1.0d0)**2
        call ls%search(fcn, xold, grad, dir, xref, fref, fold, fxref, &
            general_ib, args = 1.0d0)
        newton_line_search_calls = 0
        call ls%search_newton(fcn, xold, dir, x, fvec, fold, fx, &
            newton_ib, args = 1.0d0, step_scale = beta)
        if (newton_ib%iter_count /= 1 .or. newton_ib%fcn_count /= 1 .or. &
            newton_line_search_calls /= 1 .or. &
            abs(x(1) - 0.595d0) > 1.0d-12 .or. &
            maxval(abs(x - xref)) > 1.0d-12 .or. &
            maxval(abs(fvec - fref)) > 1.0d-12 .or. &
            abs(fx - fxref) > 1.0d-12) then
            print *, "Scaled exact Newton search used the wrong slope"
            return
        end if
        call ls%search_directional(fcn, xold, dir, dot_product(grad, dir), &
            x, fvec, fold, fx, newton_ib, args = 1.0d0)
        if (newton_ib%iter_count /= general_ib%iter_count .or. &
            maxval(abs(x - xref)) > 1.0d-12 .or. &
            maxval(abs(fvec - fref)) > 1.0d-12 .or. &
            abs(fx - fxref) > 1.0d-12) then
            print *, "Directional-slope search differs from gradient search"
            return
        end if
        dir = [0.2d0]
        call ls%search_directional(fcn, xold, dir, dot_product(grad, dir), &
            x, fvec, fold, fx, newton_ib, args = 1.0d0)
        if (newton_ib%iter_count /= 1 .or. abs(x(1) - 0.3d0) > 1.0d-12) then
            print *, "Directional search did not use the supplied inexact slope"
            return
        end if

        call ls%set_scaling_factor(0.1d0)
        xold = [3.0d0]
        dir = [-5.0d0 / 6.0d0]
        newton_line_search_calls = 0
        call ls%search_newton(fcn, xold, dir, x, fvec, fx = fx, &
            ib = newton_ib, args = 4.0d0)
        if (abs(x(1) - 13.0d0 / 6.0d0) > 1.0d-12 .or. &
            abs(fvec(1) - 25.0d0 / 36.0d0) > 1.0d-12 .or. &
            newton_ib%fcn_count /= 2 .or. newton_line_search_calls /= 2) then
            print *, "Newton search did not forward residual arguments"
            return
        end if
        dir = [-4.0d0 / 3.0d0]
        call ls%search_newton(fcn, xold, dir, x, fvec)
        if (abs(x(1) - 5.0d0 / 3.0d0) > 1.0d-12 .or. &
            abs(fvec(1) - 16.0d0 / 9.0d0) > 1.0d-12) then
            print *, "Newton search failed with optional arguments omitted"
            return
        end if

        xold = [2.0d0]
        beta = epsilon(1.0d0)
        dir = [-0.75d0 * beta]
        fold = 4.5d0
        newton_line_search_calls = 0
        call ls%search_newton(fcn, xold, dir, x, fvec, fold, fx, &
            newton_ib, step_scale = beta)
        calls = newton_line_search_calls
        if (x(1) /= xold(1) .or. fvec(1) /= 3.0d0 .or. fx /= fold .or. &
            .not.newton_ib%converge_on_chng .or. newton_ib%fcn_count /= calls) then
            print *, "Backtracked Newton search returned inconsistent outputs"
            return
        end if

        xold = [1.0d0]
        dir = [0.0d0]
        call ls%search_newton(fcn, xold, dir, x, fvec, fold = 0.0d0, &
            fx = fx, ib = newton_ib)
        if (.not.ieee_is_nan(fx) .or. x(1) /= xold(1) .or. fvec(1) /= 0.0d0) then
            print *, "Zero-merit Newton search did not report its zero slope"
            return
        end if
        rst = .true.
    end function

    subroutine test_newton_line_search_invalid(which)
        character(*), intent(in) :: which
        type(line_search) :: ls
        type(vecfcn_helper) :: fcn
        procedure(vecfcn), pointer :: callback
        real(real64) :: xold(1), dir(1), x(1), fvec(1), fold, scale

        callback => newton_line_search_fcn
        call fcn%set_fcn(callback, 1, 1)
        xold = [2.0d0]
        dir = [-0.75d0]
        fold = 4.5d0
        scale = 1.0d0
        select case (which)
        case ("newton_invalid_scale")
            scale = 0.0d0
        case ("newton_nan_scale")
            scale = ieee_value(scale, ieee_quiet_nan)
        case ("newton_invalid_fold")
            fold = -1.0d0
        case ("newton_zero_direction")
            dir = 0.0d0
        end select
        call ls%search_newton(fcn, xold, dir, x, fvec, fold = fold, &
            step_scale = scale)
        print *, "Invalid exact Newton line search unexpectedly returned"
        stop 1
    end subroutine

! ******************************************************************************
! TEST FUNCTIONS
! ------------------------------------------------------------------------------
    ! System of Equations #1:
    !
    ! x**2 + y**2 = 34
    ! x**2 - 2 * y**2 = 7
    !
    ! Solution:
    ! x = +/-5
    ! y = +/-3
    subroutine fcn1(x, f, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        f(1) = x(1)**2 + x(2)**2 - 34.0d0
        f(2) = x(1)**2 - 2.0d0 * x(2)**2 - 7.0d0
    end subroutine

    subroutine fcn1a(x, f, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        real(real64) :: a
        select type (args)
        type is (real(real64))
            a = args
        end select
        f(1) = x(1)**2 + x(2)**2 - 34.0d0
        f(2) = x(1)**2 - a * x(2)**2 - 7.0d0
    end subroutine

    ! Jacobian:
    !
    !     | 2x  2y |
    ! J = |        |
    !     | 2x  -4y|
    subroutine jac1(x, j, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:,:) :: j
        class(*), intent(in), optional :: args
        j = 2.0d0 * reshape([x(1), x(1), x(2), -2.0d0 * x(2)], [2, 2])
    end subroutine

    subroutine jac1a(x, j, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:,:) :: j
        class(*), intent(in), optional :: args
        real(real64) :: a
        select type (args)
        type is (real(real64))
            a = args
        end select
        j = 2.0d0 * reshape([x(1), x(1), x(2), -a * x(2)], [2, 2])
    end subroutine

    pure function is_ans_1(x, tol) result(c)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(in) :: tol
        logical :: c
        real(real64), parameter :: x1 = 5.0d0
        real(real64), parameter :: x2 = 3.0d0
        real(real64) :: ax1, ax2
        c = .true.
        ax1 = abs(x(1)) - x1
        ax2 = abs(x(2)) - x2
        if (abs(ax1) > tol .or. abs(ax2) > tol) c = .false.
    end function

! ------------------------------------------------------------------------------
    ! System of Equations #2 (Poorly Scaled Problem)
    ! REF: http://folk.uib.no/ssu029/Pdf_file/Hiebert82.pdf
    !
    ! x2 - 10 = 0
    ! x1 * x2 - 5e4 = 0
    !
    ! Solution:
    ! x1 = 5e3
    ! x2 = 10
    subroutine fcn2(x, f, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        f(1) = x(2) - 10.0d0
        f(2) = x(1) * x(2) - 5e4
    end subroutine

    pure function is_ans_2(x, tol) result(c)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(in) :: tol
        real(real64) :: ax1, ax2
        logical :: c
        real(real64), parameter :: x1 = 5.0d3
        real(real64), parameter :: x2 = 1.0d1
        c = .true.
        ax1 = abs(x(1)) - x1
        ax2 = abs(x(2)) - x2
        if (abs(ax1) > tol .or. abs(ax2) > tol) c = .false.
    end function

! ******************************************************************************
! LEAST SQUARES FUNCTIONS
! ------------------------------------------------------------------------------
    subroutine lsfcn1(x, f, args)
        ! Arguments
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args

        ! Local Variables
        real(real64), dimension(21) :: xp, yp

        ! Data to fit
        xp = [0.0d0, 0.1d0, 0.2d0, 0.3d0, 0.4d0, 0.5d0, 0.6d0, 0.7d0, 0.8d0, &
            0.9d0, 1.0d0, 1.1d0, 1.2d0, 1.3d0, 1.4d0, 1.5d0, 1.6d0, 1.7d0, &
            1.8d0, 1.9d0, 2.0d0]
        yp = [1.216737514d0, 1.250032542d0, 1.305579195d0, 1.040182335d0, &
            1.751867738d0, 1.109716707d0, 2.018141531d0, 1.992418729d0, &
            1.807916923d0, 2.078806005d0, 2.698801324d0, 2.644662712d0, &
            3.412756702d0, 4.406137221d0, 4.567156645d0, 4.999550779d0, &
            5.652854194d0, 6.784320119d0, 8.307936836d0, 8.395126494d0, &
            10.30252404d0]

        ! We'll apply a cubic polynomial model to this data:
        ! y = c1 * x**3 + c2 * x**2 + c3 * x + c4
        f = x(1) * xp**3 + x(2) * xp**2 + x(3) * xp + x(4) - yp

        ! For reference, the data was generated by adding random errors to
        ! the following polynomial: y = x**3 - 0.3 * x**2 + 1.2 * x + 0.3
    end subroutine

! ******************************************************************************
! 1 VARIABLE FUNCTIONS
! ------------------------------------------------------------------------------
    ! f(x) = sin(x) / x, SOLUTION: x = n * pi for n = 0, 1, 2, 3, ...
    function f1var_1(x, args) result(f)
        real(real64), intent(in) :: x
        class(*), intent(in), optional :: args
        real(real64) :: f
        f = sin(x) / x
    end function

    function f1var_1a(x, args) result(f)
        real(real64), intent(in) :: x
        class(*), intent(in), optional :: args
        real(real64) :: f
        real(real64) :: a
        select type (args)
        type is (real(real64))
            a = args
        end select
        f = a * sin(x) / x
    end function

    function f1var_shifted(x, args) result(f)
        real(real64), intent(in) :: x
        class(*), intent(in), optional :: args
        real(real64) :: f
        f = x - 1.0d0
    end function

! ******************************************************************************
! SOLVER TEST ROUTINES
! ------------------------------------------------------------------------------
    function test_quasinewton_1() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        type(quasi_newton_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2), ic(2, 2)
        integer :: i
        logical :: check

        ! Initialization
        check = .true.
        fcn => fcn1
        jac => jac1
        call obj%set_fcn(fcn, 2, 2)
        call obj%set_jacobian(jac)

        ! Generate a set of initial conditions
        ic(1,:) = 0.5d0
        ic(2,:) = 1.0d0

        ! Process - Cycle over each different initial condition set
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib)
            if (.not.is_ans_1(x, 1.0d-6)) then
                check = .false.
                print 100, "Quasi-Newton Solver Failed: Test 1-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Formatting
100     format(A, I0)
101     format(A, F9.5, A, F9.5)
102     format(A, L)
    end function

! ------------------------------------------------------------------------------
    function test_quasinewton_2() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        type(quasi_newton_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2), ic(2, 2)
        integer :: i
        logical :: check

        ! Initialization
        check = .true.
        fcn => fcn2
        call obj%set_fcn(fcn, 2, 2)

        ! Generate a set of initial conditions
        ic(1,:) = 0.5d0
        ic(2,:) = 1.0d0

        ! Turn off the line search - this set of functions is too poorly scaled
        ! for the current implementation of the line search algorithm to offer
        ! much help.  This seems to indicate a need for improvement in the
        ! line search code - perhaps variable scaling?
        call solver%set_use_line_search(.false.)

        ! Process - Cycle over each different initial condition set
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib)
            if (.not.is_ans_2(x, 1.0d-6)) then
                check = .false.
                print 100, "Quasi-Newton Solver Failed: Test 2-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Formatting
100     format(A, I0)
101     format(A, F9.5, A, F9.5)
102     format(A, L)
    end function

! ------------------------------------------------------------------------------
    function test_quasinewton_3() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        type(quasi_newton_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2), ic(2, 2), a
        integer :: i
        logical :: check

        ! Initialization
        check = .true.
        a = 2.0d0
        fcn => fcn1a
        jac => jac1a
        call obj%set_fcn(fcn, 2, 2)

        ! Generate a set of initial conditions
        ic(1,:) = 0.5d0
        ic(2,:) = 1.0d0

        ! Process - Cycle over each different initial condition set
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib, args = a)
            if (.not.is_ans_1(x, 1.0d-6)) then
                check = .false.
                print 100, "Quasi-Newton Solver Failed: Test 3a-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Now try with a Jacobian matrix
        call obj%set_jacobian(jac)
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib, args = a)
            if (.not.is_ans_1(x, 1.0d-6)) then
                check = .false.
                print 100, "Quasi-Newton Solver Failed: Test 3b-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Formatting
100     format(A, I0)
101     format(A, F9.5, A, F9.5)
102     format(A, L)
    end function

! ------------------------------------------------------------------------------
    function test_newton_1() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        type(newton_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2), ic(2, 2)
        integer :: i
        logical :: check

        ! Initialization
        check = .true.
        fcn => fcn1
        jac => jac1
        call obj%set_fcn(fcn, 2, 2)
        call obj%set_jacobian(jac)

        ! Generate a set of initial conditions
        ic(1,:) = 0.5d0
        ic(2,:) = 1.0d0

        ! Process - Cycle over each different initial condition set
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib)
            if (.not.is_ans_1(x, 1.0d-6)) then
                check = .false.
                print 100, "Newton Solver Failed: Test 1-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Formatting
100     format(A, I0)
101     format(A, F9.5, A, F9.5)
102     format(A, L)
    end function

! ------------------------------------------------------------------------------
    function test_newton_2() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        type(newton_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2), ic(2, 2)
        integer :: i
        logical :: check

        ! Initialization
        check = .true.
        fcn => fcn2
        call obj%set_fcn(fcn, 2, 2)

        ! Generate a set of initial conditions
        ic(1,:) = 0.5d0
        ic(2,:) = 1.0d0

        ! Turn off the line search - this set of functions is too poorly scaled
        ! for the current implementation of the line search algorithm to offer
        ! much help.  This seems to indicate a need for improvement in the
        ! line search code - perhaps variable scaling?
        call solver%set_use_line_search(.false.)

        ! Process - Cycle over each different initial condition set
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib)
            if (.not.is_ans_2(x, 1.0d-6)) then
                check = .false.
                print 100, "Newton Solver Failed: Test 2-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Formatting
100     format(A, I0)
101     format(A, F9.5, A, F9.5)
102     format(A, L)
    end function

! ------------------------------------------------------------------------------
    function test_newton_3() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        type(newton_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2), ic(2, 2), a
        integer :: i
        logical :: check

        ! Initialization
        check = .true.
        a = 2.0d0
        fcn => fcn1a
        jac => jac1a
        call obj%set_fcn(fcn, 2, 2)

        ! Generate a set of initial conditions
        ic(1,:) = 0.5d0
        ic(2,:) = 1.0d0

        ! Process - Cycle over each different initial condition set
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib, args = a)
            if (.not.is_ans_1(x, 1.0d-6)) then
                check = .false.
                print 100, "Newton Solver Failed: Test 3a-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Now try with a user-defined Jacobian
        call obj%set_jacobian(jac)
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib, args = a)
            if (.not.is_ans_1(x, 1.0d-6)) then
                check = .false.
                print 100, "Newton Solver Failed: Test 3b-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Formatting
100     format(A, I0)
101     format(A, F9.5, A, F9.5)
102     format(A, L)
    end function

! ------------------------------------------------------------------------------
    subroutine least_squares_linear_fcn(x, f, args)
        !! Evaluates the rectangular linear least-squares test problem.
        real(real64), intent(in), dimension(:) :: x
            !! Current solution estimate.
        real(real64), intent(out), dimension(:) :: f
            !! Residual vector.
        class(*), intent(in), optional :: args
            !! The coefficient matrix and right-hand side.

        select type (args)
        type is (least_squares_linear_problem)
            f = matmul(args%a, x) - args%b
        class default
            error stop "Missing linear least-squares test data"
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine least_squares_linear_jac(x, jac, args)
        !! Evaluates the rectangular linear test Jacobian.
        real(real64), intent(in), dimension(:) :: x
            !! Current solution estimate.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Residual Jacobian.
        class(*), intent(in), optional :: args
            !! The coefficient matrix and right-hand side.

        select type (args)
        type is (least_squares_linear_problem)
            jac = args%a
        class default
            error stop "Missing linear least-squares test data"
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine least_squares_linear_ad(x, f, args)
        !! Evaluates the linear test residual for automatic differentiation.
        type(dual), intent(in), dimension(:) :: x
            !! Current solution estimate and derivative seeds.
        type(dual), intent(out), dimension(:) :: f
            !! Residual values and derivatives.
        class(*), intent(in), optional :: args
            !! The coefficient matrix and right-hand side.
        integer :: i, j

        select type (args)
        type is (least_squares_linear_problem)
            do i = 1, size(f)
                f(i) = -args%b(i)
                do j = 1, size(x)
                    f(i) = f(i) + args%a(i,j) * x(j)
                end do
            end do
        class default
            error stop "Missing linear least-squares test data"
        end select
    end subroutine

! ------------------------------------------------------------------------------
    function test_least_squares_qr() result(check)
        !! Checks pivoting, scaling, and rank-sensitive rectangular solves.
        type(least_squares_linear_problem) :: problem
        type(least_squares_solver) :: solver
        type(iteration_behavior) :: ib
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        procedure(vector_function), pointer :: auto_fcn
        real(real64) :: x(3), f(5), initial(3), target(3), residual(5)
        real(real64) :: expected_norm, tolerance
        integer :: testcase, mode
        logical :: check, valid

        check = .true.
        fcn => least_squares_linear_fcn
        jac => least_squares_linear_jac
        auto_fcn => least_squares_linear_ad
        call solver%set_step_scaling_factor(0.1d0)
        call solver%set_max_fcn_evals(500)

        do testcase = 1, 4
            problem%a = 0.0d0
            problem%b = 0.0d0
            target = 0.0d0
            select case (testcase)
            case (1)
                ! Strongly scaled, full-rank columns force a nontrivial pivot.
                problem%a(1,1) = 1.0d-3
                problem%a(2,2) = 1.0d3
                problem%a(1:3,3) = [1.0d0, 2.0d0, 3.0d0]
                target = [1.25d0, -0.002d0, 1.5d0]
                problem%b = matmul(problem%a, target)
                problem%b(5) = 0.25d0
                initial = [4.0d0, 2.0d0, -3.0d0]
                expected_norm = 0.25d0
            case (2)
                ! Dependent and zero columns admit multiple valid solutions.
                problem%a(:,1) = [1.0d0, 2.0d0, 0.0d0, 0.0d0, 0.0d0]
                problem%a(:,2) = 2.0d0 * problem%a(:,1)
                problem%b = [3.0d0, 6.0d0, 1.0d0, 0.0d0, 0.0d0]
                initial = 0.0d0
                expected_norm = 1.0d0
            case (3)
                problem%a(1,1:2) = 1.0d0
                problem%a(2,2) = 1.0d-7
                problem%a(3,3) = 1.0d0
                target = [1.0d0, 2.0d0, -0.5d0]
                problem%b = matmul(problem%a, target)
                problem%b(5) = 1.0d-8
                initial = 0.0d0
                expected_norm = 1.0d-8
            case (4)
                problem%b = [1.0d0, -2.0d0, 3.0d0, 0.0d0, 0.0d0]
                initial = [1.0d0, 2.0d0, 3.0d0]
                expected_norm = sqrt(14.0d0)
            end select

            do mode = 1, 3
                ! FD cannot resolve the deliberately near-dependent column.
                if (testcase == 3 .and. mode == 2) cycle
                block
                    type(vecfcn_helper) :: equations
                    if (mode == 3) then
                        call equations%set_auto_fcn(auto_fcn, 5, 3)
                    else
                        call equations%set_fcn(fcn, 5, 3)
                        if (mode == 1) call equations%set_jacobian(jac)
                    end if
                    x = initial
                    call solver%solve(equations, x, f, ib, args = problem)
                end block

                valid = all(ieee_is_finite(x)) .and. all(ieee_is_finite(f))
                valid = valid .and. (ib%converge_on_fcn .or. &
                    ib%converge_on_chng .or. ib%converge_on_zero_diff)
                if (valid) then
                    residual = matmul(problem%a, x) - problem%b
                    tolerance = 1.0d-7
                    if (testcase == 3) tolerance = 1.0d-10
                    valid = abs(norm2(residual) - expected_norm) < tolerance
                    valid = valid .and. maxval(abs(f - residual)) < tolerance
                    select case (testcase)
                    case (1, 3)
                        valid = valid .and. &
                            maxval(abs(x - target)) < 1.0d-5
                    case (2)
                        valid = valid .and. &
                            abs(x(1) + 2.0d0 * x(2) - 3.0d0) < tolerance
                    case (4)
                        valid = valid .and. maxval(abs(x - initial)) < tolerance
                    end select
                end if
                if (.not.valid) then
                    check = .false.
                    print *, "Least-squares QR case/mode failed:", &
                        testcase, mode
                    print *, "Solution:", x, " residual:", f
                end if
            end do
        end do
    end function

! ------------------------------------------------------------------------------
    subroutine test_least_squares_empty()
        !! Checks that empty systems are rejected before the LAPACK calls.
        type(vecfcn_helper) :: equations
        type(least_squares_solver) :: solver
        procedure(vecfcn), pointer :: fcn
        real(real64) :: x(0), f(0)

        fcn => least_squares_linear_fcn
        call equations%set_fcn(fcn, 0, 0)
        call solver%solve(equations, x, f)
    end subroutine

! ------------------------------------------------------------------------------
    function test_least_squares_1() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        type(least_squares_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2), ic(2, 2)
        integer :: i
        logical :: check

        ! Initialization
        check = .true.
        fcn => fcn1
        jac => jac1
        call obj%set_fcn(fcn, 2, 2)
        call obj%set_jacobian(jac)

        ! Generate a set of initial conditions
        ic(1,:) = 0.5d0
        ic(2,:) = 1.0d0

        ! Process - Cycle over each different initial condition set
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib)
            if (.not.is_ans_1(x, 1.0d-6)) then
                check = .false.
                print 100, "Least Squares Solver Failed: Test 1-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Formatting
100     format(A, I0)
101     format(A, F9.5, A, F9.5)
102     format(A, L)
    end function

! ------------------------------------------------------------------------------
    function test_least_squares_2() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        type(least_squares_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2), ic(2, 2)
        integer :: i
        logical :: check

        ! Initialization
        check = .true.
        fcn => fcn2
        call obj%set_fcn(fcn, 2, 2)

        ! Include the two finite-difference evaluations per Jacobian.
        call solver%set_max_fcn_evals(3000)

        ! Generate a set of initial conditions
        ic(1,:) = 0.5d0
        ic(2,:) = 1.0d0

        ! Process - Cycle over each different initial condition set
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib)
            if (.not.is_ans_2(x, 1.0d-6)) then
                check = .false.
                print 100, "Least Squares Solver Failed: Test 2-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Formatting
100     format(A, I0)
101     format(A, F9.5, A, F9.5)
102     format(A, L)
    end function

! ------------------------------------------------------------------------------
    subroutine test_least_squares_3()
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        type(least_squares_solver) :: solver
        real(real64) :: x(4), f(21) ! There are 4 coefficients and 21 data points

        ! Initialization
        fcn => lsfcn1
        x = 1.0d0   ! Set X to an initial guess of [1, 1, 1, 1]
        call obj%set_fcn(fcn, 21, 4)

        ! Compute the solution, and store the polynomial coefficients in X
        call solver%solve(obj, x, f)

        ! Print out the coefficients
        !print *, x
    end subroutine

! ------------------------------------------------------------------------------
    subroutine damped_cosine_fcn(x, f, args)
        !! Residuals of x1 * exp(-x2 * t) * cos(x3 * t) against data generated
        !! with x = [3, 2, 10].
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args

        integer :: i
        real(real64) :: t

        do i = 1, size(f)
            t = 2.0d0 * real(i - 1, real64) / real(size(f) - 1, real64)
            f(i) = x(1) * exp(-x(2) * t) * cos(x(3) * t) - &
                3.0d0 * exp(-2.0d0 * t) * cos(1.0d1 * t)
        end do
    end subroutine

! --------------------
    function test_least_squares_damped_step() result(check)
        !! Requires damped steps with many more equations than unknowns.  The
        !! step length must exclude the trailing residual entries of the
        !! workspace, otherwise the step collapses and the solver stalls.
        logical :: check

        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        type(least_squares_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(3), f(200)

        fcn => damped_cosine_fcn
        call obj%set_fcn(fcn, 200, 3)
        call solver%set_max_fcn_evals(500)
        x = [1.0d0, 5.0d-1, 7.0d0]
        call solver%solve(obj, x, f, ib)
        check = maxval(abs(x - [3.0d0, 2.0d0, 1.0d1])) < 1.0d-6
        if (.not.check) then
            print *, "Least Squares Solver Failed: Damped Step Test", x, &
                ib%iter_count, ib%fcn_count
        end if
    end function

! ------------------------------------------------------------------------------
    function test_least_squares_4() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        type(least_squares_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2), ic(2, 2), a
        integer :: i
        logical :: check

        ! Initialization
        check = .true.
        a = 2.0d0
        fcn => fcn1
        jac => jac1
        call obj%set_fcn(fcn, 2, 2)

        ! Generate a set of initial conditions
        ic(1,:) = 0.5d0
        ic(2,:) = 1.0d0

        ! Process - Cycle over each different initial condition set
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib, args = a)
            if (.not.is_ans_1(x, 1.0d-6)) then
                check = .false.
                print 100, "Least Squares Solver Failed: Test 4a-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Try with a user-defined Jacobian
        call obj%set_jacobian(jac)
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib, args = a)
            if (.not.is_ans_1(x, 1.0d-6)) then
                check = .false.
                print 100, "Least Squares Solver Failed: Test 4b-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Formatting
100     format(A, I0)
101     format(A, F9.5, A, F9.5)
102     format(A, L)
    end function

! ------------------------------------------------------------------------------
    function test_brent_1() result(check)
        ! Local Variables
        type(brent_solver) :: solver
        type(fcn1var_helper) :: obj
        procedure(fcn1var), pointer :: fcn
        real(real64) :: x, f
        type(value_pair) :: limits
        logical :: check

        ! Parameters
        real(real64), parameter :: pi = 3.141592653589793d0
        real(real64), parameter :: tol = 1.0d-6

        ! Initialization
        check = .true.
        fcn => f1var_1
        call obj%set_fcn(fcn)

        ! Define the search limits
        limits%x1 = 1.5d0
        limits%x2 = 5.0d0

        ! Compute the solution
        call solver%solve(obj, x, limits, f)

        ! The solution on this interval should be: pi
        if (abs(x - pi) > tol) then
            check = .false.
            print 100, &
                "Test Failed: Brent's Method Test 1.  Expected: ", pi, &
                ", Found: ", x
        end if

        ! Formatting
100     format(A, F8.5, A, F8.5)
    end function

! ------------------------------------------------------------------------------
    function test_brent_2() result(check)
        ! Local Variables
        type(brent_solver) :: solver
        type(fcn1var_helper) :: obj
        procedure(fcn1var), pointer :: fcn
        real(real64) :: x, f, a
        class(*), allocatable :: args
        type(value_pair) :: limits
        logical :: check

        ! Parameters
        real(real64), parameter :: pi = 3.141592653589793d0
        real(real64), parameter :: tol = 1.0d-6

        ! Initialization
        check = .true.
        a = 2.0d0
        allocate(args, source = a)
        fcn => f1var_1a
        call obj%set_fcn(fcn)

        ! Define the search limits
        limits%x1 = 1.5d0
        limits%x2 = 5.0d0

        ! Compute the solution
        call solver%solve(obj, x, limits, f, args = args)

        ! The solution on this interval should be: pi
        if (abs(x - pi) > tol) then
            check = .false.
            print 100, &
                "Test Failed: Brent's Method Test 2.  Expected: ", pi, &
                ", Found: ", x
        end if

        ! Formatting
100     format(A, F8.5, A, F8.5)
    end function

! ------------------------------------------------------------------------------
    function test_newton_4() result(check)
        use powell_badly_scaled_module

        ! Local Variables
        logical :: check
        type(newton_solver) :: solver
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        real(real64), dimension(2) :: x, f, sol
        integer :: i
        real(real64), parameter :: tol = 1.0d-5

        ! Initialization
        check = .true.

        ! Define the initial conditions
        x = powell_badly_scaled_start()

        ! Set up the solver
        fcn => powell_badly_scaled
        jac => powell_badly_scaled_jacobian
        call obj%set_fcn(fcn, 2, 2)
        call obj%set_jacobian(jac)

        ! Solve
        call solver%solve(obj, x, f)

        ! Test the solution
        sol = powell_badly_scaled_solution()
        do i = 1, size(sol)
            if (abs(x(i) - sol(i)) > tol) then
                check = .false.
                print 100, "Test Failed: Newton's Method, Test 4."
                print 101, "Expected: ", sol(i), " for root ", &
                    i, ", but found: ", x(i)
            end if
        end do

        ! Formatting
100     format(A)
101     format(A, E12.5, A, I0, A, E12.5)
    end function

! ------------------------------------------------------------------------------
    function test_quasinewton_4() result(check)
        use powell_badly_scaled_module

        ! Local Variables
        logical :: check
        type(quasi_newton_solver) :: solver
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        real(real64), dimension(2) :: x, f, sol
        integer :: i
        real(real64), parameter :: tol = 1.0d-5

        ! Initialization
        check = .true.

        ! Define the initial conditions
        x = powell_badly_scaled_start()

        ! Set up the solver
        fcn => powell_badly_scaled
        jac => powell_badly_scaled_jacobian
        call obj%set_fcn(fcn, 2, 2)
        call obj%set_jacobian(jac)

        ! Solve - Do not use line search as the line search will fail on this
        ! problem.
        call solver%set_use_line_search(.false.)
        call solver%solve(obj, x, f)

        ! Test the solution
        sol = powell_badly_scaled_solution()
        do i = 1, size(sol)
            if (abs(x(i) - sol(i)) > tol) then
                check = .false.
                print 100, "Test Failed: Quasi-Newton's Method, Test 4."
                print 101, "Expected: ", sol(i), " for root ", &
                    i, ", but found: ", x(i)
            end if
        end do

        ! Formatting
100     format(A)
101     format(A, E12.5, A, I0, A, E12.5)
    end function

! ------------------------------------------------------------------------------
    function test_newton_1var_1() result(check)
        ! Local Variables
        type(newton_1var_solver) :: solver
        type(fcn1var_helper) :: obj
        procedure(fcn1var), pointer :: fcn
        real(real64) :: x, f
        type(value_pair) :: limits
        logical :: check

        ! Parameters
        real(real64), parameter :: pi = 3.141592653589793d0
        real(real64), parameter :: tol = 1.0d-6

        ! Initialization
        check = .true.
        fcn => f1var_1
        call obj%set_fcn(fcn)

        ! Define the search limits
        limits%x1 = 1.5d0
        limits%x2 = 5.0d0

        ! Compute the solution
        call solver%solve(obj, x, limits, f)

        ! The solution on this interval should be: pi
        if (abs(x - pi) > tol) then
            check = .false.
            print 100, &
                "Test Failed: Newton's (1 Variable) Method Test 1.  Expected: ", pi, &
                ", Found: ", x
        end if

        ! Formatting
100     format(A, F8.5, A, F8.5)
    end function

! ------------------------------------------------------------------------------
    function test_newton_1var_2() result(check)
        ! Local Variables
        type(newton_1var_solver) :: solver
        type(fcn1var_helper) :: obj
        procedure(fcn1var), pointer :: fcn
        real(real64) :: x, f, a
        class(*), allocatable :: args
        type(value_pair) :: limits
        logical :: check

        ! Parameters
        real(real64), parameter :: pi = 3.141592653589793d0
        real(real64), parameter :: tol = 1.0d-6

        ! Initialization
        check = .true.
        a = 2.0d0
        allocate(args, source = a)
        fcn => f1var_1a
        call obj%set_fcn(fcn)

        ! Define the search limits
        limits%x1 = 1.5d0
        limits%x2 = 5.0d0

        ! Compute the solution
        call solver%solve(obj, x, limits, f, args = args)

        ! The solution on this interval should be: pi
        if (abs(x - pi) > tol) then
            check = .false.
            print 100, &
                "Test Failed: Newton's (1 Variable) Method Test 2.  Expected: ", pi, &
                ", Found: ", x
        end if

        ! Formatting
100     format(A, F8.5, A, F8.5)
    end function

! ------------------------------------------------------------------------------
    function test_scalar_solver_edge_cases() result(check)
        type(brent_solver) :: brent
        type(newton_1var_solver) :: newton
        type(fcn1var_helper) :: obj
        procedure(fcn1var), pointer :: fcn
        type(value_pair) :: limits
        type(iteration_behavior) :: ib
        real(real64) :: x, f, scale
        class(*), allocatable :: args
        logical :: check

        check = .true.
        fcn => f1var_shifted
        call obj%set_fcn(fcn)

        ! Both interval endpoints should be accepted, even with reversed bounds.
        limits%x1 = 2.0d0
        limits%x2 = 1.0d0
        call brent%solve(obj, x, limits, f, ib)
        if (abs(x - 1.0d0) > 1.0d-12 .or. abs(f) > 1.0d-12 .or. &
                .not.ib%converge_on_fcn) then
            check = .false.
            print *, "Test Failed: Brent solver did not accept a reversed endpoint root."
        end if
        call newton%solve(obj, x, limits, f, ib)
        if (abs(x - 1.0d0) > 1.0d-12 .or. abs(f) > 1.0d-12 .or. &
                .not.ib%converge_on_fcn) then
            check = .false.
            print *, "Test Failed: Newton solver did not accept a reversed endpoint root."
        end if

        ! Small residual scales must not make an interior root numerically invisible.
        fcn => f1var_1a
        call obj%set_fcn(fcn)
        scale = 1.0d-20
        allocate(args, source = scale)
        limits%x1 = 1.5d0
        limits%x2 = 5.0d0
        call brent%set_fcn_tolerance(1.0d-30)
        call newton%set_fcn_tolerance(1.0d-30)
        call newton%set_diff_tolerance(1.0d-30)

        call brent%solve(obj, x, limits, f, ib, args = args)
        if (abs(x - 3.141592653589793d0) > 1.0d-6 .or. &
                abs(f) > 1.0d-30 .or. &
                .not.(ib%converge_on_fcn .or. ib%converge_on_chng)) then
            check = .false.
            print *, "Test Failed: Brent solver was not robust to a small function scale."
        end if

        call newton%solve(obj, x, limits, f, ib, args = args)
        if (abs(x - 3.141592653589793d0) > 1.0d-6 .or. &
                abs(f) > 1.0d-30 .or. &
                .not.(ib%converge_on_fcn .or. ib%converge_on_chng)) then
            check = .false.
            print *, "Test Failed: Newton solver was not robust to a small function scale."
        end if
    end function

! ------------------------------------------------------------------------------
    function test_constrained_least_squares_1() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        type(constrained_least_squares_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2), ic(2, 2), big
        integer :: i
        logical :: check

        ! Initialization
        check = .true.
        fcn => fcn1
        jac => jac1
        call obj%set_fcn(fcn, 2, 2)
        call obj%set_jacobian(jac)
        big = huge(big)

        ! Generate a set of initial conditions
        ic(1,:) = 0.5d0
        ic(2,:) = 1.0d0

        ! Set limits
        call solver%set_upper_limits([big, big])
        call solver%set_lower_limits([-big, -big])

        ! Process - Cycle over each different initial condition set
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib)
            if (.not.is_ans_1(x, 1.0d-6)) then
                check = .false.
                print 100, "Constrained Least Squares Solver Failed: Test 1-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Formatting
100     format(A, I0)
101     format(A, F9.5, A, F9.5)
102     format(A, L)
    end function

! ------------------------------------------------------------------------------
    function test_constrained_least_squares_2() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        type(constrained_least_squares_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2), ic(2, 2)
        integer :: i
        logical :: check

        ! Initialization
        check = .true.
        fcn => fcn2
        call obj%set_fcn(fcn, 2, 2)

        ! Increase the number of iterations allowed
        call solver%set_max_fcn_evals(5000)

        ! Generate a set of initial conditions
        ic(1,:) = 0.5d0
        ic(2,:) = 1.0d0

        ! Process - Cycle over each different initial condition set
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib)
            if (.not.is_ans_2(x, 1.0d-6)) then
                check = .false.
                print 100, "Constrained Least Squares Solver Failed: Test 2-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Formatting
100     format(A, I0)
101     format(A, F9.5, A, F9.5)
102     format(A, L)
    end function

! ------------------------------------------------------------------------------
    function test_constrained_least_squares_3() result(rst)
        ! Local Variables
        logical :: rst
        real(real64), parameter :: tol = 1.0d-5
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        type(least_squares_solver) :: solver
        type(constrained_least_squares_solver) :: csolver
        real(real64) :: x(4), f(21), xc(4) ! There are 4 coefficients and 21 data points

        ! Initialization
        rst = .true.
        fcn => lsfcn1
        x = 1.0d0   ! Set X to an initial guess of [1, 1, 1, 1]
        xc = 1.0d0
        call obj%set_fcn(fcn, 21, 4)

        ! Compute the solution, and store the polynomial coefficients in X
        call solver%solve(obj, x, f)
        call csolver%solve(obj, xc, f)

        ! Test
        if ( &
            abs(x(1) - xc(1)) > tol .or. &
            abs(x(2) - xc(2)) > tol .or. &
            abs(x(3) - xc(3)) > tol .or. &
            abs(x(4) - xc(4)) > tol &
        ) &
        then
            rst = .false.
            print '(A)', "Constrained Least Squares Test 3 Failed."
        end if
    end function

! ------------------------------------------------------------------------------
    function test_constrained_least_squares_4() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        type(constrained_least_squares_solver) :: solver
        type(iteration_behavior) :: ib
        real(real64) :: x(2), f(2), ic(2, 2), a
        integer :: i
        logical :: check

        ! Initialization
        check = .true.
        a = 2.0d0
        fcn => fcn1
        jac => jac1
        call obj%set_fcn(fcn, 2, 2)

        ! Generate a set of initial conditions
        ic(1,:) = 0.5d0
        ic(2,:) = 1.0d0

        ! Process - Cycle over each different initial condition set
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib, args = a)
            if (.not.is_ans_1(x, 1.0d-6)) then
                check = .false.
                print 100, "Constrained Least Squares Solver Failed: Test 4a-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Try with a user-defined Jacobian
        call obj%set_jacobian(jac)
        do i = 1, size(ic, 1)
            x = ic(i,:)
            call solver%solve(obj, x, f, ib, args = a)
            if (.not.is_ans_1(x, 1.0d-6)) then
                check = .false.
                print 100, "Constrained Least Squares Solver Failed: Test 4b-", i
                print 101, "Initial Condition: ", ic(i,1), ", ", &
                    ic(i,2)
                print 101, "Solution:", x(1), ", ", x(2)
                print 101, "Residual:", f(1), ", ", f(2)
                print 102, "Converged on residual: ", ib%converge_on_fcn
                print 102, "Converged on solution change: ", &
                    ib%converge_on_chng
                print 102, "Converge on zero gradient: ", &
                    ib%converge_on_zero_diff
                print 100, "Iterations: ", ib%iter_count
                print 100, "Function Evaluations: ", ib%fcn_count
            end if
        end do

        ! Formatting
100     format(A, I0)
101     format(A, F9.5, A, F9.5)
102     format(A, L)
    end function

! ------------------------------------------------------------------------------
    function test_constrained_least_squares_bounds() result(check)
        ! Local Variables
        type(vecfcn_helper) :: obj
        procedure(vecfcn), pointer :: fcn
        type(constrained_least_squares_solver) :: solver
        real(real64) :: x(2), f(2), low(2), high(2)
        logical :: check

        ! Initialization
        check = .true.
        fcn => fcn1
        call obj%set_fcn(fcn, 2, 2)

        ! Set tight, active bounds around the known solution (5,3)
        low = [4.0d0, 2.0d0]
        high = [5.6d0, 3.6d0]
        call solver%set_lower_limits(low)
        call solver%set_upper_limits(high)

        ! Starting point outside bounds
        x = [1.0d0, 1.0d0]

        ! Solve
        call solver%solve(obj, x, f)

        ! Bound enforcement should hold
        if (any(x < low - 1.0d-10) .or. any(x > high + 1.0d-10)) then
            check = .false.
            print 100, "Constrained Least Squares Bounds Solver Failed"
            print 101, "Result:", x(1), x(2)
            print 101, "Expected range:", low(1), low(2), high(1), high(2)
        end if

        ! The solution should be in the feasible region
        if (x(1) < low(1) .or. x(1) > high(1) .or. x(2) < low(2) .or. x(2) > high(2)) then
            check = .false.
        end if

        ! Formatting
100     format(A)
101     format(A, 4F10.6)
    end function

! ------------------------------------------------------------------------------
    subroutine vector_ad_system(x, f, args)
        type(dual), intent(in), dimension(:) :: x
        type(dual), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        real(real64) :: coefficient
        coefficient = 2.0d0
        if (present(args)) then
            select type (args)
            type is (real(real64))
                coefficient = args
            end select
        end if
        vector_ad_calls = vector_ad_calls + 1
        f(1) = x(1)**2 + x(2)**2 - 34.0d0
        f(2) = x(1)**2 - coefficient * x(2)**2 - 7.0d0
    end subroutine

    subroutine vector_user_jacobian(x, jac, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:,:) :: jac
        class(*), intent(in), optional :: args
        real(real64) :: coefficient
        coefficient = 2.0d0
        if (present(args)) then
            select type (args)
            type is (real(real64))
                coefficient = args
            end select
        end if
        vector_jac_calls = vector_jac_calls + 1
        jac = 2.0d0 * reshape([x(1), x(1), x(2), -coefficient * x(2)], [2,2])
    end subroutine

    subroutine make_vector_solver(which, solver)
        integer, intent(in) :: which
        class(equation_solver), allocatable, intent(out) :: solver
        select case (which)
        case (1, 2)
            allocate(newton_solver :: solver)
        case (3, 4)
            allocate(quasi_newton_solver :: solver)
        case (5)
            allocate(least_squares_solver :: solver)
        case (6)
            allocate(constrained_least_squares_solver :: solver)
        end select
        select type (solver)
        class is (line_search_solver)
            call solver%set_use_line_search(which == 1 .or. which == 3)
        end select
        call solver%set_max_fcn_evals(5000)
    end subroutine

    subroutine vector_ad_nonfinite(x, f, args)
        type(dual), intent(in), dimension(:) :: x
        type(dual), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        integer :: mode
        mode = 1
        if (present(args)) then
            select type (args)
            type is (integer)
                mode = args
            end select
        end if
        vector_ad_calls = vector_ad_calls + 1
        f%x = 1.0d0
        f%dx = 0.0d0
        select case (mode)
        case (1)
            f%x = ieee_value(0.0d0, ieee_quiet_nan)
        case (2)
            f%x = ieee_value(0.0d0, ieee_positive_inf)
        case (3)
            if (any(x%dx /= 0.0d0)) f%dx = ieee_value(0.0d0, ieee_quiet_nan)
        case (4)
            if (any(x%dx /= 0.0d0)) f%dx = ieee_value(0.0d0, ieee_positive_inf)
        end select
    end subroutine

    subroutine vector_ad_fit(x, f, args)
        type(dual), intent(in), dimension(:) :: x
        type(dual), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        real(real64), parameter, dimension(3) :: observations = [1.0d0, 2.0d0, 4.0d0]
        integer :: row
        do row = 1, size(f)
            f(row) = real(row - 1, real64) * x(1) + x(2) - observations(row)
        end do
    end subroutine

    subroutine vector_ad_rank_deficient(x, f, args)
        type(dual), intent(in), dimension(:) :: x
        type(dual), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        f(1) = x(1) + x(2) - 3.0d0
        f(2) = 2.0d0 * f(1)
    end subroutine

    subroutine vector_ad_scaled(x, f, args)
        type(dual), intent(in), dimension(:) :: x
        type(dual), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        f(1) = x(2) - 10.0d0
        f(2) = x(1) * x(2) - 5.0d4
    end subroutine

    subroutine vector_ad_single(x, f, args)
        type(dual), intent(in), dimension(:) :: x
        type(dual), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        f(1) = x(1)**2 - 4.0d0
    end subroutine

    function test_vector_solver_robustness() result(rst)
        class(equation_solver), allocatable :: solver
        type(vecfcn_helper) :: obj
        type(iteration_behavior) :: ib
        procedure(vector_function), pointer :: auto_fcn
        real(real64), dimension(2) :: x, values, low, high
        real(real64), dimension(1) :: single_x, single_f
        real(real64), dimension(3) :: fit_values, expected_fit
        integer :: which, mode
        logical :: rst, good

        rst = .true.
        do which = 1, 6
            call make_vector_solver(which, solver)
            call solver%set_max_fcn_evals(2)
            auto_fcn => vector_ad_system
            call obj%set_auto_fcn(auto_fcn, 2, 2)
            x = [0.5d0, 1.0d0]
            call solver%solve(obj, x, values, ib)
            good = all(ieee_is_nan(values)) .and. .not.ib%converge_on_fcn &
                .and. .not.ib%converge_on_chng .and. .not.ib%converge_on_zero_diff
            good = good .and. ib%fcn_count >= 2 .and. ib%fcn_count <= 30
            if (.not.good) print *, "AD evaluation-budget test failed:", which
            rst = good .and. rst

            auto_fcn => vector_ad_nonfinite
            call obj%set_auto_fcn(auto_fcn, 2, 2)
            do mode = 1, 4
                vector_ad_calls = 0
                x = 1.0d0
                call solver%solve(obj, x, values, ib, args = mode)
                good = all(ieee_is_nan(values)) .and. .not.ib%converge_on_fcn &
                    .and. .not.ib%converge_on_chng .and. .not.ib%converge_on_zero_diff
                good = good .and. ib%fcn_count == 1
                if (mode <= 2) then
                    good = good .and. ib%jacobian_count == 0 .and. vector_ad_calls == 1
                else
                    good = good .and. ib%jacobian_count == 1 .and. vector_ad_calls == 3
                end if
                if (.not.good) print *, "AD nonfinite-value test failed:", which, mode
                rst = good .and. rst
            end do

            x = 1.0d0
            call solver%solve(obj, x, values, ib, args = 5)
            if (which <= 4) then
                good = all(ieee_is_nan(values)) .and. .not.ib%converge_on_fcn &
                    .and. .not.ib%converge_on_chng
                good = good .and. ib%fcn_count <= 30 .and. ib%jacobian_count <= 2
            else
                good = all(ieee_is_finite(values)) .and. maxval(abs(values - 1.0d0)) < 1.0d-12
                good = good .and. (ib%converge_on_zero_diff .or. ib%converge_on_chng)
            end if
            if (.not.good) print *, "AD zero-Jacobian test failed:", which
            rst = good .and. rst

            call solver%set_max_fcn_evals(5000)
            auto_fcn => vector_ad_scaled
            call obj%set_auto_fcn(auto_fcn, 2, 2)
            x = 0.5d0
            call solver%solve(obj, x, values, ib)
            good = all(ieee_is_finite(x)) .and. all(ieee_is_finite(values))
            good = good .and. maxval(abs(x - [5.0d3, 10.0d0])) < 1.0d-5
            good = good .and. maxval(abs(values)) < 1.0d-5
            if (.not.good) print *, "AD poorly-scaled test failed:", which, x, values
            rst = good .and. rst

            auto_fcn => vector_ad_single
            call obj%set_auto_fcn(auto_fcn, 1, 1)
            single_x = 0.5d0
            call solver%solve(obj, single_x, single_f, ib)
            good = all(ieee_is_finite(single_x)) .and. all(ieee_is_finite(single_f))
            good = good .and. abs(single_x(1) - 2.0d0) < 1.0d-6 .and. abs(single_f(1)) < 1.0d-6
            if (.not.good) print *, "AD one-variable test failed:", which, single_x, single_f
            rst = good .and. rst

            if (which <= 4) then
                auto_fcn => vector_ad_rank_deficient
                call obj%set_auto_fcn(auto_fcn, 2, 2)
                call solver%set_max_fcn_evals(5)
                x = 0.0d0
                call solver%solve(obj, x, values, ib)
                good = all(ieee_is_nan(values)) .or. &
                    (all(ieee_is_finite(values)) .and. maxval(abs(values)) < 1.0d-6)
                if (.not.good) print *, "AD singular-system termination test failed:", which
                rst = good .and. rst
            end if
        end do

        auto_fcn => vector_ad_fit
        call obj%set_auto_fcn(auto_fcn, 3, 2)
        expected_fit = [-1.0d0 / 6.0d0, 1.0d0 / 3.0d0, -1.0d0 / 6.0d0]
        do which = 5, 6
            call make_vector_solver(which, solver)
            x = 0.0d0
            call solver%solve(obj, x, fit_values, ib)
            good = all(ieee_is_finite(x)) .and. all(ieee_is_finite(fit_values))
            good = good .and. maxval(abs(x - [1.5d0, 5.0d0 / 6.0d0])) < 1.0d-6
            good = good .and. maxval(abs(fit_values - expected_fit)) < 1.0d-6
            if (.not.good) print *, "AD rectangular least-squares test failed:", which, x, fit_values
            rst = good .and. rst
        end do

        call make_vector_solver(5, solver)
        auto_fcn => vector_ad_rank_deficient
        call obj%set_auto_fcn(auto_fcn, 2, 2)
        x = 0.0d0
        call solver%solve(obj, x, values, ib)
        good = all(ieee_is_finite(x)) .and. all(ieee_is_finite(values))
        good = good .and. abs(sum(x) - 3.0d0) < 1.0d-6
        good = good .and. maxval(abs(values)) < 1.0d-6
        if (.not.good) print *, "AD rank-deficient least-squares test failed:", x, values
        rst = good .and. rst

        call make_vector_solver(6, solver)
        auto_fcn => vector_ad_fit
        call obj%set_auto_fcn(auto_fcn, 3, 2)
        low = [-2.0d0, -2.0d0]
        high = [1.0d0, 3.0d0]
        select type (solver)
        type is (constrained_least_squares_solver)
            call solver%set_lower_limits(low)
            call solver%set_upper_limits(high)
        end select
        x = [0.0d0, 0.0d0]
        call solver%solve(obj, x, fit_values, ib)
        good = all(ieee_is_finite(x)) .and. all(ieee_is_finite(fit_values))
        good = good .and. all(x >= low) .and. all(x <= high)
        good = good .and. maxval(abs(x - [1.0d0, 4.0d0 / 3.0d0])) < 1.0d-5
        if (.not.good) print *, "AD active-bound least-squares test failed:", x, fit_values
        rst = good .and. rst

        low(1) = 1.0d0
        select type (solver)
        type is (constrained_least_squares_solver)
            call solver%set_lower_limits(low)
        end select
        x = [10.0d0, -10.0d0]
        call solver%solve(obj, x, fit_values, ib)
        good = all(ieee_is_finite(x)) .and. all(ieee_is_finite(fit_values))
        good = good .and. all(x >= low) .and. all(x <= high)
        good = good .and. maxval(abs(x - [1.0d0, 4.0d0 / 3.0d0])) < 1.0d-5
        if (.not.good) print *, "AD fixed-bound least-squares test failed:", x, fit_values
        rst = good .and. rst
    end function

    function test_vector_solvers_ad() result(rst)
        class(equation_solver), allocatable :: solver
        type(vecfcn_helper) :: obj
        type(iteration_behavior) :: ib
        procedure(vector_function), pointer :: auto_fcn
        procedure(jacobianfcn), pointer :: user_jac
        real(real64), dimension(2) :: x, values, exact, root
        real(real64), dimension(2,3) :: starts
        integer :: which, start, jac_mode
        logical :: rst, good

        rst = .true.
        auto_fcn => vector_ad_system
        starts(:,1) = [0.5d0, 1.0d0]
        starts(:,2) = [8.0d0, 6.0d0]
        starts(:,3) = [-4.0d0, -2.0d0]
        root = [sqrt(20.5d0), sqrt(13.5d0)]
        call obj%set_auto_fcn(auto_fcn, 2, 2)
        do which = 1, 6
            call make_vector_solver(which, solver)
            do jac_mode = 1, 2
                nullify(user_jac)
                if (jac_mode == 2) user_jac => vector_user_jacobian
                call obj%set_jacobian(user_jac)
                do start = 1, size(starts, 2)
                    x = starts(:,start)
                    vector_ad_calls = 0
                    vector_jac_calls = 0
                    call solver%solve(obj, x, values, ib, args = 1.0d0)
                    call fcn1a(x, exact, args = 1.0d0)
                    good = all(ieee_is_finite(x)) .and. all(ieee_is_finite(values))
                    good = good .and. maxval(abs(abs(x) - root)) < 1.0d-5
                    good = good .and. maxval(abs(exact)) < 1.0d-5
                    good = good .and. maxval(abs(values - exact)) < 1.0d-10
                    good = good .and. (ib%converge_on_fcn .or. ib%converge_on_chng &
                        .or. ib%converge_on_zero_diff)
                    good = good .and. ib%jacobian_count > 0 .and. ib%fcn_count > 1
                    if (jac_mode == 1) then
                        good = good .and. vector_jac_calls == 0
                        good = good .and. vector_ad_calls == ib%fcn_count + 2 * ib%jacobian_count
                    else
                        good = good .and. vector_jac_calls == ib%jacobian_count
                        good = good .and. vector_ad_calls == ib%fcn_count
                    end if
                    if (.not.good) then
                        print *, "AD solver convergence failed:", which, jac_mode, start
                        print *, "Solution/residual:", x, values
                        print *, "Counts:", vector_ad_calls, vector_jac_calls, &
                            ib%fcn_count, ib%jacobian_count
                    end if
                    rst = good .and. rst
                end do
            end do
            nullify(user_jac)
            call obj%set_jacobian(user_jac)
            x = [5.0d0, 3.0d0]
            vector_ad_calls = 0
            call solver%solve(obj, x, values, ib)
            good = all(ieee_is_finite(values)) .and. maxval(abs(values)) < 1.0d-12
            good = good .and. maxval(abs(x - [5.0d0, 3.0d0])) < 1.0d-12
            good = good .and. vector_ad_calls == ib%fcn_count + 2 * ib%jacobian_count
            if (which <= 4) good = good .and. ib%jacobian_count == 0 .and. ib%converge_on_fcn
            if (.not.good) print *, "AD exact-root test failed:", which
            rst = good .and. rst
        end do
    end function
end module
