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
! nonlin_test_optimize.f90

module nonlin_test_optimize
    use iso_fortran_env
    use ieee_arithmetic, only : ieee_is_finite, ieee_value, &
        ieee_positive_inf, ieee_quiet_nan
    use nonlin
    use autodiff, only : dual, scalar_function, operator(+), operator(-), &
        operator(*), operator(**)
    use fortran_test_helper
    implicit none
    private
    public :: test_nelder_mead_1
    public :: test_nelder_mead_2
    public :: test_nelder_mead_3
    public :: test_bfgs_1
    public :: test_bfgs_2
    public :: test_bfgs_3
    public :: test_bfgs_coupled
    public :: test_bfgs_trajectory
    public :: test_nelder_mead_ad
    public :: test_bfgs_ad
    public :: test_bfgs_small_scale
    public :: test_bfgs_negative_curvature
    public :: test_bfgs_restricted_domain

    integer :: bfgs_trace_count = 0
    real(real64) :: bfgs_trace(2,5)

contains
! ******************************************************************************
! TEST FUNCTIONS
! ------------------------------------------------------------------------------
! REF: https://en.wikipedia.org/wiki/Test_functions_for_optimization
! ------------------------------------------------------------------------------
    function rosenbrock(x, args) result(f)
        real(real64), intent(in), dimension(:) :: x
        class(*), intent(in), optional :: args
        real(real64) :: f
        f = 1.0d2 * (x(2) - x(1)**2)**2 + (x(1) - 1.0d0)**2
    end function

! ------------------------------------------------------------------------------
    function rosenbrock2(x, args) result(f)
        real(real64), intent(in), dimension(:) :: x
        class(*), intent(in), optional :: args
        real(real64) :: f, a
        select type (args)
        type is (real(real64))
            a = args
        end select
        f = a * (x(2) - x(1)**2)**2 + (x(1) - 1.0d0)**2
    end function

! ------------------------------------------------------------------------------
    function beale(x, args) result(f)
        real(real64), intent(in), dimension(:) :: x
        class(*), intent(in), optional :: args
        real(real64) :: f
        f = (1.5d0 - x(1) + x(1) * x(2))**2 + &
            (2.25d0 - x(1) + x(1) * x(2)**2)**2 + &
            (2.625d0 - x(1) + x(1) * x(2)**3)**2
    end function

! ------------------------------------------------------------------------------
    function rosenbrock_ad(x, args) result(f)
        type(dual), intent(in), dimension(:) :: x
        class(*), intent(in), optional :: args
        type(dual) :: f
        f = 1.0d2 * (x(2) - x(1)**2)**2 + (x(1) - 1.0d0)**2
    end function

! ------------------------------------------------------------------------------
    function coupled_objective(x, args) result(f)
        !! Evaluates a scaled coupled convex objective with minimum at x=1.
        real(real64), intent(in), dimension(:) :: x
            !! Optimization variables.
        class(*), intent(in), optional :: args
            !! Real-valued positive objective scale.
        real(real64) :: f
            !! Objective value.
        real(real64) :: d, total, scale, weight
        integer :: i, n

        select type (args)
        type is (real(real64))
            scale = args
        class default
            error stop "Missing objective scale"
        end select
        n = size(x)
        total = 0.0d0
        f = 0.0d0
        do i = 1, n
            d = x(i) - 1.0d0
            weight = 0.1d0 + 0.9d0 * real(i, real64) / real(n, real64)
            f = f + 0.5d0 * weight * d*d + 0.01d0 * d**4
            total = total + d
        end do
        f = scale * (f + 0.025d0 * total**2 / real(n, real64))
    end function

! ------------------------------------------------------------------------------
    subroutine coupled_gradient(x, g, args)
        !! Evaluates the analytic gradient of the coupled objective.
        real(real64), intent(in), dimension(:) :: x
            !! Optimization variables.
        real(real64), intent(out), dimension(:) :: g
            !! Gradient at x.
        class(*), intent(in), optional :: args
            !! Real-valued positive objective scale.
        real(real64) :: d, common, scale, weight
        integer :: i, n

        select type (args)
        type is (real(real64))
            scale = args
        class default
            error stop "Missing objective scale"
        end select
        n = size(x)
        common = 0.05d0 * sum(x - 1.0d0) / real(n, real64)
        do i = 1, n
            d = x(i) - 1.0d0
            weight = 0.1d0 + 0.9d0 * real(i, real64) / real(n, real64)
            g(i) = scale * (weight*d + 0.04d0*d**3 + common)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine trace_coupled_gradient(x, g, args)
        !! Records the first five points while evaluating the gradient.
        real(real64), intent(in), dimension(:) :: x
            !! Optimization variables.
        real(real64), intent(out), dimension(:) :: g
            !! Gradient at x.
        class(*), intent(in), optional :: args
            !! Real-valued positive objective scale.

        call coupled_gradient(x, g, args)
        bfgs_trace_count = bfgs_trace_count + 1
        if (bfgs_trace_count <= size(bfgs_trace, 2)) &
            bfgs_trace(:,bfgs_trace_count) = x
    end subroutine

! ------------------------------------------------------------------------------
    function tiny_rosenbrock(x, args) result(f)
        !! The Rosenbrock function scaled to a very small magnitude.
        real(real64), intent(in), dimension(:) :: x
            !! Optimization variables.
        class(*), intent(in), optional :: args
            !! Not used.
        real(real64) :: f
            !! Objective value.

        f = 1.0d-12 * rosenbrock(x)
    end function

! ------------------------------------------------------------------------------
    function double_well(x, args) result(f)
        !! A nonconvex objective with minima at x = 1 and x = -1, and negative
        !! curvature about the origin.
        real(real64), intent(in), dimension(:) :: x
            !! Optimization variables.
        class(*), intent(in), optional :: args
            !! Not used.
        real(real64) :: f
            !! Objective value.

        f = sum((x**2 - 1.0d0)**2)
    end function

! ------------------------------------------------------------------------------
    function log_barrier(x, args) result(f)
        !! An objective with a minimum at x = 1 that is only defined for
        !! positive x.
        real(real64), intent(in), dimension(:) :: x
            !! Optimization variables.
        class(*), intent(in), optional :: args
            !! The real-valued result to return outside of the domain.
        real(real64) :: f
            !! Objective value.

        if (all(x > 0.0d0)) then
            f = 1.0d2 * sum(x - log(x))
        else
            select type (args)
            type is (real(real64))
                f = args
            class default
                error stop "Missing out-of-domain value"
            end select
        end if
    end function

! ******************************************************************************
! NELDER-MEAD METHOD
! ------------------------------------------------------------------------------
    function test_nelder_mead_1() result(check)
        ! Parameters
        real(real64), parameter :: tol = 1.0d-5

        ! Local Variables
        type(nelder_mead) :: solver
        type(fcnnvar_helper) :: obj
        procedure(fcnnvar), pointer :: fcn
        real(real64) :: x(2), fout, xans(2)
        type(iteration_behavior) :: ib
        logical :: check

        ! Initialization
        fcn => rosenbrock
        call obj%set_fcn(fcn, 2)

        ! Define an initial guess - the solution is (1, 1)
        x = 0.0d0

        ! Call the solver
        call solver%solve(obj, x, fout, ib)

        ! Test
        xans = 1.0d0
        if (assert(x, xans, tol)) then
            check = .true.
        else
            check = .false.
            print 100, "Test Failed: Nelder-Mead Test - Rosenbrock Function"
            print 101, "Expected: (", xans(1), ", ", xans(2), ")"
            print 101, "Computed: (", x(1), ", ", x(2), ")"
        end if

        ! ! Display the output
        ! print 101, "Rosenbrock Minimum: (", x(1), ", ", x(2), ")"
        ! print '(AE9.3)', "Function Value: ", fout
        ! print '(AI0)', "Iterations: ", ib%iter_count
        ! print '(AI0)', "Function Evaluations: ", ib%fcn_count

        ! Formatting
100     format(A)
101     format(A, F8.5, A, F8.5, A)
    end function

! ------------------------------------------------------------------------------
    function test_nelder_mead_2() result(check)
        ! Parameters
        real(real64), parameter :: tol = 1.0d-5

        ! Local Variables
        type(nelder_mead) :: solver
        type(fcnnvar_helper) :: obj
        procedure(fcnnvar), pointer :: fcn
        real(real64) :: x(2), fout, xans(2)
        type(iteration_behavior) :: ib
        logical :: check

        ! Initialization
        fcn => beale
        call obj%set_fcn(fcn, 2)

        ! Define an initial guess
        x = 1.0d0

        ! Call the solver
        call solver%solve(obj, x, fout, ib)

        ! Test
        xans = [3.0d0, 0.5d0]
        if (assert(x, xans, tol)) then
            check = .true.
        else
            check = .false.
            print 100, "Test Failed: Nelder-Mead Test - Beale's Function"
            print 101, "Expected: (", xans(1), ", ", xans(2), ")"
            print 101, "Computed: (", x(1), ", ", x(2), ")"
        end if

        ! Formatting
100     format(A)
101     format(A, F8.5, A, F8.5, A)
    end function

! ------------------------------------------------------------------------------
    function test_nelder_mead_3() result(check)
        ! Parameters
        real(real64), parameter :: tol = 1.0d-5

        ! Local Variables
        type(nelder_mead) :: solver
        type(fcnnvar_helper) :: obj
        procedure(fcnnvar), pointer :: fcn
        real(real64) :: x(2), fout, xans(2), a
        type(iteration_behavior) :: ib
        logical :: check

        ! Initialization
        a = 1.0d2
        fcn => rosenbrock2
        call obj%set_fcn(fcn, 2)

        ! Define an initial guess - the solution is (1, 1)
        x = 0.0d0

        ! Call the solver
        call solver%solve(obj, x, fout, ib, args = a)

        ! Test
        xans = 1.0d0
        if (assert(x, xans, tol)) then
            check = .true.
        else
            check = .false.
            print 100, "Test Failed: Nelder-Mead Test - Rosenbrock Function -2"
            print 101, "Expected: (", xans(1), ", ", xans(2), ")"
            print 101, "Computed: (", x(1), ", ", x(2), ")"
        end if

        ! ! Display the output
        ! print 101, "Rosenbrock Minimum: (", x(1), ", ", x(2), ")"
        ! print '(AE9.3)', "Function Value: ", fout
        ! print '(AI0)', "Iterations: ", ib%iter_count
        ! print '(AI0)', "Function Evaluations: ", ib%fcn_count

        ! Formatting
100     format(A)
101     format(A, F8.5, A, F8.5, A)
    end function

! ------------------------------------------------------------------------------
    function test_bfgs_1() result(check)
        ! Parameters
        real(real64), parameter :: tol = 1.0d-5

        ! Local Variables
        type(bfgs) :: solver
        type(fcnnvar_helper) :: obj
        procedure(fcnnvar), pointer :: fcn
        real(real64) :: x(2), fout, xans(2)
        type(iteration_behavior) :: ib
        logical :: check

        ! Initialization
        fcn => rosenbrock
        call obj%set_fcn(fcn, 2)

        ! Define an initial guess - the solution is (1, 1)
        x = 0.0d0

        ! Call the solver
        call solver%solve(obj, x, fout, ib)

        ! Test
        xans = 1.0d0
        if (assert(x, xans, tol)) then
            check = .true.
        else
            check = .false.
            print 100, "Test Failed: BFGS Test - Rosenbrock Function"
            print 101, "Expected: (", xans(1), ", ", xans(2), ")"
            print 101, "Computed: (", x(1), ", ", x(2), ")"
        end if

        ! ! Display the output
        ! print 101, "Rosenbrock Minimum: (", x(1), ", ", x(2), ")"
        ! print '(AE9.3)', "Function Value: ", fout
        ! print '(AI0)', "Iterations: ", ib%iter_count
        ! print '(AI0)', "Function Evaluations: ", ib%fcn_count

        ! Formatting
100     format(A)
101     format(A, F8.5, A, F8.5, A)
    end function

! ------------------------------------------------------------------------------
    function test_bfgs_2() result(check)
        ! Parameters
        real(real64), parameter :: tol = 1.0d-5

        ! Local Variables
        type(bfgs) :: solver
        type(fcnnvar_helper) :: obj
        procedure(fcnnvar), pointer :: fcn
        real(real64) :: x(2), fout, xans(2)
        type(iteration_behavior) :: ib
        logical :: check

        ! Initialization
        fcn => beale
        call obj%set_fcn(fcn, 2)

        ! Define an initial guess
        x = 1.0d0

        ! Call the solver
        call solver%solve(obj, x, fout, ib)

        ! Test
        xans = [3.0d0, 0.5d0]
        if (assert(x, xans, tol)) then
            check = .true.
        else
            check = .false.
            print 100, "Test Failed: BFGS Test - Beale's Function"
            print 101, "Expected: (", xans(1), ", ", xans(2), ")"
            print 101, "Computed: (", x(1), ", ", x(2), ")"
        end if

        ! Formatting
100     format(A)
101     format(A, F8.5, A, F8.5, A)
    end function

! ------------------------------------------------------------------------------
    function test_bfgs_3() result(check)
        ! Parameters
        real(real64), parameter :: tol = 1.0d-5

        ! Local Variables
        type(bfgs) :: solver
        type(fcnnvar_helper) :: obj
        procedure(fcnnvar), pointer :: fcn
        real(real64) :: x(2), fout, xans(2), a
        type(iteration_behavior) :: ib
        logical :: check

        ! Initialization
        a = 1.0d2
        fcn => rosenbrock2
        call obj%set_fcn(fcn, 2)

        ! Define an initial guess - the solution is (1, 1)
        x = 0.0d0

        ! Call the solver
        call solver%solve(obj, x, fout, ib, args = a)

        ! Test
        xans = 1.0d0
        if (assert(x, xans, tol)) then
            check = .true.
        else
            check = .false.
            print 100, "Test Failed: BFGS Test - Rosenbrock Function -2"
            print 101, "Expected: (", xans(1), ", ", xans(2), ")"
            print 101, "Computed: (", x(1), ", ", x(2), ")"
        end if

        ! Formatting
100     format(A)
101     format(A, F8.5, A, F8.5, A)
    end function

! ------------------------------------------------------------------------------
    function test_bfgs_coupled() result(check)
        !! Checks coupled BFGS updates with and without a line search.
        integer, parameter :: n = 8
        type(bfgs) :: solver
        type(fcnnvar_helper) :: obj
        type(iteration_behavior) :: ib
        procedure(fcnnvar), pointer :: fcn
        procedure(gradientfcn), pointer :: grad
        real(real64) :: x(n), g(n), f, scale
        integer :: i, mode, scaling
        logical :: check

        fcn => coupled_objective
        grad => coupled_gradient
        call obj%set_fcn(fcn, n)
        call obj%set_gradient_fcn(grad)
        call solver%set_max_fcn_evals(2000)
        call solver%set_var_tolerance(1.0d-14)
        check = .true.
        do scaling = 1, 2
            scale = 1.0d0
            if (scaling == 2) scale = 1.0d-6
            call solver%set_tolerance(1.0d-9 * scale)
            do mode = 1, 2
                call solver%set_use_line_search(mode == 1)
                do i = 1, n
                    x(i) = 0.2d0 + 0.1d0 * real(i, real64)
                end do
                call solver%solve(obj, x, f, ib, args = scale)
                call coupled_gradient(x, g, scale)
                if (.not.all(ieee_is_finite(x)) .or. &
                    .not.ieee_is_finite(f) .or. &
                    .not.all(ieee_is_finite(g)) .or. &
                    .not.(ib%converge_on_chng .or. &
                    ib%converge_on_zero_diff) .or. &
                    ib%iter_count < 3 .or. &
                    maxval(abs(x - 1.0d0)) > 1.0d-6 .or. &
                    norm2(g) > 1.0d-7 * scale .or. &
                    abs(f - coupled_objective(x, scale)) > 1.0d-12) then
                    check = .false.
                    print *, "BFGS coupled update failed:", scaling, mode
                end if
            end do
        end do
    end function

! ------------------------------------------------------------------------------
    function test_bfgs_trajectory() result(check)
        !! Compares BFGS steps with an independently assembled Hessian update.
        type(bfgs) :: solver
        type(fcnnvar_helper) :: obj
        type(iteration_behavior) :: ib
        procedure(fcnnvar), pointer :: fcn
        procedure(gradientfcn), pointer :: grad
        real(real64) :: x(2), f, scale, g0(2), g1(2), s(2), y(2), bs(2)
        real(real64) :: b(2,2), expected(2), beta, det, yds, sbs
        integer :: i, j, k
        logical :: check

        fcn => coupled_objective
        grad => trace_coupled_gradient
        call obj%set_fcn(fcn, 2)
        call obj%set_gradient_fcn(grad)
        call solver%set_use_line_search(.false.)
        call solver%set_tolerance(1.0d-12)
        scale = 1.0d0
        x = [0.3d0, -0.1d0]
        bfgs_trace_count = 0
        call solver%solve(obj, x, f, ib, args = scale)
        check = bfgs_trace_count >= 5 .and. ieee_is_finite(f) .and. &
            (ib%converge_on_chng .or. ib%converge_on_zero_diff)
        if (.not.check) then
            print *, "BFGS trajectory did not reach the required steps"
            return
        end if
        if (.not.all(ieee_is_finite(bfgs_trace))) then
            print *, "BFGS trajectory contains a nonfinite point"
            check = .false.
            return
        end if

        call coupled_gradient(bfgs_trace(:,1), g0, scale)
        call coupled_gradient(bfgs_trace(:,2), g1, scale)
        s = bfgs_trace(:,2) - bfgs_trace(:,1)
        y = g1 - g0
        beta = dot_product(y, y) / dot_product(y, s)
        b = 0.0d0
        b(1,1) = beta
        b(2,2) = beta
        do k = 2, 3
            call coupled_gradient(bfgs_trace(:,k), g0, scale)
            call coupled_gradient(bfgs_trace(:,k+1), g1, scale)
            s = bfgs_trace(:,k+1) - bfgs_trace(:,k)
            y = g1 - g0
            bs = matmul(b, s)
            yds = dot_product(y, s)
            sbs = dot_product(s, bs)
            if (.not.ieee_is_finite(yds) .or. .not.ieee_is_finite(sbs) .or. &
                yds <= 1.0d-10 .or. sbs <= 0.0d0) then
                print *, "BFGS trajectory did not exercise rank updates"
                check = .false.
                return
            end if
            do j = 1, 2
                do i = 1, 2
                    b(i,j) = b(i,j) + y(i)*y(j)/yds - bs(i)*bs(j)/sbs
                end do
            end do
            det = b(1,1)*b(2,2) - b(1,2)*b(2,1)
            if (.not.ieee_is_finite(det) .or. det <= 0.0d0) then
                print *, "BFGS reference Hessian is not positive definite"
                check = .false.
                return
            end if
            expected(1) = bfgs_trace(1,k+1) - &
                (b(2,2)*g1(1) - b(1,2)*g1(2)) / det
            expected(2) = bfgs_trace(2,k+1) - &
                (b(1,1)*g1(2) - b(2,1)*g1(1)) / det
            if (.not.all(ieee_is_finite(expected)) .or. &
                maxval(abs(expected - bfgs_trace(:,k+2))) > 1.0d-10) then
                print *, "BFGS step differs from reference Hessian update"
                check = .false.
                return
            end if
        end do
    end function

! ------------------------------------------------------------------------------
    function test_nelder_mead_ad() result(check)
        real(real64), parameter :: tol = 1.0d-5
        type(nelder_mead) :: solver
        type(fcnnvar_helper) :: obj
        procedure(scalar_function), pointer :: fcn
        real(real64) :: x(2), fout, xans(2)
        logical :: check

        fcn => rosenbrock_ad
        call obj%set_auto_fcn(fcn, 2)
        x = 0.0d0
        call solver%solve(obj, x, fout)

        xans = 1.0d0
        check = assert(x, xans, tol) .and. abs(fout) <= tol
        if (.not.check) then
            print 100, "Test Failed: Nelder-Mead AD Test - Rosenbrock Function"
            print 101, "Expected: (", xans(1), ", ", xans(2), ")"
            print 101, "Computed: (", x(1), ", ", x(2), ")"
            print 102, "Function Value: ", fout
        end if

100     format(A)
101     format(A, F8.5, A, F8.5, A)
102     format(A, E12.4)
    end function

! ------------------------------------------------------------------------------
    function test_bfgs_ad() result(check)
        real(real64), parameter :: tol = 1.0d-10
        type(bfgs) :: solver
        type(fcnnvar_helper) :: obj
        procedure(scalar_function), pointer :: fcn
        real(real64) :: x(2), g(2), xans(2), gans(2), fout
        logical :: check

        fcn => rosenbrock_ad
        call obj%set_auto_fcn(fcn, 2)

        x = 0.0d0
        call obj%gradient(x, g)
        gans = [-2.0d0, 0.0d0]
        check = assert(g, gans, tol)
        if (.not.check) then
            print 100, "Test Failed: BFGS AD Gradient Test"
            print 101, "Expected: (", gans(1), ", ", gans(2), ")"
            print 101, "Computed: (", g(1), ", ", g(2), ")"
            return
        end if

        x = 0.0d0
        call solver%set_use_line_search(.true.)
        call solver%solve(obj, x, fout)
        xans = 1.0d0
        check = assert(x, xans, 1.0d-5) .and. abs(fout) <= 1.0d-10
        if (.not.check) then
            print 100, "Test Failed: BFGS AD Test - Rosenbrock Function"
            print 101, "Expected: (", xans(1), ", ", xans(2), ")"
            print 101, "Computed: (", x(1), ", ", x(2), ")"
            print 102, "Function Value: ", fout
        end if

100     format(A)
101     format(A, F8.5, A, F8.5, A)
102     format(A, E12.4)
    end function

! ------------------------------------------------------------------------------
    function test_bfgs_small_scale() result(check)
        !! Checks that the Hessian approximation is updated for objectives
        !! with very small magnitudes.
        type(bfgs) :: solver
        type(fcnnvar_helper) :: obj
        type(iteration_behavior) :: ib
        procedure(fcnnvar), pointer :: fcn
        real(real64) :: x(2), f
        logical :: check

        fcn => tiny_rosenbrock
        call obj%set_fcn(fcn, 2)
        call solver%set_tolerance(1.0d-24)
        call solver%set_max_fcn_evals(2000)
        x = [-1.2d0, 1.0d0]
        call solver%solve(obj, x, f, ib)
        check = maxval(abs(x - 1.0d0)) < 1.0d-4
        if (.not.check) print *, "BFGS small scale test failed: ", x
    end function

! ------------------------------------------------------------------------------
    function test_bfgs_negative_curvature() result(check)
        !! Checks that a first step with negative curvature does not corrupt
        !! the Hessian approximation and falsely report convergence.
        type(bfgs) :: solver
        type(fcnnvar_helper) :: obj
        procedure(fcnnvar), pointer :: fcn
        real(real64) :: x(2), f
        logical :: check

        fcn => double_well
        call obj%set_fcn(fcn, 2)
        x = [1.0d-2, 2.0d-2]
        call solver%solve(obj, x, f)
        check = maxval(abs(x - 1.0d0)) < 1.0d-5
        if (.not.check) print *, "BFGS negative curvature test failed: ", x
    end function

! ------------------------------------------------------------------------------
    function test_bfgs_restricted_domain() result(check)
        !! Checks that line search trials outside of the domain of the
        !! objective, returning either Inf or NaN, are rejected.
        type(bfgs) :: solver
        type(fcnnvar_helper) :: obj
        procedure(fcnnvar), pointer :: fcn
        real(real64) :: x(2), f, outside(2)
        integer :: i
        logical :: check

        outside(1) = ieee_value(0.0d0, ieee_positive_inf)
        outside(2) = ieee_value(0.0d0, ieee_quiet_nan)
        fcn => log_barrier
        call obj%set_fcn(fcn, 2)
        check = .true.
        do i = 1, size(outside)
            x = [3.0d0, 5.0d0]
            call solver%solve(obj, x, f, args = outside(i))
            if (.not.(maxval(abs(x - 1.0d0)) < 1.0d-5)) then
                check = .false.
                print *, "BFGS restricted domain test failed:", i, x
            end if
        end do
    end function

! ------------------------------------------------------------------------------
end module
