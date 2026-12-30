! nonlin_test_monitor.f90
module nonlin_test_monitor
    use iso_fortran_env
    use ieee_arithmetic, only : ieee_is_nan
    use nonlin
    implicit none
    private
    public :: test_iteration_monitor
    public :: test_require_residual_convergence
    public :: test_singular_jacobian_report
    public :: test_continuation_rectangular

    type, extends(continuation_solver) :: newton_path_solver
        !! H(x, lambda) = F(x) - (1 - lambda) F(x0)
    contains
        procedure :: homotopy => np_homotopy
        procedure :: homotopy_jacobian => np_jacobian
        procedure :: homotopy_lambda_derivative => np_lambda_derivative
    end type

contains
! ------------------------------------------------------------------------------
    subroutine quadratic(x, f, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        f(1) = x(1)**2 - 2.0d0
    end subroutine

    subroutine inconsistent(x, f, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        f(1) = x(1) - 1.0d0
        f(2) = x(1) + 1.0d0
    end subroutine

    subroutine redundant_system(x, f, args)
        !! Three equations in two unknowns, one redundant, with a root at (3, 4)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        f(1) = x(1)**2 + x(2)**2 - 25.0d0
        f(2) = x(1) - x(2) + 1.0d0
        f(3) = 2.0d0 * f(2)
    end subroutine

    subroutine singular_system(x, f, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:) :: f
        class(*), intent(in), optional :: args
        f(1) = x(1) + x(2) - 1.0d0
        f(2) = x(1) + x(2) - 2.0d0
    end subroutine

    subroutine quadratic_jacobian(x, jac, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:,:) :: jac
        class(*), intent(in), optional :: args
        jac(1,1) = 2.0d0 * x(1)
    end subroutine

    subroutine inconsistent_jacobian(x, jac, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:,:) :: jac
        class(*), intent(in), optional :: args
        jac = 1.0d0
    end subroutine

    subroutine redundant_jacobian(x, jac, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:,:) :: jac
        class(*), intent(in), optional :: args
        jac(1,:) = 2.0d0 * x
        jac(2,:) = [1.0d0, -1.0d0]
        jac(3,:) = 2.0d0 * jac(2,:)
    end subroutine

    subroutine singular_jacobian(x, jac, args)
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(out), dimension(:,:) :: jac
        class(*), intent(in), optional :: args
        jac = 1.0d0
    end subroutine

! ------------------------------------------------------------------------------
    subroutine stop_at_once(iter, x, fvec, stop, args)
        integer, intent(in) :: iter
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(in), dimension(:) :: fvec
        logical, intent(inout) :: stop
        class(*), intent(in), optional :: args
        stop = .true.
    end subroutine

! ------------------------------------------------------------------------------
    subroutine np_homotopy(this, fcn, x, x0, lambda, h, args)
        class(newton_path_solver), intent(inout) :: this
        class(vecfcn_helper), intent(inout) :: fcn
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(in), dimension(:) :: x0
        real(real64), intent(in) :: lambda
        real(real64), intent(out), dimension(:) :: h
        class(*), intent(in), optional :: args
        real(real64) :: f0(size(h))
        call fcn%fcn(x0, f0, args)
        call fcn%fcn(x, h, args)
        h = h - (1.0d0 - lambda) * f0
    end subroutine

    subroutine np_jacobian(this, fcn, x, x0, lambda, jac, args)
        class(newton_path_solver), intent(inout) :: this
        class(vecfcn_helper), intent(inout) :: fcn
        real(real64), intent(inout), dimension(:) :: x
        real(real64), intent(in), dimension(:) :: x0
        real(real64), intent(in) :: lambda
        real(real64), intent(out), dimension(:,:) :: jac
        class(*), intent(in), optional :: args
        call fcn%jacobian(x, jac, args = args)
    end subroutine

    subroutine np_lambda_derivative(this, fcn, x, x0, lambda, deriv, args)
        class(newton_path_solver), intent(inout) :: this
        class(vecfcn_helper), intent(inout) :: fcn
        real(real64), intent(in), dimension(:) :: x
        real(real64), intent(in), dimension(:) :: x0
        real(real64), intent(in) :: lambda
        real(real64), intent(out), dimension(:) :: deriv
        class(*), intent(in), optional :: args
        call fcn%fcn(x0, deriv, args)
    end subroutine

! ------------------------------------------------------------------------------
    function test_iteration_monitor() result(check)
        logical :: check
        type(vecfcn_helper) :: equations
        type(newton_solver) :: newton
        type(quasi_newton_solver) :: quasi
        type(least_squares_solver) :: lsq
        type(continuation_solver) :: continuation

        check = .true.
        if (.not.stops(newton)) check = .false.
        if (.not.stops(quasi)) check = .false.
        if (.not.stops(lsq)) check = .false.
        if (.not.stops(continuation)) check = .false.
        if (.not.check) print *, "Iteration monitor test failed."

    contains
        logical function stops(solver)
            class(equation_solver), intent(inout) :: solver
            procedure(vecfcn), pointer :: fcn
            procedure(jacobianfcn), pointer :: jac
            procedure(iteration_monitor), pointer :: monitor
            type(iteration_behavior) :: ib
            real(real64) :: x(1), f(1)

            fcn => quadratic
            jac => quadratic_jacobian
            monitor => stop_at_once
            call equations%set_fcn(fcn, 1, 1)
            call equations%set_jacobian(jac)
            call solver%set_iteration_monitor(monitor)
            x = 10.0d0
            call solver%solve(equations, x, f, ib)
            stops = ib%stopped_by_monitor .and. ieee_is_nan(f(1)) .and. &
                ib%iter_count <= 2

            ! Removing the monitor restores normal behavior
            call solver%set_iteration_monitor()
            x = 1.0d0
            call solver%solve(equations, x, f, ib)
            stops = stops .and. .not.ib%stopped_by_monitor .and. &
                abs(x(1) - sqrt(2.0d0)) < 1.0d-6
        end function
    end function

! ------------------------------------------------------------------------------
    function test_require_residual_convergence() result(check)
        logical :: check
        type(vecfcn_helper) :: equations
        type(newton_solver) :: newton
        type(least_squares_solver) :: lsq
        type(iteration_behavior) :: ib
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        real(real64) :: x(1), f(1), f2(2)

        check = .true.

        ! A loose step tolerance ends the iteration far from the root
        fcn => quadratic
        jac => quadratic_jacobian
        call equations%set_fcn(fcn, 1, 1)
        call equations%set_jacobian(jac)
        call newton%set_var_tolerance(1.0d0)
        x = 2.0d0
        call newton%solve(equations, x, f, ib)
        if (.not.ib%converge_on_chng .or. abs(f(1)) < 1.0d-8) check = .false.

        call newton%set_require_residual_convergence(.true.)
        x = 2.0d0
        call newton%solve(equations, x, f, ib)
        if (.not.ib%converge_on_fcn .or. abs(f(1)) >= 1.0d-8) check = .false.

        ! A least-squares minimum is not a root
        fcn => inconsistent
        jac => inconsistent_jacobian
        call equations%set_fcn(fcn, 2, 1)
        call equations%set_jacobian(jac)
        x = 5.0d0
        call lsq%solve(equations, x, f2, ib)
        if (ieee_is_nan(f2(1))) check = .false.

        call lsq%set_require_residual_convergence(.true.)
        x = 5.0d0
        call lsq%solve(equations, x, f2, ib)
        if (ib%converge_on_fcn .or. .not.ieee_is_nan(f2(1))) check = .false.

        if (.not.check) print *, "Require residual convergence test failed."
    end function

! ------------------------------------------------------------------------------
    function test_singular_jacobian_report() result(check)
        logical :: check
        type(vecfcn_helper) :: equations
        type(newton_solver) :: newton
        type(least_squares_solver) :: lsq
        type(iteration_behavior) :: ib
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        real(real64) :: x(2), f(2)

        fcn => singular_system
        jac => singular_jacobian
        call equations%set_fcn(fcn, 2, 2)
        call equations%set_jacobian(jac)
        x = 0.0d0
        call newton%solve(equations, x, f, ib)
        check = ib%singular_jacobian

        x = 0.0d0
        call lsq%solve(equations, x, f, ib)
        check = check .and. ib%singular_jacobian
        if (.not.check) print *, "Singular Jacobian report test failed."
    end function

! ------------------------------------------------------------------------------
    function test_continuation_rectangular() result(check)
        logical :: check
        type(vecfcn_helper) :: equations
        type(newton_path_solver) :: solver
        type(iteration_behavior) :: ib
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        real(real64) :: x(2), f(3)
        integer :: mode

        fcn => redundant_system
        jac => redundant_jacobian
        call equations%set_fcn(fcn, 3, 2)
        call equations%set_jacobian(jac)
        call solver%set_max_fcn_evals(500)
        check = .true.
        do mode = 1, 2
            call solver%set_use_pseudo_arclength(mode == 2)
            x = [5.0d0, 5.0d0]
            call solver%solve(equations, x, f, ib)
            if (.not.ib%converge_on_fcn .or. &
                maxval(abs(x - [3.0d0, 4.0d0])) > 1.0d-6) then
                check = .false.
                print *, "Rectangular continuation test failed:", mode, x
            end if
        end do
    end function
end module
