! MIT License
!
! Copyright (c) 2026 Jason Christopherson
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
module dense_benchmark_problem
    !! Real and dual callbacks for a manufactured nonlinear system.
    use iso_fortran_env, only : real64
    use autodiff, only : dual, assignment(=), operator(+), operator(-), &
        operator(*), operator(**)
    implicit none
    private
    public :: residual, residual_ad, jacobian, real_calls, dual_calls, jac_calls

    integer :: real_calls = 0
        !! Number of ordinary residual callback invocations.
    integer :: dual_calls = 0
        !! Number of dual residual callback invocations.
    integer :: jac_calls = 0
        !! Number of analytic Jacobian callback invocations.
contains
! ------------------------------------------------------------------------------
    subroutine residual(x, f, args)
        !! Evaluates the square or overdetermined manufactured residual.
        real(real64), intent(in), dimension(:) :: x
            !! Current unknowns.
        real(real64), intent(out), dimension(:) :: f
            !! Residual, with N or 2*N entries.
        class(*), intent(in), optional :: args
            !! Unused callback data.
        integer :: i, n
        real(real64) :: coupling

        real_calls = real_calls + 1
        n = size(x)
        coupling = 0.1d0 * sum(x - 1.0d0) / real(n, real64)
        do i = 1, n
            f(i) = x(i) - 1.0d0 + 0.2d0 * (x(i)**2 - 1.0d0) + coupling
            if (size(f) == 2*n) f(n+i) = 0.5d0 * (x(i)**2 - 1.0d0)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine residual_ad(x, f, args)
        !! Evaluates the same residual for forward-mode AD.
        type(dual), intent(in), dimension(:) :: x
            !! Current values and derivative seeds.
        type(dual), intent(out), dimension(:) :: f
            !! Residual values and directional derivatives.
        class(*), intent(in), optional :: args
            !! Unused callback data.
        integer :: i, n
        type(dual) :: coupling

        dual_calls = dual_calls + 1
        n = size(x)
        coupling = 0.0d0
        do i = 1, n
            coupling = coupling + (x(i) - 1.0d0) * (0.1d0 / real(n, real64))
        end do
        do i = 1, n
            f(i) = x(i) - 1.0d0 + 0.2d0 * (x(i)**2 - 1.0d0) + coupling
            if (size(f) == 2*n) f(n+i) = 0.5d0 * (x(i)**2 - 1.0d0)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jacobian(x, a, args)
        !! Evaluates the analytical dense Jacobian.
        real(real64), intent(in), dimension(:) :: x
            !! Current unknowns.
        real(real64), intent(out), dimension(:,:) :: a
            !! Jacobian with N or 2*N rows and N columns.
        class(*), intent(in), optional :: args
            !! Unused callback data.
        integer :: i, n

        jac_calls = jac_calls + 1
        n = size(x)
        a = 0.0d0
        a(1:n,:) = 0.1d0 / real(n, real64)
        do i = 1, n
            a(i,i) = a(i,i) + 1.0d0 + 0.4d0*x(i)
            if (size(a, 1) == 2*n) a(n+i,i) = x(i)
        end do
    end subroutine
end module

program dense_solver_benchmark
    !! Measures dense nonlinear solvers with checked manufactured problems.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use autodiff, only : vector_function
    use benchmark_clock, only : initialize_clock, wall_seconds, clock_resolution
    use nonlin_multi_eqn_mult_var, only : vecfcn_helper, equation_solver, &
        vecfcn, jacobianfcn
    use nonlin_solve, only : newton_solver, quasi_newton_solver
    use nonlin_least_squares, only : least_squares_solver, &
        constrained_least_squares_solver
    use nonlin_continuation, only : continuation_solver
    use nonlin_types, only : iteration_behavior
    use dense_benchmark_problem, only : residual, residual_ad, jacobian, &
        real_calls, dual_calls, jac_calls
    implicit none

    character(len=32) :: method, derivative, problem, arg
    integer :: n, m, repetitions, stat, i, total_iter, total_fcn, total_jac
    integer :: saved_real, saved_dual, saved_jac
    real(real64) :: start, elapsed, total_time, max_error, max_residual
    real(real64) :: max_return_difference, expected, kkt_error, jac_tolerance
    real(real64), allocatable, dimension(:) :: x, f, checked, v, plus, minus
    real(real64), allocatable, dimension(:,:) :: j
    type(vecfcn_helper) :: equations
    type(iteration_behavior) :: info
    class(equation_solver), allocatable :: solver
    procedure(vecfcn), pointer :: real_ptr
    procedure(vector_function), pointer :: dual_ptr
    procedure(jacobianfcn), pointer :: jac_ptr

    method = "newton"
    derivative = "analytic"
    problem = "root"
    n = 64
    repetitions = 10
    if (command_argument_count() > 5) error stop "Too many arguments"
    if (command_argument_count() >= 1) call get_command_argument(1, method)
    if (command_argument_count() >= 2) then
        call get_command_argument(2, arg)
        read(arg, *, iostat=stat) n
        if (stat /= 0) error stop "Invalid dimension"
    end if
    if (n < 2 .or. n > 512) error stop "Dimension must be between 2 and 512"
    if (command_argument_count() >= 3) then
        call get_command_argument(3, arg)
        read(arg, *, iostat=stat) repetitions
        if (stat /= 0) error stop "Invalid repetitions"
    end if
    if (repetitions < 1 .or. repetitions > 100000) &
        error stop "Repetitions must be between 1 and 100000"
    if (command_argument_count() >= 4) call get_command_argument(4, derivative)
    if (derivative /= "analytic" .and. derivative /= "fd" .and. &
        derivative /= "ad") error stop "Unknown Jacobian mode"
    if (command_argument_count() >= 5) call get_command_argument(5, problem)
    if (problem /= "root" .and. problem /= "active") &
        error stop "Unknown problem"

    select case (method)
    case ("newton")
        allocate(newton_solver :: solver)
    case ("quasi")
        allocate(quasi_newton_solver :: solver)
    case ("least")
        allocate(least_squares_solver :: solver)
    case ("constrained")
        allocate(constrained_least_squares_solver :: solver)
    case ("continuation", "pseudo")
        allocate(continuation_solver :: solver)
        select type (solver)
        type is (continuation_solver)
            call solver%set_use_pseudo_arclength(method == "pseudo")
        end select
    case default
        error stop "Unknown solver"
    end select
    if (problem == "active" .and. method /= "constrained") &
        error stop "Active problem requires constrained solver"
    m = n
    if (method == "least" .or. method == "constrained") m = 2*n
    allocate(x(n), f(m), checked(m), v(n), plus(m), minus(m), j(m,n))
    select type (solver)
    type is (constrained_least_squares_solver)
        if (problem == "active") then
            call solver%set_lower_limits(spread(0.0d0, 1, n))
            call solver%set_upper_limits(spread(0.8d0, 1, n))
        else
            call solver%set_lower_limits(spread(0.0d0, 1, n))
            call solver%set_upper_limits(spread(2.0d0, 1, n))
        end if
    end select
    real_ptr => residual
    dual_ptr => residual_ad
    jac_ptr => jacobian
    call equations%set_fcn(real_ptr, m, n)
    if (derivative == "ad") call equations%set_auto_fcn(dual_ptr, m, n)
    if (derivative == "analytic") call equations%set_jacobian(jac_ptr)
    call equations%set_thread_count(1)
    call solver%set_fcn_tolerance(1.0d-8)
    call solver%set_max_fcn_evals(1000)
    call initialize_clock()

    ! Check both the selected Jacobian path and the analytic reference.
    x = 0.5d0
    do i = 1, n
        v(i) = 0.5d0 + real(mod(i, 17), real64) / 17.0d0
    end do
    call residual(x + 1.0d-6*v, plus)
    call residual(x - 1.0d-6*v, minus)
    call jacobian(x, j)
    if (.not.all(ieee_is_finite(j))) error stop "Nonfinite analytic Jacobian"
    if (maxval(abs(matmul(j,v) - (plus-minus)/2.0d-6)) > 1.0d-7) &
        error stop "Analytic Jacobian check failed"
    call equations%jacobian(x, j)
    if (.not.all(ieee_is_finite(j))) error stop "Nonfinite selected Jacobian"
    jac_tolerance = 1.0d-7
    if (derivative == "fd") jac_tolerance = 1.0d-4
    if (maxval(abs(matmul(j,v) - (plus-minus)/2.0d-6)) > jac_tolerance) then
        print "(A,ES12.4)", "Jacobian directional error: ", &
            maxval(abs(matmul(j,v) - (plus-minus)/2.0d-6))
        error stop "Selected Jacobian check failed"
    end if

    call run_solve(.false.)
    real_calls = 0
    dual_calls = 0
    jac_calls = 0
    total_time = 0.0d0
    total_iter = 0
    total_fcn = 0
    total_jac = 0
    max_error = 0.0d0
    max_residual = 0.0d0
    max_return_difference = 0.0d0
    kkt_error = 0.0d0
    do i = 1, repetitions
        call run_solve(.true.)
    end do
    if (total_time <= 0.0d0) error stop "Wall clock did not advance"
    if (derivative == "analytic" .and. jac_calls == 0) &
        error stop "Analytic Jacobian callback was not exercised"
    if (derivative == "ad" .and. dual_calls <= total_fcn) &
        error stop "AD Jacobian was not exercised"
    if (derivative == "fd" .and. real_calls <= total_fcn) &
        error stop "Finite differences were not exercised"

    print "(A,A)", "Solver: ", trim(method)
    print "(A,A)", "Problem: ", trim(problem)
    print "(A,A)", "Jacobian mode: ", trim(derivative)
    print "(A,I0,A,I0)", "Variables: ", n, "; residuals: ", m
    print "(A,I0)", "Timed solves: ", repetitions
    print "(A,ES12.4)", "Clock resolution seconds: ", clock_resolution
    print "(A,F0.9)", "Mean solve seconds: ", total_time / repetitions
    print "(A,I0)", "Total iterations: ", total_iter
    print "(A,I0)", "Solver-reported residual evaluations: ", total_fcn
    print "(A,I0)", "Solver-reported Jacobian evaluations: ", total_jac
    print "(A,I0)", "Real callback calls: ", real_calls
    print "(A,I0)", "Dual callback calls: ", dual_calls
    print "(A,I0)", "Analytic Jacobian calls: ", jac_calls
    print "(A,ES12.4)", "Maximum solution error: ", max_error
    print "(A,ES12.4)", "Maximum checked residual: ", max_residual
    print "(A,ES12.4)", "Maximum returned residual difference: ", &
        max_return_difference
    if (problem == "active") &
        print "(A,ES12.4)", "Maximum projected gradient: ", kkt_error

contains
! ------------------------------------------------------------------------------
    subroutine run_solve(timed)
        !! Solves once and independently verifies its result after timing.
        logical, intent(in) :: timed
            !! True to accumulate measurements.
        real(real64) :: error, residual_max, difference, projected
        integer :: row

        do row = 1, n
            x(row) = 0.3d0 + 0.3d0 * real(mod(row, 17), real64) / 16.0d0
        end do
        start = wall_seconds()
        call solver%solve(equations, x, f, info)
        elapsed = wall_seconds() - start
        if (.not.ieee_is_finite(elapsed) .or. elapsed < 0.0d0) &
            error stop "Invalid elapsed time"
        if (.not.all(ieee_is_finite(x))) error stop "Nonfinite solution"
        if (.not.all(ieee_is_finite(f))) error stop "Nonfinite residual"
        if (.not.(info%converge_on_fcn .or. info%converge_on_chng .or. &
            info%converge_on_zero_diff)) error stop "Solver did not converge"
        saved_real = real_calls
        saved_dual = dual_calls
        saved_jac = jac_calls
        call residual(x, checked)
        if (problem == "active") call jacobian(x, j)
        real_calls = saved_real
        dual_calls = saved_dual
        jac_calls = saved_jac
        if (.not.all(ieee_is_finite(checked))) &
            error stop "Nonfinite independently checked residual"
        expected = 1.0d0
        if (problem == "active") expected = 0.8d0
        error = maxval(abs(x - expected))
        residual_max = maxval(abs(checked))
        difference = maxval(abs(f - checked))
        projected = 0.0d0
        if (problem == "active") then
            v = matmul(transpose(j), checked)
            projected = maxval(abs(x - min(0.8d0, max(0.0d0, x-v))))
        end if
        if (error > 1.0d-6) then
            print "(A,ES12.4)", "Solution error: ", error
            print "(A,2ES12.4)", "Solution range: ", minval(x), maxval(x)
            if (problem == "active") &
                print "(A,ES12.4)", "Projected gradient: ", projected
            print "(A,3L2)", "Convergence flags (fcn, change, zero diff): ", &
                info%converge_on_fcn, info%converge_on_chng, &
                info%converge_on_zero_diff
            print "(A,3I8)", "Iterations, residuals, Jacobians: ", &
                info%iter_count, info%fcn_count, info%jacobian_count
            error stop "Solution accuracy check failed"
        end if
        if (difference > 1.0d-8) error stop "Returned residual mismatch"
        if (problem == "root") then
            if (residual_max > 1.0d-8) error stop "Residual check failed"
        else
            if (any(x < -1.0d-12) .or. any(x > 0.8d0 + 1.0d-12)) &
                error stop "Bound feasibility check failed"
            if (projected > 1.0d-6) error stop "Projected gradient check failed"
        end if
        if (timed) then
            total_time = total_time + elapsed
            total_iter = total_iter + info%iter_count
            total_fcn = total_fcn + info%fcn_count
            total_jac = total_jac + info%jacobian_count
            max_error = max(max_error, error)
            max_residual = max(max_residual, residual_max)
            max_return_difference = max(max_return_difference, difference)
            kkt_error = max(kkt_error, projected)
        end if
    end subroutine
end program
