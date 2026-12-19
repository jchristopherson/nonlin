! MIT License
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
module other_benchmark_problem
    !! Checked objectives and scalar roots with callback counters.
    use iso_fortran_env, only : int64, real64
    use autodiff, only : dual, assignment(=), operator(+), operator(-), &
        operator(*), operator(**)
    implicit none
    private
    public :: objective
    public :: objective_ad
    public :: objective_gradient
    public :: root_function
    public :: root_derivative
    public :: root_problem
    public :: real_calls
    public :: dual_calls
    public :: gradient_calls
    public :: root_calls
    public :: diff_calls

    integer(int64) :: real_calls = 0, dual_calls = 0, gradient_calls = 0
        !! Counts of real objective, dual objective, and analytic gradients.
    integer(int64) :: root_calls = 0, diff_calls = 0
        !! Counts of scalar residual and analytic derivative callbacks.
    character(len=16) :: root_problem = "cubic"
        !! Selected manufactured scalar problem.
contains
! ------------------------------------------------------------------------------
    function objective(x, args) result(f)
        !! Coupled positive-definite quadratic plus quartic objective.
        real(real64), intent(in), dimension(:) :: x
            !! Optimization variables.
        class(*), intent(in), optional :: args
            !! Unused context.
        real(real64) :: f
            !! Objective value; the unique minimum is zero at x=1.
        real(real64) :: d, total, weight
        integer :: i, n
        real_calls = real_calls + 1
        n = size(x)
        total = 0.0d0
        f = 0.0d0
        do i = 1, n
            d = x(i) - 1.0d0
            weight = 1.0d0 + 4.0d0 * real(i - 1, real64) / real(n, real64)
            f = f + 0.5d0 * weight * d*d + 0.025d0 * d**4
            total = total + d
        end do
        f = f + (0.05d0 / real(n, real64)) * total**2
    end function

! ------------------------------------------------------------------------------
    function objective_ad(x, args) result(f)
        !! Dual-valued version of the same objective.
        type(dual), intent(in), dimension(:) :: x
            !! Dual-valued optimization variables.
        class(*), intent(in), optional :: args
            !! Unused context.
        type(dual) :: f
            !! Objective value and directional derivative.
        type(dual) :: d, total
        real(real64) :: weight
        integer :: i, n
        dual_calls = dual_calls + 1
        n = size(x)
        total = 0.0d0
        f = 0.0d0
        do i = 1, n
            d = x(i) - 1.0d0
            weight = 1.0d0 + 4.0d0 * real(i - 1, real64) / real(n, real64)
            f = f + 0.5d0 * weight * d*d + 0.025d0 * d**4
            total = total + d
        end do
        f = f + (0.05d0 / real(n, real64)) * total**2
    end function

! ------------------------------------------------------------------------------
    subroutine objective_gradient(x, g, args)
        !! Analytic gradient of the manufactured objective.
        real(real64), intent(in), dimension(:) :: x
            !! Optimization variables.
        real(real64), intent(out), dimension(:) :: g
            !! Gradient at X.
        class(*), intent(in), optional :: args
            !! Unused context.
        real(real64) :: d, common, weight
        integer :: i, n
        gradient_calls = gradient_calls + 1
        n = size(x)
        common = 0.1d0 * sum(x - 1.0d0) / real(n, real64)
        do i = 1, n
            d = x(i) - 1.0d0
            weight = 1.0d0 + 4.0d0 * real(i - 1, real64) / real(n, real64)
            g(i) = weight * d + 0.1d0 * d**3 + common
        end do
    end subroutine

! ------------------------------------------------------------------------------
    function root_function(x, args) result(f)
        !! Evaluates the selected bracketed scalar root problem.
        real(real64), intent(in) :: x
            !! Scalar argument.
        class(*), intent(in), optional :: args
            !! Unused context.
        real(real64) :: f
            !! Scalar residual.
        root_calls = root_calls + 1
        if (root_problem == "cubic") then
            f = x**3 - 2.0d0
        else
            f = cos(x) - x
        end if
    end function

! ------------------------------------------------------------------------------
    function root_derivative(x, args) result(df)
        !! Evaluates the analytic scalar derivative.
        real(real64), intent(in) :: x
            !! Scalar argument.
        class(*), intent(in), optional :: args
            !! Unused context.
        real(real64) :: df
            !! Derivative at X.
        diff_calls = diff_calls + 1
        if (root_problem == "cubic") then
            df = 3.0d0 * x*x
        else
            df = -sin(x) - 1.0d0
        end if
    end function
end module

program other_solver_benchmark
    !! Measures checked optimization and scalar root solves.
    !! Arguments select the solver, dimension, repetitions, callback mode,
    !! statistics collection, and scalar root problem; invalid values stop.
    use iso_fortran_env, only : int64, real64
    use ieee_arithmetic, only : ieee_is_finite
    use autodiff, only : scalar_function
    use benchmark_clock, only : initialize_clock, wall_seconds, clock_resolution
    use nonlin_multi_var, only : fcnnvar_helper, fcnnvar, gradientfcn, &
        equation_optimizer
    use nonlin_single_var, only : fcn1var_helper, fcn1var, equation_solver_1var
    use nonlin_optimize, only : bfgs, nelder_mead
    use nonlin_solve, only : brent_solver, newton_1var_solver
    use nonlin_types, only : iteration_behavior, value_pair
    use other_benchmark_problem, only : objective, objective_ad, &
        objective_gradient, root_function, root_derivative, root_problem, &
        real_calls, dual_calls, gradient_calls, root_calls, diff_calls
    implicit none

    character(len=32) :: method, mode, stats, problem, arg
    integer :: n, repetitions, stat, i
    integer(int64) :: total_iter, total_fcn, total_grad
    integer(int64) :: saved_real, saved_dual, saved_grad, saved_root, saved_diff
    real(real64) :: start, elapsed, total_time, max_error, max_value
    real(real64) :: max_gradient, max_return_diff, expected_root
    real(real64) :: xr, result, checked, error, gnorm, difference
    real(real64), allocatable, dimension(:) :: x, g, v
    real(real64), allocatable, dimension(:,:) :: simplex
    class(equation_optimizer), allocatable :: optimizer
    class(equation_solver_1var), allocatable :: scalar_solver
    type(fcnnvar_helper) :: objective_helper
    type(fcn1var_helper) :: root_helper
    type(iteration_behavior) :: ib
    type(value_pair) :: limits
    procedure(fcnnvar), pointer :: real_ptr
    procedure(scalar_function), pointer :: ad_ptr
    procedure(gradientfcn), pointer :: gradient_ptr
    procedure(fcn1var), pointer :: root_ptr, diff_ptr
    logical :: has_stats, optimize

    method = "bfgs"
    mode = "analytic"
    stats = "stats"
    problem = "cubic"
    n = 16
    repetitions = 10
    if (command_argument_count() > 6) error stop "Too many arguments"
    if (command_argument_count() >= 1) call get_command_argument(1, method)
    if (command_argument_count() >= 2) then
        call get_command_argument(2, arg)
        read(arg, *, iostat=stat) n
        if (stat /= 0) error stop "Invalid dimension"
    end if
    if (command_argument_count() >= 3) then
        call get_command_argument(3, arg)
        read(arg, *, iostat=stat) repetitions
        if (stat /= 0) error stop "Invalid repetitions"
    end if
    if (command_argument_count() >= 4) call get_command_argument(4, mode)
    if (command_argument_count() >= 5) call get_command_argument(5, stats)
    if (command_argument_count() >= 6) call get_command_argument(6, problem)
    if (repetitions < 1 .or. repetitions > 1000000) &
        error stop "Repetitions must be between 1 and 1000000"
    if (stats /= "stats" .and. stats /= "nostats") &
        error stop "Statistics mode must be stats or nostats"
    has_stats = stats == "stats"
    optimize = method == "bfgs" .or. method == "nelder"

    select case (method)
    case ("bfgs")
        if (mode /= "analytic" .and. mode /= "ad" .and. mode /= "fd") &
            error stop "BFGS mode must be analytic, ad, or fd"
        allocate(bfgs :: optimizer)
    case ("nelder")
        if (mode /= "real" .and. mode /= "ad") &
            error stop "Nelder-Mead mode must be real or ad"
        allocate(nelder_mead :: optimizer)
    case ("brent")
        if (mode /= "none") error stop "Brent mode must be none"
        allocate(brent_solver :: scalar_solver)
    case ("newton1")
        if (mode /= "analytic" .and. mode /= "fd") &
            error stop "Scalar Newton mode must be analytic or fd"
        allocate(newton_1var_solver :: scalar_solver)
    case default
        error stop "Unknown solver"
    end select

    if (optimize) then
        if (n < 2 .or. n > 512) error stop "Dimension must be between 2 and 512"
        allocate(x(n), g(n), v(n), simplex(n,n+1))
        real_ptr => objective
        ad_ptr => objective_ad
        gradient_ptr => objective_gradient
        if (mode == "ad") then
            call objective_helper%set_auto_fcn(ad_ptr, n)
        else
            call objective_helper%set_fcn(real_ptr, n)
        end if
        if (mode == "analytic") &
            call objective_helper%set_gradient_fcn(gradient_ptr)
        call optimizer%set_tolerance(1.0d-12)
        if (method == "bfgs") then
            call optimizer%set_tolerance(1.0d-7)
            call optimizer%set_max_fcn_evals(1000)
        else
            call optimizer%set_max_fcn_evals(20000)
        end if
        do i = 1, n
            x(i) = 0.3d0 + 0.3d0 * real(mod(i, 17), real64) / 16.0d0
            v(i) = 0.5d0 + real(mod(i, 11), real64) / 11.0d0
        end do
        do i = 1, n+1
            simplex(:,i) = x
        end do
        do i = 1, n
            simplex(i,i+1) = simplex(i,i+1) + 1.0d0
        end do
        call objective_gradient(x, g)
        checked = (objective(x + 1.0d-6*v) - &
            objective(x - 1.0d-6*v)) / 2.0d-6
        if (abs(dot_product(g,v) - checked) > 1.0d-6) &
            error stop "Analytic gradient check failed"
        if (method == "bfgs") then
            call objective_helper%gradient(x, g)
            if (abs(dot_product(g,v) - checked) > 1.0d-4) &
                error stop "Selected gradient check failed"
        end if
    else
        if (n /= 1) error stop "Scalar solvers require dimension 1"
        if (problem /= "cubic" .and. problem /= "cosine") &
            error stop "Root problem must be cubic or cosine"
        root_problem = problem
        root_ptr => root_function
        diff_ptr => root_derivative
        call root_helper%set_fcn(root_ptr)
        if (method == "newton1" .and. mode == "analytic") &
            call root_helper%set_diff(diff_ptr)
        limits%x1 = 0.0d0
        limits%x2 = 2.0d0
        expected_root = 1.2599210498948732d0
        if (problem == "cosine") then
            limits%x2 = 1.0d0
            expected_root = 0.7390851332151607d0
        end if
        call scalar_solver%set_fcn_tolerance(1.0d-10)
        call scalar_solver%set_var_tolerance(1.0d-12)
        call scalar_solver%set_max_fcn_evals(100)
    end if
    call initialize_clock()
    call run_solve(.false.)
    real_calls = 0
    dual_calls = 0
    gradient_calls = 0
    root_calls = 0
    diff_calls = 0
    total_time = 0.0d0
    total_iter = 0
    total_fcn = 0
    total_grad = 0
    max_error = 0.0d0
    max_value = 0.0d0
    max_gradient = 0.0d0
    max_return_diff = 0.0d0
    do i = 1, repetitions
        call run_solve(.true.)
    end do
    if (total_time <= 0.0d0) error stop "Wall clock did not advance"
    if (method == "bfgs" .and. mode == "analytic" .and. &
        gradient_calls == 0) error stop "Analytic gradient not exercised"
    if (method == "bfgs" .and. mode == "ad" .and. &
        dual_calls < int(n+1, int64)*repetitions) &
        error stop "AD gradient not exercised"
    if (method == "bfgs" .and. mode == "fd" .and. &
        real_calls < int(n+1, int64)*repetitions) &
        error stop "Finite-difference gradient not exercised"
    if (method == "nelder" .and. mode == "ad" .and. &
        dual_calls < int(n+1, int64)*repetitions) &
        error stop "AD objective not exercised"
    if (method == "newton1" .and. mode == "analytic" .and. &
        diff_calls == 0) error stop "Analytic derivative not exercised"

    print "(A,A)", "Solver: ", trim(method)
    print "(A,A)", "Mode: ", trim(mode)
    print "(A,A)", "Statistics: ", trim(stats)
    if (.not.optimize) print "(A,A)", "Root problem: ", trim(problem)
    print "(A,I0)", "Variables: ", n
    print "(A,I0)", "Timed solves: ", repetitions
    print "(A,ES12.4)", "Clock resolution seconds: ", clock_resolution
    print "(A,F0.9)", "Mean solve seconds: ", total_time / repetitions
    if (has_stats) then
        print "(A,I0)", "Total iterations: ", total_iter
        print "(A,I0)", "Solver-reported function evaluations: ", total_fcn
        print "(A,I0)", "Solver-reported derivative evaluations: ", total_grad
    end if
    print "(A,I0)", "Real objective calls: ", real_calls
    print "(A,I0)", "Dual objective calls: ", dual_calls
    print "(A,I0)", "Analytic gradient calls: ", gradient_calls
    print "(A,I0)", "Root callback calls: ", root_calls
    print "(A,I0)", "Root derivative calls: ", diff_calls
    print "(A,ES12.4)", "Maximum solution error: ", max_error
    print "(A,ES12.4)", "Maximum checked value: ", max_value
    print "(A,ES12.4)", "Maximum gradient norm: ", max_gradient
    print "(A,ES12.4)", "Maximum returned value difference: ", max_return_diff

contains
! ------------------------------------------------------------------------------
    subroutine run_solve(timed)
        !! Executes one timed solve and checks the result independently.
        logical, intent(in) :: timed
            !! True when measurements should be accumulated.
        integer :: j

        if (optimize) then
            x = simplex(:,1)
            select type (optimizer)
            type is (nelder_mead)
                call optimizer%set_simplex(simplex)
            end select
        else
            xr = 0.0d0
        end if
        start = wall_seconds()
        if (optimize) then
            if (has_stats) then
                call optimizer%solve(objective_helper, x, result, ib)
            else
                call optimizer%solve(objective_helper, x, result)
            end if
        else
            if (has_stats) then
                call scalar_solver%solve(root_helper, xr, limits, result, ib)
            else
                call scalar_solver%solve(root_helper, xr, limits, result)
            end if
        end if
        elapsed = wall_seconds() - start
        if (.not.ieee_is_finite(elapsed) .or. elapsed < 0.0d0) &
            error stop "Invalid elapsed time"
        if (.not.ieee_is_finite(result)) error stop "Nonfinite solver result"
        if (has_stats) then
            if (.not.(ib%converge_on_fcn .or. ib%converge_on_chng .or. &
                ib%converge_on_zero_diff)) error stop "Solver did not converge"
        end if
        saved_real = real_calls
        saved_dual = dual_calls
        saved_grad = gradient_calls
        saved_root = root_calls
        saved_diff = diff_calls
        gnorm = 0.0d0
        if (optimize) then
            if (.not.all(ieee_is_finite(x))) error stop "Nonfinite solution"
            checked = objective(x)
            call objective_gradient(x, g)
            error = maxval(abs(x - 1.0d0))
            gnorm = norm2(g)
            if (error > 1.0d-5 .or. gnorm > 1.0d-5) then
                print "(A,2ES14.5)", "Solution error and gradient: ", &
                    error, gnorm
                error stop "Optimization accuracy check failed"
            end if
        else
            if (.not.ieee_is_finite(xr)) error stop "Nonfinite root"
            checked = root_function(xr)
            error = abs(xr - expected_root)
            if (error > 1.0d-8 .or. abs(checked) > 1.0d-9) &
                error stop "Root accuracy check failed"
        end if
        if (.not.ieee_is_finite(checked) .or. &
            .not.ieee_is_finite(gnorm)) error stop "Nonfinite checked value"
        difference = abs(result - checked)
        if (difference > 1.0d-9) error stop "Returned value differs from check"
        real_calls = saved_real
        dual_calls = saved_dual
        gradient_calls = saved_grad
        root_calls = saved_root
        diff_calls = saved_diff
        if (timed) then
            total_time = total_time + elapsed
            max_error = max(max_error, error)
            max_value = max(max_value, abs(checked))
            max_gradient = max(max_gradient, gnorm)
            max_return_diff = max(max_return_diff, difference)
            if (has_stats) then
                total_iter = total_iter + ib%iter_count
                total_fcn = total_fcn + ib%fcn_count
                j = ib%gradient_count
                if (.not.optimize) j = ib%jacobian_count
                total_grad = total_grad + j
            end if
        end if
    end subroutine
end program
