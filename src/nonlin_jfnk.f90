! MIT License
!
! Copyright (c) 2017-2026 Jason Christopherson
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to
! deal in the Software without restriction, including without limitation the
! rights to use, copy, modify, merge, publish, distribute, sublicense, and/or
! sell copies of the Software, and to permit persons to whom the Software is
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
module nonlin_jfnk
    !! Jacobian-free Newton--Krylov solution of square nonlinear systems.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use nonlin_error_handling, only : NL_INVALID_INPUT_ERROR, &
        NL_ARRAY_SIZE_ERROR, NL_INVALID_OPERATION_ERROR, &
        NL_UNDEFINED_FUNCTION_ERROR, NL_CONVERGENCE_ERROR
    use nonlin_multi_eqn_mult_var, only : vecfcn_helper
    use nonlin_types, only : iteration_behavior
    use nonlin_linesearch, only : line_search
    use nonlin_solve, only : line_search_solver
    use nonlin_helper, only : test_convergence, print_status
    use linalg, only : linear_operator, gmres_solve, iterative_solver_info
    implicit none
    private
    public :: jfnk_solver
    public :: jfnk_preconditioner

    type, abstract, extends(linear_operator) :: jfnk_preconditioner
        !! A right approximate inverse refreshed before each Newton solve.
        !! APPLY must remain a fixed linear map during that GMRES solve.
    contains
        procedure(jfnk_prepare), deferred :: prepare
    end type

    abstract interface
        subroutine jfnk_prepare(this, x, f, flag, args)
            !! Prepares a preconditioner at the current nonlinear iterate.
            import :: jfnk_preconditioner, real64
            class(jfnk_preconditioner), intent(inout) :: this
                !! Preconditioner and retained storage.
            real(real64), intent(in), dimension(:) :: x
                !! Current nonlinear point.
            real(real64), intent(in), dimension(:) :: f
                !! Residual at X.
            integer, intent(out) :: flag
                !! Zero on success; nonzero on failure.
            class(*), intent(in), optional :: args
                !! Caller context.
        end subroutine
    end interface

    type, extends(line_search_solver) :: jfnk_solver
        !! Matrix-free inexact Newton solver with restarted right-preconditioned
        !! GMRES and optional backtracking. The function helper selects a user
        !! JVP, AD, or finite differences, in that order. A preconditioner is
        !! optional; without one GMRES is unpreconditioned.
        !!
        !! Every residual evaluation, including AD and finite-difference JVP
        !! evaluations, counts against the nonlinear function budget. A user
        !! JVP and preconditioner must account for their own internal work.
        !! Failed linear solves, exhausted budgets and stagnation return NaN
        !! residuals and no convergence flags.
        class(jfnk_preconditioner), allocatable, private :: preconditioner
            !! Owned copy of the user's optional approximate inverse.
        integer, private :: restart = 30
            !! Maximum Krylov basis size.
        integer, private :: max_products = 300
            !! Backend GMRES product budget; final checks are additional.
        real(real64), private :: forcing_initial = 0.1d0
            !! Initial relative linear tolerance.
        real(real64), private :: forcing_min = 1.0d-5
            !! Minimum relative linear tolerance.
        real(real64), private :: forcing_max = 0.9d0
            !! Maximum relative linear tolerance.
        type(iterative_solver_info), private :: last_info
            !! Diagnostics for the last GMRES solve.
        integer, private :: product_count = 0
            !! JVP applications during the latest nonlinear solve.
        integer, private :: failure_status = 0
            !! Most recent failure status, zero after success.
    contains
        procedure :: solve => jfnk_solve
        procedure :: set_preconditioner => jfnk_set_preconditioner
        procedure :: clear_preconditioner => jfnk_clear_preconditioner
        procedure :: get_preconditioner => jfnk_get_preconditioner
        procedure :: set_krylov_parameters => jfnk_set_krylov
        procedure :: get_krylov_parameters => jfnk_get_krylov
        procedure :: set_forcing_parameters => jfnk_set_forcing
        procedure :: get_forcing_parameters => jfnk_get_forcing
        procedure :: get_last_solve_info => jfnk_get_info
    end type

    type :: jvp_context
        !! Solve-local state shared with the operator callback.
        class(vecfcn_helper), pointer :: fcn => null()
        class(*), pointer :: args => null()
        real(real64), allocatable :: x(:), f(:)
        integer :: evaluations = 0, budget = 0, products = 0, status = 0
    end type

    type, extends(linear_operator) :: jvp_operator
        !! Operator whose mutable context belongs to a single solve.
        type(jvp_context), pointer :: context => null()
    contains
        procedure :: size => jvp_size
        procedure :: apply => jvp_apply
    end type

contains
! ******************************************************************************
! JFNK_SOLVER MEMBERS
! ------------------------------------------------------------------------------
    subroutine jfnk_set_preconditioner(this, preconditioner)
        !! Stores a copy of a preconditioner; its pointer components retain
        !! normal Fortran association semantics.
        class(jfnk_solver), intent(inout) :: this
            !! Nonlinear solver.
        class(jfnk_preconditioner), intent(in) :: preconditioner
            !! Approximate inverse to copy.
        if (allocated(this%preconditioner)) deallocate(this%preconditioner)
        allocate(this%preconditioner, source = preconditioner)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jfnk_clear_preconditioner(this)
        !! Selects unpreconditioned GMRES.
        class(jfnk_solver), intent(inout) :: this
            !! Nonlinear solver.
        if (allocated(this%preconditioner)) deallocate(this%preconditioner)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jfnk_get_preconditioner(this, preconditioner)
        !! Returns a copy of the configured preconditioner, if any.
        class(jfnk_solver), intent(in) :: this
            !! Nonlinear solver.
        class(jfnk_preconditioner), allocatable, intent(out) :: preconditioner
            !! Copy of the preconditioner, or unallocated if none is set.
        if (allocated(this%preconditioner)) &
            allocate(preconditioner, source = this%preconditioner)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jfnk_set_krylov(this, restart, max_products)
        !! Sets positive restart length and GMRES product budget. Invalid
        !! values cause NL_INVALID_INPUT_ERROR.
        class(jfnk_solver), intent(inout) :: this
            !! Nonlinear solver.
        integer, intent(in) :: restart
            !! Maximum basis size; capped to the dimension at solve time.
        integer, intent(in) :: max_products
            !! Positive GMRES backend product budget per linear solve.
            !! Final GMRES and nonlinear product checks are additional.
        if (restart < 1 .or. max_products < 1) error stop NL_INVALID_INPUT_ERROR
        this%restart = restart
        this%max_products = max_products
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jfnk_get_krylov(this, restart, max_products)
        !! Returns the configured restart length and product budget.
        class(jfnk_solver), intent(in) :: this
            !! Nonlinear solver.
        integer, intent(out) :: restart
            !! Configured basis size.
        integer, intent(out) :: max_products
            !! Configured product budget.
        restart = this%restart
        max_products = this%max_products
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jfnk_set_forcing(this, initial, minimum, maximum)
        !! Sets finite bounds satisfying 0 < minimum <= initial <= maximum < 1.
        !! Invalid parameters cause NL_INVALID_INPUT_ERROR.
        class(jfnk_solver), intent(inout) :: this
            !! Nonlinear solver.
        real(real64), intent(in) :: initial
            !! Initial relative linear tolerance.
        real(real64), intent(in) :: minimum
            !! Lower bound on the adaptive tolerance.
        real(real64), intent(in) :: maximum
            !! Upper bound on the adaptive tolerance.
        if (.not.ieee_is_finite(initial) .or. &
            .not.ieee_is_finite(minimum) .or. &
            .not.ieee_is_finite(maximum)) error stop NL_INVALID_INPUT_ERROR
        if (minimum <= 0.0d0 .or. minimum > initial .or. &
            initial > maximum .or. maximum >= 1.0d0) &
            error stop NL_INVALID_INPUT_ERROR
        this%forcing_initial = initial
        this%forcing_min = minimum
        this%forcing_max = maximum
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jfnk_get_forcing(this, initial, minimum, maximum)
        !! Returns the initial forcing tolerance and its bounds.
        class(jfnk_solver), intent(in) :: this
            !! Nonlinear solver.
        real(real64), intent(out) :: initial
            !! Initial relative linear tolerance.
        real(real64), intent(out) :: minimum
            !! Lower tolerance bound.
        real(real64), intent(out) :: maximum
            !! Upper tolerance bound.
        initial = this%forcing_initial
        minimum = this%forcing_min
        maximum = this%forcing_max
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jfnk_get_info(this, info, products, status)
        !! Returns the last GMRES diagnostics, total JVP calls, and overall
        !! status for the latest nonlinear solve.
        class(jfnk_solver), intent(in) :: this
            !! Nonlinear solver.
        type(iterative_solver_info), intent(out) :: info
            !! Diagnostics for the last GMRES solve.
        integer, intent(out) :: products
            !! JVP applications in the most recent nonlinear solve.
        integer, intent(out) :: status
            !! Zero for success; nonzero for failure.
        info = this%last_info
        products = this%product_count
        status = this%failure_status
    end subroutine

! ------------------------------------------------------------------------------
    pure integer function jvp_size(this, dim) result(n)
        !! Returns the square operator dimension.
        class(jvp_operator), intent(in) :: this
            !! Prepared Jacobian-vector operator.
        integer, intent(in) :: dim
            !! Dimension to query.
        n = 0
        if (.not.associated(this%context)) return
        if (dim == 1 .or. dim == 2) n = size(this%context%x)
    end function

! ------------------------------------------------------------------------------
    subroutine jvp_apply(this, x, y)
        !! Applies the product and signals failures to GMRES with NaNs.
        class(jvp_operator), intent(in) :: this
            !! Operator and solve-local context.
        real(real64), intent(in), dimension(:) :: x
            !! Direction to multiply.
        real(real64), intent(out), dimension(:) :: y
            !! Product, or NaNs when evaluation fails.
        integer :: flag, evaluations
        logical :: costs_evaluation

        y = ieee_value(0.0d0, ieee_quiet_nan)
        if (this%context%status /= 0) return
        costs_evaluation = any(x /= 0.0d0) .and. &
            .not.this%context%fcn%has_jacobian_vector()
        if (costs_evaluation) then
            if (this%context%evaluations >= this%context%budget) then
                this%context%status = NL_CONVERGENCE_ERROR
                return
            end if
        end if
        this%context%products = this%context%products + 1
        if (associated(this%context%args)) then
            call this%context%fcn%jacobian_vector_counted(this%context%x, x, &
                this%context%f, y, flag, this%context%args, evaluations)
        else
            call this%context%fcn%jacobian_vector_counted(this%context%x, x, &
                this%context%f, y, flag, fcn_count = evaluations)
        end if
        this%context%evaluations = this%context%evaluations + evaluations
        if (flag /= 0) then
            this%context%status = flag
            y = ieee_value(0.0d0, ieee_quiet_nan)
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jfnk_solve(this, fcn, x, fvec, ib, args)
        !! Solves a nonempty square system without forming its Jacobian.
        !! Invalid dimensions, missing functions, and invalid budgets stop with
        !! an error. Iteration failures return NaNs and false convergence flags.
        class(jfnk_solver), intent(inout) :: this
            !! Nonlinear solver.
        class(vecfcn_helper), intent(inout) :: fcn
            !! Registered residual function and product callbacks.
        real(real64), intent(inout), dimension(:) :: x
            !! Initial estimate on input; final point on output.
        real(real64), intent(out), dimension(:) :: fvec
            !! Residual at X on convergence, or NaNs on failure.
        type(iteration_behavior), optional, intent(out) :: ib
            !! Optional iteration and function evaluation statistics.
        class(*), optional, intent(in) :: args
            !! Optional context forwarded to callbacks.
        call jfnk_solve_core(this, fcn, x, fvec, ib, args)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jfnk_solve_core(this, fcn, x, fvec, ib, args)
        !! Solves a nonempty square system without forming its Jacobian.
        !! The AD function and JVP callbacks must describe the same residual
        !! and represent a fixed differentiable function during each solve.
        class(jfnk_solver), intent(inout) :: this
            !! Nonlinear solver and retained configuration.
        class(vecfcn_helper), target, intent(inout) :: fcn
            !! Residual helper, accessible to the operator during this call.
        real(real64), intent(inout), dimension(:) :: x
            !! Initial and final point.
        real(real64), intent(out), dimension(:) :: fvec
            !! Final residual or NaNs on failure.
        type(iteration_behavior), optional, intent(out) :: ib
            !! Optional iteration statistics.
        class(*), optional, target, intent(in) :: args
            !! Optional context accessible to callbacks during this call.
        type(jvp_operator), target :: op
        type(iteration_behavior) :: lib
        class(line_search), allocatable :: ls
        real(real64), allocatable :: direction(:), jdir(:), xold(:)
        real(real64) :: forcing, previous_norm, current_norm, ratio, merit, &
            old_merit, slope, xnorm, fnorm, nan, ftol, xtol
        integer :: n, iter, flag, lsmax
        logical :: check, xcnvrg, fcnvrg, cg, stop_requested

        n = fcn%get_variable_count()
        if (.not.fcn%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (n < 1 .or. fcn%get_equation_count() /= n) &
            error stop NL_INVALID_INPUT_ERROR
        if (size(x) /= n .or. size(fvec) /= n) error stop NL_ARRAY_SIZE_ERROR
        allocate(op%context)
        op%context%budget = this%get_max_fcn_evals()
        if (op%context%budget < 1) error stop NL_INVALID_INPUT_ERROR
        if (present(ib)) call ib%initialize(op%context%budget)
        this%last_info = iterative_solver_info()
        this%product_count = 0
        this%failure_status = 0
        op%context%fcn => fcn
        if (present(args)) op%context%args => args
        allocate(jdir(n), xold(n), op%context%x(n), op%context%f(n))
        nan = ieee_value(0.0d0, ieee_quiet_nan)
        ftol = this%get_fcn_tolerance()
        xtol = this%get_var_tolerance()
        forcing = this%forcing_initial
        iter = 0
        flag = 0
        fcnvrg = .false.
        xcnvrg = .false.
        if (this%get_use_line_search()) then
            if (.not.this%is_line_search_defined()) &
                call this%set_default_line_search()
            call this%get_line_search(ls)
            lsmax = ls%get_max_fcn_evals()
            if (lsmax < 1) error stop NL_INVALID_INPUT_ERROR
        end if

        solve_block : block
            call fcn%fcn(x, fvec, args)
            op%context%evaluations = 1
            if (.not.all(ieee_is_finite(x)) .or. &
                .not.all(ieee_is_finite(fvec))) then
                flag = NL_INVALID_OPERATION_ERROR
                exit solve_block
            end if
            merit = 0.5d0 * dot_product(fvec, fvec)
            if (.not.ieee_is_finite(merit)) then
                flag = NL_INVALID_OPERATION_ERROR
                exit solve_block
            end if
            fcnvrg = maxval(abs(fvec)) < ftol .or. all(fvec == 0.0d0)
            do while (.not.fcnvrg)
                if (op%context%evaluations >= op%context%budget) then
                    flag = NL_CONVERGENCE_ERROR
                    exit
                end if
                iter = iter + 1
                op%context%x = x
                op%context%f = fvec
                xold = x
                old_merit = merit
                previous_norm = norm2(fvec)
                if (.not.ieee_is_finite(previous_norm) .or. &
                    previous_norm == 0.0d0) then
                    flag = NL_INVALID_OPERATION_ERROR
                    exit
                end if
                if (allocated(this%preconditioner)) then
                    call this%preconditioner%prepare(x, fvec, flag, args)
                    if (flag /= 0) exit
                    call gmres_solve( &
                        op, &
                        -fvec, &
                        direction, &
                        this%preconditioner, &
                        tol = forcing, &
                        im = min(this%restart, max(2, n)), &
                        maxits = this%max_products, &
                        flag = flag, &
                        info = this%last_info &
                    )
                else
                    call gmres_solve(op, -fvec, direction, tol = forcing, &
                        im = min(this%restart, max(2, n)), &
                        maxits = this%max_products, flag = flag, &
                        info = this%last_info)
                end if
                if (op%context%status /= 0) flag = op%context%status
                if (flag /= 0) exit
                call op%apply(direction, jdir)
                if (op%context%status /= 0) then
                    flag = op%context%status
                    exit
                end if
                if (norm2(fvec + jdir) / previous_norm > forcing) then
                    flag = NL_CONVERGENCE_ERROR
                    exit
                end if
                if (op%context%evaluations >= op%context%budget) then
                    flag = NL_CONVERGENCE_ERROR
                    exit
                end if
                if (this%get_use_line_search()) then
                    slope = dot_product(fvec, jdir)
                    if (.not.ieee_is_finite(slope) .or. slope >= 0.0d0) then
                        flag = NL_CONVERGENCE_ERROR
                        exit
                    end if
                    call ls%set_max_fcn_evals( &
                        min(lsmax, op%context%budget - op%context%evaluations))
                    call ls%search_directional( &
                        fcn, &
                        xold, &
                        direction, &
                        slope, &
                        x, &
                        fvec, &
                        fold = old_merit, &
                        fx = merit, &
                        ib = lib, &
                        args = args &
                    )
                    op%context%evaluations = op%context%evaluations + lib%fcn_count
                else
                    x = x + direction
                    call fcn%fcn(x, fvec, args)
                    op%context%evaluations = op%context%evaluations + 1
                    merit = 0.5d0 * dot_product(fvec, fvec)
                end if
                if (.not.all(ieee_is_finite(x)) .or. &
                    .not.all(ieee_is_finite(fvec)) .or. &
                    .not.ieee_is_finite(merit)) then
                    flag = NL_INVALID_OPERATION_ERROR
                    exit
                end if
                call test_convergence(x, xold, fvec, fvec, .false., xtol, &
                    ftol, sqrt(epsilon(1.0d0)), check, xcnvrg, fcnvrg, cg, &
                    xnorm, fnorm)
                if (all(fvec == 0.0d0)) then
                    check = .true.
                    fcnvrg = .true.
                end if
                if (present(ib)) call ib%log_iteration(fnorm, xnorm, nan)
                call this%report_iteration(iter, x, fvec, stop_requested, args)
                if (check) then
                    if (.not.fcnvrg) flag = NL_CONVERGENCE_ERROR
                    exit
                end if
                if (stop_requested) then
                    if (present(ib)) ib%stopped_by_monitor = .true.
                    flag = NL_CONVERGENCE_ERROR
                    exit
                end if
                if (this%get_print_status()) then
                    call print_status( &
                        iter, op%context%evaluations, 0, xnorm, fnorm)
                end if
                current_norm = norm2(fvec)
                if (0.5d0 * current_norm >= previous_norm) then
                    forcing = this%forcing_max
                else
                    ratio = current_norm / previous_norm
                    forcing = min(this%forcing_max, max(this%forcing_min, &
                        0.9d0 * ratio**1.5d0))
                end if
            end do
        end block solve_block
        if (flag /= 0) then
            fvec = nan
            fcnvrg = .false.
            xcnvrg = .false.
        end if
        this%product_count = op%context%products
        this%failure_status = flag
        if (present(ib)) then
            ib%iter_count = iter
            ib%fcn_count = op%context%evaluations
            ib%jacobian_count = 0
            ib%gradient_count = 0
            ib%converge_on_fcn = fcnvrg
            ib%converge_on_chng = xcnvrg
            ib%converge_on_zero_diff = .false.
        end if
        deallocate(op%context)
    end subroutine
end module
