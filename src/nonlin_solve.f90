! MIT License
!
! Copyright (c) 2017-2026 Jason Christopherson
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
module nonlin_solve
    use iso_fortran_env
    use ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
    use nonlin_error_handling
    use nonlin_multi_eqn_mult_var
    use nonlin_single_var
    use nonlin_linesearch
    use nonlin_helper
    use nonlin_types
    use linalg, only : qr_factor, form_qr, qr_rank1_update, lu_factor, &
        rank1_update, mtx_mult, recip_mult_array, solve_triangular_system, &
        solve_lu
    implicit none
    private
    public :: line_search_solver
    public :: line_search_settings
    public :: quasi_newton_solver
    public :: newton_solver
    public :: brent_solver
    public :: newton_1var_solver

    type :: line_search_settings
        !! Line-search configuration shared by nonlinear solver types.
        class(line_search), private, allocatable :: m_lineSearch
            !! The configured line search.
        logical, private :: m_useLineSearch = .true.
            !! Whether the line search is enabled.
    contains
        procedure, public :: get_line_search => lss_get_line_search
        procedure, public :: set_line_search => lss_set_line_search
        procedure, public :: set_default_line_search => lss_set_default
        procedure, public :: is_line_search_defined => &
            lss_is_line_search_defined
        procedure, public :: get_use_line_search => lss_get_use_search
        procedure, public :: set_use_line_search => lss_set_use_search
    end type

    type, abstract, extends(equation_solver) :: line_search_solver
        !! A base class for nonlinear solvers that improve convergence by
        !! combining a search direction with a line search. At each iteration,
        !! \(x_{k+1} = x_k + \alpha_k p_k\), where \(\alpha_k\) is chosen
        !! to satisfy a sufficient decrease condition such as the Armijo rule
        !! \(f(x_k+\alpha_k p_k) \le f(x_k)+c_1\alpha_k\nabla f(x_k)^T p_k\).
        type(line_search_settings), private :: search_settings
            !! The line-search configuration.
    contains
        procedure, public :: get_line_search => lsolver_get_line_search
        procedure, public :: set_line_search => lsolver_set_line_search
        procedure, public :: set_default_line_search => lsolver_set_default
        procedure, public :: is_line_search_defined => lsolver_is_defined
        procedure, public :: get_use_line_search => lsolver_get_use_search
        procedure, public :: set_use_line_search => lsolver_set_use_search
    end type

    type, extends(line_search_solver) :: quasi_newton_solver
        !! Defines a quasi-Newton solver based upon Broyden's method.  The
        !! algorithm maintains an approximate Jacobian \(B_k\) and updates the
        !! iterate from the nonlinear system $F(x)=0$ using
        !! $$ B_k s_k = -F(x_k), \qquad x_{k+1} = x_k + s_k $$
        !! with the rank-one Jacobian correction
        !! $$ B_{k+1} = B_k + \frac{(y_k - B_k s_k)s_k^T}{s_k^T s_k} $$
        !! where \(y_k = F(x_{k+1}) - F(x_k)\). 
        integer, private :: m_jDelta = 5
            !! The number of iterations that may pass between Jacobian
            !! calculation.
    contains
        procedure, public :: solve => qns_solve
        procedure, public :: get_jacobian_interval => qns_get_jac_interval
        procedure, public :: set_jacobian_interval => qns_set_jac_interval
    end type
    
    type, extends(line_search_solver) :: newton_solver
        !! Defines a Newton solver for systems of nonlinear equations.  At each
        !! iteration the correction is obtained from the linearized system
        !! $$ J(x_k) \Delta x_k = -F(x_k), \qquad x_{k+1} = x_k + \Delta x_k $$
        !! where \(J(x_k)\) is the Jacobian matrix of \(F\).
    contains
        procedure, public :: solve => ns_solve
    end type

    type, extends(equation_solver_1var) :: brent_solver
        !! Defines a derivative-free solver for a scalar equation \(f(x)=0\)
        !! based on Brent's method.  The method combines bisection with secant
        !! and inverse quadratic interpolation to maintain a bracket and
        !! converge to a root.
    contains
        procedure, public :: solve => brent_solve
    end type

    type, extends(equation_solver_1var) :: newton_1var_solver
        !! Defines a safeguarded Newton solver for a scalar equation \(f(x)=0\).
        !! The iteration uses the Newton update
        !! $$ x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)} $$
        !! and retains a bracketing interval so that the step remains bounded
        !! by the root bracket.
    contains
        procedure, public :: solve => newt1var_solve
    end type
    
contains
! ------------------------------------------------------------------------------
    pure function is_rank_deficient(pivots) result(rst)
        !! Tests the diagonal of a factorization for numerical singularity.
        real(real64), intent(in), dimension(:) :: pivots
        logical :: rst
        rst = minval(abs(pivots)) <= real(size(pivots), real64) * &
            epsilon(1.0d0) * maxval(abs(pivots))
    end function

! ******************************************************************************
! LINE_SEARCH_SOLVER
! ------------------------------------------------------------------------------
    subroutine lss_get_line_search(this, ls)
        !! Gets the line search module.
        class(line_search_settings), intent(in) :: this
            !! The [[line_search_settings]] object.
        class(line_search), intent(out), allocatable :: ls
            !! The [[line_search]] object.
        if (allocated(this%m_lineSearch)) &
            allocate(ls, source = this%m_lineSearch)
    end subroutine

! ----------------------
    subroutine lss_set_line_search(this, ls)
        !! Sets the line search module.
        class(line_search_settings), intent(inout) :: this
            !! The [[line_search_settings]] object.
        class(line_search), intent(in) :: ls
            !! The [[line_search]] object.
        if (allocated(this%m_lineSearch)) deallocate(this%m_lineSearch)
        allocate(this%m_lineSearch, source = ls)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine lss_set_default(this)
        !! Establishes a default line_search object for the line search
        !! module.
        class(line_search_settings), intent(inout) :: this
            !! The [[line_search_settings]] object.
        type(line_search) :: ls
        call this%set_line_search(ls)
    end subroutine

! ------------------------------------------------------------------------------
    pure function lss_is_line_search_defined(this) result(x)
        !! Tests to see if a line search module is defined.
        class(line_search_settings), intent(in) :: this
            !! The [[line_search_settings]] object.
        logical :: x
            !! Returns true if a module is defined; else, false.
        x = allocated(this%m_lineSearch)
    end function

! ------------------------------------------------------------------------------
    pure function lss_get_use_search(this) result(x)
        !! Gets a value determining if a line-search should be employed.
        class(line_search_settings), intent(in) :: this
            !! The [[line_search_settings]] object.
        logical :: x
            !! Returns true if a line search should be used; else, false.
        x = this%m_useLineSearch
    end function

! --------------------
    subroutine lss_set_use_search(this, x)
        !! Sets a value determining if a line-search should be employed.
        class(line_search_settings), intent(inout) :: this
            !! The [[line_search_settings]] object.
        logical, intent(in) :: x
            !! Set to true if a line search should be used; else, false.
        this%m_useLineSearch = x
    end subroutine

! ------------------------------------------------------------------------------
    subroutine lsolver_get_line_search(this, ls)
        !! Gets a copy of the configured line search.
        class(line_search_solver), intent(in) :: this
            !! The nonlinear solver.
        class(line_search), allocatable, intent(out) :: ls
            !! The copy, unallocated if no line search is configured.
        call this%search_settings%get_line_search(ls)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine lsolver_set_line_search(this, ls)
        !! Sets a copy of the line search.
        class(line_search_solver), intent(inout) :: this
            !! The nonlinear solver.
        class(line_search), intent(in) :: ls
            !! The line search to copy.
        call this%search_settings%set_line_search(ls)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine lsolver_set_default(this)
        !! Configures the default line search.
        class(line_search_solver), intent(inout) :: this
            !! The nonlinear solver.
        type(line_search) :: ls
        call this%set_line_search(ls)
    end subroutine

! ------------------------------------------------------------------------------
    pure logical function lsolver_is_defined(this)
        !! Returns whether a line search is configured.
        class(line_search_solver), intent(in) :: this
            !! The nonlinear solver.
        lsolver_is_defined = this%search_settings%is_line_search_defined()
    end function

! ------------------------------------------------------------------------------
    pure logical function lsolver_get_use_search(this)
        !! Returns whether line search is enabled.
        class(line_search_solver), intent(in) :: this
            !! The nonlinear solver.
        lsolver_get_use_search = this%search_settings%get_use_line_search()
    end function

! ------------------------------------------------------------------------------
    subroutine lsolver_set_use_search(this, x)
        !! Enables or disables the line search.
        class(line_search_solver), intent(inout) :: this
            !! The nonlinear solver.
        logical, intent(in) :: x
            !! True to enable line search; false to disable it.
        call this%search_settings%set_use_line_search(x)
    end subroutine

! ******************************************************************************
! QUASI_NEWTON_SOLVER
! ------------------------------------------------------------------------------
    subroutine qns_solve(this, fcn, x, fvec, ib, args)
        !! Applies the quasi-Newton's method developed by Broyden in 
        !! conjunction with a backtracking type line search to solve N equations
        !! of N unknowns.
        !!
        !! See Also:
        !!
        !! - <a href="http://www.ams.org/journals/mcom/1965-19-092/S0025-5718-1965-0198670-6/S0025-5718-1965-0198670-6.pdf"
        !! target="_blank">Broyden's Paper</a>
        !!
        !! - <a href="https://en.wikipedia.org/wiki/Broyden%27s_method"
        !! target="_blank">Wikipedia</a>
        !!
        !! - <a href="http://numerical.recipes/ target="_blank">Numerical Recipes</a>
        class(quasi_newton_solver), intent(inout) :: this
            !! The [[quasi_newton_solver]] object.
        class(vecfcn_helper), intent(inout) :: fcn
            !! The [[vecfcn_helper]] object containing the equations to solve.
        real(real64), intent(inout), dimension(:) :: x
            !! On input, an N-element array containing an initial estimate to 
            !! the solution.  On output, the updated solution estimate.  N is 
            !! the number of variables.
        real(real64), intent(out), dimension(:) :: fvec
            !! An N-element array that, on output, will contain the values of 
            !! each equation as evaluated at the variable values given in x.
            !! If the iteration process does not converge, each element is
            !! returned as NaN, and, if supplied, ib will indicate a
            !! failure to converge.
        type(iteration_behavior), intent(out), optional :: ib
            !! An optional output, that if provided, allows the caller to 
            !! obtain iteration performance statistics.
        class(*), intent(in), optional :: args
            !! An optional argument to allow the user to communicate with
            !! fcn.

        ! Parameters
        real(real64), parameter :: zero = 0.0d0
        real(real64), parameter :: half = 0.5d0
        real(real64), parameter :: one = 1.0d0
        real(real64), parameter :: factor = 1.0d2

        ! Local Variables
        logical :: restart, xcnvrg, fcnvrg, gcnvrg, check, stop_requested, &
            budget_exhausted
        integer :: i, neqn, nvar, flag, neval, iter, &
            maxeval, jcount, njac, lsmax, fd_evals
        real(real64), allocatable, dimension(:) :: dx, df, fvold, &
            xold, s
        real(real64), allocatable, dimension(:,:) :: q, r, b
        real(real64) :: test, f, fold, temp, ftol, xtol, gtol, &
            stpmax, x2, xnorm, fnorm
        type(iteration_behavior) :: lib
        class(line_search), allocatable :: ls

        ! Initialization
        restart = .true.
        xcnvrg = .false.
        fcnvrg = .false.
        gcnvrg = .false.
        neqn = fcn%get_equation_count()
        nvar = fcn%get_variable_count()
        neval = 0
        iter = 0
        njac = 0
        ftol = this%get_fcn_tolerance()
        xtol = this%get_var_tolerance()
        gtol = this%get_gradient_tolerance()
        maxeval = this%get_max_fcn_evals()
        if (present(ib)) then
            call ib%initialize(maxeval)
        end if
        if (this%get_use_line_search()) then
            if (.not.this%is_line_search_defined()) &
                call this%set_default_line_search()
            call this%get_line_search(ls)
            lsmax = ls%get_max_fcn_evals()
            if (lsmax < 1) error stop NL_INVALID_INPUT_ERROR
        end if

        ! Input Check
        if (.not.fcn%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (nvar /= neqn) error stop NL_INVALID_INPUT_ERROR
        if (maxeval < 1) error stop NL_INVALID_INPUT_ERROR
        flag = 0
        if (size(x) /= nvar) then
            flag = 3
        else if (size(fvec) /= neqn) then
            flag = 4
        end if
        if (flag /= 0) error stop flag

        ! Local Memory Allocation
        allocate( &
            b(neqn, nvar), &
            df(neqn), &
            fvold(neqn), &
            xold(nvar), &
            dx(nvar), &
            s(neqn) &
        )

        ! Test to see if the initial guess is a root
        call fcn%fcn(x, fvec, args)
        neval = neval + 1
        flag = 0
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(fvec))) then
            flag = 1
            go to 900
        end if
        f = half * dot_product(fvec, fvec)
        test = zero
        do i = 1, neqn
            test = max(abs(fvec(i)), test)
        end do
        if (test < ftol) then
            fcnvrg = .true.
        end if

        ! Process
        flag = 0 ! Used to check for convergence errors
        if (.not.fcnvrg) then
            ! Determine the maximum line search step
            stpmax = factor * max(norm2(x), real(nvar, real64))

            ! Main Iteration Loop
            do
                if (neval >= maxeval .or. iter >= maxeval) then
                    flag = 1
                    exit
                end if
                ! Update the iteration counter
                iter = iter + 1

                ! Compute or update the Jacobian
                if (restart) then
                    ! Compute the Jacobian
                    call fcn%begin_evaluation_counting(maxeval - neval)
                    call fcn%jacobian(x, b, fvec, args = args)
                    call fcn%end_evaluation_counting(fd_evals, budget_exhausted)
                    neval = neval + fd_evals
                    if (budget_exhausted) then
                        flag = 1
                        exit
                    end if
                    njac = njac + 1
                    if (neval >= maxeval) then
                        flag = 1
                        exit
                    end if
                    if (.not.all(ieee_is_finite(b)) .or. all(b == zero)) then
                        if (present(ib)) ib%singular_jacobian = all(b == zero)
                        flag = 1
                        exit
                    end if

                    ! Compute the QR factorization, and form Q & R
                    call qr_factor(b, q = q, r = r)

                    if (present(ib)) ib%singular_jacobian = &
                        is_rank_deficient([(r(i,i), i = 1, nvar)])
                    if (any([(r(i,i) == zero, i = 1, nvar)])) then
                        flag = 1
                        exit
                    end if

                    ! Reset the Jacobian iteration counter
                    jcount = 0
                else
                    ! Apply the rank 1 update to Q and R
                    df = fvec - fvold
                    dx = x - xold
                    x2 = dot_product(dx, dx)

                    ! Compute S = ALPHA * (DF - B * DX)
                    s = (df - matmul(b, dx))
                    call recip_mult_array(x2, s)

                    ! Compute the new Q and R matrices for the rank1 update:
                    ! B' = B + ALPHA * S * DX**T
                    call rank1_update(one, s, dx, b)
                    call qr_rank1_update(q, r, s, dx)

                    ! Increment the counter tracking how many iterations have
                    ! passed since the last Jacobian recalculation
                    jcount = jcount + 1
                end if

                ! Compute GRAD = B**T * F, store in DX
                call mtx_mult(.true., one, b, fvec, zero, dx)

                ! Store FVEC and X
                xold = x
                fvold = fvec
                fold = f

                ! Solve the linear system: B * DX = -F for DX noting that
                ! B = Q * R.  As such, form -Q**T * F, and store in DF
                call mtx_mult(.true., -one, q, fvec, zero, df)

                ! Now we have R * DX = -Q**T * F, and since R is upper
                ! triangular, the solution is readily computed.  The solution
                ! will be stored in the first NVAR elements of DF
                if (.not.all(ieee_is_finite(r)) .or. &
                    any([(r(i,i) == zero, i = 1, nvar)])) then
                    flag = 1
                    exit
                end if
                df(1:nvar) = solve_triangular_system(.true., .false., .true., &
                    r, df(1:nvar))
                if (.not.all(ieee_is_finite(df(1:nvar)))) then
                    flag = 1
                    exit
                end if

                ! Ensure the new solution estimate is heading in a sensible
                ! direction.  If not, it is likely time to update the Jacobian
                temp = dot_product(dx, df(1:nvar))
                if (temp >= zero) then
                    restart = .true.
                    if (this%get_print_status()) then
                        call print_status(iter, neval, njac, xnorm, fnorm)
                    end if
                    cycle
                end if

                ! Apply the line search if needed
                if (this%get_use_line_search()) then
                    ! Apply the line search
                    call limit_search_vector(df(1:nvar), stpmax)
                    call ls%set_max_fcn_evals(min(lsmax, maxeval - neval))
                    call ls%search(fcn, xold, dx, df(1:nvar), x, fvec, fold, &
                        f, lib, args = args)
                    neval = neval + lib%fcn_count
                    if (.not.ieee_is_finite(f)) then
                        ! The line search failed to locate an acceptable
                        ! point - force a Jacobian recalculation and retry
                        restart = .true.
                        if (this%get_print_status()) then
                            call print_status(iter, neval, njac, xnorm, fnorm)
                        end if
                        cycle
                    end if
                else
                    ! No line search - just update the solution estimate
                    x = x + df(1:nvar)
                    call fcn%fcn(x, fvec, args)
                    f = half * dot_product(fvec, fvec)
                    neval = neval + 1
                end if

                if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(fvec))) then
                    flag = 1
                    exit
                end if

                ! Test for convergence
                if (lib%converge_on_zero_diff .and. &
                        this%get_use_line_search()) then
                    call test_convergence(x, xold, fvec, dx, .true., xtol, &
                        ftol, gtol, check, xcnvrg, fcnvrg, gcnvrg, xnorm, fnorm)
                else
                    call test_convergence(x, xold, fvec, dx, .false., xtol, &
                        ftol, gtol, check, xcnvrg, fcnvrg, gcnvrg, xnorm, fnorm)
                end if
                if (present(ib)) then
                    call ib%log_iteration(fnorm, xnorm, norm2(dx))
                end if
                if (this%get_require_residual_convergence()) check = fcnvrg
                call this%report_iteration(iter, x, fvec, stop_requested, args)
                if (stop_requested .and. .not.check) then
                    if (present(ib)) ib%stopped_by_monitor = .true.
                    flag = 1
                    exit
                end if
                if (.not.check) then
                    ! The solution did not converge, figure out why
                    if (gcnvrg) then
                        ! The slope of the gradient is sufficiently close to
                        ! zero to cause issue.
                        if (restart) then
                            ! We've already tried recalculating a new
                            ! Jacobian - the iteration has stalled
                            flag = 1
                            exit
                        else
                            ! Try computing a new Jacobian
                            restart = .true.
                        end if
                    else
                        ! We have not converged, but we're not stuck with a
                        ! zero slope gradient vector either.  Go ahead and
                        ! continue the iteration process without recomputing
                        ! the Jacobian - unless the user dictates a
                        ! recaclulation.
                        if (jcount >= this%m_jDelta .or. xcnvrg) then
                            ! A stalled step is only seen here when residual
                            ! convergence is required
                            restart = .true.
                        else
                            restart = .false.
                        end if
                    end if
                else
                  ! The solution has converged.  It's OK to exit
                  exit
                end if

                ! Print status
                if (this%get_print_status()) then
                    call print_status(iter, neval, njac, xnorm, fnorm)
                end if

                ! Ensure we haven't made too many function evaluations
                if (neval >= maxeval) then
                    flag = 1
                    exit
                end if
            end do
        end if

    900     continue
        ! Report out iteration statistics
        if (present(ib)) then
            ib%iter_count = iter
            ib%fcn_count = neval
            ib%jacobian_count = njac
            ib%gradient_count = 0
            ib%converge_on_fcn = fcnvrg
            ib%converge_on_chng = xcnvrg
            ib%converge_on_zero_diff = gcnvrg
        end if

        ! Check for convergence issues
        if (flag /= 0) then
            ! The solver failed to converge - signal via NaN.  The
            ! iteration_behavior flags above already denote non-convergence.
            fvec = ieee_value(fvec(1), ieee_quiet_nan)
        end if
    end subroutine

! ------------------------------------------------------------------------------
    pure function qns_get_jac_interval(this) result(n)
        !! Gets the number of iterations that may pass before forcing a
        !! recalculation of the Jacobian matrix.
        class(quasi_newton_solver), intent(in) :: this
            !! The [[quasi_newton_solver]] object.
        integer :: n
            !! The number of iterations.
        n = this%m_jDelta
    end function

! --------------------
    subroutine qns_set_jac_interval(this, n)
        !! Sets the number of iterations that may pass before forcing a
        !! recalculation of the Jacobian matrix.
        class(quasi_newton_solver), intent(inout) :: this
            !! The [[quasi_newton_solver]] object.
        integer, intent(in) :: n
            !! The number of iterations.
        this%m_jDelta = n
    end subroutine

! ******************************************************************************
! NEWTON_SOLVER
! ------------------------------------------------------------------------------
    subroutine ns_solve(this, fcn, x, fvec, ib, args)
        !! Applies Newton's method in conjunction with a backtracking type
        !! line search to solve N equations of N unknowns.
        class(newton_solver), intent(inout) :: this
            !! The [[newton_solver]] object.
        class(vecfcn_helper), intent(inout) :: fcn
            !! The [[vecfcn_helper]] object containing the equations to solve.
        real(real64), intent(inout), dimension(:) :: x
            !! On input, an N-element array containing an initial estimate to 
            !! the solution.  On output, the updated solution estimate.  N is 
            !! the number of variables.
        real(real64), intent(out), dimension(:) :: fvec
            !! An N-element array that, on output, will contain the values of 
            !! each equation as evaluated at the variable values given in x.
            !! If the iteration process does not converge, each element is
            !! returned as NaN, and, if supplied, ib will indicate a
            !! failure to converge.
        type(iteration_behavior), intent(out), optional :: ib
            !! An optional output, that if provided, allows the caller to 
            !! obtain iteration performance statistics.
        class(*), intent(in), optional :: args
            !! An optional argument to allow the user to communicate with fcn.

        ! Parameters
        real(real64), parameter :: zero = 0.0d0
        real(real64), parameter :: half = 0.5d0
        real(real64), parameter :: one = 1.0d0
        real(real64), parameter :: mintol = 1.0d-12
        real(real64), parameter :: factor = 1.0d2

        ! Local Variables
        logical :: check, xcnvrg, fcnvrg, gcnvrg, stop_requested, budget_exhausted
        integer :: i, neqn, nvar, flag, neval, iter, maxeval, njac, lsmax, fd_evals
        integer, allocatable, dimension(:) :: ipvt
        real(real64), allocatable, dimension(:) :: dir, grad, xold
        real(real64), allocatable, dimension(:,:) :: jac, lu
        real(real64) :: ftol, xtol, gtol, f, fold, stpmax, xnorm, fnorm, temp, test
        type(iteration_behavior) :: lib
        class(line_search), allocatable :: ls

        ! Initialization
        xcnvrg = .false.
        fcnvrg = .false.
        gcnvrg = .false.
        neqn = fcn%get_equation_count()
        nvar = fcn%get_variable_count()
        neval = 0
        iter = 0
        njac = 0
        ftol = this%get_fcn_tolerance()
        xtol = this%get_var_tolerance()
        gtol = this%get_gradient_tolerance()
        maxeval = this%get_max_fcn_evals()
        if (present(ib)) then
            call ib%initialize(maxeval)
        end if
        if (this%get_use_line_search()) then
            if (.not.this%is_line_search_defined()) &
                call this%set_default_line_search()
            call this%get_line_search(ls)
            lsmax = ls%get_max_fcn_evals()
            if (lsmax < 1) error stop NL_INVALID_INPUT_ERROR
        end if

        ! Input Checking
        if (.not.fcn%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (nvar /= neqn) error stop NL_INVALID_INPUT_ERROR
        if (maxeval < 1) error stop NL_INVALID_INPUT_ERROR
        flag = 0
        if (size(x) /= nvar) then
            flag = 3
        else if (size(fvec) /= neqn) then
            flag = 4
        end if
        if (flag /= 0) error stop flag

        ! Local Memory Allocation
        allocate( &
            dir(nvar), &
            grad(nvar), &
            xold(nvar), &
            jac(nvar, neqn) &
        )

        ! Test to see if the initial guess is a root
        call fcn%fcn(x, fvec, args = args)
        neval = neval + 1
        flag = 0
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(fvec))) then
            flag = 1
            go to 900
        end if
        f = half * dot_product(fvec, fvec)
        test = zero
        do i = 1, neqn
            test = max(abs(fvec(i)), test)
        end do
        if (test < ftol) then
            fcnvrg = .true.
        end if

        ! Process
        flag = 0 ! Used to check for convergence errors
        if (.not.fcnvrg) then
            ! Compute the maximum step size for the line search process
            stpmax = factor * max(norm2(x), real(nvar, real64))

            ! Main Iteration Loop
            do
                if (neval >= maxeval) then
                    flag = 1
                    exit
                end if
                ! Increment the iteration counter
                iter = iter + 1

                ! Compute the Jacobian
                call fcn%begin_evaluation_counting(maxeval - neval)
                call fcn%jacobian(x, jac, fvec, args = args)
                call fcn%end_evaluation_counting(fd_evals, budget_exhausted)
                neval = neval + fd_evals
                if (budget_exhausted) then
                    flag = 1
                    exit
                end if
                njac = njac + 1
                if (neval >= maxeval) then
                    flag = 1
                    exit
                end if
                if (.not.all(ieee_is_finite(jac)) .or. all(jac == zero)) then
                    if (present(ib)) ib%singular_jacobian = all(jac == zero)
                    flag = 1
                    exit
                end if

                ! Compute the gradient
                do i = 1, nvar
                    grad(i) = dot_product(jac(:,i), fvec)
                end do

                ! Compute the LU factorization of the Jacobian
                call lu_factor(jac, ipvt = ipvt, lu = lu)
                if (.not.all(ieee_is_finite(lu)) .or. any(ipvt < 1) .or. any(ipvt > nvar)) then
                    ! An exactly singular matrix is flagged by zeroed pivots
                    if (present(ib)) ib%singular_jacobian = all(ipvt == 0)
                    flag = 1
                    exit
                end if

                ! Report numerical rank deficiency; the step can still be taken
                if (present(ib)) ib%singular_jacobian = &
                    is_rank_deficient([(lu(i,i), i = 1, nvar)])

                ! Store previous iteration values
                xold = x
                fold = f

                ! Solve the linear system of equations
                dir = solve_lu(lu, ipvt, -fvec)
                if (.not.all(ieee_is_finite(dir))) then
                    flag = 1
                    exit
                end if

                ! Apply the line search if needed
                if (this%get_use_line_search()) then
                    ! Apply the line search
                    call limit_search_vector(dir, stpmax)
                    call ls%set_max_fcn_evals(min(lsmax, maxeval - neval))
                    call ls%search(fcn, xold, grad, dir, x, fvec, &
                        fold, f, lib, args = args)
                    neval = neval + lib%fcn_count
                    if (.not.ieee_is_finite(f)) then
                        ! The line search failed to locate an acceptable point
                        flag = 1
                        exit
                    end if
                else
                    ! No line search - just update the solution estimate
                    x = x + dir
                    call fcn%fcn(x, fvec, args = args)
                    f = half * dot_product(fvec, fvec)
                    neval = neval + 1
                end if

                if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(fvec))) then
                    flag = 1
                    exit
                end if

                ! Check for convergence
                call test_convergence(x, xold, fvec, grad, .true., xtol, &
                    ftol, gtol, check, xcnvrg, fcnvrg, gcnvrg, xnorm, fnorm)
                if (present(ib)) then
                    call ib%log_iteration(fnorm, xnorm, norm2(grad))
                end if
                if (this%get_require_residual_convergence()) check = fcnvrg
                call this%report_iteration(iter, x, fvec, stop_requested, args)
                if (check) then
                    ! The solution has converged
                    exit
                else if (stop_requested) then
                    if (present(ib)) ib%stopped_by_monitor = .true.
                    flag = 1
                    exit
                else if (gcnvrg) then
                    ! The solution appears to have settled at a point where
                    ! the gradient has a zero slope - the iteration has
                    ! stalled
                    flag = 1
                    exit
                end if

                ! Print status
                if (this%get_print_status()) then
                    call print_status(iter, neval, njac, xnorm, fnorm)
                end if

                ! Ensure we haven't made too many function evaluations
                if (neval >= maxeval) then
                    flag = 1
                    exit
                end if
            end do
        end if

    900     continue
        ! Report out iteration statistics
        if (present(ib)) then
            ib%iter_count = iter
            ib%fcn_count = neval
            ib%jacobian_count = njac
            ib%gradient_count = 0
            ib%converge_on_fcn = fcnvrg
            ib%converge_on_chng = xcnvrg
            ib%converge_on_zero_diff = gcnvrg
        end if

        ! Check for convergence issues
        if (flag /= 0) then
            ! The solver failed to converge - signal via NaN.  The
            ! iteration_behavior flags above already denote non-convergence.
            fvec = ieee_value(fvec(1), ieee_quiet_nan)
        end if
    end subroutine

! ******************************************************************************
! BRENT_SOLVER
! ------------------------------------------------------------------------------
    subroutine brent_solve(this, fcn, x, lim, f, ib, args)
        !! Solves an equation of one variable using Brent's method.
        !!
        !! See Also
        !!
        !! - <a href="https://en.wikipedia.org/wiki/Brent%27s_method" 
        !! target="_blank">Wikipedia</a>
        !!
        !! - <a href="http://numerical.recipes/ target="_blank">Numerical Recipes</a>
        !!
        !! - <a href="https://maths-people.anu.edu.au/~brent/pub/pub011.html"
        !! target="_blank">R.P. Brent, "Algorithms for Minimization without 
        !! Derivatives."</a>
        class(brent_solver), intent(inout) :: this
            !! The [[brent_solver]] object.
        class(fcn1var_helper), intent(in) :: fcn
            !! The [[fcn1var_helper]] object containing the equation to solve.
        real(real64), intent(inout) :: x
            !! A parameter used to return the solution.  Notice, any input 
            !! value will be ignored as this routine relies upon the search 
            !! limits in lim to provide a starting point.
        type(value_pair), intent(in) :: lim
            !! A [[value_pair]] object defining the search limits.
        real(real64), intent(out), optional :: f
            !! An optional parameter used to return the function residual as 
            !! computed at x.  If the iteration process does not converge, a
            !! NaN value is returned, and, if supplied, ib will indicate a
            !! failure to converge.
        type(iteration_behavior), optional :: ib
            !! An optional output, that if provided, allows the caller to 
            !! obtain iteration performance statistics.
        class(*), intent(in), optional :: args
            !! An optional argument to allow the user to communicate with fcn.

        ! Parameters
        real(real64), parameter :: zero = 0.0d0
        real(real64), parameter :: half = 0.5d0
        real(real64), parameter :: one = 1.0d0
        real(real64), parameter :: two = 2.0d0
        real(real64), parameter :: three = 3.0d0

        ! Local Variables
        logical :: fcnvrg, xcnvrg
        integer :: neval, maxeval, flag, iter
        real(real64) :: ftol, xtol, a, b, c, fa, fb, fc, p, q, r, s, xm, e, d, &
            mn1, mn2, eps, tol1, temp, nan

        ! Initialization
        fcnvrg = .false.
        xcnvrg = .false.
        x = zero
        a = min(lim%x1, lim%x2)
        b = max(lim%x1, lim%x2)
        neval = 0
        iter = 0
        eps = epsilon(eps)
        nan = ieee_value(0.0_real64, ieee_quiet_nan)
        ftol = this%get_fcn_tolerance()
        xtol = this%get_var_tolerance()
        maxeval = this%get_max_fcn_evals()
        if (present(f)) f = zero
        if (present(ib)) then
            call ib%initialize(maxeval)
        end if

        ! Input Check
        if (.not.fcn%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (abs(a - b) < eps) error stop NL_INVALID_INPUT_ERROR
        if (maxeval < 1) error stop NL_INVALID_INPUT_ERROR

        ! Process
        flag = 0
        fa = fcn%fcn(a, args)
        neval = 1
        fb = fa
        x = a
        if (abs(fa) < ftol) then
            fcnvrg = .true.
            go to 900
        end if
        if (neval >= maxeval) then
            flag = 1
            go to 900
        end if
        fb = fcn%fcn(b, args)
        neval = 2
        fc = fb
        do
            ! Increment the iteration counter
            iter = iter + 1

            ! Adjust the bounding interval
            if ((fb > zero .and. fc >= zero) .or. &
                    (fb < zero .and. fc < zero)) then
                c = a
                fc = fa
                d = b - a
                e = d
            end if
            if (abs(fc) < abs(fb)) then
                a = b
                b = c
                c = a
                fa = fb
                fb = fc
                fc = fa
            end if

            ! Convergence Check
            tol1 = two * eps * abs(b) + half * xtol
            xm = half * (c - b)
            if (present(ib)) then
                call ib%log_iteration(abs(fb), abs(xm), nan)
            end if
            if (abs(fb) < ftol) then
                x = b
                fcnvrg = .true.
                exit
            end if
            if (abs(xm) <= tol1) then
                x = b
                xcnvrg = .true.
                exit
            end if
            if (neval >= maxeval) then
                flag = 1
                exit
            end if

            ! Actual Method
            if (abs(e) >= tol1 .and. abs(fa) > abs(fb)) then
                ! Attempt the inverse quadratic interpolation to determine
                ! the root
                s = fb / fa
                if (abs(a - c) < eps) then ! a == c
                    p = two * xm * s
                    q = one - s
                else
                    q = fa / fc
                    r = fb / fc
                    p = s * (two * xm * q * (q - r) - (b - a) * (r - one))
                    q = (q - one) * (r - one) * (s - one)
                end if

                ! Ensure we're within bounds
                if (p > zero) q = -q
                p = abs(p)
                mn1 = three * xm * q - abs(tol1 * q)
                mn2 = abs(e * q)
                if (mn1 < mn2) then
                    temp = mn1
                else
                    temp = mn2
                end if
                if (two * p < temp) then
                    ! Accept the interpolation
                    e = d
                    d = p / q
                else
                    ! The interpolation failed, use bisection
                    d = xm
                    e = d
                end if
            else
                ! The bounds are decreasing too slowly, use bisection
                d = xm
                e = d
            end if

            ! Move the last best guess to the lower limit parameter (A)
            a = b
            fa = fb
            if (abs(d) > tol1) then
                b = b + d
            else
                b = b + sign(tol1, xm)
            end if
            fb = fcn%fcn(b, args)
            neval = neval + 1

            ! Print iteration status
            if (this%get_print_status()) then
                call print_status(iter, neval, 0, xm, fb)
            end if

        end do

    900 continue
        ! Report out iteration statistics and other optional outputs
        if (present(f)) f = fb
        if (present(ib)) then
            ib%iter_count = iter
            ib%fcn_count = neval
            ib%jacobian_count = 0
            ib%gradient_count = 0
            ib%converge_on_fcn = fcnvrg
            ib%converge_on_chng = xcnvrg
            ib%converge_on_zero_diff = .false.
        end if

        ! Check for convergence issues
        if (flag /= 0) then
            ! The solver failed to converge - signal via NaN.  The
            ! iteration_behavior flags above already denote non-convergence.
            if (present(f)) f = ieee_value(f, ieee_quiet_nan)
        end if
    end subroutine

! ******************************************************************************
! NEWTON_1VAR_SOLVER
! ------------------------------------------------------------------------------
    subroutine newt1var_solve(this, fcn, x, lim, f, ib, args)
        !! Solves an equation of one variable using Newton's method.
        class(newton_1var_solver), intent(inout) :: this
            !! The [[newton_1var_solver]] object.
        class(fcn1var_helper), intent(in) :: fcn
            !! The [[fcn1var_helper]] object containing the equation to solve.
        real(real64), intent(inout) :: x
            !! A parameter used to return the solution.  Notice, any input 
            !! value will be ignored as this routine relies upon the search 
            !! limits in lim to provide a starting point.
        type(value_pair), intent(in) :: lim
            !! A value_pair object defining the search limits.
        real(real64), intent(out), optional :: f
            !! An optional parameter used to return the function residual as 
            !! computed at x.  If the iteration process does not converge, a
            !! NaN value is returned, and, if supplied, ib will indicate a
            !! failure to converge.
        type(iteration_behavior), optional :: ib
            !! An optional output, that if provided, allows the caller to 
            !! obtain iteration performance statistics.
        class(*), intent(in), optional :: args
            !! An optional argument to allow the user to communicate with fcn.

        ! Parameters
        real(real64), parameter :: zero = 0.0d0
        real(real64), parameter :: p5 = 0.5d0
        real(real64), parameter :: two = 2.0d0

        ! Local Variables
        logical :: fcnvrg, xcnvrg, dcnvrg
        integer :: neval, ndiff, maxeval, flag, iter, diff_cost
        real(real64) :: ftol, xtol, dtol, xh, xl, fh, fl, x1, x2, eps, dxold, &
            dx, df, temp, ff, evaluated_x

        ! Initialization
        fcnvrg = .false.
        xcnvrg = .false.
        dcnvrg = .false.
        neval = 0
        ndiff = 0
        iter = 0
        ftol = this%get_fcn_tolerance()
        xtol = this%get_var_tolerance()
        dtol = this%get_diff_tolerance()
        maxeval = this%get_max_fcn_evals()
        diff_cost = 0
        if (.not.fcn%is_derivative_defined()) diff_cost = 1
        if (present(f)) f = zero
        if (present(ib)) then
            call ib%initialize(maxeval)
        end if
        x1 = min(lim%x1, lim%x2)
        x2 = max(lim%x1, lim%x2)
        eps = epsilon(eps)

        ! Input Check
        if (.not.fcn%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (abs(x1 - x2) < eps) error stop NL_INVALID_INPUT_ERROR
        if (maxeval < 1) error stop NL_INVALID_INPUT_ERROR

        ! See if the root is one of the end points
        flag = 0
        fl = fcn%fcn(x1, args)
        neval = 1
        x = x1
        evaluated_x = x
        ff = fl
        if (abs(fl) < ftol) then
            fcnvrg = .true.
            go to 900
        end if
        if (neval >= maxeval) then
            flag = 1
            go to 900
        end if
        fh = fcn%fcn(x2, args)
        neval = 2
        x = x2
        evaluated_x = x
        ff = fh
        if (abs(fh) < ftol) then
            fcnvrg = .true.
            go to 900
        end if
        if (neval >= maxeval) then
            flag = 1
            go to 900
        end if

        ! Process
        if (fl < zero) then
            xl = x1
            xh = x2
        else
            xl = x2
            xh = x1
        end if
        x = p5 * (x1 + x2)
        dxold = abs(x2 - x1)
        dx = dxold
        ff = fcn%fcn(x, args)
        evaluated_x = x
        neval = neval + 1
        if (abs(ff) < ftol) then
            fcnvrg = .true.
            go to 900
        end if
        if (diff_cost > maxeval - neval) then
            flag = 1
            go to 900
        end if
        df = fcn%diff(x, f = ff, args = args)
        neval = neval + diff_cost
        ndiff = ndiff + 1
        do
            if (neval >= maxeval) then
                flag = 1
                exit
            end if
            ! Increment the iteration counter
            iter = iter + 1

            ! Bisect if the Newton step went out of range, or if the rate
            ! of change was too slow
            if ((((x - xh) * df - ff) * ((x - xl) * df - ff) > zero) .or. &
                (abs(two * ff) > abs(dxold * df))) &
            then
                ! Bisection
                dxold = dx
                dx = p5 * (xh - xl)
                x = xl + dx
                if (abs(xl - x) < xtol) then
                    ! Convergence as the change in root is within tolerance
                    xcnvrg = .true.
                    exit
                end if
            else
                ! Newton's Method
                dxold = dx
                dx = ff / df
                temp = x
                x = x - dx
                if (abs(temp - x) < xtol) then
                    ! Convergence as the change in root is within tolerance
                    xcnvrg = .true.
                    exit
                end if
            end if

            ! Update function values
            ff = fcn%fcn(x, args)
            evaluated_x = x
            neval = neval + 1
            if (abs(ff) < ftol) then
                fcnvrg = .true.
                if (present(ib)) call ib%log_iteration(abs(ff), abs(dx), abs(df))
                exit
            end if
            if (diff_cost > maxeval - neval) then
                flag = 1
                exit
            end if
            df = fcn%diff(x, f = ff, args = args)
            neval = neval + diff_cost
            ndiff = ndiff + 1

            ! Check for convergence
            if (present(ib)) then
                call ib%log_iteration(abs(ff), abs(dx), abs(df))
            end if
            if (abs(dx) < xtol) then
                xcnvrg = .true.
                exit
            end if
            if (abs(df) < dtol) then
                dcnvrg = .true.
                exit
            end if

            ! Update the bracket on the root
            if (ff < zero) then
                xl = x
            else
                xh = x
            end if

            ! Print status
            if (this%get_print_status()) then
                call print_status(iter, neval, ndiff, dx, ff)
            end if

            ! Ensure we haven't made too many function evaluations
            if (neval >= maxeval) then
                flag = 1
                exit
            end if
        end do

        ! A small-step exit can leave the residual at the preceding point.
        if (x /= evaluated_x) then
            if (present(f) .and. neval < maxeval) then
                ff = fcn%fcn(x, args)
                neval = neval + 1
            else if (neval >= maxeval) then
                x = evaluated_x
            end if
        end if

    900 continue
        if (present(f)) f = ff
        ! Report out iteration statistics and other optional outputs
        if (present(ib)) then
            ib%iter_count = iter
            ib%fcn_count = neval
            ib%jacobian_count = ndiff
            ib%gradient_count = 0
            ib%converge_on_fcn = fcnvrg
            ib%converge_on_chng = xcnvrg
            ib%converge_on_zero_diff = dcnvrg
        end if

        ! Check for convergence issues
        if (flag /= 0) then
            ! The solver failed to converge - signal via NaN.  The
            ! iteration_behavior flags above already denote non-convergence.
            if (present(f)) f = ieee_value(f, ieee_quiet_nan)
        end if
    end subroutine

end module
