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
module nonlin_least_squares
    use iso_fortran_env
    use ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use nonlin_multi_eqn_mult_var
    use nonlin_error_handling
    use nonlin_types
    use nonlin_helper
    use nonlin_single_var, only : fcn1var_helper, fcn1var
    use nonlin_solve, only : brent_solver
    use linalg, only : qr_factor, solve_qr
    use lapack, only : dgeqp3, dormqr
    use blas, only : dgemv, dgemm
    implicit none
    private
    public :: least_squares_solver
    public :: constrained_equation_solver
    public :: constrained_least_squares_solver

! ******************************************************************************
! TYPES
! ------------------------------------------------------------------------------
    type, extends(equation_solver) :: least_squares_solver
        !! Defines a Levenberg-Marquardt solver for unconstrained least-squares
        !! problems.  The update is obtained from the damped normal equations
        !! $$ (J^T J + \lambda I) \Delta x = -J^T r $$
        !! where \(r(x)\) is the residual vector and \(x_{k+1}=x_k+\Delta x\).
        !! The Jacobian is factored by LAPACK using column-pivoted QR.
        !! Rank decisions depend on the computed triangular factor; for
        !! rank-deficient problems the returned solution need not be unique.
        real(real64), private :: m_factor = 100.0d0
            !! Initial step bounding factor
    contains
        procedure, public :: get_step_scaling_factor => lss_get_factor
        procedure, public :: set_step_scaling_factor => lss_set_factor
        procedure, public :: solve => lss_solve
    end type

    type, abstract, extends(least_squares_solver) :: constrained_equation_solver
        !! A least-squares solver that enforces bounds on the solution values,
        !! typically expressed as \(x_i^L \le x_i \le x_i^U\).  The solver
        !! applies the bounds during the iteration so that each trial step
        !! remains feasible.
        real(real64), private, allocatable, dimension(:) :: m_upper
            !! An upper set of parameter bounds.
        real(real64), private, allocatable, dimension(:) :: m_lower
            !! A lower set of parameter bounds.
    contains
        procedure, public :: get_upper_limits => ces_get_upper_bounds
        procedure, public :: set_upper_limits => ces_set_upper_bounds
        procedure, public :: get_lower_limits => ces_get_lower_bounds
        procedure, public :: set_lower_limits => ces_set_lower_bounds
        procedure, public :: apply_limits => ces_apply_limits
    end type

    type, extends(constrained_equation_solver) :: constrained_least_squares_solver
        !! Defines a constrained least-squares solver using Powell's trust
        !! region method.  The method seeks a correction \(p\) that reduces the
        !! residual vector \(r(x)\) while remaining inside a trust region of size
        !! \(\Delta\) and the bounds \(x^L \le x \le x^U\).  The trial step is
        !! formed from a Gauss-Newton step
        !! $$ J p_{gn} = -r $$
        !! a steepest-descent step
        !! $$ p_{sd} = -\alpha g, \qquad g = J^T r, \qquad \alpha = \frac{\|g\|^2}{\|Jg\|^2} $$
        !! and a dogleg combination
        !! $$ p = p_{sd} + t \left( p_{gn} - p_{sd} \right) $$
        !! with \(t\) chosen so that \(\|S p\| = \Delta\), where \(S\) is the
        !! bound-dependent diagonal scaling matrix.  If the trust-region step
        !! is rejected, a backtracking line search is used to improve the
        !! step acceptance.
        !!
        !! Convergence requires the infinity norm of the projected gradient
        !! \(x - P_{[x^L,x^U]}(x - J^T r)\), with each component divided by
        !! \(\max(1, |x_i|)\), to be no greater than the gradient tolerance.
        !! Small steps or reductions alone do not establish convergence.
        !! The Jacobian is evaluated at the final point, including when the
        !! function-evaluation limit is reached.
        real(real64), private :: m_delta = 1.0d0
            !! The damping parameter.
        real(real64), private :: m_scaling = 1.0d0
            !! The initial line-search scaling parameter.
    contains
        procedure, public :: get_trust_region_radius => cls_get_radius
        procedure, public :: set_trust_region_radius => cls_set_radius
        procedure, public :: get_step_scaling_factor => cls_get_factor
        procedure, public :: set_step_scaling_factor => cls_set_factor
        procedure, public :: solve => cls_solve
    end type

contains
! ******************************************************************************
! LEAST_SQUARES_SOLVER MEMBERS
! ------------------------------------------------------------------------------
    pure function lss_get_factor(this) result(x)
        !! Gets a factor used to scale the bounds on the initial step.
        !!
        !! This factor is used to set the bounds on the initial step such that 
        !! the initial step is bounded as the product of the factor with the 
        !! Euclidean norm of the vector resulting from multiplication of the 
        !! diagonal scaling matrix and the solution estimate.  If zero, the 
        !! factor itself is used.
        class(least_squares_solver), intent(in) :: this
            !! The [[least_squares_solver]] object.
        real(real64) :: x
            !! The factor.
        x = this%m_factor
    end function

! --------------------
    subroutine lss_set_factor(this, x)
        !! Sets a factor used to scale the bounds on the initial step.
        !!
        !! This factor is used to set the bounds on the initial step such that 
        !! the initial step is bounded as the product of the factor with the 
        !! Euclidean norm of the vector resulting from multiplication of the 
        !! diagonal scaling matrix and the solution estimate.  If zero, the 
        !! factor itself is used.
        class(least_squares_solver), intent(inout) :: this
            !! The [[least_squares_solver]] object.
        real(real64), intent(in) :: x
            !! The factor.
        if (x < 0.1d0) then
            this%m_factor = 0.1d0
        else if (x > 1.0d2) then
            this%m_factor = 1.0d2
        else
            this%m_factor = x
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine lss_solve(this, fcn, x, fvec, ib, args)
        !! Applies the Levenberg-Marquardt method to solve the nonlinear
        !! least-squares problem.  This routine is based upon the MINPACK
        !! routine LMDIF, with LAPACK used for the pivoted QR factorization.
        !! Invalid dimensions or LAPACK workspace and argument errors
        !! terminate execution with an error stop.
        class(least_squares_solver), intent(inout) :: this
            !! The [[least_squares_solver]] object.
        class(vecfcn_helper), intent(inout) :: fcn
            !! The [[vecfcn_helper]] object containing the equations to solve.
        real(real64), intent(inout), dimension(:) :: x
            !! On input, an N-element array containing an initial estimate 
            !! to the solution.  On output, the updated solution estimate.
            !! N is the number of variables.
        real(real64), intent(out), dimension(:) :: fvec
            !! An M-element array that, on output, will contain the values 
            !! of each equation as evaluated at the variable values given 
            !! in x.  If the iteration process does not converge, each
            !! element is returned as NaN, and, if supplied, ib will
            !! indicate a failure to converge.
        type(iteration_behavior), intent(out), optional :: ib
            !! An optional output, that if provided, allows the caller to 
            !! obtain iteration performance statistics.
        class(*), intent(in), optional :: args
                !! An optional argument to allow the user to communicate with
                !! the routine.

        ! Parameters
        real(real64), parameter :: zero = 0.0d0
        real(real64), parameter :: p0001 = 1.0d-4
        real(real64), parameter :: p1 = 0.1d0
        real(real64), parameter :: qtr = 0.25d0
        real(real64), parameter :: half = 0.5d0
        real(real64), parameter :: p75 = 0.75d0
        real(real64), parameter :: one = 1.0d0

        ! Local Variables
        logical :: xcnvrg, fcnvrg, gcnvrg, stop_requested, require_fcn, &
            rank_deficient, budget_exhausted
        integer :: i, neqn, nvar, flag, neval, iter, j, l, maxeval, &
            njac, lwork, info, fd_evals
        integer, allocatable, dimension(:) :: jpvt
        real(real64) :: ftol, xtol, gtol, fac, eps, fnorm, par, xnorm, delta, &
            sm, temp, gnorm, pnorm, fnorm1, actred, temp1, temp2, prered, &
            dirder, ratio, work_query(1)
        real(real64), allocatable, dimension(:,:) :: jac
        real(real64), allocatable, dimension(:) :: diag, qtf, wa1, wa2, wa3, &
            wa4, tau, lapwork

        ! Initialization
        xcnvrg = .false.
        fcnvrg = .false.
        gcnvrg = .false.
        neqn = fcn%get_equation_count()
        nvar = fcn%get_variable_count()
        neval = 0
        iter = 0
        njac = 0
        fac = this%m_factor
        ftol = this%get_fcn_tolerance()
        xtol = this%get_var_tolerance()
        gtol = this%get_gradient_tolerance()
        maxeval = this%get_max_fcn_evals()
        eps = epsilon(eps)
        require_fcn = this%get_require_residual_convergence()
        stop_requested = .false.
        rank_deficient = .false.
        if (present(ib)) then
            call ib%initialize(maxeval)
        end if

        ! Input Check
        if (.not.fcn%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (nvar <= 0 .or. neqn <= 0) error stop NL_INVALID_INPUT_ERROR
        if (maxeval < 1) error stop NL_INVALID_INPUT_ERROR
        if (nvar > neqn) error stop NL_UNDERDEFINED_PROBLEM_ERROR
        flag = 0
        if (size(x) /= nvar) then
            flag = 3
        else if (size(fvec) /= neqn) then
            flag = 4
        end if
        if (flag /= 0) error stop flag

        ! Local Memory Allocation
        allocate( &
            jpvt(nvar), &
            jac(neqn, nvar), &
            diag(nvar), &
            qtf(nvar), &
            wa1(nvar), &
            wa2(nvar), &
            wa3(nvar), &
            wa4(neqn), &
            tau(nvar) &
        )

        ! Both routines share one workspace, queried once for this solve.
        jac = zero
        jpvt = 0
        tau = zero
        wa4 = zero
        call dgeqp3(neqn, nvar, jac, neqn, jpvt, tau, work_query, -1, info)
        if (info /= 0) error stop "DGEQP3 workspace query failed"
        if (.not.ieee_is_finite(work_query(1))) &
            error stop "Invalid DGEQP3 workspace size"
        if (work_query(1) < one .or. &
            work_query(1) > real(huge(lwork), real64)) &
            error stop "Invalid DGEQP3 workspace size"
        lwork = ceiling(work_query(1))
        tau = zero
        call dormqr('L', 'T', neqn, 1, nvar, jac, neqn, tau, wa4, &
            neqn, work_query, -1, info)
        if (info /= 0) error stop "DORMQR workspace query failed"
        if (.not.ieee_is_finite(work_query(1))) &
            error stop "Invalid DORMQR workspace size"
        if (work_query(1) < one .or. &
            work_query(1) > real(huge(lwork), real64)) &
            error stop "Invalid DORMQR workspace size"
        lwork = max(lwork, ceiling(work_query(1)))
        allocate(lapwork(lwork))

        ! Evaluate the function at the starting point, and calculate its norm
        call fcn%fcn(x, fvec, args)
        neval = 1
        flag = 0
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(fvec))) then
            flag = NL_CONVERGENCE_ERROR
            go to 900
        end if
        fnorm = norm2(fvec)
        if (require_fcn) then
            if (maxval(abs(fvec)) < ftol) then
                fcnvrg = .true.
                go to 900
            end if
        end if

        ! Process
        par = zero
        iter = 1
        flag = 0
        do
            ! Evaluate the Jacobian
            call fcn%begin_evaluation_counting(maxeval - neval)
            call fcn%jacobian(x, jac, fvec, args = args)
            call fcn%end_evaluation_counting(fd_evals, budget_exhausted)
            neval = neval + fd_evals
            if (budget_exhausted) then
                flag = NL_CONVERGENCE_ERROR
                exit
            end if
            njac = njac + 1
            if (.not.all(ieee_is_finite(jac))) then
                flag = NL_CONVERGENCE_ERROR
                exit
            end if

            ! Preserve original-column norms for MINPACK scaling. A zero
            ! input pivot array lets DGEQP3 pivot every column.
            do j = 1, nvar
                wa2(j) = norm2(jac(:,j))
            end do
            jpvt = 0
            call dgeqp3(neqn, nvar, jac, neqn, jpvt, tau, lapwork, &
                lwork, info)
            if (info /= 0) error stop "DGEQP3 factorization failed"

            ! Column pivoting orders the diagonal of R by magnitude
            rank_deficient = abs(jac(nvar,nvar)) <= &
                real(neqn, real64) * eps * abs(jac(1,1))

            ! On the first iteration, scale the problem according to the norms
            ! of each of the columns of the initial Jacobian
            if (iter == 1) then
                do j = 1, nvar
                    diag(j) = wa2(j)
                    if (wa2(j) == zero) diag(j) = one
                end do
                wa3 = diag * x
                xnorm = norm2(wa3)
                delta = fac * xnorm
                if (delta == zero) delta = fac
            end if

            ! LAPACK's reflectors differ from MINPACK's; apply them before
            ! LMPAR overwrites the lower triangle. The upper triangle is R.
            wa4 = fvec
            call dormqr('L', 'T', neqn, 1, nvar, jac, neqn, tau, wa4, &
                neqn, lapwork, lwork, info)
            if (info /= 0) error stop "DORMQR transformation failed"
            qtf = wa4(1:nvar)

            ! Compute the norm of the scaled gradient
            gnorm = zero
            if (fnorm /= zero) then
                do j = 1, nvar
                    l = jpvt(j)
                    if (wa2(l) == zero) cycle
                    sm = zero
                    do i = 1, j
                        sm = sm + jac(i,j) * (qtf(i) / fnorm)
                    end do
                    gnorm = max(gnorm, abs(sm / wa2(l)))
                end do
            end if ! LINE 170

            ! Test for convergence of the gradient norm
            if (gnorm <= gtol) then
                gcnvrg = .true.
                ! A stationary point is not a root
                if (require_fcn) flag = NL_CONVERGENCE_ERROR
                exit
            end if

            ! Rescale if necessary
            do j = 1, nvar
                diag(j) = max(diag(j), wa2(j))
            end do

            ! Inner Loop
            do
                if (neval >= maxeval) then
                    flag = NL_CONVERGENCE_ERROR
                    exit
                end if
                ! Determine the Levenberg-Marquardt parameter
                call lmpar(jac, jpvt, diag, qtf, delta, par, wa1, wa2, wa3, wa4)

                ! Store the direction P, and X + P.  Calculate the norm of P
                do j = 1, nvar
                    wa1(j) = -wa1(j)
                    wa2(j) = x(j) + wa1(j)
                    wa3(j) = diag(j) * wa1(j)
                end do
                pnorm = norm2(wa3)

                ! On the first iteration, adjust the initial step bounds
                if (iter == 1) delta = min(delta, pnorm)

                ! Evaluate the function at X + P, and calculate its norm
                call fcn%fcn(wa2, wa4, args)
                neval = neval + 1
                if (.not.all(ieee_is_finite(wa2)) .or. .not.all(ieee_is_finite(wa4))) then
                    flag = NL_CONVERGENCE_ERROR
                    exit
                end if
                fnorm1 = norm2(wa4)

                ! Compute the scaled actual reduction
                actred = -one
                if (p1 * fnorm1 < fnorm) actred = one - (fnorm1 / fnorm)**2

                ! Compute the scaled predicted reduction and the scaled
                ! directional derivative
                do j = 1, nvar
                    wa3(j) = zero
                    l = jpvt(j)
                    temp = wa1(l)
                    wa3(1:j) = wa3(1:j) + jac(1:j,j) * temp
                end do
                temp1 = norm2(wa3) / fnorm
                temp2 = (sqrt(par) * pnorm) / fnorm
                prered = temp1**2 + temp2**2 / half
                dirder = -(temp1**2 + temp2**2)

                ! Compute the ratio of the actual to the predicted reduction
                ratio = zero
                if (prered /= zero) ratio = actred / prered

                ! Update the step bounds
                if (ratio <= qtr) then
                    if (actred >= zero) temp = half
                    if (actred < zero) temp = half * dirder / &
                        (dirder + half * actred)
                    if (p1 * fnorm1 >= fnorm .or. temp < p1) temp = p1
                    delta = temp * min(delta, pnorm / p1)
                    par = par / temp
                else
                    if (par /= zero .and. ratio < p75) then
                        ! NO ACTION REQUIRED
                    else
                        delta = pnorm / half
                        par = half * par
                    end if
                end if ! LINE 240

                ! Test for successful iteration
                if (ratio >= p0001) then
                    do j = 1, nvar
                        x(j) = wa2(j)
                        wa2(j) = diag(j) * x(j)
                    end do
                    fvec = wa4
                    xnorm = norm2(wa2)
                    fnorm = fnorm1
                    iter = iter + 1
                end if ! LINE 290

                ! Tests for convergence
                if (present(ib)) then
                    call ib%log_iteration(fnorm1, delta, gnorm)
                end if
                if (require_fcn) then
                    ! Only the residual is accepted.  A stalled iteration is
                    ! caught by the stringent tolerance tests below.
                    fcnvrg = maxval(abs(fvec)) < ftol
                else
                    if (abs(actred) <= ftol .and. prered <= ftol .and. &
                        half * ratio <= one) fcnvrg = .true.
                    if (delta <= xtol * xnorm) xcnvrg = .true.
                end if
                call this%report_iteration(neval - 1, x, fvec, &
                    stop_requested, args)
                if (fcnvrg .or. xcnvrg) exit
                if (stop_requested) then
                    flag = NL_CONVERGENCE_ERROR
                    exit
                end if

                ! Tests for termination and stringent tolerances
                if (neval >= maxeval) flag = NL_CONVERGENCE_ERROR
                if (abs(actred) <= eps .and. prered <= eps .and. &
                    half * ratio <= one) flag = NL_TOLERANCE_TOO_SMALL_ERROR
                if (delta <= eps * xnorm) flag = NL_TOLERANCE_TOO_SMALL_ERROR
                if (gnorm <= eps) flag = NL_TOLERANCE_TOO_SMALL_ERROR
                if (flag /= 0) exit

                if (ratio >= p0001) exit
            end do ! End of the inner loop

            ! Check for termination criteria
            if (fcnvrg .or. xcnvrg .or. gcnvrg .or. flag /= 0) exit

            ! Print the iteration status
            if (this%get_print_status()) then
                call print_status(iter, neval, njac, xnorm, fnorm)
            end if
        end do

    900     continue
        ! Report out iteration statistics
        if (present(ib)) then
            ib%iter_count = iter
            ib%fcn_count = neval
            ib%jacobian_count = njac
            ib%converge_on_fcn = fcnvrg
            ib%converge_on_chng = xcnvrg
            ib%converge_on_zero_diff = gcnvrg
            ib%singular_jacobian = rank_deficient
            ib%stopped_by_monitor = stop_requested .and. flag /= 0
        end if

        ! Check for convergence issues
        if (flag /= 0) then
            ! The solver failed to converge - signal via NaN.  The
            ! iteration_behavior flags above already denote non-convergence.
            fvec = ieee_value(fvec(1), ieee_quiet_nan)
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine lmpar(r, ipvt, diag, qtb, delta, par, x, sdiag, wa1, wa2)
        !! Completes the solution of the Levenberg-Marquardt problem when
        !! provided with a QR factored form of the system Jacobian matrix.  The
        !! form of the problem at this stage is J*X = B (J = Jacobian), and 
        !! D*X = 0, where D is a diagonal matrix.
        !!
        !! This routines is based upon the MINPACK routine LMPAR.
        real(real64), intent(inout), dimension(:,:) :: r
            !! On input, the N-by-N upper triangular matrix R1 of the
            !! QR factorization.  On output, the upper triangular portion is 
            !! unaltered, but the strict lower triangle contains the strict 
            !! upper triangle (transposed) of the matrix S.
        integer, intent(in), dimension(:) :: ipvt
            !! An N-element array tracking the pivoting operations from the 
            !! original QR factorization.
        real(real64), intent(in), dimension(:) :: diag
            !! An N-element array containing the diagonal components of the 
            !! matrix D.
        real(real64), intent(in), dimension(:) :: qtb
            !! An N-element array containing the first N elements of Q1**T * B.
        real(real64), intent(in) :: delta
            !! A positive input variable that specifies an upper bounds on the 
            !! Euclidean norm of D*X.
        real(real64), intent(inout) :: par
            !! On input, the initial estimate of the Levenberg-Marquardt 
            !! parameter.  On output, the final estimate.
        real(real64), intent(out), dimension(:) :: x
            !! The N-element array that is the solution of A*X = B, and of
            !! D*X = 0.
        real(real64), intent(out), dimension(:) :: sdiag
            !! An N-element array containing the diagonal elements of the 
            !! matrix S.
        real(real64), intent(out), dimension(:) :: wa1
            !! An N-element workspace array.
        real(real64), intent(out), dimension(:) :: wa2
            !! An N-element workspace array.

        ! Parameters
        real(real64), parameter :: zero = 0.0d0
        real(real64), parameter :: p001 = 1.0d-3
        real(real64), parameter :: p1 = 0.1d0

        ! Local Variables
        integer :: iter, j, jm1, jp1, k, l, nsing, n
        real(real64) :: dxnorm, dwarf, fp, gnorm, parc, parl, paru, sm, temp

        ! Initialization
        n = size(r, 2)  ! NOTE: R is M-by-N
        dwarf = tiny(dwarf)
        nsing = n

        ! Compute and store in X, the Gauss-Newton direction.  If the Jacobian
        ! is rank deficient, obtain a least-squares solution.
        do j = 1, n
            wa1(j) = qtb(j)
            if (r(j,j) == zero .and. nsing == n) nsing = j - 1
            if (nsing < n) wa1(j) = zero
        end do ! LINE 10

        if (nsing >= 1) then
            do k = 1, nsing
                j = nsing - k + 1
                wa1(j) = wa1(j) / r(j,j)
                temp = wa1(j)
                jm1 = j - 1
                if (jm1 >= 1) then
                    wa1(1:jm1) = wa1(1:jm1) - r(1:jm1,j) * temp
                end if
            end do ! LINE 40
        end if

        ! LINE 50
        do j = 1, n
            l = ipvt(j)
            x(l) = wa1(j)
        end do

        ! Initialize the iteration counter, evaluate the function at the origin,
        ! and test for acceptance of the Gauss-Newton direction.
        iter = 0
        wa2(1:n) = diag * x
        dxnorm = norm2(wa2(1:n))
        fp = dxnorm - delta
        if (fp <= p1 * delta) then
            ! LINE 220
            if (iter == 0) par = zero
            return
        end if

        ! If the Jacobian is not rank deficient, the Newton step provides a
        ! lower bound, PARL, for the zero of the function; else, set this bound
        ! to zero
        parl = zero
        if (nsing == n) then
            do j = 1, n
                l = ipvt(j)
                wa1(j) = diag(l) * (wa2(l) / dxnorm)
            end do ! LINE 80

            do j = 1, n
                sm = zero
                jm1 = j - 1
                if (jm1 >= 1) then
                    sm = dot_product(r(1:jm1,j), wa1(1:jm1))
                end if
                wa1(j) = (wa1(j) - sm) / r(j,j)
            end do ! LINE 110
            temp = norm2(wa1)
            parl = ((fp / delta) / temp) / temp
        end if

        ! Calculate an upper bound, PARU, for the zero of the function
        do j = 1, n
            sm = dot_product(r(1:j,j), qtb(1:j))
            l = ipvt(j)
            wa1(j) = sm / diag(l)
        end do ! LINE 140
        gnorm = norm2(wa1)
        paru = gnorm / delta
        if (paru == zero) paru = dwarf / min(delta, p1)

        ! If the input PAR lies outside of the interval (PARL,PARU), set
        ! PAR to the closer end point.
        par = max(par, parl)
        par = min(par, paru)
        if (par == zero) par = gnorm / dxnorm

        ! Iteration
        do
            iter = iter + 1

            ! Evaluate the function at the current value of PAR
            if (par == zero) par = max(dwarf, p001 * paru)
            temp = sqrt(par)
            wa1 = temp * diag
            call lmsolve(r(1:n,1:n), ipvt, wa1, qtb, x, sdiag, wa2)
            wa2(1:n) = diag * x
            dxnorm = norm2(wa2(1:n))
            temp = fp
            fp = dxnorm - delta

            ! If the function is small enough, accept the current value of PAR.
            ! Also test for the exceptional cases where PARL is zero, or the
            ! number of iterations has reached 10
            if (abs(fp) <= p1 * delta &
                .or. parl == zero .and. fp <= temp &
                .and. temp < zero .or. iter == 10) exit

            ! Compute the Newton correction
            do j = 1, n
                l = ipvt(j)
                wa1(j) = diag(l) * (wa2(l) / dxnorm)
            end do ! LINE 180
            do j = 1, n
                wa1(j) = wa1(J) / sdiag(j)
                temp = wa1(j)
                jp1 = j + 1
                if (n < jp1) cycle
                wa1(jp1:n) = wa1(jp1:n) - r(jp1:n,j) * temp
            end do ! LINE 210
            temp = norm2(wa1)
            parc = ((fp / delta) / temp) / temp

            ! Depending on the sign of the function update PARL or PARU
            if (fp > zero) parl = max(parl, par)
            if (fp < zero) paru = min(paru, par)

            ! Compute an improved estimate for PAR
            par = max(parl, par + parc)
        end do ! LINE 220 (End of iteration)
        if (iter == zero) par = zero
        return
    end subroutine

! ------------------------------------------------------------------------------
    subroutine lmsolve(r, ipvt, diag, qtb, x, sdiag, wa)
        !! Solves the QR factored system A*X = B, coupled with the diagonal 
        !! system D*X = 0 in the least-squares sense.
        !!
        !! This routines is based upon the MINPACK routine QRSOLV.
        real(real64), intent(inout), dimension(:,:) :: r
            !! On input, the N-by-N upper triangular matrix R1 of the QR 
            !! factorization.  On output, the upper triangular portion is 
            !! unaltered, but the strict lower triangle contains the strict 
            !! upper triangle (transposed) of the matrix S.
        integer, intent(in), dimension(:) :: ipvt
            !! An N-element array tracking the pivoting operations from the 
            !! original QR factorization.
        real(real64), intent(in), dimension(:) :: diag
            !! An N-element array containing the diagonal components of the 
            !! matrix D.
        real(real64), intent(in), dimension(:) :: qtb
            !! An N-element array containing the first N elements of Q1**T * B.
        real(real64), intent(out), dimension(:) :: x
            !! The N-element array that is the solution of A*X = B, and of
            !! D*X = 0.
        real(real64), intent(out), dimension(:) :: sdiag
            !! An N-element array containing the diagonal elements of the 
            !! matrix S.
        real(real64), intent(out), dimension(:) :: wa
            !! An N-element workspace array.

        ! Parameters
        real(real64), parameter :: zero = 0.0d0
        real(real64), parameter :: qtr = 0.25d0
        real(real64), parameter :: half = 0.5d0

        ! Local Variables
        integer :: n, i, j, jp1, k, kp1, l, nsing
        real(real64) :: cs, ctan, qtbpj, sn, sm, tn, temp

        ! Initialization
        n = size(r, 1)

        ! Copy R and Q**T*B to preserve inputs and initialize S
        do j = 1, n
            r(j:n,j) = r(j,j:n)
            x(j) = r(j,j)
            wa(j) = qtb(j)
        end do ! LINE 20

        ! Eliminate the diagonal matrix D using a Givens rotation
        do j = 1, n
            ! Prepare the row of D to be eliminated, locating the diagonal
            ! element using P from the QR factorization
            l = ipvt(j)
            if (diag(l) /= zero) then
                sdiag(j:n) = zero
                sdiag(j) = diag(l)

                ! The transformations to eliminate the row of D modify only a
                ! single element of Q**T * B beyond the first N, which is
                ! initially zero.
                qtbpj = zero
                do k = j, n
                    ! Determine a Givens rotation which eliminates the
                    ! appropriate element in the current row of D
                    if (sdiag(k) == zero) cycle
                    if (abs(r(k,k)) < abs(sdiag(k))) then
                        ctan = r(k,k) / sdiag(k)
                        sn = half / sqrt(qtr + qtr * ctan**2)
                        cs = sn * ctan
                    else
                        tn = sdiag(k) / r(k,k)
                        cs = half / sqrt(qtr + qtr * tn**2)
                        sn = cs * tn
                    end if

                    ! Compute the modified diagonal element of R and the
                    ! modified element of Q**T * B
                    r(k,k) = cs * r(k,k) + sn * sdiag(k)
                    temp = cs * wa(k) + sn * qtbpj
                    qtbpj = -sn * wa(k) + cs * qtbpj
                    wa(k) = temp

                    ! Accumulate the transformation in the row of S
                    kp1 = k + 1
                    if (n < kp1) cycle
                    do i = kp1, n
                        temp = cs * r(i,k) + sn * sdiag(i)
                        sdiag(i) = -sn * r(i,k) + cs * sdiag(i)
                        r(i,k) = temp
                    end do ! LINE 60
                end do ! LINE 80
            end if

            ! Store the diagonal element of S and restore the corresponding
            ! diagonal element of R
            sdiag(j) = r(j,j)
            r(j,j) = x(j)
        end do ! LINE 100

        ! Solve the triangular system.  If the system is singular, then obtain a
        ! least-squares solution
        nsing = n
        do j = 1, n
            if (sdiag(j) == zero .and. nsing == n) nsing = j - 1
            if (nsing < n) wa(j) = zero
        end do ! LINE 110
        if (nsing >= 1) then
            do k = 1, nsing
                j = nsing - k + 1
                sm = zero
                jp1 = j + 1
                if (nsing >= jp1) then
                    sm = dot_product(r(jp1:nsing,j), wa(jp1:nsing))
                end if
                wa(j) = (wa(j) - sm) / sdiag(j)
            end do ! LINE 140
        end if

        ! Permute the components of Z back to components of X
        do j = 1, n
            l = ipvt(j)
            x(l) = wa(j)
        end do ! LINE 160
    end subroutine

! ******************************************************************************
! CONSTRAINED_EQUATION_SOLVER MEMBERS
! ------------------------------------------------------------------------------
    pure function ces_get_upper_bounds(this) result(rst)
        !! Gets the array of upper bounds constraints.
        class(constrained_equation_solver), intent(in) :: this
            !! The [[constrained_equation_solver]] object.
        real(real64), allocatable, dimension(:) :: rst
            !! The limit array.

        if (allocated(this%m_upper)) then
            rst = this%m_upper
        else
            allocate(rst(0))
        end if
    end function

! --------------------
    subroutine ces_set_upper_bounds(this, x)
        !! Sets the array of upper bounds constraints.
        class(constrained_equation_solver), intent(inout) :: this
            !! The [[constrained_equation_solver]] object.
        real(real64), intent(in), dimension(:) :: x
            !! The limit array.

        if (allocated(this%m_upper)) then
            deallocate(this%m_upper)
            this%m_upper = x
        else
            this%m_upper = x
        end if
    end subroutine

! ------------------------------------------------------------------------------
    pure function ces_get_lower_bounds(this) result(rst)
        !! Gets the array of lower bounds constraints.
        class(constrained_equation_solver), intent(in) :: this
            !! The [[constrained_equation_solver]] object.
        real(real64), allocatable, dimension(:) :: rst
            !! The limit array.

        if (allocated(this%m_lower)) then
            rst = this%m_lower
        else
            allocate(rst(0))
        end if
    end function

! --------------------
    subroutine ces_set_lower_bounds(this, x)
        !! Sets the array of lower bounds constraints.
        class(constrained_equation_solver), intent(inout) :: this
            !! The [[constrained_equation_solver]] object.
        real(real64), intent(in), dimension(:) :: x
            !! The limit array.

        if (allocated(this%m_lower)) then
            deallocate(this%m_lower)
            this%m_lower = x
        else
            this%m_lower = x
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine ces_apply_limits(this, x)
        !! Applies the limits to the solution vector.
        class(constrained_equation_solver), intent(in) :: this
            !! The [[constrained_equation_solver]] object.
        real(real64), intent(inout), dimension(:) :: x
            !! On input, the solution vector.  On output, the clamped solution
            !! vector.

        ! Local Variables
        integer :: i, nu, nl, n
        real(real64), allocatable, dimension(:) :: maxX, minX

        ! Process
        maxX = this%get_upper_limits()
        minX = this%get_lower_limits()
        n = size(x)
        nu = min(n, size(maxX))
        nl = min(n, size(minX))

        do i = 1, nl
            if (x(i) < minX(i)) x(i) = minX(i)
        end do
        do i = 1, nu
            if (x(i) > maxX(i)) x(i) = maxX(i)
        end do
    end subroutine

! ******************************************************************************
! CONSTRAINED_LEAST_SQUARES_SOLVER MEMBERS & HELPER ROUTINES
! ------------------------------------------------------------------------------
    pure function cls_get_radius(this) result(rst)
        !! Gets the initial trust-region radius.
        class(constrained_least_squares_solver), intent(in) :: this
            !! The [[constrained_least_squares_solver]] object.
        real(real64) :: rst
            !! The trust-region radius.
        rst = this%m_delta
    end function

! --------------------
    subroutine cls_set_radius(this, x)
        !! Sets the initial trust region radius.
        class(constrained_least_squares_solver), intent(inout) :: this
            !! The [[constrained_least_squares_solver]] object.
        real(real64), intent(in) :: x
            !! The The trust-region radius.

        if (x <= 0.0d0) then
            this%m_delta = 1.0d0
        else
            this%m_delta = x
        end if
    end subroutine

! ------------------------------------------------------------------------------
    pure function cls_get_factor(this) result(rst)
        !! Gets the initial line-search step size scaling factor.
        class(constrained_least_squares_solver), intent(in) :: this
            !! The [[constrained_least_squares_solver]] object.
        real(real64) :: rst
            !! The scaling factor.
        rst = this%m_scaling
    end function

! --------------------
    subroutine cls_set_factor(this, x)
        !! Gets the initial line-search step size scaling factor.
        class(constrained_least_squares_solver), intent(inout) :: this
            !! The [[constrained_least_squares_solver]] object.
        real(real64), intent(in) :: x
            !! The scaling factor.

        if (x <= 0.0d0) then
            this%m_scaling = 1.0d0
        else
            this%m_scaling = x
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine cls_solve(this, fcn, x, fvec, ib, args)
        !! Applies the constrained least-squares solver to solve the nonlinear
        !! least-squares problem.
        class(constrained_least_squares_solver), intent(inout) :: this
            !! The [[constrained_least_squares_solver]] object.
        class(vecfcn_helper), intent(inout) :: fcn
            !! The [[vecfcn_helper]] object containing the equations to solve.
        real(real64), intent(inout), dimension(:) :: x
            !! On input, an N-element array containing an initial estimate 
            !! to the solution.  On output, the updated solution estimate.
            !! N is the number of variables.
        real(real64), intent(out), dimension(:) :: fvec
            !! An M-element array that, on output, will contain the values 
            !! of each equation as evaluated at the variable values given 
            !! in x.  If the iteration process does not converge, each
            !! element is returned as NaN, and, if supplied, ib will
            !! indicate a failure to converge.
        type(iteration_behavior), intent(out), optional :: ib
            !! An optional output, that if provided, allows the caller to 
            !! obtain iteration performance statistics.
        class(*), intent(in), optional :: args
                !! An optional argument to allow the user to communicate with
                !! the routine.

        ! Parameters
        real(real64), parameter :: delta_max = 1.0d3
        real(real64), parameter :: eta = 1.0d-1
        integer, parameter :: ls_max_iter = 10
        real(real64), parameter :: ls_cl = 1.0d-4
        real(real64), parameter :: ls_beta = 0.5d0

        ! Local Variables
        logical :: converged, xcnvrg, fcnvrg, gcnvrg, accepted, trust_step
        logical :: small_step, small_reduction, stop_requested, budget_exhausted
        integer :: k, neqn, nvar, neval, iter, njac, maxeval, flag, fd_evals
        real(real64) :: xnorm, fnorm, gnorm, factor, fnewnorm, ftol, gtol, &
            xtol, actred, prered, rho, delta, stepscale, dderiv
        real(real64), allocatable, dimension(:) :: tau, Jp, s, g, p, xnew, &
            fnew, xl, xu
        real(real64), allocatable, dimension(:,:) :: qr, jac
        
        ! Initialization
        converged = .false.
        xcnvrg = .false.
        fcnvrg = .false.
        gcnvrg = .false.
        small_step = .false.
        small_reduction = .false.
        stop_requested = .false.
        neqn = fcn%get_equation_count()
        nvar = fcn%get_variable_count()
        neval = 0
        iter = 0
        njac = 0
        ftol = this%get_fcn_tolerance()
        xtol = this%get_var_tolerance()
        gtol = this%get_gradient_tolerance()
        maxeval = this%get_max_fcn_evals()
        xl = this%get_lower_limits()
        xu = this%get_upper_limits()

        if (present(ib)) then
            call ib%initialize(maxeval)
        end if

        ! Input Check
        if (.not.fcn%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (nvar > neqn) error stop NL_UNDERDEFINED_PROBLEM_ERROR
        if (maxeval < 1) error stop NL_INVALID_INPUT_ERROR
        flag = 0
        if (size(x) /= nvar) then
            flag = 3
        else if (size(fvec) /= neqn) then
            flag = 4
        end if
        if (flag /= 0) error stop flag

        ! Check the limit arrays
        if (size(xl) /= nvar) then
            deallocate(xl)
            allocate(xl(nvar), source = -huge(0.0d0))
            call this%set_lower_limits(xl)
        end if
        if (size(xu) /= nvar) then
            deallocate(xu)
            allocate(xu(nvar), source = huge(0.0d0))
            call this%set_upper_limits(xu)
        end if

        ! Local Memory Allocations
        allocate( &
            Jp(neqn), &
            s(nvar), &
            g(nvar), &
            p(nvar), &
            xnew(nvar), &
            fnew(neqn), &
            jac(neqn, nvar) &
        )

        ! Initial Evaluations
        call this%apply_limits(x)
        call fcn%fcn(x, fvec, args)
        neval = 1
        if (.not. is_finite_array(x) .or. .not. is_finite_array(fvec)) then
            go to 900
        end if
        fnorm = norm2(fvec)
        xnorm = norm2(x)

        ! Process
        delta = this%get_trust_region_radius()
        iter = 1
        outer : do
            if (this%get_require_residual_convergence()) then
                if (maxval(abs(fvec)) < ftol) then
                    converged = .true.
                    fcnvrg = .true.
                    exit outer
                end if
            end if
            if (stop_requested) exit outer

            ! Evaluate the Jacobian
            call fcn%begin_evaluation_counting(maxeval - neval)
            call fcn%jacobian(x, jac, fv = fvec, args = args)
            call fcn%end_evaluation_counting(fd_evals, budget_exhausted)
            neval = neval + fd_evals
            if (budget_exhausted) exit outer
            njac = njac + 1
            if (.not.all(ieee_is_finite(jac))) exit outer

            call dgemv('T', neqn, nvar, 1.0d0, jac, neqn, fvec, 1, &
                0.0d0, g, 1)
            if (.not.is_finite_array(g)) exit outer
            gnorm = projected_gradient_norm(x, g, xl, xu)

            ! Print iteration status
            if (this%get_print_status()) then
                call print_status(iter, neval, njac, xnorm, fnorm)
            end if

            if (gnorm <= gtol) then
                ! A stationary point is not necessarily a root
                if (this%get_require_residual_convergence()) exit outer
                converged = .true.
                if (small_step) then
                    xcnvrg = .true.
                else if (small_reduction) then
                    fcnvrg = .true.
                else
                    gcnvrg = .true.
                end if
                exit outer
            end if
            if (neval >= maxeval) exit outer

            ! Compute the QR factorization of J
            call qr_factor(jac, tau = tau, qr = qr)

            ! Compute the scaling factors
            call coleman_li_scaling(x, xl, xu, s)

            ! Determine the step direction
            call dogleg(delta, x, fvec, jac, qr, tau, s, xl, xu, p, g, Jp, &
                prered)
            if (.not.all(ieee_is_finite(p)) .or. .not.all(ieee_is_finite(g))) exit outer
            xnorm = scaled_norm(p, s)
            xnew = x + p
            call this%apply_limits(xnew)

            ! Update the residual
            call fcn%fcn(xnew, fnew, args)
            fnewnorm = norm2(fnew)
            neval = neval + 1

            ! Compute the actual reduction and the reduction ratio
            actred = 0.5d0 * (fnorm**2 - fnewnorm**2)
            if (prered > 0.0d0 .and. actred >= 0.0d0) then
                rho = actred / prered
            else
                rho = 0.0d0
            end if

            ! Update the trust region radius
            if (rho < 0.25d0) then
                delta = max(0.25d0 * delta, 1.0d-12)
            else if (rho > 0.75d0 .and. abs(xnorm - delta) < 1.0d-12 * delta) then
                delta = min(2.0d0 * delta, delta_max)
            end if

            ! Accept the step?
            accepted = .false.
            trust_step = .false.
            if (rho > eta .and. fnewnorm <= fnorm) then
                ! Accept the trust-region step
                xnorm = scaled_norm(xnew - x, s)
                x = xnew
                fvec = fnew
                fnorm = fnewnorm
                iter = iter + 1
                accepted = .true.
                trust_step = .true.
            else
                ! Try an Armijo backtracking step along p
                dderiv = dot_product(g, p)
                if (dderiv >= 0.0d0) then
                    ! This isn't a descent direction.  Just shrink the trust
                    ! region
                    delta = max(0.5d0 * delta, 1.0d-12)
                else
                    stepscale = this%get_step_scaling_factor()
                    backtrack : do k = 1, ls_max_iter
                        if (neval >= maxeval) exit backtrack
                        xnew = x + stepscale * p
                        call this%apply_limits(xnew)
                        call fcn%fcn(xnew, fnew, args)
                        neval = neval + 1
                        fnewnorm = norm2(fnew)
                        if (fnewnorm <= fnorm + ls_cl * stepscale * dderiv) then
                            ! Accept the line-search step
                            xnorm = scaled_norm(xnew - x, s)
                            x = xnew
                            fvec = fnew
                            fnorm = fnewnorm
                            iter = iter + 1
                            accepted = .true.

                            ! Modestly adjust the trust-region radius
                            delta = max(xnorm, 1.0d-12)
                            exit backtrack
                        end if
                        stepscale = stepscale * ls_beta
                    end do backtrack

                    ! If the line search fails, shrink the trust region
                    if (k > ls_max_iter) then
                        delta = max(0.5d0 * delta, 1.0d-12)
                    end if
                end if
            end if

            if (.not. is_finite_array(x) .or. .not. is_finite_array(fvec)) then
                exit outer
            end if

            ! Stationarity is checked with the Jacobian at the accepted point.
            if (present(ib)) then
                call ib%log_iteration(fnewnorm, xnorm, gnorm)
            end if
            call this%report_iteration(neval - 1, x, fvec, stop_requested, args)
            small_step = accepted .and. xnorm <= xtol
            small_reduction = accepted .and. trust_step .and. &
                abs(actred) <= ftol .and. abs(prered) <= ftol .and. &
                0.5d0 * rho <= 1.0d0
        end do outer

    900     continue
        ! Report out iteration statistics
        if (present(ib)) then
            ib%iter_count = iter
            ib%fcn_count = neval
            ib%jacobian_count = njac
            ib%converge_on_fcn = fcnvrg
            ib%converge_on_chng = xcnvrg
            ib%converge_on_zero_diff = gcnvrg
            ib%stopped_by_monitor = stop_requested .and. .not.converged
        end if

        ! Check for convergence issues
        if (.not.converged) then
            ! The solver failed to converge - signal via NaN.  The
            ! iteration_behavior flags above already denote non-convergence.
            fvec = ieee_value(fvec(1), ieee_quiet_nan)
        end if
    end subroutine

! ******************************************************************************
! HELPER ROUTINES
! ------------------------------------------------------------------------------
    pure function projected_gradient_norm(x, g, xl, xu) result(rst)
        !! Computes the scaled infinity norm of the box-projected gradient.
        real(real64), intent(in), dimension(:) :: x
            !! Feasible solution estimate.
        real(real64), intent(in), dimension(size(x)) :: g
            !! Gradient of one half the squared residual norm.
        real(real64), intent(in), dimension(size(x)) :: xl
            !! Lower variable bounds.
        real(real64), intent(in), dimension(size(x)) :: xu
            !! Upper variable bounds.
        real(real64) :: rst
            !! Maximum projected component divided by max(1, abs(x(i))).

        integer :: i
        real(real64) :: component, big

        rst = 0.0d0
        big = huge(1.0d0)
        do i = 1, size(x)
            ! Bound the gradient by the distance to the relevant bound without
            ! overflowing that distance or subtracting nearly equal iterates.
            component = abs(g(i))
            if (g(i) > 0.0d0) then
                if (x(i) <= xl(i)) then
                    component = 0.0d0
                else if (xl(i) < 0.0d0) then
                    if (x(i) <= big + xl(i)) &
                        component = min(component, x(i) - xl(i))
                else
                    component = min(component, x(i) - xl(i))
                end if
            else if (g(i) < 0.0d0) then
                if (x(i) >= xu(i)) then
                    component = 0.0d0
                else if (xu(i) > 0.0d0) then
                    if (x(i) >= xu(i) - big) &
                        component = min(component, xu(i) - x(i))
                else
                    component = min(component, xu(i) - x(i))
                end if
            end if
            rst = max(rst, component / max(1.0d0, abs(x(i))))
        end do
    end function

! ------------------------------------------------------------------------------
    pure function alpha_box(x, p, xl, xu) result(rst)
        !! Computes the maximum feasible alpha such that:
        !!  xl <= x + alpha * p <= xu.
        real(real64), intent(in), dimension(:) :: x
            !! The N-element array containing the current solution estimate.
        real(real64), intent(in), dimension(:) :: p
            !! The N-element array containing the proposed solution step.
        real(real64), intent(in), dimension(:) :: xl
            !! The N-element array containing the lower bounds.
        real(real64), intent(in), dimension(:) :: xu
            !! The N-element array containing the upper bounds.
        real(real64) :: rst
            !! The largest possible alpha.

        integer :: i, n
        real(real64) :: a

        n = size(x)
        rst = huge(rst)

        do i = 1, n
            if (p(i) > 0.0d0) then
                if (xu(i) < x(i)) then
                    rst = 0.0d0
                    return
                end if
                a = (xu(i) - x(i)) / p(i)
                if (a < rst) rst = a
            else if (p(i) < 0.0d0) then
                if (xl(i) > x(i)) then
                    rst = 0.0d0
                    return
                end if
                a = (xl(i) - x(i)) / p(i)
                if (a < rst) rst = a
            end if
        end do
        if (rst < 0.0d0) rst = 0.0d0
    end function

! ------------------------------------------------------------------------------
    subroutine coleman_li_scaling(x, xl, xu, s)
        !! Computes the Coleman-Li scaling matrix.
        real(real64), intent(in), dimension(:) :: x
            !! The N-element array containing the current solution estimate.
        real(real64), intent(in), dimension(size(x)) :: xl
            !! The N-element array containing the lower bounds.
        real(real64), intent(in), dimension(size(x)) :: xu
            !! The N-element array containing the upper bounds.
        real(real64), intent(out), dimension(size(x)) :: s
            !! The N-element array containing the diagonal of the scaling 
            !! matrix.

        ! Parameters
        real(real64), parameter :: min_scale = 1.0d-8
        real(real64), parameter :: max_scale = 1.0d8

        ! Local Variables
        integer :: i, n
        real(real64) :: di, big

        ! Process
        n = size(x)
        big = huge(1.0d0)

        do i = 1, n
            if (xl(i) > -big .and. xu(i) < big) then
                di = min(x(i) - xl(i), xu(i) - x(i))
            else if (xl(i) > -big) then
                di = x(i) - xl(i)
            else if (xu(i) < big) then
                di = xu(i) - x(i)
            else
                di = 1.0d0
            end if
            di = max(di, min_scale)
            s(i) = 1.0d0 / di
            if (s(i) > max_scale) s(i) = max_scale
        end do
    end subroutine

! ------------------------------------------------------------------------------
    pure function scaled_norm(x, s) result(rst)
        !! Computes a scaled Euclidean norm.
        real(real64), intent(in), dimension(:) :: x
            !! The N-element array.
        real(real64), intent(in), dimension(size(x)) :: s
            !! The N-element scaling array.
        real(real64) :: rst
            !! The result

        rst = norm2(x * s)
    end function

! ------------------------------------------------------------------------------
    pure function is_finite_array(x) result(rst)
        !! Tests to see if the array contains all finite values.
        real(real64), intent(in), dimension(:) :: x
            !! The array to test.
        logical :: rst
            !! Returns true if all values are finite; else, false.

        rst = all(ieee_is_finite(x))
    end function

! ------------------------------------------------------------------------------
    subroutine dogleg(delta, x, f, jac, qr, tau, s, xl, xu, p, g, Jp, prered)
        !! Computes a dog-leg step for Powell's method.
        real(real64), intent(in) :: delta
            !! The trust-region radius.
        real(real64), intent(in), dimension(:) :: x
            !! The N-element array containing the current solution estimate.
        real(real64), intent(in), dimension(:) :: f
            !! The M-element array containing the residuals.
        real(real64), intent(in), dimension(:,:) :: jac
            !! The M-by-N Jacobian matrix.
        real(real64), intent(inout), dimension(:,:) :: qr
            !! The M-by-N matrix output by qr_factor.
        real(real64), intent(in), dimension(:) :: tau
            !! The MIN(M,N)-element array, tau, as output by qr_factor.
        real(real64), intent(in), dimension(:) :: s
            !! The N-element diagonal of the scaling matrix.
        real(real64), intent(in), dimension(:) :: xl
            !! The N-element array containing the lower bounds.
        real(real64), intent(in), dimension(:) :: xu
            !! The N-element array containing the upper bounds.
        real(real64), intent(out), dimension(:) :: p
            !! The updated step size.
        real(real64), intent(inout), dimension(:) :: g
            !! The N-element gradient, projected at active bounds on output.
        real(real64), intent(out), dimension(:) :: Jp
            !! The M-element array resulting from J * p.
        real(real64), intent(out) :: prered
            !! The predicted reduction.

        ! Local Variables
        integer :: m, n, column
        logical :: active_bound
        real(real64) :: alpha, pgnnorm, psdnorm, t, c1, c2, a, b, c, arg
        real(real64), allocatable, dimension(:) :: pgn, psd, u, v, Jg

        ! Initialization
        m = size(jac, 1)
        n = size(jac, 2)
        allocate(pgn(n), psd(n), u(n), v(n), Jg(m))

        active_bound = .false.
        do column = 1, n
            if ((x(column) <= xl(column) .and. g(column) > 0.0d0) .or. &
                (x(column) >= xu(column) .and. g(column) < 0.0d0) .or. &
                xl(column) == xu(column)) then
                g(column) = 0.0d0
                active_bound = .true.
            end if
        end do
        if (active_bound .or. all(g == 0.0d0)) then
            call dgemv('N', m, n, 1.0d0, jac, m, g, 1, 0.0d0, Jg, 1)
            c1 = dot_product(g, g)
            c2 = dot_product(Jg, Jg)
            alpha = 0.0d0
            if (c2 > 0.0d0) alpha = c1 / c2
            pgn = -alpha * g
        else
            u = solve_qr(qr, tau, f)
            pgn = -u
        end if
        pgnnorm = scaled_norm(pgn, s)

        ! Is it enough, or do we need to try a steepest decsent step?
        if (pgnnorm > delta) then
            ! The Gauss-Newton step failed.  Try the steepest descent step
            call dgemv('N', m, n, 1.0d0, jac, m, g, 1, 0.0d0, Jg, 1)
            c1 = dot_product(g, g)
            c2 = dot_product(Jg, Jg)
            if (c2 > 0.0d0 .and. c1 > 0.0d0) then
                alpha = c1 / c2
            else
                alpha = 0.0d0
            end if
            psd = -alpha * g
            psdnorm = scaled_norm(psd, s)
            if (psdnorm >= delta .and. psdnorm > 0.0d0) then
                ! Go ahead and use the steepest descent step
                p = (delta / psdnorm) * psd
            else
                u = pgn - psd
                u = s * u
                v = s * psd
                a = dot_product(u, u)
                b = 2.0d0 * dot_product(u, v)
                c = dot_product(v, v) - delta**2
                if (a <= 0.0d0) then
                    p = psd
                else
                    arg = max(0.0d0, b**2 - 4.0d0 * a * c)
                    if (arg == 0.0d0) then
                        t = -b / (2.0d0 * a)
                    else
                        t = (-b + sqrt(arg)) / (2.0d0 * a)
                        if (t < 0.0d0 .or. t > 1.0d0) then
                            t = (-b - sqrt(arg)) / (2.0d0 * a)
                        end if
                    end if
                    t = max(0.0d0, min(1.0d0, t))
                    p = psd + t * (pgn - psd)
                end if
            end if
        else
            ! Just use the Gauss-Newton step
            p = pgn
        end if

        ! Ensure to respect any limits
        alpha = alpha_box(x, p, xl, xu)
        if (alpha < 1.0d0) then
            p = alpha * p
        end if

        ! Compute the predicted reduction
        call dgemv('N', m, n, 1.0d0, jac, m, p, 1, 0.0d0, Jp, 1)
        c1 = dot_product(g, p)
        c2 = 0.5d0 * dot_product(Jp, Jp)
        prered = -c1 - c2
    end subroutine

! ------------------------------------------------------------------------------
end module
