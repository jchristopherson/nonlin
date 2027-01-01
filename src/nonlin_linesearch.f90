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
! REFERENCES
! - https://scicomp.stackexchange.com/questions/26330/backtracking-armijo-line-search-algorithm
! - https://ctk.math.ncsu.edu/
module nonlin_linesearch
    use, intrinsic :: iso_fortran_env, only : real64
    use nonlin_error_handling
    use nonlin_types
    use nonlin_multi_eqn_mult_var
    use nonlin_multi_var
    use ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    implicit none
    private
    public :: line_search
    public :: limit_search_vector

! ******************************************************************************
! TYPES
! ------------------------------------------------------------------------------
    type line_search
        !! Defines a type capable of performing an inexact, backtracking line
        !! search to find a point as far along the specified direction vector 
        !! that is usable for unconstrained minimization problems.
        !!
        !! See Also:
        !!
        !! - <a href="https://en.wikipedia.org/wiki/Backtracking_line_search"
        !! target="_blank">Wikipedia</a>
        !!
        !! - <a href="https://people.maths.ox.ac.uk/hauser/hauser_lecture2.pdf"
        !! target="_blank">Oxford Lecture Notes</a>
        !!
        !! - <a href="https://reference.wolfram.com/language/tutorial/UnconstrainedOptimizationLineSearchMethods.html"
        !! target="_blank">Wolfram</a>
        !!
        !! - <a href="http://numerical.recipes/" target="_blank">Numerical Recipes</a>
        integer, private :: m_maxEval = 100
            !! The maximum number of function evaluations allowed during a 
            !! single line search.
        real(real64), private :: m_alpha = 1.0d-4
            !! Defines the scaling of the product of the gradient and direction
            !! vectors such that \( f(\vec{x} + \lambda \vec{p}) <= 
            !! f(\vec{x}) + \lambda \alpha \vec{p}^{T} \vec{g} \) where 
            !! \(\vec{p}\) is the search direction vector, \(\vec{g}\) is the 
            !! gradient vector, and \(\lambda\) is the scaling factor.  The 
            !! parameter must exist on the set (0, 1).  A value of 1e-4 is 
            !! typically a good starting point.
        real(real64), private :: m_factor = 0.1d0
            !! Defines a minimum factor X used to determine a minimum value 
            !! \(\lambda\) where \(\lambda\) defines the distance along the 
            !! line search direction assuming a value of one means the full 
            !! length of the direction vector is traversed.  As such, the value 
            !! must exist on the set (0, 1); however, for practical 
            !! considerations, the minimum value should be limited to 0.1 such 
            !! that the value must exist on the set [0.1, 1).
    contains
        procedure, public :: get_max_fcn_evals => ls_get_max_eval
        procedure, public :: set_max_fcn_evals => ls_set_max_eval
        procedure, public :: get_scaling_factor => ls_get_scale
        procedure, public :: set_scaling_factor => ls_set_scale
        procedure, public :: get_distance_factor => ls_get_dist
        procedure, public :: set_distance_factor => ls_set_dist
        procedure, public :: search_newton => ls_search_newton
        procedure, public :: search_directional => ls_search_directional
        generic, public :: search => ls_search_mimo, ls_search_miso

        procedure :: ls_search_mimo
        procedure :: ls_search_miso
    end type

contains
! ******************************************************************************
! LINE_SEARCH MEMBERS
! ------------------------------------------------------------------------------
    pure function ls_get_max_eval(this) result(n)
        !! Gets the maximum number of function evaluations allowed during a
        !! single line search.
        class(line_search), intent(in) :: this
            !! The [[line_search]] object.
        integer :: n
            !! The maximum number of function evaluations.
        n = this%m_maxEval
    end function

! --------------------
    subroutine ls_set_max_eval(this, x)
        !! Sets the maximum number of function evaluations allowed during a
        !! single line search.
        class(line_search), intent(inout) :: this
            !! The [[line_search]] object.
        integer, intent(in) :: x
            !! The maximum number of function evaluations.
        this%m_maxEval = x
    end subroutine

! ------------------------------------------------------------------------------
    pure function ls_get_scale(this) result(x)
        !! Gets the scaling of the product of the gradient and direction
        !! vectors \(\alpha\) such that \( f(\vec{x} + \lambda \vec{p}) \le 
        !! f(\vec{x}) + \lambda \alpha \vec{p}^{T} \vec{g} \), where \(\vec{p}\) 
        !! is the search direction vector, \(\vec{g}\) is the gradient vector, 
        !! and \(\lambda\) is the scaling factor.
        class(line_search), intent(in) :: this
            !! The [[line_search]] object.
        real(real64) :: x
            !! The scaling factor.
        x = this%m_alpha
    end function

! --------------------
    subroutine ls_set_scale(this, x)
        !! Sets the scaling of the product of the gradient and direction
        !! vectors \(\alpha\) such that \( f(\vec{x} + \lambda \vec{p}) \le 
        !! f(\vec{x}) + \lambda \alpha \vec{p}^{T} \vec{g} \), where \(\vec{p}\) 
        !! is the search direction vector, \(\vec{g}\) is the gradient vector, 
        !! and \(\lambda\) is the scaling factor.
        class(line_search), intent(inout) :: this
            !! The [[line_search]] object.
        real(real64), intent(in) :: x
            !! The scaling factor.
        this%m_alpha = x
    end subroutine

! ------------------------------------------------------------------------------
    pure function ls_get_dist(this) result(x)
        !! Gets a distance factor defining the minimum distance along the
        !! search direction vector is practical.
        class(line_search), intent(in) :: this
            !! The [[line_search]] object.
        real(real64) :: x
            !! The distance factor.  A value of 1 indicates the full length
            !! of the vector.
        x = this%m_factor
    end function

! --------------------
    subroutine ls_set_dist(this, x)
        !! Sets a distance factor defining the minimum distance along the
        !! search direction vector is practical.
        class(line_search), intent(inout) :: this
            !! The [[line_search]] object.
        real(real64), intent(in) :: x
            !! The distance factor.  A value of 1 indicates the full length
            !! of the vector.  Notice, this value is restricted to lie in the 
            !! set [0.1, 1.0).
        if (x <= 0.0d0) then
            this%m_factor = 0.1d0
        else if (x >= 1.0d0) then
            this%m_factor = 0.99d0
        else
            this%m_factor = x
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine ls_search_mimo(this, fcn, xold, grad, dir, x, fvec, fold, fx, &
            ib, args)
        !! Utilizes an inexact, backtracking line search to find a point as
        !! far along the specified direction vector that is usable for 
        !! unconstrained minimization problems.
        class(line_search), intent(in) :: this
            !! The [[line_search]] object.
        class(vecfcn_helper), intent(inout) :: fcn
            !! A [[vecfcn_helper]] object containing the system of equations.
        real(real64), intent(in), dimension(:) :: xold
            !! An N-element array defining the initial point, where N is the 
            !! number of variables.
        real(real64), intent(in), dimension(:) :: grad
            !! An N-element array defining the gradient of fcn evaluated at 
            !! xold.
        real(real64), intent(in), dimension(:) :: dir
            !! An N-element array defining the search direction.
        real(real64), intent(out), dimension(:) :: x
            !! An N-element array where the updated solution point will be 
            !! written.
        real(real64), intent(out), dimension(:) :: fvec
            !! An M-element array containing the M equation values evaluated at
            !! x, where M is the number of equations.
        real(real64), intent(in), optional :: fold
            !! An optional input that provides the value resulting from:
            !! \( \frac{1}{2} \vec{f_{old}} \cdot \vec{f_{old}} \).  If not 
            !! provided, fcn is evalauted at xold, and the aforementioned 
            !! relationship is computed. 
        real(real64), intent(out), optional :: fx
            !! The result of the operation: \( \frac{1}{2} \vec{f} \cdot 
            !! \vec{f} \).  If the iteration process does not converge, a
            !! NaN value is returned.  The results given in ib, if supplied,
            !! will also denote failure to converge.
        type(iteration_behavior), optional :: ib
            !! An optional output, that if provided, allows the caller to
            !! obtain iteration performance statistics.
        class(*), intent(in), optional :: args
            !! An optional argument to allow the user to communicate with fcn.

        call ls_search_mimo_core(this, fcn, xold, dir, x, fvec, &
            step_scale = 1.0d0, grad = grad, fold = fold, fx = fx, &
            ib = ib, args = args)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine ls_search_newton(this, fcn, xold, dir, x, fvec, fold, fx, &
            ib, args, step_scale)
        !! Backtracking line search specifically for an exact Newton direction
        !! for F(x) = 0, using the merit function phi(x) = 1/2 F(x)**T F(x).
        !!
        !! The caller must compute an exact Newton step p satisfying
        !! J(xold) p = -F(xold). DIR must be p, or STEP_SCALE * p if the step
        !! has already been uniformly shortened. The initial directional
        !! derivative is then -STEP_SCALE * F(xold)**T F(xold), so neither the
        !! Jacobian nor the gradient is needed by this routine. This identity
        !! is not generally valid for inexact Newton, Newton-Krylov,
        !! quasi-Newton, or otherwise modified directions; use the general
        !! gradient-based search for those cases.
        !!
        !! The exact-step assumption and any supplied FOLD are the caller's
        !! responsibility and are not verified. Check for a root before
        !! calling: a zero merit value has no negative search slope.
        class(line_search), intent(in) :: this
            !! The [[line_search]] object.
        class(vecfcn_helper), intent(inout) :: fcn
            !! The residual function F.
        real(real64), intent(in), dimension(:) :: xold
            !! The N-element point at which the Newton step was computed.
        real(real64), intent(in), dimension(:) :: dir
            !! The N-element Newton step, already scaled by STEP_SCALE if used.
        real(real64), intent(out), dimension(:) :: x
            !! The point returned by the line search.
        real(real64), intent(out), dimension(:) :: fvec
            !! The residual evaluated at the returned point.
        real(real64), intent(in), optional :: fold
            !! The finite, nonnegative merit value at XOLD. If omitted, F is
            !! evaluated there. It must correspond to FCN and ARGS at XOLD.
        real(real64), intent(out), optional :: fx
            !! The merit value at X, or NaN if the search fails.
        type(iteration_behavior), optional :: ib
            !! Optional iteration and function-evaluation statistics.
        class(*), intent(in), optional :: args
            !! Optional arguments forwarded to the residual callback.
        real(real64), intent(in), optional :: step_scale
            !! Uniform scaling already applied to the exact Newton step:
            !! finite and in (0, 1], default 1. This routine does not rescale
            !! DIR. Invalid inputs trigger NL_INVALID_INPUT_ERROR.

        real(real64) :: scale

        scale = 1.0d0
        if (present(step_scale)) scale = step_scale
        if (.not.ieee_is_finite(scale)) error stop NL_INVALID_INPUT_ERROR
        if (scale <= 0.0d0 .or. scale > 1.0d0) error stop NL_INVALID_INPUT_ERROR
        if (.not.all(ieee_is_finite(xold)) .or. &
            .not.all(ieee_is_finite(dir))) error stop NL_INVALID_INPUT_ERROR
        if (present(fold)) then
            if (.not.ieee_is_finite(fold)) error stop NL_INVALID_INPUT_ERROR
            if (fold < 0.0d0) error stop NL_INVALID_INPUT_ERROR
        end if
        call ls_search_mimo_core(this, fcn, xold, dir, x, fvec, &
            fold = fold, fx = fx, ib = ib, args = args, step_scale = scale)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine ls_search_directional(this, fcn, xold, dir, slope, x, fvec, &
            fold, fx, ib, args)
        !! Backtracking for the residual merit function 1/2 F**T F with a
        !! caller-supplied directional derivative. For a direction p, SLOPE
        !! must be F(xold)**T J(xold) p, which need not require the gradient
        !! or the full Jacobian. Unlike [[ls_search_newton]], this also supports
        !! inexact Newton and other directions when their true slope is known.
        !! The caller is responsible for ensuring SLOPE and FOLD correspond to
        !! FCN, XOLD, DIR, and ARGS; their consistency is not checked.
        class(line_search), intent(in) :: this
            !! The [[line_search]] object.
        class(vecfcn_helper), intent(inout) :: fcn
            !! The residual function.
        real(real64), intent(in) :: xold(:), dir(:), slope
            !! Initial point, search direction, and its finite merit slope.
        real(real64), intent(out) :: x(:), fvec(:)
            !! Returned point and residual.
        real(real64), intent(in), optional :: fold
            !! Finite nonnegative merit at XOLD; if omitted, the residual is
            !! evaluated there. Invalid inputs trigger NL_INVALID_INPUT_ERROR.
        real(real64), intent(out), optional :: fx
            !! Returned merit, or NaN if the search fails.
        type(iteration_behavior), optional :: ib
            !! Optional iteration and function-evaluation statistics.
        class(*), intent(in), optional :: args
            !! Optional arguments forwarded to the residual callback.

        if (.not.ieee_is_finite(slope)) error stop NL_INVALID_INPUT_ERROR
        if (.not.all(ieee_is_finite(xold)) .or. &
            .not.all(ieee_is_finite(dir))) error stop NL_INVALID_INPUT_ERROR
        if (all(dir == 0.0d0) .and. slope < 0.0d0) error stop NL_INVALID_INPUT_ERROR
        if (present(fold)) then
            if (.not.ieee_is_finite(fold)) error stop NL_INVALID_INPUT_ERROR
            if (fold < 0.0d0) error stop NL_INVALID_INPUT_ERROR
        end if
        call ls_search_mimo_core(this, fcn, xold, dir, x, fvec, &
            step_scale = 1.0d0, slope_value = slope, fold = fold, fx = fx, &
            ib = ib, args = args)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine ls_search_mimo_core(this, fcn, xold, dir, x, fvec, step_scale, &
            grad, fold, fx, ib, args, slope_value)
        class(line_search), intent(in) :: this
        class(vecfcn_helper), intent(inout) :: fcn
        real(real64), intent(in) :: xold(:), dir(:)
        real(real64), intent(out) :: x(:), fvec(:)
        real(real64), intent(in) :: step_scale
        real(real64), intent(in), optional :: grad(:), fold, slope_value
        real(real64), intent(out), optional :: fx
        type(iteration_behavior), optional :: ib
        class(*), intent(in), optional :: args

        ! Parameters
        real(real64), parameter :: zero = 0.0d0
        real(real64), parameter :: p5 = 0.5d0
        real(real64), parameter :: one = 1.0d0
        real(real64), parameter :: two = 2.0d0
        real(real64), parameter :: three = 3.0d0

        ! Local Variables
        logical :: xcnvrg, fcnvrg, failed
        integer :: i, m, n, neval, niter, flag, maxeval
        real(real64) :: alam, alam1, alamin, f1, slope, temp, test, tmplam, &
            alpha, tolx, lambdamin, f, fo

        ! Initialization
        xcnvrg = .false.
        fcnvrg = .false.
        failed = .false.
        neval = 0
        niter = 0
        m = fcn%get_equation_count()
        n = fcn%get_variable_count()
        tolx = two * epsilon(tolx)
        alpha = this%m_alpha
        lambdamin = this%m_factor
        maxeval = this%m_maxEval
        if (present(fx)) fx = zero
        if (present(ib)) then
            ib%iter_count = niter
            ib%fcn_count = neval
            ib%converge_on_fcn = fcnvrg
            ib%converge_on_chng = xcnvrg
            ib%converge_on_zero_diff = .false.
        end if

        ! Input Checking
        if (.not.fcn%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (maxeval < 1) error stop NL_INVALID_INPUT_ERROR
        flag = 0
        if (size(xold) /= n) then
            flag = 3
        end if
        if (flag == 0 .and. present(grad)) then
            if (size(grad) /= n) flag = 4
        end if
        if (flag == 0) then
            if (size(dir) /= n) then
                flag = 5
            else if (size(x) /= n) then
                flag = 6
            else if (size(fvec) /= m) then
                flag = 7
            end if
        end if
        if (flag /= 0) error stop flag

        ! Compute 1/2 F * F (* = dot product) if not provided
        if (present(fold)) then
            fo = fold
        else
            ! Evaluate the function, and compute the dot product
            call fcn%fcn(xold, fvec, args)
            fo = p5 * dot_product(fvec, fvec)
            neval = neval + 1
        end if

        ! Compute the slope parameter
        if (present(slope_value)) then
            if (.not.ieee_is_finite(fo)) error stop NL_INVALID_OPERATION_ERROR
            slope = slope_value
        else if (present(grad)) then
            slope = dot_product(grad, dir)
        else
            if (.not.ieee_is_finite(fo)) error stop NL_INVALID_OPERATION_ERROR
            if (all(dir == zero) .and. fo > zero) error stop NL_INVALID_INPUT_ERROR
            slope = -two * (step_scale * fo)
            if (.not.ieee_is_finite(slope)) error stop NL_INVALID_OPERATION_ERROR
        end if
        if (slope >= zero) then
            ! ERROR: The slope should not be pointing uphill - invalid
            ! direction.  Return the unchanged point so x and fvec are
            ! well-defined for the caller.
            x = xold
            if (present(fold)) then
                call fcn%fcn(x, fvec, args)
                neval = neval + 1
            end if
            if (present(fx)) fx = ieee_value(fx, ieee_quiet_nan)
            if (present(ib)) ib%fcn_count = neval
            return
        end if
        if (neval >= maxeval) then
            x = xold
            if (present(fx)) fx = ieee_value(fx, ieee_quiet_nan)
            if (present(ib)) ib%fcn_count = neval
            return
        end if

        ! Compute the minimum lambda value (length along the search direction)
        test = zero
        do i = 1, n
            temp = abs(dir(i)) / max(abs(xold(i)), one)
            if (temp > test) test = temp
        end do
        alamin = tolx / test
        alam = one

        ! Iteration Loop
        flag = 0 ! Used to check for convergence errors
        do
            ! Step along the specified direction by the amount ALAM
            x = xold + alam * dir
            call fcn%fcn(x, fvec, args)
            f = p5 * dot_product(fvec, fvec)
            neval = neval + 1
            niter = niter + 1
            if (.not.ieee_is_finite(f) .or. .not.all(ieee_is_finite(fvec))) then
                flag = 1
                exit
            end if

            ! Check the step
            if (alam < alamin) then
                ! Either the solution has converged due to negligible change in
                ! the root values, or the line search may have fully
                ! backtracked.  In the event the solution fully backtracked,
                ! we'll issue a warning to inform the user of the potential
                ! issue.
                if (norm2(x - xold) == zero) then
                    ! The line search fully backtracked
                    failed = .true.
                end if
                if (neval >= maxeval) then
                    flag = 1
                    exit
                end if
                x = xold
                call fcn%fcn(x, fvec, args)
                f = p5 * dot_product(fvec, fvec)
                neval = neval + 1
                xcnvrg = .true.
                exit
            else if (f <= fo + alpha * alam * slope) then
                ! The function has converged
                fcnvrg = .true.
                exit
            else
                ! Convergence has not yet occurred, continue backtracking
                tmplam = min_backtrack_search(niter, fo, f, f1, alam, &
                    alam1, slope)
            end if

            ! Set up parameters for the cubic model as we've already been
            ! through once with the quadratic model without success.
            alam1 = alam
            f1 = f
            alam = max(tmplam, lambdamin * alam)

            ! Ensure we haven't performed too many function evaluations
            if (neval >= maxeval) then
                ! ERROR: Too many function evaluations
                flag = 1
                exit
            end if
        end do
        if (present(fx)) fx = f

        ! Report out iteration statistics
        if (present(ib)) then
            ib%iter_count = niter
            ib%fcn_count = neval
            ib%converge_on_fcn = fcnvrg
            ib%converge_on_chng = xcnvrg
            ib%converge_on_zero_diff = .false.
        end if

        ! Check for convergence issues
        if (flag /= 0) failed = .true.
        if (failed .and. present(fx)) fx = ieee_value(fx, ieee_quiet_nan)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine ls_search_miso(this, fcn, xold, grad, dir, x, fold, fx, &
            ib, args)
        !! Utilizes an inexact, backtracking line search to find a point as far 
        !! along the specified direction vector that is usable for unconstrained
        !! minimization problems.  Trial points where the function is not
        !! finite are rejected, and the step is shortened, allowing objective
        !! functions to return Inf or NaN outside of their domain.  A direction
        !! without a negative slope, including a NaN slope, yields x = xold and
        !! a NaN fx.
        class(line_search), intent(in) :: this
            !! The [[line_search]] object.
        class(fcnnvar_helper), intent(inout) :: fcn
            !! A [[fcnnvar_helper]] object containing the system of equations.
        real(real64), intent(in), dimension(:) :: xold
            !! An N-element array defining the initial point, where N is the 
            !! number of variables.
        real(real64), intent(in), dimension(:) :: grad
            !! An N-element array defining the gradient of fcn evaluated at 
            !! xold.
        real(real64), intent(in), dimension(:) :: dir
            !! An N-element array defining the search direction.
        real(real64), intent(out), dimension(:) :: x
            !! An N-element array where the updated solution point will be 
            !! written.
        real(real64), intent(in), optional :: fold
            !! An optional input that provides the function value at xold.  If 
            !! not provided, fcn is evalauted at xold.
        real(real64), intent(out), optional :: fx
            !! The value of the function as evaluated at x. If the iteration 
            !! process does not converge, a NaN value is returned.  The results 
            !! given in ib, if supplied, will also denote failure to converge.
        type(iteration_behavior), optional :: ib
            !! An optional output, that if provided, allows the caller to
            !! obtain iteration performance statistics.
        class(*), intent(in), optional :: args
            !! An optional argument to allow the user to communicate with fcn.

        ! Parameters
        real(real64), parameter :: zero = 0.0d0
        real(real64), parameter :: p5 = 0.5d0
        real(real64), parameter :: one = 1.0d0
        real(real64), parameter :: two = 2.0d0
        real(real64), parameter :: three = 3.0d0

        ! Local Variables
        logical :: xcnvrg, fcnvrg, failed
        integer :: i, n, neval, niter, nmodel, flag, maxeval
        real(real64) :: alam, alam1, alamin, f1, slope, temp, test, tmplam, &
            alpha, tolx, lambdamin, f, fo

        ! Initialization
        xcnvrg = .false.
        fcnvrg = .false.
        failed = .false.
        neval = 0
        niter = 0
        n = fcn%get_variable_count()
        tolx = two * epsilon(tolx)
        alpha = this%m_alpha
        lambdamin = this%m_factor
        maxeval = this%m_maxEval
        if (present(fx)) fx = zero
        if (present(ib)) then
            ib%iter_count = niter
            ib%fcn_count = neval
            ib%converge_on_fcn = fcnvrg
            ib%converge_on_chng = xcnvrg
            ib%converge_on_zero_diff = .false.
        end if

        ! Input Checking
        if (.not.fcn%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (maxeval < 1) error stop NL_INVALID_INPUT_ERROR
        flag = 0
        if (size(xold) /= n) then
            flag = 3
        else if (size(grad) /= n) then
            flag = 4
        else if (size(dir) /= n) then
            flag = 5
        else if (size(x) /= n) then
            flag = 6
        end if
        if (flag /= 0) error stop flag

        ! Establish the "old" function value
        if (present(fold)) then
            fo = fold
        else
            ! Evaluate the function
            fo = fcn%fcn(xold, args)
            neval = neval + 1
        end if

        ! Compute the slope parameter
        slope = dot_product(grad, dir)
        if (.not.(slope < zero)) then
            ! ERROR: The slope should not be pointing uphill or be NaN -
            ! invalid direction.  Return the unchanged point so x is
            ! well-defined for the caller.
            x = xold
            if (present(fx)) fx = ieee_value(fx, ieee_quiet_nan)
            if (present(ib)) ib%fcn_count = neval
            return
        end if
        if (neval >= maxeval) then
            x = xold
            if (present(fx)) fx = ieee_value(fx, ieee_quiet_nan)
            if (present(ib)) ib%fcn_count = neval
            return
        end if

        ! Compute the minimum lambda value (length along the search direction)
        test = zero
        do i = 1, n
            temp = abs(dir(i)) / max(abs(xold(i)), one)
            if (temp > test) test = temp
        end do
        alamin = tolx / test
        alam = one
        nmodel = 0

        ! Iteration Loop
        flag = 0 ! Used to check for convergence errors
        do
            ! Step along the specified direction by the amount ALAM
            x = xold + alam * dir
            f = fcn%fcn(x, args)
            neval = neval + 1
            niter = niter + 1

            ! Check the step
            if (alam < alamin) then
                ! Either the solution has converged due to negligible change in
                ! the root values, or the line search may have fully
                ! backtracked.  In the event the solution fully backtracked,
                ! we'll issue a warning to inform the user of the potential
                ! issue.
                if (norm2(x - xold) == zero) then
                    ! The line search fully backtracked
                    failed = .true.
                end if
                x = xold
                f = fo
                xcnvrg = .true.
                exit
            else if (.not.ieee_is_finite(f)) then
                ! The trial left the domain of the function.  Backtrack, and
                ! exclude this point from the interpolation models.
                nmodel = 0
                alam = lambdamin * alam
            else if (f <= fo + alpha * alam * slope) then
                ! The function has converged
                fcnvrg = .true.
                exit
            else
                ! Convergence has not yet occurred, continue backtracking.
                ! Set up parameters for the cubic model as we've already been
                ! through once with the quadratic model without success.
                nmodel = nmodel + 1
                tmplam = min_backtrack_search(nmodel, fo, f, f1, alam, &
                    alam1, slope)
                alam1 = alam
                f1 = f
                alam = max(tmplam, lambdamin * alam)
            end if

            ! Ensure we haven't performed too many function evaluations
            if (neval >= maxeval) then
                ! ERROR: Too many function evaluations
                flag = 1
                exit
            end if
        end do
        if (present(fx)) fx = f

        ! Report out iteration statistics
        if (present(ib)) then
            ib%iter_count = niter
            ib%fcn_count = neval
            ib%converge_on_fcn = fcnvrg
            ib%converge_on_chng = xcnvrg
            ib%converge_on_zero_diff = .false.
        end if

        ! Check for convergence issues
        if (flag /= 0) failed = .true.
        if (failed .and. present(fx)) fx = ieee_value(fx, ieee_quiet_nan)
    end subroutine

! ------------------------------------------------------------------------------
    pure function min_backtrack_search(mode, f0, f, f1, alam, alam1, &
            slope) result(lam)
        !! Minimizes either the quadratic or cubic representation for a
        !! backtracking-type line search.
        integer, intent(in) :: mode
            !! Set to 1 to apply the quadratic model; else, any other value
            !! will apply the cubic model.
        real(real64), intent(in) :: f0
            !! The previous function value.
        real(real64), intent(in) :: f
            !! The current function value.
        real(real64), intent(in) :: f1
            !! The predicted function value.
        real(real64), intent(in) :: alam
            !! The step length scaling factor at f.
        real(real64), intent(in) :: alam1
            !! The step length scaling factor at f1.
        real(real64), intent(in) :: slope
            !! The slope of the direction vector.
        real(real64) :: lam
            !! The new step length scaling factor.

        ! Parameters
        real(real64), parameter :: zero = 0.0d0
        real(real64), parameter :: p5 = 0.5d0
        real(real64), parameter :: two = 2.0d0
        real(real64), parameter :: three = 3.0d0

        ! Local Variables
        real(real64) :: rhs1, rhs2, a, b, disc

        ! Process
        if (mode == 1) then
            ! Use a quadratic function approximation
            lam = -slope / (two * (f - f0 - slope))
        else
            ! Use a cubic function
            rhs1 = f - f0 - alam * slope
            rhs2 = f1 - f0 - alam1 * slope
            a = (rhs1 / alam**2 - rhs2 / alam1**2) / (alam - alam1)
            b = (-alam1 * rhs1 / alam**2 + alam * rhs2 / alam1**2) / &
                (alam - alam1)
            if (a == zero) then
                lam = -slope / (two * b)
            else
                disc = b**2 - three * a * slope
                if (disc < zero) then
                    lam = p5 * alam
                else if (b <= zero) then
                    lam = (-b + sqrt(disc)) / (three * a)
                else
                    lam = -slope / (b + sqrt(disc))
                end if
            end if
            if (lam > p5 * alam) lam = p5 * alam
        end if
    end function

! ------------------------------------------------------------------------------
    subroutine limit_search_vector(x, lim)
        !! Provides a means of scaling the length of the search direction
        !! vector.
        real(real64), intent(inout), dimension(:) :: x
            !! On input, the search direction vector.  On output, the search 
            !! direction vector limited in length to that specified by lim.
            !!  If the vector is originally shorter than the limit length, no 
            !! change is made.
        real(real64), intent(in) :: lim
            !! The length limit value.

        ! Local Variables
        real(real64) :: mag

        ! Process
        mag = norm2(x)
        if (mag == 0.0d0) return
        if (mag > lim) x = (lim / mag) * x
    end subroutine

! ------------------------------------------------------------------------------
end module
