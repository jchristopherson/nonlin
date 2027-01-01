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
! nonlin_optimize.f90

! REF:
! http://ab-initio.mit.edu/wiki/index.php/NLopt_Algorithms#Nelder-Mead_Simplex
! http://ab-initio.mit.edu/wiki/index.php/NLopt_Algorithms
! https://scicomp.stackexchange.com/questions/14787/fortran-library-for-minimization-or-maximization-of-functions-optimization-prob
! http://ab-initio.mit.edu/wiki/index.php/NLopt

module nonlin_optimize
    use iso_fortran_env
    use ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use nonlin_linesearch
    use nonlin_error_handling
    use nonlin_multi_var
    use nonlin_types
    use lapack
    use linalg, only : rank1_update, cholesky_rank1_update, &
        cholesky_rank1_downdate, solve_cholesky
    use linalg_errors, only : LA_MATRIX_FORMAT_ERROR
    implicit none
    private
    public :: nelder_mead
    public :: line_search_optimizer
    public :: bfgs
    
    type, extends(equation_optimizer) :: nelder_mead
        !! Defines a direct-search optimizer based on Nelder and Mead's simplex
        !! method.  The algorithm maintains a simplex of $n+1$ vertices and
        !! updates it by reflection, expansion, contraction, and shrinking
        !! steps to reduce the objective value \(f(x)\).
        real(real64), private, allocatable, dimension(:,:) :: m_simplex
            !! The simplex vertices.
        real(real64), private :: m_initSize = 1.0d0
            !! A scaling parameter used to define the size of the simplex in 
            !! each coordinate direction.
    contains
        procedure, public :: solve => nm_solve
        procedure, public :: get_simplex => nm_get_simplex
        procedure, public :: set_simplex => nm_set_simplex
        procedure, public :: get_initial_size => nm_get_size
        procedure, public :: set_initial_size => nm_set_size
        procedure, private :: extrapolate => nm_extrapolate
    end type

    type, abstract, extends(equation_optimizer) :: line_search_optimizer
        !! A base class for optimizers that improve a trial step with a line
        !! search.  The search direction \(p_k\) is combined with a step length
        !! \(\alpha_k\) through
        !! $$ x_{k+1} = x_k + \alpha_k p_k $$
        !! and the accepted step satisfies a sufficient decrease condition.
        class(line_search), private, allocatable :: m_lineSearch
            !! The line search object.
        logical, private :: m_useLineSearch = .true.
            !! Set to true if a line search should be used regardless of the 
            !! status of m_lineSearch
        real(real64), private :: m_xtol = 1.0d-12
            !! The convergence criteria on change in variable.
    contains
        procedure, public :: get_line_search => lso_get_line_search
        procedure, public :: set_line_search => lso_set_line_search
        procedure, public :: set_default_line_search => lso_set_default
        procedure, public :: is_line_search_defined => &
            lso_is_line_search_defined
        procedure, public :: get_use_line_search => lso_get_use_search
        procedure, public :: set_use_line_search => lso_set_use_search
        procedure, public :: get_var_tolerance => lso_get_var_tol
        procedure, public :: set_var_tolerance => lso_set_var_tol
    end type

    type, extends(line_search_optimizer) :: bfgs
        !! Defines a Broyden–Fletcher–Goldfarb–Shanno (BFGS) optimizer for
        !! minimization of smooth functions of multiple variables.  The method
        !! maintains an upper-triangular factor \(R\) of a Hessian
        !! approximation \(B = R^T R\) and uses the update
        !! $$ B_{k+1} = B_k + \frac{y_k y_k^T}{y_k^T s_k} - \frac{B_k s_k s_k^T B_k}{s_k^T B_k s_k} $$
        !! with \(s_k = x_{k+1}-x_k\) and \(y_k = \nabla f(x_{k+1})-\nabla f(x_k)\). 
        !! Rank-update steps evaluate \(B s\) using triangular products
        !! without forming \(B\).  The first step establishes the scaled
        !! identity \(B = (y^T y / y^T s) I\), and any step for which
        !! \(y^T s \le \sqrt{\epsilon} \lVert y \rVert \lVert s \rVert\)
        !! leaves \(B\) unchanged, which keeps \(B\) positive definite
        !! independently of the scaling of the problem.
        !!
        !! See Also:
        !!
        !! - <a href="https://en.wikipedia.org/wiki/Broyden-Fletcher-Goldfarb-Shanno_algorithm"
        !! target="_blank">Wikipedia - BFGS Methods</a>
        !!
        !! - <a href="https://en.wikipedia.org/wiki/Quasi-Newton_method"
        !! target="_blank">Wikipedia - Quasi-Newton Methods</a>
        !!
        !! - <a href="https://www.cs.ubc.ca/~schmidtm/Software/minFunc.html"
        !! target="_blank">minFunc</a>
    contains
        procedure, public :: solve => bfgs_solve
    end type

    interface
        subroutine DTRMV(uplo, trans, diag, n, a, lda, x, incx)
            use iso_fortran_env, only : real64
            character, intent(in) :: uplo, trans, diag
            integer, intent(in) :: n, lda, incx
            real(real64), intent(in) :: a(lda,*)
            real(real64), intent(inout) :: x(*)
        end subroutine
    end interface

contains
! ******************************************************************************
! NELDER_MEAD
! ------------------------------------------------------------------------------
    subroutine nm_solve(this, fcn, x, fout, ib, args)
        !! Utilizes the Nelder-Mead simplex method for finding a minimum
        !! value of the specified function.
        !!
        !! The implementation of the Nelder-Mead algorithm presented here is a
        !! slight modification of the original work of Nelder and Mead.  The
        !! Numerical Recipes implementation is also quite similar.  In fact, the
        !! Numerical Recipes section relating to reflection, contraction, etc.
        !! is leveraged for this implemetation.
        !!
        !! See Also:
        !!
        !! - Nelder, John A.; R. Mead (1965). "A simplex method for function
        !!      minimization". Computer Journal. 7: 308–313.
        !!
        !! - <a href="http://www.webpages.uidaho.edu/~fuchang/res/ANMS.pdf" 
        !! target="_blank">Gao, Fuchang, Han, Lixing (2010). "Implementing the
        !! Nelder-Mead simplex algorithm with adaptive parameters."</a>
        !!
        !! - <a href="https://en.wikipedia.org/wiki/Nelder–Mead_method" 
        !! target="_blank">Wikipedia</a>
        !!
        !! - <a href="http://numerical.recipes/ target="_blank">Numerical Recipes</a>
        class(nelder_mead), intent(inout) :: this
            !! The [[nelder_mead]] object.
        class(fcnnvar_helper), intent(inout) :: fcn
            !! The [[fcnnvar_helper]] object containing the equation to 
            !! optimize.
        real(real64), intent(inout), dimension(:) :: x
            !! On input, the initial guess at the optimal point.  On output, 
            !! the updated optimal point estimate.
        real(real64), intent(out), optional :: fout
            !! An optional output, that if provided, returns the value of the 
            !! function at x.  If the iteration process does not converge,
            !! a NaN value is returned, and, if supplied, ib will indicate
            !! a failure to converge.
        type(iteration_behavior), optional :: ib
            !! An optional output, that if provided, allows the caller to 
            !! obtain iteration performance statistics.
        class(*), intent(in), optional :: args
            !! An optional argument to allow the user to communicate with fcn.

        ! Parameters
        real(real64), parameter :: zero = 0.0d0
        real(real64), parameter :: negone = -1.0d0
        real(real64), parameter :: half = 0.5d0
        real(real64), parameter :: two = 2.0d0

        ! Local Variables
        logical :: buildSimplex, fcnvrg
        integer :: i, ihi, ilo, ihi2, ndim, npts, flag, neval, iter, &
            maxeval
        real(real64) :: ftol, rtol, ftry, fsave, fval, swp, nan
        real(real64), allocatable, dimension(:) :: f, pcent, pmin, work

        ! Initialization
        ndim = fcn%get_variable_count()
        npts = ndim + 1
        buildSimplex = .true.
        maxeval = this%get_max_fcn_evals()
        ftol = this%get_tolerance()
        iter = 0
        neval = 0
        fcnvrg = .false.
        nan = ieee_value(0.0_real64, ieee_quiet_nan)
        if (present(ib)) then
            call ib%initialize(maxeval)
        end if

        ! Input Check
        if (.not.fcn%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (size(x) /= ndim) error stop NL_INVALID_INPUT_ERROR
        if (maxeval < 1) error stop NL_INVALID_INPUT_ERROR

        ! Ensure that if an initial simplex was defined, that it is
        ! appropriately sized.  If not, simply create a new simplex of the
        ! appropriate size.
        if (allocated(this%m_simplex)) then
            ! This matrix must be NDIM-by-NPTS
            if (size(this%m_simplex, 1) /= ndim .or. &
                size(this%m_simplex, 2) /= npts) then
                    deallocate(this%m_simplex)
                buildSimplex = .true.
            else
                ! The simplex is appropriately sized
                buildSimplex = .false.
            end if
        end if

        ! Local Memory Allocation
        allocate( &
            f(npts), &
            pcent(ndim), &
            pmin(ndim), &
            work(ndim) &
        )
        if (buildSimplex) allocate(this%m_simplex(ndim, npts))

        ! Define the initial simplex, if needed
        if (buildSimplex) then
            this%m_simplex(:,1) = x
            do i = 2, npts
                this%m_simplex(:,i) = x
            end do
            do i = 1, ndim
                this%m_simplex(i,i+1) = this%m_simplex(i,i+1) + this%m_initSize
            end do
        end if

        ! Evaluate the function at each vertex of the simplex
        flag = 0
        fval = nan
        do i = 1, npts
            if (neval >= maxeval) then
                flag = 1
                if (neval > 0) then
                    ilo = minloc(f(1:neval), dim = 1)
                    x = this%m_simplex(:,ilo)
                end if
                go to 900
            end if
            f(i) = fcn%fcn(this%m_simplex(:,i), args)
            neval = neval + 1
        end do
        fval = f(1)

        do i = 1, ndim
            pcent(i) = sum(this%m_simplex(i,:))
        end do

        ! Main Loop
        main_loop : do
            ! Update the iteration counter
            iter = iter + 1

            ! Determine the characteristics of each vertex
            ilo = 1
            if (f(1) > f(2)) then
                ihi = 1
                ihi2 = 2
            else
                ihi = 2
                ihi2 = 1
            end if
            do i = 1, npts
                if (f(i) <= f(ilo)) ilo = i
                if (f(i) > f(ihi)) then
                    ihi2 = ihi
                    ihi = i
                else if (f(i) > f(ihi2)) then
                    if (i /= ihi) ihi2 = i
                end if
            end do

            ! Check for convergence.  Nelder and Mead recommend using the
            ! following convergence test: sqrt(sum(f - favg)**2 / n); however,
            ! it seems that a sufficient check may be made using only the
            ! extreme function values of the simplex (highest and lowest valued
            ! points).
            rtol = abs(f(ihi) - f(ilo))
            if (present(ib)) then
                call ib%log_iteration(rtol, nan, nan)
            end if
            if (rtol < ftol) then
                swp = f(1)
                f(1) = f(ilo)
                f(ilo) = swp
                do i = 1, ndim
                    swp = this%m_simplex(i,1)
                    this%m_simplex(i,1) = this%m_simplex(i,ilo)
                    this%m_simplex(i,ilo) = swp
                    x(i) = this%m_simplex(i,1)
                end do
                fval = f(1)
                fcnvrg = .true.
                exit
            end if
            if (neval >= maxeval) then
                flag = 1
                exit
            end if

            ! Start of a new iteration by reflecting the simplex at its largest
            ! point.
            ftry = this%extrapolate(fcn, f, pcent, ihi, negone, neval, work, &
                args = args)
            if (ftry <= f(ilo)) then
                ! The result of the reflection is better than the current
                ! best point.  As a result, try a factor of 2 in the reflected
                ! direction.  Again, the highest point is of interest.
                if (neval >= maxeval) then
                    flag = 1
                    exit main_loop
                end if
                ftry = this%extrapolate(fcn, f, pcent, ihi, two, neval, work, &
                    args = args)
            else if (ftry >= f(ihi2)) then
                ! The reflected point is worse than the second highest, so look
                ! for an intermediate lower point (contract the simplex)
                fsave = f(ihi)
                if (neval >= maxeval) then
                    flag = 1
                    exit main_loop
                end if
                ftry = this%extrapolate(fcn, f, pcent, ihi, half, neval, work, &
                    args = args)
                if (ftry >= fsave) then
                    ! Cannot improve on the high point.  Try to contract around
                    ! the low point.
                    do i = 1, npts
                        if (i /= ilo) then
                            if (neval >= maxeval) then
                                flag = 1
                                exit main_loop
                            end if
                            pcent = half * (this%m_simplex(:,i) + &
                                this%m_simplex(:,ilo))
                            this%m_simplex(:,i) = pcent
                            f(i) = fcn%fcn(pcent, args)
                            neval = neval + 1
                        end if
                    end do
                    do i = 1, ndim
                        pcent(i) = sum(this%m_simplex(i,:))
                    end do
                end if
            end if

            ! Print iteration status
            if (this%get_print_status()) then
                print *, ""
                print "(A, I0)", "Iteration: ", iter
                print "(A, I0)", "Function Evaluations: ", neval
                print "(A, E10.3)", "Function Value: ", fval
                print "(A, E10.3)", "Convergence Parameter: ", rtol
            end if

        end do main_loop

    900 continue
        ! Report out iteration statistics
        if (present(ib)) then
            ib%iter_count = iter
            ib%fcn_count = neval
            ib%jacobian_count = 0
            ib%gradient_count = 0
            ib%converge_on_fcn = fcnvrg
            ib%converge_on_chng = .false.
            ib%converge_on_zero_diff = .false.
        end if

        ! Get the function value at the computed minimum
        if (present(fout)) fout = fval

        ! Check for convergence issues
        if (flag /= 0) then
            ! The solver failed to converge - signal via NaN.  The
            ! iteration_behavior flags above already denote non-convergence.
            if (present(fout)) fout = ieee_value(fout, ieee_quiet_nan)
        end if
    end subroutine

! ------------------------------------------------------------------------------
    function nm_extrapolate(this, fcn, y, pcent, ihi, fac, neval, &
            work, args) result(ytry)
        !! Extrapolates by the specified factor through the simplex across
        !! from the largest point.  If the extrapolation results in a better
        !! estimate, the current high point is replaced with the new estimate.
        class(nelder_mead), intent(inout) :: this
            !! The [[nelder_mead]] object.
        class(fcnnvar_helper), intent(inout) :: fcn
            !! The function to evaluate.
        real(real64), intent(inout), dimension(:) :: y
            !! An array containing the function values at each vertex.
        real(real64), intent(inout), dimension(:) :: pcent
            !! An array containing the centroid of vertex position information.
        integer, intent(in) :: ihi
            !! The index of the largest magnitude vertex.
        real(real64), intent(in) :: fac
            !! A scaling factor.
        integer, intent(inout) :: neval
            !! The number of function evaluations.
        real(real64), intent(out), dimension(:) :: work
            !! An N-element workspace array where N is the number of dimensions
            !! of the problem.
        class(*), intent(in), optional :: args
            !! An optional argument to allow the user to communicate with
            !! the routine.
        real(real64) :: ytry
            !! The new function estimate.

        ! Parameters
        real(real64), parameter :: one = 1.0d0

        ! Local Variables
        integer :: i, ndim
        real(real64) :: fac1, fac2

        ! Initialization
        ndim = size(this%m_simplex, 1)

         ! Define a trial point
         fac1 = (one - fac) / ndim
         fac2 = fac1 - fac
         do i = 1, ndim
            work(i) = pcent(i) * fac1 - this%m_simplex(i,ihi) * fac2
         end do

         ! Evaluate the function at the trial point, and then replace if the
         ! trial provides an improvement
         ytry = fcn%fcn(work, args)
         neval = neval + 1
         if (ytry < y(ihi)) then
            y(ihi) = ytry
            do i = 1, ndim
                pcent(i) = pcent(i) + work(i) - this%m_simplex(i,ihi)
                this%m_simplex(i,ihi) = work(i)
            end do
         end if
    end function

! ------------------------------------------------------------------------------
    pure function nm_get_simplex(this) result(p)
        !! Gets an N-by-(N+1) matrix containing the current simplex.
        class(nelder_mead), intent(in) :: this
            !! The [[nelder_mead]] object.
        real(real64), allocatable, dimension(:,:) :: p
            !! The N-by-(N+1) matrix containing the simplex.  Each vertex of 
            !! the simplex is stored as its own column of this matrix.
        integer :: m, n
        if (allocated(this%m_simplex)) then
            m = size(this%m_simplex, 1)
            n = size(this%m_simplex, 2)
            allocate(p(m,n))
            p = this%m_simplex
        end if
    end function

! --------------------
    subroutine nm_set_simplex(this, x)
        !! Sets an N-by-(N+1) matrix as the current simplex.  Notice, if
        !! this matrix is different in size from the problem dimensionallity,
        !! the Nelder-Mead routine will replace it with an appropriately sized
        !! matrix.
        class(nelder_mead), intent(inout) :: this
            !! The [[nelder_mead]] object.
        real(real64), dimension(:,:) :: x
            !! The simplex matrix.  Each column of the matrix must contain the
            !! coordinates of each vertex of the simplex.
        integer :: m, n
        m = size(x, 1)
        n = size(x, 2)
        if (allocated(this%m_simplex)) then
            if (size(this%m_simplex, 1) /= m .or. &
                size(this%m_simplex, 2) /= n) then
                deallocate(this%m_simplex)
                allocate(this%m_simplex(m, n))
            end if
        else
            allocate(this%m_simplex(m, n))
        end if
        this%m_simplex = x
    end subroutine

! ------------------------------------------------------------------------------
    pure function nm_get_size(this) result(x)
        !! Gets the size of the initial simplex that will be utilized by
        !! the Nelder-Mead algorithm in the event that the user does not supply
        !! a simplex geometry, or if the user supplies an invalid simplex
        !! geometry.
        class(nelder_mead), intent(in) :: this
            !! The [[nelder_mead]] object.
        real(real64) :: x
            !! The size of the simplex (length of an edge).
        x = this%m_initSize
    end function

! --------------------
    subroutine nm_set_size(this, x)
        !! Sets the size of the initial simplex that will be utilized by
        !! the Nelder-Mead algorithm in the event that the user does not supply
        !! a simplex geometry, or if the user supplies an invalid simplex
        !! geometry.
        class(nelder_mead), intent(inout) :: this
            !! The [[nelder_mead]] object.
        real(real64), intent(in) :: x
            !! The size of the simplex (length of an edge).
        this%m_initSize = x
    end subroutine

! ******************************************************************************
! LINE_SEARCH_OPTIMIZER
! ------------------------------------------------------------------------------
    subroutine lso_get_line_search(this, ls)
        !! Gets the line search module.
        class(line_search_optimizer), intent(in) :: this
            !! The [[line_search_optimizer]] object.
        class(line_search), intent(out), allocatable :: ls
            !! The [[line_search]] object.
        if (allocated(this%m_lineSearch)) &
            allocate(ls, source = this%m_lineSearch)
    end subroutine

! ----------------------
    subroutine lso_set_line_search(this, ls)
        !! Sets the line search module.
        class(line_search_optimizer), intent(inout) :: this
            !! The [[line_search_optimizer]] object.
        class(line_search), intent(in) :: ls
            !! The [[line_search]] object.
        if (allocated(this%m_lineSearch)) deallocate(this%m_lineSearch)
        allocate(this%m_lineSearch, source = ls)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine lso_set_default(this)
        !! Establishes a default line_search object for the line search
        !! module.
        class(line_search_optimizer), intent(inout) :: this
            !! The [[line_search_optimizer]] object.
        type(line_search) :: ls
        call this%set_line_search(ls)
    end subroutine

! ------------------------------------------------------------------------------
    pure function lso_is_line_search_defined(this) result(x)
        !! Tests to see if a line search module is defined.
        class(line_search_optimizer), intent(in) :: this
            !! The [[line_search_optimizer]] object.
        logical :: x
            !! Returns true if a module is defined; else, false.
        x = allocated(this%m_lineSearch)
    end function

! ------------------------------------------------------------------------------
    pure function lso_get_use_search(this) result(x)
        !! Gets a value determining if a line-search should be employed.
        class(line_search_optimizer), intent(in) :: this
            !! The [[line_search_optimizer]] object.
        logical :: x
            !! Returns true if a line search should be used; else, false.
        x = this%m_useLineSearch
    end function

! --------------------
    subroutine lso_set_use_search(this, x)
        !! Sets a value determining if a line-search should be employed.
        class(line_search_optimizer), intent(inout) :: this
            !! The [[line_search_optimizer]] object.
        logical, intent(in) :: x
            !! Set to true if a line search should be used; else, false.
        this%m_useLineSearch = x
    end subroutine

! ------------------------------------------------------------------------------
    pure function lso_get_var_tol(this) result(x)
        !! Gets the convergence on change in variable tolerance.
        class(line_search_optimizer), intent(in) :: this
            !! The [[line_search_optimizer]] object.
        real(real64) :: x
            !! The tolerance value.
        x = this%m_xtol
    end function

! --------------------
    subroutine lso_set_var_tol(this, x)
        !! Sets the convergence on change in variable tolerance.
        class(line_search_optimizer), intent(inout) :: this
            !! The [[line_search_optimizer]] object.
        real(real64), intent(in) :: x
            !! The tolerance value.
        this%m_xtol = x
    end subroutine

! ******************************************************************************
! BFGS
! ------------------------------------------------------------------------------
    subroutine bfgs_solve(this, fcn, x, fout, ib, args)
        !! Utilizes the Broyden-Fletcher-Goldfarb-Shanno (BFGS) algorithm
        !! for finding a minimum value of the specified function.
        class(bfgs), intent(inout) :: this
            !! The [[bfgs]] object.
        class(fcnnvar_helper), intent(inout) :: fcn
            !! The [[fcnnvar_helper]] object containing the equation to 
            !! optimize.
        real(real64), intent(inout), dimension(:) :: x
            !! On input, the initial guess at the optimal point.  On output, 
            !! the updated optimal point estimate.
        real(real64), intent(out), optional :: fout
            !! An optional output, that if provided, returns the value of the 
            !! function at x.  If the iteration process does not converge,
            !! a NaN value is returned, and, if supplied, ib will indicate
            !! a failure to converge.
        type(iteration_behavior), optional :: ib
            !! An optional output, that if provided, allows the caller to 
            !! obtain iteration performance statistics.
        class(*), intent(in), optional :: args
            !! An optional argument to allow the user to communicate with fcn.

        ! Parameters
        real(real64), parameter :: zero = 0.0d0
        real(real64), parameter :: one = 1.0d0
        real(real64), parameter :: negone = -1.0d0
        real(real64), parameter :: factor = 1.0d2

        ! Local Variables
        logical :: xcnvrg, gcnvrg, curvature, gradient_completed
        integer :: i, n, maxeval, neval, ngrad, flag, iter, lsmax, fd_evals
        real(real64) :: xtol, gtol, fp, stpmax, fret, xtest, gtest, temp, ydx
        real(real64), allocatable, dimension(:) :: g, dx, u, v, y, gold, xnew, bdx
        real(real64), allocatable, dimension(:,:) :: r
        type(iteration_behavior) :: lib
        class(line_search), allocatable :: ls

        ! Initialization
        n = fcn%get_variable_count()
        maxeval = this%get_max_fcn_evals()
        gtol = this%get_tolerance()
        xtol = this%get_var_tolerance()
        iter = 0
        neval = 0
        ngrad = 0
        xcnvrg = .false.
        gcnvrg = .false.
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
        if (size(x) /= n) error stop NL_INVALID_INPUT_ERROR
        if (maxeval < 1) error stop NL_INVALID_INPUT_ERROR

        ! Local Memory Allocation
        allocate( &
            g(n), &
            dx(n), &
            u(n), &
            v(n), &
            y(n), &
            bdx(n), &
            gold(n), &
            xnew(n), &
            r(n,n) &
        )
        call dlaset('A', n, n, zero, one, r, n)

        ! Process
        fp = fcn%fcn(x, args)
        neval = 1
        flag = 0
        call fcn%gradient(x, g, fv = fp, args = args, &
            max_fcn_evals = maxeval - neval, fcn_count = fd_evals, &
            completed = gradient_completed)
        neval = neval + fd_evals
        if (.not.gradient_completed) then
            flag = 1
            go to 900
        end if
        ngrad = 1

        ! Check for a "zero" gradient at the initial point
        gtest = norm2(g)
        if (gtest < gtol) then
            gcnvrg = .true.
        end if

        ! Main Loop
        if (.not.gcnvrg) then
            do
                if (neval >= maxeval) then
                    flag = 1
                    exit
                end if
                ! Update the iteration counter
                iter = iter + 1

                ! Define the initial direction, and a limit on the line search
                ! step
                if (iter == 1) then
                    dx = -g
                    stpmax = factor * max(norm2(x), real(n, real64))
                end if

                ! Perform the line search
                if (this%get_use_line_search()) then
                    call limit_search_vector(dx, stpmax)
                    call ls%set_max_fcn_evals(min(lsmax, maxeval - neval))
                    call ls%search(fcn, x, g, dx, xnew, fp, fret, lib, &
                        args = args)
                    neval = neval + lib%fcn_count
                    fp = fret
                    if (ieee_is_nan(fp)) then
                        ! The line search failed to locate an acceptable point
                        flag = 1
                        exit
                    end if
                else
                    xnew = x + dx
                    fp = fcn%fcn(xnew, args)
                    neval = neval + 1
                end if

                ! Update the gradient and line direction
                do i = 1, n
                    dx(i) = xnew(i) - x(i)
                    x(i) = xnew(i)
                    gold(i) = g(i)
                end do
                call fcn%gradient(x, g, fv = fp, args = args, &
                    max_fcn_evals = maxeval - neval, fcn_count = fd_evals, &
                    completed = gradient_completed)
                neval = neval + fd_evals
                if (.not.gradient_completed) then
                    flag = 1
                    exit
                end if
                ngrad = ngrad + 1

                ! Test for convergence on the change in X
                xtest = zero
                do i = 1, n
                    temp = abs(dx(i)) / max(abs(x(i)), one)
                    xtest = max(temp, xtest)
                end do

                ! Test for convergence on the gradient
                gtest = norm2(g)

                ! Update the iteration log
                if (present(ib)) then
                    call ib%log_iteration(abs(fp), xtest, gtest)
                end if

                if (xtest < xtol) then
                    xcnvrg = .true.
                    exit
                end if

                if (gtest < gtol) then
                    gcnvrg = .true.
                    exit
                end if

                ! Perform the BFGS update
                y = g - gold
                ydx = dot_product(y, dx)

                ! The curvature condition is tested relative to the sizes of
                ! y and dx so that it does not depend upon the scaling of the
                ! objective function or variables.
                curvature = ydx > sqrt(epsilon(ydx)) * norm2(y) * norm2(dx)

                ! On the first iteration only establish the initial Hessian
                ! approximation; thereafter apply rank updates.  Steps lacking
                ! positive curvature leave the approximation unchanged.
                if (curvature .and. iter == 1) then
                    temp = sqrt(dot_product(y, y) / ydx)
                    call dlaset('A', n, n, zero, temp, r, n)
                else if (curvature) then
                    ! Compute B * dX = R**T * (R * dX) without forming B.
                    bdx = dx
                    call dtrmv('U', 'N', 'N', n, r, n, bdx, 1)
                    call dtrmv('U', 'T', 'N', n, r, n, bdx, 1)

                    ! Compute the rank 1 update and downdate
                    u = y / sqrt(ydx)
                    v = bdx / sqrt(dot_product(dx, bdx))
                    call cholesky_rank1_update(r, u)
                    call cholesky_rank1_downdate(r, v)
                end if

                ! Compute the solution to: B * dx = -g = (R**T * R) * dx
                dx = solve_cholesky(.true., r, -g)

                ! Print iteration status
                if (this%get_print_status()) then
                    print *, ""
                    print "(A, I0)", "Iteration: ", iter
                    print "(A, I0)", "Function Evaluations: ", neval
                    print "(A, E10.3)", "Function Value: ", fp
                    print "(A, E10.3)", "Change in Variable: ", xtest
                    print "(A, E10.3)", "Gradient: ", gtest
                end if

                ! Ensure we haven't made too many function evaluations
                if (neval >= maxeval) then
                    flag = 1
                    exit
                end if
            end do
        end if

    900 continue
        ! Report out iteration statistics
        if (present(ib)) then
            ib%iter_count = iter
            ib%fcn_count = neval
            ib%jacobian_count = 0
            ib%gradient_count = ngrad
            ib%converge_on_fcn = .false.
            ib%converge_on_chng = xcnvrg
            ib%converge_on_zero_diff = gcnvrg
        end if

        ! Get the function value at the computed minimum
        if (present(fout)) fout = fp

        ! Check for convergence issues
        if (flag /= 0) then
            ! The solver failed to converge - signal via NaN.  The
            ! iteration_behavior flags above already denote non-convergence.
            if (present(fout)) fout = ieee_value(fout, ieee_quiet_nan)
        end if
    end subroutine

! ------------------------------------------------------------------------------
end module
