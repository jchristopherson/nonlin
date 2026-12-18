module nonlin_sparse_solve
    !! Extensible sparse linear and nonlinear equation solvers.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
    use nonlin_error_handling
    use nonlin_linesearch
    use nonlin_helper
    use nonlin_types
    use nonlin_multi_eqn_mult_var
    use nonlin_solve
    use linalg
    implicit none
    private
    public :: sparse_linear_solver
    public :: sparse_gmres_solver
    public :: sparse_system_solver
    public :: sparse_line_search_solver
    public :: sparse_newton_solver

    type, abstract :: sparse_linear_solver
        !! Provides a type encapsulating a sparse linear-equation solver meant
        !! to be utilized by a [[sparse_system_solver]] type. Implementations
        !! own their workspaces and must accept a new matrix or size on each
        !! call. A successful solve must satisfy the supplied tolerance.
    contains
        procedure(sparse_linear_solve), deferred :: solve
    end type

    abstract interface
        subroutine sparse_linear_solve(this, a, b, x, tol, flag)
            !! Solves A*X=B. Return zero on success or a nonzero status on
            !! failure; X is only required to be defined on success.
            import :: sparse_linear_solver, csr_matrix, real64
            class(sparse_linear_solver), intent(inout) :: this
                !! The linear solver and its retained workspace.
            type(csr_matrix), intent(in) :: a
                !! The current square matrix in one-based CSR format.
            real(real64), intent(in), dimension(:) :: b
                !! The right-hand side, with one entry per row of A.
            real(real64), intent(out), dimension(:) :: x
                !! The solution, provided with the same size as B.
            real(real64), intent(in) :: tol
                !! Relative tolerance in (0,1). On success, the true residual
                !! satisfies norm2(A*X-B) <= tol*norm2(B).
            integer, intent(out) :: flag
                !! Zero for success; nonzero for failure.
        end subroutine
    end interface

    type, extends(sparse_linear_solver) :: sparse_gmres_solver
        !! ILUT-preconditioned GMRES, the default sparse linear solver.
        type(csr_operator), private :: jac_operator
            !! Operator representing the current matrix.
        type(msr_matrix), private :: ilu_factors
            !! Current incomplete factorization.
        integer, private, allocatable, dimension(:) :: ilu_upper_rows
            !! Row pointers for the upper factor.
        type(ilu_preconditioner), private :: ilu_operator
            !! Operator representing the current preconditioner.
        real(real64), private, allocatable, dimension(:) :: solution
            !! GMRES solution workspace.
    contains
        procedure :: solve => sgs_solve
    end type

    type, extends(equation_solver), abstract :: sparse_system_solver
        !! Defines a type for solving large, sparse systems of equations.
        class(sparse_linear_solver), private, allocatable :: linear_solver
            !! Owned copy of the configured linear solver.
    contains
        procedure, public :: set_linear_solver => sss_set_linear_solver
        procedure, public :: get_linear_solver => sss_get_linear_solver
        procedure, public :: set_default_linear_solver => &
            sss_set_default_linear_solver
        procedure, public :: is_linear_solver_defined => &
            sss_is_linear_solver_defined
        procedure, public :: solve_linear_system => sss_solve_linear_system
    end type

    type, extends(sparse_system_solver), abstract :: sparse_line_search_solver
        !! Defines a type for solving large, sparse systems of equations
        !! utilizing a line-search approach.
        type(line_search_settings), private :: search_settings
            !! Line-search configuration.
    contains
        procedure, public :: get_line_search => slss_get_line_search
        procedure, public :: set_line_search => slss_set_line_search
        procedure, public :: set_default_line_search => slss_set_default
        procedure, public :: is_line_search_defined => slss_is_defined
        procedure, public :: get_use_line_search => slss_get_use_search
        procedure, public :: set_use_line_search => slss_set_use_search
    end type

    type, extends(sparse_line_search_solver) :: sparse_newton_solver
        !! Defines a Newton solver for sparse systems of nonlinear equations. At
        !! each iteration the correction is obtained from the linearized system
        !! $$ J(x_k) \Delta x_k = -F(x_k), \qquad x_{k+1} = x_k + \Delta x_k $$
        !! where \(J(x_k)\) is the Jacobian matrix of \(F\). The linear solve
        !! uses ILUT-preconditioned GMRES by default, and the
        !! optional line search uses the actual slope \(F^T J \Delta x\) for the
        !! inexact correction. Nonlinear iteration workspaces are retained by
        !! this type; GMRES manages its Krylov workspace per solve.
        type(csr_matrix), private :: jac
            !! The Jacobian matrix
        real(real64), private, allocatable, dimension(:) :: xold
            !! A workspace array used to store the previous solution values
        real(real64), private, allocatable, dimension(:) :: dir
            !! The solution direction
        real(real64), private, allocatable, dimension(:) :: jdir
            !! The product of the Jacobian and the solution direction
        real(real64), private, allocatable, dimension(:) :: rhs
            !! The right-hand side workspace
    contains
        procedure, public :: solve => sns_solve
        procedure, private :: allocate_workspace => sns_alloc_workspaces
    end type

contains
! ******************************************************************************
! SPARSE LINEAR SOLVERS
! ------------------------------------------------------------------------------
    subroutine sgs_solve(this, a, b, x, tol, flag)
        !! Rebuilds the ILUT preconditioner and solves with restarted GMRES.
        !! Returns a nonzero flag if factorization or iteration fails.
        class(sparse_gmres_solver), intent(inout) :: this
            !! The GMRES solver and retained factorization workspace.
        type(csr_matrix), intent(in) :: a
            !! The current valid, square CSR matrix.
        real(real64), intent(in), dimension(:) :: b
            !! The right-hand side.
        real(real64), intent(out), dimension(:) :: x
            !! The solution, defined on success.
        real(real64), intent(in) :: tol
            !! Required relative residual tolerance.
        integer, intent(out) :: flag
            !! Zero for success; nonzero for failure.

        call resize_int(this%ilu_upper_rows, size(b))
        this%jac_operator = csr_operator(a)
        call lu_factor(a, this%ilu_factors, this%ilu_upper_rows, &
            droptol = epsilon(1.0d0), flag = flag)
        if (flag /= 0) return
        this%ilu_operator = ilu_preconditioner( &
            this%ilu_factors, this%ilu_upper_rows)
        call gmres_solve(this%jac_operator, b, this%solution, &
            preconditioner = this%ilu_operator, tol = tol, &
            im = min(size(b), 50), maxits = 200, flag = flag)
        if (flag == 0) x = this%solution
    end subroutine

! ------------------------------------------------------------------------------
    subroutine sss_set_linear_solver(this, solver)
        !! Replaces the stored solver with a copy of the supplied solver.
        !! Pointer components retain their normal Fortran association semantics.
        class(sparse_system_solver), intent(inout) :: this
            !! The sparse nonlinear solver.
        class(sparse_linear_solver), intent(in) :: solver
            !! The solver to copy; subsequent calls use the stored copy.
        if (allocated(this%linear_solver)) deallocate(this%linear_solver)
        allocate(this%linear_solver, source = solver)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine sss_get_linear_solver(this, solver)
        !! Returns a copy of the stored solver, if one is defined.
        class(sparse_system_solver), intent(in) :: this
            !! The sparse nonlinear solver.
        class(sparse_linear_solver), allocatable, intent(out) :: solver
            !! A copy of the solver, or unallocated if none is defined.
        if (allocated(this%linear_solver)) &
            allocate(solver, source = this%linear_solver)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine sss_set_default_linear_solver(this)
        !! Replaces the stored solver with a fresh default GMRES solver.
        class(sparse_system_solver), intent(inout) :: this
            !! The sparse nonlinear solver.
        type(sparse_gmres_solver) :: solver
        call this%set_linear_solver(solver)
    end subroutine

! ------------------------------------------------------------------------------
    pure logical function sss_is_linear_solver_defined(this)
        !! Returns whether a linear solver has been assigned.
        class(sparse_system_solver), intent(in) :: this
            !! The sparse nonlinear solver.
        sss_is_linear_solver_defined = allocated(this%linear_solver)
    end function

! ------------------------------------------------------------------------------
    subroutine sss_solve_linear_system(this, a, b, x, tol, flag)
        !! Solves A*X=B with the stored solver, creating the default if needed.
        !! A and B may change on every call, including their dimensions.
        !! The caller must provide a valid nonempty square CSR matrix, matching
        !! vectors, and a finite tolerance in (0,1). The caller must also
        !! check the true residual when its algorithm requires that guarantee.
        !! A zero flag indicates success; nonzero indicates failure.
        class(sparse_system_solver), intent(inout) :: this
            !! The sparse nonlinear solver.
        type(csr_matrix), intent(in) :: a
            !! The current matrix.
        real(real64), intent(in), dimension(:) :: b
            !! The right-hand side.
        real(real64), intent(out), dimension(:) :: x
            !! The solution, defined on success.
        real(real64), intent(in) :: tol
            !! Required relative residual tolerance in (0,1).
        integer, intent(out) :: flag
            !! Zero for success; nonzero for failure.
        if (.not.allocated(this%linear_solver)) &
            call this%set_default_linear_solver()
        call this%linear_solver%solve(a, b, x, tol, flag)
    end subroutine

! ******************************************************************************
! SPARSE LINE SEARCH SETTINGS
! ------------------------------------------------------------------------------
    subroutine slss_get_line_search(this, ls)
        !! Gets a copy of the configured line search.
        class(sparse_line_search_solver), intent(in) :: this
            !! The sparse solver.
        class(line_search), allocatable, intent(out) :: ls
            !! The copy, unallocated if no line search is configured.
        call this%search_settings%get_line_search(ls)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine slss_set_line_search(this, ls)
        !! Sets a copy of the line search.
        class(sparse_line_search_solver), intent(inout) :: this
            !! The sparse solver.
        class(line_search), intent(in) :: ls
            !! The line search to copy.
        call this%search_settings%set_line_search(ls)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine slss_set_default(this)
        !! Configures the default line search.
        class(sparse_line_search_solver), intent(inout) :: this
            !! The sparse solver.
        type(line_search) :: ls
        call this%set_line_search(ls)
    end subroutine

! ------------------------------------------------------------------------------
    pure logical function slss_is_defined(this)
        !! Returns whether a line search is configured.
        class(sparse_line_search_solver), intent(in) :: this
            !! The sparse solver.
        slss_is_defined = this%search_settings%is_line_search_defined()
    end function

! ------------------------------------------------------------------------------
    pure logical function slss_get_use_search(this)
        !! Returns whether line search is enabled.
        class(sparse_line_search_solver), intent(in) :: this
            !! The sparse solver.
        slss_get_use_search = this%search_settings%get_use_line_search()
    end function

! ------------------------------------------------------------------------------
    subroutine slss_set_use_search(this, x)
        !! Enables or disables the line search.
        class(sparse_line_search_solver), intent(inout) :: this
            !! The sparse solver.
        logical, intent(in) :: x
            !! True to enable line search; false to disable it.
        call this%search_settings%set_use_line_search(x)
    end subroutine

! ******************************************************************************
! SPARSE_NEWTON_SOLVER
! ------------------------------------------------------------------------------
    subroutine sns_solve(this, fcn, x, fvec, ib, args)
        !! Applies Newton's method in conjunction with a backtracking type
        !! line search to solve N equations of N unknowns.
        !! The sparse Jacobian must be supplied by FCN. Linear-factorization,
        !! Krylov, nonfinite-value, and evaluation-budget failures return NaN
        !! residuals rather than terminating the program. As the merit function
        !! uses a sum of squares, finite residuals whose squared norm overflows
        !! are also reported as a failure.
        class(sparse_newton_solver), intent(inout) :: this
            !! The [[sparse_newton_solver]] object.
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
        real(real64), parameter :: mintol = 1.0d-12
        real(real64), parameter :: factor = 1.0d2

        ! Local Variables
        logical :: xcnvrg, fcnvrg, check, cg
        integer :: i, k, nvar, neqn, neval, iter, njac, maxeval, flag, lflag, lsmax
        real(real64) :: ftol, xtol, rtol, f, fold, test, rnorm, xnorm, fnorm, nan, slope
        class(line_search), allocatable :: ls
        type(iteration_behavior) :: lib

        ! Initialization
        xcnvrg = .false.
        fcnvrg = .false.
        neqn = fcn%get_equation_count()
        nvar = fcn%get_variable_count()
        neval = 0
        iter = 0
        njac = 0
        ftol = this%get_fcn_tolerance()
        xtol = this%get_var_tolerance()
        rtol = sqrt(epsilon(rtol))
        maxeval = this%get_max_fcn_evals()
        if (maxeval < 1) error stop NL_INVALID_INPUT_ERROR
        nan = ieee_value(nan, ieee_quiet_nan)
        if (present(ib)) then
            call ib%initialize(maxeval)
        end if
        if (this%get_use_line_search()) then
            if (.not.this%is_line_search_defined()) then
                call this%set_default_line_search()
            end if
            call this%get_line_search(ls)
            lsmax = ls%get_max_fcn_evals()
            if (lsmax < 1) error stop NL_INVALID_INPUT_ERROR
        end if

        ! Input Checking
        if (.not.fcn%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (.not.fcn%get_use_sparse()) error stop NL_INVALID_OPERATION_ERROR
        if (.not.fcn%is_sparse_jacobian_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (nvar < 1 .or. nvar /= neqn) error stop NL_INVALID_INPUT_ERROR
        flag = 0
        if (size(x) /= nvar) error stop NL_ARRAY_SIZE_ERROR
        if (size(fvec) /= neqn) error stop NL_ARRAY_SIZE_ERROR

        ! Test to see if the initial guess is a root
        call fcn%fcn(x, fvec, args = args)
        neval = 1
        flag = 0
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(fvec))) then
            flag = 1
            go to 900
        end if
        f = 0.5d0 * dot_product(fvec, fvec)
        if (.not.ieee_is_finite(f)) then
            flag = 1
            go to 900
        end if
        test = 0.0d0
        do i = 1, neqn
            test = max(abs(fvec(i)), test)
        end do
        if (test < ftol) then
            fcnvrg = .true.
        end if

        ! Process
        flag = 0 ! Used to check for convergence errors
        if (.not.fcnvrg) then
            ! Main Iteration Loop
            do
                if (neval >= maxeval) then
                    flag = 1
                    exit
                end if
                ! Increment the iteration counter
                iter = iter + 1

                ! Compute the Jacobian
                call fcn%sparse_jacobian(x, this%jac, args = args)
                njac = njac + 1
                if (.not.allocated(this%jac%values)) then
                    flag = 1
                    exit
                end if
                if (.not.sns_is_valid_csr(this%jac, nvar)) then
                    flag = 1
                    exit
                end if
                if (.not.all(ieee_is_finite(this%jac%values)) .or. &
                    all(this%jac%values == 0.0d0)) &
                then
                    flag = 1
                    exit
                end if

                call this%allocate_workspace(nvar)

                ! Solve the Newton system with the configured linear solver.
                this%xold = x
                fold = f
                if (validate_csr_storage(this%jac) /= 0) then
                    flag = 1
                    exit
                end if
                this%rhs = -fvec
                if (.not.allocated(this%linear_solver)) &
                    call this%set_default_linear_solver()
                call this%linear_solver%solve( &
                    this%jac, this%rhs, this%dir, rtol, lflag)
                if (lflag /= 0) then
                    flag = 1
                    exit
                end if
                if (.not.all(ieee_is_finite(this%dir))) then
                    flag = 1
                    exit
                end if

                ! Compute the Jacobian-direction product
                this%jdir = 0.0d0
                do i = 1, nvar
                    do k = this%jac%row_indices(i), this%jac%row_indices(i+1) - 1
                        this%jdir(i) = this%jdir(i) + this%jac%values(k) * &
                            this%dir(this%jac%column_indices(k))
                    end do
                end do
                if (.not.all(ieee_is_finite(this%jdir))) then
                    flag = 1
                    exit
                end if
                rnorm = norm2(fvec + this%jdir) / norm2(fvec)
                if (.not.ieee_is_finite(rnorm) .or. rnorm > rtol) then
                    flag = 1
                    exit
                end if

                ! Apply the line search, if needed
                if (this%get_use_line_search()) then
                    slope = dot_product(fvec, this%jdir)
                    if (.not.ieee_is_finite(slope) .or. slope >= 0.0d0) then
                        flag = 1
                        exit
                    end if
                    call ls%set_max_fcn_evals(min(lsmax, maxeval - neval))
                    call ls%search_directional(fcn, this%xold, this%dir, slope, &
                        x, fvec, fold = fold, fx = f, ib = lib, args = args)
                    neval = neval + lib%fcn_count
                    if (.not.ieee_is_finite(f)) then
                        ! The line search failed to locate an acceptable point
                        flag = 1
                        exit
                    end if
                else
                    ! No line search - just update the solution estimate
                    x = x + this%dir
                    call fcn%fcn(x, fvec, args = args)
                    f = 0.5d0 * dot_product(fvec, fvec)
                    neval = neval + 1
                end if

                if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(fvec)) .or. &
                    .not.ieee_is_finite(f)) then
                    flag = 1
                    exit
                end if

                ! Check for convergence
                call test_convergence(x, this%xold, fvec, fvec, .false., xtol, &
                    ftol, rtol, check, xcnvrg, fcnvrg, cg, xnorm, fnorm)
                if (present(ib)) then
                    call ib%log_iteration(fnorm, xnorm, nan)
                end if
                if (check) then
                    ! The solution has converged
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
            ib%converge_on_zero_diff = .false.
        end if

        ! Check for convergence issues
        if (flag /= 0) then
            ! The solver failed to converge - signal via NaN.  The
            ! iteration_behavior flags above already denote non-convergence.
            fvec = nan
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine sns_alloc_workspaces(this, n)
        !! Allocates or resizes the solver-owned vector workspaces.
        class(sparse_newton_solver), intent(inout) :: this
            !! The [[sparse_newton_solver]] object.
        integer, intent(in) :: n
            !! The number of equations.

        ! Local Variables
        call resize_real(this%xold, n)
        call resize_real(this%dir, n)
        call resize_real(this%jdir, n)
        call resize_real(this%rhs, n)
    end subroutine

! ------------------------------------------------------------------------------
    pure logical function sns_is_valid_csr(a, n) result(valid)
        !! Checks that a square CSR matrix has consistent 1-based index arrays
        !! before they are passed to the sparse linear-algebra routines.
        type(csr_matrix), intent(in) :: a
            !! The matrix to check.
        integer, intent(in) :: n
            !! The expected number of rows and columns.

        ! Local Variables
        integer :: i, k, nnz

        valid = .false.
        if (.not.allocated(a%row_indices) .or. .not.allocated(a%column_indices)) return
        if (.not.allocated(a%values)) return
        if (size(a%row_indices) /= n + 1) return
        if (a%row_indices(1) /= 1) return
        do i = 1, n
            if (a%row_indices(i+1) < a%row_indices(i)) return
        end do
        nnz = a%row_indices(n+1) - 1
        if (nnz > size(a%column_indices) .or. nnz > size(a%values)) return
        do k = 1, nnz
            if (a%column_indices(k) < 1 .or. a%column_indices(k) > n) return
        end do
        valid = .true.
    end function

! ------------------------------------------------------------------------------
    subroutine resize_real(x, n)
        !! Ensures a real workspace array is allocated with N elements.
        real(real64), allocatable, intent(inout) :: x(:)
        integer, intent(in) :: n

        if (allocated(x)) then
            if (size(x) == n) return
            deallocate(x)
        end if
        allocate(x(n))
    end subroutine

! ------------------------------------------------------------------------------
    subroutine resize_int(x, n)
        !! Ensures an integer workspace array is allocated with N elements.
        integer, allocatable, intent(inout) :: x(:)
        integer, intent(in) :: n

        if (allocated(x)) then
            if (size(x) == n) return
            deallocate(x)
        end if
        allocate(x(n))
    end subroutine

! ------------------------------------------------------------------------------
end module