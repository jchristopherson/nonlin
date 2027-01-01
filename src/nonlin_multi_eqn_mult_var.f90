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
module nonlin_multi_eqn_mult_var
    use iso_fortran_env
    use nonlin_types
    use nonlin_error_handling
    use ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use autodiff
    use linalg, only : csr_matrix
    implicit none
    private
    public :: vecfcn
    public :: jacobianfcn
    public :: sparsejacobianfcn
    public :: jacobian_vector_fcn
    public :: vecfcn_helper
    public :: equation_solver
    public :: nonlin_solver
    public :: iteration_monitor

    interface
        subroutine iteration_monitor(iter, x, fvec, stop, args)
            !! Describes a routine that observes the progress of a solver.
            import :: real64
            integer, intent(in) :: iter
                !! The number of iterations performed.
            real(real64), intent(in), dimension(:) :: x
                !! The current solution estimate.
            real(real64), intent(in), dimension(:) :: fvec
                !! The residual at the current estimate.
            logical, intent(inout) :: stop
                !! Set to true to abandon the solve.  A solve stopped in this
                !! manner is reported as a failure.
            class(*), intent(in), optional :: args
                !! The optional argument passed to the solver.
        end subroutine
    end interface

    interface
        subroutine vecfcn(x, f, args)
            !! Describes an M-element vector-valued function of N-variables.
            use, intrinsic :: iso_fortran_env, only : real64
            real(real64), intent(in), dimension(:) :: x
                !! An N-element array containing the independent variables.
            real(real64), intent(out), dimension(:) :: f
                !! An M-element array that, on output, contains the values
                !! of the M functions.
            class(*), intent(in), optional :: args
                !! An optional argument to allow the user to communicate with
                !! the routine.
        end subroutine

        subroutine jacobianfcn(x, jac, args)
            !! Describes a routine capable of computing the Jacobian matrix
            !! of M functions of N unknowns.
            use, intrinsic :: iso_fortran_env, only : real64
            real(real64), intent(in), dimension(:) :: x
                !! An N-element array containing the independent variables.
            real(real64), intent(out), dimension(:,:) :: jac
                !! An M-by-N matrix where the Jacobian will be written.
            class(*), intent(in), optional :: args
                !! An optional argument to allow the user to communicate with
                !! the routine.
        end subroutine

        subroutine sparsejacobianfcn(x, jac, args)
            !! Describes a routine capable of computing a sparse Jacobian
            !! matrix of M functions of N unknowns.
            use, intrinsic :: iso_fortran_env, only : real64
            use linalg, only : csr_matrix
            real(real64), intent(in), dimension(:) :: x
                !! An N-element array containing the independent variables.
            type(csr_matrix), intent(out) :: jac
                !! An M-by-N sparse matrix where the Jacobian will be written.
            class(*), intent(in), optional :: args
                !! An optional argument to allow the user to communicate with
                !! the routine.
        end subroutine

        subroutine jacobian_vector_fcn(x, v, jv, flag, args)
            !! Evaluates the Jacobian-vector product at X without forming J.
            import :: real64
            real(real64), intent(in), dimension(:) :: x
                !! Point with N elements.
            real(real64), intent(in), dimension(:) :: v
                !! Direction with N elements.
            real(real64), intent(out), dimension(:) :: jv
                !! Product with M elements, defined on success.
            integer, intent(out) :: flag
                !! Zero on success, nonzero on failure.
            class(*), intent(in), optional :: args
                !! Caller-owned context.
        end subroutine
    end interface

    type vecfcn_helper
        !! Defines a type capable of encapsulating a system of nonlinear
        !! equations of the form: F(X) = 0.  This type is used to establish the
        !! system of equations to solve, and provides a means for computing
        !! the Jacobian matrix for the system of equations, and any other
        !! ancillary operations that may be needed by the solver.
        procedure(vecfcn), private, pointer, nopass :: m_fcn => null()
            !! A pointer to the target vecfcn routine.
        procedure(vector_function), private, pointer, nopass :: m_autofcn => null()
            !! A pointer to an AD implementation of m_fcn that, if supplied, will be
            !! used in lieu of m_fcn, and will trigger an AD calculation of the gradient
            !! unless m_jac or m_jvp is supplied. Dense Jacobian precedence is
            !! user Jacobian, user JVP, AD, then finite differences.
        procedure(jacobianfcn), private, pointer, nopass :: m_jac => null()
            !! A pointer to the jacobian routine - null if no routine is 
            !! supplied.
        integer, private :: m_nfcn = 0
            !! The number of functions in m_fcn.
        integer, private :: m_nvar = 0
            !! The number of variables in m_fcn.
        type(workspace), private :: m_workspace
            !! The AD workspace.
        integer, private :: m_threads = 1
            !! The number of threads to utilize when evaluating the Jacobian.
            !! If greater than 1, columns may be evaluated in parallel.
        real(real64), allocatable, dimension(:,:) :: m_jwork
            !! An FD workspace for the Jacobian calculations with one column
            !! available per thread.
        real(real64), allocatable, dimension(:,:) :: m_xjwork
            !! An FD workspace for the Jacobian calculations with one column
            !! available per thread.
        real(real64), allocatable, dimension(:) :: m_fwork
            !! A function evaluation workspace array.
        logical, private :: m_useSparse = .false.
            !! True if the sparse matrix channels should be utilized; else,
            !! false.
        procedure(sparsejacobianfcn), private, pointer, nopass :: m_sjac => null()
            !! A pointer to the sparse matrix Jacobian routine - null if no
            !! routine is supplied.
        procedure(jacobian_vector_fcn), private, pointer, nopass :: m_jvp => null()
            !! Optional user-supplied Jacobian-vector product.
        logical, private :: m_count_evaluations = .false.
        logical, private :: m_evaluation_budget_exhausted = .false.
        integer, private :: m_evaluation_budget = 0, m_evaluation_count = 0
    contains
        procedure, public :: set_fcn => vfh_set_fcn
        procedure, public :: set_auto_fcn => vfh_set_auto_fcn
        procedure, public :: set_jacobian => vfh_set_jac
        procedure, public :: is_fcn_defined => vfh_is_fcn_defined
        procedure, public :: is_jacobian_defined => vfh_is_jac_defined
        procedure, public :: fcn => vfh_fcn
        procedure, public :: jacobian => vfh_jac_fcn
        procedure, public :: get_equation_count => vfh_get_nfcn
        procedure, public :: get_variable_count => vfh_get_nvar
        procedure, public :: get_thread_count => vfh_get_nthreads
        procedure, public :: set_thread_count => vfh_set_nthreads
        procedure, public :: get_use_sparse => vfh_get_use_sparse
        procedure, public :: set_use_sparse => vfh_set_use_sparse
        procedure, public :: set_sparse_jacobian => vfh_set_sparse_jac
        procedure, public :: is_sparse_jacobian_defined => vfh_is_sparse_jac_defined
        procedure, public :: sparse_jacobian => vfh_sparse_jac
        procedure, public :: set_jacobian_vector => vfh_set_jvp
        procedure, public :: jacobian_vector => vfh_jvp
        procedure, public :: jacobian_vector_counted => vfh_jvp_counted
        procedure, public :: has_automatic_function => vfh_has_auto_fcn
        procedure, public :: has_jacobian_vector => vfh_has_jvp
        procedure, public :: begin_evaluation_counting => vfh_begin_evaluation_counting
        procedure, public :: end_evaluation_counting => vfh_end_evaluation_counting
    end type

    type, abstract :: equation_solver
        !! A base class for various solvers of nonlinear systems of equations.
        integer, private :: m_maxEval = 100
            !! The maximum number of function evaluations allowed per solve.
        real(real64), private :: m_fcnTol = 1.0d-8
            !! The convergence criteria on function values.
        real(real64), private :: m_xtol = 1.0d-12
            !! The convergence criteria on change in variable values.
        real(real64), private :: m_gtol = 1.0d-12
            !! The convergence criteria for the slope of the gradient vector.
        logical, private :: m_printStatus = .false.
            !! Set to true to print iteration status; else, false.
        logical, private :: m_requireFcn = .false.
            !! Set to true to accept only convergence on the residual.
        procedure(iteration_monitor), private, pointer, nopass :: &
            m_monitor => null()
            !! An optional observer of the iteration process.
    contains
        procedure, public :: get_require_residual_convergence => es_get_require
        procedure, public :: set_require_residual_convergence => es_set_require
        procedure, public :: set_iteration_monitor => es_set_monitor
        procedure, public :: report_iteration => es_report_iteration
        procedure, public :: get_max_fcn_evals => es_get_max_eval
        procedure, public :: set_max_fcn_evals => es_set_max_eval
        procedure, public :: get_fcn_tolerance => es_get_fcn_tol
        procedure, public :: set_fcn_tolerance => es_set_fcn_tol
        procedure, public :: get_var_tolerance => es_get_var_tol
        procedure, public :: set_var_tolerance => es_set_var_tol
        procedure, public :: get_gradient_tolerance => es_get_grad_tol
        procedure, public :: set_gradient_tolerance => es_set_grad_tol
        procedure, public :: get_print_status => es_get_print_status
        procedure, public :: set_print_status => es_set_print_status
        procedure(nonlin_solver), deferred, public, pass :: solve
    end type

    interface
        subroutine nonlin_solver(this, fcn, x, fvec, ib, args)
            !! Describes the interface of a nonlinear equation solver.
            use, intrinsic :: iso_fortran_env, only : real64
            use nonlin_types, only : iteration_behavior
            import equation_solver
            import vecfcn_helper
            class(equation_solver), intent(inout) :: this
                !! The [[equation_solver]]-based object.
            class(vecfcn_helper), intent(inout) :: fcn
                !! The [[vecfcn_helper]] object containing the equations to
                !! solve.
            real(real64), intent(inout), dimension(:) :: x
                !! On input, an N-element array containing an initial estimate 
                !! to the solution.  On output, the updated solution estimate.
                !! N is the number of variables.
            real(real64), intent(out), dimension(:) :: fvec
                !! An M-element array that, on output, will contain the values 
                !! of each equation as evaluated at the variable values given 
                !! in x.
            type(iteration_behavior), intent(out), optional :: ib
                !! An optional output, that if provided, allows the caller to 
                !! obtain iteration performance statistics.
            class(*), intent(in), optional :: args
                !! An optional argument to allow the user to communicate with
                !! the routine.
        end subroutine
    end interface

contains
! ******************************************************************************
! VECFCN_HELPER
! ------------------------------------------------------------------------------
    subroutine vfh_set_fcn(this, fcn, nfcn, nvar)
        !! Establishes a pointer to the routine containing the system of
        !! equations to solve.
        class(vecfcn_helper), intent(inout) :: this
            !! The [[vecfcn_helper]] object.
        procedure(vecfcn), intent(in), pointer :: fcn
            !! The function pointer.
        integer, intent(in) :: nfcn
            !! The number of functions.
        integer, intent(in) :: nvar
            !! The number of variables.
        this%m_fcn => fcn
        this%m_nfcn = nfcn
        this%m_nvar = nvar
    end subroutine

! ------------------------------------------------------------------------------
    subroutine vfh_set_auto_fcn(this, fcn, nfcn, nvar)
        !! Establishes a pointer to the AD-compatible routine containing the
        !! function.  If utilized, this will allow for computation of the
        !! gradient, for applicable solvers, via AD.  However, a user-defined
        !! gradient does take precedence over an AD generated gradient.
        class(vecfcn_helper), intent(inout) :: this
            !! The [[vecfcn_helper]] object.
        procedure(vector_function), intent(in), pointer :: fcn
            !! The function pointer.
        integer, intent(in) :: nfcn
            !! The number of functions.
        integer, intent(in) :: nvar
            !! The number of variables.
        this%m_autofcn => fcn
        this%m_nfcn = nfcn
        this%m_nvar = nvar
    end subroutine

! ------------------------------------------------------------------------------
    subroutine vfh_set_jac(this, jac)
        !! Establishes a pointer to the routine for computing the
        !! Jacobian matrix of the system of equations.  If no routine is
        !! defined, the Jacobian matrix will be computed numerically (this is
        !! the default state).
        class(vecfcn_helper), intent(inout) :: this
            !! The [[vecfcn_helper]] object.
        procedure(jacobianfcn), intent(in), pointer :: jac
            !! The function pointer.
        this%m_jac => jac
    end subroutine

! ------------------------------------------------------------------------------
    function vfh_is_fcn_defined(this) result(x)
        !! Tests if the pointer to the subroutine containing the system
        !! of equations to solve has been assigned.
        class(vecfcn_helper), intent(in) :: this
            !! The [[vecfcn_helper]] object.
        logical :: x
            !! Returns true if the pointer has been assigned; else, false.
        x = associated(this%m_fcn) .or. associated(this%m_autofcn)
    end function

! ------------------------------------------------------------------------------
    function vfh_is_jac_defined(this) result(x)
        !! Tests if the pointer to the Jacobian calculation routine has been
        !! defined.
        class(vecfcn_helper), intent(in) :: this
            !! The [[vecfcn_helper]] object.
        logical :: x
            !! Returns true if the pointer has been assigned; else, false.
        x = associated(this%m_jac)
    end function

! ------------------------------------------------------------------------------
    subroutine vfh_set_jvp(this, product)
        !! Registers a user Jacobian-vector product; a null pointer clears it.
        class(vecfcn_helper), intent(inout) :: this
            !! Function helper.
        procedure(jacobian_vector_fcn), pointer, intent(in) :: product
            !! Product callback, taking priority over AD and finite differences.
        this%m_jvp => product
    end subroutine

! ------------------------------------------------------------------------------
    pure logical function vfh_has_jvp(this) result(defined)
        !! Returns whether a user Jacobian-vector product is registered.
        class(vecfcn_helper), intent(in) :: this
            !! Function helper.
        defined = associated(this%m_jvp)
    end function

! ------------------------------------------------------------------------------
    pure logical function vfh_has_auto_fcn(this) result(defined)
        !! Returns whether an AD-compatible function is registered.
        class(vecfcn_helper), intent(in) :: this
            !! Function helper.
        defined = associated(this%m_autofcn)
    end function

! ------------------------------------------------------------------------------
    subroutine vfh_jvp(this, x, v, fv, product, flag, args, fcn_count)
        class(vecfcn_helper), intent(inout) :: this
        real(real64), intent(in), dimension(:) :: x, v, fv
        real(real64), intent(out), dimension(:) :: product
        integer, intent(out) :: flag
        class(*), intent(in), optional :: args
        integer, intent(out), optional :: fcn_count
        integer :: count

        if (present(args)) then
            call vfh_jvp_counted(this, x, v, fv, product, flag, args, count)
        else
            call vfh_jvp_counted(this, x, v, fv, product, flag, &
                fcn_count = count)
        end if
        if (present(fcn_count)) fcn_count = count
    end subroutine

! ------------------------------------------------------------------------------
    subroutine vfh_jvp_counted(this, x, v, fv, product, flag, args, fcn_count)
        !! Computes J(X)*V using a user product, AD, or forward differences,
        !! in that order. FV must be the current residual at X. A nonzero
        !! FLAG reports a callback failure or an unusable finite difference.
        !! The AD workspace is reused; a helper must not be used concurrently.
        class(vecfcn_helper), intent(inout) :: this
            !! Function helper and retained AD workspace.
        real(real64), intent(in), dimension(:) :: x
            !! Point at which the derivative is evaluated.
        real(real64), intent(in), dimension(:) :: v
            !! Direction vector.
        real(real64), intent(in), dimension(:) :: fv
            !! Residual evaluated at X.
        real(real64), intent(out), dimension(:) :: product
            !! Product, defined only when FLAG is zero.
        integer, intent(out) :: flag
            !! Zero on success, otherwise a nonzero error.
        class(*), intent(in), optional :: args
            !! Context forwarded to the function or product callback.
        integer, intent(out) :: fcn_count
            !! Residual callback invocations performed by this operation.
            !! Work performed inside a user JVP is not counted.
        real(real64), allocatable :: trial(:), ftrial(:)
        real(real64) :: vnorm, xnorm, delta, scale

        if (size(x) /= this%m_nvar .or. size(v) /= this%m_nvar .or. &
            size(fv) /= this%m_nfcn .or. size(product) /= this%m_nfcn) &
            error stop NL_ARRAY_SIZE_ERROR
        if (.not.this%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        flag = NL_INVALID_OPERATION_ERROR
        fcn_count = 0
        if (.not.all(ieee_is_finite(x)) .or. &
            .not.all(ieee_is_finite(v)) .or. &
            .not.all(ieee_is_finite(fv))) return
        if (all(v == 0.0d0)) then
            product = 0.0d0
        else if (associated(this%m_jvp)) then
            call this%m_jvp(x, v, product, flag, args)
            if (flag /= 0) return
        else if (associated(this%m_autofcn)) then
            fcn_count = 1
            call jvp(this%m_autofcn, x, v, product, this%m_workspace, args)
        else
            vnorm = norm2(v)
            xnorm = norm2(x)
            if (.not.ieee_is_finite(vnorm) .or. vnorm == 0.0d0 .or. &
                .not.ieee_is_finite(xnorm)) return
            delta = sqrt(epsilon(1.0d0)) * max(1.0d0, xnorm)
            scale = vnorm / delta
            if (.not.ieee_is_finite(scale) .or. scale == 0.0d0) return
            allocate(trial(size(x)), ftrial(size(fv)))
            trial = x + delta * (v / vnorm)
            if (.not.all(ieee_is_finite(trial)) .or. all(trial == x)) return
            fcn_count = 1
            call this%fcn(trial, ftrial, args)
            if (.not.all(ieee_is_finite(ftrial))) return
            product = (ftrial - fv) * scale
        end if
        if (.not.all(ieee_is_finite(product))) then
            flag = NL_INVALID_OPERATION_ERROR
            return
        end if
        flag = NL_NO_ERROR
    end subroutine

! ------------------------------------------------------------------------------
    subroutine vfh_begin_evaluation_counting(this, budget)
        !! Counts helper function calls until end_evaluation_counting is called.
        !! Calls beyond BUDGET return NaNs and set the exhaustion status. A
        !! finite-difference Jacobian is not started unless it fits in BUDGET.
        class(vecfcn_helper), intent(inout) :: this
        integer, intent(in) :: budget

        if (budget < 0 .or. this%m_count_evaluations) &
            error stop NL_INVALID_INPUT_ERROR
        this%m_evaluation_budget = budget
        this%m_evaluation_count = 0
        this%m_evaluation_budget_exhausted = .false.
        this%m_count_evaluations = .true.
    end subroutine

    subroutine vfh_end_evaluation_counting(this, count, exhausted)
        !! Returns the number of calls and whether the budget prevented work.
        class(vecfcn_helper), intent(inout) :: this
        integer, intent(out) :: count
        logical, intent(out) :: exhausted

        if (.not.this%m_count_evaluations) error stop NL_INVALID_OPERATION_ERROR
        count = this%m_evaluation_count
        exhausted = this%m_evaluation_budget_exhausted
        this%m_count_evaluations = .false.
    end subroutine

! ------------------------------------------------------------------------------
    subroutine vfh_fcn(this, x, f, args)
        !! Executes the routine containing the system of equations to
        !! solve.  No action is taken if the pointer to the subroutine has not
        !! been defined.
        class(vecfcn_helper), intent(inout) :: this
            !! The [[vecfcn_helper]] object.
        real(real64), intent(in), dimension(:) :: x
            !! An N-element array containing the independent variables.
        real(real64), intent(out), dimension(:) :: f
            !! An M-element array that, on output, contains the values
            !! of the M functions.
        class(*), intent(in), optional :: args
            !! An optional argument to allow the user to communicate with
            !! the routine.
        logical :: allowed

        allowed = .true.
        if (this%m_count_evaluations) then
!$omp critical(nonlin_evaluation_budget)
            if (this%m_evaluation_count >= this%m_evaluation_budget) then
                this%m_evaluation_budget_exhausted = .true.
                allowed = .false.
            else
                this%m_evaluation_count = this%m_evaluation_count + 1
            end if
!$omp end critical(nonlin_evaluation_budget)
        end if
        if (.not.allowed) then
            f = ieee_value(0.0d0, ieee_quiet_nan)
            return
        end if
        if (associated(this%m_autofcn)) then
            if (.not.this%m_workspace%validate_size(size(x), size(f), &
                nthreads = this%get_thread_count())) &
            then
                call this%m_workspace%resize(size(x), size(f), &
                    nthreads = this%get_thread_count())
            end if
            this%m_workspace%xd(1:size(x))%x = x
            this%m_workspace%xd(1:size(x))%dx = 0.0d0
            call this%m_autofcn(this%m_workspace%xd(1:size(x)), &
                this%m_workspace%fd(1:size(f)), args = args)
            f = this%m_workspace%fd(1:size(f))%x
        else if (associated(this%m_fcn)) then
            call this%m_fcn(x, f, args)
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine vfh_jac_fcn(this, x, jac, fv, args)
        !! Executes the routine containing the Jacobian matrix if
        !! supplied. Otherwise, assembles columns from a registered JVP, uses
        !! AD, or falls back to finite differences, in that order. A nonzero
        !! JVP callback status returns a NaN matrix. With multiple threads the
        !! JVP callback and caller context must be safe for concurrent calls.
!$ use omp_lib, only : omp_get_thread_num
        class(vecfcn_helper), intent(inout) :: this
            !! The [[vecfcn_helper]] object.
        real(real64), intent(inout), dimension(:) :: x
            !! An N-element array containing the independent variables defining 
            !! the point about which the derivatives will be calculated.
        real(real64), intent(out), dimension(:,:) :: jac
            !! An M-by-N matrix where, on output, the Jacobian will
            !! be written.
        real(real64), intent(in), dimension(:), optional, target :: fv
            !! An optional M-element array containing the function values at x. 
            !! If not supplied, the function values are computed at x.
        class(*), intent(in), optional :: args
            !! An optional argument to allow the user to communicate with
            !! the routine.

        ! Parameters
        real(real64), parameter :: zero = 0.0d0

        ! Local Variables
        integer :: j, m, n, flag, nt, tid, needed
        integer, allocatable :: jvp_status(:)
        real(real64) :: eps, epsmch, h, temp
        real(real64), allocatable :: directions(:,:)

        ! Initialization
        m = this%get_equation_count()
        n = this%get_variable_count()
        nt = this%get_thread_count()

        ! Input Checking
        flag = 0
        if (size(x) /= n) then
            flag = 2
        else if (size(jac, 1) /= m .or. size(jac, 2) /= n) then
            flag = 3
        end if
        if (flag /= 0) error stop flag

        ! Process
        if (.not.this%is_fcn_defined()) error stop NL_UNDEFINED_FUNCTION_ERROR
        if (associated(this%m_jac)) then
            ! Call the user-defined Jacobian routine
            call this%m_jac(x, jac, args)
        else if (associated(this%m_jvp)) then
            allocate(directions(n, nt), jvp_status(n))
            directions = 0.0d0
            jvp_status = 0
            if (nt == 1) then
                do j = 1, n
                    directions(j,1) = 1.0d0
                    call this%m_jvp(x, directions(:,1), jac(:,j), &
                        jvp_status(j), args)
                    directions(j,1) = 0.0d0
                end do
            else
!$omp parallel num_threads(nt) default(shared) private(j, tid)
                tid = 1
!$              tid = omp_get_thread_num() + 1
!$omp do schedule(static)
                do j = 1, n
                    directions(j,tid) = 1.0d0
                    call this%m_jvp(x, directions(:,tid), jac(:,j), &
                        jvp_status(j), args)
                    directions(j,tid) = 0.0d0
                end do
!$omp end do
!$omp end parallel
            end if
            if (any(jvp_status /= 0)) &
                jac = ieee_value(0.0d0, ieee_quiet_nan)
        else if (associated(this%m_autofcn)) then
            ! Compute the Jacobian via AD
            if (.not.this%m_workspace%validate_size(size(x), size(jac, 1), &
                nthreads = this%get_thread_count())) &
            then
                call this%m_workspace%resize(size(x), size(jac, 1), &
                    nthreads = this%get_thread_count())
            end if
            call jacobian(this%m_autofcn, x, jac, work = this%m_workspace, &
                args = args, nthreads = this%get_thread_count())
        else
            ! Compute the Jacobian via finite differences
            if (this%m_count_evaluations) then
                needed = n
                if (.not.present(fv)) needed = needed + 1
                if (needed > this%m_evaluation_budget - this%m_evaluation_count) then
                    this%m_evaluation_budget_exhausted = .true.
                    jac = ieee_value(0.0d0, ieee_quiet_nan)
                    return
                end if
            end if
            if (allocated(this%m_fwork)) then
                if (size(this%m_fwork) /= m) then
                    deallocate(this%m_fwork)
                    allocate(this%m_fwork(m))
                end if
            else
                allocate(this%m_fwork(m))
            end if
            
            if (allocated(this%m_jwork)) then
                if (size(this%m_jwork, 1) /= m .or. &
                    size(this%m_jwork, 2) /= nt) &
                then
                    deallocate(this%m_jwork)
                    allocate(this%m_jwork(m, nt))
                end if
            else
                allocate(this%m_jwork(m, nt))
            end if

            ! Allocate a workspace for x for each thread
            if (allocated(this%m_xjwork)) then
                if (size(this%m_xjwork, 1) /= n .or. &
                    size(this%m_xjwork, 2) /= nt) &
                then
                    deallocate(this%m_xjwork)
                    allocate(this%m_xjwork(n, nt))
                end if
            else
                allocate(this%m_xjwork(n, nt))
            end if
            
            ! Store the variables in the workspace
            do j = 1, n
                this%m_xjwork(j,:) = x(j)
            end do

            ! Define the function values at x
            if (present(fv)) then
                this%m_fwork = fv
            else
                call this%fcn(x, this%m_fwork, args = args)
            end if

            ! Establish step size factors
            epsmch = epsilon(epsmch)
            eps = sqrt(epsmch)

            if (nt == 1) then
                do j = 1, n
                    temp = this%m_xjwork(j,1)
                    h = eps * abs(temp)
                    if (h == zero) h = eps
                    this%m_xjwork(j,1) = temp + h
                    call this%fcn(this%m_xjwork(:,1), this%m_jwork(:,1), args = args)
                    this%m_xjwork(j,1) = temp
                    jac(:,j) = (this%m_jwork(:,1) - this%m_fwork) / h
                end do
            else
!$omp parallel num_threads(nt) default(shared) private(j, tid, h, temp)
                tid = 1
!$              tid = omp_get_thread_num() + 1

                ! Compute the Jacobian - each thread has it's own workspace column
!$omp do schedule(static)
                do j = 1, n
                    temp = this%m_xjwork(j,tid)
                    h = eps * abs(temp)
                    if (h == zero) h = eps
                    this%m_xjwork(j,tid) = temp + h
                    call this%fcn(this%m_xjwork(:,tid), this%m_jwork(:,tid), args = args)
                    this%m_xjwork(j,tid) = temp
                    jac(:,j) = (this%m_jwork(:,tid) - this%m_fwork) / h
                end do
!$omp end do
!$omp end parallel
            end if
        end if
    end subroutine

! ------------------------------------------------------------------------------
    function vfh_get_nfcn(this) result(n)
        !! Gets the number of equations in this system.
        class(vecfcn_helper), intent(in) :: this
            !! The [[vecfcn_helper]] object.
        integer :: n
            !! The function count.
        n = this%m_nfcn
    end function

! ------------------------------------------------------------------------------
    function vfh_get_nvar(this) result(n)
        !! Gets the number of variables in this system.
        class(vecfcn_helper), intent(in) :: this
            !! The [[vecfcn_helper]] object.
        integer :: n
            !! The number of variables.
        n = this%m_nvar
    end function

! ------------------------------------------------------------------------------
    pure function vfh_get_nthreads(this) result(rst)
        !! Gets the maximum number of threads to use when evaluating the 
        !! Jacobian matrix.
        class(vecfcn_helper), intent(in) :: this
            !! The [[vecfcn_helper]] object.
        integer :: rst
            !! The number of threads allowed.
        rst = this%m_threads
    end function

! --------------------
    subroutine vfh_set_nthreads(this, n)
        !! Sets the maximum number of threads to use when evaluating the
        !! Jacobian matrix.
        !! With multiple threads, function callbacks must be thread-safe.
        !! Do not evaluate the same helper concurrently from separate callers.
        class(vecfcn_helper), intent(inout) :: this
            !! The [[vecfcn_helper]] object.
        integer, intent(in) :: n
            !! The maximum allowed number of threads.
        this%m_threads = max(1, n)
    end subroutine

! ------------------------------------------------------------------------------
    pure function vfh_get_use_sparse(this) result(rst)
        !! Gets a value determining if the sparse matrix routines should be
        !! utilized.
        class(vecfcn_helper), intent(in) :: this
            !! The [[vecfcn_helper]] object.
        logical :: rst
            !! True if the sparse matrix routines should be used; else, false
            !! to utilize dense routines.
        rst = this%m_useSparse
    end function

! --------------------
    subroutine vfh_set_use_sparse(this, x)
        !! Sets a value determining if the sparse matrix routines should be
        !! utilized.
        class(vecfcn_helper), intent(inout) :: this
            !! The [[vecfcn_helper]] object.
        logical, intent(in) :: x
            !! True if the sparse matrix routines should be used; else, false
            !! to utilize dense routines.
        this%m_useSparse = x
    end subroutine

! ------------------------------------------------------------------------------
    subroutine vfh_set_sparse_jac(this, jac)
        !! Establishes a pointer to the routine for computing a sparse Jacobian
        !! matrix of the system of equations.  If no routine is defined, the
        !! Jacobian matrix will be calculated numerically by finite differences
        !! or AD as a dense Jacobian.  Calling this routine also calls 
        !! `set_use_sparse` and sets the flag to true if `jac` is defined; 
        !! else `set_user_sparse` will be set to false if `jac` is false.
        class(vecfcn_helper), intent(inout) :: this
            !! The [[vecfcn_helper]] object.
        procedure(sparsejacobianfcn), intent(in), pointer :: jac
            !! The Jacobian routine.
        this%m_sjac => jac
        call this%set_use_sparse(associated(jac))
    end subroutine

! ------------------------------------------------------------------------------
    function vfh_is_sparse_jac_defined(this) result(rst)
        !! Gets a value determining if the sparse Jacobian routine has been
        !! defined.
        class(vecfcn_helper), intent(in) :: this
            !! The [[vecfcn_helper]] object.
        logical :: rst
            !! True if the routine has been defined; else, false.
        rst = associated(this%m_sjac)
    end function

! ------------------------------------------------------------------------------
    subroutine vfh_sparse_jac(this, x, jac, args)
        !! Executes the routine containing the sparse Jacobian matrix.  If
        !! no routine is defined an error stop condition occurrs.
        class(vecfcn_helper), intent(inout) :: this
            !! The [[vecfcn_helper]] object.
        real(real64), intent(in), dimension(:) :: x
            !! An N-element array containing the independent variables defining
            !! the point about which the derivatives will be calculated.
        type(csr_matrix), intent(out) :: jac
            !! The M-by-N sparse Jacobian matrix.
        class(*), intent(in), optional :: args
            !! An optional argument to allow the user to communicate with
            !! the routine.

        ! Verify the user has defined a routine to compute the sparse matrix
        if (.not.this%is_sparse_jacobian_defined()) &
            error stop NL_UNDEFINED_FUNCTION_ERROR

        ! Call the user routine
        call this%m_sjac(x, jac, args = args)
    end subroutine

! ******************************************************************************
! EQUATION_SOLVER
! ------------------------------------------------------------------------------
    pure function es_get_require(this) result(x)
        !! Gets a value determining if convergence must be on the residual.
        class(equation_solver), intent(in) :: this
            !! The equation_solver object.
        logical :: x
            !! True if only residual convergence is considered a success.
        x = this%m_requireFcn
    end function

! --------------------
    subroutine es_set_require(this, x)
        !! Sets a value determining if convergence must be on the residual.
        !! Many solvers also report success when the change in the solution
        !! becomes small, even if the residual has not satisfied its
        !! tolerance.  When this option is set, such a stall is an error.
        class(equation_solver), intent(inout) :: this
            !! The equation_solver object.
        logical, intent(in) :: x
            !! True if only residual convergence is considered a success.
        this%m_requireFcn = x
    end subroutine

! ------------------------------------------------------------------------------
    subroutine es_set_monitor(this, monitor)
        !! Attaches, or with no argument removes, an iteration monitor.
        class(equation_solver), intent(inout) :: this
            !! The equation_solver object.
        procedure(iteration_monitor), intent(in), pointer, optional :: monitor
            !! The routine to call once per iteration.
        this%m_monitor => null()
        if (present(monitor)) this%m_monitor => monitor
    end subroutine

! --------------------
    subroutine es_report_iteration(this, iter, x, fvec, stop, args)
        !! Calls the iteration monitor, if one is attached.  Intended for use
        !! by solver implementations.
        class(equation_solver), intent(in) :: this
            !! The equation_solver object.
        integer, intent(in) :: iter
            !! The number of iterations performed.
        real(real64), intent(in), dimension(:) :: x
            !! The current solution estimate.
        real(real64), intent(in), dimension(:) :: fvec
            !! The residual at the current estimate.
        logical, intent(out) :: stop
            !! True if the monitor requested a stop.
        class(*), intent(in), optional :: args
            !! The optional argument passed to the solver.
        stop = .false.
        if (associated(this%m_monitor)) &
            call this%m_monitor(iter, x, fvec, stop, args)
    end subroutine

! ------------------------------------------------------------------------------
    pure function es_get_max_eval(this) result(n)
        !! Gets the maximum number of function evaluations allowed during
        !! a single solve.
        class(equation_solver), intent(in) :: this
            !! The [[equation_solver]] object.
        integer :: n
            !! The maximum number of function evaluations.
        n = this%m_maxEval
    end function

! --------------------
    subroutine es_set_max_eval(this, n)
        !! Sets the maximum number of function evaluations allowed during
        !! a single solve.
        class(equation_solver), intent(inout) :: this
            !! The [[equation_solver]] object.
        integer, intent(in) :: n
            !! The maximum number of function evaluations.
        this%m_maxEval = n
    end subroutine

! ------------------------------------------------------------------------------
    pure function es_get_fcn_tol(this) result(x)
        !! Gets the convergence on function value tolerance.
        class(equation_solver), intent(in) :: this
            !! The [[equation_solver]] object.
        real(real64) :: x
            !! The tolerance value.
        x = this%m_fcnTol
    end function

! --------------------
    subroutine es_set_fcn_tol(this, x)
        !! Sets the convergence on function value tolerance.
        class(equation_solver), intent(inout) :: this
            !! The [[equation_solver]] object.
        real(real64), intent(in) :: x
            !! The tolerance value.
        this%m_fcnTol = x
    end subroutine

! ------------------------------------------------------------------------------
    pure function es_get_var_tol(this) result(x)
        !! Gets the convergence on change in variable tolerance.
        class(equation_solver), intent(in) :: this
            !! The [[equation_solver]] object.
        real(real64) :: x
            !! The tolerance value.
        x = this%m_xtol
    end function

! --------------------
    subroutine es_set_var_tol(this, x)
        !! Sets the convergence on change in variable tolerance.
        class(equation_solver), intent(inout) :: this
            !! The [[equation_solver]] object.
        real(real64), intent(in) :: x
            !! The tolerance value.
        this%m_xtol = x
    end subroutine

! ------------------------------------------------------------------------------
    pure function es_get_grad_tol(this) result(x)
        !! Gets the convergence on slope of the gradient vector
        !! tolerance.
        class(equation_solver), intent(in) :: this
            !! The [[equation_solver]] object.
        real(real64) :: x
            !! The tolerance value.
        x = this%m_gtol
    end function

! --------------------
    subroutine es_set_grad_tol(this, x)
        !! Sets the convergence on slope of the gradient vector tolerance.
        class(equation_solver), intent(inout) :: this
            !! The [[equation_solver]] object.
        real(real64), intent(in) :: x
            !! The tolerance value.
        this%m_gtol = x
    end subroutine

! ------------------------------------------------------------------------------
    pure function es_get_print_status(this) result(x)
        !! Gets a logical value determining if iteration status should be
        !! printed.
        class(equation_solver), intent(in) :: this
            !! The [[equation_solver]] object.
        logical :: x
            !! True if the iteration status should be printed; else, false.
        x = this%m_printStatus
    end function

! --------------------
    subroutine es_set_print_status(this, x)
        !! Sets a logical value determining if iteration status should be
        !! printed.
        class(equation_solver), intent(inout) :: this
            !! The [[equation_solver]] object.
        logical, intent(in) :: x
            !! True if the iteration status should be printed; else, false.
        this%m_printStatus = x
    end subroutine

! ------------------------------------------------------------------------------
end module