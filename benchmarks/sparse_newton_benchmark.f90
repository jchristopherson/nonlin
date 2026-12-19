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
module sparse_newton_benchmark_support
    !! Manufactured sparse problems and optional coarse timing instrumentation.
    use iso_fortran_env, only : real64
    use autodiff, only : dual, operator(+), operator(-), operator(*), &
        operator(**)
    use benchmark_clock, only : wall_seconds
    use linalg, only : csr_matrix, create_empty_csr_matrix, &
        iterative_solver_info
    use nonlin_sparse_solve, only : sparse_linear_solver, sparse_gmres_solver
    implicit none
    private
    public :: residual, ad_residual, jacobian, timed_gmres_solver
    public :: grid_size, grid_problem, transport_problem, profile_enabled
    public :: residual_seconds, jacobian_seconds

    integer :: grid_size
        !! Number of unknowns per dimension.
    logical :: grid_problem
        !! True for the two-dimensional five-point stencil.
    logical :: transport_problem
        !! True for the nonsymmetric convection-diffusion stencil.
    logical :: profile_enabled = .false.
        !! Whether callbacks collect timing data.
    real(real64) :: residual_seconds = 0.0d0
        !! Accumulated instrumented residual callback time.
    real(real64) :: jacobian_seconds = 0.0d0
        !! Accumulated instrumented Jacobian callback time.

    type, extends(sparse_linear_solver) :: timed_gmres_solver
        !! Times the library's default GMRES solver without changing it.
        type(sparse_gmres_solver) :: inner
            !! The actual linear solver and its workspace.
        real(real64) :: seconds = 0.0d0
            !! Accumulated time in the linear solver.
        integer :: calls = 0
            !! Number of calls to the linear solver.
        integer :: matvecs = 0
            !! Number of GMRES operator applications.
        integer :: preconditioner_applications = 0
            !! Number of GMRES preconditioner applications.
    contains
        procedure :: solve => timed_solve
    end type

contains
! ------------------------------------------------------------------------------
    subroutine residual(x, f, args)
        !! Computes the nonlinear reaction-diffusion residual.
        real(real64), intent(in), dimension(:) :: x
            !! Current unknowns.
        real(real64), intent(out), dimension(:) :: f
            !! Residual values.
        class(*), intent(in), optional :: args
            !! Unused optional callback data.
        integer :: i, col
        real(real64) :: start, diagonal, reaction, convection

        if (profile_enabled) start = wall_seconds()
        diagonal = 2.0d0
        if (grid_problem) diagonal = 4.0d0
        reaction = 1.0d0
        convection = 0.0d0
        if (transport_problem) then
            reaction = 0.01d0
            convection = 5.0d0
        end if
        do i = 1, size(x)
            if (transport_problem) then
                f(i) = (diagonal + convection) * (x(i) - 1.0d0) + &
                    reaction * (x(i)**3 - 1.0d0)
            else
                f(i) = diagonal * (x(i) - 1.0d0) + x(i)**3 - 1.0d0
            end if
            if (grid_problem) then
                col = mod(i - 1, grid_size) + 1
                if (col > 1) f(i) = f(i) - &
                    (1.0d0 + convection) * (x(i-1) - 1.0d0)
                if (col < grid_size) f(i) = f(i) - (x(i+1) - 1.0d0)
                if (i > grid_size) f(i) = f(i) - (x(i-grid_size) - 1.0d0)
                if (i <= size(x)-grid_size) &
                    f(i) = f(i) - (x(i+grid_size) - 1.0d0)
            else
                if (i > 1) f(i) = f(i) - (x(i-1) - 1.0d0)
                if (i < size(x)) f(i) = f(i) - (x(i+1) - 1.0d0)
            end if
        end do
        if (profile_enabled) &
            residual_seconds = residual_seconds + wall_seconds() - start
    end subroutine

! ------------------------------------------------------------------------------
    subroutine ad_residual(x, f, args)
        !! Evaluates the same stencil with dual numbers for direct AD JVPs.
        type(dual), intent(in), dimension(:) :: x
            !! Dual-valued unknowns.
        type(dual), intent(out), dimension(:) :: f
            !! Dual-valued residuals.
        class(*), intent(in), optional :: args
            !! Unused optional callback data.
        integer :: i, col
        real(real64) :: start, diagonal, reaction, convection

        if (profile_enabled) start = wall_seconds()
        diagonal = 2.0d0
        if (grid_problem) diagonal = 4.0d0
        reaction = 1.0d0
        convection = 0.0d0
        if (transport_problem) then
            reaction = 0.01d0
            convection = 5.0d0
        end if
        do i = 1, size(x)
            if (transport_problem) then
                f(i) = (diagonal + convection) * (x(i) - 1.0d0) + &
                    reaction * (x(i)**3 - 1.0d0)
            else
                f(i) = diagonal * (x(i) - 1.0d0) + x(i)**3 - 1.0d0
            end if
            if (grid_problem) then
                col = mod(i - 1, grid_size) + 1
                if (col > 1) f(i) = f(i) - &
                    (1.0d0 + convection) * (x(i-1) - 1.0d0)
                if (col < grid_size) f(i) = f(i) - (x(i+1) - 1.0d0)
                if (i > grid_size) f(i) = f(i) - (x(i-grid_size) - 1.0d0)
                if (i <= size(x)-grid_size) &
                    f(i) = f(i) - (x(i+grid_size) - 1.0d0)
            else
                if (i > 1) f(i) = f(i) - (x(i-1) - 1.0d0)
                if (i < size(x)) f(i) = f(i) - (x(i+1) - 1.0d0)
            end if
        end do
        if (profile_enabled) &
            residual_seconds = residual_seconds + wall_seconds() - start
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jacobian(x, a, args)
        !! Assembles the analytical Jacobian in one-based CSR format.
        real(real64), intent(in), dimension(:) :: x
            !! Current unknowns.
        type(csr_matrix), intent(out) :: a
            !! Square CSR Jacobian.
        class(*), intent(in), optional :: args
            !! Unused optional callback data.
        integer :: i, k, col, n, nnz
        real(real64) :: start, diagonal, reaction, convection

        if (profile_enabled) start = wall_seconds()
        n = size(x)
        nnz = 3*n - 2
        diagonal = 2.0d0
        if (grid_problem) then
            nnz = 5*n - 4*grid_size
            diagonal = 4.0d0
        end if
        reaction = 1.0d0
        convection = 0.0d0
        if (transport_problem) then
            reaction = 0.01d0
            convection = 5.0d0
        end if
        a = create_empty_csr_matrix(n, n, nnz)
        k = 1
        do i = 1, n
            a%row_indices(i) = k
            col = mod(i - 1, grid_size) + 1
            if (grid_problem .and. i > grid_size) &
                call add_entry(i - grid_size, -1.0d0)
            if (col > 1) call add_entry(i - 1, -1.0d0 - convection)
            call add_entry(i, diagonal + convection + 3.0d0*reaction*x(i)**2)
            if (col < grid_size) call add_entry(i + 1, -1.0d0)
            if (grid_problem .and. i <= n-grid_size) &
                call add_entry(i + grid_size, -1.0d0)
        end do
        a%row_indices(n+1) = k
        if (profile_enabled) &
            jacobian_seconds = jacobian_seconds + wall_seconds() - start
    contains
        subroutine add_entry(column, value)
            !! Appends one entry to the CSR row currently being assembled.
            integer, intent(in) :: column
                !! One-based column index.
            real(real64), intent(in) :: value
                !! Matrix entry.
            a%column_indices(k) = column
            a%values(k) = value
            k = k + 1
        end subroutine
    end subroutine

! ------------------------------------------------------------------------------
    subroutine timed_solve(this, a, b, x, tol, flag)
        !! Delegates the solve and accumulates its elapsed wall time.
        class(timed_gmres_solver), intent(inout) :: this
            !! Instrumented linear solver.
        type(csr_matrix), intent(in) :: a
            !! Current CSR matrix.
        real(real64), intent(in), dimension(:) :: b
            !! Right-hand side.
        real(real64), intent(out), dimension(:) :: x
            !! Solution on success.
        real(real64), intent(in) :: tol
            !! Required relative residual tolerance.
        integer, intent(out) :: flag
            !! Zero on success, nonzero on failure.
        real(real64) :: start
        type(iterative_solver_info) :: info

        start = wall_seconds()
        call this%inner%solve(a, b, x, tol, flag)
        this%seconds = this%seconds + wall_seconds() - start
        this%calls = this%calls + 1
        call this%inner%get_last_solve_info(info)
        this%matvecs = this%matvecs + info%matvecs
        this%preconditioner_applications = &
            this%preconditioner_applications + info%preconditioner_applications
    end subroutine
end module

program sparse_newton_benchmark
    !! Times repeated sparse Newton solves and validates each result.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use benchmark_clock, only : initialize_clock, wall_seconds, clock_resolution
    use linalg, only : csr_matrix, iterative_solver_info
    use autodiff, only : vector_function
    use nonlin_sparse_solve, only : sparse_newton_solver, sparse_linear_solver
    use nonlin_jfnk, only : jfnk_solver
    use nonlin_multi_eqn_mult_var, only : vecfcn_helper, vecfcn, &
        sparsejacobianfcn
    use nonlin_types, only : iteration_behavior
    use sparse_newton_benchmark_support, only : residual, ad_residual, &
        jacobian, timed_gmres_solver, grid_size, grid_problem, &
        transport_problem, profile_enabled, &
        residual_seconds, jacobian_seconds
    implicit none

    integer :: n, repetitions, mode, stat, i, nnz
    integer :: total_iterations, total_fcn, total_jac, initial_calls
    integer :: total_products, solve_products, solve_status
    integer :: initial_matvecs, initial_preconditioner_applications
    real(real64) :: start, elapsed, total_time, max_error, max_residual
    real(real64) :: initial_linear_time, linear_seconds
    real(real64), allocatable, dimension(:) :: x, f, checked_f
    character(len=80) :: arg, problem, forcing_mode, solver_mode
    type(sparse_newton_solver) :: solver
    type(jfnk_solver) :: matrix_free_solver
    type(iterative_solver_info) :: linear_info
    type(vecfcn_helper) :: equations
    type(iteration_behavior) :: info
    type(timed_gmres_solver) :: timed_solver
    class(sparse_linear_solver), allocatable :: stored
    procedure(vecfcn), pointer :: residual_ptr
    procedure(vector_function), pointer :: ad_ptr
    procedure(sparsejacobianfcn), pointer :: jacobian_ptr

    problem = "grid"
    grid_size = 40
    repetitions = 5
    mode = 0
    forcing_mode = "fixed"
    solver_mode = "sparse"
    if (command_argument_count() > 6) error stop "Too many arguments"
    if (command_argument_count() >= 1) call get_command_argument(1, problem)
    if (problem /= "line" .and. problem /= "grid" .and. &
        problem /= "transport") error stop "Invalid sparse benchmark problem"
    if (command_argument_count() >= 2) then
        call get_command_argument(2, arg)
        read(arg, *, iostat=stat) grid_size
        if (stat /= 0) error stop "Invalid problem size"
    end if
    transport_problem = problem == "transport"
    grid_problem = problem == "grid" .or. transport_problem
    if (grid_size < 4) error stop "Problem size must be at least 4"
    if (grid_problem .and. grid_size > 160) error stop "Grid size exceeds 160"
    if (.not.grid_problem .and. grid_size > 25600) &
        error stop "Line size exceeds 25600"
    if (command_argument_count() >= 3) then
        call get_command_argument(3, arg)
        read(arg, *, iostat=stat) repetitions
        if (stat /= 0) error stop "Invalid repetitions"
    end if
    if (repetitions < 1 .or. repetitions > 10000) &
        error stop "Repetitions must be between 1 and 10000"
    if (command_argument_count() >= 4) then
        call get_command_argument(4, arg)
        read(arg, *, iostat=stat) mode
        if (stat /= 0) error stop "Invalid profile flag"
    end if
    if (mode /= 0 .and. mode /= 1) error stop "Profile flag must be 0 or 1"
    if (command_argument_count() >= 5) &
        call get_command_argument(5, forcing_mode)
    if (forcing_mode /= "fixed" .and. forcing_mode /= "adaptive") &
        error stop "Forcing mode must be fixed or adaptive"
    if (command_argument_count() >= 6) &
        call get_command_argument(6, solver_mode)
    if (solver_mode /= "sparse" .and. solver_mode /= "jfnk-ad" .and. &
        solver_mode /= "jfnk-fd") error stop "Invalid solver mode"
    if (solver_mode /= "sparse" .and. forcing_mode /= "adaptive") &
        error stop "JFNK requires adaptive forcing"
    call initialize_clock()

    n = grid_size
    if (grid_problem) n = grid_size * grid_size
    nnz = 3*n - 2
    if (grid_problem) nnz = 5*n - 4*grid_size
    allocate(x(n), f(n), checked_f(n))
    residual_ptr => residual
    jacobian_ptr => jacobian
    call equations%set_fcn(residual_ptr, n, n)
    if (solver_mode == "jfnk-ad") then
        ad_ptr => ad_residual
        call equations%set_auto_fcn(ad_ptr, n, n)
    end if
    call equations%set_sparse_jacobian(jacobian_ptr)
    call solver%set_fcn_tolerance(1.0d-8)
    call solver%set_use_adaptive_forcing(forcing_mode == "adaptive")
    call matrix_free_solver%set_fcn_tolerance(1.0d-8)
    call matrix_free_solver%set_max_fcn_evals(20000)
    call matrix_free_solver%set_krylov_parameters(50, 2000)
    call verify_jacobian()
    profile_enabled = mode == 1
    if (profile_enabled .and. solver_mode == "sparse") &
        call solver%set_linear_solver(timed_solver)

    ! Warm up the same solver instance and check its result.
    call run_solve(.false.)
    initial_calls = 0
    initial_matvecs = 0
    initial_preconditioner_applications = 0
    initial_linear_time = 0.0d0
    if (profile_enabled .and. solver_mode == "sparse") then
        call solver%get_linear_solver(stored)
        select type (stored)
        type is (timed_gmres_solver)
            initial_calls = stored%calls
            initial_linear_time = stored%seconds
            initial_matvecs = stored%matvecs
            initial_preconditioner_applications = &
                stored%preconditioner_applications
        class default
            error stop "Unexpected linear solver"
        end select
        deallocate(stored)
    end if
    residual_seconds = 0.0d0
    jacobian_seconds = 0.0d0
    total_time = 0.0d0
    total_iterations = 0
    total_fcn = 0
    total_jac = 0
    total_products = 0
    max_error = 0.0d0
    max_residual = 0.0d0
    do i = 1, repetitions
        call run_solve(.true.)
    end do
    if (total_time <= 0.0d0) error stop "Wall clock did not advance"

    print "(A,A)", "Problem: ", trim(problem)
    print "(A,A)", "Solver mode: ", trim(solver_mode)
    print "(A,A)", "Forcing mode: ", trim(forcing_mode)
    print "(A,I0)", "Size: ", grid_size
    print "(A,I0)", "Unknowns: ", n
    print "(A,I0)", "Jacobian nonzeros: ", nnz
    print "(A,I0)", "Timed solves: ", repetitions
    print "(A,ES12.4)", "Clock resolution seconds: ", clock_resolution
    print "(A,F0.9)", "Mean solve seconds: ", total_time / repetitions
    print "(A,I0)", "Total iterations: ", total_iterations
    print "(A,I0)", "Total residual evaluations: ", total_fcn
    print "(A,I0)", "Total Jacobian evaluations: ", total_jac
    if (solver_mode /= "sparse") &
        print "(A,I0)", "Total JVP applications: ", total_products
    print "(A,ES12.4)", "Maximum solution error: ", max_error
    print "(A,ES12.4)", "Maximum checked residual: ", max_residual
    print "(A,I0)", "Profiling enabled: ", mode
    if (profile_enabled .and. solver_mode == "sparse") then
        call solver%get_linear_solver(stored)
        select type (stored)
        type is (timed_gmres_solver)
            linear_seconds = stored%seconds - initial_linear_time
            if (stored%calls - initial_calls /= total_jac) &
                error stop "Unexpected linear solve count"
            print "(A,I0)", "Linear solves: ", stored%calls - initial_calls
            print "(A,F0.9)", "Linear solve seconds: ", linear_seconds
            print "(A,I0)", "GMRES operator applications: ", &
                stored%matvecs - initial_matvecs
            print "(A,I0)", "GMRES preconditioner applications: ", &
                stored%preconditioner_applications - &
                initial_preconditioner_applications
        class default
            error stop "Unexpected linear solver"
        end select
        print "(A,F0.9)", "Residual callback seconds: ", residual_seconds
        print "(A,F0.9)", "Jacobian callback seconds: ", jacobian_seconds
    else if (profile_enabled) then
        print "(A,F0.9)", "Residual callback seconds: ", residual_seconds
    end if

contains
! ------------------------------------------------------------------------------
    subroutine verify_jacobian()
        !! Checks the analytic Jacobian against a centered directional
        !! difference at the starting point, outside the timed interval.
        real(real64), parameter :: step = 1.0d-6
        real(real64), allocatable, dimension(:) :: v, plus, minus, product
        type(csr_matrix) :: a
        integer :: row, entry, product_flag
        real(real64) :: product_tolerance

        allocate(v(n), plus(n), minus(n), product(n))
        do row = 1, n
            v(row) = 0.5d0 + real(mod(row, 17), real64) / 17.0d0
        end do
        x = 0.5d0
        call jacobian(x, a)
        if (a%row_indices(n+1) /= nnz + 1) &
            error stop "Unexpected Jacobian nonzero count"
        call residual(x + step*v, plus)
        call residual(x - step*v, minus)
        product = 0.0d0
        do row = 1, n
            do entry = a%row_indices(row), a%row_indices(row+1)-1
                product(row) = product(row) + &
                    a%values(entry) * v(a%column_indices(entry))
            end do
        end do
        if (maxval(abs(product - (plus-minus)/(2.0d0*step))) > 5.0d-8) &
            error stop "Jacobian directional difference check failed"
        if (solver_mode /= "sparse") then
            call residual(x, checked_f)
            call equations%jacobian_vector(x, v, checked_f, plus, product_flag)
            if (product_flag /= 0) error stop "JVP check failed"
            product_tolerance = 1.0d-5
            if (solver_mode == "jfnk-ad") product_tolerance = 1.0d-11
            if (maxval(abs(product - plus)) > product_tolerance) &
                error stop "JVP differs from analytic Jacobian product"
            call equations%fcn(x, plus)
            if (maxval(abs(plus - checked_f)) > 1.0d-12) &
                error stop "AD and real residual callbacks differ"
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine run_solve(timed)
        !! Executes one solve and validates it outside the measured interval.
        logical, intent(in) :: timed
            !! Whether to accumulate timing and iteration statistics.
        logical :: saved_profile

        x = 0.5d0
        start = wall_seconds()
        if (solver_mode == "sparse") then
            call solver%solve(equations, x, f, info)
        else
            call matrix_free_solver%solve(equations, x, f, info)
        end if
        elapsed = wall_seconds() - start
        if (.not.ieee_is_finite(elapsed) .or. elapsed < 0.0d0) &
            error stop "Invalid elapsed time"
        if (.not.info%converge_on_fcn) error stop "Solver did not converge"
        if (.not.all(ieee_is_finite(x))) error stop "Nonfinite solution"
        if (.not.all(ieee_is_finite(f))) error stop "Nonfinite residual"
        saved_profile = profile_enabled
        profile_enabled = .false.
        call residual(x, checked_f)
        profile_enabled = saved_profile
        if (.not.all(ieee_is_finite(checked_f))) &
            error stop "Nonfinite checked residual"
        if (maxval(abs(f - checked_f)) > 1.0d-12) &
            error stop "Returned residual differs from checked residual"
        if (maxval(abs(x - 1.0d0)) > 1.0d-6) &
            error stop "Solution accuracy check failed"
        if (maxval(abs(checked_f)) > 1.0d-8) &
            error stop "Residual accuracy check failed"
        if (timed) then
            total_time = total_time + elapsed
            total_iterations = total_iterations + info%iter_count
            total_fcn = total_fcn + info%fcn_count
            total_jac = total_jac + info%jacobian_count
            if (solver_mode /= "sparse") then
                call matrix_free_solver%get_last_solve_info( &
                    linear_info, solve_products, solve_status)
                if (solve_status /= 0) &
                    error stop "JFNK status indicates failure"
                total_products = total_products + solve_products
            end if
            max_error = max(max_error, maxval(abs(x - 1.0d0)))
            max_residual = max(max_residual, maxval(abs(checked_f)))
        end if
    end subroutine
end program
