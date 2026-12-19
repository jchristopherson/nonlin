module jfnk_test_problem
    use iso_fortran_env, only : real64
    use autodiff
    use nonlin_jfnk, only : jfnk_preconditioner
    use linalg, only : csr_matrix, create_empty_csr_matrix
!$  use omp_lib, only : omp_get_thread_num
    implicit none
    integer :: real_calls = 0, ad_calls = 0, product_calls = 0, jac_calls = 0
    integer :: prepare_calls = 0, apply_calls = 0
    integer :: args_calls = 0
    integer :: max_product_thread = 0
    logical :: fail_product = .false., fail_prepare = .false.

    type :: test_context
        integer :: marker
    end type

    type, extends(jfnk_preconditioner) :: diagonal_preconditioner
        real(real64) :: inverse(2)
    contains
        procedure :: prepare => prepare_diagonal
        procedure :: size => diagonal_size
        procedure :: apply => apply_diagonal
    end type
contains
    subroutine residual(x, f, args)
        real(real64), intent(in) :: x(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
!$omp atomic update
        real_calls = real_calls + 1
        call check_context(args)
        f(1) = x(1)**2 + x(2) - 2.0d0
        f(2) = x(1) + 2.0d0*x(2)**2 - 3.0d0
    end subroutine

    subroutine ad_residual(x, f, args)
        type(dual), intent(in) :: x(:)
        type(dual), intent(out) :: f(:)
        class(*), intent(in), optional :: args
!$omp atomic update
        ad_calls = ad_calls + 1
        call check_context(args)
        f(1) = x(1)**2 + x(2) - 2.0d0
        f(2) = x(1) + 2.0d0*x(2)**2 - 3.0d0
    end subroutine

    subroutine large_ad_residual(x, f, args)
        type(dual), intent(in) :: x(:)
        type(dual), intent(out) :: f(:)
        class(*), intent(in), optional :: args
!$omp atomic update
        ad_calls = ad_calls + 1
        f = x*x - 1.0d0
    end subroutine

    subroutine user_product(x, v, jv, flag, args)
        real(real64), intent(in) :: x(:), v(:)
        real(real64), intent(out) :: jv(:)
        integer, intent(out) :: flag
        class(*), intent(in), optional :: args
!$omp atomic update
        product_calls = product_calls + 1
!$omp critical(jfnk_test_thread)
!$      max_product_thread = max(max_product_thread, omp_get_thread_num() + 1)
!$omp end critical(jfnk_test_thread)
        call check_context(args)
        flag = 0
        if (fail_product) then
            flag = 17
            return
        end if
        jv(1) = 2.0d0*x(1)*v(1) + v(2)
        jv(2) = v(1) + 4.0d0*x(2)*v(2)
    end subroutine

    subroutine analytic_jacobian(x, jac, args)
        real(real64), intent(in) :: x(:)
        real(real64), intent(out) :: jac(:,:)
        class(*), intent(in), optional :: args
        jac_calls = jac_calls + 1
        jac(:,1) = [2.0d0*x(1), 1.0d0]
        jac(:,2) = [1.0d0, 4.0d0*x(2)]
    end subroutine

    subroutine sparse_jacobian(x, jac, args)
        real(real64), intent(in) :: x(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        jac_calls = jac_calls + 1
        jac = create_empty_csr_matrix(2, 2, 4)
        jac%row_indices = [1, 3, 5]
        jac%column_indices = [1, 2, 1, 2]
        jac%values = [2.0d0*x(1), 1.0d0, 1.0d0, 4.0d0*x(2)]
    end subroutine

    subroutine prepare_diagonal(this, x, f, flag, args)
        class(diagonal_preconditioner), intent(inout) :: this
        real(real64), intent(in) :: x(:), f(:)
        integer, intent(out) :: flag
        class(*), intent(in), optional :: args
        prepare_calls = prepare_calls + 1
        call check_context(args)
        flag = 0
        if (fail_prepare) then
            flag = 23
            return
        end if
        this%inverse = [1.0d0/(2.0d0*x(1)), 1.0d0/(4.0d0*x(2))]
    end subroutine

    pure integer function diagonal_size(this, dim) result(n)
        class(diagonal_preconditioner), intent(in) :: this
        integer, intent(in) :: dim
        n = 0
        if (dim == 1 .or. dim == 2) n = 2
    end function

    subroutine apply_diagonal(this, x, y)
        class(diagonal_preconditioner), intent(in) :: this
        real(real64), intent(in) :: x(:)
        real(real64), intent(out) :: y(:)
        apply_calls = apply_calls + 1
        y = this%inverse*x
    end subroutine

    subroutine check_context(args)
        class(*), intent(in), optional :: args
        if (.not.present(args)) return
        select type (args)
        type is (test_context)
            if (args%marker /= 42) error stop "Incorrect callback context"
!$omp atomic update
            args_calls = args_calls + 1
        class default
            error stop "Incorrect callback context type"
        end select
    end subroutine
end module

program nonlin_test_jfnk
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_nan
    use nonlin
    use linalg, only : iterative_solver_info
    use jfnk_test_problem
    implicit none
    type(vecfcn_helper) :: fcn
    type(jfnk_solver) :: solver
    type(diagonal_preconditioner) :: preconditioner
    type(iteration_behavior) :: ib
    type(iterative_solver_info) :: info
    type(test_context) :: context
    procedure(vecfcn), pointer :: real_ptr
    procedure(vector_function), pointer :: ad_ptr
    procedure(jacobian_vector_fcn), pointer :: product_ptr
    procedure(jacobianfcn), pointer :: jac_ptr
    procedure(sparsejacobianfcn), pointer :: sparse_ptr
    character(32) :: test_name
    real(real64) :: x(2), f(2), v(2), jv(2), jac(2,2)
    integer :: flag, products, status, count

    call get_command_argument(1, test_name)
    real_ptr => residual
    ad_ptr => ad_residual
    product_ptr => user_product
    jac_ptr => analytic_jacobian
    sparse_ptr => sparse_jacobian
    call fcn%set_fcn(real_ptr, 2, 2)
    x = [0.6d0, 0.8d0]
    call solver%set_max_fcn_evals(500)

    select case (test_name)
    case ("helper")
        call fcn%fcn(x, f)
        v = [0.2d0, -0.5d0]
        call fcn%jacobian_vector(x, v, f, jv, flag, fcn_count = count)
        call require(flag == 0 .and. count == 1, "FD JVP failed")
        call require(maxval(abs(jv - [-0.26d0, -1.4d0])) < 1.0d-7, &
            "FD JVP inaccurate")
        call fcn%set_auto_fcn(ad_ptr, 2, 2)
        call fcn%jacobian_vector(x, v, f, jv, flag, fcn_count = count)
        call require(flag == 0 .and. count == 1, "AD JVP failed")
        call require(maxval(abs(jv - [-0.26d0, -1.4d0])) < 1.0d-13, &
            "AD JVP inaccurate")
        call fcn%set_jacobian_vector(product_ptr)
        ad_calls = 0
        call fcn%jacobian_vector(x, v, f, jv, flag, fcn_count = count)
        call require(flag == 0 .and. count == 0 .and. product_calls == 1 &
            .and. ad_calls == 0, "user JVP precedence failed")
        v = 0.0d0
        call fcn%jacobian_vector(x, v, f, jv, flag, fcn_count = count)
        call require(flag == 0 .and. count == 0 .and. all(jv == 0.0d0), &
            "zero direction failed")
        fail_product = .true.
        v = 1.0d0
        call fcn%jacobian_vector(x, v, f, jv, flag)
        call require(flag == 17, "user JVP failure lost")
    case ("dense_precedence", "dense_threads")
        call fcn%set_auto_fcn(ad_ptr, 2, 2)
        call fcn%set_jacobian_vector(product_ptr)
        if (test_name == "dense_threads") call fcn%set_thread_count(2)
        call fcn%jacobian(x, jac)
        call require(product_calls == 2 .and. ad_calls == 0, &
            "dense JVP precedence failed")
!$      if (test_name == "dense_threads") &
!$          call require(max_product_thread == 2, "JVP was not parallel")
        call require(maxval(abs(jac(:,1) - [1.2d0, 1.0d0])) < 1.0d-13 &
            .and. maxval(abs(jac(:,2) - [1.0d0, 3.2d0])) < 1.0d-13, &
            "dense JVP columns incorrect")
        call fcn%set_jacobian(jac_ptr)
        product_calls = 0
        call fcn%jacobian(x, jac)
        call require(jac_calls == 1 .and. product_calls == 0, &
            "explicit Jacobian precedence failed")
    case ("dense_failure")
        call fcn%set_jacobian_vector(product_ptr)
        fail_product = .true.
        call fcn%jacobian(x, jac)
        call require(all(ieee_is_nan(jac)), "dense JVP failure not reported")
    case ("dense_newton", "dense_quasi", "dense_least", "dense_constrained", &
        "dense_continuation")
        call fcn%set_auto_fcn(ad_ptr, 2, 2)
        call fcn%set_jacobian_vector(product_ptr)
        call solve_dense(test_name, fcn, x, f, ib)
        call require(product_calls > 0, "dense solver did not use JVP")
        call require(maxval(abs(f)) < 1.0d-7, "dense solver residual")
    case ("sparse_both", "sparse_jvp_only")
        block
            type(sparse_newton_solver) :: sparse_solver
            call fcn%set_jacobian_vector(product_ptr)
            if (test_name == "sparse_both") &
                call fcn%set_sparse_jacobian(sparse_ptr)
            call sparse_solver%solve(fcn, x, f, ib)
            call require(ib%converge_on_fcn .and. jac_calls > 0 .and. &
                product_calls == 0, "sparse solver did not prefer CSR")
        end block
    case ("ad", "fd", "user", "preconditioner", "budget", "budget_ad", &
        "budget_fd", "product_failure", &
        "preconditioner_failure", "reuse", "backtrack", "stagnation", &
        "no_search", "root", "args", "args_ad")
        if (test_name /= "fd" .and. test_name /= "budget_fd") &
            call fcn%set_auto_fcn(ad_ptr, 2, 2)
        if (test_name == "user" .or. test_name == "product_failure" .or. &
            test_name == "args") &
            call fcn%set_jacobian_vector(product_ptr)
        if (test_name == "preconditioner" .or. &
            test_name == "preconditioner_failure" .or. &
            test_name == "args") &
            call solver%set_preconditioner(preconditioner)
        if (test_name == "budget") call solver%set_max_fcn_evals(2)
        if (test_name == "budget_ad" .or. test_name == "budget_fd") &
            call solver%set_max_fcn_evals(4)
        if (test_name == "product_failure") fail_product = .true.
        if (test_name == "preconditioner_failure") fail_prepare = .true.
        if (test_name == "backtrack") x = 0.1d0
        if (test_name == "stagnation") call solver%set_var_tolerance(10.0d0)
        if (test_name == "no_search") call solver%set_use_line_search(.false.)
        if (test_name == "root") x = 1.0d0
        if (test_name == "args" .or. test_name == "args_ad") then
            context%marker = 42
            call solver%solve(fcn, x, f, ib, context)
        else
            call solver%solve(fcn, x, f, ib)
        end if
        call solver%get_last_solve_info(info, products, status)
        if (test_name == "budget" .or. test_name == "budget_ad" .or. &
            test_name == "budget_fd" .or. test_name == "product_failure" .or. &
            test_name == "preconditioner_failure" .or. &
            test_name == "stagnation") then
            call require(all(ieee_is_nan(f)) .and. .not.ib%converge_on_fcn &
                .and. status /= 0, "failure was not reported")
            if (test_name == "budget") call require(ib%fcn_count <= 2, &
                "function budget exceeded")
            if (test_name == "budget_ad" .or. test_name == "budget_fd") then
                call require(ib%fcn_count == real_calls + ad_calls .and. &
                    ib%fcn_count == 4, "JVP function budget exceeded")
            end if
        else
            call require(ib%converge_on_fcn .and. status == 0, &
                "JFNK did not converge")
            call require(maxval(abs(x - 1.0d0)) < 1.0d-7 .and. &
                maxval(abs(f)) < 1.0d-8, "JFNK solution inaccurate")
            if (test_name == "root") then
                call require(products == 0 .and. ib%iter_count == 0, &
                    "initial root performed extra work")
            else
                call require(products > 0, "missing JVP diagnostics")
            end if
            call require(ib%jacobian_count == 0, "unexpected Jacobian")
            if (ib%fcn_count /= real_calls + ad_calls) &
                print *, "reported, real, AD evaluations, JVPs, iterations:", &
                    ib%fcn_count, real_calls, ad_calls, products, ib%iter_count
            call require(ib%fcn_count == real_calls + ad_calls, &
                "function evaluation count incorrect")
            if (test_name == "preconditioner") &
                call require(prepare_calls > 0 .and. apply_calls > 0, &
                    "preconditioner not used")
            if (test_name == "args") &
                call require(args_calls >= product_calls + prepare_calls, &
                    "callback context not forwarded")
            if (test_name == "args_ad") &
                call require(args_calls == ad_calls, "AD context not forwarded")
            if (test_name == "reuse") then
                x = [0.8d0, 0.7d0]
                real_calls = 0
                ad_calls = 0
                call solver%solve(fcn, x, f, ib)
                call require(ib%converge_on_fcn .and. &
                    ib%fcn_count == real_calls + ad_calls, "reuse failed")
            end if
        end if
    case ("ad_large")
            block
                real(real64), allocatable :: xx(:), ff(:)
                integer :: i
                allocate(xx(1000), ff(1000))
                do i = 1, size(xx)
                    xx(i) = 0.5d0 + 0.3d0 * real(i, real64) / &
                        real(size(xx), real64)
                end do
                ad_ptr => large_ad_residual
                call fcn%set_auto_fcn(ad_ptr, size(xx), size(xx))
                call solver%solve(fcn, xx, ff, ib)
                call require(ib%converge_on_fcn .and. &
                    maxval(abs(ff)) < 1.0d-8, "large AD solve failed")
                if (ib%fcn_count /= ad_calls) &
                    print *, "reported, AD evaluations:", ib%fcn_count, ad_calls
                call require(ib%fcn_count == ad_calls, &
                    "large AD count incorrect")
            end block
    case default
        error stop "Unknown test"
    end select
contains
    subroutine require(condition, message)
        logical, intent(in) :: condition
        character(*), intent(in) :: message
        if (.not.condition) then
            print *, trim(message)
            error stop 1
        end if
    end subroutine

    subroutine solve_dense(name, helper, x, f, behavior)
        character(*), intent(in) :: name
        type(vecfcn_helper), intent(inout) :: helper
        real(real64), intent(inout) :: x(:)
        real(real64), intent(out) :: f(:)
        type(iteration_behavior), intent(out) :: behavior
        type(newton_solver) :: newton
        type(quasi_newton_solver) :: quasi
        type(least_squares_solver) :: least
        type(constrained_least_squares_solver) :: constrained
        type(continuation_solver) :: continuation
        select case (name)
        case ("dense_newton")
            call newton%solve(helper, x, f, behavior)
        case ("dense_quasi")
            call quasi%solve(helper, x, f, behavior)
        case ("dense_least")
            call least%solve(helper, x, f, behavior)
        case ("dense_constrained")
            call constrained%set_lower_limits([0.0d0, 0.0d0])
            call constrained%set_upper_limits([2.0d0, 2.0d0])
            call constrained%solve(helper, x, f, behavior)
        case ("dense_continuation")
            call continuation%solve(helper, x, f, behavior)
        end select
    end subroutine
end program
