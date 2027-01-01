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
! nonlin_test.f90

! The testing application for the NONLIN library.
program main
    ! Imported Modules
    use nonlin_test_jacobian
    use nonlin_test_solve
    use nonlin_test_poly
    use nonlin_test_optimize
    use nonlin_test_simple
    use nonlin_test_iteration
    use nonlin_test_continuation
    use nonlin_test_monitor

    ! Local Variables
    logical :: rst, overall
    character(32) :: test_name

    ! Initialization
    overall = .true.
    call get_command_argument(1, test_name)
    if (test_name == "evaluation_budgets") then
        rst = test_evaluation_budgets()
        if (.not.rst) stop -1
        stop
    end if
    if (test_name == "fd_evaluation_budgets") then
        rst = test_fd_evaluation_budgets()
        if (.not.rst) stop -1
        stop
    end if
    if (test_name == "jacobian_threads") then
        rst = test_jacobian_threads()
        if (.not.rst) stop -1
        stop
    end if
    if (test_name == "sparse_jacobian") then
        rst = test_sparse_jacobian()
        if (.not.rst) stop -1
        stop
    end if
    if (test_name == "sparse_missing_enabled") then
        call test_sparse_jacobian_missing(.true.)
    end if
    if (test_name == "sparse_missing_disabled") then
        call test_sparse_jacobian_missing(.false.)
    end if
    if (test_name == "newton_line_search") then
        rst = test_newton_line_search()
        if (.not.rst) stop -1
        stop
    end if
    if (test_name == "constrained_trust_region") then
        rst = test_constrained_trust_region()
        if (.not.rst) stop -1
        stop
    end if
    if (test_name == "constrained_projected_gradient") then
        rst = test_constrained_projected_gradient()
        if (.not.rst) stop -1
        stop
    end if
    if (test_name == "least_squares_empty") then
        call test_least_squares_empty()
    end if
    if (test_name == "newton_invalid_scale" .or. &
        test_name == "newton_nan_scale" .or. &
        test_name == "newton_invalid_fold" .or. &
        test_name == "newton_zero_direction") then
        call test_newton_line_search_invalid(test_name)
    end if

    ! Tests
    rst = test_evaluation_budgets()
    if (.not.rst) overall = .false.

    rst = test_fd_evaluation_budgets()
    if (.not.rst) overall = .false.

    rst = test_newton_line_search()
    if (.not.rst) overall = .false.

    rst = test_sparse_jacobian()
    if (.not.rst) overall = .false.

    rst = test_jacobian_1()
    if (.not.rst) overall = .false.

    rst = test_jacobian_2()
    if (.not.rst) overall = .false.

    rst = test_vecfcn_ad()
    if (.not.rst) overall = .false.

    rst = test_vector_solvers_ad()
    if (.not.rst) overall = .false.

    rst = test_vector_solver_robustness()
    if (.not.rst) overall = .false.

    rst = test_quasinewton_1()
    if (.not.rst) overall = .false.

    rst = test_quasinewton_2()
    if (.not.rst) overall = .false.

    rst = test_newton_1()
    if (.not.rst) overall = .false.

    rst = test_newton_2()
    if (.not.rst) overall = .false.

    rst = test_least_squares_1()
    if (.not.rst) overall = .false.

    rst = test_least_squares_2()
    if (.not.rst) overall = .false.

    rst = test_least_squares_qr()
    if (.not.rst) overall = .false.

    call test_least_squares_3()

    rst = test_brent_1()
    if (.not.rst) overall = .false.

    call test_poly_fit()
    rst = test_poly_roots()
    if (.not.rst) overall = .false.

    rst = test_poly_add()
    if (.not.rst) overall = .false.

    rst = test_poly_subtract()
    if (.not.rst) overall = .false.

    rst = test_poly_multiply()
    if (.not.rst) overall = .false.

    rst = test_poly_divide()
    if (.not.rst) overall = .false.

    rst = test_nelder_mead_1()
    if (.not.rst) overall = .false.

    rst = test_nelder_mead_2()
    if (.not.rst) overall = .false.

    rst = test_nelder_mead_3()
    if (.not.rst) overall = .false.

    rst = test_nelder_mead_ad()
    if (.not.rst) overall = .false.

    rst = test_bfgs_1()
    if (.not.rst) overall = .false.

    rst = test_bfgs_2()
    if (.not.rst) overall = .false.

    rst = test_bfgs_3()
    if (.not.rst) overall = .false.

    rst = test_bfgs_coupled()
    if (.not.rst) overall = .false.

    rst = test_bfgs_trajectory()
    if (.not.rst) overall = .false.

    rst = test_bfgs_ad()
    if (.not.rst) overall = .false.

    rst = test_bfgs_small_scale()
    if (.not.rst) overall = .false.

    rst = test_bfgs_negative_curvature()
    if (.not.rst) overall = .false.

    rst = test_bfgs_restricted_domain()
    if (.not.rst) overall = .false.

    rst = test_newton_3()
    if (.not.rst) overall = .false.

    rst = test_quasinewton_3()
    if (.not.rst) overall = .false.

    rst = test_quasinewton_4()
    if (.not.rst) overall = .false.

    rst = test_newton_4()
    if (.not.rst) overall = .false.

    rst = test_least_squares_4()
    if (.not.rst) overall = .false.

    rst = test_least_squares_damped_step()
    if (.not.rst) overall = .false.

    rst = test_brent_2()
    if (.not.rst) overall = .false.

    rst = test_newton_1var_1()
    if (.not.rst) overall = .false.

    rst = test_newton_1var_2()
    if (.not.rst) overall = .false.

    rst = test_scalar_solver_edge_cases()
    if (.not.rst) overall = .false.

    rst = test_constrained_least_squares_1()
    if (.not.rst) overall = .false.

    rst = test_constrained_least_squares_2()
    if (.not.rst) overall = .false.

    rst = test_constrained_least_squares_3()
    if (.not.rst) overall = .false.

    rst = test_constrained_least_squares_4()
    if (.not.rst) overall = .false.

    rst = test_constrained_least_squares_bounds()
    if (.not.rst) overall = .false.

    rst = test_constrained_trust_region()
    if (.not.rst) overall = .false.

    rst = test_constrained_projected_gradient()
    if (.not.rst) overall = .false.

    rst = test_solve_brent_1()
    if (.not.rst) overall = .false.

    rst = test_solve_brent_2()
    if (.not.rst) overall = .false.

    rst = test_solve_newton_1var_1()
    if (.not.rst) overall = .false.

    rst = test_solve_newton_1var_2()
    if (.not.rst) overall = .false.

    rst = test_solve_newton_1()
    if (.not.rst) overall = .false.

    rst = test_solve_newton_2()
    if (.not.rst) overall = .false.

    rst = test_solve_newton_3()
    if (.not.rst) overall = .false.

    rst = test_solve_quasi_newton_1()
    if (.not.rst) overall = .false.

    rst = test_solve_quasi_newton_2()
    if (.not.rst) overall = .false.

    rst = test_solve_quasi_newton_3()
    if (.not.rst) overall = .false.

    rst = test_solve_continuation()
    if (.not.rst) overall = .false.

    rst = test_solve_continuation_pseudo_arclength()
    if (.not.rst) overall = .false.

    rst = test_solve_nelder_mead()
    if (.not.rst) overall = .false.

    rst = test_solve_bfgs()
    if (.not.rst) overall = .false.

    rst = test_iteration_brent()
    if (.not.rst) overall = .false.

    rst = test_iteration_newton_1var()
    if (.not.rst) overall = .false.

    rst = test_newton_1var_returned_residual()
    if (.not.rst) overall = .false.

    rst = test_iteration_newton()
    if (.not.rst) overall = .false.

    rst = test_iteration_quasi_newton()
    if (.not.rst) overall = .false.

    rst = test_iteration_least_squares()
    if (.not.rst) overall = .false.

    rst = test_iteration_constrained_least_squares()
    if (.not.rst) overall = .false.

    rst = test_iteration_nelder_mead()
    if (.not.rst) overall = .false.

    rst = test_iteration_bfgs()
    if (.not.rst) overall = .false.

    rst = test_convergence_history_storage()
    if (.not.rst) overall = .false.

    rst = test_continuation_default()
    if (.not.rst) overall = .false.

    rst = test_continuation_custom_homotopy()
    if (.not.rst) overall = .false.

    rst = test_continuation_fd_fallback()
    if (.not.rst) overall = .false.

    rst = test_continuation_custom_fd_budget()
    if (.not.rst) overall = .false.

    rst = test_continuation_evaluation_limit()
    if (.not.rst) overall = .false.

    rst = test_continuation_pseudo_arclength_fold()
    if (.not.rst) overall = .false.

    rst = test_continuation_rank_deficient_qr()
    if (.not.rst) overall = .false.

    rst = test_iteration_monitor()
    if (.not.rst) overall = .false.

    rst = test_require_residual_convergence()
    if (.not.rst) overall = .false.

    rst = test_singular_jacobian_report()
    if (.not.rst) overall = .false.

    rst = test_continuation_rectangular()
    if (.not.rst) overall = .false.

    ! End
    if (.not.overall) stop -1
end program
