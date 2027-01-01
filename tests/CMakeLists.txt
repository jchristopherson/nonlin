# Define the source files
set(nonlin_test_sources
    nonlin_test.f90
    nonlin_test_jacobian.f90
    nonlin_test_solve.f90
    nonlin_test_poly.f90
    nonlin_test_optimize.f90
    nonlin_test_simple.f90
    nonlin_test_iteration.f90
    nonlin_test_continuation.f90
    nonlin_test_monitor.f90
    powell_badly_scaled.f90
)

# Dependencies
find_package(fortran_test_helper QUIET)
if (NOT fortran_test_helper_FOUND)
    include(FetchContent)
    FetchContent_Declare(
        fortran_test_helper
        GIT_TAG "origin/main"
        GIT_REPOSITORY https://github.com/jchristopherson/fortran_test_helper
    )
    set(_linalg_build_testing ${BUILD_TESTING})
    set(BUILD_TESTING OFF)
    FetchContent_MakeAvailable(fortran_test_helper)
    set(BUILD_TESTING ${_linalg_build_testing})
    set(FTH_LIBRARIES fortran_test_helper)
else()
    set(FTH_LIBRARIES fortran_test_helper::fortran_test_helper)
endif()

add_executable(nonlin_test ${nonlin_test_sources})
target_link_libraries(
    nonlin_test
    nonlin
    ${FTH_LIBRARIES}
)
add_test(
    NAME nonlin_test
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:nonlin_test>
)
set_tests_properties(nonlin_test PROPERTIES TIMEOUT 30)
add_test(
    NAME nonlin_evaluation_budgets
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:nonlin_test> evaluation_budgets
)
set_tests_properties(nonlin_evaluation_budgets PROPERTIES TIMEOUT 30)
add_test(
    NAME nonlin_fd_evaluation_budgets
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:nonlin_test> fd_evaluation_budgets
)
set_tests_properties(nonlin_fd_evaluation_budgets PROPERTIES TIMEOUT 30)
add_test(
    NAME nonlin_sparse_jacobian
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:nonlin_test> sparse_jacobian
)
set_tests_properties(nonlin_sparse_jacobian PROPERTIES TIMEOUT 30)
foreach(mode enabled disabled)
    add_test(
        NAME nonlin_sparse_missing_${mode}
        WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
        COMMAND ${CMAKE_COMMAND}
            "-DTEST_EXECUTABLE=$<TARGET_FILE:nonlin_test>"
            "-DTEST_ARGUMENT=sparse_missing_${mode}"
            "-DEXPECTED_ERROR=211"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/check_error_stop.cmake"
    )
    set_tests_properties(nonlin_sparse_missing_${mode} PROPERTIES TIMEOUT 30)
endforeach()
add_test(
    NAME nonlin_newton_line_search
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:nonlin_test> newton_line_search
)
set_tests_properties(nonlin_newton_line_search PROPERTIES TIMEOUT 30)
add_test(
    NAME nonlin_constrained_trust_region
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:nonlin_test> constrained_trust_region
)
set_tests_properties(nonlin_constrained_trust_region PROPERTIES TIMEOUT 30)
add_test(
    NAME nonlin_constrained_projected_gradient
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:nonlin_test> constrained_projected_gradient
)
set_tests_properties(nonlin_constrained_projected_gradient PROPERTIES TIMEOUT 30)
add_test(
    NAME nonlin_least_squares_empty
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND ${CMAKE_COMMAND}
        "-DTEST_EXECUTABLE=$<TARGET_FILE:nonlin_test>"
        "-DTEST_ARGUMENT=least_squares_empty"
        "-DEXPECTED_ERROR=201"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/check_error_stop.cmake"
)
set_tests_properties(nonlin_least_squares_empty PROPERTIES TIMEOUT 30)
add_executable(nonlin_test_sparse_solver nonlin_test_sparse_solver.f90)
target_link_libraries(nonlin_test_sparse_solver nonlin)
add_executable(nonlin_test_jfnk nonlin_test_jfnk.f90)
target_link_libraries(nonlin_test_jfnk nonlin)
foreach(case helper dense_precedence dense_threads dense_failure dense_newton dense_quasi
    dense_least dense_constrained dense_continuation ad fd user preconditioner
    budget budget_ad budget_fd product_failure preconditioner_failure reuse backtrack stagnation
    ad_large sparse_both no_search root args args_ad)
    add_test(
        NAME nonlin_jfnk_${case}
        WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
        COMMAND $<TARGET_FILE:nonlin_test_jfnk> ${case}
    )
    set_tests_properties(nonlin_jfnk_${case} PROPERTIES TIMEOUT 30)
endforeach()
add_test(
    NAME nonlin_jfnk_sparse_jvp_only
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND ${CMAKE_COMMAND}
        "-DTEST_EXECUTABLE=$<TARGET_FILE:nonlin_test_jfnk>"
        "-DTEST_ARGUMENT=sparse_jvp_only"
        "-DEXPECTED_ERROR=107"
        "-DEXPECTED_MESSAGE=use jfnk_solver"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/check_error_stop.cmake"
)
set_tests_properties(nonlin_jfnk_sparse_jvp_only PROPERTIES TIMEOUT 30)
foreach(case root nonlinear no_line_search backtrack linear large_sparse reuse
    base_linear custom_solver custom_failure custom_inaccurate custom_nonfinite
    custom_accurate custom_over_tolerance optional_arguments scaled ill_conditioned
    large_residual zero_jacobian nonfinite_jacobian nonfinite_residual nonfinite_initial
    nonfinite_trial singular unallocated_jacobian wrong_jacobian_shape malformed_jacobian
    max_evaluations backtrack_budget adaptive adaptive_backtrack adaptive_no_search
    adaptive_stagnation adaptive_zero_root adaptive_exact_step adaptive_reject)
    add_test(
        NAME nonlin_sparse_solver_${case}
        WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
        COMMAND $<TARGET_FILE:nonlin_test_sparse_solver> ${case}
    )
    set_tests_properties(nonlin_sparse_solver_${case} PROPERTIES TIMEOUT 30)
endforeach()
foreach(case_error missing_fcn:211 sparse_disabled:107 missing_jacobian:211
    nonsquare:201 empty:201 bad_x:202 bad_f:202 bad_budget:201 bad_search_budget:201
    adaptive_bad_min:201 adaptive_bad_initial:201 adaptive_bad_max:201 adaptive_nan:201)
    string(REPLACE ":" ";" case_parts "${case_error}")
    list(GET case_parts 0 case)
    list(GET case_parts 1 expected)
    add_test(
        NAME nonlin_sparse_solver_${case}
        WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
        COMMAND ${CMAKE_COMMAND}
            "-DTEST_EXECUTABLE=$<TARGET_FILE:nonlin_test_sparse_solver>"
            "-DTEST_ARGUMENT=${case}"
            "-DEXPECTED_ERROR=${expected}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/check_error_stop.cmake"
    )
    set_tests_properties(nonlin_sparse_solver_${case} PROPERTIES TIMEOUT 30)
endforeach()
foreach(mode invalid_scale nan_scale invalid_fold zero_direction)
    add_test(
        NAME nonlin_newton_${mode}
        WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
        COMMAND ${CMAKE_COMMAND}
            "-DTEST_EXECUTABLE=$<TARGET_FILE:nonlin_test>"
            "-DTEST_ARGUMENT=newton_${mode}"
            "-DEXPECTED_ERROR=201"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/check_error_stop.cmake"
    )
    set_tests_properties(nonlin_newton_${mode} PROPERTIES TIMEOUT 30)
endforeach()
add_test(
    NAME nonlin_jacobian_threads
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:nonlin_test> jacobian_threads
)
set_tests_properties(nonlin_jacobian_threads PROPERTIES
    TIMEOUT 30
    ENVIRONMENT "OMP_DYNAMIC=FALSE;OMP_THREAD_LIMIT=8"
)

add_test(
    NAME nonlin_copy_runtime_dlls
    COMMAND ${CMAKE_COMMAND}
        "-DCOPY_SCRIPT=${PROJECT_SOURCE_DIR}/configure/copy_runtime_dlls.cmake"
        "-DTEST_DIR=${CMAKE_CURRENT_BINARY_DIR}/copy_runtime_dlls_test"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/test_copy_runtime_dlls.cmake"
)

if (BUILD_SHARED_LIBS AND WIN32)
    foreach(target nonlin_test_jfnk nonlin_test_sparse_solver nonlin_test)
        nonlin_copy_runtime_dlls(${target})
    endforeach()
endif()
