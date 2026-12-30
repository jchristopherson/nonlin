add_library(example_problems STATIC example_problems.f90)
target_include_directories(example_problems PUBLIC ${CMAKE_CURRENT_BINARY_DIR})

# Quasi-Newton Example
add_executable(quasi_newton_example nonlin_quasi_newton_example.f90)
target_link_libraries(quasi_newton_example nonlin example_problems)

# Least-Squares Example
add_executable(least_squares_example nonlin_least_squares_example.f90)
target_link_libraries(least_squares_example nonlin example_problems)

# Polynomial Fitting Example
add_executable(poly_fit_example nonlin_poly_fit_example.f90)
target_link_libraries(poly_fit_example nonlin)

# Nelder-Mead Example
add_executable(nm_opt_example nonlin_nm_opt_example.f90)
target_link_libraries(nm_opt_example nonlin example_problems)

# Newton Example
add_executable(newton_example nonlin_newton_example.f90)
target_link_libraries(newton_example nonlin example_problems)

# Newton Example w/ Jacobian
add_executable(newton_example_jacobian nonlin_newton_solve_jacobian.f90)
target_link_libraries(newton_example_jacobian nonlin example_problems)

# Brent Example
add_executable(brent_example nonlin_brent_example.f90)
target_link_libraries(brent_example nonlin example_problems)

# BFGS Example
add_executable(bfgs_example nonlin_bfgs_example.f90)
target_link_libraries(bfgs_example nonlin example_problems)

add_executable(simple_bfgs_example nonlin_simple_bfgs_example.f90)
target_link_libraries(simple_bfgs_example nonlin)

# 1D Newton Example
add_executable(newton_1d_example nonlin_newton1d_example.f90)
target_link_libraries(newton_1d_example nonlin example_problems)

# Newton Example - 2
add_executable(newton_example_2 nonlin_newton_example_2.f90)
target_link_libraries(newton_example_2 nonlin example_problems)

# Polynomial Roots Example
add_executable(polynomial_roots_example nonlin_poly_roots_example.f90)
target_link_libraries(polynomial_roots_example nonlin)

# Continuation Example
add_executable(continuation_example nonlin_continuation_example.f90)
target_link_libraries(continuation_example nonlin)

if (BUILD_SHARED_LIBS AND WIN32)
    foreach(target quasi_newton_example least_squares_example poly_fit_example
        nm_opt_example newton_example newton_example_jacobian brent_example
        bfgs_example simple_bfgs_example newton_1d_example newton_example_2
        polynomial_roots_example continuation_example)
        nonlin_copy_runtime_dlls(${target})
    endforeach()
endif()