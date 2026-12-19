find_package(OpenMP REQUIRED COMPONENTS Fortran)

add_library(benchmark_clock STATIC benchmark_clock.f90)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/benchmark_clock_mod)
set_target_properties(benchmark_clock PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/benchmark_clock_mod)
target_include_directories(benchmark_clock PUBLIC
    ${CMAKE_CURRENT_BINARY_DIR}/benchmark_clock_mod)
target_link_libraries(benchmark_clock PUBLIC OpenMP::OpenMP_Fortran)

add_executable(sparse_newton_benchmark sparse_newton_benchmark.f90)
target_link_libraries(sparse_newton_benchmark PRIVATE nonlin benchmark_clock)

add_executable(dense_solver_benchmark dense_solver_benchmark.f90)
target_link_libraries(dense_solver_benchmark PRIVATE nonlin benchmark_clock)

if (BUILD_SHARED_LIBS AND WIN32)
    add_custom_command(
        TARGET sparse_newton_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_RUNTIME_DLLS:sparse_newton_benchmark>
        $<TARGET_FILE_DIR:sparse_newton_benchmark>
        COMMAND_EXPAND_LISTS
    )
    add_custom_command(
        TARGET dense_solver_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_RUNTIME_DLLS:dense_solver_benchmark>
        $<TARGET_FILE_DIR:dense_solver_benchmark>
        COMMAND_EXPAND_LISTS
    )
endif()

if (BUILD_TESTING)
    foreach(problem line grid transport)
        add_test(NAME benchmark_sparse_newton_${problem}
            COMMAND $<TARGET_FILE:sparse_newton_benchmark> ${problem} 8 2)
        add_test(NAME benchmark_sparse_newton_${problem}_profile
            COMMAND $<TARGET_FILE:sparse_newton_benchmark> ${problem} 8 2 1)
        add_test(NAME benchmark_sparse_newton_${problem}_adaptive
            COMMAND $<TARGET_FILE:sparse_newton_benchmark>
                ${problem} 8 2 1 adaptive)
        foreach(derivative ad fd)
            add_test(NAME benchmark_jfnk_${problem}_${derivative}
                COMMAND $<TARGET_FILE:sparse_newton_benchmark>
                    ${problem} 8 2 0 adaptive jfnk-${derivative})
            add_test(NAME benchmark_jfnk_${problem}_${derivative}_profile
                COMMAND $<TARGET_FILE:sparse_newton_benchmark>
                    ${problem} 8 2 1 adaptive jfnk-${derivative})
            set_tests_properties(
                benchmark_jfnk_${problem}_${derivative}
                benchmark_jfnk_${problem}_${derivative}_profile
                PROPERTIES ENVIRONMENT
                "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
        endforeach()
        set_tests_properties(
            benchmark_sparse_newton_${problem}
            benchmark_sparse_newton_${problem}_profile
            benchmark_sparse_newton_${problem}_adaptive
            PROPERTIES ENVIRONMENT
            "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endforeach()
    add_test(NAME benchmark_sparse_newton_invalid
        COMMAND $<TARGET_FILE:sparse_newton_benchmark> grid 0)
    set_tests_properties(benchmark_sparse_newton_invalid PROPERTIES WILL_FAIL TRUE)
    add_test(NAME benchmark_sparse_newton_invalid_forcing
        COMMAND $<TARGET_FILE:sparse_newton_benchmark> grid 8 1 0 invalid)
    add_test(NAME benchmark_jfnk_invalid_forcing
        COMMAND $<TARGET_FILE:sparse_newton_benchmark>
            grid 8 1 0 fixed jfnk-ad)
    set_tests_properties(benchmark_sparse_newton_invalid_forcing
        benchmark_jfnk_invalid_forcing PROPERTIES WILL_FAIL TRUE)
    foreach(solver newton quasi least constrained continuation pseudo)
        foreach(derivative analytic fd ad)
            add_test(NAME benchmark_dense_${solver}_${derivative}
                COMMAND $<TARGET_FILE:dense_solver_benchmark>
                    ${solver} 8 2 ${derivative} root)
            set_tests_properties(benchmark_dense_${solver}_${derivative}
                PROPERTIES ENVIRONMENT
                "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
        endforeach()
    endforeach()
    foreach(derivative analytic fd ad)
        add_test(NAME benchmark_dense_constrained_active_${derivative}
            COMMAND $<TARGET_FILE:dense_solver_benchmark>
                constrained 8 2 ${derivative} active)
        set_tests_properties(benchmark_dense_constrained_active_${derivative}
            PROPERTIES ENVIRONMENT
            "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
        add_test(NAME benchmark_dense_constrained_active_large_${derivative}
            COMMAND $<TARGET_FILE:dense_solver_benchmark>
                constrained 128 1 ${derivative} active)
        set_tests_properties(
            benchmark_dense_constrained_active_large_${derivative}
            PROPERTIES ENVIRONMENT
            "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endforeach()
    add_test(NAME benchmark_dense_invalid
        COMMAND $<TARGET_FILE:dense_solver_benchmark> newton 0)
    add_test(NAME benchmark_dense_invalid_jacobian
        COMMAND $<TARGET_FILE:dense_solver_benchmark> newton 8 1 invalid)
    add_test(NAME benchmark_dense_invalid_active_solver
        COMMAND $<TARGET_FILE:dense_solver_benchmark>
            newton 8 1 analytic active)
    set_tests_properties(benchmark_dense_invalid benchmark_dense_invalid_jacobian
        benchmark_dense_invalid_active_solver PROPERTIES WILL_FAIL TRUE)
endif()
