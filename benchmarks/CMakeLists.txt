add_executable(sparse_newton_benchmark sparse_newton_benchmark.f90)
target_link_libraries(sparse_newton_benchmark PRIVATE nonlin)

if (BUILD_SHARED_LIBS AND WIN32)
    add_custom_command(
        TARGET sparse_newton_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_RUNTIME_DLLS:sparse_newton_benchmark>
        $<TARGET_FILE_DIR:sparse_newton_benchmark>
        COMMAND_EXPAND_LISTS
    )
endif()

if (BUILD_TESTING)
    foreach(problem line grid)
        add_test(NAME benchmark_sparse_newton_${problem}
            COMMAND $<TARGET_FILE:sparse_newton_benchmark> ${problem} 8 2)
        add_test(NAME benchmark_sparse_newton_${problem}_profile
            COMMAND $<TARGET_FILE:sparse_newton_benchmark> ${problem} 8 2 1)
        set_tests_properties(
            benchmark_sparse_newton_${problem}
            benchmark_sparse_newton_${problem}_profile
            PROPERTIES ENVIRONMENT
            "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endforeach()
    add_test(NAME benchmark_sparse_newton_invalid
        COMMAND $<TARGET_FILE:sparse_newton_benchmark> grid 0)
    set_tests_properties(benchmark_sparse_newton_invalid PROPERTIES WILL_FAIL TRUE)
endif()
