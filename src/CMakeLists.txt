# Define the NONLIN source files
set(NONLIN_SOURCES
    nonlin.f90
    nonlin_error_handling.f90
    nonlin_multi_eqn_mult_var.f90
    nonlin_single_var.f90
    nonlin_multi_var.f90
    nonlin_types.f90
    nonlin_least_squares.f90
    nonlin_linesearch.f90
    nonlin_optimize.f90
    nonlin_solve.f90
    nonlin_helper.f90
    nonlin_polynomials.f90
    nonlin_simple.f90
    nonlin_continuation.f90
    nonlin_sparse_solve.f90
    nonlin_jfnk.f90
)

# Dependencies
include(FetchContent)
find_package(linalg 4.2.1 QUIET)
find_package(autodiff 1.1.0 QUIET)
find_package(OpenMP REQUIRED COMPONENTS Fortran)

set(_NONLIN_BUILD_TESTING ${BUILD_TESTING})
set(BUILD_TESTING OFF)
set(BUILD_LINALG_EXAMPLES OFF)
set(BUILD_LINALG_BENCHMARKS OFF)
set(BUILD_AUTODIFF_EXAMPLES OFF)

if (NOT linalg_FOUND)
    message(STATUS "LINALG could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        linalg
        GIT_REPOSITORY "https://github.com/jchristopherson/linalg"
        GIT_TAG "v4.2.1"
    )
    FetchContent_MakeAvailable(linalg)
    set(LINALG_LIBRARIES linalg)
    set(BUILD_LINALG TRUE)
else()
    set(LINALG_LIBRARIES linalg::linalg)
    set(BUILD_LINALG FALSE)
endif()

if (NOT autodiff_FOUND)
    message(STATUS "AUTODIFF could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        autodiff
        GIT_REPOSITORY "https://github.com/jchristopherson/autodiff"
        GIT_TAG "v1.1.0"
    )
    FetchContent_MakeAvailable(autodiff)
    if(WIN32 AND CMAKE_Fortran_COMPILER_ID MATCHES "^Intel(LLVM)?$")
        set_target_properties(autodiff PROPERTIES INTERPROCEDURAL_OPTIMIZATION OFF)
    endif()
    set(AUTODIFF_LIBRARIES autodiff)
    set(BUILD_AUTODIFF TRUE)
else()
    set(AUTODIFF_LIBRARIES autodiff::autodiff)
    set(BUILD_AUTODIFF FALSE)
endif()

set(BUILD_TESTING ${_NONLIN_BUILD_TESTING})
unset(_NONLIN_BUILD_TESTING)

add_library(${PROJECT_NAME} ${NONLIN_SOURCES})
target_link_libraries(
    ${PROJECT_NAME}
    PUBLIC
    ${LINALG_LIBRARIES}
    ${AUTODIFF_LIBRARIES}
    OpenMP::OpenMP_Fortran
)
target_compile_definitions(${PROJECT_NAME} PRIVATE USEOPENMP=1)

set_target_properties(
    ${PROJECT_NAME}
    PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    WINDOWS_EXPORT_ALL_SYMBOLS ON
)

set(NONLIN_MOD_DIR ${CMAKE_CURRENT_BINARY_DIR}/mod_files/)
set_target_properties(
    ${PROJECT_NAME} PROPERTIES
    Fortran_MODULE_DIRECTORY ${NONLIN_MOD_DIR}
)
target_include_directories(
    ${PROJECT_NAME} PUBLIC
    $<BUILD_INTERFACE:${NONLIN_MOD_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_MODULEDIR}>
)

install(
    TARGETS ${PROJECT_NAME}
    EXPORT ${PROJECT_NAME}-targets
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(DIRECTORY ${NONLIN_MOD_DIR} DESTINATION ${CMAKE_INSTALL_MODULEDIR})

if (BUILD_LINALG)
    install(TARGETS linalg
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    )
endif()

if (BUILD_AUTODIFF)
    install(TARGETS autodiff
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    )
endif()
