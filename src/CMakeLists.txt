# Locate the source directory
set(dir ${CMAKE_CURRENT_SOURCE_DIR})

# Define the NONLIN source files
set(NONLIN_SOURCES
    ${dir}/nonlin.f90
    ${dir}/nonlin_error_handling.f90
    ${dir}/nonlin_multi_eqn_mult_var.f90
    ${dir}/nonlin_single_var.f90
    ${dir}/nonlin_multi_var.f90
    ${dir}/nonlin_types.f90
    ${dir}/nonlin_least_squares.f90
    ${dir}/nonlin_linesearch.f90
    ${dir}/nonlin_optimize.f90
    ${dir}/nonlin_solve.f90
    ${dir}/nonlin_helper.f90
    ${dir}/nonlin_polynomials.f90
    ${dir}/nonlin_simple.f90
    ${dir}/nonlin_continuation.f90
    ${dir}/nonlin_sparse_solve.f90
    ${dir}/nonlin_jfnk.f90
)
set(NONLIN_SOURCES ${NONLIN_SOURCES} PARENT_SCOPE)

# Dependecies
include(FetchContent)
find_package(linalg 4.1 QUIET)
find_package(autodiff 1.1 QUIET)
find_package(OpenMP REQUIRED COMPONENTS Fortran)

if (NOT linalg_FOUND)
    message(STATUS "LINALG could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        linalg
        GIT_REPOSITORY "https://github.com/jchristopherson/linalg"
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
        GIT_TAG "main"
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

add_library(${PROJECT_NAME} ${NONLIN_SOURCES})
target_link_libraries(
    ${PROJECT_NAME}
    PUBLIC
    ${LINALG_LIBRARIES}
    ${AUTODIFF_LIBRARIES}
)
if (OpenMP_Fortran_FOUND)
    target_link_libraries(${PROJECT_NAME} PUBLIC OpenMP::OpenMP_Fortran)
    target_compile_definitions(${PROJECT_NAME} PRIVATE USEOPENMP=1)

    if (CMAKE_Fortran_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
        target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:-fopenmp>)
        target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:-fopenmp>)
    elseif (CMAKE_Fortran_COMPILER_ID MATCHES "Intel|IntelLLVM")
        if (WIN32)
            target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:/Qopenmp>)
            target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:/Qopenmp>)
        else()
            target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:-qopenmp>)
            target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:-qopenmp>)
        endif()
    elseif (MSVC)
        target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:/openmp>)
        target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:/openmp>)
    endif()
endif()

set_target_properties(
    ${PROJECT_NAME}
    PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    WINDOWS_EXPORT_ALL_SYMBOLS ON
)

set(NONLIN_MOD_DIR ${CMAKE_CURRENT_BINARY_DIR}/mod_files/)
if (NOT EXISTS "${NONLIN_MOD_DIR}")
    file(MAKE_DIRECTORY "${NONLIN_MOD_DIR}")
endif()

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

if (${BUILD_SHARED_LIBS})
    if (${BUILD_LINALG})
        install(TARGETS ${LINALG_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()

    if (${BUILD_AUTODIFF})
        install(TARGETS ${AUTODIFF_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()

    if (${BUILD_LAPACK_BLAS})
        install(TARGETS ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
else()
    if (${BUILD_LINALG})
        install(TARGETS ${LINALG_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()

    if (${BUILD_AUTODIFF})
        install(TARGETS ${AUTODIFF_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()

    if (${BUILD_LAPACK_BLAS})
        install(TARGETS ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
endif()
