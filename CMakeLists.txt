# Master CMAKE Build Script
cmake_minimum_required(VERSION 3.24)
project(
    nonlin
    LANGUAGES Fortran
    VERSION 3.2.1
)
set(CMAKE_Fortran_STANDARD 2018)
set(CMAKE_Fortran_STANDARD_REQUIRED TRUE)

# Confgiure everything
add_subdirectory(configure)

# Source
add_subdirectory(src)

if (WIN32 AND BUILD_SHARED_LIBS)
  function(nonlin_copy_runtime_dlls target)
    add_custom_command(
      TARGET ${target} POST_BUILD
      COMMAND ${CMAKE_COMMAND}
        "-DDLLS=$<TARGET_RUNTIME_DLLS:${target}>"
        "-DDESTINATION=$<TARGET_FILE_DIR:${target}>"
        -P "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/configure/copy_runtime_dlls.cmake"
      VERBATIM
    )
  endfunction()
endif()

# Installation Instructions
install(
  EXPORT ${PROJECT_NAME}-targets
  NAMESPACE ${PROJECT_NAME}::
  DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}"
)

# Testing
option(BUILD_TESTING "Build tests")
include(CTest)
message(STATUS "Build tests: ${BUILD_TESTING}")
if (BUILD_TESTING)
  enable_testing()
  add_subdirectory(tests)
endif()

# Examples
option(BUILD_NONLIN_EXAMPLES "Build nonlin examples")
message(STATUS "Build nonlin examples: ${BUILD_NONLIN_EXAMPLES}")
if (BUILD_NONLIN_EXAMPLES)
  add_subdirectory(examples)
endif()

# Benchmarks
option(BUILD_NONLIN_BENCHMARKS "Build nonlin benchmarks" OFF)
if (BUILD_NONLIN_BENCHMARKS)
  add_subdirectory(benchmarks)
endif()
