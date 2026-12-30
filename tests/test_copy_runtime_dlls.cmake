set(source_dir "${TEST_DIR}/source with spaces")
set(destination "${TEST_DIR}/destination with spaces")
file(MAKE_DIRECTORY "${source_dir}" "${destination}")
file(WRITE "${source_dir}/first.dll" "first")
file(WRITE "${source_dir}/second.dll" "second")

execute_process(
    COMMAND "${CMAKE_COMMAND}" "-DDESTINATION=${destination}" -P "${COPY_SCRIPT}"
    RESULT_VARIABLE result
)
if (NOT result STREQUAL "0")
    message(FATAL_ERROR "Copying an empty DLL list failed: ${result}")
endif()

execute_process(
    COMMAND "${CMAKE_COMMAND}"
        "-DDLLS=${source_dir}/first.dll;${source_dir}/second.dll"
        "-DDESTINATION=${destination}" -P "${COPY_SCRIPT}"
    RESULT_VARIABLE result
)
if (NOT result STREQUAL "0")
    message(FATAL_ERROR "Copying DLLs failed: ${result}")
endif()
foreach(name first second)
    file(READ "${destination}/${name}.dll" contents)
    if (NOT contents STREQUAL name)
        message(FATAL_ERROR "Incorrect contents in ${name}.dll")
    endif()
endforeach()

file(WRITE "${source_dir}/first.dll" "updated")
execute_process(
    COMMAND "${CMAKE_COMMAND}" "-DDLLS=${source_dir}/first.dll"
        "-DDESTINATION=${destination}" -P "${COPY_SCRIPT}"
    RESULT_VARIABLE result
)
file(READ "${destination}/first.dll" contents)
if (NOT result STREQUAL "0" OR NOT contents STREQUAL "updated")
    message(FATAL_ERROR "Updating an existing DLL failed: ${result}")
endif()

execute_process(
    COMMAND "${CMAKE_COMMAND}" "-DDLLS=${destination}/first.dll"
        "-DDESTINATION=${destination}" -P "${COPY_SCRIPT}"
    RESULT_VARIABLE result
)
if (NOT result STREQUAL "0")
    message(FATAL_ERROR "Copying a DLL to its own directory failed: ${result}")
endif()

execute_process(
    COMMAND "${CMAKE_COMMAND}" "-DDLLS=${source_dir}/missing.dll"
        "-DDESTINATION=${destination}" -P "${COPY_SCRIPT}"
    RESULT_VARIABLE result
    ERROR_QUIET
)
if (result STREQUAL "0")
    message(FATAL_ERROR "Copying a missing DLL unexpectedly succeeded")
endif()
