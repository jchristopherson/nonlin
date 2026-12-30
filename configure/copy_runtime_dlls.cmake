if (NOT DEFINED DESTINATION OR DESTINATION STREQUAL "")
    message(FATAL_ERROR "DLL destination is required")
endif()

if (DLLS)
    file(LOCK "${DESTINATION}/.nonlin-runtime-dlls.lock"
        GUARD PROCESS TIMEOUT 120 RESULT_VARIABLE lock_result)
    if (NOT lock_result STREQUAL "0")
        message(FATAL_ERROR "Could not lock DLL destination ${DESTINATION}: ${lock_result}")
    endif()

    foreach(dll IN LISTS DLLS)
        get_filename_component(name "${dll}" NAME)
        file(COPY_FILE "${dll}" "${DESTINATION}/${name}" ONLY_IF_DIFFERENT)
    endforeach()
endif()
