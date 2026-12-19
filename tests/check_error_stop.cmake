execute_process(
    COMMAND "${TEST_EXECUTABLE}" "${TEST_ARGUMENT}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error_output
)
if (NOT "${result}" STREQUAL "${EXPECTED_ERROR}")
    message(FATAL_ERROR
        "Expected error ${EXPECTED_ERROR}, got ${result}.\n${output}${error_output}")
endif()
if (DEFINED EXPECTED_MESSAGE)
    string(FIND "${output}${error_output}" "${EXPECTED_MESSAGE}" message_index)
    if (message_index EQUAL -1)
        message(FATAL_ERROR
            "Expected message '${EXPECTED_MESSAGE}'.\n${output}${error_output}")
    endif()
endif()
