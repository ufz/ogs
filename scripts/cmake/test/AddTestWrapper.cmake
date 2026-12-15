# cmake-lint: disable=C0103,C0111

file(MAKE_DIRECTORY ${WORKING_DIRECTORY})

function(resolve_test_tool_from_path variable_name)
    if(NOT DEFINED ENV{${variable_name}})
        return()
    endif()

    set(tool "$ENV{${variable_name}}")
    if(NOT IS_ABSOLUTE "${tool}" AND NOT EXISTS "${tool}")
        find_program(tool_path NAMES "${tool}" NO_CACHE)
        if(NOT tool_path)
            message(
                FATAL_ERROR "${variable_name}='${tool}' was not found in PATH."
            )
        endif()
        set(ENV{${variable_name}} "${tool_path}")
    endif()
endfunction()

# OGS checks these values as file paths instead of resolving command names via
# PATH. Resolve Guix-provided tool names while inheriting the test's PATH.
resolve_test_tool_from_path(VTKDIFF_EXE)
resolve_test_tool_from_path(XDMFDIFF_EXE)

# Stream output directly to disk, so CTest does not accumulate a large pipe
# buffer and a timed-out test retains its partial output. The run writes to a
# separate file, so a passing retry does not remove the log of a failed attempt.
file(MAKE_DIRECTORY "${LOG_ROOT}")
set(LOG_FILE "${LOG_ROOT}/${LOG_FILE_BASENAME}.part")
message(STATUS "Streaming test log to: ${LOG_FILE}")

# IMPORTANT: multiple arguments in a single variable have to be in list notation
# (;) and have to be quoted when passed.
execute_process(
    COMMAND ${WRAPPER_COMMAND} ${WRAPPER_ARGS} ${UV_RUN_ARGS} ${EXECUTABLE}
            ${EXECUTABLE_ARGS}
    WORKING_DIRECTORY ${WORKING_DIRECTORY}
    RESULT_VARIABLE EXIT_CODE
    OUTPUT_FILE "${LOG_FILE}"
    ERROR_FILE "${LOG_FILE}" COMMAND_ECHO STDOUT
)

# CTest matches PASS/FAIL/SKIP_REGULAR_EXPRESSION only against the test's
# output, so relay the log for tests having such a property.
if(ECHO_LOG)
    execute_process(COMMAND ${CMAKE_COMMAND} -E cat "${LOG_FILE}")
endif()

set(SAVE_LOG true)
set(TEST_LOG_DIR "${LOG_ROOT}")

if(TEST_COMMAND_IS_EXPECTED_TO_SUCCEED)
    if(EXIT_CODE STREQUAL "0")
        # expected: success, actual: success
        if(DEFINED ENV{CI} AND NOT OGS_CI_ALWAYS_SAVE_LOG_FILE_TO_ARTIFACTS)
            set(SAVE_LOG false)
        endif()
    else()
        # expected: success, actual: failure use default settings
    endif()
else()
    if(EXIT_CODE STREQUAL "0")
        # expected: failure, actual: success
        if(DEFINED ENV{CI})
            set(TEST_LOG_DIR
                "${LOG_ROOT}/command_succeeded_but_was_expected_to_fail"
            )
        endif()
    else()
        # expected: failure, actual: failure
        if(DEFINED ENV{CI})
            set(TEST_LOG_DIR "${LOG_ROOT}/command_failed_as_expected")
        endif()
    endif()
endif()

if(SAVE_LOG)
    file(MAKE_DIRECTORY "${TEST_LOG_DIR}")
    set(DESTINATION_LOG_FILE "${TEST_LOG_DIR}/${LOG_FILE_BASENAME}")
    file(RENAME "${LOG_FILE}" "${DESTINATION_LOG_FILE}")
    set(LOG_FILE "${DESTINATION_LOG_FILE}")
else()
    file(REMOVE "${LOG_FILE}")
endif()

if(NOT EXIT_CODE STREQUAL "0")
    if(ECHO_LOG)
        message(FATAL_ERROR "Exit code: ${EXIT_CODE}; log file: ${LOG_FILE}")
    endif()
    # The end of the output usually contains the error, without flooding CTest.
    set(LOG_TAIL_BYTES 8192)
    file(SIZE "${LOG_FILE}" LOG_SIZE)
    math(EXPR LOG_OFFSET "${LOG_SIZE} - ${LOG_TAIL_BYTES}")
    if(LOG_OFFSET LESS 0)
        set(LOG_OFFSET 0)
    endif()
    file(READ "${LOG_FILE}" LOG_TAIL OFFSET ${LOG_OFFSET}
         LIMIT ${LOG_TAIL_BYTES}
    )
    message(
        FATAL_ERROR
            "Exit code: ${EXIT_CODE}; log file: ${LOG_FILE}\n${LOG_TAIL}"
    )
endif()
