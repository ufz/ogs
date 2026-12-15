# Checks that the buffered OGS log and the output of child processes (vtkdiff)
# appear in order if stdout is redirected to a file.
#
# Arguments: OGS, PROJECT_FILE, OUTPUT_DIRECTORY

get_filename_component(PROJECT_DIRECTORY "${PROJECT_FILE}" DIRECTORY)
file(MAKE_DIRECTORY "${OUTPUT_DIRECTORY}")
set(LOG_FILE "${OUTPUT_DIRECTORY}/log.txt")
execute_process(
    COMMAND "${OGS}" -r "${PROJECT_DIRECTORY}" -o "${OUTPUT_DIRECTORY}"
            "${PROJECT_FILE}" OUTPUT_FILE "${LOG_FILE}"
    ERROR_FILE "${LOG_FILE}" COMMAND_ERROR_IS_FATAL ANY
)
file(READ "${LOG_FILE}" LOG)

# Fails unless the log contains both texts with the first one in front.
function(expect_before first second)
    string(FIND "${LOG}" "${first}" first_index)
    string(FIND "${LOG}" "${second}" second_index)
    if(first_index EQUAL -1 OR second_index EQUAL -1 OR first_index GREATER
                                                        second_index
    )
        message(
            FATAL_ERROR
                "Expected '${first}' (at ${first_index}) before '${second}' "
                "(at ${second_index}) in ${LOG_FILE}."
        )
    endif()
endfunction()

# 'vtkdiff --version' runs while the project file is read.
expect_before("Reading project file" "vtkdiff  version")
expect_before("---------- vtkdiff begin ----------" "Comparing data array")
