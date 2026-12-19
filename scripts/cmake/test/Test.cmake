# Find tools and data
find_program(DIFF_TOOL_PATH diff)
find_program(TIME_TOOL_PATH time)
find_program(GREP_TOOL_PATH grep)
find_program(BASH_TOOL_PATH bash)
find_program(MPIRUN_TOOL_PATH mpirun)
find_program(NUMDIFF_TOOL_PATH numdiff)

if(NOT TIME_TOOL_PATH)
    message(
        STATUS
            "time-command is required for time wrapper but was not found! All corresponding tests are disabled."
    )
endif()
if(NOT MPIRUN_TOOL_PATH)
    message(
        STATUS
            "mpirun is required for mpirun wrapper but was not found! All corresponding tests are disabled."
    )
endif()
if(NOT DIFF_TOOL_PATH)
    message(
        STATUS
            "diff-command is required for diff tester but was not found! All corresponding tests are disabled."
    )
endif()
if(NOT GREP_TOOL_PATH)
    message(
        STATUS
            "grep-command is required for memcheck tester but was not found! All corresponding tests are disabled."
    )
endif()

enable_testing() # Enable CTest

if(CMAKE_GENERATOR STREQUAL "Ninja")
    add_test(NAME cmake-external-project-cache
             COMMAND "${CMAKE_COMMAND}" -P
                     "${CMAKE_CURRENT_LIST_DIR}/ExternalProjectCache.cmake"
    )
    set_tests_properties(cmake-external-project-cache PROPERTIES LABELS default)
endif()

# processes supporting OpenMP parallel assembly
set(OGS_OPENMP_PARALLEL_ASM_PROCESSES
    ComponentTransport
    HeatConduction
    HeatTransportBHE
    HydroMechanics
    RichardsMechanics
    SmallDeformation
    TH2M
    ThermoHydroMechanics
    ThermoRichardsFlow
    ThermoRichardsMechanics
)

option(
    OGS_ENABLE_NON_OMP_TEST_VARIANTS
    "Register non-OpenMP tests in addition to OpenMP variants when both exist."
    OFF
)

include(${CMAKE_CURRENT_SOURCE_DIR}/scripts/cmake/test/TestProperties.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/scripts/cmake/test/AddTest.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/scripts/cmake/test/OgsTest.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/scripts/cmake/test/NotebookTest.cmake)

if(Python_EXECUTABLE)
    # Build frontends may remove their isolated Python environment after
    # configure.
    execute_process(
        COMMAND
            "${Python_EXECUTABLE}" -c
            "import sys; print(getattr(sys, '_base_executable', sys.executable))"
        OUTPUT_VARIABLE _test_python
        OUTPUT_STRIP_TRAILING_WHITESPACE COMMAND_ERROR_IS_FATAL ANY
    )
    add_test(
        NAME cmake-test-wrapper
        COMMAND
            "${_test_python}"
            "${PROJECT_SOURCE_DIR}/scripts/cmake/test/test_wrapper.py"
            "${CMAKE_COMMAND}" "${CMAKE_CTEST_COMMAND}" "${PROJECT_SOURCE_DIR}"
    )
    add_test(
        NAME cmake-test-notebook-logs
        COMMAND
            "${_test_python}"
            "${PROJECT_SOURCE_DIR}/scripts/cmake/test/test_notebook_logs.py"
            "${CMAKE_COMMAND}" "${CMAKE_CTEST_COMMAND}"
    )
    set_tests_properties(
        cmake-test-wrapper cmake-test-notebook-logs PROPERTIES LABELS
                                                               "default;small"
    )
endif()

# Check notebook testrunner
NotebookTest(
    NOTEBOOKFILE
    Notebooks/FailingNotebook.ci-skip.py
    RUNTIME
    2
    PROPERTIES
    WILL_FAIL
    TRUE
)

set(OGS_CTEST_LABEL_EXCLUDE "" CACHE STRING "")
string(REPLACE " " ";" _test_label_exclude_argument
               "${OGS_CTEST_LABEL_EXCLUDE}"
)

set(_ctest_parameter -T Test --force-new-ctest-process)
if(CMAKE_CONFIGURATION_TYPES)
    list(APPEND _ctest_parameter --build-config "$<CONFIGURATION>")
endif()

add_custom_target(ctest-cleanup ${CMAKE_COMMAND} -E remove -f Tests/ctest.log)

add_custom_target(
    ctest
    COMMAND ${CMAKE_COMMAND} --build ${PROJECT_BINARY_DIR}
    COMMAND ${CMAKE_CTEST_COMMAND} ${_ctest_parameter} --output-log
            Tests/ctest.log -L default ${_test_label_exclude_argument}
    DEPENDS ctest-cleanup
    USES_TERMINAL
    # Proper escaping of regexes in OGS_CTEST_LABEL_EXCLUDE, e.g. '^omp$'.
    VERBATIM
)

add_custom_target(
    ctest-large-cleanup ${CMAKE_COMMAND} -E remove -f Tests/ctest-large.log
)

add_custom_target(
    ctest-large
    COMMAND ${CMAKE_COMMAND} --build ${PROJECT_BINARY_DIR}
    COMMAND ${CMAKE_CTEST_COMMAND} ${_ctest_parameter} --output-log
            Tests/ctest-large.log -L default -L large
    DEPENDS ctest-large-cleanup
    USES_TERMINAL
)

set_directory_properties(
    PROPERTIES ADDITIONAL_MAKE_CLEAN_FILES ${PROJECT_BINARY_DIR}/Tests/Data
)

set_target_properties(
    ctest ctest-large ctest-cleanup ctest-large-cleanup PROPERTIES FOLDER
                                                                   Testing
)

file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/logs)

# Files in Testing/Notes are submitted to cdash, supply additional build info.
if(DEFINED ENV{CI_JOB_URL})
    file(
        GENERATE
        OUTPUT ${PROJECT_BINARY_DIR}/Testing/Notes/buildinfo.txt
        CONTENT "CI_JOB_URL=$ENV{CI_JOB_URL}
COMMIT_URL=$ENV{CI_PROJECT_URL}/-/commit/$ENV{CI_COMMIT_SHA}
CI_COMMIT_TIMESTAMP=$ENV{CI_COMMIT_TIMESTAMP}\n"
    )
endif()
