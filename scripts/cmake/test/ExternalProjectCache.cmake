# Run with cmake -P from a scratch directory. Requires Ninja, no downloads.
cmake_minimum_required(VERSION 4.2)
string(RANDOM suffix)
set(_work "${CMAKE_CURRENT_BINARY_DIR}/cache test ${suffix}")
file(
    CONFIGURE
    OUTPUT
    "${_work}/CMakeLists.txt"
    CONTENT
    [=[
cmake_minimum_required(VERSION 4.2)
project(Probe NONE)
include("@CMAKE_CURRENT_LIST_DIR@/../BuildExternalProject.cmake")
set(CPM_SOURCE_CACHE "${PROJECT_SOURCE_DIR}/cache")
BuildExternalProject(Dummy SOURCE_DIR "${PROJECT_SOURCE_DIR}/dummy"
    BUILD_ALWAYS ON CMAKE_ARGS -DCMAKE_INSTALL_PREFIX=<INSTALL_DIR> "-DVALUE=one argument" "-DBRACKET=[a]=")
]=]
    @ONLY
)
file(
    WRITE "${_work}/dummy/CMakeLists.txt"
    [=[
cmake_minimum_required(VERSION 4.2)
project(Dummy NONE)
if(NOT VALUE STREQUAL "one argument")
    message(FATAL_ERROR "Argument was split")
endif()
if(NOT BRACKET STREQUAL "[a]=")
    message(FATAL_ERROR "Argument was cut at a bracket")
endif()
if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/retry")
    file(TOUCH "${CMAKE_CURRENT_SOURCE_DIR}/retry")
    message(FATAL_ERROR "Simulated interruption")
endif()
install(CODE "file(APPEND [[${CMAKE_CURRENT_SOURCE_DIR}/installs]] x)")
]=]
)

# Probe enables no languages, so these compiler identities need no executables.
set(_configure
    "${CMAKE_COMMAND}"
    -G
    Ninja
    -S
    "${_work}"
    -B
    "${_work}/build"
)
execute_process(
    COMMAND ${_configure} -DCMAKE_C_COMPILER=serial-compiler
    RESULT_VARIABLE result OUTPUT_QUIET ERROR_QUIET
)
if(result EQUAL 0 OR NOT EXISTS "${_work}/dummy/retry")
    message(FATAL_ERROR "Expected the first configure to fail inside Dummy")
endif()

# Retry, reuse the install, then build separately with a different compiler.
foreach(compiler IN ITEMS serial-compiler serial-compiler mpi-compiler)
    execute_process(
        COMMAND ${_configure} -DCMAKE_C_COMPILER=${compiler}
                COMMAND_ERROR_IS_FATAL ANY
    )
    file(READ "${_work}/dummy/installs" installs)
    if((compiler STREQUAL "serial-compiler" AND NOT installs STREQUAL "x")
       OR (compiler STREQUAL "mpi-compiler" AND NOT installs STREQUAL "xx")
    )
        message(
            FATAL_ERROR
                "Unexpected install count for ${compiler}: '${installs}'"
        )
    endif()
endforeach()
file(REMOVE_RECURSE "${_work}")
