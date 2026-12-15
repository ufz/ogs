# Modified from
# https://github.com/Sbte/BuildExternalProject/commit/ce1a70996aa538aac17a6faf07db487c3a238838
function(BuildExternalProject target)
    # CACHE_KEY identifies dependencies discovered by the caller. Only forward
    # ExternalProject arguments, preserving spaces and literal CMake syntax.
    cmake_parse_arguments(PARSE_ARGV 1 arg "SKIP_FIND" "CACHE_KEY" "")
    set(arguments "")
    foreach(value IN LISTS arg_UNPARSED_ARGUMENTS)
        set(delimiter "=")
        while("${value}]" MATCHES "]${delimiter}]")
            string(APPEND delimiter "=")
        endwhile()
        string(APPEND arguments "    [${delimiter}[${value}]${delimiter}]\n")
    endforeach()

    # Two checkouts can share a build, but MPI wrappers and their underlying
    # compilers can report identical versions and must not share one.
    string(REPLACE "${PROJECT_SOURCE_DIR}" "" identity "${arguments}")
    string(
        APPEND
        identity
        ";${arg_CACHE_KEY};${CMAKE_BUILD_TYPE};${CMAKE_GENERATOR}"
        ";${CMAKE_GENERATOR_PLATFORM};${CMAKE_GENERATOR_TOOLSET};${MSVC_TOOLSET_VERSION}"
        ";${CMAKE_C_COMPILER};${CMAKE_C_COMPILER_ID};${CMAKE_C_COMPILER_VERSION}"
        ";${CMAKE_CXX_COMPILER};${CMAKE_CXX_COMPILER_ID};${CMAKE_CXX_COMPILER_VERSION}"
    )
    string(SHA256 key "${identity}")

    cmake_path(
        IS_PREFIX PROJECT_BINARY_DIR "${CPM_SOURCE_CACHE}" NORMALIZE
        local_cache
    )
    if(CPM_SOURCE_CACHE AND NOT local_cache)
        set(build_dir "${CPM_SOURCE_CACHE}/_ext/${target}/${key}")
        file(LOCK "${build_dir}/cmake.lock" GUARD FUNCTION)
    else()
        set(build_dir "${PROJECT_BINARY_DIR}/_ext/${target}")
    endif()
    set(CACHE{build_dir_${target}} TYPE INTERNAL VALUE "${build_dir}")

    # An interrupted build can leave both a wrapper and a partial install.
    # Record the key only after the install step succeeds.
    set(stamp "${build_dir}/installed.sha256")
    set(installed "")
    if(EXISTS "${stamp}")
        file(READ "${stamp}" installed)
    endif()
    if(NOT installed STREQUAL key)
        message(STATUS "Building ${target} in ${build_dir}")
        file(WRITE "${stamp}" "")
        file(
            WRITE "${build_dir}/CMakeLists.txt"
            "cmake_minimum_required(VERSION 4.2)
project(externalproject_${target} NONE)
include(ExternalProject)
ExternalProject_Add(${target}
    PREFIX \"\${CMAKE_BINARY_DIR}\"
    LOG_DOWNLOAD YES LOG_UPDATE YES LOG_PATCH YES LOG_CONFIGURE YES
    LOG_BUILD YES LOG_TEST YES LOG_INSTALL YES LOG_MERGED_STDOUTERR YES
    LOG_DIR logs
${arguments})
"
        )

        set(generator -G "${CMAKE_GENERATOR}")
        if(CMAKE_GENERATOR_PLATFORM)
            list(APPEND generator -A "${CMAKE_GENERATOR_PLATFORM}")
        endif()
        if(CMAKE_GENERATOR_TOOLSET)
            list(APPEND generator -T "${CMAKE_GENERATOR_TOOLSET}")
        endif()
        execute_process(
            COMMAND "${CMAKE_COMMAND}" ${generator}
                    "-DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}" .
            WORKING_DIRECTORY "${build_dir}" COMMAND_ERROR_IS_FATAL ANY
        )
        if(CMAKE_GENERATOR MATCHES "Visual Studio")
            set(parallel -- /m)
        endif()
        execute_process(
            COMMAND "${CMAKE_COMMAND}" --build . --config "${CMAKE_BUILD_TYPE}"
                    ${parallel} WORKING_DIRECTORY "${build_dir}"
                                                  COMMAND_ERROR_IS_FATAL ANY
        )
        file(WRITE "${stamp}" "${key}")
    endif()

    if(NOT arg_SKIP_FIND)
        list(PREPEND CMAKE_PREFIX_PATH "${build_dir}")
        find_package(${target} MODULE QUIET)
        if(NOT ${target}_FOUND)
            # A previous cache key may still be in the parent CMakeCache.
            set(${target}_DIR "${target}_DIR-NOTFOUND")
            find_package(
                ${target} CONFIG REQUIRED PATHS "${build_dir}" NO_DEFAULT_PATH
            )
        endif()
    endif()
endfunction()
