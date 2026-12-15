# C++ standard setup
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|IntelLLVM")
    set(COMPILER_IS_CLANG TRUE)
    if(CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
        set(_minimum_compiler_version ${ogs.minimum_version.apple_clang})
    else()
        set(_minimum_compiler_version ${ogs.minimum_version.clang})
    endif()
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set(COMPILER_IS_GCC TRUE)
    # The manylinux 2.28 image currently provides GCC 14.2.
    if(LINUX AND OGS_BUILD_WHEEL)
        set(_minimum_compiler_version 14.2.0)
    else()
        set(_minimum_compiler_version ${ogs.minimum_version.gcc})
    endif()
elseif(MSVC)
    set(_minimum_compiler_version ${ogs.minimum_version.msvc.compiler})
endif()

if(DEFINED _minimum_compiler_version AND CMAKE_CXX_COMPILER_VERSION
                                         VERSION_LESS _minimum_compiler_version
)
    message(
        FATAL_ERROR
            "${CMAKE_CXX_COMPILER_ID} ${_minimum_compiler_version} or newer is required. "
            "Found ${CMAKE_CXX_COMPILER_VERSION} at ${CMAKE_CXX_COMPILER}."
    )
endif()
unset(_minimum_compiler_version)

if(APPLE AND CMAKE_SYSTEM_PROCESSOR STREQUAL "arm64")
    set(APPLE_ARM TRUE)
endif()

# GNU-like compiler
if(COMPILER_IS_GCC OR COMPILER_IS_CLANG OR CMAKE_CXX_COMPILER_ID STREQUAL
                                           "Intel"
)

    # Exclude Eigen, system headers, and CPM dependencies from code coverage.
    if(OGS_COVERAGE)
        add_compile_options(
            $<$<COMPILE_LANGUAGE:CXX>:-fprofile-exclude-files=/usr/include/.*>
            $<$<COMPILE_LANGUAGE:CXX>:-fprofile-exclude-files=.*/_deps/.*>
        )
        if(CPM_SOURCE_CACHE)
            string(REPLACE "/" "\\/" cpm_cache_regex "${CPM_SOURCE_CACHE}")
            add_compile_options(
                $<$<COMPILE_LANGUAGE:CXX>:-fprofile-exclude-files=${cpm_cache_regex}/.*>
            )
        endif()
    endif()

    # Profiling
    if(OGS_PROFILE)
        if(NOT CMAKE_BUILD_TYPE STREQUAL "Release")
            message(
                STATUS "When using profiling you should set CMAKE_BUILD_TYPE \
                to Release."
            )
        endif()
        set(PROFILE_FLAGS -fno-omit-frame-pointer -O2 -DNDEBUG)
        # clang compiler does not know the following flags
        if(NOT COMPILER_IS_CLANG)
            list(APPEND PROFILE_FLAGS -fno-inline-functions-called-once
                 -fno-optimize-sibling-calls
            )
        endif()
        add_compile_options(${PROFILE_FLAGS})
        add_link_options(-pg)
    endif()

    if(OGS_CPU_ARCHITECTURE STREQUAL "generic")
        set(CPU_FLAGS -mtune=generic)
    elseif(NOT APPLE_ARM AND OGS_CPU_ARCHITECTURE)
        set(CPU_FLAGS -march=${OGS_CPU_ARCHITECTURE})
    endif()

    if(COMPILER_IS_GCC)
        add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-fext-numeric-literals>)
        # GCC versions reporting false positives from inlined Eigen code despite
        # Eigen being a SYSTEM include. Listed explicitly so that fixed future
        # versions report these warnings again. See
        # https://gitlab.opengeosys.org/ogs/ogs/-/merge_requests/5037
        set(_gcc_versions_with_eigen_false_positives
            13.3.0
            14.1.1
            14.2.1
            15.2.0
            15.2.1
            16.1.1
            16.2.1
        )
        if(CMAKE_CXX_COMPILER_VERSION IN_LIST
           _gcc_versions_with_eigen_false_positives
        )
            add_compile_options(
                $<$<COMPILE_LANGUAGE:CXX>:-Wno-array-bounds>
                $<$<COMPILE_LANGUAGE:CXX>:-Wno-stringop-overflow>
            )
            if(CMAKE_CXX_COMPILER_VERSION VERSION_LESS 15)
                add_compile_options(
                    $<$<COMPILE_LANGUAGE:CXX>:-Wno-stringop-overread>
                )
            else()
                add_compile_options(
                    $<$<COMPILE_LANGUAGE:CXX>:-Wno-maybe-uninitialized>
                )
            endif()
        endif()
        unset(_gcc_versions_with_eigen_false_positives)
        if(OGS_USE_MFRONT AND CMAKE_CXX_COMPILER_VERSION VERSION_GREATER_EQUAL
                              15
        )
            # MGIS 2.2 uses undeclared reverse-iterator members in a template.
            # GCC 15 diagnoses this in the external header via -Wtemplate-body.
            add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-Wno-template-body>)
        endif()
    endif()

    if(CMAKE_CXX_COMPILER_ID STREQUAL "Intel")
        # Use highest instruction set available on the compilation host
        # processor
        add_compile_options(-xHOST)
    endif()

    # Verify the version output as some compiler wrappers ignore -fuse-ld.
    if(NOT OGS_LINKER AND NOT CMAKE_LINKER_TYPE)
        set(_linker default)
        foreach(candidate IN ITEMS mold lld gold)
            if(OGS_BUILD_WHEEL AND candidate STREQUAL "gold")
                continue()
            endif()
            execute_process(
                COMMAND "${CMAKE_CXX_COMPILER}" -fuse-ld=${candidate}
                        -Wl,--version
                RESULT_VARIABLE _res
                OUTPUT_VARIABLE _linker_version
                ERROR_QUIET
            )
            string(TOLOWER "${_linker_version}" _linker_version)
            if(_res EQUAL 0 AND _linker_version MATCHES "${candidate}")
                set(_linker "${candidate}")
                break()
            endif()
        endforeach()
        set(CACHE{OGS_LINKER} TYPE STRING FORCE VALUE "${_linker}")
    endif()
    set(OGS_LINKER "" CACHE STRING "Preferred linker")
    set_property(CACHE OGS_LINKER PROPERTY STRINGS mold lld gold default)

    if(OGS_LINKER AND NOT OGS_LINKER STREQUAL "default")
        string(TOUPPER "${OGS_LINKER}" _linker_type)
        if(DEFINED CMAKE_CXX_USING_LINKER_${_linker_type}
           AND DEFINED CMAKE_C_USING_LINKER_${_linker_type}
        )
            set(CMAKE_LINKER_TYPE "${_linker_type}")
        else()
            # Preserve custom linker paths and toolchains without CMake
            # mappings.
            add_link_options(-fuse-ld=${OGS_LINKER})
        endif()
        message(STATUS "Using ${OGS_LINKER} linker")
    endif()
endif()

if(MSVC)
    if(MSVC_TOOLSET_VERSION LESS ${ogs.minimum_version.msvc.toolset})
        message(
            FATAL_ERROR
                "Aborting: Visual Studio ${ogs.minimum_version.msvc.year} \
            is required! Found Visual Studio with toolset version \
            ${MSVC_TOOLSET_VERSION}. See the following link for version info: \
            https://cmake.org/cmake/help/v3.16/variable/MSVC_TOOLSET_VERSION.html"
        )
    endif()
    if(OGS_CPU_ARCHITECTURE STREQUAL "native")
        set(CPU_FLAGS /favor:blend)
    elseif(OGS_CPU_ARCHITECTURE)
        set(CPU_FLAGS /favor:${OGS_CPU_ARCHITECTURE})
    endif()
    add_compile_options(
        /wd4290
        /wd4267
        /wd4996
        /bigobj
        # Disables all warnings coming from include with <>-syntax
        # https://devblogs.microsoft.com/cppblog/broken-warnings-theory/
        /experimental:external
        /external:anglebrackets
        /external:W0
    )
    add_compile_definitions(
        _CRT_SECURE_NO_WARNINGS
        _CRT_NONSTDC_NO_WARNINGS
        _CRT_XNONSTDC_NO_WARNINGS
        __restrict__=__restrict # this fixes #5
        # This fixes compile errors with std::numeric_limits<T>::min() / max()
        NOMINMAX
        BOOST_CONFIG_SUPPRESS_OUTDATED_MESSAGE # when VC is newer than Boost
    )
    add_link_options(
        "$<$<STREQUAL:$<TARGET_PROPERTY:TYPE>,EXECUTABLE>:/ignore:4099>"
    )

    # Use Multi-ToolTask scheduler
    if(NOT CMAKE_VS_GLOBALS MATCHES "(^|;)UseMultiToolTask=")
        list(APPEND CMAKE_VS_GLOBALS UseMultiToolTask=true)
    endif()
    if(NOT CMAKE_VS_GLOBALS MATCHES "(^|;)EnforceProcessCountAcrossBuilds=")
        list(APPEND CMAKE_VS_GLOBALS EnforceProcessCountAcrossBuilds=true)
    endif()
endif()

if(PROJECT_IS_TOP_LEVEL)
    include(Sanitizers)
endif()

add_compile_options(${CPU_FLAGS})
