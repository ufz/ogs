# ---- OGS-6 Project ----
cmake_minimum_required(VERSION 4.2)

if(APPLE AND NOT (DEFINED CMAKE_OSX_DEPLOYMENT_TARGET
                  OR DEFINED ENV{MACOSX_DEPLOYMENT_TARGET})
)
    # Setting the deployment target to current macOS major version
    cmake_host_system_information(RESULT _os_release QUERY OS_RELEASE)
    string(REGEX MATCH "^[0-9]+" _os_release_major "${_os_release}")
    set(CMAKE_OSX_DEPLOYMENT_TARGET ${_os_release_major}.0
        CACHE STRING "Minimum macOS operating system version for deployment"
    )
endif()

project(OGS-6)

# OGS does not use C++ modules.
if(NOT DEFINED CMAKE_CXX_SCAN_FOR_MODULES)
    set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
endif()

include(scripts/cmake/CMakeSetup.cmake)
include(ParseCMakeArgs)
include(Options)

if(NOT OGS_DISABLE_COMPILER_CACHE)
    include(UseCompilerCache)
    useCompilerCache()
endif()
if(DEFINED ENV{CI})
    message(STATUS "CMake arguments: ${CMAKE_ARGS}")
endif()
include(CTest)

# ---- CMake includes ----
include(Versions)
include(GitSetup)
include(GuixSetup)

# CPM needs a source cache for patches, including MGIS in isolated pip builds.
if(NOT GUIX_BUILD AND NOT CPM_SOURCE_CACHE)
    set(_cpm_source_cache "$ENV{CPM_SOURCE_CACHE}")
    if(NOT _cpm_source_cache)
        set(_cpm_source_cache "${PROJECT_BINARY_DIR}/_deps/sources")
    endif()
    set(CPM_SOURCE_CACHE "${_cpm_source_cache}"
        CACHE PATH "Directory to download CPM dependencies" FORCE
    )
endif()
# Suppress dev-warning in CPMFindPackage(NAME Boost)
set(CMAKE_POLICY_DEFAULT_CMP0167 NEW)
include(scripts/cmake/CPM.cmake)

include(PythonSetup)
include(ProcessesSetup)
include(Functions)
include(CompilerSetup)
include(JobPools)
include(Find)
include(DependenciesExternalProject)
include(Dependencies)
include(DocumentationSetup)
if(OGS_BUILD_TESTING)
    include(test/Test)
endif()
include(Coverage)
include(CppCheck)
include(WebSetup)

set(CMAKE_LINK_LIBRARIES_ONLY_TARGETS ON)

include(packaging/Pack)

# ---- Subdirectories ----
add_subdirectory(Applications)
add_subdirectory(BaseLib)
add_subdirectory(GeoLib)
add_subdirectory(InfoLib)
add_subdirectory(MathLib)
add_subdirectory(MeshLib)
add_subdirectory(MeshToolsLib)
add_subdirectory(MeshGeoToolsLib)
add_subdirectory(NumLib)

if(_build_chemistry_lib)
    add_subdirectory(ChemistryLib)
endif()

if(OGS_BUILD_CLI OR OGS_BUILD_UTILS OR OGS_BUILD_TESTING)
    if(TARGET OgsXdmf OR Xdmf_FOUND)
        add_subdirectory(Tests/xdmfdiff)
    endif()
    add_subdirectory(ParameterLib)
    add_subdirectory(MaterialLib)
    add_subdirectory(ProcessLib)
endif()
if(OGS_BUILD_TESTING AND PROJECT_IS_TOP_LEVEL)
    add_subdirectory(Tests)
endif()

include(UnityBuildSettings)
include(GenerateEnvrcFile)
# Add an alias target to all_verify_interface_header_sets. Individual libs can
# be checked, e.g.: MathLib_verify_interface_header_sets
add_custom_target(check-headers)
add_dependencies(check-headers all_verify_interface_header_sets)
include(Features)
printEnabledProcesses()
printMKLUsage()

# Check wheel binaries
list(SORT _OGS_EXECUTABLES)
# SWMMConverter is win-only
list(REMOVE_ITEM _OGS_EXECUTABLES testrunner SWMMConverter)

if(OGS_BUILD_WHEEL)
    execute_process(
        COMMAND
            "${Python_EXECUTABLE}"
            "${PROJECT_SOURCE_DIR}/scripts/python/compare_binaries.py"
            "${_OGS_EXECUTABLES}" ECHO_OUTPUT_VARIABLE ECHO_ERROR_VARIABLE
        RESULT_VARIABLE result
    )
    if(NOT result EQUAL 0)
        message(
            FATAL_ERROR
                "Binary list comparison failed. Please update binaries_list in provide_ogs_cli_tools_via_wheel.py!"
        )
    endif()
endif()

# EIGEN_DONT_VECTORIZE is applied to Eigen3::Eigen in Dependencies.cmake. A
# later change would lead to inconsistent ABI-relevant Eigen settings.
if((EIGEN_DONT_VECTORIZE AND NOT _ogs_eigen_dont_vectorize_applied)
   OR (_ogs_eigen_dont_vectorize_applied AND NOT EIGEN_DONT_VECTORIZE)
)
    message(
        FATAL_ERROR
            "EIGEN_DONT_VECTORIZE changed from '${_ogs_eigen_dont_vectorize_applied}' "
            "to '${EIGEN_DONT_VECTORIZE}' after it has been applied to the "
            "Eigen3::Eigen target. Set it before including Dependencies.cmake."
    )
endif()

if(TARGET ogs_test_dlopen)
    # Has to come last in this top-level CMakeLists.txt to add tests for all
    # shared libraries. We pass ${Python_LIBRARIES} as additional lib(s) to
    # load, because many OGS libs (e.g. each process, because of a cyclic
    # dependency between the generic process lib and (Python) BCs) depend on
    # them and they are not explicitly linked against.
    for_each_subdir(
        "${PROJECT_SOURCE_DIR}" add_dlopen_tests ${Python_LIBRARIES}
    )
endif()
