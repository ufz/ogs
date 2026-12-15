# because of ogs.minimum_version variables:
#
# cmake-lint: disable=C0103,W0106

# Build dependencies via ExternalProject_Add() at configure time in
# ${PROJECT_BINARY_DIR}/_ext or in $CPM_SOURCE_CACHE/_ext
include(BuildExternalProject)

set(OGS_EXTERNAL_DEPENDENCIES_CACHE ""
    CACHE PATH "Directory containing source archives of external dependencies."
)

# An explicit archive takes precedence over system discovery. Otherwise the Git
# checkout is only used when requested or the system package is missing.
function(ogs_external_source package archive repository tag)
    option(OGS_BUILD_${package} "Build ${package} locally (use a clean cache)"
           OFF
    )
    set(path "${OGS_EXTERNAL_DEPENDENCIES_CACHE}/${archive}")
    if(OGS_EXTERNAL_DEPENDENCIES_CACHE AND EXISTS "${path}")
        set(${package}_SOURCE URL "${path}" PARENT_SCOPE)
        set(OGS_BUILD_${package} ON PARENT_SCOPE)
    else()
        set(${package}_SOURCE GIT_REPOSITORY "${repository}" GIT_TAG "${tag}"
            PARENT_SCOPE
        )
    endif()
endfunction()

set(_EXT_LIBS "")
set(_defaultCMakeArgs "-DCMAKE_INSTALL_PREFIX=<INSTALL_DIR>"
                      "-DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}"
)

if(CCACHE_EXECUTABLE AND NOT OGS_DISABLE_COMPILER_CACHE)
    list(APPEND _defaultCMakeArgs
         "-DCMAKE_C_COMPILER_LAUNCHER=${CCACHE_EXECUTABLE}"
         "-DCMAKE_CXX_COMPILER_LAUNCHER=${CCACHE_EXECUTABLE}"
    )
endif()

if(CMAKE_GENERATOR MATCHES "Ninja Multi-Config")
    message(FATAL_ERROR "${CMAKE_GENERATOR} generator is not supported for "
                        "building external dependencies."
    )
endif()

if(MSVC)
    find_program(NINJA_CMD ninja)
    if(NINJA_CMD)
        # When ninja is available use it to speed up builds
        set(_cmake_generator CMAKE_GENERATOR Ninja)
        message(STATUS "Ninja generator will be used for external projects.")
    endif()
    # MKL env setup may override compiler
    list(APPEND _defaultCMakeArgs "-DCMAKE_CXX_COMPILER=cl.exe"
         "-DCMAKE_C_COMPILER=cl.exe"
    )
else()
    list(APPEND _defaultCMakeArgs "-DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}"
         "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
    )
endif()

if(OGS_USE_MFRONT)
    ogs_external_source(
        TFEL tfel-rliv-${ogs.minimum_version.tfel-rliv}.zip
        https://github.com/${ogs.minimum_version.tfel-repo}/tfel.git
        rliv-${ogs.minimum_version.tfel-rliv}
    )
    if(NOT OGS_BUILD_TFEL AND NOT build_dir_TFEL)
        find_program(MFRONT mfront)
        if(CONDA_BUILD)
            set(TFELHOME $ENV{CONDA_PREFIX})
            set(CMAKE_REQUIRE_FIND_PACKAGE_TFEL TRUE)
        endif()
        find_package(TFEL)

        if(MFRONT AND APPLE)
            # TODO: check for version
            # ~~~
            # ➜ mfront --version
            # tfel
            # Version : 4.0.0
            # ~~~
            string(REPLACE "mfront" "" _mfront_bin_dir ${MFRONT})
            set(TFELHOME ${_mfront_bin_dir}/..)
        endif()
    endif()
    if(NOT MFRONT OR NOT TFEL_FOUND)
        set(_py_version_major_minor
            "${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}"
        )
        set(_py_boost_comp
            "python${Python_VERSION_MAJOR}${Python_VERSION_MINOR}"
        )
        find_package(
            Boost ${ogs.minimum_version.boost} COMPONENTS ${_py_boost_comp}
            QUIET
        )
        if(Boost_${_py_boost_comp}_FOUND)
            set(_tfel_cmake_args
                "-DPython_ADDITIONAL_VERSIONS=${_py_version_major_minor}"
                "-Denable-python-bindings=ON" "-Denable-numpy-support=OFF"
            )
        else()
            # Cleanup variables from previous find_package()-call
            unset(Boost_INCLUDE_DIR)
            unset(Boost_INCLUDE_DIRS)
            message(
                STATUS
                    "TFEL Python bindings disabled as Boosts Python library was not found."
            )
        endif()

        # Only one flag supported, prefer ASAN
        if(ENABLE_ASAN)
            set(_sanitize_flag -fsanitize=address)
        endif()
        if(ENABLE_UBSAN AND NOT DEFINED _sanitize_flag)
            set(_sanitize_flag -fsanitize=undefined)
        elseif(ENABLE_UBSAN AND DEFINED _sanitize_flag)
            message(STATUS "MFront: ASAN enabled only! UBSAN is off.")
        endif()
        if(DEFINED _sanitize_flag)
            foreach(var CXX EXE_LINKER SHARED_LINKER MODULE_LINKER)
                list(APPEND _tfel_cmake_args
                     "-DCMAKE_${var}_FLAGS_INIT=${_sanitize_flag}"
                )
            endforeach()
        endif()

        BuildExternalProject(
            TFEL ${TFEL_SOURCE}
            CACHE_KEY "Boost=${Boost_VERSION};${Boost_DIR};${Boost_INCLUDE_DIR}"
            CMAKE_ARGS "-DBUILD_SHARED_LIBS=OFF"
                       "-DCMAKE_POSITION_INDEPENDENT_CODE=ON"
                       "-Denable-testing=OFF"
                       ${_defaultCMakeArgs}
                       ${_tfel_cmake_args}
        )
        message(
            STATUS
                "ExternalProject_Add(): added package TFEL@rliv-${ogs.minimum_version.tfel-rliv}"
        )
        if(Boost_${_py_boost_comp}_FOUND)
            set(TFEL_WITH_PYTHON
                "${build_dir_TFEL}/lib/python${_py_version_major_minor}/site-packages"
                CACHE PATH ""
            )
        endif()
        set(TFELHOME ${build_dir_TFEL} CACHE PATH "" FORCE)
    endif()
    if(TFEL_WITH_PYTHON)
        message(STATUS "TFEL build with Python bindings. To use them:\n "
                       "  export PYTHONPATH=${TFEL_WITH_PYTHON}:$PYTHONPATH"
        )
    endif()
endif()

if(OGS_USE_PETSC)
    # Allow cross builds to bypass the MPI executable probe.
    option(FORCE_PETSC_EXECUTABLE_RUNS
           "Force CMake to accept a given PETSc configuration" ON
    )
    if(FORCE_PETSC_EXECUTABLE_RUNS)
        set(PETSC_EXECUTABLE_RUNS YES)
    endif()

    # apple clang 15 requires newer petsc, see
    # https://www.mail-archive.com/petsc-users@mcs.anl.gov/msg46980.html
    if(APPLE AND ${CMAKE_CXX_COMPILER_VERSION} GREATER_EQUAL 15)
        if(3.20.5 VERSION_GREATER ${ogs.minimum_version.petsc})
            set(ogs.minimum_version.petsc 3.20.5)
        endif()
    endif()

    # On Python 3.13 this fix is needed:
    # https://gitlab.com/petsc/petsc/-/merge_requests/7790
    if(Python_VERSION VERSION_GREATER_EQUAL 3.13)
        if(3.22.4 VERSION_GREATER ${ogs.minimum_version.petsc})
            set(ogs.minimum_version.petsc 3.22.4)
        endif()
    endif()

    ogs_external_source(
        PETSC petsc-v${ogs.minimum_version.petsc}.zip
        https://gitlab.com/petsc/petsc.git v${ogs.minimum_version.petsc}
    )
    if(NOT OGS_PETSC_CONFIG_OPTIONS)
        set(OGS_PETSC_CONFIG_OPTIONS "$ENV{OGS_PETSC_CONFIG_OPTIONS}")
    endif()
    # Accept both the space-separated CLI form and preset lists.
    if(OGS_PETSC_CONFIG_OPTIONS AND NOT OGS_PETSC_CONFIG_OPTIONS MATCHES ";")
        separate_arguments(
            OGS_PETSC_CONFIG_OPTIONS NATIVE_COMMAND
            "${OGS_PETSC_CONFIG_OPTIONS}"
        )
    endif()

    # FindPkgConfig also searches CMAKE_PREFIX_PATH, including PETSc arch dirs.
    find_package(PkgConfig REQUIRED)
    if(NOT (OGS_PETSC_CONFIG_OPTIONS OR OGS_BUILD_PETSC OR build_dir_PETSc))
        pkg_check_modules(PETSC QUIET IMPORTED_TARGET PETSc)
    endif()
    if(NOT TARGET PkgConfig::PETSC)
        message(
            STATUS
                "Using ogs-compiled PETSc. If you want to find a system "
                "installation in a non-standard path, try setting CMAKE_PREFIX_PATH to "
                "the PETSc install location, e.g.\n"
                "     cmake --preset release-petsc -DCMAKE_PREFIX_PATH=/path/to/petsc/install/arch-linux-c-opt --fresh OR\n"
                "     cmake --preset release-petsc -DCMAKE_PREFIX_PATH=\${PETSC_DIR}/\${PETSC_ARCH} --fresh"
        )
        set(_configure_opts "")
        if(NOT "--download-fc" IN_LIST OGS_PETSC_CONFIG_OPTIONS)
            list(APPEND _configure_opts --with-fc=0)
        endif()
        if(CMAKE_C_COMPILER_ID STREQUAL "GNU" AND CMAKE_C_COMPILER_VERSION
                                                  VERSION_GREATER_EQUAL 15
        )
            # PETSc 3.22's f2cblaslapack is incompatible with GCC's C23 default.
            list(APPEND _configure_opts CFLAGS=-std=gnu17)
        endif()
        set(_petsc_download_scalapack OFF)
        set(_petsc_download_scalapack_cmake_arguments OFF)
        foreach(_petsc_config_option IN LISTS OGS_PETSC_CONFIG_OPTIONS)
            if(_petsc_config_option MATCHES "^--download-scalapack(=1)?$")
                set(_petsc_download_scalapack ON)
            elseif(_petsc_config_option MATCHES
                   "^--download-scalapack-cmake-arguments="
            )
                set(_petsc_download_scalapack_cmake_arguments ON)
            endif()
        endforeach()
        if(_petsc_download_scalapack
           AND NOT _petsc_download_scalapack_cmake_arguments
        )
            list(
                APPEND
                _configure_opts
                "--download-scalapack-cmake-arguments=-DCMAKE_POLICY_VERSION_MINIMUM=3.5"
            )
        endif()
        if(APPLE)
            # fixes "error moving ...f2cblaslapack... libraries", uses newer
            # make
            list(APPEND _configure_opts --download-make)
        endif()

        BuildExternalProject(
            PETSc ${PETSC_SOURCE}
            LOG_OUTPUT_ON_FAILURE ON
            CONFIGURE_ENVIRONMENT_MODIFICATION
                PETSC_DIR=unset: CMAKE_POLICY_VERSION_MINIMUM=set:3.5
            CONFIGURE_COMMAND
                ./configure
                --prefix=<INSTALL_DIR>
                --download-f2cblaslapack=1
                --download-hypre=1
                --with-debugging=$<CONFIG:Debug>
                ${_configure_opts}
                ${OGS_PETSC_CONFIG_OPTIONS}
            BUILD_IN_SOURCE ON
            BUILD_COMMAND make -j$ENV{CMAKE_BUILD_PARALLEL_LEVEL} all
            INSTALL_COMMAND make -j$ENV{CMAKE_BUILD_PARALLEL_LEVEL} install
        )
        message(
            STATUS
                "ExternalProject_Add(): added package PETSc@${ogs.minimum_version.petsc}"
        )
        list(APPEND _EXT_LIBS PETSc)
        list(PREPEND CMAKE_PREFIX_PATH "${build_dir_PETSc}")
        pkg_check_modules(PETSC REQUIRED IMPORTED_TARGET PETSc)
    endif()
    target_compile_definitions(PkgConfig::PETSC INTERFACE USE_PETSC)

    include(CheckCXXSourceCompiles)
    unset(OGS_PETSC_HAVE_MUMPS CACHE)
    include(CMakePushCheckState)
    cmake_push_check_state(RESET)
    set(CMAKE_REQUIRED_INCLUDES "${PETSC_INCLUDE_DIRS}")
    check_cxx_source_compiles(
        "#include <petscconf.h>
         #if !defined(PETSC_HAVE_MUMPS) || !PETSC_HAVE_MUMPS
         #error PETSc was not built with MUMPS support.
         #endif
         int main() { return 0; }"
        OGS_PETSC_HAVE_MUMPS
    )
    cmake_pop_check_state()
    if(OGS_PETSC_HAVE_MUMPS)
        message(STATUS "PETSc was built with MUMPS support.")
    else()
        message(
            STATUS
                "PETSc was not built with MUMPS support. MUMPS-dependent ctests will be skipped."
        )
    endif()
endif()

if(OGS_USE_LIS)
    ogs_external_source(
        LIS lis-${ogs.minimum_version.lis}.zip
        https://github.com/anishida/lis.git ${ogs.minimum_version.lis}
    )
    if(NOT OGS_BUILD_LIS AND NOT build_dir_LIS)
        find_package(LIS)
    endif()
    if(NOT LIS_FOUND)
        if(BUILD_SHARED_LIBS)
            set(_lis_config_args --enable-shared)
        endif()
        BuildExternalProject(
            LIS ${LIS_SOURCE}
            CONFIGURE_COMMAND ./configure --enable-omp --prefix=<INSTALL_DIR>
                              ${_lis_config_args}
            BUILD_IN_SOURCE ON
            BUILD_COMMAND make -j$ENV{CMAKE_BUILD_PARALLEL_LEVEL}
            INSTALL_COMMAND make -j$ENV{CMAKE_BUILD_PARALLEL_LEVEL} install
        )
        message(
            STATUS
                "ExternalProject_Add(): added package LIS@${ogs.minimum_version.lis}"
        )
        set(LIS_ROOT "${build_dir_LIS}")
        find_package(LIS REQUIRED)
    endif()
endif()

# ZLIB
ogs_external_source(
    ZLIB zlib-${ogs.tested_version.zlib}.zip https://github.com/madler/zlib.git
    v${ogs.tested_version.zlib}
)
if(NOT OGS_BUILD_ZLIB AND NOT build_dir_ZLIB)
    find_package(ZLIB)
endif()
if(NOT ZLIB_FOUND)
    BuildExternalProject(
        ZLIB ${ZLIB_SOURCE} CMAKE_ARGS "-DCMAKE_POLICY_VERSION_MINIMUM=3.5"
                                       ${_defaultCMakeArgs}
    )
    message(
        STATUS
            "ExternalProject_Add(): added package ZLIB@${ogs.tested_version.zlib}"
    )
    if(WIN32)
        if(CMAKE_BUILD_TYPE STREQUAL "Debug")
            set(_zlib_debug_postfix "d")
        endif()
        # Remove zlib dll and corresponding lib, ZLIB_USE_STATIC_LIBS sometimes
        # does not work
        file(
            REMOVE
            ${build_dir_ZLIB}/${CMAKE_INSTALL_LIBDIR}/zlib${_zlib_debug_postfix}${CMAKE_STATIC_LIBRARY_SUFFIX}
            ${build_dir_ZLIB}/${CMAKE_INSTALL_BINDIR}/zlib${_zlib_debug_postfix}${CMAKE_SHARED_LIBRARY_SUFFIX}
        )
        set(ZLIB_USE_STATIC_LIBS "ON")
        # Force local zlib build, found netcdf-installed zlib sometimes
        set(ZLIB_LIBRARIES
            ${build_dir_ZLIB}/${CMAKE_INSTALL_LIBDIR}/zlibstatic${_zlib_debug_postfix}${CMAKE_STATIC_LIBRARY_SUFFIX}
        )
    endif()
    set(ZLIB_ROOT "${build_dir_ZLIB}")
    find_package(ZLIB REQUIRED)
    list(APPEND _EXT_LIBS ZLIB)
endif()

# HDF5
set(_hdf5_options
    "-DHDF5_GENERATE_HEADERS=OFF"
    "-DHDF5_BUILD_TOOLS=OFF"
    "-DHDF5_BUILD_EXAMPLES=OFF"
    "-DHDF5_BUILD_HL_LIB=${OGS_USE_PETSC}" # HL lib needed by MPI-enabled VTK
    "-DHDF5_BUILD_FORTRAN=OFF"
    "-DHDF5_BUILD_CPP_LIB=OFF"
    "-DHDF5_BUILD_JAVA=OFF"
    "-DBUILD_TESTING=OFF"
    "-DHDF5_ENABLE_Z_LIB_SUPPORT=ON"
)
if("ZLIB" IN_LIST _EXT_LIBS)
    list(APPEND _hdf5_options "-DZLIB_ROOT=${build_dir_ZLIB}")
    if(WIN32)
        list(APPEND _hdf5_options "-DZLIB_USE_STATIC_LIBS=ON"
             "-DZLIB_LIBRARIES=${ZLIB_LIBRARIES}"
        )
    endif()
endif()
if(OGS_USE_MPI)
    list(APPEND _hdf5_options "-DHDF5_ENABLE_PARALLEL=ON")
endif()
if(WIN32 OR HDF5_USE_STATIC_LIBRARIES)
    set(HDF5_USE_STATIC_LIBRARIES ON)
    list(APPEND _hdf5_options "-DBUILD_SHARED_LIBS=OFF")
endif()
if(APPLE)
    list(APPEND _hdf5_options
         "-DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET}"
    )
endif()

# With apple clang 15 there are errors when the cpm compiled hdf5 has a
# different version than the one bundled with vtk, see
# https://gitlab.kitware.com/vtk/vtk/-/issues/19232.
if(APPLE AND ${CMAKE_CXX_COMPILER_VERSION} GREATER_EQUAL 15)
    set(ogs.tested_version.hdf5 1.10.7)
endif()

# Building from source requires newer hdf version
string(REPLACE "." "_" HDF5_TAG ${ogs.tested_version.hdf5})

ogs_external_source(
    HDF5 hdf5-${ogs.tested_version.hdf5}.zip
    https://github.com/HDFGroup/hdf5.git hdf5-${HDF5_TAG}
)
set(HDF5_PREFER_PARALLEL ON)
if(NOT OGS_BUILD_HDF5 AND NOT build_dir_HDF5)
    find_package(HDF5 ${ogs.minimum_version.hdf5} COMPONENTS C)
endif()
if(NOT HDF5_FOUND)
    BuildExternalProject(
        HDF5 ${HDF5_SOURCE} CMAKE_ARGS ${_hdf5_options} ${_defaultCMakeArgs}
                                       ${_cmake_generator}
    )
    message(
        STATUS
            "ExternalProject_Add(): added package HDF5@${ogs.tested_version.hdf5}"
    )
    list(APPEND _EXT_LIBS HDF5)

    # Use HDF-provided install method, see ext build directory /
    # share/USING_HDF5_CMake.txt
    if(HDF5_USE_STATIC_LIBRARIES)
        set(_hdf5_LIB_TYPE STATIC) # or SHARED
    else()
        set(_hdf5_LIB_TYPE SHARED) # or SHARED
    endif()
    string(TOLOWER ${_hdf5_LIB_TYPE} _hdf5_SEARCH_TYPE)
    set(HDF5_DIR "HDF5_DIR-NOTFOUND")
    find_package(
        HDF5 REQUIRED NAMES hdf5 COMPONENTS C ${_hdf5_SEARCH_TYPE} PATHS
                                            "${build_dir_HDF5}" NO_DEFAULT_PATH
    )
    set(HDF5_INCLUDE_DIRS ${HDF5_INCLUDE_DIR})
    set(HDF5_LIBRARIES ${HDF5_C_${_hdf5_LIB_TYPE}_LIBRARY})
    set(HDF5_C_LIBRARIES ${HDF5_LIBRARIES})
    if(WIN32)
        set(HDF5_LIBRARIES ${HDF5_LIBRARIES} ${ZLIB_LIBRARIES})
    endif()
    message(STATUS "Using HDF5_LIBRARIES: ${HDF5_LIBRARIES}")
endif()

# VTK
ogs_external_source(
    VTK vtk-v${ogs.minimum_version.vtk}.tar.gz
    https://github.com/kitware/vtk.git v${ogs.minimum_version.vtk}
)
set(VTK_OPTIONS "")
foreach(index IN LISTS ogs.libraries.vtk.options)
    set(_group "ogs.libraries.vtk.options_${index}")
    if(${${_group}.condition.cmake})
        foreach(item IN LISTS ${_group}.cmake)
            list(APPEND VTK_OPTIONS "-D${${_group}.cmake_${item}}")
        endforeach()
    endif()
endforeach()
list(REMOVE_DUPLICATES VTK_OPTIONS)

# Without components VTK probes every module, including optional codecs.
set(VTK_COMPONENTS "${VTK_OPTIONS}")
list(FILTER VTK_COMPONENTS INCLUDE REGEX "^-DVTK_MODULE_ENABLE_VTK_.+=YES$")
list(TRANSFORM VTK_COMPONENTS REPLACE "^-DVTK_MODULE_ENABLE_VTK_(.+)=YES$"
                                      "\\1"
)

# Setting static libs for easier packaging. Needs PIC because the static libs
# also get linked into the ogs.OGSSimulator/OGSMesh/mpl Python extension
# modules, which are shared objects. Also needs default (non-hidden) symbol
# visibility: with hidden visibility some libstdc++ vague-linkage template
# instantiations (e.g. used by vtkLogger) end up as undefined hidden symbols,
# which ld refuses to link into a shared object
# ("... can not be used when making a shared object").
list(
    APPEND
    VTK_OPTIONS
    "-DBUILD_SHARED_LIBS=OFF"
    "-DCMAKE_POSITION_INDEPENDENT_CODE=ON"
    "-DCMAKE_CXX_VISIBILITY_PRESET=default"
    "-DCMAKE_VISIBILITY_INLINES_HIDDEN=OFF"
)
if(APPLE)
    list(APPEND VTK_OPTIONS
         "-DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET}"
    )
endif()
message(STATUS "VTK_OPTIONS: ${VTK_OPTIONS}")
if(OGS_USE_PETSC AND EXISTS ${build_dir_HDF5})
    # Use local hdf5 build
    list(APPEND VTK_OPTIONS "-DVTK_MODULE_USE_EXTERNAL_VTK_hdf5=ON"
         "-DHDF5_ROOT=${build_dir_HDF5}"
    )
endif()

# Resolve fast_float installation
function(ogs_find_fast_float_for_system_vtk)
    if(TARGET FastFloat::fast_float)
        return()
    endif()

    find_package(FastFloat 8.0.0 QUIET)
    if(TARGET FastFloat::fast_float)
        return()
    endif()

    CPMFindPackage(
        NAME fast_float
        GITHUB_REPOSITORY fastfloat/fast_float
        VERSION 8.0.0
        GIT_TAG v8.0.0
        EXCLUDE_FROM_ALL YES SYSTEM TRUE
    )
endfunction()

if(GUIX_BUILD)
    find_package(VTK REQUIRED COMPONENTS ${VTK_COMPONENTS})
elseif(NOT OGS_BUILD_VTK AND NOT build_dir_VTK AND (NOT OGS_USE_MKL
                                                    OR CONDA_BUILD)
)
    message(STATUS "Searching VTK on system with components: ${VTK_COMPONENTS}")
    ogs_find_fast_float_for_system_vtk()
    find_package(
        VTK ${ogs.minimum_version.vtk} COMPONENTS ${VTK_COMPONENTS} QUIET
    )
endif()
if(NOT VTK_FOUND)
    # Cached source archives already include platform patches.
    if("GIT_REPOSITORY" IN_LIST VTK_SOURCE)
        if(APPLE)
            set(_vtk_patch_file "${CMAKE_CURRENT_LIST_DIR}/vtk-mac.patch")
        elseif(LINUX)
            set(_vtk_patch_file
                "${CMAKE_CURRENT_LIST_DIR}/vtk-visibility.patch"
            )
        endif()
        if(_vtk_patch_file)
            file(SHA256 "${_vtk_patch_file}" _patch_hash)
            set_property(
                DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
                                          "${_vtk_patch_file}"
            )
            set(_vtk_patch CACHE_KEY "${_patch_hash}" PATCH_COMMAND git apply
                           "${_vtk_patch_file}"
            )
        endif()
    endif()

    if(OGS_BUILD_GUI)
        list(APPEND VTK_OPTIONS "-DVTK_QT_VERSION=5")
    endif()
    if(DEFINED Qt5_DIR)
        list(APPEND VTK_OPTIONS "-DQt5_DIR=${Qt5_DIR}")
    endif()

    BuildExternalProject(
        VTK ${VTK_SOURCE} CMAKE_ARGS ${VTK_OPTIONS} ${_defaultCMakeArgs}
                                     ${_vtk_patch} ${_cmake_generator}
    )
    message(
        STATUS
            "ExternalProject_Add(): added package VTK@${ogs.minimum_version.vtk}"
    )
    set(VTK_DIR "VTK_DIR-NOTFOUND")
    find_package(VTK CONFIG REQUIRED PATHS "${build_dir_VTK}" NO_DEFAULT_PATH)
    list(APPEND _EXT_LIBS VTK)
endif()

# cmake-lint: disable=C0103

# append RPATHs
foreach(lib ${_EXT_LIBS})
    set(CMAKE_BUILD_RPATH ${CMAKE_BUILD_RPATH} ${build_dir_${lib}}/lib
                          ${build_dir_${lib}}/lib64
    )
    set(${lib}_SOURCE_DIR ${build_dir_${lib}}/src/${lib})
endforeach()
