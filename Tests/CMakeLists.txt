set(CMAKE_FOLDER "Testing")
# `make test` depends on ALL
set(CMAKE_SKIP_TEST_ALL_DEPENDENCY OFF)

# testrunner ###
append_source_and_header_files(
    _sources
    _headers
    _private
    DIRECTORIES
    .
    BaseLib
    FileIO
    GeoLib
    GeoLib/IO
    MaterialLib
    MaterialLib/SolidModels
    MathLib
    MeshLib
    MeshToolsLib
    MeshGeoToolsLib
    NumLib # Preserve order?
    ParameterLib
    ProcessLib
    ProcessLib/Graph
)

# Disable Unity build for some files
if("$ENV{HOSTNAME}" MATCHES "frontend.*")
    execute_process(
        COMMAND pwd -P
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
        OUTPUT_VARIABLE _current_source_dir
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
else()
    set(_current_source_dir ${CMAKE_CURRENT_SOURCE_DIR})
endif()
set(_unity_disabled
    ${_current_source_dir}/NumLib/TestFe.cpp
    ${_current_source_dir}/NumLib/TestGradShapeFunction.cpp
    ${_current_source_dir}/NumLib/TestODEInt.cpp
    ${_current_source_dir}/NumLib/TestCoordinateMapping.cpp
)

set_source_files_properties(
    ${_unity_disabled} PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON
)

if(TARGET HeatTransportBHE)
    append_source_and_header_files(
        _sources _headers _private DIRECTORIES ProcessLib/HeatTransportBHE
    )
endif()
if(OGS_BUILD_PROCESS_TH2M)
    append_source_and_header_files(
        _sources _headers _private DIRECTORIES ProcessLib/TH2M
    )
endif()

if(OGS_BUILD_GUI)
    append_source_and_header_files(
        _sources _headers _private DIRECTORIES FileIO_Qt
    )
endif()

if(TARGET ComponentTransport)
    append_source_and_header_files(
        _sources _headers _private DIRECTORIES ProcessLib/ComponentTransport
        ChemistryLib
    )
endif()

if(OGS_BUILD_PROCESS_RichardsMechanics)
    append_source_and_header_files(
        _sources _headers _private DIRECTORIES ProcessLib/RichardsMechanics
    )
endif()

if(OGS_USE_PETSC)
    list(REMOVE_ITEM _sources NumLib/TestSerialLinearSolver.cpp)
endif()

if(OGS_USE_MFRONT)
    add_subdirectory(MaterialLib/MFront)
    append_source_and_header_files(
        _sources _headers _private DIRECTORIES MaterialLib/MFront
    )
endif()

ogs_add_executable(testrunner ${_sources})

target_sources(
    testrunner
    PRIVATE ProcessLib/Graph/TestGet.cpp ProcessLib/Graph/TestApply.cpp
            ProcessLib/Graph/TestCheckEvalOrderRT.cpp
)

target_link_libraries(
    testrunner
    PRIVATE
        ApplicationsLib
        ApplicationsFileIO
        autocheck
        gmock
        gtest
        MeshToolsLib
        MeshGeoToolsLib
        MaterialLib
        MathLib
        MeshLib
        MeshToolsLib
        NumLib
        ParameterLib
        ProcessLib
        Processes
        TestInfoLib
        VTK::FiltersGeneral
        VTK::FiltersSources
        Boost::math # TODO move OGSMFrontThermodynamicForcesView to MathLib?
        $<$<TARGET_EXISTS:LIE>:LIE>
        $<$<TARGET_EXISTS:TH2M>:TH2M>
        $<$<TARGET_EXISTS:HeatTransportBHE>:HeatTransportBHE>
        $<$<AND:$<BOOL:${OGS_USE_PETSC}>,$<TARGET_EXISTS:MPI::MPI_CXX>>:MPI::MPI_CXX>
        $<$<TARGET_EXISTS:SwmmInterface>:SwmmInterface>
        $<$<TARGET_EXISTS:InSituLib>:InSituLib>
        $<$<TARGET_EXISTS:petsc>:petsc>
        $<$<TARGET_EXISTS:Python::Python>:Python::Python>
    PUBLIC $<$<BOOL:${OGS_USE_MFRONT}>:OgsMFrontBehaviourForUnitTests>
)

target_compile_definitions(
    testrunner
    PUBLIC # Enabled elements
           OGS_MAX_ELEMENT_DIM=${OGS_MAX_ELEMENT_DIM}
           OGS_MAX_ELEMENT_ORDER=${OGS_MAX_ELEMENT_ORDER}
           $<$<BOOL:${OGS_ENABLE_ELEMENT_SIMPLEX}>:OGS_ENABLE_ELEMENT_SIMPLEX>
           $<$<BOOL:${OGS_ENABLE_ELEMENT_CUBOID}>:OGS_ENABLE_ELEMENT_CUBOID>
           $<$<BOOL:${OGS_ENABLE_ELEMENT_PRISM}>:OGS_ENABLE_ELEMENT_PRISM>
           $<$<BOOL:${OGS_ENABLE_ELEMENT_PYRAMID}>:OGS_ENABLE_ELEMENT_PYRAMID>
)

if(OGS_BUILD_GUI)
    target_compile_definitions(testrunner PUBLIC OGS_BUILD_GUI)
    target_link_libraries(
        testrunner
        PRIVATE GitInfoLib
                Qt5::Core
                Qt5::Gui
                Qt5::Xml
                Qt5::Network
                VtkVisFilter
                QtDataView
                VTK::IOImage
                pybind11::embed
    )
    if(GEOTIFF_FOUND)
        target_link_libraries(testrunner PRIVATE ${GEOTIFF_LIBRARIES})
    endif()
endif()

target_precompile_headers(
    testrunner
    PRIVATE
    [["BaseLib/Error.h"]]
    [["BaseLib/ConfigTree.h"]]
    [["BaseLib/Logging.h"]]
    <Eigen/Core>
    <gtest/gtest.h>
)

# cmake-format: off
# Add make-target tests which runs the testrunner
if(DEFINED ENV{CI} AND NOT OGS_COVERAGE)
    string(TIMESTAMP _ts "%s")
    math(EXPR _seed "(${_ts} % 99999) + 1")
    message(STATUS "testrunner seed: ${_seed}")

    list(APPEND TESTRUNNER_ADDITIONAL_ARGUMENTS
        --gtest_random_seed=${_seed} --gtest_shuffle --gtest_repeat=3)
endif()
list(APPEND TESTRUNNER_ADDITIONAL_ARGUMENTS
    -l warn
    --gtest_output=xml:./testrunner.xml)

add_custom_target(tests-cleanup ${CMAKE_COMMAND} -E remove -f testrunner.xml)

if(OGS_USE_PETSC)
    set(MPIRUN_ARGS --bind-to none)
    if("${HOSTNAME}" MATCHES "frontend.*")
        list(APPEND MPIRUN_ARGS --mca btl_openib_allow_ib 1)
    endif()
    add_custom_target(tests
        mpirun ${MPIRUN_ARGS} -np 1 $<TARGET_FILE:testrunner> ${TESTRUNNER_ADDITIONAL_ARGUMENTS} --gtest_filter=-MPI*
        COMMAND mpirun ${MPIRUN_ARGS} -np 3 $<TARGET_FILE:testrunner> ${TESTRUNNER_ADDITIONAL_ARGUMENTS} --gtest_filter=MPI*
        DEPENDS testrunner tests-cleanup
    )
else()
    add_custom_target(tests
        $<TARGET_FILE:testrunner> ${TESTRUNNER_ADDITIONAL_ARGUMENTS}
        DEPENDS testrunner tests-cleanup
    )
endif()
# cmake-format: on

unset(CMAKE_FOLDER)

add_subdirectory(Dlopen)

# Benchmark ctests call vtkdiff and xdmfdiff, dlopen ctests ogs_test_dlopen.
# Building testrunner builds them, too; otherwise these ctests fail with a
# missing executable.
foreach(tool vtkdiff xdmfdiff ogs_test_dlopen)
    if(TARGET ${tool})
        get_target_property(_imported ${tool} IMPORTED)
        if(NOT _imported)
            add_dependencies(testrunner ${tool})
        endif()
    endif()
endforeach()
