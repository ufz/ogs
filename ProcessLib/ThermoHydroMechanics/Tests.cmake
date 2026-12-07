# ThermoHydroMechanics; Small deformation, linear poroelastic, homogeneous
if (NOT (OGS_USE_MPI OR OGS_USE_LIS))
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/verification/thm2_1Dfixd/thm2_1Dfixd.prj RUNTIME 17)
    OgsTest(PROJECTFILE ThermoHydroMechanics/A2/A2.prj RUNTIME 7)
    OgsTest(PROJECTFILE ThermoHydroMechanics/A2/A2_heating.prj RUNTIME 6)
    OgsTest(PROJECTFILE ThermoHydroMechanics/1D_freezing_column_Stefan/Stefan_problem.prj RUNTIME 5)
    OgsTest(PROJECTFILE ThermoHydroMechanics/1D_freezing_column_Stefan/Stefan_problem_Function.xml RUNTIME 5)
    OgsTest(PROJECTFILE ThermoHydroMechanics/1D_freezing_column_Stefan/Stefan_problem_staggered.xml RUNTIME 3)
    OgsTest(PROJECTFILE ThermoHydroMechanics/ColumnDeformationFreezing/TM.prj RUNTIME 13)
    OgsTest(PROJECTFILE ThermoHydroMechanics/9percentWaterFreezingExpansion/UnitSquare.prj RUNTIME 1)
    OgsTest(PROJECTFILE ThermoHydroMechanics/HT/SimpleSynthetics/deactivated_subdomain/THM_DeactivatedSubdomain.xml)
    OgsTest(
        PROJECTFILE ThermoHydroMechanics/9percentWaterFreezingExpansion/UnitSquare_staggered.xml
        RUNTIME 1
    )
    # Cross-check of the fixed-stress splitting with a non-zero stabilization
    # parameter, including its thermal term:
    # fixed_stress_stabilization_parameter 0.5 with the same monolithic
    # reference results.
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/9percentWaterFreezingExpansion/UnitSquare_fixed_stress_staggered.xml
        RUNTIME 1
    )
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/HeatTransportInStationaryFlow/WithFreezingPhase.prj RUNTIME 1)
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/StaggeredSchemeClonedFromHydroMechanics/ConsolidationBenchmark/consolidation_benchmark_THM_staggered.xml
        EXECUTABLE_ARGS -m ${Data_SOURCE_DIR}/HydroMechanics/StaggeredScheme/ConsolidationBenchmark
        RUNTIME 2
    )
    OgsTest(PROJECTFILE ThermoHydroMechanics/StaggeredSchemeClonedFromHydroMechanics/InjectionProduction1D/InjectionProduction1D_THM_staggered.xml RUNTIME 1)
    OgsTest(PROJECTFILE ThermoHydroMechanics/StaggeredSchemeClonedFromHydroMechanics/MandelCryer/MandelCryerStaggered_THM_staggered.xml RUNTIME 18)
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/StaggeredSchemeClonedFromHT/ADecovalexTHMCBasedHTExample/th_decovalex_THM.xml
        EXECUTABLE_ARGS -m ${Data_SOURCE_DIR}/Parabolic/HT/StaggeredCoupling/ADecovalexTHMCBasedHTExample
        RUNTIME 5
    )
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/StaggeredSchemeClonedFromHT/HeatTransportInStationaryFlow/HeatTransportInStationaryFlow_THM.xml
        EXECUTABLE_ARGS -m ${Data_SOURCE_DIR}/Parabolic/HT/StaggeredCoupling/HeatTransportInStationaryFlow
        RUNTIME 1
    )

    if (OGS_USE_MFRONT)
        OgsTest(PROJECTFILE ThermoHydroMechanics/MultiMaterial/DP_Ehlers/M/square_1e1_2_matIDs.prj RUNTIME 1)
        OgsTest(PROJECTFILE ThermoHydroMechanics/MultiMaterial/DP_Ehlers/M/square_1e1_2_matIDs_restart.xml RUNTIME 1)
        OgsTest(PROJECTFILE ThermoHydroMechanics/MultiMaterial/DP_Ehlers/TM/square_1e1_2_matIDs.prj RUNTIME 1)
        OgsTest(PROJECTFILE ThermoHydroMechanics/MultiMaterial/DP_Ehlers/TM/square_1e1_2_matIDs_restart.xml RUNTIME 1)
        OgsTest(PROJECTFILE ThermoHydroMechanics/MultiMaterial/DP_MCC/TM/square_1e1_2_matIDs.prj RUNTIME 1)
        OgsTest(PROJECTFILE ThermoHydroMechanics/MultiMaterial/DP_MCC/TM/square_1e1_2_matIDs_restart.xml RUNTIME 1)
        OgsTest(PROJECTFILE ThermoHydroMechanics/RestartMCC/mfront_restart_part1.prj RUNTIME 1)
        OgsTest(PROJECTFILE ThermoHydroMechanics/RestartMCC/mfront_restart_part2.xml RUNTIME 1)
    endif()
endif()
if(NOT OGS_USE_MPI)
    OgsTest(PROJECTFILE ThermoHydroMechanics/HeatingHomogeneousDomain/hex_THM.prj RUNTIME 15)
endif()

if(NOT (OGS_USE_PETSC OR OGS_USE_LIS))
    NotebookTest(NOTEBOOKFILE ThermoHydroMechanics/HeatingHomogeneousDomain/heating_homogenous_vol.py RUNTIME 20)
    NotebookTest(NOTEBOOKFILE ThermoHydroMechanics/MontTerriDeepBorehole/MontTerriDeepBorehole.py RUNTIME 20)
endif()
if(NOT (OGS_USE_MPI OR OGS_USE_LIS))
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/Square_sealed_homogeneous/square_1e0.prj)
    # ThermoHydroMechanics; Small deformation, linear poroelastic, sealed, bimaterial
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/Beam_sealed_bimaterial/square_1e2.prj RUNTIME 5)
    # Same as above, but with function instead of group based parameter for Young's modulus
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/Beam_sealed_bimaterial/square_1e2_function.xml RUNTIME 5)
    # ThermoHydroMechanics; Small deformation, linear poroelastic, unsealed, bimaterial
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/Beam_unsealed_bimaterial/square_1e2.prj RUNTIME 2)
    # ThermoHydroMechanics; Small deformation, linear poroelastic, point heat source consolidation
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/Point_injection/pointheatsource_quadratic-mesh.prj RUNTIME 6)
    # ThermoHydroMechanics; Small deformation, linear poroelastic, point heat source consolidation, linear elements for displacement
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/Point_injection/pointheatsource_linear-mesh.prj RUNTIME 3)
    # ThermoHydroMechanics; Small deformation, linear poroelastic, point heat source consolidation, variation with a volumetric source term
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/Linear/Point_injection/with-volumetric-source-term/pointheatsource_quadratic-mesh.xml
        RUNTIME 6
    )
    # ThermoHydroMechanics; Small deformation, linear poroelastic, point heat source consolidation, variation with a Python source term
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/Linear/Point_injection/with-python-source-term/pointheatsource_quadratic-mesh.xml
        RUNTIME 6
    )
endif()
if(NOT (OGS_USE_MPI OR OGS_USE_LIS))
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/anisotropic_thermal_expansivity/cube_ortho_phi0_0.xml RUNTIME 1)
endif()
# ThermoHydroMechanics; Small deformation, linear elastic, porosity!=0, anisotropic thermal expansion
if(NOT (OGS_USE_MPI OR OGS_USE_LIS))
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/anisotropic_thermal_expansivity/cube_ortho_phi0_183.xml RUNTIME 1)
endif()
if(OGS_USE_MPI)
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/anisotropic_thermal_expansivity/cube_ortho_phi0_183_petsc.xml RUNTIME 5)
endif()
if(NOT OGS_USE_MPI)
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/anisotropic_thermal_expansivity/square_ortho_phi0_0.xml RUNTIME 1)
endif()
if(NOT (OGS_USE_MPI OR OGS_USE_LIS))
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/anisotropic_thermal_expansivity/square_ortho_phi0_183.xml RUNTIME 1)
endif()
if(NOT (OGS_USE_MPI OR OGS_USE_LIS))
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/Storage/cube_incompressible_fluid.prj RUNTIME 1)
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/Storage/cube_isochoric_heat-up.prj RUNTIME 1)
    OgsTest(
        PROJECTFILE ThermoHydroMechanics/Linear/HeatTransportInStationaryFlow/HeatTransportInStationaryFlow.prj
        RUNTIME 1
    )
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/RejectedCouplingSchemeOptions/missing_coupling_scheme_type.xml
        EXECUTABLE_ARGS
            -m
            ${Data_SOURCE_DIR}/ThermoHydroMechanics/Linear/HeatTransportInStationaryFlow
        NO_TEST_DEFINITION
        PROPERTIES
            PASS_REGULAR_EXPRESSION
            "coupling scheme configuration is missing its <type> element"
    )
    # Removed coupling scheme options must abort with a fatal message that
    # names the replacement.
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/RejectedCouplingSchemeOptions/fixed_stress_over_time_step.xml
        EXECUTABLE_ARGS
            -m
            ${Data_SOURCE_DIR}/ThermoHydroMechanics/Linear/HeatTransportInStationaryFlow
        NO_TEST_DEFINITION
        PROPERTIES
            PASS_REGULAR_EXPRESSION
            "<fixed_stress_over_time_step> is removed"
    )
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/RejectedCouplingSchemeOptions/fixed_stress_over_time_step_monolithic.xml
        EXECUTABLE_ARGS
            -m
            ${Data_SOURCE_DIR}/ThermoHydroMechanics/Linear/HeatTransportInStationaryFlow
        NO_TEST_DEFINITION
        PROPERTIES
            PASS_REGULAR_EXPRESSION
            "delete it. The staggered scheme always fixes the volumetric"
    )
    # Out-of-range stabilization parameters must warn about the range.
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/RejectedCouplingSchemeOptions/out_of_range_fixed_stress_stabilization_parameter.xml
        EXECUTABLE_ARGS
            -m
            ${Data_SOURCE_DIR}/ThermoHydroMechanics/Linear/HeatTransportInStationaryFlow
        NO_TEST_DEFINITION
        PROPERTIES
            PASS_REGULAR_EXPRESSION
            "is out of reasonable range"
    )
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/RejectedCouplingSchemeOptions/unknown_coupling_scheme_type.xml
        EXECUTABLE_ARGS
            -m
            ${Data_SOURCE_DIR}/ThermoHydroMechanics/Linear/HeatTransportInStationaryFlow
        NO_TEST_DEFINITION
        PROPERTIES PASS_REGULAR_EXPRESSION "Unknown coupling scheme type"
    )
    OgsTest(PROJECTFILE ThermoHydroMechanics/BGRaCreepAndInitialStressAtIP_AREHS/arehs-salt-THM01_0.prj RUNTIME 29)
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/BGRaCreepAndInitialStressAtIP_AREHS/arehs-salt-THM01_0_staggered.xml
        RUNTIME 95
    )
    # ThermoHydroMechanics; thermo_osmosis and thermo_filtration effects, linear poroelastic, column consolidation
    OgsTest(PROJECTFILE ThermoHydroMechanics/Linear/ThermoOsmosis/Column.prj RUNTIME 9)
    OgsTest(
        PROJECTFILE ThermoHydroMechanics/Linear/ThermoOsmosis/Column.prj
        PATCH_FILES Column_with_eT.xml
        NAME_SUFFIX with_eT
        RUNTIME 9
    )
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/Linear/TH_ClassicalTransportExample/classical_transport_example.xml
        RUNTIME 1
    )
    OgsTest(
        PROJECTFILE
            ThermoHydroMechanics/Linear/TH_ClassicalTransportExample/classical_transport_example_full_upwind.prj
        RUNTIME 1
    )
endif()

# Staggered AREHS benchmark with Taylor-Hood elements on two MPI ranks. The
# partitioned meshes are generated by partmesh, which is not built without the
# utilities; the partitioning, and with it the per-rank reference files, differ
# on Mac.
if(OGS_USE_PETSC AND NOT APPLE AND TARGET partmesh)
    set(_arehs_dir ThermoHydroMechanics/BGRaCreepAndInitialStressAtIP_AREHS)
    set(_arehs_part2_dir ${Data_BINARY_DIR}/${_arehs_dir}/part2)
    AddTest(
        NAME partmesh_arehs_salt_THM_ogs2metis
        PATH ${_arehs_dir}
        WORKING_DIRECTORY ${Data_SOURCE_DIR}/${_arehs_dir}
        EXECUTABLE partmesh
        NO_OMP_VARIANT
        EXECUTABLE_ARGS -s -i arehs-salt-M_ts_1_t_1.000000.vtu
                        -o ${_arehs_part2_dir}
        PROPERTIES FIXTURES_SETUP arehs_salt_THM_metis_mesh
    )
    AddTest(
        NAME partmesh_arehs_salt_THM_2partitions
        PATH ${_arehs_dir}
        WORKING_DIRECTORY ${Data_SOURCE_DIR}/${_arehs_dir}
        EXECUTABLE partmesh
        NO_OMP_VARIANT
        EXECUTABLE_ARGS -m -n 2 -i arehs-salt-M_ts_1_t_1.000000.vtu
                        -o ${_arehs_part2_dir} --
                        geometry_bottom.vtu
                        geometry_left.vtu
                        geometry_left_top_corner.vtu
                        geometry_right.vtu
                        geometry_right_top_corner.vtu
                        geometry_top.vtu
        PROPERTIES FIXTURES_REQUIRED arehs_salt_THM_metis_mesh
                   FIXTURES_SETUP arehs_salt_THM_part2
    )
    OgsTest(
        PROJECTFILE ${_arehs_dir}/arehs-salt-THM01_0_staggered.xml
        WRAPPER mpirun -np 2
        EXECUTABLE_ARGS -m ${_arehs_part2_dir}
        RUNTIME 38
        FEATURES petsc-mumps
        PROPERTIES FIXTURES_REQUIRED arehs_salt_THM_part2
    )
endif()

if(OGS_USE_MPI)
    OgsTest(
        PROJECTFILE ThermoHydroMechanics/HeatingHomogeneousDomain/partitioned_mesh/hex_THM.prj
        WRAPPER mpirun -np 3
        RUNTIME 5
        NAME_SUFFIX ParallelFEM_HeatingHomogeneousDomain
    )
endif()

if(NOT OGS_USE_MPI)
    OgsTest(PROJECTFILE ThermoHydroMechanics/TotalInitialStress/total_initial_stress_HM.prj RUNTIME 1)
    OgsTest(PROJECTFILE ThermoHydroMechanics/TotalInitialStress/total_initial_stress_HM_staggered.xml RUNTIME 1)
endif()
