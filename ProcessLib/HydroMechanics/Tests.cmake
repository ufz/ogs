# HydroMechanics; Small deformations, linear poroelastic (HML)

### With monolithic scheme
if (NOT (OGS_USE_MPI OR OGS_USE_LIS))
    NotebookTest(NOTEBOOKFILE HydroMechanics/StaggeredScheme/MandelCryer/mandelcryer.py
                 RUNTIME 21)
    # The notebook analyses the pre-computed output of the two
    # ConsolidationBenchmark OgsTests below (run interactively, it runs the
    # simulations itself).
    NotebookTest(NOTEBOOKFILE HydroMechanics/StaggeredScheme/ConsolidationBenchmark/consolidation_benchmark.py
                 RUNTIME 12)
    NotebookTest(NOTEBOOKFILE HydroMechanics/NodalSourceTerm/Nodal-source-test.py RUNTIME 5)
    NotebookTest(NOTEBOOKFILE HydroMechanics/FailureIndexDependentPermeability/permeability-in-EDZ.py RUNTIME 5)
    OgsTest(PROJECTFILE HydroMechanics/A2/A2.prj RUNTIME 6)
    OgsTest(PROJECTFILE HydroMechanics/AnchorSourceTerm/one_anchor.prj RUNTIME 1)
    OgsTest(PROJECTFILE HydroMechanics/EmbeddedAnchorSourceTerm/one_anchor.xml RUNTIME 1)
    OgsTest(PROJECTFILE HydroMechanics/EmbeddedAnchorSourceTerm/one_anchor_embedded.xml RUNTIME 1)
    OgsTest(PROJECTFILE HydroMechanics/EmbeddedAnchorSourceTerm/two_anchors.xml RUNTIME 1)
    OgsTest(PROJECTFILE HydroMechanics/AnchorSourceTerm/one_anchor_cube.prj RUNTIME 8)
    OgsTest(PROJECTFILE HydroMechanics/AnchorSourceTerm/two_anchors.xml RUNTIME 1)
    OgsTest(PROJECTFILE HydroMechanics/DiskDomainExcavationInTimeInterval/excavation.prj RUNTIME 6)
    OgsTest(PROJECTFILE HydroMechanics/EmbeddedFracturePermeability/cube.prj)
    OgsTest(PROJECTFILE HydroMechanics/EmbeddedFracturePermeability/square.prj)
    OgsTest(PROJECTFILE HydroMechanics/ExcavationNiches/excavation_niches.prj RUNTIME 5)
    OgsTest(PROJECTFILE HydroMechanics/FailureIndexDependentPermeability/quad_with_half_hole.prj)
    OgsTest(PROJECTFILE HydroMechanics/GroundEquilibrium/simHM_ground.prj)
    OgsTest(PROJECTFILE HydroMechanics/GroundEquilibrium/simHM_ground_python.xml)
    OgsTest(PROJECTFILE HydroMechanics/GroundEquilibrium/simHM_ground_quadBCu.xml)
    OgsTest(PROJECTFILE HydroMechanics/GroundEquilibrium/simHM_ground_quadBCu_python.xml)
    OgsTest(PROJECTFILE HydroMechanics/HydraulicDeactivation/simHM_deactivate_H.prj)
    OgsTest(PROJECTFILE HydroMechanics/HydraulicDeactivation/simHM_deactivate_H_end_time_roundoff.xml)
    OgsTest(PROJECTFILE HydroMechanics/IdealGas/flow_free_expansion/flow_free_expansion.prj)
    OgsTest(PROJECTFILE HydroMechanics/IdealGas/flow_no_strain/flow_no_strain.prj RUNTIME 11)
    OgsTest(PROJECTFILE HydroMechanics/IdealGas/flow_pressure_boundary/flow_pressure_boundary.prj)
    OgsTest(PROJECTFILE HydroMechanics/IdealGas/flow_pressure_boundary/flow_pressure_boundary_python.xml)
    OgsTest(PROJECTFILE HydroMechanics/Linear/Confined_Compression/cube_1e3.prj)
    OgsTest(PROJECTFILE HydroMechanics/Linear/Confined_Compression/square_1e2.prj RUNTIME 4)
    OgsTest(PROJECTFILE HydroMechanics/Linear/Confined_Compression/square_1e2_quad9.xml)
    OgsTest(PROJECTFILE HydroMechanics/Linear/Confined_Compression/square_1e2_tri.prj)
    OgsTest(PROJECTFILE HydroMechanics/Linear/DrainageEexcavation/HMdrainage.prj RUNTIME 119)
    OgsTest(PROJECTFILE HydroMechanics/Linear/Gravity/RotatedAroundVerticalAxis/flow_gravity.prj)
    OgsTest(PROJECTFILE HydroMechanics/Linear/Gravity/flow_gravity.prj)
    OgsTest(PROJECTFILE HydroMechanics/Linear/Unconfined_Compression_early/square_1e2_UC_early.prj)
    OgsTest(PROJECTFILE HydroMechanics/Linear/Unconfined_Compression_early/square_1e2_UC_early_python.xml)
    OgsTest(PROJECTFILE HydroMechanics/Linear/Unconfined_Compression_late/square_1e2_UC_late.xml)
    OgsTest(PROJECTFILE HydroMechanics/NodalSourceTerm/nodal_source_test.prj)
    OgsTest(PROJECTFILE HydroMechanics/OrthotropicEmbeddedFracturePermeability/disc_with_hole_anisotropic.prj)
    OgsTest(PROJECTFILE HydroMechanics/OrthotropicEmbeddedFracturePermeability/disc_with_hole_anisotropic_rotated.xml)
    OgsTest(PROJECTFILE HydroMechanics/OrthotropicEmbeddedFracturePermeability/disc_with_hole_quasiisotropic.xml)
    OgsTest(PROJECTFILE HydroMechanics/OrthotropicEmbeddedFracturePermeability/unconfined_biot.prj)
    OgsTest(PROJECTFILE HydroMechanics/OrthotropicEmbeddedFracturePermeability/x_strain_y_flow.prj)
    OgsTest(PROJECTFILE HydroMechanics/OrthotropicEmbeddedFracturePermeability/y_strain_z_flow.xml)
    OgsTest(PROJECTFILE HydroMechanics/OrthotropicEmbeddedFracturePermeability/z_strain_x_flow.xml)
    OgsTest(PROJECTFILE HydroMechanics/Principal_Stress/Hollow_Sphere/sphere.prj RUNTIME 2)
    OgsTest(PROJECTFILE HydroMechanics/Principal_Stress/Tube/tube.prj)
    OgsTest(PROJECTFILE HydroMechanics/StaggeredScheme/ConsolidationBenchmark/consolidation_benchmark.prj RUNTIME 2)
    OgsTest(PROJECTFILE HydroMechanics/StaggeredScheme/ConsolidationBenchmark/consolidation_benchmark_mono.prj RUNTIME 1)
    OgsTest(PROJECTFILE HydroMechanics/StaggeredScheme/InjectionProduction1D/InjectionProduction1D.prj)
    OgsTest(PROJECTFILE HydroMechanics/StaggeredScheme/InjectionProduction1D/InjectionProduction1DMono.prj)
    OgsTest(PROJECTFILE HydroMechanics/StaggeredScheme/InjectionProduction1D/InjectionProduction1DMono_python.prj)
    OgsTest(PROJECTFILE HydroMechanics/StaggeredScheme/InjectionProduction1D/InjectionProduction1DMono_python_Neumann.prj)
    if (OGS_USE_MFRONT)
        OgsTest(PROJECTFILE HydroMechanics/StaggeredScheme/InjectionProduction1D/InjectionProduction1D_MFront.xml)
    endif()
    OgsTest(PROJECTFILE HydroMechanics/StaggeredScheme/InjectionProduction1D/InjectionProduction1D_python.prj)
    OgsTest(PROJECTFILE HydroMechanics/StaggeredScheme/MandelCryer/MandelCryerStaggered.prj RUNTIME 16)
    # Test the staggered scheme with mass lumping for the flow equation. The
    # test patches the Richards benchmark
    # Parabolic/Richards/flow_fully_saturated.prj.
    OgsTest(PROJECTFILE HydroMechanics/StaggeredScheme/FlowFullySaturated/flow_fully_saturated_HM_staggered.xml)
    # The same test with a non-zero stabilization parameter, so that the
    # artificial storage enters the pressure equation.
    OgsTest(
        PROJECTFILE
            HydroMechanics/StaggeredScheme/FlowFullySaturated/flow_fully_saturated.prj
        PATCH_FILES
            flow_fully_saturated_HM_staggered.xml
            flow_fully_saturated_HM_staggered_fixed_stress.xml
        NAME_SUFFIX fixed_stress
    )
    OgsTest(PROJECTFILE HydroMechanics/StrainDependentPermeability/gas_loading.prj RUNTIME 12)
    OgsTest(PROJECTFILE HydroMechanics/TotalInitialStress/total_initial_stress_HM.prj RUNTIME 1)
    OgsTest(PROJECTFILE HydroMechanics/TotalInitialStress/total_initial_stress_HM_staggered.xml RUNTIME 1)
    OgsTest(
        PROJECTFILE
            HydroMechanics/TotalInitialStress/total_initial_stress_HM.prj
        PATCH_FILES
            total_initial_stress_HM_staggered.xml
            total_initial_stress_HM_staggered_compensated.xml
        NAME_SUFFIX staggered_compensated
        RUNTIME 1
    )
    OgsTest(PROJECTFILE HydroMechanics/Verification/hm1_1Dbeam.prj)
    OgsTest(PROJECTFILE HydroMechanics/Verification/hm1_2Dsquare.prj)
    OgsTest(PROJECTFILE HydroMechanics/Verification/hm1_3Dcube.prj)
    OgsTest(PROJECTFILE HydroMechanics/Verification/hm1_3Dgravity.prj)
    OgsTest(PROJECTFILE HydroMechanics/Verification/hm2_1D1bt.prj RUNTIME 7)
    OgsTest(PROJECTFILE HydroMechanics/Verification/hm2_1D2bt.prj RUNTIME 14)
    OgsTest(PROJECTFILE HydroMechanics/Verification/hm2_1Dbiot.prj RUNTIME 3)
    OgsTest(PROJECTFILE HydroMechanics/Verification/hm2_1Dcolumn1.prj RUNTIME 11)
    OgsTest(PROJECTFILE HydroMechanics/Verification/hm2_1Dcolumn2.prj RUNTIME 3)
    OgsTest(PROJECTFILE HydroMechanics/Verification/hm2_2Dmandel.prj RUNTIME 47)
    # The monolithic HM process is referenced by two process tags, i.e. by more
    # than the one process id it has.
    OgsTest(
        PROJECTFILE HydroMechanics/TotalInitialStress/total_initial_stress_HM_two_process_tags.xml
        RUNTIME 1
        PROPERTIES PASS_REGULAR_EXPRESSION "Process 'HM' is referenced by more process tags inside tag \"time_loop\" than it has process ids [(]1[)]"
    )
    if(NOT ENABLE_ASAN)
        OgsTest(PROJECTFILE HydroMechanics/Linear/Confined_Compression/square_1e2_linear.xml RUNTIME 2)
        OgsTest(PROJECTFILE HydroMechanics/ExcavationNiches/excavation_niches2.prj RUNTIME 4)
    endif()
    if(NOT WIN32 AND PODMAN_TOOL_PATH)
        NotebookTest(NOTEBOOKFILE HydroMechanics/SeabedResponse/Stationary_waves.py RUNTIME 55)
    endif()
endif()

if (OGS_USE_MPI)
    OgsTest(PROJECTFILE HydroMechanics/ParallelComputing/SimpleHM/MultiMesh/drainage.prj WRAPPER mpirun -np 2)
    OgsTest(PROJECTFILE HydroMechanics/ParallelComputing/SimpleHM/MultiMesh/drainage_staggered.prj WRAPPER mpirun -np 2)
    OgsTest(PROJECTFILE HydroMechanics/ParallelComputing/SimpleHM/SingleMesh/drainage.prj WRAPPER mpirun -np 2)
    OgsTest(PROJECTFILE HydroMechanics/ParallelComputing/SimpleHM/SingleMesh/drainage_staggered.prj WRAPPER mpirun -np 2)
    OgsTest(PROJECTFILE HydroMechanics/EmbeddedAnchorSourceTerm/one_anchor.xml RUNTIME 1
            PROPERTIES PASS_REGULAR_EXPRESSION "The EmbeddedAnchor source term has not been tested with PETSc yet.")
endif()
