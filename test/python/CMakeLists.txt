foreach(seam_script bf_seam_phase_tool.py bf_seam_oracle.py test_bf_seam_oracle.py runtest_bf_seam_kernel.py)
    file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/${seam_script} DESTINATION ${CMAKE_BINARY_DIR}/test/python)
endforeach()
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/BackFlow_Seam_L4 DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
add_test(NAME BackFlow_Seam_Physics_Oracle COMMAND ${PYTHON_EXECUTABLE} test_bf_seam_oracle.py)
foreach(seam_mode canonical legacy projected canonical_real legacy_real)
    add_test(NAME BackFlow_Seam_Kernel_${seam_mode}
        COMMAND ${PYTHON_EXECUTABLE} runtest_bf_seam_kernel.py ${seam_mode})
endforeach()
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bf_seam_input.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bf_failure.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bf_replay.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bf_drift_log.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
foreach(bf_mode real complex)
    add_test(NAME BackFlow_Replay_${bf_mode}
        COMMAND ${PYTHON_EXECUTABLE} runtest_bf_replay.py ${bf_mode})
    if(MPI_FOUND)
        add_test(NAME BackFlow_Replay_${bf_mode}_mpi
            COMMAND ${PYTHON_EXECUTABLE} runtest_bf_replay.py ${bf_mode})
        set_tests_properties(BackFlow_Replay_${bf_mode}_mpi
            PROPERTIES ENVIRONMENT "MVMC_MPI_PROCS=2")
    endif()
    add_test(NAME BackFlow_Failure_${bf_mode}_ap_canonical
        COMMAND ${PYTHON_EXECUTABLE} runtest_bf_failure.py ${bf_mode} ap --force-canonical)
    if(MPI_FOUND)
        add_test(NAME BackFlow_Failure_${bf_mode}_ap_canonical_mpi
            COMMAND ${PYTHON_EXECUTABLE} runtest_bf_failure.py ${bf_mode} ap --force-canonical)
        set_tests_properties(BackFlow_Failure_${bf_mode}_ap_canonical_mpi
            PROPERTIES ENVIRONMENT "MVMC_MPI_PROCS=2")
    endif()
    foreach(bf_boundary pbc ap)
        add_test(NAME BackFlow_Failure_${bf_mode}_${bf_boundary}
            COMMAND ${PYTHON_EXECUTABLE} runtest_bf_failure.py ${bf_mode} ${bf_boundary})
        if(MPI_FOUND)
            add_test(NAME BackFlow_Failure_${bf_mode}_${bf_boundary}_mpi
                COMMAND ${PYTHON_EXECUTABLE} runtest_bf_failure.py ${bf_mode} ${bf_boundary})
            set_tests_properties(BackFlow_Failure_${bf_mode}_${bf_boundary}_mpi
                PROPERTIES ENVIRONMENT "MVMC_MPI_PROCS=2")
        endif()
    endforeach()
endforeach()
add_test(NAME BackFlow_Seam_Input_Reader COMMAND ${PYTHON_EXECUTABLE} runtest_bf_seam_input.py)
if(MPI_FOUND)
    add_test(NAME BackFlow_Seam_Input_Reader_mpi COMMAND ${PYTHON_EXECUTABLE} runtest_bf_seam_input.py)
    set_tests_properties(BackFlow_Seam_Input_Reader_mpi PROPERTIES ENVIRONMENT "MVMC_MPI_PROCS=2")
endif()
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_mode1.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_mpi.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_expert.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_invalid_expert.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/test_gc_failure_validation.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
add_test(NAME GC_FailureValidator
    COMMAND ${PYTHON_EXECUTABLE} test_gc_failure_validation.py)
set_tests_properties(GC_FailureValidator PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/gc_component_stats.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/grandcanonical_exact_oracle.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/grandcanonical_ap_oracle.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_ap.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_mp.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/grandcanonical_spin_oracle.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_spin.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/gc_spin_thresholds.json DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/grandcanonical_antiparallel_oracle.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_antiparallel.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_antiparallel_death.py
    ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_antiparallel_failure_guard.py
    ${CMAKE_CURRENT_SOURCE_DIR}/gc_antiparallel_failure.py
    DESTINATION ${CMAKE_BINARY_DIR}/test/python)
configure_file(compare_hphi_anomalous.py compare_hphi_anomalous.py COPYONLY)
foreach(ref_file manifest.json Eigenvalue.dat zvo_phys.dat zvo_AnomalousG_eigen0.dat)
    configure_file(data/GC_HPhi_CrossCheck/${ref_file} data/GC_HPhi_CrossCheck/${ref_file} COPYONLY)
endforeach()
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/compare_gc_canonical_baseline.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_projection_parser.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_sr.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_nstore_nsplit.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_nsrcg_nstore.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_srcg_no_active.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_qp_split.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_UHF.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/test_UHF_InterAll.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_expert_phys.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_expert_mpi.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_doublon_only.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_reweight.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_rescale.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/backflow_def_helper.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/bf_canonical_model.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bf.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bf_fsz.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_fsz_green_omp.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
add_test(NAME FSZ_Green_SpinIndices_omp COMMAND ${PYTHON_EXECUTABLE} runtest_fsz_green_omp.py)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/test_bf_sampler_dump_parser.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bf_projection_variants.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bf_hphi.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/hphi_sector_check.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_lanczos_expert.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_independent.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/PowerLanczosIndependent DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_lanczos_sector_ed.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_lanczos2_step1_compat.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_lanczos2_real_ed.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_lanczos2_complex_ed.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_lanczos2_heisenberg_ed.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_lanczos2_projected_ed.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_lanczos2_projection_smoke.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_lanczos_guide.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/HubbardChainLanczos_Guide DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
foreach(mode invalid_negative invalid_estimator)
    add_test(NAME Lanczos_NearZeroGuide_${mode}
        COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos_guide.py ${mode})
    set_tests_properties(Lanczos_NearZeroGuide_${mode} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
endforeach()
foreach(mode eps1e-6 eps1)
    add_test(NAME Lanczos_NearZeroGuide_${mode}
        COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos_guide.py ${mode})
    set_tests_properties(Lanczos_NearZeroGuide_${mode} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
endforeach()
if(MPI_FOUND)
    add_test(NAME Lanczos_NearZeroGuide_eps1e-6_mpi
        COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos_guide.py eps1e-6)
    set_tests_properties(Lanczos_NearZeroGuide_eps1e-6_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2")
endif()
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_absolute_krylov_classic_ed.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_absolute_krylov_production_anchor.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_absolute_krylov_profile.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_absolute_krylov_p3_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_absolute_krylov_p3_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_absolute_krylov_p3_pipeline.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/absolute_krylov_p3_manifest.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/absolute_krylov_p3_measurement_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4c_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4c_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4c_pipeline.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s3_pilot_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s3_timing_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s3_pilot_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s4_pilot_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s4_pilot_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s5_pilot_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s5_pilot_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s6_pilot_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s6_pilot_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s7_prefilter_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s7_prefilter_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s7_stage_b1_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s7_stage_b1_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s7_stage_b2_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s7_stage_b2_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s7_timing_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s7_timing_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s9_long_direct_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s9_long_direct_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s9_session_resource_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s9_session_resource_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s9_target_session_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s9_target_session_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s9_official_statistics_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s9_official_statistics_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s9_official_resource_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s9_official_resource_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s9_official_closure.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s9_official_closure.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/validate_bounded_krylov_p4s9_hardened_reparse_policy.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s9_hardened_reparse_policy.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_bounded_krylov_p4s9_hardened_comparison.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_bounded_krylov_p4s9_hardened_comparison.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/classify_power_lanczos_p4f_v4_evidence.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_gate_classification.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_power_lanczos_p5b_sensitivity.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p5b_sensitivity.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/generate_power_lanczos_p5c_direct.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p5c_direct.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4_measurement_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s3_measurement_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s4_measurement_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s5_measurement_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s6_measurement_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s7_prefilter_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s7_stage_b1_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s7_stage_b2_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s7_timing_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s9_long_direct_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s9_session_resource_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s9_target_session_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s9_official_execution_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p4s9_hardened_reparse_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_gate_classification_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p5b_sensitivity_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p5c_direct_policy.json DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_nbodyg.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/nbodyg_exact_oracle.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/nbodyinterall_exact_oracle.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_nbodyinterall_invalid.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_update_weight.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_opttrans.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/test_opttrans_output.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_version.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_real_correlation_input.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_varbin.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_multidef.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_git_hash.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_real_rbm.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_output_dir.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_greenr2k.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)

function(add_python_vmc_test model)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest.py ${model})
    set_tests_properties(${model} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test)

function(add_python_vmc_test_mode1 model)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest_mode1.py ${model})
    set_tests_properties(${model} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_mode1)

function(add_python_vmc_test_mpi model)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest_mpi.py ${model})
    set_tests_properties(${model} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
    set_property(TEST ${model} APPEND PROPERTY LABELS requires_mpi)
endfunction(add_python_vmc_test_mpi)

function(add_python_vmc_test_expert model)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest_expert.py ${model})
    set_tests_properties(${model} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_expert)

set(POWER_LANCZOS_INDEPENDENT_EXPECTATION)
if(PFAFFIAN_BLOCKED)
    set(POWER_LANCZOS_INDEPENDENT_EXPECTATION blocked)
endif()

add_test(NAME PowerLanczosIndependent_Expert
    COMMAND ${PYTHON_EXECUTABLE} runtest_power_lanczos_independent.py
    ${POWER_LANCZOS_INDEPENDENT_EXPECTATION})
set_tests_properties(PowerLanczosIndependent_Expert PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1"
    RESOURCE_LOCK "power_lanczos_independent_fixture")
add_test(NAME PowerLanczosIndependent_ConstantEnergy
    COMMAND ${PYTHON_EXECUTABLE} runtest_power_lanczos_independent.py constant
    ${POWER_LANCZOS_INDEPENDENT_EXPECTATION})
set_tests_properties(PowerLanczosIndependent_ConstantEnergy PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
if(MPI_FOUND)
    add_test(NAME PowerLanczosIndependent_ConstantEnergy_mpi
        COMMAND ${PYTHON_EXECUTABLE} runtest_power_lanczos_independent.py constant
        ${POWER_LANCZOS_INDEPENDENT_EXPECTATION})
    set_tests_properties(PowerLanczosIndependent_ConstantEnergy_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2"
        PROCESSORS 2)
endif()
add_test(NAME PowerLanczosIndependent_InvalidInput
    COMMAND ${PYTHON_EXECUTABLE} runtest_power_lanczos_independent.py invalid)
set_tests_properties(PowerLanczosIndependent_InvalidInput PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
add_test(NAME PowerLanczosIndependent_InterAll
    COMMAND ${PYTHON_EXECUTABLE} runtest_power_lanczos_independent.py interall
    ${POWER_LANCZOS_INDEPENDENT_EXPECTATION})
set_tests_properties(PowerLanczosIndependent_InterAll PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
if(MPI_FOUND)
    add_test(NAME PowerLanczosIndependent_Expert_mpi
        COMMAND ${PYTHON_EXECUTABLE} runtest_power_lanczos_independent.py
        ${POWER_LANCZOS_INDEPENDENT_EXPECTATION})
    set_tests_properties(PowerLanczosIndependent_Expert_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2"
        PROCESSORS 2
        RESOURCE_LOCK "power_lanczos_independent_fixture")
    add_test(NAME PowerLanczosIndependent_Projection_mpi
        COMMAND ${PYTHON_EXECUTABLE} runtest_power_lanczos_independent.py
        projection ${POWER_LANCZOS_INDEPENDENT_EXPECTATION})
    set_tests_properties(PowerLanczosIndependent_Projection_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2"
        PROCESSORS 2
        RESOURCE_LOCK "power_lanczos_independent_fixture")
    add_test(NAME PowerLanczosIndependent_Hybrid_mpi
        COMMAND ${PYTHON_EXECUTABLE} runtest_power_lanczos_independent.py
        hybrid ${POWER_LANCZOS_INDEPENDENT_EXPECTATION})
    set_tests_properties(PowerLanczosIndependent_Hybrid_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=4"
        PROCESSORS 4
        RESOURCE_LOCK "power_lanczos_independent_fixture")
endif()

function(add_python_vmc_test_invalid_expert model expected_error)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py ${model} "${expected_error}")
    set_tests_properties(${model} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_invalid_expert)

function(add_python_vmc_test_invalid_expert_with_updates test_name model expected_error)
    add_test(NAME ${test_name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py
        ${model} "${expected_error}" ${ARGN})
    set_tests_properties(${test_name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_invalid_expert_with_updates)

function(add_gc_invalid_test test_name expected_error)
    add_python_vmc_test_invalid_expert_with_updates(
        ${test_name} gc_invalid/base "${expected_error}" ${ARGN})
    add_python_vmc_test_invalid_expert_with_updates(
        ${test_name}_mpi gc_invalid/base "${expected_error}" ${ARGN})
    set_tests_properties(${test_name}_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2")
endfunction(add_gc_invalid_test)

function(add_gc_oracle_test test_name case_name)
    add_test(NAME ${test_name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_gc.py ${case_name})
    set_tests_properties(${test_name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
        RESOURCE_LOCK "gc_oracle_${case_name}")
    if("${case_name}" MATCHES "(^|_)mpi(_|$)")
        set_property(TEST ${test_name} APPEND PROPERTY LABELS requires_mpi)
    endif()
endfunction(add_gc_oracle_test)

function(add_python_projection_parser_test test_name mode)
    add_test(NAME ${test_name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_projection_parser.py ${mode})
    set_tests_properties(${test_name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
        RESOURCE_LOCK "projection_parser_contract")
endfunction(add_python_projection_parser_test)

function(add_python_vmc_test_expert_phys model)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest_expert_phys.py ${model})
    set_tests_properties(${model} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_expert_phys)

function(add_python_vmc_test_nbodyg model)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest_nbodyg.py ${model})
    set_tests_properties(${model} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python"
        RESOURCE_LOCK "nbodyg_${model}_workdir")
endfunction(add_python_vmc_test_nbodyg)

function(add_python_vmc_test_nbodyg_mpi test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_nbodyg.py ${model})
    set_tests_properties(${test_name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2"
        RESOURCE_LOCK "nbodyg_${model}_workdir")
endfunction(add_python_vmc_test_nbodyg_mpi)

function(add_python_nbodyg_exact_oracle test_name)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyg_exact_oracle.py ${test_name})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
endfunction(add_python_nbodyg_exact_oracle)

function(add_python_nbodyg_generated_check test_name omp_threads)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyg_exact_oracle.py ${test_name})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}")
endfunction(add_python_nbodyg_generated_check)

function(add_python_nbodyg_config_oracle test_name)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyg_exact_oracle.py ${test_name})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_NBODY_ORACLE_DUMP=backflow_nbody_oracle.dat;MVMC_BF_FSZ_GREEN_REBUILD_CHECK=1;MVMC_BF_FSZ_PF_UPDATE_CHECK=1")
endfunction(add_python_nbodyg_config_oracle)

function(add_python_nbodyg_config_oracle_omp test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyg_exact_oracle.py ${model})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;MVMC_BF_NBODY_ORACLE_DUMP=backflow_nbody_oracle.dat;MVMC_BF_NBODY_TEST_WORK_SUFFIX=_${test_name};MVMC_BF_FSZ_GREEN_REBUILD_CHECK=1;MVMC_BF_FSZ_PF_UPDATE_CHECK=1")
endfunction(add_python_nbodyg_config_oracle_omp)

function(add_python_nbodyg_config_oracle_mpi test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyg_exact_oracle.py ${model})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_BF_NBODY_ORACLE_DUMP=backflow_nbody_oracle.dat;MVMC_BF_NBODY_TEST_WORK_SUFFIX=_${test_name};MVMC_BF_FSZ_GREEN_REBUILD_CHECK=1;MVMC_BF_FSZ_PF_UPDATE_CHECK=1")
endfunction(add_python_nbodyg_config_oracle_mpi)

function(add_python_nbodyg_invalid test_name expected_error)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyg_exact_oracle.py ${test_name} --expect-error "${expected_error}")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
endfunction(add_python_nbodyg_invalid)

function(add_python_nbodyg_invalid_mpi test_name expected_error)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyg_exact_oracle.py ${test_name} --expect-error "${expected_error}")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2")
endfunction(add_python_nbodyg_invalid_mpi)

function(add_python_nbodyinterall_exact_oracle test_name)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyinterall_exact_oracle.py ${test_name})
    set_tests_properties(${test_name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1"
        RESOURCE_LOCK "nbodyinterall_${test_name}_workdir")
endfunction(add_python_nbodyinterall_exact_oracle)

function(add_python_nbodyinterall_generated_check test_name omp_threads)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyinterall_exact_oracle.py ${test_name})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}")
endfunction(add_python_nbodyinterall_generated_check)

function(add_python_nbodyinterall_generated_check_omp test_name model omp_threads)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyinterall_exact_oracle.py ${model})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads};OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;MVMC_BF_NBODY_TEST_WORK_SUFFIX=_${test_name}")
endfunction(add_python_nbodyinterall_generated_check_omp)

function(add_python_nbodyinterall_config_oracle test_name)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyinterall_exact_oracle.py ${test_name})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_NBODY_ORACLE_DUMP=backflow_nbody_oracle.dat;MVMC_BF_FSZ_GREEN_REBUILD_CHECK=1;MVMC_BF_FSZ_PF_UPDATE_CHECK=1")
endfunction(add_python_nbodyinterall_config_oracle)

function(add_python_nbodyinterall_config_oracle_omp test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyinterall_exact_oracle.py ${model})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;MVMC_BF_NBODY_ORACLE_DUMP=backflow_nbody_oracle.dat;MVMC_BF_NBODY_TEST_WORK_SUFFIX=_${test_name};MVMC_BF_FSZ_GREEN_REBUILD_CHECK=1;MVMC_BF_FSZ_PF_UPDATE_CHECK=1")
endfunction(add_python_nbodyinterall_config_oracle_omp)

function(add_python_nbodyinterall_config_oracle_mpi test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyinterall_exact_oracle.py ${model})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_BF_NBODY_ORACLE_DUMP=backflow_nbody_oracle.dat;MVMC_BF_NBODY_TEST_WORK_SUFFIX=_${test_name};MVMC_BF_FSZ_GREEN_REBUILD_CHECK=1;MVMC_BF_FSZ_PF_UPDATE_CHECK=1")
endfunction(add_python_nbodyinterall_config_oracle_mpi)

function(add_python_nbodyinterall_mpi test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} nbodyinterall_exact_oracle.py ${model})
    set_tests_properties(${test_name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2"
        RESOURCE_LOCK "nbodyinterall_${model}_workdir")
endfunction(add_python_nbodyinterall_mpi)

function(add_python_nbodyinterall_invalid test_name expected_error)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_nbodyinterall_invalid.py ${test_name} "${expected_error}")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_nbodyinterall_invalid)

function(add_python_vmc_test_expert_phys_mpi test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_expert_phys.py ${model})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2")
endfunction(add_python_vmc_test_expert_phys_mpi)

function(add_python_vmc_test_expert_mpi model)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest_expert_mpi.py ${model})
    set_tests_properties(${model} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
    set_property(TEST ${model} APPEND PROPERTY LABELS requires_mpi)
endfunction(add_python_vmc_test_expert_mpi)

function(add_python_vmc_test_doublon_only model)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest_doublon_only.py ${model})
    set_tests_properties(${model} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_doublon_only)

function(add_python_vmc_test_lanczos_expert model)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos_expert.py ${model})
    set_tests_properties(${model} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_lanczos_expert)

function(add_python_vmc_test_lanczos_sector_ed test_name)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos_sector_ed.py)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_lanczos_sector_ed)

function(add_python_vmc_test_doublon_only_mpi test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_doublon_only.py ${model})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2")
endfunction(add_python_vmc_test_doublon_only_mpi)

function(add_python_vmc_test_reweight test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_reweight.py ${model})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_reweight)


function(add_python_vmc_test_sr model)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest_sr.py ${model})
    set_tests_properties(${model} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_sr)

function(add_python_vmc_test_rescale test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_rescale.py ${model})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_rescale)

function(add_python_backflow_helper_test test_name)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} backflow_def_helper.py --self-test)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_backflow_helper_test)

function(add_python_vmc_test_bf test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_bf)

function(add_python_vmc_test_bf_lanczos test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --lanczos-mode 1 --compare-no-bf-lanczos)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_LANCZOS_ORACLE_DUMP=1;MVMC_BF_TEST_WORK_SUFFIX=_${test_name}")
endfunction(add_python_vmc_test_bf_lanczos)

function(add_python_vmc_test_bf_lanczos_mpi test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --lanczos-mode 1 --compare-no-bf-lanczos)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_LANCZOS_ORACLE_DUMP=1;MVMC_BF_TEST_WORK_SUFFIX=_${test_name}")
endfunction(add_python_vmc_test_bf_lanczos_mpi)

function(add_python_vmc_test_bf_lanczos_nonidentity test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --lanczos-mode 1 --use-nonidentity-init --lanczos-samples 128)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_${test_name}")
endfunction(add_python_vmc_test_bf_lanczos_nonidentity)

function(add_python_vmc_test_bf_lanczos_invalid test_name model mode expected_error)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --lanczos-mode ${mode} --expect-error "${expected_error}")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_${test_name}")
endfunction(add_python_vmc_test_bf_lanczos_invalid)

function(add_python_vmc_test_bf_invalid test_name model expected_error)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-error "${expected_error}")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_bf_invalid)

function(add_python_vmc_test_bf_fsz test_name)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf_fsz.py ${test_name})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_bf_fsz)

function(add_python_vmc_test_bf_fsz_mpi test_name)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf_fsz.py ${test_name})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2;OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_bf_fsz_mpi)

function(add_python_vmc_test_bf_fsz_mpi_procs test_name mpi_procs)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf_fsz.py ${test_name})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=${mpi_procs};OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_bf_fsz_mpi_procs)

function(add_python_vmc_test_bf_fsz_omp test_name omp_threads)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf_fsz.py ${test_name})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads};OMP_NESTED=true;OMP_MAX_ACTIVE_LEVELS=2")
endfunction(add_python_vmc_test_bf_fsz_omp)

function(add_python_vmc_test_bf_fsz_omp_nested_off test_name omp_threads)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf_fsz.py ${test_name})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads};OMP_NESTED=false;OMP_MAX_ACTIVE_LEVELS=1")
endfunction(add_python_vmc_test_bf_fsz_omp_nested_off)

function(add_python_vmc_test_bf_compact test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --compact-backflow)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_bf_compact)

function(add_python_vmc_test_bf_nqp test_name model nqp_full)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_bf_nqp)

function(add_python_vmc_test_bf_mpi_nqp test_name model nqp_full)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2;OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_bf_mpi_nqp)

function(add_python_vmc_test_bf_omp_nqp test_name model omp_threads nqp_full)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}")
endfunction(add_python_vmc_test_bf_omp_nqp)

function(add_python_vmc_test_bf_energy_omp_nqp test_name model omp_threads nqp_full)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full} --compare-no-bf-energy)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}")
endfunction(add_python_vmc_test_bf_energy_omp_nqp)

function(add_python_vmc_test_bf_energy_mpi_nqp test_name model nqp_full)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full} --compare-no-bf-energy)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2;OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_bf_energy_mpi_nqp)

function(add_python_vmc_test_bf_energy_mpi_nqp_nsplit test_name model nqp_full nsplit_size)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full} --compare-no-bf-energy --set-nsplit-size ${nsplit_size})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=${nsplit_size};OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_bf_energy_mpi_nqp_nsplit)

function(add_python_vmc_test_bf_energy_clean_omp_nqp test_name model omp_threads nqp_full)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full} --compare-no-bf-energy --reject-output "StcOpt:" --reject-output "Error:" --reject-output "error:" --reject-output "warning:" --reject-output "waring:")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads};MVMC_BF_TEST_WORK_SUFFIX=_${test_name}")
endfunction(add_python_vmc_test_bf_energy_clean_omp_nqp)

function(add_python_vmc_test_bf_gradient_omp_nqp test_name model omp_threads nqp_full)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full} --compare-no-bf-gradient)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}")
endfunction(add_python_vmc_test_bf_gradient_omp_nqp)

function(add_python_vmc_test_bf_projbf_fd_omp_nqp test_name model omp_threads nqp_full)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full} --compare-proj-bf-finite-diff)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}")
endfunction(add_python_vmc_test_bf_projbf_fd_omp_nqp)

function(add_python_vmc_test_bf_twobodyg_omp_nqp test_name model omp_threads nqp_full)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full} --compare-no-bf-twobodyg)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}")
endfunction(add_python_vmc_test_bf_twobodyg_omp_nqp)

function(add_python_vmc_test_bf_twobodyg_mpi test_name model nqp_full)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full} --compare-no-bf-twobodyg)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2")
endfunction(add_python_vmc_test_bf_twobodyg_mpi)

function(add_python_vmc_test_bf_twobodygex_omp_nqp test_name model omp_threads nqp_full)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full} --compare-no-bf-twobodygex)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}")
endfunction(add_python_vmc_test_bf_twobodygex_omp_nqp)

function(add_python_vmc_test_bf_twobodygex_mpi test_name model nqp_full)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-nqp-full ${nqp_full} --compare-no-bf-twobodygex)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2")
endfunction(add_python_vmc_test_bf_twobodygex_mpi)

function(add_python_vmc_test_bf_invalid_custom test_name model expected_error)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --custom-backflow --expect-error "${expected_error}")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_bf_invalid_custom)

function(add_python_vmc_test_bf_green2_l6 test_name model omp_threads all_complex_flag)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --check-bf-green2-bruteforce --keep-twobodyg --use-nonidentity-init --expect-all-complex-flag ${all_complex_flag})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}" RESOURCE_LOCK "bf_green2_${model}_workdir")
endfunction(add_python_vmc_test_bf_green2_l6)

function(add_python_vmc_test_bf_sampler_rebuild test_name model omp_threads sparse_range expect_low)
    if(${sparse_range} GREATER 0)
        set(_sparse_args --sparse-orbital-range ${sparse_range})
    else()
        set(_sparse_args)
    endif()
    if(expect_low)
        set(_low_args --expect-low-count-adds)
    else()
        set(_low_args)
    endif()
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --check-bf-sampler-rebuild --use-nonidentity-init ${_sparse_args} ${_low_args} --reject-output "Error:" --reject-output "error:")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}" RESOURCE_LOCK "bf_sampler_${model}_workdir")
endfunction(add_python_vmc_test_bf_sampler_rebuild)

# MPI regression for the sampler rebuild oracle: 2 ranks. nsplit=2 puts both
# ranks in one sampling communicator so the QP range is split (with NQPFull=1
# one rank owns zero projections); nsplit=1 gives two single-rank
# communicators that both own the full range. Every rank must write its own
# "<dump>.rank<world rank>" file with a consistent local QP layout.
function(add_python_vmc_test_bf_sampler_rebuild_mpi test_name model nsplit_size expect_zero_qp)
    if(expect_zero_qp)
        set(_zero_args --expect-zero-qp-rank)
    else()
        set(_zero_args)
    endif()
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --check-bf-sampler-rebuild --use-nonidentity-init --sparse-orbital-range 2 --expect-low-count-adds --set-nsplit-size ${nsplit_size} --expect-sampler-ranks 2 ${_zero_args} --reject-output "Error:" --reject-output "error:")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;MVMC_MPI_PROCS=2" RESOURCE_LOCK "bf_sampler_${model}_workdir")
endfunction(add_python_vmc_test_bf_sampler_rebuild_mpi)

function(add_python_vmc_test_bf_green2_bruteforce test_name model omp_threads all_complex_flag)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --check-bf-green2-bruteforce --use-nonidentity-init --expect-all-complex-flag ${all_complex_flag})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}")
endfunction(add_python_vmc_test_bf_green2_bruteforce)

function(add_python_vmc_test_bf_nbody_components test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --check-bf-nbody-components --use-nonidentity-init)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_bf_nbody_components)

function(add_python_vmc_test_bf_nbody_components_mpi_nsplit test_name model mpi_procs nsplit_size)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --check-bf-nbody-components --use-nonidentity-init --set-nsplit-size ${nsplit_size})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=${mpi_procs}")
endfunction(add_python_vmc_test_bf_nbody_components_mpi_nsplit)

function(add_python_vmc_test_bf_nbody_dispatch test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --check-bf-nbody-dispatch --use-nonidentity-init)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_bf_nbody_dispatch)

function(add_python_vmc_test_bf_nbody_state test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --check-bf-nbody-state --use-nonidentity-init)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_bf_nbody_state)

function(add_python_vmc_test_bf_nbody_failure test_name model mode)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --inject-bf-nbody-failure ${mode} --use-nonidentity-init)
    set_tests_properties(${test_name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1"
        RESOURCE_LOCK "bf_nbody_failure_${model}_${mode}_workdir")
endfunction(add_python_vmc_test_bf_nbody_failure)

function(add_python_vmc_test_bf_nbody_failure_mpi test_name model mode)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --inject-bf-nbody-failure ${mode} --use-nonidentity-init)
    set_tests_properties(${test_name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2;OMP_NUM_THREADS=1"
        RESOURCE_LOCK "bf_nbody_failure_${model}_${mode}_workdir")
endfunction(add_python_vmc_test_bf_nbody_failure_mpi)

function(add_python_vmc_test_bf_real_complex_nonidentity test_name real_model complex_model omp_threads)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${real_model} --compare-real-complex-nonidentity ${complex_model} --reject-output "Error:" --reject-output "error:")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}")
endfunction(add_python_vmc_test_bf_real_complex_nonidentity)

function(add_python_vmc_test_bf_opt_output_restart test_name model omp_threads)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --check-opt-output-restart --reject-output "Error:" --reject-output "error:")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}")
endfunction(add_python_vmc_test_bf_opt_output_restart)

function(add_python_vmc_test_bf_nonidentity_ncond test_name model ncond omp_threads)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --use-nonidentity-init --set-ncond ${ncond} --reject-output "Error:" --reject-output "error:")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${omp_threads}")
endfunction(add_python_vmc_test_bf_nonidentity_ncond)

function(add_python_vmc_test_bf_nonidentity_ncond_mpi test_name model ncond)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --use-nonidentity-init --set-ncond ${ncond} --reject-output "Error:" --reject-output "error:")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2;OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_bf_nonidentity_ncond_mpi)

function(add_python_vmc_test_bf_nonidentity_mpi test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --use-nonidentity-init --reject-output "Error:" --reject-output "error:")
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2;OMP_NUM_THREADS=1")
endfunction(add_python_vmc_test_bf_nonidentity_mpi)

function(add_python_vmc_test_bf_mpi test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2")
endfunction(add_python_vmc_test_bf_mpi)

function(add_python_vmc_test_bf_projection_variants test_name mode)
    add_test(NAME ${test_name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_bf_projection_variants.py ${mode})
    set_tests_properties(${test_name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_${test_name}"
        RESOURCE_LOCK "bf_projection_variants_${test_name}")
endfunction(add_python_vmc_test_bf_projection_variants)

function(add_python_vmc_test_invalid_bf model expected_error)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model} --expect-error "${expected_error}")
    set_tests_properties(${model} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_vmc_test_invalid_bf)


function(add_python_uhf_test model)
    add_test(NAME ${model} COMMAND ${PYTHON_EXECUTABLE} runtest_UHF.py ${model})
    set_tests_properties(${model} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
endfunction(add_python_uhf_test)

# Suppress warnings about PythonInterp package.
# TODO: replace it with find_package(Python3 REQUIRED
#cmake_policy(SET CMP0148 OLD)
find_package(PythonInterp 3.6 REQUIRED)

add_test(NAME UpdateWeight_E2E
    COMMAND ${PYTHON_EXECUTABLE} runtest_update_weight.py)
set_tests_properties(UpdateWeight_E2E PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1"
    RESOURCE_LOCK "update_weight_e2e_workdir")
if(MPI_FOUND)
    add_test(NAME UpdateWeight_E2E_MPI
        COMMAND ${PYTHON_EXECUTABLE} runtest_update_weight.py)
    set_tests_properties(UpdateWeight_E2E_MPI PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2"
        RESOURCE_LOCK "update_weight_e2e_workdir")
endif()

add_test(NAME OptTrans_OutputValidation
    COMMAND ${PYTHON_EXECUTABLE} test_opttrans_output.py)

add_test(NAME OptTrans_WeightOptimization
    COMMAND ${PYTHON_EXECUTABLE} runtest_opttrans.py)
set_tests_properties(OptTrans_WeightOptimization PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python"
    RESOURCE_LOCK "opttrans_e2e_workdir")
if(MPI_FOUND)
    add_test(NAME OptTrans_WeightOptimization_MPI
        COMMAND ${PYTHON_EXECUTABLE} runtest_opttrans.py)
    set_tests_properties(OptTrans_WeightOptimization_MPI PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2"
        RESOURCE_LOCK "opttrans_e2e_workdir")
endif()

add_test(NAME AbsoluteKrylovProfile_AuditParity
    COMMAND ${PYTHON_EXECUTABLE} runtest_absolute_krylov_profile.py
            $<TARGET_FILE:absolute_krylov_profile_driver>)
set_tests_properties(AbsoluteKrylovProfile_AuditParity PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
add_test(NAME AbsoluteKrylovP3Evidence_Math
    COMMAND ${PYTHON_EXECUTABLE} runtest_absolute_krylov_p3_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/absolute_krylov_p3_measurement_policy.json)
set_tests_properties(AbsoluteKrylovP3Evidence_Math PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME AbsoluteKrylovP3Evidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE} runtest_absolute_krylov_p3_pipeline.py
            ${CMAKE_BINARY_DIR}/test/python/data/absolute_krylov_p3_measurement_policy.json
            ${CMAKE_SOURCE_DIR})
set_tests_properties(AbsoluteKrylovP3Evidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4CEvidence_Math
    COMMAND ${PYTHON_EXECUTABLE} runtest_bounded_krylov_p4c_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4_measurement_policy.json)
set_tests_properties(BoundedKrylovP4CEvidence_Math PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4CEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE} runtest_bounded_krylov_p4c_pipeline.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4_measurement_policy.json
            ${CMAKE_SOURCE_DIR})
set_tests_properties(BoundedKrylovP4CEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4SMarkovEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE} runtest_bounded_krylov_p4s_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4_measurement_policy.json
            ${CMAKE_SOURCE_DIR})
set_tests_properties(BoundedKrylovP4SMarkovEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S3PilotEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s3_pilot_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s3_measurement_policy.json)
set_tests_properties(BoundedKrylovP4S3PilotEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S4PilotEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s4_pilot_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s4_measurement_policy.json)
set_tests_properties(BoundedKrylovP4S4PilotEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S5PilotEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s5_pilot_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s5_measurement_policy.json)
set_tests_properties(BoundedKrylovP4S5PilotEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S6PilotEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s6_pilot_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s6_measurement_policy.json)
set_tests_properties(BoundedKrylovP4S6PilotEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S7PrefilterEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s7_prefilter_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s7_prefilter_policy.json)
set_tests_properties(BoundedKrylovP4S7PrefilterEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S7StageB1Evidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s7_stage_b1_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s7_stage_b1_policy.json)
set_tests_properties(BoundedKrylovP4S7StageB1Evidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S7StageB2Evidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s7_stage_b2_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s7_stage_b2_policy.json)
set_tests_properties(BoundedKrylovP4S7StageB2Evidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S7TimingEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s7_timing_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s7_timing_policy.json)
set_tests_properties(BoundedKrylovP4S7TimingEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S9LongDirectEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s9_long_direct_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s9_long_direct_policy.json)
set_tests_properties(BoundedKrylovP4S9LongDirectEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S9SessionResourceEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s9_session_resource_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s9_session_resource_policy.json)
set_tests_properties(BoundedKrylovP4S9SessionResourceEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S9TargetSessionEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s9_target_session_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s9_target_session_policy.json)
set_tests_properties(BoundedKrylovP4S9TargetSessionEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S9OfficialStatisticsEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s9_official_statistics_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s9_official_execution_policy.json)
set_tests_properties(BoundedKrylovP4S9OfficialStatisticsEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S9OfficialResourceEvidence_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s9_official_resource_evidence.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s9_official_execution_policy.json
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s9_session_resource_policy.json
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s9_target_session_policy.json)
set_tests_properties(BoundedKrylovP4S9OfficialResourceEvidence_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S9OfficialClosure_Pipeline
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s9_official_closure.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s9_official_execution_policy.json)
set_tests_properties(BoundedKrylovP4S9OfficialClosure_Pipeline PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S9HardenedReparsePolicy
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s9_hardened_reparse_policy.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s9_hardened_reparse_policy.json
            ${CMAKE_SOURCE_DIR})
set_tests_properties(BoundedKrylovP4S9HardenedReparsePolicy PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME BoundedKrylovP4S9HardenedComparison
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_bounded_krylov_p4s9_hardened_comparison.py
            ${CMAKE_BINARY_DIR}/test/python/data/power_lanczos_p4s9_hardened_reparse_policy.json
            ${CMAKE_SOURCE_DIR})
set_tests_properties(BoundedKrylovP4S9HardenedComparison PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
if(MPI_FOUND)
    add_test(NAME AbsoluteKrylovProfile_AuditParity_Rank2_mpi
        COMMAND ${PYTHON_EXECUTABLE} runtest_absolute_krylov_profile.py
                $<TARGET_FILE:absolute_krylov_profile_driver>)
    set_tests_properties(AbsoluteKrylovProfile_AuditParity_Rank2_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        PROCESSORS 2)
endif()

add_test(NAME AbsoluteKrylovProductionAnchor
    COMMAND ${PYTHON_EXECUTABLE}
            runtest_absolute_krylov_production_anchor.py
            $<TARGET_FILE:absolute_krylov_classic_ed_driver>)
set_tests_properties(AbsoluteKrylovProductionAnchor PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
    RESOURCE_LOCK "absolute_krylov_production_anchor")
if(MPI_FOUND)
    add_test(NAME AbsoluteKrylovProductionAnchor_Rank2_mpi
        COMMAND ${PYTHON_EXECUTABLE}
                runtest_absolute_krylov_production_anchor.py
                $<TARGET_FILE:absolute_krylov_classic_ed_driver>)
    set_tests_properties(AbsoluteKrylovProductionAnchor_Rank2_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        PROCESSORS 2
        RESOURCE_LOCK "absolute_krylov_production_anchor_mpi")
endif()

set(python_test_vmc_model
  HeisenbergChain
  HeisenbergChain_cmp
  HeisenbergChain_fsz
  HubbardChain
  HubbardChain_cmp
  HubbardChain_fsz
  HubbardTetragonal
  HubbardTetragonal_MomentumProjection
  KondoChain
  KondoChain_cmp
  KondoChain_fsz
  KondoChain_Stot1_cmp
)

set(python_test_vmc_model_mpi
  HeisenbergChain_mpi
  HeisenbergChain_cmp_mpi
  HeisenbergChain_fsz_mpi
  HubbardChain_mpi
  HubbardChain_cmp_mpi
  HubbardChain_fsz_mpi
  HubbardTetragonal_mpi
  HubbardTetragonal_MomentumProjection_mpi
  KondoChain_mpi
  KondoChain_cmp_mpi
  KondoChain_fsz_mpi
  KondoChain_Stot1_cmp_mpi
)

set(python_test_vmc_model_expert_mpi
  HubbardChain_SpinJastrow_mpi
)

set(python_test_vmc_model_mode1
  SpinChainLanczos
  HubbardChainLanczos
)

set(python_test_vmc_model_expert
  GeneralRBM_cmp
  TJChainL4_Ncond2_J_path4
  TJChainL4_Ncond2_J_path5
  TJChainL4_Ncond4_J_path5
  HeisenbergChain_SpinJastrow
  HeisenbergChain_fsz_SpinJastrow
  HubbardChain_SpinJastrow
  HubbardChain_fsz_SpinJastrow
)

set(python_test_vmc_model_expert_phys
  Twist_SSH_cmp
  Twist_SSH_fsz
)


set(python_test_vmc_model_sr
  HubbardChain_DiagCG
  HubbardChain_cmp_DiagCG
  HubbardChain_fsz_DiagCG
)


set(python_test_uhf_model
  UHF_HubbardSquare
  UHF_HubbardTriangular
  UHF_InterAll_N2
)


foreach(model ${python_test_vmc_model})
    add_python_vmc_test(${model})
endforeach(model)
set_tests_properties(HubbardTetragonal_MomentumProjection PROPERTIES
    FIXTURES_SETUP lanczos2_projection_input)

foreach(model ${python_test_vmc_model_mpi})
    add_python_vmc_test(${model})
endforeach(model)

foreach(model ${python_test_vmc_model_mode1})
    add_python_vmc_test_mode1(${model})
endforeach(model)

foreach(model ${python_test_vmc_model_expert})
    add_python_vmc_test_expert(${model})
endforeach(model)

add_python_vmc_test_reweight(GeneralRBM_cmp_reweight GeneralRBM_cmp)
add_python_vmc_test_reweight(HubbardChain_fsz_SpinJastrow_reweight HubbardChain_fsz_SpinJastrow)

foreach(model ${python_test_vmc_model_expert_phys})
    add_python_vmc_test_expert_phys(${model})
endforeach(model)

add_python_vmc_test_expert_phys_mpi(Twist_SSH_cmp_mpi Twist_SSH_cmp)
add_python_vmc_test_expert_phys_mpi(Twist_SSH_fsz_mpi Twist_SSH_fsz)

add_test(NAME ComplexHamiltonian_RealOrbitals COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_complex_hamiltonian.py
         $<TARGET_FILE:vmc.out>)
if(MPI_FOUND AND MPIEXEC_EXECUTABLE)
  add_test(NAME ComplexHamiltonian_RealOrbitals_mpi COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_complex_hamiltonian.py
           $<TARGET_FILE:vmc.out> ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2)
  set_tests_properties(ComplexHamiltonian_RealOrbitals_mpi PROPERTIES PROCESSORS 2)
endif()

foreach(model ${python_test_vmc_model_expert_mpi})
    add_python_vmc_test_expert_mpi(${model})
endforeach(model)

foreach(output_dir_case nested absolute mixedcase data_limit para_limit
        file spaces data_toolong para_toolong greenr2k)
    add_test(NAME OutputDir_${output_dir_case}
        COMMAND ${PYTHON_EXECUTABLE} runtest_output_dir.py ${output_dir_case})
    set_tests_properties(OutputDir_${output_dir_case} PROPERTIES
        SKIP_RETURN_CODE 77)
endforeach()
if(MPI_FOUND)
    # Test names end in _mpi so that CI runs them in the MPI job.
    foreach(output_dir_case nested toolong)
        add_test(NAME OutputDir_${output_dir_case}_mpi
            COMMAND ${PYTHON_EXECUTABLE} runtest_output_dir.py mpi_${output_dir_case})
        set_tests_properties(OutputDir_${output_dir_case}_mpi PROPERTIES
            ENVIRONMENT "MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
            PROCESSORS 2)
    endforeach()
endif()

# The post-processing tool greenr2k (exit status, file names with '/',
# the HPhi FullDiag layout); no MPI variant is needed.
add_test(NAME Greenr2k_Tool COMMAND ${PYTHON_EXECUTABLE} runtest_greenr2k.py)

add_test(NAME Respack2Wan90_Tool
    COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_respack2wan90.py
            ${CMAKE_SOURCE_DIR}/tool/respack2wan90.py)

add_test(NAME Greenr2k_TwistedBoundary COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_greenr2k_twist.py
         $<TARGET_FILE:greenr2k>)

add_python_vmc_test_doublon_only(DoublonOnly_GreenFunc2)
add_test(NAME DoublonOnly_GreenFunc2_Complex
         COMMAND ${PYTHON_EXECUTABLE} runtest_doublon_only.py DoublonOnly_GreenFunc2 --complex-orbital)
set_tests_properties(DoublonOnly_GreenFunc2_Complex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_python_vmc_test_doublon_only_mpi(DoublonOnly_GreenFunc2_mpi DoublonOnly_GreenFunc2)

add_test(NAME Kondo_ConductionCount COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_kondo_count.py
         $<TARGET_FILE:vmc.out> $<TARGET_FILE:vmcdry.out>)
if(MPI_FOUND AND MPIEXEC_EXECUTABLE)
  add_test(NAME Kondo_ConductionCount_mpi COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_kondo_count.py
           $<TARGET_FILE:vmc.out> $<TARGET_FILE:vmcdry.out> ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2)
  set_tests_properties(Kondo_ConductionCount_mpi PROPERTIES PROCESSORS 2)
endif()

add_python_vmc_test_lanczos_expert(TJChainL4_Ncond2_J_path4_Lanczos)
add_python_vmc_test_lanczos_expert(TJChainL4_Ncond2_J_path5_Lanczos)
add_python_vmc_test_lanczos_expert(TJChainL4_Ncond2_J_path4_Lanczos2)
add_python_vmc_test_lanczos_expert(DoublonOnly_Lanczos)
add_python_vmc_test_lanczos_sector_ed(LanczosSectorED)
add_test(NAME Lanczos2_Step1_OmittedExplicit_ByteEquivalent
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_step1_compat.py
    HubbardChainLanczos)
set_tests_properties(Lanczos2_Step1_OmittedExplicit_ByteEquivalent PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
    RESOURCE_LOCK "lanczos2_step1_compat_workdir")

add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidStepZero HubbardChain_SpinJastrow
    "NLanczosStep must be 1 or 2" NLanczosStep=0)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidStepNegative HubbardChain_SpinJastrow
    "NLanczosStep must be 1 or 2" NLanczosStep=-1)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidStepThree HubbardChain_SpinJastrow
    "NLanczosStep must be 1 or 2" NLanczosStep=3)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidStepFractional HubbardChain_SpinJastrow
    "NLanczosStep must be 1 or 2" NLanczosStep=1.5)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidLanczosMode HubbardChain_SpinJastrow
    "NLanczosStep=2 requires NLanczosMode=1"
    NLanczosStep=2 NLanczosMode=0 NVMCCalMode=1)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidVmcCalMode HubbardChain_SpinJastrow
    "NLanczosStep=2 requires NVMCCalMode=1"
    NLanczosStep=2 NLanczosMode=1 NVMCCalMode=0)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidUpdatePath HubbardChain_SpinJastrow
    "NLanczosStep=2 supports NExUpdatePath=0"
    NLanczosStep=2 NLanczosMode=1 NVMCCalMode=1 NExUpdatePath=1)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidFSZ HubbardChain_fsz_SpinJastrow
    "does not support orbital-general (FSZ) mode"
    NLanczosStep=2 NLanczosMode=1 NVMCCalMode=1
    NExUpdatePath=0 NMPTrans=1)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidRBM GeneralRBM_cmp
    "does not support RBM"
    NLanczosStep=2 NLanczosMode=1 NVMCCalMode=1)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidReweight HubbardChain_SpinJastrow
    "NLanczosStep=2 does not support reweight=1"
    NLanczosStep=2 NLanczosMode=1 NVMCCalMode=1 reweight=1)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidReweight_mpi HubbardChain_SpinJastrow
    "NLanczosStep=2 does not support reweight=1"
    NLanczosStep=2 NLanczosMode=1 NVMCCalMode=1 reweight=1)
set_tests_properties(Lanczos2_InvalidReweight_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2")
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos_InvalidSupportMode HubbardChain_SpinJastrow
    "NLanczosSupportMode must be 0 or 1"
    NLanczosSupportMode=2)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos_InvalidSupportMode_mpi HubbardChain_SpinJastrow
    "NLanczosSupportMode must be 0 or 1"
    NLanczosSupportMode=2)
set_tests_properties(Lanczos_InvalidSupportMode_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2")
add_python_vmc_test_invalid_expert_with_updates(
    PowerLanczosStabilized_InvalidTwoBodyGEx HubbardChain_SpinJastrow
    "stabilized power-Lanczos does not support TwoBodyGEx Green functions"
    two_body_g_ex NLanczosEstimatorMode=1 NLanczosMode=1
    NLanczosStep=1 NVMCCalMode=1)
add_python_vmc_test_invalid_expert_with_updates(
    PowerLanczosStabilized_InvalidTwoBodyGEx_mpi HubbardChain_SpinJastrow
    "stabilized power-Lanczos does not support TwoBodyGEx Green functions"
    two_body_g_ex NLanczosEstimatorMode=1 NLanczosMode=1
    NLanczosStep=1 NVMCCalMode=1)
set_tests_properties(PowerLanczosStabilized_InvalidTwoBodyGEx_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2")
add_python_vmc_test_invalid_expert_with_updates(
    PowerLanczosStabilized_InvalidSampleCount HubbardChain_SpinJastrow
    "stabilized power-Lanczos requires NVMCSample >= 8 and a divisor between 4 and 16"
    NLanczosEstimatorMode=1 NLanczosMode=1 NLanczosStep=1
    NVMCCalMode=1 NVMCSample=37)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidPairHopping DoublonOnly_Lanczos
    "does not support PairHopping"
    NLanczosStep=2 NLanczosMode=1 NVMCCalMode=1 NExUpdatePath=0)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidExchange TJChainL4_Ncond2_J_path4_Lanczos
    "does not support Exchange"
    NLanczosStep=2 NLanczosMode=1 NVMCCalMode=1 NExUpdatePath=0)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidInterAll UHF_InterAll_N2
    "does not support InterAll"
    NLanczosStep=2 NLanczosMode=1 NVMCCalMode=1)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidNBodyG NBodyG_Compare
    "does not support NBodyG"
    NLanczosStep=2 NLanczosMode=1 NVMCCalMode=1)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidSpinFlipTransfer HubbardChain_SpinJastrow
    "supports only spin-conserving Transfer terms"
    spin_flip_transfer NLanczosStep=2 NLanczosMode=1 NVMCCalMode=1)
add_test(NAME Lanczos2_InvalidBackFlow
    COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real
    --expect-error "NLanczosStep=2 does not support BackFlow"
    --lanczos-mode 1 --lanczos-step 2 --vmc-cal-mode 1)
set_tests_properties(Lanczos2_InvalidBackFlow PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_InvalidLanczosMode_mpi HubbardChain_SpinJastrow
    "NLanczosStep=2 requires NLanczosMode=1"
    NLanczosStep=2 NLanczosMode=0 NVMCCalMode=1)
set_tests_properties(Lanczos2_InvalidLanczosMode_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2")
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_Heisenberg_InvalidLanczosMode HeisenbergChain_SpinJastrow
    "NLanczosStep=2 requires NLanczosMode=1"
    NLanczosStep=2 NLanczosMode=2 NVMCCalMode=1 NMPTrans=1)
add_python_vmc_test_invalid_expert_with_updates(
    Lanczos2_Heisenberg_InvalidMultiQP HeisenbergChain_SpinJastrow
    "pure-spin mode currently requires NQPFull=1"
    NLanczosStep=2 NLanczosMode=1 NVMCCalMode=1 NMPTrans=2)
add_test(NAME Lanczos2_ContractPositive_TwoSz0_NonFSZ
    COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py
    HubbardChain_SpinJastrow "Finish calculation." allow_success
    NLanczosStep=2 NLanczosMode=1 NVMCCalMode=1)
set_tests_properties(Lanczos2_ContractPositive_TwoSz0_NonFSZ PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
add_test(NAME Lanczos2_Real_ED
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_real_ed.py)
set_tests_properties(Lanczos2_Real_ED PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_real_ed_workdir")

add_test(NAME AbsoluteKrylovClassic_ED
    COMMAND ${PYTHON_EXECUTABLE} runtest_absolute_krylov_classic_ed.py
            $<TARGET_FILE:absolute_krylov_classic_ed_driver>)
set_tests_properties(AbsoluteKrylovClassic_ED PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
add_test(NAME AbsoluteKrylovClassic_ED_omp
    COMMAND ${PYTHON_EXECUTABLE} runtest_absolute_krylov_classic_ed.py
            $<TARGET_FILE:absolute_krylov_classic_ed_driver>)
set_tests_properties(AbsoluteKrylovClassic_ED_omp PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
if(MPI_FOUND)
    add_test(NAME AbsoluteKrylovClassic_ED_Rank2_mpi
        COMMAND ${PYTHON_EXECUTABLE} runtest_absolute_krylov_classic_ed.py
                $<TARGET_FILE:absolute_krylov_classic_ed_driver>)
    set_tests_properties(AbsoluteKrylovClassic_ED_Rank2_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        PROCESSORS 2)
    add_test(NAME AbsoluteKrylovClassic_ED_Rank4_mpi
        COMMAND ${PYTHON_EXECUTABLE} runtest_absolute_krylov_classic_ed.py
                $<TARGET_FILE:absolute_krylov_classic_ed_driver>)
    set_tests_properties(AbsoluteKrylovClassic_ED_Rank4_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=4;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        PROCESSORS 4)
endif()
add_test(NAME Lanczos2_Real_ED_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_real_ed.py)
set_tests_properties(Lanczos2_Real_ED_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_real_ed_mpi_workdir")
add_test(NAME Lanczos2_Real_ED_Split2_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_real_ed.py)
set_tests_properties(Lanczos2_Real_ED_Split2_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_NSPLIT_SIZE=2;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_real_ed_split2_mpi_workdir")
add_test(NAME Lanczos2_Real_ED_omp
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_real_ed.py)
set_tests_properties(Lanczos2_Real_ED_omp PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_real_ed_workdir")
add_test(NAME Lanczos2_NonfiniteSample_Fails
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_real_ed.py
    "Lanczos2 moment or transformed matrix is not finite")
set_tests_properties(Lanczos2_NonfiniteSample_Fails PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_TEST_NONFINITE_SAMPLE=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_real_ed_workdir")
add_test(NAME Lanczos2_NonfiniteSample_Fails_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_real_ed.py
    "Lanczos2 moment or transformed matrix is not finite")
set_tests_properties(Lanczos2_NonfiniteSample_Fails_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_LANCZOS2_TEST_NONFINITE_SAMPLE=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_real_ed_mpi_workdir")
add_test(NAME Lanczos2_Complex_ED
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_complex_ed.py)
set_tests_properties(Lanczos2_Complex_ED PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_complex_ed_workdir")
add_test(NAME Lanczos2_Complex_ED_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_complex_ed.py)
set_tests_properties(Lanczos2_Complex_ED_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_complex_ed_mpi_workdir")
add_test(NAME Lanczos2_Complex_ED_omp
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_complex_ed.py)
set_tests_properties(Lanczos2_Complex_ED_omp PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_complex_ed_workdir")
add_test(NAME Lanczos2_Heisenberg_Real_ED
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_heisenberg_ed.py)
set_tests_properties(Lanczos2_Heisenberg_Real_ED PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_heisenberg_real_ed_workdir")
add_test(NAME Lanczos2_Heisenberg_Complex_ED
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_heisenberg_ed.py --complex)
set_tests_properties(Lanczos2_Heisenberg_Complex_ED PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_heisenberg_complex_ed_workdir")
add_test(NAME Lanczos2_Heisenberg_Ising_ED
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_heisenberg_ed.py --ising)
set_tests_properties(Lanczos2_Heisenberg_Ising_ED PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_heisenberg_ising_ed_workdir")
add_test(NAME Lanczos2_Heisenberg_Standard_Smoke
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_heisenberg_ed.py --standard-smoke)
set_tests_properties(Lanczos2_Heisenberg_Standard_Smoke PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_heisenberg_standard_smoke_workdir")
add_test(NAME Lanczos2_Heisenberg_InvalidLocSpin
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_heisenberg_ed.py --invalid-locspin)
set_tests_properties(Lanczos2_Heisenberg_InvalidLocSpin PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
    RESOURCE_LOCK "lanczos2_heisenberg_invalid_locspin_workdir")
add_test(NAME Lanczos2_Heisenberg_InvalidLocSpin_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_heisenberg_ed.py --invalid-locspin)
set_tests_properties(Lanczos2_Heisenberg_InvalidLocSpin_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2"
    RESOURCE_LOCK "lanczos2_heisenberg_invalid_locspin_mpi_workdir")
add_test(NAME Lanczos2_Heisenberg_Real_ED_omp
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_heisenberg_ed.py)
set_tests_properties(Lanczos2_Heisenberg_Real_ED_omp PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_heisenberg_real_ed_workdir")
add_test(NAME Lanczos2_Heisenberg_Complex_ED_omp
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_heisenberg_ed.py --complex)
set_tests_properties(Lanczos2_Heisenberg_Complex_ED_omp PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_heisenberg_complex_ed_workdir")
add_test(NAME Lanczos2_Heisenberg_Real_ED_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_heisenberg_ed.py)
set_tests_properties(Lanczos2_Heisenberg_Real_ED_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_heisenberg_real_ed_mpi_workdir")
add_test(NAME Lanczos2_Heisenberg_Complex_ED_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_heisenberg_ed.py --complex)
set_tests_properties(Lanczos2_Heisenberg_Complex_ED_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_heisenberg_complex_ed_mpi_workdir")
add_test(NAME Lanczos2_Heisenberg_Real_ED_Split2_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_heisenberg_ed.py)
set_tests_properties(Lanczos2_Heisenberg_Real_ED_Split2_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_NSPLIT_SIZE=2;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_heisenberg_real_ed_split2_mpi_workdir")
add_test(NAME Lanczos2_Heisenberg_Real_ED_Rank4_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_heisenberg_ed.py)
set_tests_properties(Lanczos2_Heisenberg_Real_ED_Rank4_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=4;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_heisenberg_real_ed_mpi_workdir")
add_test(NAME Lanczos2_Projected_ED
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_projected_ed.py)
set_tests_properties(Lanczos2_Projected_ED PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1;MVMC_LANCZOS2_TEST_CALHCA_GUARD_AUDIT=1"
    RESOURCE_LOCK "lanczos2_projected_ed_workdir")
add_test(NAME Lanczos2_Projected_Complex_ED_Guard
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_projected_ed.py --complex)
set_tests_properties(Lanczos2_Projected_Complex_ED_Guard PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1;MVMC_LANCZOS2_TEST_CALHCA_GUARD_AUDIT=1"
    RESOURCE_LOCK "lanczos2_projected_complex_ed_workdir")
add_test(NAME Lanczos2_Projected_ED_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_projected_ed.py)
set_tests_properties(Lanczos2_Projected_ED_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_projected_ed_mpi_workdir")
add_test(NAME Lanczos2_Projected_ED_omp
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_projected_ed.py)
set_tests_properties(Lanczos2_Projected_ED_omp PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1"
    RESOURCE_LOCK "lanczos2_projected_ed_workdir")
add_test(NAME Lanczos2_Projection_Smoke
    COMMAND ${PYTHON_EXECUTABLE} runtest_lanczos2_projection_smoke.py)
set_tests_properties(Lanczos2_Projection_Smoke PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_LANCZOS2_STATE_CHECK=1"
    FIXTURES_REQUIRED lanczos2_projection_input
    RESOURCE_LOCK "lanczos2_projection_smoke_workdir")
foreach(model ${python_test_vmc_model_sr})
    add_python_vmc_test_sr(${model})
endforeach(model)

add_python_vmc_test_rescale(RescaleSmat_DiagCG HubbardChain_DiagCG)
add_python_vmc_test_rescale(RescaleSmat_GeneralRBM_smoke GeneralRBM_cmp)

# reweight=1 must give consistent results between the direct (dposv) SR
# solver and the SR-CG Store path (w-weighted <O> accumulation).
add_test(NAME HubbardChain_DiagCG_reweight
         COMMAND ${PYTHON_EXECUTABLE} runtest_sr.py HubbardChain_DiagCG --reweight)
set_tests_properties(HubbardChain_DiagCG_reweight PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME HubbardChain_cmp_DiagCG_reweight
         COMMAND ${PYTHON_EXECUTABLE} runtest_sr.py HubbardChain_cmp_DiagCG --reweight)
set_tests_properties(HubbardChain_cmp_DiagCG_reweight PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")

add_python_vmc_test_invalid_expert(SpinJastrow_InvalidClassRange "class index")
add_python_vmc_test_invalid_expert(SpinJastrow_InvalidSymmetry "inconsistent class for pair")
add_python_vmc_test_invalid_expert(SpinJastrow_NegativeNIdx "non-negative")
add_python_vmc_test_invalid_expert(DoublonOnly_InvalidNeZero "requires Ne > 0")
add_python_vmc_test_invalid_expert(DoublonOnly_InvalidNeFull "requires Ne < Nsite")
add_python_vmc_test_invalid_expert(DoublonOnly_InvalidLocSpin "NLocalSpin > 0")
add_python_vmc_test_invalid_expert(DoublonOnly_InvalidOrbitalGeneral "OrbitalGeneral=1")

add_gc_invalid_test(GC_Invalid_LocSpin "does not support LocSpin" gc_locspin)
add_gc_invalid_test(GC_Invalid_TwoSz "requires 2Sz=-1" 2Sz=0)
add_gc_invalid_test(GC_Invalid_ExUpdatePath "requires NExUpdatePath=0" NExUpdatePath=1)
add_gc_invalid_test(GC_Invalid_UpdateWeight "does not support the UpdateWeight input" gc_updateweight)
add_gc_invalid_test(GC_Invalid_SRCG "supports dense SR only" NSRCG=1)
# GC accepts only the first-step stabilized estimator; the legacy one is rejected.
add_gc_invalid_test(GC_Invalid_Lanczos
    "supports Lanczos only as the first-step stabilized estimator" NLanczosMode=1)
add_gc_invalid_test(GC_Invalid_RBM "does not support RBM" gc_rbm)
add_gc_invalid_test(GC_Invalid_BackFlow "does not support BackFlow" gc_backflow)
add_gc_invalid_test(GC_Invalid_FlagRange "must be 0 or 1" NGrandCanonical=2)
add_gc_invalid_test(GC_Invalid_HintOver "NGCInitNelec must satisfy" NGCInitNelec=999)
add_gc_invalid_test(GC_Invalid_HintNegative "NGCInitNelec must satisfy" NGCInitNelec=-2)
# OrbitalAntiParallel alone selects anti-parallel GC; 2Sz=-1 is rejected.
add_gc_invalid_test(GC_Invalid_NoOrbitalGeneral "requires 2Sz=0" gc_noorbgen)
add_gc_invalid_test(GC_Invalid_RealParameter "requires complex variational parameters" gc_realparam)
add_gc_invalid_test(GC_Invalid_GaussLeg "spin projection requires anti-parallel pairing" NSPGaussLeg=2)
add_gc_invalid_test(GC_Invalid_MPTrans "1 <= abs(NMPTrans) <= NQPTrans"
    gc_qptrans1 NMPTrans=2)
add_gc_invalid_test(GC_Invalid_MPTransMinus2 "1 <= abs(NMPTrans) <= NQPTrans"
    gc_qptrans1 NMPTrans=-2)
add_gc_invalid_test(GC_Invalid_MPTransZero "must be a nonzero integer" NMPTrans=0)
add_gc_invalid_test(GC_Invalid_MPTransIntMin "must be a nonzero integer"
    NMPTrans=-2147483648)
add_gc_invalid_test(GC_Invalid_MPTransTooLarge "1 <= abs(NMPTrans) <= NQPTrans" NMPTrans=3)
add_gc_invalid_test(GC_Invalid_MPTransOverflow "must be an exact integer in int range"
    NMPTrans=2147483648)
add_gc_invalid_test(GC_Invalid_QPOptTrans "GC requires NQPOptTrans<=1"
    gc_opttrans2 opttrans_mode)
add_gc_invalid_test(GC_Invalid_OptTrans "does not support OptTrans" gc_opttrans1 opttrans_mode)

# Anti-periodic OrbitalGeneral rows (APFlag=1).  The reader is shared by GC,
# canonical FSZ, and BF-FSZ, so every rejection is pinned in GC and in the
# canonical FSZ form of the same fixture, serial and MPI.
function(add_ap_orbital_test test_name expected_error)
    add_gc_invalid_test(GC_AP_${test_name} "${expected_error}" NMPTrans=-1 ${ARGN})
    add_gc_invalid_test(FSZ_AP_${test_name} "${expected_error}"
        NGrandCanonical=0 NMPTrans=-1 ${ARGN})
endfunction(add_ap_orbital_test)
add_ap_orbital_test(Orbital_SignZero "anti-periodic mode requires +1 or -1" gc_orb_sign_zero)
add_ap_orbital_test(Orbital_SignTwo "has sign 2; anti-periodic mode requires +1 or -1"
    gc_orb_sign_two)
add_ap_orbital_test(Orbital_SignMissing "has 5 columns" gc_orb_sign_missing)
add_ap_orbital_test(Orbital_ExtraColumn "has 7 columns" gc_orb_extra_column)
add_ap_orbital_test(Orbital_NonInteger "column 6 is malformed" gc_orb_nonint)
add_ap_orbital_test(Orbital_IntOverflow "column 5 is malformed or out of range"
    gc_orb_int_overflow)
add_ap_orbital_test(Orbital_IndexIntWrap "parameter index out of range"
    gc_orb_index_int_wrap)
add_ap_orbital_test(Orbital_SiteRange "site index out of range" gc_orb_site_range)
add_ap_orbital_test(Orbital_SpinRange "spin index other than 0 or 1" gc_orb_spin_range)
add_ap_orbital_test(Orbital_IndexRange "parameter index out of range" gc_orb_index_range)
add_ap_orbital_test(Orbital_NegativeIndex "parameter index out of range"
    gc_orb_negative_index)
add_ap_orbital_test(Orbital_LowerTriangle "must satisfy I<J" gc_orb_lower)
add_ap_orbital_test(Orbital_Diagonal "must satisfy I<J" gc_orb_diagonal)
add_ap_orbital_test(Orbital_DuplicatePair "duplicate OrbitalGeneral pair" gc_orb_duplicate)
add_ap_orbital_test(Orbital_MissingRow "has 2 columns" gc_orb_missing_row)
add_ap_orbital_test(Orbital_Truncated "ended after 5 of 6 pair rows" gc_orb_truncated)
add_ap_orbital_test(Orbital_BlankRow "has 0 columns" gc_orb_blank_row)
add_ap_orbital_test(Orbital_ExtraPairRow "OptFlag row 1 in orbitalidxgen.def has 6 columns"
    gc_orb_extra_pair)
add_ap_orbital_test(Orbital_ExtraPairMissingFlags
    "OptFlag row 1 in orbitalidxgen.def has 6 columns" gc_orb_extra_pair_missing_flags)
add_ap_orbital_test(OptFlag_ExtraRow "rows after the 6 OptFlag rows" gc_orb_flag_extra)
add_ap_orbital_test(OptFlag_MissingRow "ended after 5 of 6 OptFlag rows" gc_orb_flag_missing)
add_ap_orbital_test(OptFlag_BadToken "column 2 is malformed" gc_orb_flag_bad_token)
add_ap_orbital_test(OptFlag_IndexRange "OptFlag row 6 in orbitalidxgen.def has a parameter index out of range"
    gc_orb_flag_index_range)
add_ap_orbital_test(OptFlag_DuplicateIndex "duplicate OrbitalGeneral OptFlag index 0"
    gc_orb_flag_duplicate)
add_ap_orbital_test(OptFlag_Value "the flag must be 0 or 1" gc_orb_flag_value)

# Positive controls: NMPTrans=-1 with valid +1/-1 signs runs to completion,
# and the periodic reader keeps accepting five-column rows.
function(add_gc_positive_test test_name)
    foreach(gc_positive_suffix "" "_mpi")
        add_test(NAME ${test_name}${gc_positive_suffix}
            COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py gc_invalid/base
            "Finish calculation." allow_success ${ARGN})
    endforeach()
    set_tests_properties(${test_name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
    set_tests_properties(${test_name}_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2")
endfunction(add_gc_positive_test)
add_gc_positive_test(GC_AP_Accept NMPTrans=-1)
add_gc_positive_test(GC_AP_NegativeSign_Positive NMPTrans=-1 gc_orb_negative_sign)
add_gc_positive_test(FSZ_AP_NegativeSign_Positive NGrandCanonical=0 NMPTrans=-1
    gc_orb_negative_sign)
add_gc_positive_test(GC_AP_OptFlagTrailingBlank_Positive NMPTrans=-1
    gc_orb_flag_trailing_blank)
add_gc_positive_test(GC_AP_OptFlagPermuted_Positive NMPTrans=-1 gc_orb_flag_permuted)
add_gc_positive_test(FSZ_AP_OptFlagPermuted_Positive NGrandCanonical=0 NMPTrans=-1
    gc_orb_flag_permuted)
add_gc_positive_test(GC_PBC_FiveColumnOrbital_Positive NMPTrans=1 gc_orb_sign_missing)
add_gc_positive_test(FSZ_PBC_FiveColumnOrbital_Positive NGrandCanonical=0 NMPTrans=1
    gc_orb_sign_missing)
add_gc_positive_test(GC_MP_TwoTranslations_Positive NMPTrans=2 gc_qptrans2)
add_gc_positive_test(GC_MP_TwoTranslations_AP_Positive NMPTrans=-2 gc_qptrans2)
add_gc_positive_test(GC_MP_TwoTranslations_Anti_Positive NMPTrans=2 gc_qptrans2
    gc_noorbgen 2Sz=0)

# Phase 2: anomalous input negatives.
add_gc_invalid_test(GC_Invalid_AnomalousCanonical
    "requires NGrandCanonical=1" anomalous_on NGrandCanonical=0)
add_gc_invalid_test(GC_Invalid_AnomalousCanonicalZero
    "requires NGrandCanonical=1" anomalous_counts_zero NGrandCanonical=0)
add_gc_invalid_test(GC_Invalid_AnomalousMode0G
    "AnomalousG requires NVMCCalMode=1" anomalous_g_on NVMCCalMode=0)
add_gc_invalid_test(GC_Invalid_AnomalousMode0GZero
    "AnomalousG requires NVMCCalMode=1" anomalous_counts_zero NVMCCalMode=0)
add_gc_invalid_test(GC_Invalid_AnomalousHermitePair
    "Hermite pair" anomalous_broken_pair)
add_gc_invalid_test(GC_Invalid_AnomalousOddCount
    "must appear as adjacent Hermite pairs" anomalous_odd)
add_gc_invalid_test(GC_Invalid_AnomalousRange
    "Site index" anomalous_bad_site)
add_gc_invalid_test(GC_Invalid_AnomalousBadSpin
    "Spin index" anomalous_bad_spin)
add_gc_invalid_test(GC_Invalid_AnomalousBadType
    "type must be 0 or 1" anomalous_bad_type)
add_gc_invalid_test(GC_Invalid_AnomalousSameOp
    "same fermion operator" anomalous_same_op)
add_gc_invalid_test(GC_Invalid_AnomalousNonFinite
    "coefficient" anomalous_nonfinite)
add_gc_invalid_test(GC_Invalid_AnomalousExtraToken
    "extra fields" anomalous_extra_token)
add_gc_invalid_test(GC_Invalid_AnomalousTooManyRows
    "AnomalousTerm" anomalous_extra_row)
add_gc_invalid_test(GC_Invalid_AnomalousGMalformed
    "AnomalousG" anomalous_g_malformed)
add_gc_invalid_test(GC_Invalid_AnomalousNegativeTermCount
    "NAnomalousTerm must be an integer in [0, INT_MAX]"
    anomalous_negative_term_count)
add_gc_invalid_test(GC_Invalid_AnomalousNegativeGCount
    "NAnomalousG must be an integer in [0, INT_MAX]"
    anomalous_negative_g_count)
add_gc_invalid_test(GC_Invalid_AnomalousOversizedTermCount
    "NAnomalousTerm must be an integer in [0, INT_MAX]"
    anomalous_oversized_term_count)
add_gc_invalid_test(GC_Invalid_AnomalousOversizedGCount
    "NAnomalousG must be an integer in [0, INT_MAX]"
    anomalous_oversized_g_count)

add_python_vmc_test_invalid_expert_with_updates(
    GC_Anomalous_CountZero gc_invalid/base "Finish calculation."
    allow_success anomalous_counts_zero)
add_python_vmc_test_invalid_expert_with_updates(
    GC_Anomalous_CountZero_mpi gc_invalid/base "Finish calculation."
    allow_success anomalous_counts_zero)
set_tests_properties(GC_Anomalous_CountZero_mpi PROPERTIES
    ENVIRONMENT
      "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2")

# Positive HPhi-compatible layout: '#' comment lines and blank lines inside
# and after the data rows are skipped (independent review M-1).
add_python_vmc_test_invalid_expert_with_updates(
    GC_Anomalous_BlankComment gc_invalid/base "Finish calculation."
    allow_success anomalous_blank_comment)
add_python_vmc_test_invalid_expert_with_updates(
    GC_Anomalous_BlankComment_mpi gc_invalid/base "Finish calculation."
    allow_success anomalous_blank_comment)
set_tests_properties(GC_Anomalous_BlankComment_mpi PROPERTIES
    ENVIRONMENT
      "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2")

add_test(NAME GC_Exact_Oracle_SelfTest
    COMMAND ${PYTHON_EXECUTABLE} grandcanonical_exact_oracle.py)
set_tests_properties(GC_Exact_Oracle_SelfTest PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_gc_oracle_test(GC_Exact_Physical physical)
add_gc_oracle_test(GC_SR_Oracle sr)
add_gc_oracle_test(GC_Mu_Response mu_response)
add_gc_oracle_test(GC_Vacuum_Exact vacuum)
add_gc_oracle_test(GC_MPI_NSplit2_CalMode0 mpi_nsplit2_mode0)
add_gc_oracle_test(GC_MPI_NSplit2_CalMode1 mpi_nsplit2_mode1)
add_gc_oracle_test(GC_MPI_NSplit1_CalMode0 mpi_nsplit1_mode0)
add_gc_oracle_test(GC_MPI_NSplit1_CalMode1 mpi_nsplit1_mode1)
add_gc_oracle_test(GC_Anomalous_Exact anomalous)
add_gc_oracle_test(GC_Anomalous_Energy_Response anomalous_energy)
add_gc_oracle_test(GC_Anomalous_SR anomalous_sr)
add_gc_oracle_test(GC_Anomalous_MPI_NSplit2 anomalous_mpi)
add_gc_oracle_test(GC_Anomalous_Vacuum_Smoke anomalous_vacuum)

# Grand-canonical anti-periodic boundary (NMPTrans=-1).
add_test(NAME GC_AP_Oracle_SelfTest
    COMMAND ${PYTHON_EXECUTABLE} grandcanonical_ap_oracle.py)
set_tests_properties(GC_AP_Oracle_SelfTest PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")

# Grand-canonical anti-parallel pairing (OrbitalAntiParallel only, 2Sz=0).
add_test(NAME GC_AntiPair_Oracle
    COMMAND ${PYTHON_EXECUTABLE} grandcanonical_antiparallel_oracle.py)
set_tests_properties(GC_AntiPair_Oracle PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
function(add_gc_antiparallel_test name)
    add_test(NAME ${name} COMMAND ${PYTHON_EXECUTABLE}
        runtest_gc_antiparallel.py ${ARGN})
    set_tests_properties(${name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
        TIMEOUT 600)
endfunction()
set(GC_ANTIPAIR_INPUT_MUTATIONS header_missing header_norb_zero
    header_norb_negative header_norb_int_overflow header_norb_llong_overflow
    header_norb_decimal header_complex_type pair_missing pair_surplus
    pair_duplicate pair_site_range pair_negative_site pair_param_range
    pair_two_columns pair_five_columns pair_long_line pair_blank_middle
    pair_comment sign_missing sign_zero sign_two sign_decimal
    sign_int_overflow opt_missing opt_surplus opt_duplicate opt_negative_index
    opt_upper_index opt_flag_minus1 opt_flag_two opt_decimal opt_three_columns
    opt_blank_middle orbital_file_missing sz_transfer_flip sz_interall_net2
    sz_nbody_net1 sz_anomalous_same_spin zero_nonconserving_rows alias_orbital
    start_vacuum start_full start_default start_odd ncond_ignored
    twosz_missing twosz_minus1 twosz_two alias_duplicate all_real gaussleg2_stot_over
    mptrans2 opttrans backflow rbm locspin lanczos srcg exupdate updateweight)
list(APPEND GC_ANTIPAIR_INPUT_MUTATIONS
    twosz_fractional twosz_negative_fractional twosz_garbage twosz_suffix
    twosz_decimal twosz_nan twosz_inf twosz_minus_inf
    twosz_int_overflow twosz_int_underflow twosz_llong_overflow twosz_extra_column
    twosz_before_gc twosz_alias_fractional twosz_invalid_then_zero
    twosz_plus_zero_before_gc twosz_long_token twosz_long_token_before_gc
    twosz_long_tail twosz_long_tail_before_gc twosz_long_mode_override
    twosz_final_no_newline
    header_width_254 header_width_255 header_width_256 header_width_300
    header_width_4094 header_too_long)
string(REPLACE ";" "," GC_ANTIPAIR_INPUT_MUTATION_CSV
    "${GC_ANTIPAIR_INPUT_MUTATIONS}")
add_gc_antiparallel_test(GC_AntiPair_Input_Inventory inventory
    --mutation ${GC_ANTIPAIR_INPUT_MUTATION_CSV})
add_gc_antiparallel_test(GC_AntiPair_ComparatorGuard comparator_guard)
foreach(guard death audit)
    add_test(NAME GC_AntiPair_FailureGuard_${guard}
        COMMAND ${PYTHON_EXECUTABLE} runtest_gc_antiparallel_failure_guard.py ${guard})
    set_tests_properties(GC_AntiPair_FailureGuard_${guard} PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
        TIMEOUT 180)
endforeach()
add_gc_antiparallel_test(GC_AntiPair_Sample sample
    --sample-dir ${CMAKE_SOURCE_DIR}/samples/GrandCanonical/AntiParallel)
add_gc_antiparallel_test(GC_AntiPair_Mutation_ap_sign_flip_apbc
    mutation --boundary apbc --mutation ap_sign_flip)
foreach(boundary pbc apbc)
    add_gc_antiparallel_test(GC_AntiPair_Hamiltonian_${boundary}
        hamiltonian --boundary ${boundary})
    add_gc_antiparallel_test(GC_AntiPair_Audit_${boundary}
        audit --boundary ${boundary} --np 1)
    set_tests_properties(GC_AntiPair_Audit_${boundary} PROPERTIES TIMEOUT 60)
    if(MPI_FOUND)
        add_gc_antiparallel_test(GC_AntiPair_Audit_${boundary}_mpi
            audit --boundary ${boundary} --np 2)
        set_tests_properties(GC_AntiPair_Audit_${boundary}_mpi PROPERTIES
            TIMEOUT 60 PROCESSORS 2)
    endif()
    add_gc_antiparallel_test(GC_AntiPair_Physical_${boundary}
        physical --boundary ${boundary})
    add_gc_antiparallel_test(GC_AntiPair_SR_${boundary}
        sr --boundary ${boundary})
    add_gc_antiparallel_test(GC_AntiPair_Optimization_${boundary}
        optimization --boundary ${boundary})
    foreach(mode 0 1)
        add_gc_antiparallel_test(GC_AntiPair_Replay_${boundary}_m${mode}
            replay --boundary ${boundary} --mode ${mode})
        set_tests_properties(GC_AntiPair_Replay_${boundary}_m${mode}
            PROPERTIES TIMEOUT 180)
        foreach(store 0 1)
            add_gc_antiparallel_test(
                GC_AntiPair_Smoke_${boundary}_m${mode}_o${store}
                smoke --boundary ${boundary} --np 1 --nsplit 1
                --mode ${mode} --store ${store})
            set_tests_properties(GC_AntiPair_Smoke_${boundary}_m${mode}_o${store}
                PROPERTIES TIMEOUT 180)
            if(MPI_FOUND)
                foreach(split 1 2)
                    set(name
                        GC_AntiPair_Smoke_${boundary}_m${mode}_o${store}_s${split}_mpi)
                    add_gc_antiparallel_test(${name} smoke
                        --boundary ${boundary} --np 2 --nsplit ${split}
                        --mode ${mode} --store ${store})
                    set_tests_properties(${name} PROPERTIES
                        TIMEOUT 180 PROCESSORS 2)
                endforeach()
            endif()
        endforeach()
    endforeach()
    foreach(mutation general general_full_f anomalous_sign
            pairhop_duplicate_reverse transfer_missing_hc exchange_double_hc)
        add_gc_antiparallel_test(GC_AntiPair_Mutation_${mutation}_${boundary}
            mutation --boundary ${boundary} --mutation ${mutation})
    endforeach()
    foreach(mutation ${GC_ANTIPAIR_INPUT_MUTATIONS})
        add_gc_antiparallel_test(GC_AntiPair_Input_${mutation}_${boundary}
            input --boundary ${boundary} --np 1 --mutation ${mutation})
        set_tests_properties(GC_AntiPair_Input_${mutation}_${boundary}
            PROPERTIES TIMEOUT 60)
        if(MPI_FOUND)
            add_gc_antiparallel_test(
                GC_AntiPair_Input_${mutation}_${boundary}_mpi
                input --boundary ${boundary} --np 2 --mutation ${mutation})
            set_tests_properties(GC_AntiPair_Input_${mutation}_${boundary}_mpi
                PROPERTIES TIMEOUT 60 PROCESSORS 2)
        endif()
    endforeach()
endforeach()

function(add_gc_ap_test test_name case_name)
    add_test(NAME ${test_name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_gc_ap.py ${case_name})
    set_tests_properties(${test_name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
        RESOURCE_LOCK "gc_ap_${case_name}")
    if("${case_name}" MATCHES "(^|_)mpi(_|$)")
        set_property(TEST ${test_name} APPEND PROPERTY LABELS requires_mpi)
    endif()
endfunction(add_gc_ap_test)
add_gc_ap_test(GC_AP_LegacyParser legacy_parser)
add_gc_ap_test(GC_AP_IdentityWiring identity_wiring)
add_gc_ap_test(GC_AP_InputAudit audit)
add_gc_ap_test(GC_AP_ExpandedReference expanded_reference)
add_gc_ap_test(GC_AP_Exact_Physical physical)
add_gc_ap_test(GC_AP_Anomalous_Exact anomalous)
add_gc_ap_test(GC_AP_SR_Oracle sr)
add_gc_ap_test(GC_AP_MutationDetect mutation)
add_gc_ap_test(GC_AP_Lattice_4x2_AP_P lattice_4x2)
add_gc_ap_test(GC_AP_Lattice_4x4_AP_AP lattice_4x4)
add_gc_ap_test(GC_AP_StdFaceExample stdface_example)
add_gc_ap_test(GC_AP_ComparatorGuard comparator_guard)
add_gc_ap_test(GC_AP_AuditWriteFailure audit_write_failure)
set_property(TEST GC_AP_StdFaceExample APPEND PROPERTY ENVIRONMENT
    "MVMC_GC_APBC_SAMPLE=${CMAKE_SOURCE_DIR}/samples/GrandCanonical/APBC_chain")
add_gc_ap_test(GC_AP_MPI_NSplit2_CalMode1 mpi_nsplit2_mode1)
add_gc_ap_test(GC_AP_MPI_NSplit1_CalMode1 mpi_nsplit1_mode1)
add_gc_ap_test(GC_AP_MPI_NSplit2_CalMode0 mpi_nsplit2_mode0)
add_gc_ap_test(GC_AP_MPI_NSplit1_CalMode0 mpi_nsplit1_mode0)
# The two-rank halves of the cases above are separate tests, so that a build
# without MPI disables them instead of starting two serial runs via mpiexec.
add_gc_ap_test(GC_AP_Lattice_4x2_AP_P_mpi lattice_4x2_mpi)
add_gc_ap_test(GC_AP_Lattice_4x4_AP_AP_mpi lattice_4x4_mpi)
add_gc_ap_test(GC_AP_AuditWriteFailure_mpi audit_write_failure_mpi)

function(add_gc_mp_test name)
    add_test(NAME ${name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_gc_mp.py ${ARGN})
    set_tests_properties(${name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
        TIMEOUT 600)
endfunction()
foreach(mode anti general)
    foreach(boundary pbc apbc)
        foreach(k 0 1 2)
            foreach(calmode 0 1)
                add_gc_mp_test(GC_MP_Replay_${mode}_${boundary}_k${k}_m${calmode}
                    replay --mode ${mode} --boundary ${boundary} --k ${k}
                    --calmode ${calmode})
            endforeach()
        endforeach()
    endforeach()
endforeach()
add_gc_mp_test(GC_MP_Replay_general_pbc_k2_zero_m1
    replay --mode general --boundary pbc --k 2 --calmode 1 --zero)
add_gc_mp_test(GC_MP_Replay_anti_apbc_k1_zero_m0
    replay --mode anti --boundary apbc --k 1 --calmode 0 --zero)
add_gc_mp_test(GC_MP_Physical_anti_pbc_k2
    physical --mode anti --boundary pbc --k 2)
add_gc_mp_test(GC_MP_SR_anti_pbc_k2
    sr --mode anti --boundary pbc --k 2)
add_gc_mp_test(GC_MP_Physical_general_apbc_k1
    physical --mode general --boundary apbc --k 1)
add_gc_mp_test(GC_MP_SR_general_apbc_k1
    sr --mode general --boundary apbc --k 1)
add_gc_mp_test(GC_MP_Physical_general_pbc_k0_zero
    physical --mode general --boundary pbc --k 0 --zero)
add_gc_mp_test(GC_MP_SR_general_pbc_k0_zero
    sr --mode general --boundary pbc --k 0 --zero)
add_gc_mp_test(GC_MP_Vacuum_K vacuum)
add_gc_mp_test(GC_MP_Mutation mutation)
add_gc_mp_test(GC_MP_Sample sample
    --sample-dir ${CMAKE_SOURCE_DIR}/samples/GrandCanonical/MomentumProjection)
if(MPI_FOUND)
    foreach(gc_mp_mode general anti)
        add_gc_mp_test(GC_MP_${gc_mp_mode}_NSplit2_m1_np2_mpi
            mpi --mode ${gc_mp_mode} --np 2 --nsplit 2 --calmode 1 --store 1)
        set_tests_properties(GC_MP_${gc_mp_mode}_NSplit2_m1_np2_mpi
            PROPERTIES PROCESSORS 2)
        add_gc_mp_test(GC_MP_${gc_mp_mode}_NSplit2_m0_o0_np2_mpi
            mpi --mode ${gc_mp_mode} --np 2 --nsplit 2 --calmode 0 --store 0)
        set_tests_properties(GC_MP_${gc_mp_mode}_NSplit2_m0_o0_np2_mpi
            PROPERTIES PROCESSORS 2)
        add_gc_mp_test(GC_MP_${gc_mp_mode}_NSplit2_m0_o1_np2_mpi
            mpi --mode ${gc_mp_mode} --np 2 --nsplit 2 --calmode 0 --store 1)
        set_tests_properties(GC_MP_${gc_mp_mode}_NSplit2_m0_o1_np2_mpi
            PROPERTIES PROCESSORS 2)
        add_gc_mp_test(GC_MP_${gc_mp_mode}_EmptyRank_np3_mpi
            mpi --mode ${gc_mp_mode} --np 3 --nsplit 3 --calmode 1 --store 1)
        set_tests_properties(GC_MP_${gc_mp_mode}_EmptyRank_np3_mpi
            PROPERTIES PROCESSORS 3)
    endforeach()
endif()
add_gc_mp_test(GC_MP_Replay_OMP4_general_apbc_k1_m1
    replay --mode general --boundary apbc --k 1 --calmode 1
    --expect-threads 4)
set_tests_properties(GC_MP_Replay_OMP4_general_apbc_k1_m1 PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;OMP_DYNAMIC=FALSE;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
    PROCESSORS 4)
add_gc_mp_test(GC_MP_Replay_OMP4_anti_pbc_k2_zero_m0
    replay --mode anti --boundary pbc --k 2 --calmode 0 --zero
    --expect-threads 4)
set_tests_properties(GC_MP_Replay_OMP4_anti_pbc_k2_zero_m0 PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;OMP_DYNAMIC=FALSE;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
    PROCESSORS 4)

# Phase 3b: combined spin/momentum projection, deterministic replay only.
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_spin_momentum.py
    DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/gc_spin_momentum_fixture.json
    DESTINATION ${CMAKE_BINARY_DIR}/test/python/data)
function(add_gc_spin_momentum_test name)
    add_test(NAME ${name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_gc_spin_momentum.py ${ARGN})
    set_tests_properties(${name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};OMPI_MCA_rmaps_base_oversubscribe=1"
        TIMEOUT 600)
endfunction()
foreach(bc pbc apbc)
    foreach(k 0 1)
        add_gc_spin_momentum_test(GC_SMP_Replay_${bc}_k${k}
            replay --boundary ${bc} --k-index ${k})
    endforeach()
endforeach()
if(MPI_FOUND)
    foreach(np 2 3 9)
        if(np EQUAL 2)
            set(gc_smp_bc pbc)
        else()
            set(gc_smp_bc apbc)
        endif()
        add_gc_spin_momentum_test(GC_SMP_np${np}_mpi
            mpi --boundary ${gc_smp_bc} --np ${np})
        set_tests_properties(GC_SMP_np${np}_mpi PROPERTIES PROCESSORS ${np})
    endforeach()
    add_gc_spin_momentum_test(GC_SMP_Input negative --np 2)
    set_tests_properties(GC_SMP_Input PROPERTIES PROCESSORS 2)
else()
    add_gc_spin_momentum_test(GC_SMP_Input negative --np 1)
endif()
add_gc_spin_momentum_test(GC_SMP_OMP4 omp)
set_tests_properties(GC_SMP_OMP4 PROPERTIES PROCESSORS 4)

# Phase 3c finite total spin: unit/probe plus public-input E2E.
# The oracle self-test checks projector algebra, finite-G convergence and the
# fixture contracts; the probe/chain runs compare the Testing-only
# gc_finite_spin_unit binary with that independent oracle.
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_finite_spin.py
    ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_finite_spin_validation.py
    ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_finite_spin_e2e.py
    ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_spin_sector.py
    DESTINATION ${CMAKE_BINARY_DIR}/test/python)
add_test(NAME GC_FS_Probe_Validation
    COMMAND ${PYTHON_EXECUTABLE} runtest_gc_finite_spin_validation.py
        $<TARGET_FILE:gc_finite_spin_unit>
        --work ${CMAKE_CURRENT_BINARY_DIR}/gc-fs-probe-validation)
set_tests_properties(GC_FS_Probe_Validation PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
    TIMEOUT 300)
add_test(NAME GC_FS_Oracle
    COMMAND ${PYTHON_EXECUTABLE} grandcanonical_spin_oracle.py
        --finite-spin-self-test)
set_tests_properties(GC_FS_Oracle PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
    TIMEOUT 300)
function(add_gc_finite_spin_test name)
    add_test(NAME ${name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_gc_finite_spin.py ${ARGN})
    set_tests_properties(${name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
        TIMEOUT 600)
endfunction()
foreach(gc_fs_case
        "L2_S1;2" "L2_S1;4" "L4_S2;4" "L4_S2;8" "L4_S1_triplet;4"
        "L4_S1_triplet_probe;8" "L4_S1_general;3" "L4_S1_general;8"
        "L4_S1_near;4" "L5_S2;8" "L6_S3;8")
    list(GET gc_fs_case 0 gc_fs_fixture)
    list(GET gc_fs_case 1 gc_fs_gauss)
    add_gc_finite_spin_test(GC_FS_Probe_${gc_fs_fixture}_g${gc_fs_gauss}
        probe $<TARGET_FILE:gc_finite_spin_unit>
        --fixture ${gc_fs_fixture} --gauss ${gc_fs_gauss}
        --work ${CMAKE_CURRENT_BINARY_DIR}/gc-fs-probe-${gc_fs_fixture}-g${gc_fs_gauss})
endforeach()
foreach(gc_fs_fixture L2_S1 L4_S2 L4_S1_triplet_stat L4_S1_general)
    add_gc_finite_spin_test(GC_FS_Chain_${gc_fs_fixture}
        chain $<TARGET_FILE:gc_finite_spin_unit>
        --fixture ${gc_fs_fixture} --gauss 4
        --work ${CMAKE_CURRENT_BINARY_DIR}/gc-fs-chain-${gc_fs_fixture})
endforeach()

# Ordinary finite-S projection; Lanczos has separate acceptance tests.
function(add_gc_fs_e2e name)
    add_test(NAME ${name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_gc_finite_spin_e2e.py ${ARGN})
    set_tests_properties(${name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};OMPI_MCA_rmaps_base_oversubscribe=1"
        TIMEOUT 900)
endfunction()
foreach(fixture L2_S1 L4_S2 L4_S1_triplet_stat L4_S1_general L5_S2)
    add_gc_fs_e2e(GC_FS_E2E_${fixture} replay --fixture ${fixture})
    add_gc_fs_e2e(GC_FS_Convergence_${fixture} convergence --fixture ${fixture})
    add_gc_fs_e2e(GC_FS_Statistics_${fixture} statistics --fixture ${fixture})
endforeach()
foreach(bc pbc apbc)
    add_gc_fs_e2e(GC_FS_Optimize_${bc} optimization --boundary ${bc} --shared)
    foreach(k 0 1)
        add_gc_fs_e2e(GC_FS_Momentum_${bc}_k${k}
            replay --boundary ${bc} --k ${k})
    endforeach()
endforeach()
add_gc_fs_e2e(GC_FS_Convergence_Momentum convergence --boundary apbc --k 1)
add_gc_fs_e2e(GC_FS_Statistics_Momentum statistics --boundary apbc --k 1)
add_gc_fs_e2e(GC_FS_Shared_APBC replay --boundary apbc --shared)
add_gc_fs_e2e(GC_FS_LowG replay --gauss 3)
add_gc_fs_e2e(GC_FS_Input negative)
add_gc_fs_e2e(GC_FS_Replay_Validation validation)
add_gc_fs_e2e(GC_FS_EnergyGradient_S1 energy_gradient)
add_gc_fs_e2e(GC_FS_EnergyGradient_S2 energy_gradient --fixture L5_S2)
add_gc_fs_e2e(GC_FS_EnergyGradient_Momentum energy_gradient
    --boundary apbc --k 1 --shared)
add_gc_fs_e2e(GC_FS_Samples sample
    --samples-dir ${PROJECT_SOURCE_DIR}/samples/GrandCanonical/FiniteSpin)
if(MPI_FOUND)
    foreach(np 2 3)
        add_gc_fs_e2e(GC_FS_E2E_np${np}_mpi replay --gauss 2 --np ${np})
        set_tests_properties(GC_FS_E2E_np${np}_mpi PROPERTIES PROCESSORS ${np})
    endforeach()
    add_gc_fs_e2e(GC_FS_Momentum_mpi replay --boundary apbc --k 1 --np 2)
    add_gc_fs_e2e(GC_FS_TwoChain_mpi replay --np 2 --split 1)
    add_gc_fs_e2e(GC_FS_Input_mpi negative --np 2)
    set_tests_properties(GC_FS_Momentum_mpi GC_FS_TwoChain_mpi GC_FS_Input_mpi
        PROPERTIES PROCESSORS 2)
endif()

# Phase 3a: grand-canonical S=0 spin projection.
add_test(NAME GC_SP_Oracle
    COMMAND ${PYTHON_EXECUTABLE} grandcanonical_spin_oracle.py --self-test)
set_tests_properties(GC_SP_Oracle PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
    TIMEOUT 600)

function(add_gc_spin_test name)
    add_test(NAME ${name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_gc_spin.py ${ARGN})
    set_tests_properties(${name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE}"
        TIMEOUT 600)
endfunction()
foreach(bc pbc apbc)
    foreach(gauss 2 4 8 16)
        foreach(store 0 1)
            add_gc_spin_test(GC_SP_Replay_${bc}_g${gauss}_m0_o${store}
                replay --boundary ${bc} --gauss ${gauss} --calmode 0
                --store ${store})
        endforeach()
        add_gc_spin_test(GC_SP_Replay_${bc}_g${gauss}_m1_o0
            replay --boundary ${bc} --gauss ${gauss} --calmode 1 --store 0)
    endforeach()
endforeach()
add_gc_spin_test(GC_SP_Replay_pbc_g3_m1_o0
    replay --boundary pbc --gauss 3 --calmode 1 --store 0)
add_gc_spin_test(GC_SP_Weights weights)
add_gc_spin_test(GC_SP_DumpFail dumpfail --np 1)
set_tests_properties(GC_SP_DumpFail PROPERTIES TIMEOUT 120)
if(MPI_FOUND)
    add_gc_spin_test(GC_SP_DumpFail_mpi dumpfail --np 2)
    set_tests_properties(GC_SP_DumpFail_mpi PROPERTIES PROCESSORS 2 TIMEOUT 120)
endif()
if(MPI_FOUND)
    foreach(bc pbc apbc)
        foreach(np 2 3)
            add_gc_spin_test(GC_SP_MPI_${bc}_g2_m1_o0_np${np}_mpi
                mpi --boundary ${bc} --gauss 2 --calmode 1 --store 0
                --np ${np} --nsplit ${np})
            set_tests_properties(GC_SP_MPI_${bc}_g2_m1_o0_np${np}_mpi
                PROPERTIES PROCESSORS ${np} TIMEOUT 600)
            foreach(store 0 1)
                add_gc_spin_test(GC_SP_MPI_${bc}_g2_m0_o${store}_np${np}_mpi
                    mpi --boundary ${bc} --gauss 2 --calmode 0
                    --store ${store} --np ${np} --nsplit ${np})
                set_tests_properties(
                    GC_SP_MPI_${bc}_g2_m0_o${store}_np${np}_mpi
                    PROPERTIES PROCESSORS ${np} TIMEOUT 600)
            endforeach()
        endforeach()
        add_gc_spin_test(GC_SP_MPI_${bc}_g4_m1_o0_np2_split1_mpi
            mpi --boundary ${bc} --gauss 4 --calmode 1 --store 0
            --np 2 --nsplit 1)
        set_tests_properties(GC_SP_MPI_${bc}_g4_m1_o0_np2_split1_mpi
            PROPERTIES PROCESSORS 2 TIMEOUT 600)
    endforeach()
endif()
foreach(bc pbc apbc)
    add_gc_spin_test(GC_SP_SR_NStore_${bc} store --boundary ${bc})
    add_gc_spin_test(GC_SP_Optimize_${bc} optimization --boundary ${bc})
    add_gc_spin_test(GC_SP_Convergence_${bc} convergence --boundary ${bc})
endforeach()
add_gc_spin_test(GC_SP_Mutation mutation)
add_gc_spin_test(GC_SP_FixtureContract fixture-contract)
add_gc_spin_test(GC_SP_PilotStats pilotstats)
add_gc_spin_test(GC_SP_ThresholdContract threshold-contract)
foreach(bc pbc apbc)
    add_gc_spin_test(GC_SP_Physical_${bc} physical --boundary ${bc})
    add_gc_spin_test(GC_SP_SR_${bc} sr --boundary ${bc})
endforeach()
foreach(calmode 0 1)
    add_gc_spin_test(GC_SP_Sample_m${calmode} sample --calmode ${calmode}
        --sample-dir ${CMAKE_SOURCE_DIR}/samples/GrandCanonical/SpinProjection)
endforeach()
add_gc_spin_test(GC_SP_Replay_OMP4_pbc_g8_m1
    replay --boundary pbc --gauss 8 --calmode 1 --store 0 --expect-threads 4)
set_tests_properties(GC_SP_Replay_OMP4_pbc_g8_m1 PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;OMP_DYNAMIC=FALSE;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE}"
    PROCESSORS 4)
set(GC_SP_INPUT_CASES
    g_zero g_negative g_fraction g_decimal g_nan g_inf g_minus_inf
    g_int_over g_huge g_long g_extra g_workspace_over g_workspace_sum_over
    s_negative s_over s_int_max s_fraction s_decimal s_nan s_inf s_int_over
    general combined spin_jastrow opttrans
    positive_g2 positive_g3 positive_g8 positive_s1 positive_s2
    compat_g1_spin_jastrow compat_g1_momentum compat_canonical_g2)
foreach(gc_sp_case ${GC_SP_INPUT_CASES})
    foreach(order early late)
        add_gc_spin_test(GC_SP_Input_${gc_sp_case}_${order}
            input --case ${gc_sp_case} --order ${order} --np 1)
        set_tests_properties(GC_SP_Input_${gc_sp_case}_${order}
            PROPERTIES TIMEOUT 60)
        if(MPI_FOUND)
            add_gc_spin_test(GC_SP_Input_${gc_sp_case}_${order}_mpi
                input --case ${gc_sp_case} --order ${order} --np 2)
            set_tests_properties(GC_SP_Input_${gc_sp_case}_${order}_mpi
                PROPERTIES PROCESSORS 2 TIMEOUT 60)
        endif()
    endforeach()
endforeach()

add_test(NAME GC_HPhi_CrossCheck
    COMMAND ${PYTHON_EXECUTABLE} compare_hphi_anomalous.py)
set_tests_properties(GC_HPhi_CrossCheck PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")

add_test(NAME GC_OddNCond_Positive
    COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py gc_invalid/base
    "NCond is ignored" allow_success "expect:initial GC particle number is 2"
    Ncond=3 NGCInitNelec=2)
set_tests_properties(GC_OddNCond_Positive PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
add_test(NAME GC_OddNCond_Positive_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py gc_invalid/base
    "NCond is ignored" allow_success "expect:initial GC particle number is 2"
    Ncond=3 NGCInitNelec=2)
set_tests_properties(GC_OddNCond_Positive_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2")

add_test(NAME GC_VacuumStorage_Positive
    COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py gc_invalid/base
    "initial GC particle number is 0" allow_success NGCInitNelec=0)
set_tests_properties(GC_VacuumStorage_Positive PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
add_test(NAME GC_VacuumStorage_Positive_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py gc_invalid/base
    "initial GC particle number is 0" allow_success NGCInitNelec=0)
set_tests_properties(GC_VacuumStorage_Positive_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2")

add_test(NAME GC_MeasureFault_Disabled
    COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py gc_invalid/base
    "Finish calculation." allow_success NSplitSize=1
    "work_tag:measure_fault_disabled")
set_tests_properties(GC_MeasureFault_Disabled PROPERTIES TIMEOUT 60
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")

foreach(gc_fault rebuild_nonfinite zero_ip)
    if(gc_fault STREQUAL "rebuild_nonfinite")
        set(gc_fault_reason rebuild_fault_reason)
    else()
        set(gc_fault_reason "expect:has a zero or nonfinite amplitude")
    endif()
    foreach(gc_fault_mode general anti)
        if(gc_fault_mode STREQUAL "anti")
            set(gc_fault_extra gc_noorbgen 2Sz=0)
        else()
            set(gc_fault_extra "")
        endif()
        add_test(NAME GC_MeasureFault_${gc_fault}_${gc_fault_mode}
            COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py
            gc_invalid/base "Error: GC measurement rank:0 sample:0"
            ${gc_fault_extra} NSplitSize=1 ${gc_fault_reason}
            "expect:GC fault injected: kind=${gc_fault} world_rank=0 sample=0"
            "work_tag:measure_${gc_fault}_${gc_fault_mode}_serial")
        set_tests_properties(
            GC_MeasureFault_${gc_fault}_${gc_fault_mode} PROPERTIES
            TIMEOUT 60
            ENVIRONMENT
              "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_GC_FAULT_MEASURE=${gc_fault}:0")
        if(MPI_FOUND)
            add_test(NAME GC_MeasureFault_${gc_fault}_${gc_fault_mode}_mpi
                COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py
                gc_invalid/base "Error: GC measurement rank:0 sample:0"
                ${gc_fault_extra} NSplitSize=1 ${gc_fault_reason}
                "expect:GC fault injected: kind=${gc_fault} world_rank=1 sample=0"
                "work_tag:measure_${gc_fault}_${gc_fault_mode}_mpi")
            set_tests_properties(
                GC_MeasureFault_${gc_fault}_${gc_fault_mode}_mpi PROPERTIES
                TIMEOUT 60 PROCESSORS 2
                ENVIRONMENT
                  "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_GC_FAULT_MEASURE=${gc_fault}:0:rank=1")
        endif()
    endforeach()
endforeach()

add_test(NAME SR_DirectSolver_ExitStatus COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_sr_exit_status.py
         $<TARGET_FILE:vmc.out>)
if(MPI_FOUND AND MPIEXEC_EXECUTABLE)
  add_test(NAME SR_DirectSolver_ExitStatus_mpi COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_sr_exit_status.py
           $<TARGET_FILE:vmc.out> ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2)
  add_test(NAME SR_DirectSolver_MultiDef_ExitStatus_mpi COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_sr_exit_status.py
           --multidef $<TARGET_FILE:vmc.out> ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2)
  set_tests_properties(SR_DirectSolver_ExitStatus_mpi SR_DirectSolver_MultiDef_ExitStatus_mpi PROPERTIES PROCESSORS 2)
endif()

foreach(lanczos_rbm_case singular weights fsz)
  add_test(NAME LanczosRBM_${lanczos_rbm_case}
      COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_lanczos_rbm.py ${lanczos_rbm_case})
  set_tests_properties(LanczosRBM_${lanczos_rbm_case} PROPERTIES
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1" TIMEOUT 120)
endforeach()
if(MPI_FOUND)
  foreach(lanczos_rbm_case singular fsz)
    add_test(NAME LanczosRBM_${lanczos_rbm_case}_mpi
        COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_lanczos_rbm.py ${lanczos_rbm_case})
    set_tests_properties(LanczosRBM_${lanczos_rbm_case}_mpi PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MVMC_MPI_PROCS=2"
        PROCESSORS 2 TIMEOUT 120)
  endforeach()
endif()

foreach(real_rbm_case
    family-charge
    family-spin
    family-general
    mixed-dispatch
    zero-point
    equivalence
    sr-direct
    sr-stored
    sr-cg
    sr-reweight
    sr-rescale
    negative-fsz
    negative-lanczos
    negative-path2)
  string(REPLACE "-" "_" real_rbm_test_suffix ${real_rbm_case})
  add_test(NAME RealRBM_${real_rbm_test_suffix}
      COMMAND ${PYTHON_EXECUTABLE} runtest_real_rbm.py ${real_rbm_case})
  set_tests_properties(RealRBM_${real_rbm_test_suffix} PROPERTIES
      ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
      RESOURCE_LOCK "real_rbm_${real_rbm_test_suffix}_workdir")
endforeach()

add_test(NAME RealRBM_family_general_omp
    COMMAND ${PYTHON_EXECUTABLE} runtest_real_rbm.py family-general)
set_tests_properties(RealRBM_family_general_omp PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_REAL_RBM_TEST_SUFFIX=_omp"
    RESOURCE_LOCK "real_rbm_family_general_omp_workdir")

if(MPI_FOUND)
  foreach(real_rbm_mpi_case family-general negative-fsz negative-lanczos negative-path2)
    string(REPLACE "-" "_" real_rbm_mpi_suffix ${real_rbm_mpi_case})
    add_test(NAME RealRBM_${real_rbm_mpi_suffix}_mpi
        COMMAND ${PYTHON_EXECUTABLE} runtest_real_rbm.py ${real_rbm_mpi_case})
    set_tests_properties(RealRBM_${real_rbm_mpi_suffix}_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_REAL_RBM_TEST_SUFFIX=_mpi"
        PROCESSORS 2
        RESOURCE_LOCK "real_rbm_${real_rbm_mpi_suffix}_mpi_workdir")
  endforeach()
endif()

add_python_backflow_helper_test(BackFlow_Helper_ChainNN)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_Identity_Complex)
add_python_vmc_test_bf_fsz_mpi(FSZ_Lanczos_Identity_Complex_mpi)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_Identity_Real)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_SpinChanging_Complex)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_CrossFamilyProbe)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_NonfiniteThreshold)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_NonfiniteWarning)
add_python_vmc_test_bf_fsz_mpi(FSZ_Lanczos_NonfiniteAggregateWarning_mpi)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_RebuildFailureWarning)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_InvalidNegativeMode)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_InvalidMode2)
add_python_vmc_test_bf_fsz_mpi(FSZ_Lanczos_InvalidMode2_mpi)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_InvalidOptimization)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_InvalidSPGaussLeg)
add_python_vmc_test_bf_fsz_mpi(FSZ_Lanczos_InvalidSPGaussLeg_mpi)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_InvalidPairHop)
add_python_vmc_test_bf_fsz(FSZ_Lanczos_InvalidReweight)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_Identity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_Lanczos_Identity_Complex_mpi)
add_python_vmc_test_bf_fsz_omp(BackFlow_FSZ_Lanczos_Identity_Complex_omp 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_Identity_Real)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_Identity_Real_Experimental)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_SpinChanging_Identity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_Lanczos_SpinChanging_Identity_Complex_mpi)
add_python_vmc_test_bf_fsz_omp(BackFlow_FSZ_Lanczos_SpinChanging_Identity_Complex_omp 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_SpinChanging_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_omp(BackFlow_FSZ_Lanczos_SpinChanging_NonIdentity_Complex_omp 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_MomentumProjection_Identity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_MomentumProjection_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_AP_Identity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_Lanczos_AP_Identity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_AP_Identity_Real_Experimental)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_AP_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_Lanczos_AP_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_NonfiniteThreshold)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_Lanczos_NonfiniteThreshold_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_NonfiniteWarning)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_Lanczos_NonfiniteAggregateWarning_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_RebuildFailureWarning)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_ProfileIsolation)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_InvalidMode2)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_AP_InvalidMode2)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_InvalidOptimization)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_InvalidSPGaussLeg)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_InvalidPairHop)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_InvalidExchange)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Lanczos_InvalidInterAll)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvalidExUpdatePath1)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_InvalidExUpdatePath1_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_IdentityEnergy_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_IdentityEnergy_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_NBody_Dispatch_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SpinChanging_C1_Identity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_SpinChanging_C1_Identity_Complex_mpi)
add_python_vmc_test_bf_fsz_omp(BackFlow_FSZ_SpinChanging_C1_Identity_Complex_omp 4)
add_python_vmc_test_bf_fsz_omp_nested_off(BackFlow_FSZ_SpinChanging_C1_Identity_Complex_omp_nested_off 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SpinChanging_C1_MomentumProjection_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SpinChanging_C1_MomentumProjection_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_SpinChanging_C1_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SpinChanging_C1_Reject_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_SpinChanging_C1_RankFallback_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SpinChanging_C2_Identity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_SpinChanging_C2_Identity_Complex_mpi)
add_python_vmc_test_bf_fsz_omp(BackFlow_FSZ_SpinChanging_C2_Identity_Complex_omp 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SpinChanging_C2_MomentumProjection_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SpinChanging_C2_MomentumProjection_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SpinChanging_C2_Order_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_C2_Detail_Profile_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_C2_Detail_Profile_Complex_mpi)
add_python_vmc_test_bf_fsz_omp(BackFlow_FSZ_C2_Detail_Profile_Complex_omp 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_C2_MatrixFree_Paths_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_C2_MatrixFree_Paths_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz_omp(BackFlow_FSZ_C2_MatrixFree_Paths_NonIdentity_Complex_omp 4)
add_python_vmc_test_bf_fsz(BackFlow_ReweightAccepted)
add_python_vmc_test_bf_fsz_mpi(BackFlow_ReweightAccepted_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvalidSpinChangingTransfer)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvalidSpinChangingOneBodyG)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvalidSpinChangingTwoBodyG)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvalidSpinChangingTwoBodyGEx)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvalidReweight)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_InvalidReweight_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_TwoBodyG_StaleBase_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_AffectedRows_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_AffectedRows_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_PfUpdate_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_PfUpdate_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz_mpi_procs(BackFlow_FSZ_PfUpdate_MoreRanks_NonIdentity_Complex_mpi 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_PfUpdate_Fallback_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_PfUpdate_ExactZeroFallback_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_PfUpdate_LapackFallback_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_PfUpdate_RankFallback_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_PfUpdate_DirectFull_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_PfUpdate_PermutedLabels_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_PfUpdate_ExplicitState_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_PfUpdate_InvalidArguments_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvUpdate_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_InvUpdate_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvDetailProfile_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_InvDetailProfile_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvResidualGemm_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_InvResidualGemm_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvWoodburyGemm_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_InvWoodburyGemm_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvScanFusion_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_InvScanFusion_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz_mpi_procs(BackFlow_FSZ_InvUpdate_MoreRanks_NonIdentity_Complex_mpi 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvUpdate_Fallback_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvUpdate_GetrfFallback_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvUpdate_GetriFallback_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_InvUpdate_RankFallback_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvUpdate_DirectFull_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvUpdate_ExplicitState_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_InvUpdate_InvalidArguments_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_MatrixFreeRows_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_MatrixFreeRows_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz_omp(BackFlow_FSZ_MatrixFreeRows_NonIdentity_Complex_omp 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_MatrixFreeRows_InvalidArguments_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_MultiMoveRows_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_MultiMoveRows_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz_omp(BackFlow_FSZ_MultiMoveRows_NonIdentity_Complex_omp 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_MultiMoveRows_InvalidArguments_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_GreenMatrixFree_Lazy_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_GreenMatrixFree_Lazy_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz_omp(BackFlow_FSZ_GreenMatrixFree_Lazy_NonIdentity_Complex_omp 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SamplingMatrixFree_Lazy_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_SamplingMatrixFree_Lazy_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz_omp(BackFlow_FSZ_SamplingMatrixFree_Lazy_NonIdentity_Complex_omp 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SamplingMatrixFree_Reject_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_SamplingMatrixFree_Reject_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_MomentumProjection_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_MomentumProjection_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_MomentumProjection_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SRDiff_Identity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_SRDiff_Identity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SRDiff_MomentumProjection_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SRDiff_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SRDiff_MomentumProjection_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SRDiff_SpinChanging_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SRDiff_AP_NonIdentity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_SRDiff_AP_NonIdentity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SRDiff_AP_NonIdentity_Real)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SRDiff_AP_OptTrans_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SRDiff_AP_OrbitalSign_NonIdentity_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_AP_Identity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_AP_Identity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_AP_Identity_Real)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_AP_NonIdentity_RealVsComplex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_InvalidSpinChangingOneBodyG_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Optimization_Identity_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_Optimization_Identity_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Optimization_Identity_Real)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Optimization_MomentumProjection_Complex)
add_python_vmc_test_bf_fsz_mpi(BackFlow_FSZ_Optimization_MomentumProjection_Complex_mpi)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Optimization_BackFlowParams_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Optimization_StoredO_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Optimization_SRCG_Complex)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_Optimization_AllFixed_Invalid)
add_python_vmc_test_bf_fsz_mpi_procs(BackFlow_FSZ_Optimization_NSplitSize_mpi 4)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_SpinChanging_C_Optimization_NonIdentity_Complex)
add_python_vmc_test_bf(BackFlow_Identity_Complex BackFlow_Identity_Complex)
add_python_vmc_test_bf_lanczos(BackFlow_Lanczos_Identity_Complex BackFlow_Identity_Complex)
add_test(NAME BackFlow_Lanczos_Identity_Real
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real --lanczos-mode 1 --expect-error "power-Lanczos support mismatch")
set_tests_properties(BackFlow_Lanczos_Identity_Real PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Lanczos_Identity_Real")
add_test(NAME BackFlow_Lanczos_Identity_Real_Experimental
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real --lanczos-mode 1 --lanczos-support-mode 1 --compare-no-bf-lanczos)
set_tests_properties(BackFlow_Lanczos_Identity_Real_Experimental PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_LANCZOS_ORACLE_DUMP=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Lanczos_Identity_Real_Experimental")
add_python_vmc_test_bf_lanczos_mpi(BackFlow_Lanczos_Identity_Complex_mpi BackFlow_Identity_Complex)
add_test(NAME BackFlow_Lanczos_Identity_Complex_omp
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex --lanczos-mode 1 --compare-no-bf-lanczos)
set_tests_properties(BackFlow_Lanczos_Identity_Complex_omp PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_LANCZOS_ORACLE_DUMP=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Lanczos_Identity_Complex_omp")
add_python_vmc_test_bf_lanczos_nonidentity(BackFlow_Lanczos_NonIdentity_Complex BackFlow_Identity_Complex)
add_test(NAME BackFlow_Lanczos_NonIdentity_Complex_omp
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex --lanczos-mode 1 --use-nonidentity-init --lanczos-samples 128)
set_tests_properties(BackFlow_Lanczos_NonIdentity_Complex_omp PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Lanczos_NonIdentity_Complex_omp")
add_python_vmc_test_bf_lanczos_nonidentity(BackFlow_Lanczos_NonIdentity_Real BackFlow_Identity_Real)
add_python_vmc_test_bf_lanczos_invalid(BackFlow_Lanczos_InvalidMode2 BackFlow_Identity_Complex 2 "supports only NLanczosMode==1")
function(add_python_vmc_test_bf_drift_log test_name model mode procs)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf_drift_log.py ${model} --mode ${mode})
    if(procs)
        set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=${procs};MVMC_BF_TEST_WORK_SUFFIX=_${test_name}")
    else()
        set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_${test_name}")
    endif()
endfunction(add_python_vmc_test_bf_drift_log)
add_python_vmc_test_bf_drift_log(BackFlow_Lanczos_DriftLog_Real BackFlow_Identity_Real drift "")
add_python_vmc_test_bf_drift_log(BackFlow_Lanczos_DriftLog_Complex BackFlow_Identity_Complex drift "")
add_python_vmc_test_bf_drift_log(BackFlow_Lanczos_DriftLog_Real_mpi BackFlow_Identity_Real drift 2)
add_python_vmc_test_bf_drift_log(BackFlow_Reweight_Real BackFlow_Identity_Real reweight "")
add_python_vmc_test_bf_drift_log(BackFlow_Reweight_Real_mpi BackFlow_Identity_Real reweight 2)
add_test(NAME BackFlow_Lanczos_InvalidOptimization
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex --lanczos-mode 1 --vmc-cal-mode 0 --expect-error "requires NVMCCalMode==1")
set_tests_properties(BackFlow_Lanczos_InvalidOptimization PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Lanczos_InvalidOptimization")
add_test(NAME BackFlow_Lanczos_NonfiniteThreshold
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex --lanczos-mode 1 --expect-lanczos-nonfinite)
set_tests_properties(BackFlow_Lanczos_NonfiniteThreshold PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_LANCZOS_TEST_NONFINITE_SAMPLE=0;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Lanczos_NonfiniteThreshold")
add_test(NAME BackFlow_Lanczos_NonfiniteWarning
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex --lanczos-mode 1 --expect-lanczos-warning)
set_tests_properties(BackFlow_Lanczos_NonfiniteWarning PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_LANCZOS_TEST_NONFINITE_SAMPLE=0;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Lanczos_NonfiniteWarning")
add_test(NAME BackFlow_Lanczos_NonfiniteAggregateWarning_mpi
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex --lanczos-mode 1 --lanczos-samples 75 --expect-lanczos-warning-count 1/150)
set_tests_properties(BackFlow_Lanczos_NonfiniteAggregateWarning_mpi PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_LANCZOS_TEST_NONFINITE_SAMPLE=0;MVMC_LANCZOS_TEST_NONFINITE_PARENT_RANK=0;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Lanczos_NonfiniteAggregateWarning_mpi")
add_test(NAME BackFlow_Lanczos_RebuildFailureWarning
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex --lanczos-mode 1 --expect-lanczos-warning)
set_tests_properties(BackFlow_Lanczos_RebuildFailureWarning PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_LANCZOS_TEST_REBUILD_FAILURES=1;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Lanczos_RebuildFailureWarning")
add_python_vmc_test_bf_compact(BackFlow_Compact_Identity_Complex BackFlow_Identity_Complex)
add_test(NAME BackFlow_Identity_Complex_MultiQP
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --expect-nqp-full 2 --compare-no-bf-energy --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_Identity_Complex_MultiQP PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Identity_Complex_MultiQP")
add_test(NAME BackFlow_Identity_Real_MultiQP
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --expect-nqp-full 2 --compare-no-bf-energy --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_Identity_Real_MultiQP PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Identity_Real_MultiQP")
add_python_vmc_test_bf_mpi(BackFlow_Identity_Complex_mpi BackFlow_Identity_Complex)
add_python_vmc_test_bf_energy_omp_nqp(BackFlow_IdentityEnergy_Real BackFlow_Identity_Real 1 1)
add_test(NAME BackFlow_Identity_Real_MultiQP_L8s1
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP_L8s1 --expect-nqp-full 2 --compare-no-bf-energy --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_Identity_Real_MultiQP_L8s1 PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Identity_Real_MultiQP_L8s1")
add_test(NAME BackFlow_Identity_Real_MultiQP_L8s4
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP_L8s4 --expect-nqp-full 2 --compare-no-bf-energy --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_Identity_Real_MultiQP_L8s4 PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Identity_Real_MultiQP_L8s4")
add_python_vmc_test_bf_energy_omp_nqp(BackFlow_IdentityEnergy_InterAll_Real BackFlow_Identity_InterAll_Real 1 1)
add_python_vmc_test_bf_energy_omp_nqp(BackFlow_IdentityEnergy_InterAll_Complex BackFlow_Identity_InterAll_Complex 1 1)
add_python_vmc_test_bf_energy_omp_nqp(BackFlow_IdentityEnergy_InterAll_Complex_omp BackFlow_Identity_InterAll_Complex 4 1)
add_python_vmc_test_bf_energy_mpi_nqp(BackFlow_IdentityEnergy_InterAll_Complex_mpi BackFlow_Identity_InterAll_Complex 1)
add_python_vmc_test_bf_real_complex_nonidentity(BackFlow_NonIdentity_InterAll_RealComplex BackFlow_Identity_InterAll_Real BackFlow_Identity_InterAll_Complex 1)
add_python_vmc_test_bf_real_complex_nonidentity(BackFlow_NonIdentity_InterAll_RealComplex_omp BackFlow_Identity_InterAll_Real BackFlow_Identity_InterAll_Complex 4)
add_python_vmc_test_bf_green2_l6(BackFlow_Green2_L6_Real BackFlow_Green2_L6_Real 1 0)
add_python_vmc_test_bf_green2_l6(BackFlow_Green2_L6_Complex BackFlow_Green2_L6_Complex 1 1)
add_python_vmc_test_bf_green2_l6(BackFlow_Green2_L6_Complex_omp BackFlow_Green2_L6_Complex 4 1)
add_python_vmc_test_bf_sampler_rebuild(BackFlow_SamplerRebuild_Sparse_Real BackFlow_Sampler_L8_Real 1 2 TRUE)
add_python_vmc_test_bf_sampler_rebuild(BackFlow_SamplerRebuild_Sparse_Complex BackFlow_Sampler_L8_Complex 1 2 TRUE)
add_python_vmc_test_bf_sampler_rebuild(BackFlow_SamplerRebuild_Dense_Real BackFlow_Sampler_L8_Real 1 0 FALSE)
add_python_vmc_test_bf_sampler_rebuild(BackFlow_SamplerRebuild_Dense_Complex_omp BackFlow_Sampler_L8_Complex 4 0 FALSE)
add_python_vmc_test_bf_sampler_rebuild_mpi(BackFlow_SamplerRebuild_Sparse_Real_mpi_split BackFlow_Sampler_L8_Real 2 TRUE)
add_python_vmc_test_bf_sampler_rebuild_mpi(BackFlow_SamplerRebuild_Sparse_Complex_mpi_split BackFlow_Sampler_L8_Complex 2 TRUE)
add_python_vmc_test_bf_sampler_rebuild_mpi(BackFlow_SamplerRebuild_Sparse_Real_mpi BackFlow_Sampler_L8_Real 1 FALSE)
add_python_vmc_test_bf_sampler_rebuild_mpi(BackFlow_SamplerRebuild_Sparse_Complex_mpi BackFlow_Sampler_L8_Complex 1 FALSE)
add_test(NAME BackFlow_SamplerDumpParser_SplitLoop_Unit
         COMMAND ${PYTHON_EXECUTABLE} test_bf_sampler_dump_parser.py)
set_tests_properties(BackFlow_SamplerDumpParser_SplitLoop_Unit PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_python_vmc_test_bf_invalid_custom(BackFlow_InvalidAsymmetricRange BackFlow_InvalidAsymmetricRange "BFRange must be mutual")
set_tests_properties(
    BackFlow_IdentityEnergy_InterAll_Real
    BackFlow_IdentityEnergy_InterAll_Complex
    BackFlow_IdentityEnergy_InterAll_Complex_omp
    BackFlow_IdentityEnergy_InterAll_Complex_mpi
    BackFlow_NonIdentity_InterAll_RealComplex
    BackFlow_NonIdentity_InterAll_RealComplex_omp
    PROPERTIES RESOURCE_LOCK "bf_interall_identity_workdir")
add_python_vmc_test_bf(BackFlow_Optimization_Complex BackFlow_Optimization_Complex)

# --- BackFlow exchange update (NExUpdatePath=1, non-FSZ samplers) ---
# Identity BF with exchange must reproduce the no-BF sampler (same RNG stream).
# Non-identity runs are validated by the full-rebuild oracle
# (MVMC_BF_PF_UPDATE_CHECK=1: proposal / accept / reject stages) and must see
# accepted and rejected exchange moves (--expect-exchange-events).
function(add_python_vmc_test_bf_exchange_identity test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model}
             --ex-update-path 1 --set-vmc-sample 400 --compare-no-bf-energy)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_${test_name}")
endfunction(add_python_vmc_test_bf_exchange_identity)

function(add_python_vmc_test_bf_exchange_nonidentity test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model}
             --ex-update-path 1 --set-vmc-sample 400 --use-nonidentity-init --expect-exchange-events)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_PF_UPDATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_${test_name}")
endfunction(add_python_vmc_test_bf_exchange_nonidentity)

function(add_python_vmc_test_bf_exchange_nonidentity_mpi test_name model)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model}
             --ex-update-path 1 --set-vmc-sample 400 --use-nonidentity-init --expect-exchange-events)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_BF_PF_UPDATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_${test_name}")
endfunction(add_python_vmc_test_bf_exchange_nonidentity_mpi)

function(add_python_vmc_test_bf_exchange_nonidentity_omp test_name model threads)
    add_test(NAME ${test_name} COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py ${model}
             --ex-update-path 1 --set-vmc-sample 400 --use-nonidentity-init --expect-exchange-events)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=${threads};OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;MVMC_BF_PF_UPDATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_${test_name}")
endfunction(add_python_vmc_test_bf_exchange_nonidentity_omp)

add_python_vmc_test_bf_exchange_identity(BackFlow_Exchange_Identity_Real BackFlow_Identity_Real)
add_python_vmc_test_bf_exchange_identity(BackFlow_Exchange_Identity_Complex BackFlow_Identity_Complex)
add_python_vmc_test_bf_exchange_nonidentity(BackFlow_Exchange_NonIdentity_Real BackFlow_Identity_Real)
add_python_vmc_test_bf_exchange_nonidentity(BackFlow_Exchange_NonIdentity_Complex BackFlow_Identity_Complex)
add_python_vmc_test_bf_exchange_nonidentity_mpi(BackFlow_Exchange_NonIdentity_Real_mpi BackFlow_Identity_Real)
add_python_vmc_test_bf_exchange_nonidentity_mpi(BackFlow_Exchange_NonIdentity_Complex_mpi BackFlow_Identity_Complex)
add_python_vmc_test_bf_exchange_nonidentity_omp(BackFlow_Exchange_NonIdentity_Real_omp BackFlow_Identity_Real 4)
add_python_vmc_test_bf_exchange_nonidentity_omp(BackFlow_Exchange_NonIdentity_Complex_omp BackFlow_Identity_Complex 4)
# single-rank real/complex agreement of the non-identity exchange sampler
add_test(NAME BackFlow_Exchange_RealComplex_NonIdentity
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real
                 --ex-update-path 1 --set-vmc-sample 400
                 --compare-real-complex-nonidentity BackFlow_Identity_Complex --expect-exchange-events)
set_tests_properties(BackFlow_Exchange_RealComplex_NonIdentity PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_PF_UPDATE_CHECK=1")
# SR optimization with exchange sampling and opt-output restart consistency
add_test(NAME BackFlow_Exchange_Optimization_OptOutputRestart
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex
                 --ex-update-path 1 --check-opt-output-restart
                 --reject-output "Error:" --reject-output "error:")
set_tests_properties(BackFlow_Exchange_Optimization_OptOutputRestart PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_PF_UPDATE_CHECK=1")
add_test(NAME BackFlow_Exchange_Optimization_OptOutputRestart_mpi
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex
                 --ex-update-path 1 --check-opt-output-restart
                 --reject-output "Error:" --reject-output "error:")
set_tests_properties(BackFlow_Exchange_Optimization_OptOutputRestart_mpi PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_BF_PF_UPDATE_CHECK=1")
# unsupported local update path (pure-spin / weighted update family) is still rejected
add_test(NAME BackFlow_Invalid_ExUpdatePath2
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real
                 --ex-update-path 2 --expect-error "supports only NExUpdatePath==0 or 1")
set_tests_properties(BackFlow_Invalid_ExUpdatePath2 PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
add_python_vmc_test_bf_compact(BackFlow_Compact_Optimization_Complex BackFlow_Optimization_Complex)
add_python_vmc_test_bf_compact(BackFlow_Compact_Optimization_Real BackFlow_Optimization_Real)
add_python_vmc_test_bf_energy_clean_omp_nqp(BackFlow_Optimization_Real BackFlow_Optimization_Real 1 1)
add_test(NAME BackFlow_Optimization_Real_MultiQP
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Real_MultiQP --expect-nqp-full 2 --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_Optimization_Real_MultiQP PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Optimization_Real_MultiQP")
add_test(NAME BackFlow_Optimization_Complex_MultiQP
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex_MultiQP --expect-nqp-full 2 --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_Optimization_Complex_MultiQP PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Optimization_Complex_MultiQP")
add_test(NAME BackFlow_Optimization_Complex_MultiQP_mpi
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex_MultiQP --expect-nqp-full 2 --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_Optimization_Complex_MultiQP_mpi PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_BF_MULTI_QP_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Optimization_Complex_MultiQP_mpi")
# exchange update on the canonical multi-QP path: sampling must stay on the
# full-rebuild route (no legacy incremental updates) with the state audit on,
# and every run must see accepted and rejected exchange moves
add_test(NAME BackFlow_MultiQP_Exchange_PBC_Complex
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --set-ex-update-path 1 --check-multiqp-full-rebuild --expect-exchange-profile)
set_tests_properties(BackFlow_MultiQP_Exchange_PBC_Complex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_MULTI_QP_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Exchange_PBC_Complex")
add_test(NAME BackFlow_MultiQP_Exchange_PBC_Real
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --set-ex-update-path 1 --check-multiqp-full-rebuild --expect-exchange-profile)
set_tests_properties(BackFlow_MultiQP_Exchange_PBC_Real PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_MULTI_QP_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Exchange_PBC_Real")
add_test(NAME BackFlow_MultiQP_Exchange_PBC_Real_mpi
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --set-ex-update-path 1 --check-multiqp-full-rebuild --expect-exchange-profile)
set_tests_properties(BackFlow_MultiQP_Exchange_PBC_Real_mpi PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_BF_MULTI_QP_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Exchange_PBC_Real_mpi")
add_test(NAME BackFlow_MultiQP_Exchange_AP_Real
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --set-ex-update-path 1 --use-ap-projection --check-multiqp-full-rebuild --expect-exchange-profile)
set_tests_properties(BackFlow_MultiQP_Exchange_AP_Real PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_MULTI_QP_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Exchange_AP_Real")
add_test(NAME BackFlow_MultiQP_Exchange_AP_Real_mpi
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --set-ex-update-path 1 --use-ap-projection --check-multiqp-full-rebuild --expect-exchange-profile)
set_tests_properties(BackFlow_MultiQP_Exchange_AP_Real_mpi PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_BF_MULTI_QP_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Exchange_AP_Real_mpi")
# the non-identity initial state drives the chain toward doubly occupied
# configurations where exchange candidates are rare, so sample longer to keep
# the accept/reject coverage assertion non-vacuous
add_test(NAME BackFlow_MultiQP_Exchange_NonIdentity_PBC_Real
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --set-ex-update-path 1 --use-nonidentity-init --set-vmc-sample 640 --check-multiqp-full-rebuild --expect-exchange-profile)
set_tests_properties(BackFlow_MultiQP_Exchange_NonIdentity_PBC_Real PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_MULTI_QP_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Exchange_NonIdentity_PBC_Real")
add_test(NAME BackFlow_MultiQP_SampleState_PBC_Complex
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_SampleState_PBC_Complex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_MULTI_QP_STATE_CHECK=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_SampleState_PBC_Complex")
add_test(NAME BackFlow_MultiQP_SampleState_AP_Real_RebuildFailure
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --use-ap-projection --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_SampleState_AP_Real_RebuildFailure PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_MULTI_QP_STATE_CHECK=1;MVMC_BF_MULTI_QP_INJECT_REBUILD_FAILURE=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_SampleState_AP_Real_RebuildFailure")
add_test(NAME BackFlow_MultiQP_ProjBF_OrbitalFD_PBC
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex_MultiQP --compare-proj-bf-finite-diff --use-nonidentity-init --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_ProjBF_OrbitalFD_PBC PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_ProjBF_OrbitalFD_PBC")
add_test(NAME BackFlow_MultiQP_ProjBF_OrbitalFD_AP
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex_MultiQP --compare-proj-bf-finite-diff --use-nonidentity-init --use-ap-projection --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_ProjBF_OrbitalFD_AP PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_ProjBF_OrbitalFD_AP")
add_test(NAME BackFlow_MultiQP_PhysicalCovariance_AP
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex_MultiQP --compare-proj-bf-finite-diff --use-nonidentity-init --use-ap-projection --use-full-projection-group --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_PhysicalCovariance_AP PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_PhysicalCovariance_AP")
add_test(NAME BackFlow_SingleQP_NonIdentity_CanonicalFallback
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex_MultiQP --compare-proj-bf-finite-diff --use-nonidentity-init --reverse-projection-order --use-single-projection-row --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_SingleQP_NonIdentity_CanonicalFallback PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_SingleQP_NonIdentity_CanonicalFallback")
add_test(NAME BackFlow_SingleQP_AP_LegacyPath
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex_MultiQP --compare-proj-bf-finite-diff --use-nonidentity-init --use-ap-projection --use-single-projection-row --check-bf-legacy-route)
set_tests_properties(BackFlow_SingleQP_AP_LegacyPath PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_SingleQP_AP_LegacyPath")
add_test(NAME BackFlow_SingleQP_AP_CanonicalFallback
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex_MultiQP --compare-proj-bf-finite-diff --use-nonidentity-init --use-ap-projection --use-single-projection-row --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_SingleQP_AP_CanonicalFallback PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_FORCE_CANONICAL_NONFSZ=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_SingleQP_AP_CanonicalFallback")
add_python_vmc_test_bf_projection_variants(BackFlow_MultiQP_OrderInvariant_PBC pbc)
add_python_vmc_test_bf_projection_variants(BackFlow_MultiQP_OrderInvariant_AP_Mutation ap)
add_test(NAME BackFlow_MultiQP_Green1_PBC_Complex
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --check-bf-green1-bruteforce --use-nonidentity-init --expect-all-complex-flag 1 --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_Green1_PBC_Complex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green1_PBC_Complex")
add_test(NAME BackFlow_MultiQP_Green1_PBC_Real
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --check-bf-green1-bruteforce --use-nonidentity-init --expect-all-complex-flag 0 --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_Green1_PBC_Real PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green1_PBC_Real")
add_test(NAME BackFlow_MultiQP_Green1_AP_Complex
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --check-bf-green1-bruteforce --use-nonidentity-init --expect-all-complex-flag 1 --use-ap-projection --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_Green1_AP_Complex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green1_AP_Complex")
add_test(NAME BackFlow_MultiQP_Green1_AP_Real
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --check-bf-green1-bruteforce --use-nonidentity-init --expect-all-complex-flag 0 --use-ap-projection --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_Green1_AP_Real PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green1_AP_Real")
add_test(NAME BackFlow_MultiQP_Green2_PBC_Complex
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --check-bf-green2-bruteforce --use-nonidentity-init --expect-all-complex-flag 1 --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_Green2_PBC_Complex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green2_PBC_Complex")
add_test(NAME BackFlow_MultiQP_Green2_PBC_Real
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --check-bf-green2-bruteforce --use-nonidentity-init --expect-all-complex-flag 0 --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_Green2_PBC_Real PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green2_PBC_Real")
add_test(NAME BackFlow_MultiQP_Green2_AP_Complex
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --check-bf-green2-bruteforce --use-nonidentity-init --expect-all-complex-flag 1 --use-ap-projection --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_Green2_AP_Complex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green2_AP_Complex")
add_test(NAME BackFlow_MultiQP_Green2_AP_Real
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --check-bf-green2-bruteforce --use-nonidentity-init --expect-all-complex-flag 0 --use-ap-projection --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_Green2_AP_Real PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green2_AP_Real")
add_test(NAME BackFlow_MultiQP_Green1_Failure_Complex
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --use-ap-projection --expect-error "BackFlow canonical Green evaluation failed")
set_tests_properties(BackFlow_MultiQP_Green1_Failure_Complex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_CANONICAL_GREEN_INJECT_FAILURE=complex1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green1_Failure_Complex")
add_test(NAME BackFlow_MultiQP_Green1_Failure_Real
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --use-ap-projection --expect-error "BackFlow canonical Green evaluation failed")
set_tests_properties(BackFlow_MultiQP_Green1_Failure_Real PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_CANONICAL_GREEN_INJECT_FAILURE=real1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green1_Failure_Real")
add_test(NAME BackFlow_MultiQP_Green2_Failure_Complex
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --use-ap-projection --compare-no-bf-twobodyg --expect-error "BackFlow canonical Green evaluation failed")
set_tests_properties(BackFlow_MultiQP_Green2_Failure_Complex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_CANONICAL_GREEN_INJECT_FAILURE=complex2;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green2_Failure_Complex")
add_test(NAME BackFlow_MultiQP_Green2_Failure_Real
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --use-ap-projection --check-bf-green2-bruteforce --expect-error "BackFlow canonical Green evaluation failed")
set_tests_properties(BackFlow_MultiQP_Green2_Failure_Real PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_CANONICAL_GREEN_INJECT_FAILURE=real2;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green2_Failure_Real")
add_test(NAME BackFlow_MultiQP_Green1_Failure_Complex_mpi
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --use-ap-projection --expect-error "BackFlow canonical Green evaluation failed")
set_tests_properties(BackFlow_MultiQP_Green1_Failure_Complex_mpi PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_BF_CANONICAL_GREEN_INJECT_FAILURE=complex1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green1_Failure_Complex_mpi")
add_test(NAME BackFlow_MultiQP_Green_PfZero_Complex
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --use-ap-projection --use-nonidentity-init)
set_tests_properties(BackFlow_MultiQP_Green_PfZero_Complex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_CANONICAL_PF_INJECT_ZERO=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Green_PfZero_Complex")
add_test(NAME BackFlow_MultiQP_Lanczos_PBC_Complex
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --lanczos-mode 1 --lanczos-samples 32 --compare-no-bf-lanczos --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_Lanczos_PBC_Complex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_LANCZOS_ORACLE_DUMP=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Lanczos_PBC_Complex")
add_test(NAME BackFlow_MultiQP_Lanczos_AP_Complex
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --lanczos-mode 1 --lanczos-samples 32 --compare-no-bf-lanczos --use-ap-projection --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_Lanczos_AP_Complex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_LANCZOS_ORACLE_DUMP=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Lanczos_AP_Complex")
add_test(NAME BackFlow_MultiQP_Lanczos_AP_Real
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --lanczos-mode 1 --lanczos-samples 32 --compare-no-bf-lanczos --use-ap-projection --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_Lanczos_AP_Real PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_LANCZOS_ORACLE_DUMP=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Lanczos_AP_Real")
add_test(NAME BackFlow_MultiQP_Lanczos_AP_Complex_mpi
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --lanczos-mode 1 --lanczos-samples 32 --compare-no-bf-lanczos --use-ap-projection --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_Lanczos_AP_Complex_mpi PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_BF_LANCZOS_STATE_CHECK=1;MVMC_LANCZOS_ORACLE_DUMP=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_Lanczos_AP_Complex_mpi")
add_test(NAME BackFlow_MultiQP_NBody_Components_PBC
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --check-bf-nbody-components --use-nonidentity-init --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_NBody_Components_PBC PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_NBody_Components_PBC")
add_test(NAME BackFlow_MultiQP_NBody_State_PBC
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --check-bf-nbody-dispatch --check-bf-nbody-state --use-nonidentity-init --use-asymmetric-complex-projection-weights --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_NBody_State_PBC PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_NBody_State_PBC")
add_test(NAME BackFlow_MultiQP_NBody_State_AP
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --check-bf-nbody-dispatch --check-bf-nbody-state --use-nonidentity-init --use-ap-projection --use-asymmetric-complex-projection-weights --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_NBody_State_AP PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_NBody_State_AP")
add_test(NAME BackFlow_MultiQP_NBody_State_AP_mpi
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex_MultiQP --check-bf-nbody-dispatch --check-bf-nbody-state --use-nonidentity-init --use-ap-projection --use-asymmetric-complex-projection-weights --check-multiqp-full-rebuild)
set_tests_properties(BackFlow_MultiQP_NBody_State_AP_mpi PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_NBody_State_AP_mpi")
add_test(NAME BackFlow_MultiQP_AP_NonIdentity_RealVsComplex
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Real_MultiQP --compare-real-complex-nonidentity BackFlow_Identity_Complex_MultiQP --use-ap-projection --reject-output "Error:" --reject-output "error:")
set_tests_properties(BackFlow_MultiQP_AP_NonIdentity_RealVsComplex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_MultiQP_AP_NonIdentity_RealVsComplex")
add_test(NAME BackFlow_HPhi_FixtureContract
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf_hphi.py fixture)
set_tests_properties(BackFlow_HPhi_FixtureContract PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
add_test(NAME BackFlow_HPhi_PBC_Optimization
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf_hphi.py pbc)
set_tests_properties(BackFlow_HPhi_PBC_Optimization PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1"
    TIMEOUT 600)
add_test(NAME BackFlow_HPhi_APBC_Optimization
         COMMAND ${PYTHON_EXECUTABLE} runtest_bf_hphi.py apbc)
set_tests_properties(BackFlow_HPhi_APBC_Optimization PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1"
    TIMEOUT 600)
add_python_vmc_test_bf_twobodyg_omp_nqp(BackFlow_Identity_TwoBodyG_Complex BackFlow_Identity_Complex 1 1)
add_python_vmc_test_bf_twobodyg_mpi(BackFlow_Identity_TwoBodyG_Complex_mpi BackFlow_Identity_Complex 1)
add_python_vmc_test_bf_twobodygex_omp_nqp(BackFlow_Identity_TwoBodyGEx_Complex BackFlow_Identity_Complex 1 1)
add_python_vmc_test_bf_twobodygex_mpi(BackFlow_Identity_TwoBodyGEx_Complex_mpi BackFlow_Identity_Complex 1)
add_python_vmc_test_bf_green2_bruteforce(BackFlow_NonIdentity_TwoBodyG_BruteForce BackFlow_Identity_Complex 1 1)
add_python_vmc_test_bf_green2_bruteforce(BackFlow_NonIdentity_TwoBodyG_BruteForce_Real BackFlow_Identity_Real 1 0)
add_python_vmc_test_bf_nbody_components(BackFlow_NBody_Components_NonFSZ BackFlow_Identity_Complex)
add_python_vmc_test_bf_nbody_components_mpi_nsplit(BackFlow_NBody_Components_NonFSZ_MPI4Split2_mpi BackFlow_Identity_Complex 4 2)
add_python_vmc_test_bf_nbody_dispatch(BackFlow_NBody_Dispatch_NonFSZ BackFlow_Identity_Complex)
add_python_vmc_test_bf_nbody_state(BackFlow_NBody_State_NonFSZ BackFlow_Identity_Complex)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_Workspace BackFlow_Identity_Complex workspace)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_Candidate BackFlow_Identity_Complex candidate)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_Pfaffian BackFlow_Identity_Complex pfaffian)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_InvalidStage BackFlow_Identity_Complex invalid-stage)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_InvalidTerm BackFlow_Identity_Complex invalid-term)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_InvalidStateCheck BackFlow_Identity_Complex invalid-state-check)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_MissingStage BackFlow_Identity_Complex missing-stage)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_MissingTerm BackFlow_Identity_Complex missing-term)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBodyG_Failure_Workspace BackFlow_Identity_Complex nbodyg-workspace)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBodyG_Failure_Candidate BackFlow_Identity_Complex nbodyg-candidate)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBodyG_Failure_Pfaffian BackFlow_Identity_Complex nbodyg-pfaffian)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_InvalidTermNonNumeric BackFlow_Identity_Complex invalid-term-nonnumeric)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_InvalidTermOverflow BackFlow_Identity_Complex invalid-term-overflow)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_InvalidTermPlus BackFlow_Identity_Complex invalid-term-plus)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_InvalidTermSpace BackFlow_Identity_Complex invalid-term-space)
add_python_vmc_test_bf_nbody_failure(BackFlow_NBody_Failure_InvalidTermOutOfRange BackFlow_Identity_Complex invalid-term-out-of-range)
add_python_vmc_test_bf_nbody_failure_mpi(BackFlow_NBody_Failure_InvalidTermNonNumeric_mpi BackFlow_Identity_Complex invalid-term-nonnumeric)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_NBody_State)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_NBody_Failure_Workspace)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_NBody_Failure_Candidate)
add_python_vmc_test_bf_fsz(BackFlow_FSZ_NBody_Failure_Pfaffian)
add_test(
    NAME BackFlow_Complex_CopyIndex_Private_Source
    COMMAND ${PYTHON_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_backflow_omp_private.py
            ${CMAKE_SOURCE_DIR}/src/mVMC/backflow_measure.c)
add_test(
    NAME BackFlow_Complex_CopyIndex_OMP4
    COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Identity_Complex
            --expect-nqp-full 1
            --compare-no-bf-twobodyg
            --reject-output "Error:"
            --reject-output "error:")
set_tests_properties(
    BackFlow_Complex_CopyIndex_OMP4
    PROPERTIES ENVIRONMENT
               "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=4;MVMC_BF_TEST_WORK_SUFFIX=_BackFlow_Complex_CopyIndex_OMP4")
add_python_vmc_test_bf_real_complex_nonidentity(BackFlow_NonIdentity_RealVsComplex BackFlow_Identity_Real BackFlow_Identity_Complex 1)
add_python_vmc_test_bf_opt_output_restart(BackFlow_Optimization_OptOutputRestart BackFlow_Optimization_Complex 1)
add_test(
    NAME BackFlow_Optimization_SingleSampleOptOutputRestart
    COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex
            --check-opt-output-restart
            --opt-output-samples 1
            --reject-output "Error:"
            --reject-output "error:")
set_tests_properties(
    BackFlow_Optimization_SingleSampleOptOutputRestart
    PROPERTIES ENVIRONMENT
               "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
add_test(
    NAME BackFlow_Optimization_SingleSampleOptOutputRestart_mpi
    COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex
            --check-opt-output-restart
            --opt-output-samples 1
            --reject-output "Error:"
            --reject-output "error:")
set_tests_properties(
    BackFlow_Optimization_SingleSampleOptOutputRestart_mpi
    PROPERTIES ENVIRONMENT
               "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS=2;OMP_NUM_THREADS=1")
add_test(
    NAME Optimization_SingleSampleOptOutputRestart_NoBackFlow
    COMMAND ${PYTHON_EXECUTABLE} runtest_bf.py BackFlow_Optimization_Complex
            --check-opt-output-restart
            --opt-output-samples 1
            --opt-output-no-backflow
            --reject-output "Error:"
            --reject-output "error:")
set_tests_properties(
    Optimization_SingleSampleOptOutputRestart_NoBackFlow
    PROPERTIES ENVIRONMENT
               "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
add_python_vmc_test_bf_nonidentity_ncond(BackFlow_NonIdentity_HighFilling_Complex BackFlow_Identity_Complex 6 1)
add_python_vmc_test_bf_nonidentity_ncond(BackFlow_NonIdentity_HighFilling_Real BackFlow_Identity_Real 6 1)
add_python_vmc_test_bf_nonidentity_ncond_mpi(BackFlow_NonIdentity_HighFilling_Complex_mpi BackFlow_Identity_Complex 6)
add_python_vmc_test_bf_nonidentity_ncond_mpi(BackFlow_NonIdentity_HighFilling_Real_mpi BackFlow_Identity_Real 6)
add_python_vmc_test_invalid_expert(DoublonOnly_InvalidRBM "not compatible with RBM")
add_python_vmc_test_invalid_expert(BackFlow_InvalidSpinProjection "NSPGaussLeg==1")
add_python_vmc_test_invalid_expert(TJChainL4_Ncond2_J_path4_InvalidRBM "does not support RBM")
add_python_vmc_test_invalid_expert(TJChainL4_Ncond2_J_path5_InvalidRBM "does not support RBM")
add_python_vmc_test_invalid_expert(TJChainL4_Ncond4_J_path4_InvalidFullFilling "requires 2*Ne < Nsite")
# These inputs made makeInitialSample loop forever; TIMEOUT keeps a regression from stalling ctest.
add_python_vmc_test_invalid_expert_with_updates(
    Ncond_InvalidPureSpin HeisenbergChain_SpinJastrow
    "Ncond (in modpara.def) must be 0 when every site is a localized spin"
    Ncond=4)
add_python_vmc_test_invalid_expert_with_updates(
    Ncond_InvalidOverFilling HubbardChain_SpinJastrow
    "must not exceed 2*(Nsite-NLocalSpin) (= 12)"
    Ncond=14)
set_tests_properties(Ncond_InvalidPureSpin Ncond_InvalidOverFilling
    PROPERTIES TIMEOUT 60)
# Kondo chain above half filling: vmc.out did not end with some of the seeds.
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_initial_sample.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
foreach(initial_sample_variant real cmp fsz)
    add_test(NAME InitialSample_AboveHalfFilling_${initial_sample_variant}
        COMMAND ${PYTHON_EXECUTABLE} runtest_initial_sample.py
                ${initial_sample_variant})
    set_tests_properties(InitialSample_AboveHalfFilling_${initial_sample_variant}
        PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1"
        TIMEOUT 300)
endforeach()
add_python_projection_parser_test(ProjectionParserContract serial)
if(MPI_FOUND)
    add_python_projection_parser_test(ProjectionParserContract_mpi mpi)
    set_tests_properties(ProjectionParserContract_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        PROCESSORS 2)
endif()
add_test(NAME NSplitSize_Zero_Invalid
         COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py HubbardChain_SpinJastrow
                 "NSplitSize (= 0) must be a positive integer" NSplitSize=0 NStore=0)
set_tests_properties(NSplitSize_Zero_Invalid PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME NSplitSize_Negative_Invalid
         COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py HubbardChain_SpinJastrow
                 "NSplitSize (= -1) must be a positive integer" NSplitSize=-1 NStore=0)
set_tests_properties(NSplitSize_Negative_Invalid PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME NSplitSize_NStore_Compare_mpi
         COMMAND ${PYTHON_EXECUTABLE} runtest_nstore_nsplit.py HubbardChain_SpinJastrow)
set_tests_properties(NSplitSize_NStore_Compare_mpi PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS_REF=2;MVMC_MPI_PROCS_SPLIT=4;OMP_NUM_THREADS=1")
add_test(NAME NSplitSize_NStore_fsz_Compare_mpi
         COMMAND ${PYTHON_EXECUTABLE} runtest_nstore_nsplit.py HubbardChain_fsz_SpinJastrow)
set_tests_properties(NSplitSize_NStore_fsz_Compare_mpi PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;MVMC_MPI_PROCS_REF=2;MVMC_MPI_PROCS_SPLIT=4;OMP_NUM_THREADS=1")
# These tests launch MPI through the REF/SPLIT variables, not MVMC_MPI_PROCS.
set_tests_properties(NSplitSize_NStore_Compare_mpi NSplitSize_NStore_fsz_Compare_mpi
    PROPERTIES LABELS requires_mpi)

# Input acceptance conditions (Julia-mVMC #56 / #57 / #95 comment).
# Serial and 2-rank variants of each rejection: the checks read broadcast
# scalars or run inside the rank-0 block, so every rank must terminate.
function(add_input_acceptance_invalid test_name model expected_error)
    add_python_vmc_test_invalid_expert_with_updates(
        ${test_name} ${model} "${expected_error}" ${ARGN})
    add_python_vmc_test_invalid_expert_with_updates(
        ${test_name}_mpi ${model} "${expected_error}" ${ARGN})
    set_tests_properties(${test_name}_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2"
        LABELS requires_mpi)
endfunction(add_input_acceptance_invalid)

add_test(NAME Regression_Nonfinite_Comparison
    COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_regression_nonfinite.py)

add_input_acceptance_invalid(Sampling_ZeroSamples HubbardChain_SpinJastrow
    "NVMCSample must be a positive integer" NVMCCalMode=1 NVMCSample=0)
add_input_acceptance_invalid(Sampling_ZeroInterval HubbardChain_SpinJastrow
    "NVMCInterval must be a positive integer" NVMCCalMode=1 NVMCInterval=0)
add_input_acceptance_invalid(Sampling_NegativeSamples HubbardChain_SpinJastrow
    "NVMCSample must be a positive integer" NVMCCalMode=0 NVMCSample=-1)
add_input_acceptance_invalid(Sampling_NegativeInterval HubbardChain_SpinJastrow
    "NVMCInterval must be a positive integer" NVMCCalMode=0 NVMCInterval=-1)
add_python_vmc_test_invalid_expert_with_updates(Sampling_OverflowSamples HubbardChain_SpinJastrow
    "NVMCSample must be a positive integer" NVMCSample=2147483648)
add_python_vmc_test_invalid_expert_with_updates(Sampling_FractionalInterval HubbardChain_SpinJastrow
    "NVMCInterval must be a positive integer" NVMCInterval=1.5)

# #56: only NSRCG=0/1/2 are defined; other values selected SR-CG without the
# stored-O buffer (NStore=0) and wrote through a null pointer.
add_input_acceptance_invalid(NSRCG_Invalid_Three HubbardChain_SpinJastrow
    "NSRCG (= 3) must be 0 (direct SR), 1 (SR-CG), or 2" NSRCG=3 NStore=0)
add_input_acceptance_invalid(NSRCG_Invalid_Negative HubbardChain_SpinJastrow
    "NSRCG (= -1) must be 0 (direct SR), 1 (SR-CG), or 2" NSRCG=-1 NStore=0)
# Accepted neighbours: NStore=0/1 give identical SR-CG results for NSRCG=1 and 2.
add_test(NAME NSRCG_NStore_Compare
         COMMAND ${PYTHON_EXECUTABLE} runtest_nsrcg_nstore.py HubbardChain_SpinJastrow)
set_tests_properties(NSRCG_NStore_Compare PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
add_test(NAME NSRCG_NStore_Compare_mpi
         COMMAND ${PYTHON_EXECUTABLE} runtest_nsrcg_nstore.py HubbardChain_SpinJastrow)
set_tests_properties(NSRCG_NStore_Compare_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2"
    LABELS requires_mpi)

# #57: canonical Ne<=0 reached SKTRF with LDA=0 and gen_rand32()%Ne.
add_input_acceptance_invalid(Ne_Zero_Ncond_Invalid HubbardChain_SpinJastrow
    "Ne (= 0) must be positive when NGrandCanonical=0" Ncond=0)
add_input_acceptance_invalid(Ne_Zero_Nelectron_Invalid HubbardChain_SpinJastrow
    "Ne (= 0) must be positive when NGrandCanonical=0" Ncond=-1 Ne=0)
add_input_acceptance_invalid(Ne_Negative_Nelectron_Invalid HubbardChain_SpinJastrow
    "Ne (= -1) must be positive when NGrandCanonical=0" Ncond=-1 Ne=-1)
add_input_acceptance_invalid(Ne_Negative_Ncond_Invalid HubbardChain_SpinJastrow
    "NCond must be nonnegative" Ncond=-2)
# Accepted neighbours: the smallest canonical filling, and the grand-canonical
# sector where Ncond does not fix the particle number.
add_python_vmc_test_invalid_expert_with_updates(Ne_Positive_Ncond2_Valid
    HubbardChain_SpinJastrow "Finish calculation." allow_success
    Ncond=2 NSROptItrStep=2 NSROptItrSmp=1 NVMCWarmUp=1 NVMCSample=10 NSPGaussLeg=1)
add_python_vmc_test_invalid_expert_with_updates(GC_Ncond_Zero_Accepted
    gc_invalid/base "NCond is ignored when NGrandCanonical=1" allow_success Ncond=0)
add_python_vmc_test_invalid_expert_with_updates(GC_Ncond_Zero_Accepted_mpi
    gc_invalid/base "NCond is ignored when NGrandCanonical=1" allow_success Ncond=0)
set_tests_properties(GC_Ncond_Zero_Accepted_mpi PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2"
    LABELS requires_mpi)

# #95 comment: SR-CG with nSmat==0 (every parameter fixed by OptFlag, or removed
# by the diagonal cut) ran CG with max_iter=0, aborted with a misleading
# "did not converge" message, and printed a meaningless r[0] in SRinfo.
function(add_srcg_no_active_test test_name mode)
    add_test(NAME ${test_name}
             COMMAND ${PYTHON_EXECUTABLE} runtest_srcg_no_active.py ${mode})
    set_tests_properties(${test_name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
    add_test(NAME ${test_name}_mpi
             COMMAND ${PYTHON_EXECUTABLE} runtest_srcg_no_active.py ${mode})
    set_tests_properties(${test_name}_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2"
        LABELS requires_mpi)
endfunction(add_srcg_no_active_test)
add_srcg_no_active_test(SRCG_NoActiveParameter_OptFlag optflag)
add_srcg_no_active_test(SRCG_NoActiveParameter_OptFlag_DiagScale optflag_diagscale)
add_srcg_no_active_test(SRCG_NoActiveParameter_DiagCut diagcut)
if(MPI_FOUND)
    foreach(qp_mode real complex)
        foreach(qp_spin fixed fsz)
            set(qp_split_args)
            if(qp_mode STREQUAL "complex")
                list(APPEND qp_split_args --complex)
            endif()
            if(qp_spin STREQUAL "fsz")
                list(APPEND qp_split_args --fsz)
            endif()
            add_test(NAME QPSplit_${qp_mode}_${qp_spin}_mpi
                COMMAND ${PYTHON_EXECUTABLE} runtest_qp_split.py ${qp_split_args}
                    --mpiexec ${MPIEXEC_EXECUTABLE} --np-flag=${MPIEXEC_NUMPROC_FLAG})
            set_tests_properties(QPSplit_${qp_mode}_${qp_spin}_mpi PROPERTIES
                LABELS requires_mpi PROCESSORS 4 TIMEOUT 300
                ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;BLIS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
        endforeach()
    endforeach()
endif()
add_test(NAME NSplitSize_SRCG_Invalid
         COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py HubbardChain_SpinJastrow
                 "NSplitSize > 1 cannot be combined" NSplitSize=2 NStore=0 NSRCG=1)
set_tests_properties(NSplitSize_SRCG_Invalid PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME NSROptItrStep_Zero_Invalid
         COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py HubbardChain_SpinJastrow
                 "NSROptItrStep (= 0) must be a positive integer" NSROptItrStep=0 NSROptItrSmp=1)
set_tests_properties(NSROptItrStep_Zero_Invalid PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME NSROptItrSmp_Zero_Invalid
         COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py HubbardChain_SpinJastrow
                 "NSROptItrSmp (= 0) must satisfy" NSROptItrStep=2 NSROptItrSmp=0)
set_tests_properties(NSROptItrSmp_Zero_Invalid PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_test(NAME NSROptItrSmp_TooLarge_Invalid
         COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py HubbardChain_SpinJastrow
                 "NSROptItrSmp (= 3) must satisfy" NSROptItrStep=2 NSROptItrSmp=3)
set_tests_properties(NSROptItrSmp_TooLarge_Invalid PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
add_python_vmc_test_nbodyg(NBodyG_Compare)
add_python_vmc_test_nbodyg_mpi(NBodyG_Compare_mpi NBodyG_Compare)
add_python_vmc_test_nbodyg(NBodyG_fsz_Compare)
add_python_vmc_test_nbodyg(NBodyG_fsz_AP_Compare)
add_python_vmc_test_nbodyg(NBodyG_ZeroTerms)
add_python_nbodyg_exact_oracle(NBodyG_Complex_N3_Oracle)
add_python_nbodyg_exact_oracle(NBodyG_fsz_N3_Oracle)
add_python_nbodyg_generated_check(NBodyG_Projector_N3_MultiTerm 2)
add_python_nbodyg_generated_check(NBodyG_MultiBin 1)
add_python_nbodyg_generated_check(BackFlow_NBodyG_NonIdentity_N3_Output 1)
add_python_nbodyg_generated_check(BackFlow_FSZ_NBodyG_SpinChanging_N3_Output 1)
add_python_nbodyg_generated_check(BackFlow_FSZ_NBodyG_Mixed_N4_Output 1)
add_python_nbodyg_config_oracle(BackFlow_NBodyG_NonIdentity_N3_ConfigOracle)
add_python_nbodyg_config_oracle(BackFlow_NBodyG_EffectiveN2_IndependentExactOracle)
add_python_nbodyg_config_oracle(BackFlow_NBodyG_NonIdentity_N4_ConfigOracle)
add_python_nbodyg_config_oracle(BackFlow_FSZ_NBodyG_SpinChanging_N3_ConfigOracle)
add_python_nbodyg_config_oracle(BackFlow_FSZ_NBodyG_EffectiveN2_IndependentExactOracle)
add_python_nbodyg_config_oracle(BackFlow_FSZ_NBodyG_SpinChanging_N4_ConfigOracle)
add_python_nbodyg_config_oracle(BackFlow_FSZ_NBodyG_SpinChanging_N5_ConfigOracle)
add_python_nbodyg_config_oracle(BackFlow_FSZ_NBody_MultiQP_ConfigOracle)
add_python_nbodyg_config_oracle_omp(BackFlow_NBodyG_NonIdentity_N3_ConfigOracle_omp BackFlow_NBodyG_NonIdentity_N3_ConfigOracle)
add_python_nbodyg_config_oracle_omp(BackFlow_FSZ_NBodyG_SpinChanging_N3_ConfigOracle_omp BackFlow_FSZ_NBodyG_SpinChanging_N3_ConfigOracle)
add_python_nbodyg_config_oracle_mpi(BackFlow_NBodyG_NonIdentity_N3_ConfigOracle_mpi BackFlow_NBodyG_NonIdentity_N3_ConfigOracle)
add_python_nbodyg_config_oracle_mpi(BackFlow_FSZ_NBodyG_SpinChanging_N3_ConfigOracle_mpi BackFlow_FSZ_NBodyG_SpinChanging_N3_ConfigOracle)
add_python_vmc_test_invalid_expert(NBodyG_InvalidNegativeCount "NNBodyG")
add_python_vmc_test_invalid_expert(NBodyG_InvalidZeroOrder "term order")
add_python_vmc_test_invalid_expert(NBodyG_InvalidFieldCount "malformed NBodyG term")
add_python_vmc_test_invalid_expert(NBodyG_InvalidExtraToken "extra token")
add_python_vmc_test_invalid_expert(NBodyG_InvalidSite "site index")
add_python_vmc_test_invalid_expert(NBodyG_InvalidSpin "spin index")
add_python_vmc_test_invalid_expert(NBodyG_InvalidSpinChangeNonFsz "spin-changing")
add_python_nbodyg_invalid(NBodyG_InvalidBackFlow "BackFlow NBodyG requires complex variational parameters")
add_python_nbodyg_invalid_mpi(NBodyG_InvalidBackFlow_mpi "BackFlow NBodyG requires complex variational parameters")
add_python_nbodyg_invalid(NBodyG_InvalidBackFlowLanczos "BackFlow NBodyG is not supported with Lanczos mode")
add_python_nbodyg_invalid(NBodyG_InvalidBackFlowSpinChangeNonFSZ "spin-changing NBodyG factor requires orbital-general mode")
add_python_nbodyg_invalid(NBodyG_InvalidBackFlowFszSpinChangeFixedSz "BackFlow FSZ spin-changing NBodyG factors require TwoSz==-1")
add_python_nbodyinterall_exact_oracle(NBodyInterAll_N1_TransferLike)
add_python_nbodyinterall_exact_oracle(NBodyInterAll_N2_InterAllLike)
add_python_nbodyinterall_exact_oracle(NBodyInterAll_N3_Oracle)
add_python_nbodyinterall_exact_oracle(NBodyInterAll_fsz_N3_Oracle)
add_python_nbodyinterall_exact_oracle(NBodyInterAll_ZeroTerms)
add_python_nbodyinterall_generated_check(NBodyInterAll_Projector_N3_MultiTerm 2)
add_python_nbodyinterall_generated_check(BackFlow_NBodyInterAll_NonIdentity_N1_Energy 1)
add_python_nbodyinterall_generated_check(BackFlow_NBodyInterAll_NonIdentity_N2_Energy 1)
add_python_nbodyinterall_generated_check(BackFlow_NBodyInterAll_NonIdentity_Mixed_Energy 1)
add_python_nbodyinterall_generated_check(BackFlow_InterAll_vs_NBodyInterAll_NonIdentity_Energy 1)
add_python_nbodyinterall_generated_check_omp(BackFlow_InterAll_vs_NBodyInterAll_NonIdentity_Energy_omp BackFlow_InterAll_vs_NBodyInterAll_NonIdentity_Energy 4)
set_tests_properties(
    BackFlow_InterAll_vs_NBodyInterAll_NonIdentity_Energy
    BackFlow_InterAll_vs_NBodyInterAll_NonIdentity_Energy_omp
    PROPERTIES RESOURCE_LOCK "bf_interall_cross_workdir")
add_python_nbodyinterall_generated_check(BackFlow_NBody_ZeroTerms_NonFSZ 1)
add_python_nbodyinterall_generated_check(BackFlow_FSZ_NBodyInterAll_SpinChanging_Mixed_Energy 1)
add_python_nbodyinterall_generated_check(BackFlow_FSZ_NBody_ZeroTerms 1)
add_python_nbodyinterall_config_oracle(BackFlow_NBodyInterAll_NonIdentity_Mixed_ConfigOracle)
add_python_nbodyinterall_config_oracle(BackFlow_FSZ_NBodyInterAll_Mixed_ConfigOracle)
add_python_nbodyinterall_config_oracle_omp(BackFlow_NBodyInterAll_NonIdentity_Mixed_ConfigOracle_omp BackFlow_NBodyInterAll_NonIdentity_Mixed_ConfigOracle)
add_python_nbodyinterall_config_oracle_omp(BackFlow_FSZ_NBodyInterAll_Mixed_ConfigOracle_omp BackFlow_FSZ_NBodyInterAll_Mixed_ConfigOracle)
add_python_nbodyinterall_config_oracle_mpi(BackFlow_NBodyInterAll_NonIdentity_Mixed_ConfigOracle_mpi BackFlow_NBodyInterAll_NonIdentity_Mixed_ConfigOracle)
add_python_nbodyinterall_config_oracle_mpi(BackFlow_FSZ_NBodyInterAll_Mixed_ConfigOracle_mpi BackFlow_FSZ_NBodyInterAll_Mixed_ConfigOracle)
add_python_nbodyinterall_mpi(NBodyInterAll_N3_Oracle_mpi NBodyInterAll_N3_Oracle)
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidNegativeCount "NNBodyInterAll")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidZeroOrder "term order")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidFieldCount "invalid NBodyInterAll coefficient")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidExtraToken "extra token")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidSite "site index")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidSpin "spin index")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidCoeff "invalid NBodyInterAll coefficient")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidSpinChangeNonFsz "spin-changing")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidRealPath "requires complex variational parameters")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidBackFlow "BackFlow NBodyInterAll is not supported with Lanczos mode")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidBackFlowReal "BackFlow NBodyInterAll requires complex variational parameters")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidBackFlowSpinChangeNonFSZ "spin-changing NBodyInterAll factor requires orbital-general mode")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidBackFlowFszSpinChangeFixedSz "BackFlow FSZ spin-changing NBodyInterAll factors require TwoSz==-1")
add_python_nbodyinterall_invalid(NBodyInterAll_InvalidLanczos "not implemented for Lanczos mode")
add_test(NAME SpinJastrow_InvalidInIndex
         COMMAND ${PYTHON_EXECUTABLE} runtest_invalid_expert.py SpinJastrow_InvalidInIndex "duplicated index")
set_tests_properties(SpinJastrow_InvalidInIndex PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")

foreach(model ${python_test_uhf_model})
    add_python_uhf_test(${model})
endforeach(model)

add_test(NAME UHF_InterAll COMMAND ${PYTHON_EXECUTABLE} test_UHF_InterAll.py)
set_tests_properties(UHF_InterAll PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/test_UHF_input_validation.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
add_test(NAME UHF_InputValidation COMMAND ${PYTHON_EXECUTABLE} test_UHF_input_validation.py)
set_tests_properties(UHF_InputValidation PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python")

add_subdirectory(data)

add_test(NAME PowerLanczosP4FV3ConfirmatoryEvidence_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p4f_v3_confirmatory_evidence.py)

add_test(NAME PowerLanczosP4FV3ResultValidator_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p4f_v3_result_validator.py)

add_test(NAME PowerLanczosP4FEvidenceComparator_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p4f_evidence_comparator.py)

add_test(NAME PowerLanczosP4FV3SecondaryPreparer_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p4f_v3_secondary_preparer.py)

add_test(NAME PowerLanczosP4FV3SecondaryClosure_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p4f_v3_secondary_closure.py)

add_test(NAME PowerLanczosP4FBlockStabilityAnalysis_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p4f_block_stability_analysis.py)

add_test(NAME PowerLanczosP4FV4ConfirmatoryEvidence_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p4f_v4_confirmatory_evidence.py)

add_test(NAME PowerLanczosP4FV4ResultValidator_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p4f_v4_result_validator.py)

add_test(NAME PowerLanczosP4FV4SecondaryPreparer_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p4f_v4_secondary_preparer.py)

add_test(NAME PowerLanczosP4FV4SecondaryClosure_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p4f_v4_secondary_closure.py)

add_test(NAME PowerLanczosGateClassification_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_gate_classification.py)

add_test(NAME PowerLanczosP5BSensitivity_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p5b_sensitivity.py)

add_test(NAME PowerLanczosP5CDirect_Unit
         COMMAND ${PYTHON_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/runtest_power_lanczos_p5c_direct.py
                 $<TARGET_FILE:krylov_final_state_chain_driver>
                 ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p5c_direct_policy.json
                 ${CMAKE_CURRENT_SOURCE_DIR}/data/power_lanczos_p5b_sensitivity_policy.json)
set_tests_properties(PowerLanczosP5CDirect_Unit PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")

# A short real-solver check keeps logging observational and bounded.
add_test(NAME Sampler_Component_Repair_Smoke
    COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_sampler_repair.py
    $<TARGET_FILE:vmc.out> $<TARGET_FILE:vmcdry.out>
    ${CMAKE_CURRENT_SOURCE_DIR}/data/HubbardChainLanczos
    ${CMAKE_BINARY_DIR}/test/sampler_repair_smoke)
set_tests_properties(Sampler_Component_Repair_Smoke PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
if(MPI_FOUND)
    add_test(NAME Sampler_Component_Repair_Smoke_mpi
        COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_sampler_repair.py
        $<TARGET_FILE:vmc.out> $<TARGET_FILE:vmcdry.out>
        ${CMAKE_CURRENT_SOURCE_DIR}/data/HubbardChainLanczos
        ${CMAKE_BINARY_DIR}/test/sampler_repair_smoke_mpi
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2)
    set_tests_properties(Sampler_Component_Repair_Smoke_mpi PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 2)
endif()

add_test(NAME Expert_Definition_Counts
    COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_definition_counts.py $<TARGET_FILE:vmc.out>)
set_tests_properties(Expert_Definition_Counts PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
if(MPI_FOUND)
    add_test(NAME Expert_Definition_Counts_mpi
        COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_definition_counts.py $<TARGET_FILE:vmc.out>
                ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2)
    set_tests_properties(Expert_Definition_Counts_mpi PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 2 LABELS requires_mpi)
endif()

add_test(NAME Real_Correlation_Input
    COMMAND ${PYTHON_EXECUTABLE} runtest_real_correlation_input.py $<TARGET_FILE:vmc.out>)
set_tests_properties(Real_Correlation_Input PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
if(MPI_FOUND)
    add_test(NAME Real_Correlation_Input_mpi
        COMMAND ${PYTHON_EXECUTABLE} runtest_real_correlation_input.py $<TARGET_FILE:vmc.out>
                ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2)
    set_tests_properties(Real_Correlation_Input_mpi PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 2 LABELS requires_mpi)
endif()

# Binary parameter output must contain every real and imaginary component.
add_test(NAME Varbin_Output
    COMMAND ${PYTHON_EXECUTABLE} runtest_varbin.py $<TARGET_FILE:vmc.out>)
set_tests_properties(Varbin_Output PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300)
if(MPI_FOUND)
    add_test(NAME Varbin_Output_mpi
        COMMAND ${PYTHON_EXECUTABLE} runtest_varbin.py $<TARGET_FILE:vmc.out>)
    set_tests_properties(Varbin_Output_mpi PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        PROCESSORS 2 TIMEOUT 300)
endif()

add_test(NAME TextRestart_Records COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_restart_records.py
         $<TARGET_FILE:vmc.out>)
if(MPI_FOUND AND MPIEXEC_EXECUTABLE)
  add_test(NAME TextRestart_Records_mpi COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/runtest_restart_records.py
           $<TARGET_FILE:vmc.out> ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2)
  set_tests_properties(TextRestart_Records_mpi PROPERTIES PROCESSORS 2)
endif()

# MultiDef rejects invalid initialization collectively and preserves each group.
add_test(NAME MultiDef_Initialization
    COMMAND ${PYTHON_EXECUTABLE} runtest_multidef.py $<TARGET_FILE:vmc.out>)
set_tests_properties(MultiDef_Initialization PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300)
if(MPI_FOUND)
    foreach(multidef_ranks 1 2 4)
        add_test(NAME MultiDef_Initialization_${multidef_ranks}_mpi
            COMMAND ${PYTHON_EXECUTABLE} runtest_multidef.py $<TARGET_FILE:vmc.out>
                    --mpi --ranks ${multidef_ranks})
        set_tests_properties(MultiDef_Initialization_${multidef_ranks}_mpi PROPERTIES
            ENVIRONMENT "OMP_NUM_THREADS=1;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
            PROCESSORS ${multidef_ranks} LABELS requires_mpi TIMEOUT 600)
    endforeach()
endif()

# "vmc.out -v" and "vmcdry.out -v"
add_test(NAME Version_Option
    COMMAND ${PYTHON_EXECUTABLE} runtest_version.py
            ${CMAKE_SOURCE_DIR} ${CMAKE_BINARY_DIR})
set_tests_properties(Version_Option PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1")
if(MPI_FOUND)
    add_test(NAME Version_Option_mpi
        COMMAND ${PYTHON_EXECUTABLE} runtest_version.py
                ${CMAKE_SOURCE_DIR} ${CMAKE_BINARY_DIR})
    set_tests_properties(Version_Option_mpi PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPI_PROCS=2;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        PROCESSORS 2)
endif()
add_test(NAME Version_GitHash
    COMMAND ${PYTHON_EXECUTABLE} runtest_git_hash.py
            ${CMAKE_COMMAND} ${CMAKE_SOURCE_DIR}/cmake/git_hash.cmake)

# GC first-step stabilized Lanczos.
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/grandcanonical_lanczos_oracle.py
    ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_lanczos.py
    DESTINATION ${CMAKE_BINARY_DIR}/test/python)
function(add_gc_lanczos_test name)
    add_test(NAME ${name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_gc_lanczos.py ${ARGN})
    set_tests_properties(${name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1"
        TIMEOUT 600)
endfunction()
# The C fixture header is regenerated from the frozen JSON and compared.
add_test(NAME GCLanczos_Task5_Fixture
    COMMAND ${PYTHON_EXECUTABLE} -I
            ${CMAKE_CURRENT_SOURCE_DIR}/generate_gc_lanczos_task5_fixture.py
            --check ${CMAKE_SOURCE_DIR}/test/gc_lanczos_task5_fixture.h)
add_gc_lanczos_test(GCLanczos_Oracle oracle
    --probe $<TARGET_FILE:gc_krylov_probe>
    --workdir work/GCLanczos_Oracle)
add_gc_lanczos_test(GCLanczos_Proposal_Oracle proposal
    --unit $<TARGET_FILE:gc_krylov_proposal_unit>
    --workdir work/GCLanczos_Proposal_Oracle)
# Expert input -> vmc.out -> xxx_pl_out (11 columns); the matrices of input
# mutations, fixed-seed statistics and faults are looped inside the runner.
add_gc_lanczos_test(GCLanczos_Input input --vmc $<TARGET_FILE:vmc.out>
    --workdir work/GCLanczos_Input)
add_gc_lanczos_test(GCLanczos_Production production
    --vmc $<TARGET_FILE:vmc.out> --workdir work/GCLanczos_Production)
add_gc_lanczos_test(GCLanczos_SpinSector spin-sector
    --vmc $<TARGET_FILE:vmc.out> --workdir work/GCLanczos_SpinSector)
if(MPI_FOUND)
    foreach(np 2 3)
        add_gc_lanczos_test(GCLanczos_SpinSector_np${np}_mpi spin-sector --np ${np}
            --vmc $<TARGET_FILE:vmc.out>
            --workdir work/GCLanczos_SpinSector_np${np})
        set_tests_properties(GCLanczos_SpinSector_np${np}_mpi PROPERTIES
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
            PROCESSORS ${np})
    endforeach()
endif()
if(TARGET mvmc_gc_refinement)
    set(gc_entry_refinement on)
else()
    set(gc_entry_refinement off)
endif()
add_gc_lanczos_test(GCLanczos_FiniteSpinEntry finite-spin-entry
    --refinement ${gc_entry_refinement}
    --vmc $<TARGET_FILE:vmc.out> --workdir work/GCLanczos_FiniteSpinEntry)
add_test(NAME GCLanczos_FiniteSpinEntry_Contract
    COMMAND ${PYTHON_EXECUTABLE} -B
        ${CMAKE_CURRENT_SOURCE_DIR}/test_gc_lanczos_entry_contract.py)
if(MPI_FOUND)
    foreach(np 2 3)
        add_gc_lanczos_test(GCLanczos_FiniteSpinEntry_np${np}_mpi
            finite-spin-entry --refinement ${gc_entry_refinement} --np ${np} --vmc $<TARGET_FILE:vmc.out>
            --workdir work/GCLanczos_FiniteSpinEntry_np${np})
        set_tests_properties(GCLanczos_FiniteSpinEntry_np${np}_mpi PROPERTIES
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
            PROCESSORS ${np})
    endforeach()
endif()
add_gc_lanczos_test(GCLanczos_Number number --vmc $<TARGET_FILE:vmc.out>
    --workdir work/GCLanczos_Number)
# Full finite-S acceptance. Keep the independent physical oracle available
# without the refinement backend; successful final chains require it here.
function(add_gc_finite_lanczos_test name mode)
    add_test(NAME ${name}
        COMMAND ${PYTHON_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/runtest_gc_lanczos_finite_spin.py
            --mode ${mode} --unique-run --workdir work/${name} ${ARGN})
    set_tests_properties(${name} PROPERTIES TIMEOUT 600
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}")
endfunction()
add_gc_finite_lanczos_test(GCLanczos_FiniteSpin_Oracle oracle
    --probe $<TARGET_FILE:gc_krylov_probe>)
add_gc_finite_lanczos_test(GCLanczos_FiniteSpin_Convergence convergence)
if(TARGET mvmc_gc_refinement)
    add_gc_finite_lanczos_test(GCLanczos_FiniteSpin_Contract contract
        --vmc $<TARGET_FILE:vmc.out>)
    add_gc_finite_lanczos_test(GCLanczos_FiniteSpin_Replay replay
        --vmc $<TARGET_FILE:vmc.out>)
    add_gc_finite_lanczos_test(GCLanczos_FiniteSpin_Initial initial
        --vmc $<TARGET_FILE:vmc.out>)
    add_gc_finite_lanczos_test(GCLanczos_FiniteSpin_Sample sample
        --vmc $<TARGET_FILE:vmc.out>
        --sample ${CMAKE_SOURCE_DIR}/samples/GrandCanonical/FiniteSpin/FirstLanczos)
    add_gc_finite_lanczos_test(GCLanczos_FiniteSpin_Fault fault --no-mpi
        --vmc $<TARGET_FILE:vmc.out>)
    add_gc_finite_lanczos_test(GCLanczos_FiniteSpin_Refined refined --no-mpi
        --vmc $<TARGET_FILE:vmc.out>)
    if(MPI_FOUND)
        add_gc_finite_lanczos_test(GCLanczos_FiniteSpin_Refined_mpi refined
            --vmc $<TARGET_FILE:vmc.out>)
        add_gc_finite_lanczos_test(GCLanczos_FiniteSpin_Layouts_mpi mpi
            --vmc $<TARGET_FILE:vmc.out>)
        add_gc_finite_lanczos_test(GCLanczos_FiniteSpin_Fault_mpi fault
            --vmc $<TARGET_FILE:vmc.out>)
        set_tests_properties(GCLanczos_FiniteSpin_Layouts_mpi GCLanczos_FiniteSpin_Fault_mpi
            GCLanczos_FiniteSpin_Refined_mpi
            PROPERTIES PROCESSORS 4 LABELS requires_mpi)
    endif()
    foreach(case general triplet maximal multi pbc_k1 apbc_k1)
        add_gc_finite_lanczos_test(GCLanczos_FiniteSpin_Statistics_${case}
            confirm --case ${case} --vmc $<TARGET_FILE:vmc.out>)
        # Keep the registered seeds/sample counts/alpha. These single-threaded
        # checks get a separate CI step and do not compete with other CTests.
        set_tests_properties(GCLanczos_FiniteSpin_Statistics_${case} PROPERTIES
            LABELS "long;gc_finite_spin_statistics" RUN_SERIAL TRUE TIMEOUT 1800)
    endforeach()
endif()
add_gc_lanczos_test(GCLanczos_Failure failure --vmc $<TARGET_FILE:vmc.out>
    --workdir work/GCLanczos_Failure)
add_gc_lanczos_test(GCLanczos_Sample sample --vmc $<TARGET_FILE:vmc.out>
    --sample ${CMAKE_SOURCE_DIR}/samples/GrandCanonical/FirstLanczos
    --workdir work/GCLanczos_Sample)
if(MPI_FOUND)
    foreach(case Input:input:2 Failure:failure:2 Number:number:2 Number:number:3 Production:mpi:2
                 Production:mpi:3)
        string(REPLACE ":" ";" fields ${case})
        list(GET fields 0 label)
        list(GET fields 1 mode)
        list(GET fields 2 np)
        add_gc_lanczos_test(GCLanczos_${label}_np${np}_mpi ${mode} --np ${np}
            --vmc $<TARGET_FILE:vmc.out>
            --workdir work/GCLanczos_${label}_np${np})
        set_tests_properties(GCLanczos_${label}_np${np}_mpi PROPERTIES
            ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
            PROCESSORS ${np})
    endforeach()
endif()

# Several legacy Python tests launch MPI through MVMC_MPI_PROCS instead of
# being registered inside if(MPI_FOUND). A serial vmc.out cannot supply their
# rank-specific output or collective behavior, even if mpirun is installed.
if(NOT MPI_FOUND)
    get_property(mvmc_python_tests DIRECTORY PROPERTY TESTS)
    foreach(mvmc_test IN LISTS mvmc_python_tests)
        get_test_property(${mvmc_test} ENVIRONMENT mvmc_test_environment)
        get_test_property(${mvmc_test} LABELS mvmc_test_labels)
        if("${mvmc_test_environment}" MATCHES
           "(^|;)MVMC_MPI_PROCS=([2-9]|[1-9][0-9]+)(;|$)" OR
           ";${mvmc_test_labels};" MATCHES ";requires_mpi;")
            set_tests_properties(${mvmc_test} PROPERTIES DISABLED TRUE)
        endif()
    endforeach()
endif()

# Holstein and SSH electron-phonon couplings. The tests include exact
# eigenstates, input checks and comparisons on individual samples.
# Statistical comparisons use a tolerance of 6 standard errors.
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/phonon_case.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/phonon_anharmonic.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/phonon_ssh.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/phonon_histogram.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/runtest_phonon.py DESTINATION ${CMAKE_BINARY_DIR}/test/python)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/phonon_reference DESTINATION ${CMAKE_BINARY_DIR}/test/python)

function(add_phonon_test name)
    add_test(NAME ${name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_phonon.py $<TARGET_FILE:vmc.out> ${ARGN} --zmax 6)
    set_tests_properties(${name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1"
        LABELS phonon TIMEOUT 1800)
endfunction(add_phonon_test)

function(add_phonon_mpi_test name ranks)
    add_test(NAME ${name}
        COMMAND ${PYTHON_EXECUTABLE} runtest_phonon.py $<TARGET_FILE:vmc.out> ${ARGN}
                --zmax 6 --mpi --ranks ${ranks})
    set_tests_properties(${name} PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/test/python;OMP_NUM_THREADS=1;MVMC_MPIEXEC=${MPIEXEC_EXECUTABLE};MVMC_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG};OMPI_MCA_rmaps_base_oversubscribe=1"
        PROCESSORS ${ranks} LABELS "phonon;requires_mpi" TIMEOUT 1800)
endfunction(add_phonon_mpi_test)

add_phonon_test(Phonon_Exact exact)
add_phonon_test(Phonon_Input input)
add_phonon_test(Phonon_SSH ssh
    --sample-dir ${CMAKE_SOURCE_DIR}/samples/ElectronPhonon/SSH)
add_phonon_test(Phonon_SSH_Input ssh --case input)
add_phonon_test(Phonon_Anharmonic anharmonic
    --sample-dir ${CMAKE_SOURCE_DIR}/samples/ElectronPhonon/DoubleWell)
add_phonon_test(Phonon_Anharmonic_Input anharmonic --case input)
add_phonon_test(Phonon_Histogram histogram
    --sample-dir ${CMAKE_SOURCE_DIR}/samples/ElectronPhonon/Displacement)
add_phonon_test(Phonon_Histogram_Input histogram --case input)
add_phonon_test(Phonon_Measure_case2a measure --case case2a --seed 45100001)
add_phonon_test(Phonon_Measure_case2b measure --case case2b --seed 45100002)
add_phonon_test(Phonon_Measure_Exchange measure --case case2a --expath 1 --seed 45100003)
add_phonon_test(Phonon_Measure_WideProposal measure --case case2a --sigma 4.0 --seed 45100004)
add_phonon_test(Phonon_Measure_ProposalWidth width --seed 45100006)
foreach(phonon_projection swap singlet both)
    add_phonon_test(Phonon_Measure_Projection_${phonon_projection}
        measure --case case2a --projection ${phonon_projection} --seed 45100005)
endforeach()
add_phonon_test(Phonon_SR_case2a sr --case case2a --seed 45200001)
add_phonon_test(Phonon_SR_case2b_NStore0 sr --case case2b --nstore 0 --seed 45200002)
add_phonon_test(Phonon_SR_Projection_swap sr --case case2a --projection swap --seed 45200003)
# Two up and two down electrons on four sites with Gutzwiller and Jastrow
# factors and the exchange update (phonon_reference/case4e).
add_phonon_test(Phonon_Measure_FourElectron measure --case case4e --expath 1 --seed 45100007)
add_phonon_test(Phonon_SR_FourElectron sr --case case4e --expath 1 --seed 45200004)
add_phonon_test(Phonon_SR_FourElectron_NStore0 sr --case case4e --expath 1 --nstore 0 --seed 45200005)
add_phonon_test(Phonon_SR_SingleParameter single --seed 45300001)
add_phonon_test(Phonon_Optimize_N2_SingleRecord optimize --case n2_nmax1 --srsmp 1 --seed 45400001)
add_phonon_test(Phonon_Optimize_N2_Hubbard optimize --case n2_U2_nmax2 --seed 45400002)
add_phonon_test(Phonon_Optimize_N4 optimize --case n4_w2_nmax3 --seed 45400003)
add_phonon_test(Phonon_OMP_Threads omp --seed 45600001)
set_tests_properties(Phonon_OMP_Threads PROPERTIES PROCESSORS 4)
# Binary parameter output (-b) and OutputDir; reweight; SR-CG against the
# direct solver and an optimization with SR-CG.
add_phonon_test(Phonon_IO io --seed 45700001)
add_phonon_test(Phonon_Reweight reweight --seed 45800001)
add_phonon_test(Phonon_SRCG srcg --seed 45900001)
add_phonon_test(Phonon_Optimize_N2_SRCG optimize --case n2_nmax1 --nsrcg 2 --seed 45400004)
# initial values of the phonon parameters from InPhononCoeff and InElePhProj
add_phonon_test(Phonon_InPara inpara --seed 46300001)
# warnings: nearly frozen sampling, SR update that loses most parameters
add_phonon_test(Phonon_Warning warning --seed 46400001)
# the sample input for users
add_phonon_test(Phonon_Sample sample
    --sample-dir ${CMAKE_SOURCE_DIR}/samples/ElectronPhonon/HolsteinChain)
if(MPI_FOUND)
    add_phonon_mpi_test(Phonon_Exact_2_mpi 2 exact)
    add_phonon_mpi_test(Phonon_Input_2_mpi 2 input)
    add_phonon_mpi_test(Phonon_SSH_Input_2_mpi 2 ssh --case input)
    add_phonon_mpi_test(Phonon_SSH_2_mpi 2 ssh)
    add_phonon_mpi_test(Phonon_SSH_Split_2_mpi 2 ssh --nsplit 2)
    add_phonon_mpi_test(Phonon_SSH_Split_4_mpi 4 ssh --nsplit 2)
    add_phonon_mpi_test(Phonon_Anharmonic_Input_2_mpi 2 anharmonic --case input)
    add_phonon_mpi_test(Phonon_Anharmonic_2_mpi 2 anharmonic)
    add_phonon_mpi_test(Phonon_Anharmonic_Split_2_mpi 2 anharmonic --nsplit 2)
    add_phonon_mpi_test(Phonon_Anharmonic_Split_4_mpi 4 anharmonic --nsplit 2)
    add_phonon_mpi_test(Phonon_Histogram_Input_2_mpi 2 histogram --case input)
    add_phonon_mpi_test(Phonon_Histogram_2_mpi 2 histogram)
    add_phonon_mpi_test(Phonon_Histogram_Split_2_mpi 2 histogram --nsplit 2)
    add_phonon_mpi_test(Phonon_Histogram_Split_4_mpi 4 histogram --nsplit 2)
    add_phonon_mpi_test(Phonon_Measure_case2a_2_mpi 2 measure --case case2a --seed 45500001)
    add_phonon_mpi_test(Phonon_SR_case2a_2_mpi 2 sr --case case2a --seed 45500002)
    add_phonon_mpi_test(Phonon_Optimize_N4_2_mpi 2 optimize --case n4_w05_nmax3 --seed 45500003)
    add_phonon_mpi_test(Phonon_Measure_FourElectron_2_mpi 2 measure --case case4e --expath 1 --seed 45500004)
    add_phonon_mpi_test(Phonon_SR_FourElectron_2_mpi 2 sr --case case4e --expath 1 --seed 45500005)
    add_phonon_mpi_test(Phonon_IO_2_mpi 2 io --seed 45700002)
    add_phonon_mpi_test(Phonon_Reweight_2_mpi 2 reweight --seed 45800002)
    add_phonon_mpi_test(Phonon_SRCG_2_mpi 2 srcg --seed 45900002)
    add_phonon_mpi_test(Phonon_InPara_2_mpi 2 inpara --seed 46300002)
    add_phonon_mpi_test(Phonon_Warning_2_mpi 2 warning --seed 46400002)
    # NSplitSize > 1: ranks that share one Markov chain. "split" compares with
    # the same chain on one rank; the others use two chains of two ranks.
    add_phonon_mpi_test(Phonon_Split_2_mpi 2 split --seed 46000001)
    add_phonon_mpi_test(Phonon_Split_3_mpi 3 split --seed 46000002)
    add_phonon_mpi_test(Phonon_Exact_Split_4_mpi 4 exact --nsplit 2)
    add_phonon_mpi_test(Phonon_Measure_Projection_both_Split_4_mpi 4
        measure --case case2a --projection both --nsplit 2 --seed 46100001)
    add_phonon_mpi_test(Phonon_SR_Projection_swap_Split_4_mpi 4
        sr --case case2a --projection swap --nsplit 2 --seed 46100002)
    add_phonon_mpi_test(Phonon_Measure_FourElectron_Split_2_mpi 2
        measure --case case4e --expath 1 --nsplit 2 --seed 46100004)
    # vmc.out -m with three groups: phonon measurement, plain optimization,
    # phonon optimization
    add_phonon_mpi_test(Phonon_MultiDef_3_mpi 3 multidef --seed 46200001)
endif()
