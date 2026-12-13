add_definitions(-D_mVMC)
# include guard
if(${CMAKE_PROJECT_NAME} STREQUAL "Project")
  message(FATAL_ERROR "cmake should be executed not for 'src' subdirectory, but for the top directory of mVMC.")
endif(${CMAKE_PROJECT_NAME} STREQUAL "Project")

include_directories(include)
include_directories(../common)
include_directories("${STDFACE_DIR}/src")

add_definitions(-DMEXP=19937)

set(SOURCES_vmcmain
        vmcmain.c gc_exact_sum.c absolute_pfaffian.c classic_pfaffian_matrix.c
        classic_pfaffian_state.c
        classic_pfaffian_collective.c
        classic_krylov_configuration.c classic_krylov_projection.c
        classic_krylov_amplitude.c classic_krylov_model.c
        bounded_krylov_engine.c bounded_krylov_collective.c
        krylov_fock_reference.c krylov_fock_proposal.c
        krylov_positive_guide.c krylov_positive_sampler.c
        krylov_matrix_measurement.c krylov_streaming_statistics.c
        krylov_gevp_solver.c krylov_final_state.c
        krylov_final_state_chain.c power_lanczos_classic_bridge.c
        gc_krylov_amplitude.c power_lanczos_gc_bridge.c gc_krylov_proposal.c
        power_lanczos_sampling.c power_lanczos_stabilized.c
        power_lanczos_independent.c
        power_lanczos_independent_driver.c
        physcal_lanczos.c physcal_lanczos2.c
        lanczos2_contract.c splitloop.c near_zero_guide.c
        phonon.c phonon_projection.c phonon_update.c phonon_calham.c
        phonon_calgrn.c
        version.c
 )

set(SOURCES_sfmt
        ../sfmt/SFMT.c   
 )

link_directories(${CMAKE_CURRENT_SOURCE_DIR}/../pfapack)

add_executable(vmcdry.out vmcdry.c version.c)
target_link_libraries(vmcdry.out StdFace_mvmc m)
add_executable(vmc.out ${SOURCES_vmcmain} ${SOURCES_sfmt})
mvmc_enable_gc_refinement(vmc.out)
target_compile_definitions(vmc.out PRIVATE
    MVMC_ENABLE_POWER_LANCZOS_BOUNDED_ENGINE
    MVMC_ENABLE_POWER_LANCZOS_P5_CORE)
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(vmc.out PRIVATE -fno-fast-math -ffp-contract=off)
endif()
if(Testing)
  # Keep fault injection, reference samplers, and audits out of production.
  target_sources(vmc.out PRIVATE classic_pfaffian_sampler.c
      classic_pfaffian_audit.c)
  target_compile_definitions(vmc.out PRIVATE MVMC_ENABLE_FAULT_INJECTION
      MVMC_ENABLE_PFAFFIAN_SAMPLER_REFERENCE
      MVMC_ENABLE_PFAFFIAN_STATE_AUDIT
      MVMC_ENABLE_ABSOLUTE_KRYLOV_REFERENCE)
endif(Testing)
# Hash of the commit, shown by "vmc.out -v". version_git.h is written when
# cmake is run and is checked again at every build.
set(MVMC_VERSION_GIT_H ${CMAKE_CURRENT_BINARY_DIR}/version_git.h)
set(MVMC_GIT_HASH_COMMAND
  ${CMAKE_COMMAND} -DSOURCE_DIR=${PROJECT_SOURCE_DIR} -DOUTPUT=${MVMC_VERSION_GIT_H}
  -P ${PROJECT_SOURCE_DIR}/cmake/git_hash.cmake)
execute_process(COMMAND ${MVMC_GIT_HASH_COMMAND})
add_custom_target(mvmc_git_hash
  COMMAND ${MVMC_GIT_HASH_COMMAND}
  BYPRODUCTS ${MVMC_VERSION_GIT_H}
  COMMENT "Checking the hash of the commit"
  VERBATIM)
add_dependencies(vmc.out mvmc_git_hash)
add_dependencies(vmcdry.out mvmc_git_hash)
include_directories(${CMAKE_CURRENT_BINARY_DIR})
set_source_files_properties(version.c PROPERTIES
  COMPILE_DEFINITIONS MVMC_HAVE_VERSION_GIT_H)

target_link_libraries(vmc.out StdFace_mvmc m)
target_link_libraries(vmc.out pfapack)
target_link_libraries(vmc.out ltl2inv)
if(PFAFFIAN_BLOCKED)
  target_link_libraries(vmc.out pfupdates)
endif(PFAFFIAN_BLOCKED)
if(Require_BLIS)
  target_link_libraries(vmc.out blis pthread)
endif(Require_BLIS)
target_link_libraries(vmc.out ${LAPACK_LIBRARIES} m)

if(USE_SCALAPACK)
  string(REGEX REPLACE "-L[ ]+" "-L" sc_libs "${SCALAPACK_LIBRARIES}")
  string(REGEX REPLACE "[ ]+" ";" sc_libs "${sc_libs}")
  foreach(sc_lib IN LISTS sc_libs)
    target_link_libraries(vmc.out ${sc_lib})
  endforeach(sc_lib)
  message(STATUS "SCALAPACK_LIBRARIES: ${SCALAPACK_LIBRARIES}")
endif(USE_SCALAPACK)

if(MPI_FOUND)
  target_link_libraries(vmc.out ${MPI_C_LIBRARIES})
endif(MPI_FOUND)
install(TARGETS vmcdry.out RUNTIME DESTINATION bin)
install(TARGETS vmc.out RUNTIME DESTINATION bin)
add_definitions(-D_mVMC)
