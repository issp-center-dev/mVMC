/*
mVMC - A numerical solver package for a wide range of quantum lattice models based on many-variable Variational Monte Carlo method
Copyright (C) 2016 The University of Tokyo, All rights reserved.

This program is developed based on the mVMC-mini program
(https://github.com/fiber-miniapp/mVMC-mini)
which follows "The BSD 3-Clause License".

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program. If not, see http://www.gnu.org/licenses/.
*/
/*-------------------------------------------------------------
 * Variational Monte Carlo
 * main program
 *-------------------------------------------------------------
 * by Satoshi Morita
 *-------------------------------------------------------------*/
/* #include "fjcoll.h" */
#include "vmcmain.h"
#include "krylov_final_state.h"
#include "physcal_lanczos.h"
#include "physcal_lanczos2.h"
#include "power_lanczos_stabilized.h"
#include "power_lanczos_independent.h"
#include "near_zero_guide.h"
#include <ctype.h>

// #define _DEBUG
// #define _DEBUG_DUMP_SROPTO_STORE
// #define _DEBUG_DUMP_SROPTOO
// #define _DEBUG_DUMP_PARA

int VMCParaOpt(MPI_Comm comm_parent, MPI_Comm comm_child1, MPI_Comm comm_child2);
int VMCPhysCal(MPI_Comm comm_parent, MPI_Comm comm_child1, MPI_Comm comm_child2);
static void outputData(size_t lanczosSampleCount);
void printUsageError();
void printOption();
void printVersionRank0();
void initMultiDefMode(int nMultiDef, char *fileDirList, MPI_Comm comm_parent, MPI_Comm *comm_child1);

static void DumpGCSROpt(const int step, const int rank) {
  const char *path = getenv("MVMC_GC_SR_DUMP");
  FILE *fp;
  int pi;
  if (FlagGrandCanonical == 0 || rank != 0 || path == NULL || *path == '\0') {
    return;
  }
  fp = fopen(path, "a");
  if (fp == NULL) {
    fprintf(stderr, "Error: failed to open MVMC_GC_SR_DUMP '%s'.\n", path);
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
  }
  fprintf(fp, "STEP %d NPARA %d SROPTSIZE %d NPROJ %d STOREO %d\n",
          step, NPara, SROptSize, NProj, NStoreO);
  for (pi = 0; pi < 2 * NPara; pi++) {
    const double complex meanO = SROptOO[pi + 2];
    const double complex meanOH = SROptHO[pi + 2];
    const double gradient =
        2.0 * (creal(meanOH) - creal(SROptHO[0]) * creal(meanO));
    fprintf(fp,
            "P %d %.17e %.17e %.17e %.17e %.17e\n",
            pi, creal(meanO), cimag(meanO), creal(meanOH),
            cimag(meanOH), gradient);
  }
  fclose(fp);
}

/* Optional read-back of the sign-bearing GC inputs.  Only world rank 0 writes,
 * after ReadDefFileIdxPara() has validated and broadcast the tables. */
static void DumpGCInputAudit(void) {
  const char *path;
  FILE *fp;
  int worldRank = 0;
  int negativeOrbitalInputSignCount = 0;
  int negativeQPTransSignCount = 0;
  int writeFailed;
  int i, j, mpidx;
  if (FlagGrandCanonical == 0) return;
  MPI_Comm_rank(MPI_COMM_WORLD, &worldRank);
  if (worldRank != 0) return;
  path = getenv("MVMC_GC_INPUT_AUDIT");
  if (path == NULL || *path == '\0') return;
  fp = fopen(path, "w");
  if (fp == NULL) {
    fprintf(stderr, "Error: failed to open MVMC_GC_INPUT_AUDIT '%s'.\n", path);
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
  }
  if (GCAntiEnabled(FlagGrandCanonical, iFlgOrbitalGeneral)) {
    /* Anti-parallel tables are Nsite x Nsite (up site i, down site j). */
    for (i = 0; i < Nsite; i++) {
      for (j = 0; j < Nsite; j++) {
        if (OrbitalSgn[i][j] < 0) negativeOrbitalInputSignCount++;
      }
    }
  } else {
    for (i = 0; i < Nsite2; i++) {
      for (j = i + 1; j < Nsite2; j++) {
        if (OrbitalSgn[i][j] < 0) negativeOrbitalInputSignCount++;
      }
    }
  }
  for (mpidx = 0; mpidx < NMPTrans; mpidx++) {
    for (i = 0; i < Nsite; i++) {
      if (QPTransSgn[mpidx][i] < 0) negativeQPTransSignCount++;
    }
  }
  if (GCAntiEnabled(FlagGrandCanonical, iFlgOrbitalGeneral)) {
    fprintf(fp, "orbital_mode antiparallel\n");
  }
  fprintf(fp, "ap_flag %d\n", APFlag);
  fprintf(fp, "nsite %d\n", Nsite);
  fprintf(fp, "nmptrans %d\n", NMPTrans);
  fprintf(fp, "nslater %d\n", NSlater);
  fprintf(fp, "negative_orbital_input_sign_count %d\n",
          negativeOrbitalInputSignCount);
  fprintf(fp, "negative_qptrans_sign_count %d\n", negativeQPTransSignCount);
  if (GCAntiEnabled(FlagGrandCanonical, iFlgOrbitalGeneral)) {
    /* Spin-orbital numbering: up site i is i, down site j is j+Nsite. */
    for (i = 0; i < Nsite; i++) {
      for (j = 0; j < Nsite; j++) {
        fprintf(fp, "ORBITAL %d %d %d %d\n", i, j + Nsite, OrbitalIdx[i][j],
                OrbitalSgn[i][j]);
      }
    }
  } else {
    for (i = 0; i < Nsite2; i++) {
      for (j = i + 1; j < Nsite2; j++) {
        fprintf(fp, "ORBITAL %d %d %d %d\n", i, j, OrbitalIdx[i][j],
                OrbitalSgn[i][j]);
      }
    }
  }
  for (mpidx = 0; mpidx < NMPTrans; mpidx++) {
    fprintf(fp, "TRANSWEIGHT %d %.17e %.17e\n", mpidx,
            creal(ParaQPTrans[mpidx]), cimag(ParaQPTrans[mpidx]));
    for (i = 0; i < Nsite; i++) {
      fprintf(fp, "TRANS %d %d %d %d\n", mpidx, i, QPTrans[mpidx][i],
              QPTransSgn[mpidx][i]);
    }
  }
  /* Buffered write errors (e.g. a full device) surface at ferror/fclose. */
  writeFailed = ferror(fp) != 0;
  if (fclose(fp) != 0) writeFailed = 1;
  if (writeFailed) {
    fprintf(stderr, "Error: failed to write MVMC_GC_INPUT_AUDIT '%s'.\n", path);
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
  }
}
void StdFace_main(char *fname);

/* Header and the 11-column row shared by the canonical and GC entries. */
static void WriteStabilizedPowerLanczosResult(
    const MVMCPowerLanczosStabilizedResult *result) {
  fprintf(FileLS,
          "# stabilized_power_lanczos version=%llu order=%d "
          "chains=%llu samples_per_chain=%d coefficient_samples=%llu "
          "final_samples=%llu blocks=%zu\n",
          (unsigned long long)result->version, result->power_step,
          (unsigned long long)result->sampling_chains, NVMCSample,
          (unsigned long long)result->coefficient_samples,
          (unsigned long long)result->final_samples, result->block_count);
  fprintf(FileLS,
          "# energy energy_se variance variance_se energy_imag "
          "variance_imag tau_int effective_samples retained_rank "
          "condition gevp_residual\n");
  fprintf(FileLS,
          "%.18e %.18e %.18e %.18e %.18e %.18e %.18e %.18e "
          "%d %.18e %.18e\n",
          result->energy, result->energy_standard_error, result->variance,
          result->variance_standard_error, result->final_energy_imaginary,
          result->variance_imaginary, result->energy_tau_int,
          result->effective_sample_count, result->retained_rank,
          result->condition_estimate, result->gevp_residual);
}

static int RunPowerLanczosStabilized(
    int outputIndex, MPI_Comm world_communicator,
    MPI_Comm chain_communicator) {
  MVMCPowerLanczosClassicView view;
  MVMCPowerLanczosStabilizedInput input;
  MVMCPowerLanczosStabilizedResult result;
  MVMCKrylovStatus status;
  size_t sweep;
  int rank = 0;
  int chain_rank = 0;
  int chain_size = 1;
  MPI_Comm_rank(world_communicator, &rank);
  MPI_Comm_rank(chain_communicator, &chain_rank);
  MPI_Comm_size(chain_communicator, &chain_size);
  if (NVMCInterval <= 0 || Nsite <= 0 || NVMCWarmUp < 0 ||
      NVMCSample < 0 ||
      (size_t)NVMCInterval > SIZE_MAX / (size_t)Nsite) {
    if (rank == 0) {
      fprintf(stderr,
              "Error: invalid stabilized power-Lanczos chain controls.\n");
    }
    return 1;
  }
  if (mvmc_power_lanczos_stabilized_block_count(
          (size_t)NVMCSample) == 0) {
    if (rank == 0) {
      fprintf(stderr,
              "Error: stabilized power-Lanczos requires NVMCSample >= 8 "
              "and a divisor between 4 and 16 with at least two samples "
              "per block "
              "(a multiple of 16 is recommended; got %d).\n",
              NVMCSample);
    }
    return 1;
  }
  sweep = (size_t)NVMCInterval * (size_t)Nsite;
  if ((size_t)NVMCWarmUp > SIZE_MAX / sweep) {
    if (rank == 0) {
      fprintf(stderr,
              "Error: stabilized power-Lanczos warm-up overflows size_t.\n");
    }
    return 1;
  }
  memset(&view, 0, sizeof(view));
  view.site_count = Nsite;
  view.up_electron_count = Ne;
  view.down_electron_count = Ne;
  view.pure_spin = NExUpdatePath == 2;
  view.arithmetic = AllComplexFlag == 0
                        ? MVMC_POWER_LANCZOS_CLASSIC_REAL
                        : MVMC_POWER_LANCZOS_CLASSIC_COMPLEX;
  view.transfer_count = NTransfer;
  view.transfer_indices = rank == 0 ? Transfer : NULL;
  view.transfer_parameters = rank == 0 ? ParaTransfer : NULL;
  view.coulomb_intra_count = NCoulombIntra;
  view.coulomb_intra_indices = rank == 0 ? CoulombIntra : NULL;
  view.coulomb_intra_parameters =
      rank == 0 ? ParaCoulombIntra : NULL;
  view.coulomb_inter_count = NCoulombInter;
  view.coulomb_inter_indices = rank == 0 ? CoulombInter : NULL;
  view.coulomb_inter_parameters =
      rank == 0 ? ParaCoulombInter : NULL;
  view.hund_count = NHundCoupling;
  view.hund_indices = rank == 0 ? HundCoupling : NULL;
  view.hund_parameters = rank == 0 ? ParaHundCoupling : NULL;
  view.exchange_count = NExchangeCoupling;
  view.exchange_indices = rank == 0 ? ExchangeCoupling : NULL;
  view.exchange_parameters =
      rank == 0 ? ParaExchangeCoupling : NULL;
  view.pair_hopping_count = NPairHopping;
  view.inter_all_count = NInterAll;
  view.nbody_inter_all_count = NNBodyInterAll;
  view.nbody_g_count = NNBodyG;
  view.qp_total = NQPFull;
  view.qp_start = NQPFull * chain_rank / chain_size;
  view.qp_end = NQPFull * (chain_rank + 1) / chain_size;
  view.scaled_pivot_tolerance = 0.0;
  view.nproj = NProj;
  view.ngutzwiller_idx = NGutzwillerIdx;
  view.njastrow_idx = NJastrowIdx;
  view.nspin_jastrow_idx = NSpinJastrowIdx;
  view.ndoublon_holon_2site_idx = NDoublonHolon2siteIdx;
  view.ndoublon_holon_4site_idx = NDoublonHolon4siteIdx;
  view.gutzwiller_idx = GutzwillerIdx;
  view.jastrow_idx = JastrowIdx;
  view.spin_jastrow_idx = SpinJastrowIdx;
  view.doublon_holon_2site_idx = DoublonHolon2siteIdx;
  view.doublon_holon_4site_idx = DoublonHolon4siteIdx;
  view.projection_parameters = Proj;
  view.qp_weights = QPFullWeight;
  view.slater_real = AllComplexFlag == 0 ? SlaterElm_real : NULL;
  view.slater_complex = AllComplexFlag == 0 ? NULL : SlaterElm;
  if (FlagRBM != 0) {
    view.unsupported_amplitude_features |=
        MVMC_CLASSIC_KRYLOV_UNSUPPORTED_RBM;
  }
  if (NProjBF != 0) {
    view.unsupported_amplitude_features |=
        MVMC_CLASSIC_KRYLOV_UNSUPPORTED_BACKFLOW;
  }
  if (iFlgOrbitalGeneral != 0) {
    view.unsupported_amplitude_features |=
        MVMC_CLASSIC_KRYLOV_UNSUPPORTED_GENERAL_ORBITAL;
  }
#ifdef _pf_block_update
  view.unsupported_amplitude_features |=
      MVMC_CLASSIC_KRYLOV_UNSUPPORTED_BLOCK_UPDATE;
#endif
  memset(&input, 0, sizeof(input));
  input.classic_view = &view;
  input.world_communicator = world_communicator;
  input.chain_communicator = chain_communicator;
  input.power_step = NLanczosStep;
  input.seed =
      ((uint64_t)(uint32_t)RndSeed << 32) ^
      (uint64_t)(unsigned)(outputIndex + 1) ^
      UINT64_C(0x504c534c494d5631);
  if (input.seed == 0) input.seed = UINT64_C(1);
  input.warm_up = (size_t)NVMCWarmUp * sweep;
  input.sample_count = (size_t)NVMCSample;
  input.interval = sweep;
  status = mvmc_power_lanczos_stabilized_run(&input, &result);
  if (rank == 0 && status == MVMC_KRYLOV_STATUS_OK) {
    WriteStabilizedPowerLanczosResult(&result);
    fprintf(stdout,
            "Stabilized power-Lanczos: E=%.17g +/- %.6g, "
            "variance=%.17g +/- %.6g\n",
            result.energy, result.energy_standard_error, result.variance,
            result.variance_standard_error);
  } else if (rank == 0) {
    fprintf(stderr, "Error: stabilized power-Lanczos failed: %s.\n",
            mvmc_krylov_status_string(status));
  }
  return status == MVMC_KRYLOV_STATUS_OK ? 0 : 1;
}

#ifdef MVMC_ENABLE_FAULT_INJECTION
/*
 * Testing only.  MVMC_GC_LANCZOS_TEST_SUMMARY prints one GC_LANCZOS_SUMMARY
 * record (frozen physical c0/c1, E_coeff, per-chain bootstrap breakdown and
 * final samples per N); MVMC_GC_LANCZOS_TEST_FAULT selects one fault.  Both
 * are read on world rank 0 and broadcast.
 */
static int GCLanczosTestingSetup(MPI_Comm world, int *summary) {
  int values[3] = {0, 0, -1};
  int rank = 0;
  MPI_Comm_rank(world, &rank);
  if (rank == 0) {
    const char *summaryEnv = getenv("MVMC_GC_LANCZOS_TEST_SUMMARY");
    const char *faultEnv = getenv("MVMC_GC_LANCZOS_TEST_FAULT");
    values[0] = summaryEnv != NULL && *summaryEnv != '\0';
    if (faultEnv != NULL && *faultEnv != '\0') {
      if (strcmp(faultEnv, "allocation:rank=1") == 0) {
        values[1] = 1;
        values[2] = 1;
      } else if (strcmp(faultEnv, "nonfinite:rank=1") == 0) {
        values[1] = 2;
        values[2] = 1;
      } else if (strcmp(faultEnv, "bootstrap_numeric") == 0) {
        values[1] = 3;
      } else if (strcmp(faultEnv, "bootstrap_exhausted") == 0) {
        values[1] = 4;
      } else if (strcmp(faultEnv, "final_numeric") == 0) {
        values[1] = 5;
      } else if (strcmp(faultEnv, "refine_final") == 0) {
        values[1] = 6;
      } else {
        values[1] = -1;
      }
    }
  }
#ifdef _mpi_use
  MPI_Bcast(values, 3, MPI_INT, 0, world);
#endif
  if (values[1] < 0) {
    if (rank == 0) {
      fprintf(stderr, "Error: unknown MVMC_GC_LANCZOS_TEST_FAULT value.\n");
    }
    return 1;
  }
  switch (values[1]) {
    case 1:
      mvmc_gc_krylov_amplitude_testing_set_fault(
          MVMC_GC_KRYLOV_AMPLITUDE_FAULT_ALLOCATION, values[2]);
      break;
    case 2:
      mvmc_gc_krylov_amplitude_testing_set_fault(
          MVMC_GC_KRYLOV_AMPLITUDE_FAULT_NONFINITE, values[2]);
      break;
    case 3:
      mvmc_power_lanczos_gc_testing_set_fault(
          MVMC_POWER_LANCZOS_GC_FAULT_BOOTSTRAP_NUMERIC);
      break;
    case 4:
      mvmc_power_lanczos_gc_testing_set_fault(
          MVMC_POWER_LANCZOS_GC_FAULT_BOOTSTRAP_EXHAUSTED);
      break;
    case 5:
      mvmc_power_lanczos_gc_testing_set_fault(
          MVMC_POWER_LANCZOS_GC_FAULT_FINAL_NUMERIC);
      break;
    case 6:
      mvmc_power_lanczos_gc_testing_set_fault(
          MVMC_POWER_LANCZOS_GC_FAULT_REFINE_FINAL);
      break;
    default:
      break;
  }
  *summary = values[0];
  return 0;
}

static void GCLanczosTestingClear(void) {
  mvmc_gc_krylov_amplitude_testing_set_fault(
      MVMC_GC_KRYLOV_AMPLITUDE_FAULT_NONE, -1);
  mvmc_power_lanczos_gc_testing_set_fault(MVMC_POWER_LANCZOS_GC_FAULT_NONE);
}

/* One stdout record on world rank 0; a failed write fails every rank. */
static int GCLanczosTestingSummary(
    MPI_Comm world, const MVMCPowerLanczosGCDiagnostics *diagnostics,
    const uint64_t *sectors, size_t sector_count) {
  int rank = 0;
  int failed = 0;
  MPI_Comm_rank(world, &rank);
  if (rank == 0) {
    uint64_t chain;
    size_t n;
    const uint64_t reported =
        diagnostics->chain_count < MVMC_POWER_LANCZOS_GC_REPORTED_CHAINS
            ? diagnostics->chain_count
            : MVMC_POWER_LANCZOS_GC_REPORTED_CHAINS;
    failed |= fprintf(stdout,
                      "GC_LANCZOS_SUMMARY v1 c0=%.17e,%.17e c1=%.17e,%.17e "
                      "ecoeff=%.17e,%.17e chains=%llu bootstrap=",
                      creal(diagnostics->coefficient[0]),
                      cimag(diagnostics->coefficient[0]),
                      creal(diagnostics->coefficient[1]),
                      cimag(diagnostics->coefficient[1]),
                      creal(diagnostics->coefficient_energy),
                      cimag(diagnostics->coefficient_energy),
                      (unsigned long long)diagnostics->chain_count) < 0;
    for (chain = 0; chain < reported; ++chain) {
      failed |= fprintf(stdout, "%s%llu:%llu:%llu:%llu:%d",
                        chain == 0 ? "" : ";",
                        (unsigned long long)diagnostics->bootstrap_attempts[chain],
                        (unsigned long long)
                            diagnostics->bootstrap_exact_zero[chain],
                        (unsigned long long)
                            diagnostics->bootstrap_numeric_zero[chain],
                        (unsigned long long)
                            diagnostics->bootstrap_local_energy[chain],
                        diagnostics->bootstrap_exhausted[chain]) < 0;
    }
    failed |= fprintf(stdout, " sectors=") < 0;
    for (n = 0; n < sector_count; ++n) {
      failed |= fprintf(stdout, "%s%llu", n == 0 ? "" : ",",
                        (unsigned long long)sectors[n]) < 0;
    }
    failed |= fprintf(stdout, "\n") < 0;
    failed |= fflush(stdout) != 0;
  }
#ifdef _mpi_use
  MPI_Bcast(&failed, 1, MPI_INT, 0, world);
#endif
  if (failed && rank == 0) {
    fprintf(stderr, "Error: failed to write the GC Lanczos test summary.\n");
  }
  return failed;
}
#endif

/* Numerical class of the failing candidate's Phi (-1: not evaluated). */
static const char *GCLanczosAmplitudeStateName(int state) {
  switch (state) {
    case MVMC_SCALED_COMPLEX_FINITE_NONZERO:
      return "finite";
    case MVMC_SCALED_COMPLEX_EXACT_ZERO:
      return "exact_zero";
    case MVMC_SCALED_COMPLEX_NUMERIC_ZERO:
      return "numeric_zero";
    case MVMC_SCALED_COMPLEX_NONFINITE:
      return "nonfinite";
    default:
      return "unavailable";
  }
}

static const char *GCLanczosRetryReasonName(int reason) {
  switch (reason) {
    case MVMC_KRYLOV_BOOTSTRAP_EXACT_ZERO: return "exact_zero";
    case MVMC_KRYLOV_BOOTSTRAP_NUMERIC_ZERO: return "numeric_zero";
    case MVMC_KRYLOV_BOOTSTRAP_LOCAL_ENERGY: return "local_energy";
    default: return "no_retry";
  }
}

/* Called only on the world root after a successful final chain. */
static int WriteGCLanczosNumberResult(
    int outputIndex, const MVMCPowerLanczosStabilizedResult *result,
    const MVMCPowerLanczosGCDiagnostics *diagnostics,
    const uint64_t *sectors, size_t sector_capacity) {
  char fileName[D_FileNameMax + 64];
  const MVMCPowerLanczosGCNumberResult *number = &result->gc_number;
  FILE *fp;
  size_t i;
  int failed;
  const int length = snprintf(fileName, sizeof(fileName),
      "%s_gc_pl_number_%03d.dat", CDataFileHead, outputIndex);
  if (length < 0 || (size_t)length >= sizeof(fileName) ||
      !number->valid || !diagnostics->coefficient_available || sectors == NULL) {
    fprintf(stderr, "Error: invalid GC Lanczos number output metadata.\n");
    return 1;
  }
  fp = fopen(fileName, "w");
  if (fp == NULL) {
    fprintf(stderr, "Error: cannot open GC Lanczos number output '%s'.\n", fileName);
    return 1;
  }
  fprintf(fp, "# gc_power_lanczos_number source=final "
          "error=conditional_fixed_coefficients sites=%d chains=%llu "
          "samples_per_chain=%d final_samples=%llu blocks=%zu\n",
          Nsite, (unsigned long long)result->sampling_chains, NVMCSample,
          (unsigned long long)result->final_samples, result->block_count);
  fprintf(fp, "# c0_re=%.18e c0_im=%.18e c1_re=%.18e c1_im=%.18e\n",
          creal(diagnostics->coefficient[0]), cimag(diagnostics->coefficient[0]),
          creal(diagnostics->coefficient[1]), cimag(diagnostics->coefficient[1]));
  fprintf(fp, "# summary N_mean N_se N2_mean N2_se N_var total_samples\n");
  fprintf(fp, "summary %.18e %.18e %.18e %.18e %.18e %llu\n",
          number->mean, number->standard_error, number->mean_square,
          number->mean_square_standard_error, number->variance,
          (unsigned long long)result->final_samples);
  fprintf(fp, "# hist N count\n");
  for (i = 0; i < sector_capacity; ++i)
    fprintf(fp, "hist %zu %llu\n", i, (unsigned long long)sectors[i]);
  fprintf(fp, "# block global_block_id count sum_N sum_N2\n");
  for (i = 0; i < result->block_count; ++i)
    fprintf(fp, "block %zu %llu %.18e %.18e\n", i,
            (unsigned long long)number->block_sample_count[i],
            number->block_sum[i], number->block_square_sum[i]);
  failed = ferror(fp) != 0;
  if (fclose(fp) != 0) failed = 1;
  if (failed)
    fprintf(stderr, "Error: failed to write GC Lanczos number output '%s'.\n", fileName);
  return failed;
}

/* Grand-canonical first-step stabilized Lanczos (same 11 columns). */
static int RunPowerLanczosGC(int outputIndex, MPI_Comm world_communicator,
                             MPI_Comm chain_communicator) {
  MVMCPowerLanczosGCView view;
  MVMCPowerLanczosGCInput input;
  MVMCPowerLanczosStabilizedResult result;
  MVMCPowerLanczosGCDiagnostics diagnostics;
  MVMCKrylovStatus status;
  uint64_t *sectors = NULL;
  size_t sector_capacity = 0;
  size_t sweep;
  long long qp_start, qp_end;
  int rank = 0;
  int chain_rank = 0;
  int chain_size = 1;
  int summary = 0;
  int allocation_failed = 0;
  int any_allocation_failed = 0;
  int write_failed = 0;
  MPI_Comm_rank(world_communicator, &rank);
  MPI_Comm_rank(chain_communicator, &chain_rank);
  MPI_Comm_size(chain_communicator, &chain_size);
  if (NVMCInterval <= 0 || Nsite <= 0 || NVMCWarmUp < 0 ||
      NVMCSample < 0 ||
      (size_t)NVMCInterval > SIZE_MAX / (size_t)Nsite) {
    if (rank == 0) {
      fprintf(stderr,
              "Error: invalid stabilized power-Lanczos chain controls.\n");
    }
    return 1;
  }
  if (mvmc_power_lanczos_stabilized_block_count((size_t)NVMCSample) == 0) {
    if (rank == 0) {
      fprintf(stderr,
              "Error: stabilized power-Lanczos requires NVMCSample >= 8 "
              "and a divisor between 4 and 16 with at least two samples "
              "per block "
              "(a multiple of 16 is recommended; got %d).\n",
              NVMCSample);
    }
    return 1;
  }
  sweep = (size_t)NVMCInterval * (size_t)Nsite;
  if ((size_t)NVMCWarmUp > SIZE_MAX / sweep) {
    if (rank == 0) {
      fprintf(stderr,
              "Error: stabilized power-Lanczos warm-up overflows size_t.\n");
    }
    return 1;
  }
#ifdef MVMC_ENABLE_FAULT_INJECTION
  if (GCLanczosTestingSetup(world_communicator, &summary) != 0) return 1;
#endif
  qp_start = (long long)NQPFull * (long long)chain_rank / chain_size;
  qp_end = (long long)NQPFull * (long long)(chain_rank + 1) / chain_size;
  memset(&view, 0, sizeof(view));
  view.data.site_count = Nsite;
  view.data.arithmetic = MVMC_POWER_LANCZOS_CLASSIC_COMPLEX;
  view.data.transfer_count = NTransfer;
  view.data.transfer_indices = rank == 0 ? Transfer : NULL;
  view.data.transfer_parameters = rank == 0 ? ParaTransfer : NULL;
  view.data.coulomb_intra_count = NCoulombIntra;
  view.data.coulomb_intra_indices = rank == 0 ? CoulombIntra : NULL;
  view.data.coulomb_intra_parameters = rank == 0 ? ParaCoulombIntra : NULL;
  view.data.coulomb_inter_count = NCoulombInter;
  view.data.coulomb_inter_indices = rank == 0 ? CoulombInter : NULL;
  view.data.coulomb_inter_parameters = rank == 0 ? ParaCoulombInter : NULL;
  view.data.hund_count = NHundCoupling;
  view.data.hund_indices = rank == 0 ? HundCoupling : NULL;
  view.data.hund_parameters = rank == 0 ? ParaHundCoupling : NULL;
  view.data.exchange_count = NExchangeCoupling;
  view.data.exchange_indices = rank == 0 ? ExchangeCoupling : NULL;
  view.data.exchange_parameters = rank == 0 ? ParaExchangeCoupling : NULL;
  view.data.pair_hopping_count = NPairHopping;
  view.data.inter_all_count = NInterAll;
  view.data.nbody_inter_all_count = NNBodyInterAll;
  view.data.nbody_g_count = NNBodyG;
  view.data.qp_total = NQPFull;
  view.data.qp_start = (int)qp_start;
  view.data.qp_end = (int)qp_end;
  view.data.scaled_pivot_tolerance = 0.0;
  view.data.nproj = NProj;
  view.data.ngutzwiller_idx = NGutzwillerIdx;
  view.data.njastrow_idx = NJastrowIdx;
  view.data.nspin_jastrow_idx = NSpinJastrowIdx;
  view.data.ndoublon_holon_2site_idx = NDoublonHolon2siteIdx;
  view.data.ndoublon_holon_4site_idx = NDoublonHolon4siteIdx;
  view.data.gutzwiller_idx = GutzwillerIdx;
  view.data.jastrow_idx = JastrowIdx;
  view.data.spin_jastrow_idx = SpinJastrowIdx;
  view.data.doublon_holon_2site_idx = DoublonHolon2siteIdx;
  view.data.doublon_holon_4site_idx = DoublonHolon4siteIdx;
  view.data.projection_parameters = Proj;
  view.data.qp_weights = QPFullWeight;
  view.data.slater_complex = SlaterElm;
  if (FlagRBM != 0) {
    view.data.unsupported_amplitude_features |=
        MVMC_CLASSIC_KRYLOV_UNSUPPORTED_RBM;
  }
  if (NProjBF != 0) {
    view.data.unsupported_amplitude_features |=
        MVMC_CLASSIC_KRYLOV_UNSUPPORTED_BACKFLOW;
  }
#ifdef _pf_block_update
  view.data.unsupported_amplitude_features |=
      MVMC_CLASSIC_KRYLOV_UNSUPPORTED_BLOCK_UPDATE;
#endif
  /* General pairing is a configuration domain, not an unsupported bit. */
  view.domain = iFlgOrbitalGeneral != 0 ? MVMC_KRYLOV_DOMAIN_GC_EVEN
                                        : MVMC_KRYLOV_DOMAIN_GC_BALANCED;
  view.translation_count = NMPTrans;
  view.translation_weights = ParaQPTrans;
  GCRequireSpinSupport(world_communicator);
  /* S = 0 only; a finite-S start sector is chosen (or an explicit one
   * rejected before any draw) by the driver's selector. */
  if (GCActiveSpinProjection() && GCForbiddenSpinSector(Ncur)) {
    if (rank == 0)
      fprintf(stderr, "Error: NGCInitNelec=%d is forbidden by S=0 spin "
              "projection of an exactly antisymmetric pair function "
              "(N must be a multiple of 4).\n", Ncur);
    return 1;
  }
  /* Same parameter generation as SlaterElm.  S = 0 reads GCSpinTriplet
   * only; S > 0 also reads GCSpinSinglet (agreed by GCRequireSpinSupport). */
  if (mvmc_gc_spin_support_classify(GCAntiMode() && NSPGaussLeg > 1,
                                    NSPGaussLeg, NSPStot, GCSpinTriplet,
                                    GCSpinSinglet, &view.spin_support) !=
      MVMC_KRYLOV_STATUS_OK) {
    if (rank == 0)
      fprintf(stderr, "Error: invalid GC Lanczos spin support.\n");
    return 1;
  }
  memset(&input, 0, sizeof(input));
  input.gc_view = &view;
  input.world_communicator = world_communicator;
  input.chain_communicator = chain_communicator;
  input.seed =
      ((uint64_t)(uint32_t)RndSeed << 32) ^
      (uint64_t)(unsigned)(outputIndex + 1) ^
      UINT64_C(0x504c534c494d5631);
  if (input.seed == 0) input.seed = UINT64_C(1);
  input.warm_up = (size_t)NVMCWarmUp * sweep;
  input.sample_count = (size_t)NVMCSample;
  input.interval = sweep;
  /* NGCInitNelec after the reader's range check and even rounding. */
  input.initial_electron_count = Ncur;
  input.initial_electron_count_explicit = NGCInitNelec >= 0;
  memset(&diagnostics, 0, sizeof(diagnostics));
  sector_capacity = 2 * (size_t)Nsite + 1;
  if (sector_capacity <= SIZE_MAX / sizeof(*sectors))
    sectors = (uint64_t *)calloc(sector_capacity, sizeof(*sectors));
  allocation_failed = sectors == NULL;
  diagnostics.final_sector_samples = sectors;
  diagnostics.final_sector_capacity = sectors == NULL ? 0 : sector_capacity;
#ifdef _mpi_use
  MPI_Allreduce(&allocation_failed, &any_allocation_failed, 1, MPI_INT,
                MPI_MAX, world_communicator);
#else
  any_allocation_failed = allocation_failed;
#endif
  if (any_allocation_failed) {
    if (rank == 0) {
      fprintf(stderr, "Error: GC Lanczos number allocation failed.\n");
    }
    free(sectors);
    return 1;
  }
  status = mvmc_power_lanczos_gc_run_diagnosed(&input, &result,
                                               &diagnostics);
#ifdef MVMC_ENABLE_FAULT_INJECTION
  GCLanczosTestingClear();
#endif
  if (rank == 0) {
    fprintf(stdout,
            "GC Lanczos bootstrap: chains=%llu attempts=%llu "
            "exact_zero=%llu numeric_zero=%llu local_energy=%llu "
            "exhausted=%d\n",
            (unsigned long long)diagnostics.chain_count,
            (unsigned long long)diagnostics.total_bootstrap_attempts,
            (unsigned long long)diagnostics.total_bootstrap_exact_zero,
            (unsigned long long)diagnostics.total_bootstrap_numeric_zero,
            (unsigned long long)diagnostics.total_bootstrap_local_energy,
            diagnostics.any_bootstrap_exhausted);
    if (status == MVMC_KRYLOV_STATUS_OK && result.valid) {
      write_failed = WriteGCLanczosNumberResult(outputIndex, &result,
          &diagnostics, sectors, sector_capacity);
      if (!write_failed) WriteStabilizedPowerLanczosResult(&result);
      fprintf(stdout,
              "Stabilized power-Lanczos (grand canonical): E=%.17g +/- "
              "%.6g, variance=%.17g +/- %.6g\n",
              result.energy, result.energy_standard_error, result.variance,
              result.variance_standard_error);
      if (result.coefficient_energy_available) {
        fprintf(stdout,
                "GC Lanczos energy check: E_coeff=%.17g%+.17gi "
                "E_final=%.17g%+.17gi E_final-E_coeff=%.6g energy_se=%.6g\n",
                creal(result.coefficient_energy),
                cimag(result.coefficient_energy), result.energy,
                result.final_energy_imaginary,
                result.energy - creal(result.coefficient_energy),
                result.energy_standard_error);
      }
    } else {
      /* Name an explicit finite-S N violation only when the checked
       * scalars confirm it; other INVALID_ARGUMENTs are reported as is. */
      if (status == MVMC_KRYLOV_STATUS_INVALID_ARGUMENT &&
          GCFiniteSpinActive() && NGCInitNelec >= 0 &&
          !GCSpinSectorPossible(Nsite, NSPStot, GCSpinTriplet, Ncur)) {
        const int range = 2 * NSPStot > Ncur || Ncur > 2 * Nsite - 2 * NSPStot;
        const int parity =
            GCSpinTriplet == 1 && (Ncur / 2 - NSPStot) % 2 != 0;
        fprintf(stderr,
                "Error: NGCInitNelec=%d (explicit) cannot start the GC "
                "Lanczos total-spin S=%d projection on %d sites: %s%s%s.\n",
                Ncur, NSPStot, Nsite,
                range ? "2S <= N <= 2L-2S is required" : "",
                range && parity ? "; " : "",
                parity ? "N/2-S must be even for an exactly antisymmetric "
                         "pair function" : "");
      }
      fprintf(stderr, "Error: stabilized power-Lanczos failed: %s.\n",
              mvmc_krylov_status_string(status));
      if (diagnostics.failure_recorded) {
        fprintf(stderr,
                "GC Lanczos failure: stage=%s chain=%llu N=%d status=%s "
                "amplitude_state=%s log_abs=%.17g log_error_bound=%.17g "
                "retry_reason=%s\n",
                mvmc_power_lanczos_gc_stage_name(diagnostics.failure_stage),
                (unsigned long long)diagnostics.failure_chain,
                diagnostics.failure_electron_count,
                mvmc_krylov_status_string(diagnostics.failure_status),
                GCLanczosAmplitudeStateName(
                    diagnostics.failure_amplitude_state),
                diagnostics.failure_log_abs,
                diagnostics.failure_log_error_bound,
                GCLanczosRetryReasonName(diagnostics.failure_retry_reason));
      }
    }
  }
#ifdef _mpi_use
  MPI_Bcast(&write_failed, 1, MPI_INT, 0, world_communicator);
#endif
#ifdef MVMC_ENABLE_FAULT_INJECTION
  if (!write_failed && summary && status == MVMC_KRYLOV_STATUS_OK && result.valid) {
    write_failed = GCLanczosTestingSummary(world_communicator, &diagnostics,
                                           sectors, sector_capacity);
  }
#endif
  free(sectors);
  return status == MVMC_KRYLOV_STATUS_OK && result.valid && !write_failed
             ? 0
             : 1;
}

static int RunPowerLanczosIndependent(
    int outputIndex, MPI_Comm world_communicator,
    MPI_Comm chain_communicator) {
  MVMCPowerLanczosClassicView view;
  MVMCPowerLanczosIndependentInput input;
  MVMCPowerLanczosIndependentResult result;
  MVMCKrylovStatus status;
  size_t sweep;
  int rank = 0;
  int chain_rank = 0;
  int chain_size = 1;
  MPI_Comm_rank(world_communicator, &rank);
  MPI_Comm_rank(chain_communicator, &chain_rank);
  MPI_Comm_size(chain_communicator, &chain_size);
  if (NVMCInterval <= 0 || Nsite <= 0 || NVMCWarmUp < 0 ||
      NVMCSample < 8 || (size_t)NVMCInterval > SIZE_MAX / (size_t)Nsite) {
    if (rank == 0)
      fprintf(stderr,
              "Error: invalid independent power-Lanczos chain controls.\n");
    return 1;
  }
  sweep = (size_t)NVMCInterval * (size_t)Nsite;
  if ((size_t)NVMCWarmUp > SIZE_MAX / sweep) {
    if (rank == 0)
      fprintf(stderr,
              "Error: independent power-Lanczos warm-up overflows size_t.\n");
    return 1;
  }
  memset(&view, 0, sizeof(view));
  view.site_count = Nsite;
  view.up_electron_count = Ne;
  view.down_electron_count = Ne;
  view.pure_spin = 0;
  view.arithmetic = MVMC_POWER_LANCZOS_CLASSIC_REAL;
  /* The bridge model is proposal-only.  Full physical InterAll is lowered
     separately and evaluated by the streaming-H path. */
  view.transfer_count = NTransfer;
  view.transfer_indices = rank == 0 ? Transfer : NULL;
  view.transfer_parameters = rank == 0 ? ParaTransfer : NULL;
  view.qp_total = NQPFull;
  view.qp_start = NQPFull * chain_rank / chain_size;
  view.qp_end = NQPFull * (chain_rank + 1) / chain_size;
  view.scaled_pivot_tolerance = 0.0;
  view.nproj = NProj;
  view.ngutzwiller_idx = NGutzwillerIdx;
  view.njastrow_idx = NJastrowIdx;
  view.nspin_jastrow_idx = NSpinJastrowIdx;
  view.ndoublon_holon_2site_idx = NDoublonHolon2siteIdx;
  view.ndoublon_holon_4site_idx = NDoublonHolon4siteIdx;
  view.gutzwiller_idx = GutzwillerIdx;
  view.jastrow_idx = JastrowIdx;
  view.spin_jastrow_idx = SpinJastrowIdx;
  view.doublon_holon_2site_idx = DoublonHolon2siteIdx;
  view.doublon_holon_4site_idx = DoublonHolon4siteIdx;
  view.projection_parameters = Proj;
  view.qp_weights = QPFullWeight;
  view.slater_real = SlaterElm_real;
#ifdef _pf_block_update
  view.unsupported_amplitude_features |=
      MVMC_CLASSIC_KRYLOV_UNSUPPORTED_BLOCK_UPDATE;
#endif
  memset(&input, 0, sizeof(input));
  input.classic_view = &view;
  input.world_communicator = world_communicator;
  input.chain_communicator = chain_communicator;
  input.physical_transfer_count = (size_t)NTransfer;
  input.physical_transfer_indices = Transfer;
  input.physical_transfer_parameters = ParaTransfer;
  input.physical_inter_all_count = (size_t)NInterAll;
  input.physical_inter_all_indices = InterAll;
  input.physical_inter_all_parameters = ParaInterAll;
  input.hprime_transfer_count = (size_t)NLsTransfer;
  input.hprime_transfer_indices = LsTransfer;
  input.hprime_transfer_parameters = ParaLsTransfer;
  input.hprime_inter_all_count = (size_t)NLsInterAll;
  input.hprime_inter_all_indices = LsInterAll;
  input.hprime_inter_all_parameters = ParaLsInterAll;
  input.seed = ((uint64_t)(uint32_t)RndSeed << 32) ^
               (uint64_t)(unsigned)(outputIndex + 1) ^
               UINT64_C(0x494e444c414e4331);
  if (input.seed == 0) input.seed = UINT64_C(1);
  input.warm_up = (size_t)NVMCWarmUp * sweep;
  input.sample_count = (size_t)NVMCSample;
  input.interval = sweep;
  status = mvmc_power_lanczos_independent_run(&input, &result);
  if (rank == 0 && status == MVMC_KRYLOV_STATUS_OK) {
    fprintf(FileLS,
            "# independent_power_lanczos version=%llu basis={Psi,HprimePsi} "
            "chains=%llu samples_per_chain=%d coefficient_samples=%llu "
            "final_samples=%llu blocks=%zu\n",
            (unsigned long long)result.version,
            (unsigned long long)result.sampling_chains, NVMCSample,
            (unsigned long long)result.coefficient_samples,
            (unsigned long long)result.final_samples,
            result.block_count);
    fprintf(FileLS,
            "# energy energy_se variance variance_se energy_imag "
            "variance_imag tau_int effective_samples retained_rank "
            "condition gevp_residual streamed_row_terms\n");
    fprintf(FileLS,
            "%.18e %.18e %.18e %.18e %.18e %.18e %.18e %.18e "
            "%d %.18e %.18e %llu\n",
            result.energy, result.energy_standard_error, result.variance,
            result.variance_standard_error,
            result.final_energy_imaginary, result.variance_imaginary,
            result.energy_tau_int, result.effective_sample_count,
            result.retained_rank, result.condition_estimate,
            result.gevp_residual,
            (unsigned long long)result.physical_row_terms);
  }
  if (status != MVMC_KRYLOV_STATUS_OK && rank == 0) {
    fprintf(stderr, "Error: independent power-Lanczos failed: %s.\n",
            mvmc_krylov_status_string(status));
  }
  return status == MVMC_KRYLOV_STATUS_OK ? 0 : 1;
}

/*main program*/
/* Leave from the command-line checks. Every rank parses the same argv, so
   all ranks reach the same exit. A success (-h) finalizes and exits. An
   error aborts the job instead of letting every rank exit(EXIT_FAILURE):
   with Open MPI 5 (PRRTE 3.0.13) prterun occasionally never returns when
   all ranks exit with a non-zero status at nearly the same time (two of the
   ranks are left as unreaped zombies), which showed up as an intermittent
   hang of the MultiDef option tests in CI. MPI_Abort is reaped reliably. */
static void exitAfterOptionCheck(int status) {
  if (status == EXIT_SUCCESS) {
    MPI_Finalize();
    exit(EXIT_SUCCESS);
  }
  MPI_Abort(MPI_COMM_WORLD, status);
  exit(status); /* not reached */
}

static void freeCalculationMemory(MPI_Comm comm0, int rank0) {
  if(rank0==0) fprintf(stdout,"Start: Free Memory.\n");
  if (FlagGrandCanonical != 0) GCComponentFinalize(comm0);
  FreeMemory();
  FreeMemoryDef();
  if(rank0==0) fprintf(stdout,"End: Free Memory.\n");
}

/* All ranks have agreed that input failed. A single nonzero process exit
 * avoids racing the launcher while it forwards the reader's diagnostic. */
static int finalizeInputFailure(MPI_Comm *comm0) {
  int worldRank;
  MPI_Comm_rank(MPI_COMM_WORLD, &worldRank);
  fflush(stderr);
  MPI_Comm_free(comm0);
  MPI_Finalize();
  return worldRank == 0 ? EXIT_FAILURE : EXIT_SUCCESS;
}

int main(int argc, char* argv[])
{
  /* input file name */
  char fileDefList[256];
  char fileInitPara[256];

  int flagReadInitPara=0;
  int info=0;

  /* for MultiDef mode (-m option) */
  int flagMultiDef=0;
  int nMultiDef = 1;
  /* for Standard mode (-s option)*/
  int flagStandard = 0;
  /* for --version */
  int flagVersion = 0;
  int iarg;
  /* for getopt() */
  int option;
  extern char *optarg;
  extern int optind,opterr,optopt;
  /* for strtol() */
  extern int errno;
  char *endptr;
  long num;

  /* for MPI */
  int rank0=0,size0=1;
  int group1=0,group2=0,rank1=0,rank2=0,size1=1,size2=1;
  MPI_Comm comm0 = MPI_COMM_WORLD, comm1 = MPI_COMM_WORLD,
           comm2 = MPI_COMM_WORLD;

  MPI_Init(&argc, &argv);
  NThread = omp_get_max_threads();

  InitTimer();
  StartTimer(0);
  StartTimer(1);
  StartTimer(10);

  /* --version is the same as -v (getopt() reads short options only) */
  for(iarg=1;iarg<argc;iarg++) {
    if(strcmp(argv[iarg],"--")==0) break;
    if(strcmp(argv[iarg],"--version")==0) {
      flagVersion = 1;
      break;
    }
  }
  if(flagVersion) {
    printVersionRank0();
    MPI_Finalize();
    return 0;
  }

  /* read options */
  while((option=getopt(argc,argv,"bhm:oF:esv"))!=-1) {
    switch(option) {
    case 'b': /* BinaryMode */
      FlagBinary=1;
      break;

    case 'h': /* Print Help Message*/
      printUsageError();
      printOption();
      exitAfterOptionCheck(EXIT_SUCCESS);
      break;

    case 'm': /* MultiDefMode */
      errno = 0;
      num = strtol(optarg,&endptr,10);
      if((errno == ERANGE && (num == LONG_MIN || num == LONG_MAX)) ||
          (errno != 0 && num == 0)) {
        perror("error: -m: strtol()");
        exitAfterOptionCheck(EXIT_FAILURE);
      }
      if(endptr == optarg) {
        fprintf(stderr,"error: -m: No digits were found\n");
        exitAfterOptionCheck(EXIT_FAILURE);
      }
      if(*endptr != '\0') {
        fprintf(stderr,"warning: -m: Futher characters after number: %s\n",endptr);
      }
      if(num > INT_MAX || num < INT_MIN) {
        fprintf(stderr,"error: -m: Numerical result out of range\n");
        exitAfterOptionCheck(EXIT_FAILURE);
      }
      /* strtol() successfully parsed a number */
      flagMultiDef = 1;
      nMultiDef = (int)num;
      break;

    case 'o': /* OptTransMode */
      FlagOptTrans=1;
      break;

    case 'F': /* Flush output file*/
      errno = 0;
      num = strtol(optarg,&endptr,10);
      if((errno == ERANGE && (num == LONG_MIN || num == LONG_MAX)) ||
          (errno != 0 && num == 0)) {
        perror("error: -F: strtol()");
        exitAfterOptionCheck(EXIT_FAILURE);
      }
      if(endptr == optarg) {
        fprintf(stderr,"error: -F: No digits were found\n");
        exitAfterOptionCheck(EXIT_FAILURE);
      }
      if(*endptr != '\0') {
        fprintf(stderr,"warning: -F: Futher characters after number: %s\n",endptr);
      }
      if(num > INT_MAX || num < INT_MIN) {
        fprintf(stderr,"error: -F: Numerical result out of range\n");
        exitAfterOptionCheck(EXIT_FAILURE);
      }
      /* strtol() successfully parsed a number */
      if(num < 1) {
        fprintf(stderr,"error: -F: FileFlushInterval should be natural number.\n");
        exitAfterOptionCheck(EXIT_FAILURE);
      }
      NFileFlushInterval = (int)num;
      break;

    case 'e': /* Expert mode (For compatibility)*/
      /*Nothing to do*/
      flagMultiDef = 0;
      break;

    case 's': /* Standard mode */
      flagMultiDef = 0;
      flagStandard = 1;
      break;

    case 'v': /* Print version */
      printVersionRank0();
      MPI_Finalize();
      return 0;

    default: /* '?' */
      printUsageError();
      exitAfterOptionCheck(EXIT_FAILURE);
    }
  }

  /* check the number of arguments */
  if((flagMultiDef==0 && argc-optind<1) || (flagMultiDef==1 && argc-optind<2)) {
    fprintf(stderr,"error: Argument count mismatch\n");
    printUsageError();
    exitAfterOptionCheck(EXIT_FAILURE);
  }

  /* set input filename */
  if(flagMultiDef==0) { /* Original mode */
    strcpy(fileDefList, argv[optind]);
    if(argc-optind>1) {
      flagReadInitPara = 1;
      strcpy(fileInitPara, argv[optind + 1]);
    }
  } else if(flagMultiDef==1) { /* MultiDef mode */
    strcpy(fileDefList, argv[optind+1]);
    if(argc-optind>2) {
      flagReadInitPara = 1;
      strcpy(fileInitPara, argv[optind + 2]);
    }
  }

  if(flagMultiDef==0) { /* Original mode */
    MPI_Comm_dup(MPI_COMM_WORLD,&comm0);
  } else if(flagMultiDef==1) { /* MultiDef mode */
    /* set communicator and change directory */
    initMultiDefMode(nMultiDef,argv[optind],MPI_COMM_WORLD,&comm0);
  }

  MPI_Comm_rank(comm0, &rank0);
  MPI_Comm_size(comm0, &size0);
  StopTimer(10);
  /*
   Standard mode: generating input files
  */
  if (flagStandard == 1) {
    if (rank0 == 0) {
      StdFace_main(fileDefList);
    }
    strcpy(fileDefList, "namelist.def");
  }
  MPI_Barrier(comm0);

  StartTimer(11);
  if(rank0==0) fprintf(stdout,"Start: Read *def files.\n");
  ReadDefFileNInt(fileDefList, comm0);
  if(rank0==0) fprintf(stdout,"End  : Read *def files.\n");
  StopTimer(11);

  StartTimer(12);
  SetMemoryDef();
  StopTimer(12);

  StartTimer(11);
  if(rank0==0) fprintf(stdout,"Start: Read parameters from *def files.\n");
  info = ReadDefFileIdxPara(fileDefList, comm0);
  if (flagMultiDef) {
    int groupFailed = info != 0;
    MPI_Allreduce(&groupFailed, &info, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
  if (info != 0) {
    if (rank0 == 0) free(cFileNameListFile);
    FreeMemoryDef();
    return finalizeInputFailure(&comm0);
  }
  if(rank0==0) fprintf(stdout,"End  : Read parameters from *def files.\n");
  StopTimer(11);
  DumpGCInputAudit();

  if(NProjBF > 0 && AllComplexFlag == 0 && NQPFull > 1) {
    /* The real BackFlow MultiQP path is kept serial for OpenMP stability. */
    omp_set_num_threads(1);
    NThread = 1;
  }

  StartTimer(12);
  if(rank0==0) fprintf(stdout,"Start: Set memories.\n");
  SetMemory(comm0);
  if (FlagGrandCanonical != 0 && GCComponentInit() != GC_MALL_OK) {
    if (rank0 == 0)
      fprintf(stderr, "Error: GC component initialization failed.\n");
    MPI_Abort(comm0, EXIT_FAILURE);
  }
  if(rank0==0) fprintf(stdout,"End  : Set memories.\n");
  StopTimer(12);

  /* split MPI coummunicator */
#ifdef _mpi_use
  StartTimer(10);
  group1 = rank0/NSplitSize;
  MPI_Comm_split(comm0,group1,rank0,&comm1);
  MPI_Comm_size(comm1,&size1);
  MPI_Comm_rank(comm1,&rank1);
  group2 = rank1;
  MPI_Comm_split(comm0,group2,rank0,&comm2);
  MPI_Comm_size(comm2,&size2);
  MPI_Comm_rank(comm2,&rank2);

  if(size0%NSplitSize!=0 && rank0==0) {
    fprintf(stderr,"warning: load imbalance. MPI_size0=%d NSplitSize=%d\n",size0,NSplitSize);
  }
  /*   printf("rank=%d group1=%d rank1=%d rank2=%d size1=%d size2=%d\n", */
  /*      rank,group1,rank1,rank2,size1,size2); */
  StopTimer(10);
#endif

  /* initialize Mersenne Twister */
  init_gen_rand(RndSeed+group1);
  /* get the size of work space for LAPACK and PFAPACK */
  LapackLWork = getLWork_fcmp_dim(NsizeMax); //TBC

  StartTimer(13);
  /* initialize variational parameters */
  if(rank0==0) fprintf(stdout,"Start: Initialize parameters.\n");
  InitParameter(); /* Run parallelly for synchronization of random generator */
  int localInputError = 0;
  if (rank0 == 0) {
    localInputError = (flagReadInitPara && ReadInitParameter(fileInitPara) != 0) ||
                      ReadInputParameters(fileDefList, comm0) != 0;
    /* Validate the effective values after In* overrides, before rescaling
     * or distributing the real wave function. */
    if (!localInputError && NPhononMode > 0) {
      for (int i = 0; i < NPara - NPhononPara; i++) {
        if (!isfinite(creal(Para[i])) || cimag(Para[i]) != 0.0) {
          fprintf(stderr, "Error: electron-phonon coupling requires a finite real "
                  "initial value for electronic parameter %d (got %g, %g).\n",
                  i, creal(Para[i]), cimag(Para[i]));
          localInputError = 1;
          break;
        }
      }
    }
    free(cFileNameListFile);
  }
  /* A failed MultiDef group must stop the job before any group measures.
   * Finalize collectively so the launcher drains the reader's diagnostic. */
  MPI_Allreduce(&localInputError, &info, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (info != 0) {
    freeCalculationMemory(comm0, rank0);
#ifdef _mpi_use
    MPI_Comm_free(&comm2);
    MPI_Comm_free(&comm1);
#endif
    return finalizeInputFailure(&comm0);
  }
  if(rank0==0) fprintf(stdout,"End  : Initialize parameters.\n");
  //[e] add read parameters respectively

  SyncModifiedParameter(comm0);
  StopTimer(13);

  /* initialize variables for quantum projection */
  if(rank0==0) fprintf(stdout,"Start: Initialize variables for quantum projection.\n");
  InitQPWeight();
#ifdef MVMC_ENABLE_FAULT_INJECTION
  GCTestDumpSpinQP(comm0);
#endif
  if(rank0==0) fprintf(stdout,"End  : Initialize variables for quantum projection.\n");
  /* initialize output files */
  if(rank0==0) InitFile(fileDefList, rank0);

  StopTimer(1);

  if(NVMCCalMode==0) {
    StartTimer(2);
    /*-- VMC Parameter Optimization --*/
    if(rank0==0) fprintf(stdout,"Start: Optimize VMC parameters.\n");
    if (VMCParaOpt(comm0, comm1, comm2) != 0) {
      info = EXIT_FAILURE;
    } else if (rank0 == 0) {
      fprintf(stdout,"End  : Optimize VMC parameters.\n");
    }
    StopTimer(2);
  } else if(NVMCCalMode==1) {
    StartTimer(2);
    /*-- VMC Physical Quantity Calculation --*/
    if(rank0==0) fprintf(stdout,"Start: Calculate VMC physical quantities.\n");
    info = VMCPhysCal(comm0, comm1, comm2);
    if(rank0==0) fprintf(stdout,"End  : Calculate VMC physical quantities.\n");
    StopTimer(2);
  } else {
    info=1;
    if(rank0==0) fprintf(stderr,"error: NVMCCalMode must be 0 or 1.\n");
  }

  StopTimer(0);
  ReduceBFProfileCounter(comm0);
  if(rank0==0) {
    if(NVMCCalMode==0) {
      OutputTimerParaOpt();
    } else if(NVMCCalMode==1) {
      OutputTimerPhysCal();
    }
  }

  /* close output files */
  if(rank0==0) CloseFile(rank0);

  freeCalculationMemory(comm0, rank0);

#ifdef _mpi_use
  MPI_Comm_free(&comm2);
  MPI_Comm_free(&comm1);
#endif
  MPI_Comm_free(&comm0);
  /* Report failures from any group through a single process exit. Multiple
   * nonzero exits after MPI_Finalize can hang the Open MPI launcher. */
  int worldRank;
  int localFailed = info != 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &worldRank);
  MPI_Allreduce(&localFailed, &info, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  MPI_Finalize();
  if(rank0==0 && info==0) fprintf(stdout,"Finish calculation.\n");

  return worldRank == 0 ? info : EXIT_SUCCESS;
}

/*-- VMC Parameter Optimization --*/
int VMCParaOpt(MPI_Comm comm_parent, MPI_Comm comm_child1, MPI_Comm comm_child2) {
  int step;
  int info;
  int rank;
  int tmp_i;//DEBUG
  int iprogress;
  MPI_Comm_rank(comm_parent, &rank);

  for(step=0;step<NSROptItrStep;step++) {
    //printf("0 DUBUG make:step=%d TwoSz=%d\n",step,TwoSz);
    if(rank==0){
      OutputTime(step);
      if(NSROptItrStep<20){
        iprogress = (int) (100.0*step/NSROptItrStep);
        printf("Progress of Optimization: %d %%.\n", iprogress);
      }
      else if(step%(NSROptItrStep/20)==0){
        iprogress = (int) (100.0*step/NSROptItrStep);
        printf("Progress of Optimization: %d %%.\n", iprogress);
      }
    }

    StartTimer(20);
    //printf("1 DUBUG make:step=%d \n",step);
    if(iFlgOrbitalGeneral==0){//sz is conserved
      UpdateSlaterElm_fcmp();
    }else{
      UpdateSlaterElm_fsz();
    }
    //printf("2 DUBUG make:step=%d \n",step);
    UpdateQPWeight();
    StopTimer(20);
    StartTimer(3);
#ifdef _DEBUG_DETAIL
    printf("Debug: step %d, MakeSample.\n", step);
#endif
    if(FlagGrandCanonical != 0) {
      VMCMakeSampleGC(comm_child1);
    } else if(NProjBF ==0) {
      if(AllComplexFlag==0){ // real
        StartTimer(69);
#pragma omp parallel for default(shared) private(tmp_i)
        for(tmp_i=0;tmp_i<NQPFull*(2*Nsite)*(2*Nsite);tmp_i++) SlaterElm_real[tmp_i]= creal(SlaterElm[tmp_i]);
#pragma omp parallel for default(shared) private(tmp_i)
        for(tmp_i=0;tmp_i<NQPFull*(Nsize*Nsize+1);tmp_i++)     InvM_real[tmp_i]= creal(InvM[tmp_i]);
        StopTimer(69);
        if(iFlgOrbitalGeneral==0){
          VMCMakeSample_real(comm_child1);
        }else{
          VMCMakeSample_fsz_real(comm_child1);
        }
        StartTimer(69);
#pragma omp parallel for default(shared) private(tmp_i)
        for(tmp_i=0;tmp_i<NQPFull*(Nsize*Nsize+1);tmp_i++)     InvM[tmp_i]      = InvM_real[tmp_i]+0.0*I;
        StopTimer(69);
      }else{// complex
        if(iFlgOrbitalGeneral==0){// sz =0 & complex
          VMCMakeSample(comm_child1);//VMCMakeSample(comm_child1);
        }else{
          VMCMakeSample_fsz(comm_child1);//VMCMakeSample(comm_child1);
        }
      }
    } else if(iFlgOrbitalGeneral==0) {
      if(AllComplexFlag==0){
        StartTimer(69);
#pragma omp parallel for default(shared) private(tmp_i)
        for(tmp_i=0;tmp_i<NQPFull*(2*Nsite)*(2*Nsite);tmp_i++) SlaterElm_real[tmp_i]= creal(SlaterElm[tmp_i]);
#pragma omp parallel for default(shared) private(tmp_i)
        for(tmp_i=0;tmp_i<NQPFull*(Nsize*Nsize+1);tmp_i++)     InvM_real[tmp_i]= creal(InvM[tmp_i]);
        StopTimer(69);
        VMC_BF_MakeSample_real(comm_child1);
        StartTimer(69);
#pragma omp parallel for default(shared) private(tmp_i)
        for(tmp_i=0;tmp_i<NQPFull*(Nsize*Nsize+1);tmp_i++)     InvM[tmp_i]      = InvM_real[tmp_i]+0.0*I;
        StopTimer(69);
      }else{
        VMC_BF_MakeSample(comm_child1);
      }
    } else {
      VMC_BF_MakeSample_fsz(comm_child1);
    }
    StopTimer(3);
    StartTimer(4);
#ifdef _DEBUG_DETAIL
    printf("Debug: step %d, MainCal.\n", step);
#endif
    if(FlagGrandCanonical != 0) {
      VMCMainCalGC(comm_parent, comm_child1);
    } else if(NProjBF ==0) {
      if(iFlgOrbitalGeneral==0){//sz is conserved
        VMCMainCal(comm_parent, comm_child1);
      }else{//fsz
        VMCMainCal_fsz(comm_parent, comm_child1);
      }
    }else if(iFlgOrbitalGeneral==0){
      VMC_BF_MainCal(comm_parent, comm_child1);
    }else{
      VMC_BF_MainCal_fsz(comm_parent, comm_child1);
    }
    StopTimer(4);
    StartTimer(21);
#ifdef _DEBUG_DETAIL
    printf("Debug: step %d, AverageWE.\n", step);
#endif
    WeightAverageWE(comm_parent);
    StartTimer(25);//DEBUG
#ifdef _DEBUG_DETAIL
    printf("Debug: step %d, SROpt.\n", step);
#endif
    //if(AllComplexFlag==0 && iFlgOrbitalGeneral==0){ //real & sz =0
    if(AllComplexFlag==0){ //real
      WeightAverageSROpt_real(comm_parent);
    }else{
      WeightAverageSROpt(comm_parent);
    }
    DumpGCSROpt(step, rank);
#ifdef MVMC_ENABLE_FAULT_INJECTION
    PhononDumpSROpt(step, rank);
#endif
    StopTimer(25);
    PhononCheckAcceptance(comm_child2, rank);
    ReduceCounter(comm_child2);
    StopTimer(21);
    StartTimer(22);
    /* output zvo_out and zvo_var */
    if(rank==0) outputData(0);
    StopTimer(22);

#ifdef _DEBUG_DUMP_SROPTO_STORE
    if(rank==0){
      if(AllComplexFlag==0){ //real & sz=0
      //if(AllComplexFlag==0 && iFlgOrbitalGeneral==0){ //real & sz=0
        for(i=0;i<SROptSize*NVMCSample;i++){
          fprintf(stderr, "DEBUG: SROptO_Store_real[%d]=%lf +I*%lf\n",i,creal(SROptO_Store_real[i]),cimag(SROptO_Store_real[i]));
        }
      }else{
        for(i=0;i<2*SROptSize*NVMCSample;i++){
          fprintf(stderr, "DEBUG: SROptO_Store[%d]=%lf +I*%lf\n",i,creal(SROptO_Store[i]),cimag(SROptO_Store[i]));
        }
      }
    }
#endif

#ifdef _DEBUG_DUMP_SROPTOO
    if(rank==0){
      if(AllComplexFlag==0){ //real
      //if(AllComplexFlag==0 && iFlgOrbitalGeneral==0){ //real & sz=0
        for(i=0;i<(NSRCG==0 ? SROptSize*SROptSize: SROptSize*2);i++){
          fprintf(stderr, "DEBUG: SROptOO_real[%d]=%lf +I*%lf\n",i,creal(SROptOO_real[i]),cimag(SROptOO_real[i]));
        }
        for(i=0;i<SROptSize;i++){
          fprintf(stderr, "DEBUG: SROptHO_real[%d]=%lf +I*%lf\n",i,creal(SROptHO_real[i]),cimag(SROptHO_real[i]));
        }
        for(i=0;i<SROptSize;i++){
          fprintf(stderr, "DEBUG: SROptO_real[%d]=%lf +I*%lf\n",i,creal(SROptO_real[i]),cimag(SROptO_real[i]));
        }
      }else{
        for(i=0;i<(NSRCG==0 ? 2*SROptSize*(2*SROptSize): 2*SROptSize*2);i++){
          fprintf(stderr, "DEBUG: SROptOO[%d]=%lf +I*%lf\n",i,creal(SROptOO[i]),cimag(SROptOO[i]));
        }
        for(i=0;i<2*SROptSize;i++){
          fprintf(stderr, "DEBUG: SROptHO[%d]=%lf +I*%lf\n",i,creal(SROptHO[i]),cimag(SROptHO[i]));
        }
        for(i=0;i<2*SROptSize;i++){
          fprintf(stderr, "DEBUG: SROptO[%d]=%lf +I*%lf\n",i,creal(SROptO[i]),cimag(SROptO[i]));
        }
      }
    }
#endif

    StartTimer(5);
    if(NSRCG!=0){
      info = StochasticOptCG(comm_parent);
    }else{
      info = StochasticOpt(comm_parent);
    }
    //info = StochasticOptDiag(comm_parent);
    StopTimer(5);

#ifdef _DEBUG_DUMP_PARA
    for(int i=0; i<NPara; ++i){
      fprintf(stderr, "DEBUG: Para[%d] = %lf %lf\n", i, creal(Para[i]), cimag(Para[i]));
    }
#endif

    // DEBUG
    // abort();

    if(info!=0) {
      if(rank==0) fprintf(stderr, "Error: StcOpt info=%d step=%d\n",info,step);
      return info;
    }

    StartTimer(23);
    SyncModifiedParameter(comm_parent);
    StopTimer(23);

    if(step >= NSROptItrStep-NSROptItrSmp) {
      StoreOptData(step-(NSROptItrStep-NSROptItrSmp));
    }

    FlushFile(step,rank);
  }

  if(rank==0) OutputTime(NSROptItrStep);
  PhononReportWarnings(rank);

  /* output zqp_opt */
  if(rank==0) {
    fprintf(stdout, "Start: Output opt params.\n");
    OutputOptData();
    fprintf(stdout, "End: Output opt params.\n");
  }

  return 0;
}

/*-- VMC Physical Quantity Calculation --*/
int VMCPhysCal(MPI_Comm comm_parent, MPI_Comm comm_child1, MPI_Comm comm_child2) {
  int ismp, tmp_i;
  int correctedInfo;
  int rank;
  MPI_Comm_rank(comm_parent, &rank);

  if(rank==0) fprintf(stdout, "Start: UpdateSlaterElm.\n");
  StartTimer(20);
  if(iFlgOrbitalGeneral==0){//sz is conserved
    UpdateSlaterElm_fcmp();
  }else{
    UpdateSlaterElm_fsz();
  }
  StopTimer(20);
  if(rank==0) fprintf(stdout, "End  : UpdateSlaterElm.\n");

  if (NLanczosMode == 1 && NLanczosEstimatorMode == 1 &&
      AllComplexFlag == 0) {
#pragma omp parallel for default(shared) private(tmp_i)
    for (tmp_i = 0;
         tmp_i < NQPFull * (2 * Nsite) * (2 * Nsite); ++tmp_i) {
      SlaterElm_real[tmp_i] = creal(SlaterElm[tmp_i]);
    }
  }

  SamplerRepairInit(comm_parent);
  if(rank==0) fprintf(stdout, "Start: Sampling.\n");
  for(ismp=0;ismp<NDataQtySmp;ismp++) {
    if(rank==0) OutputTime(ismp);
    SamplerRepairSetBin(ismp);
    FlushFile(0,rank);
    InitFilePhysCal(ismp, rank);
    if (NLanczosMode == 1 && NLanczosEstimatorMode == 1) {
      correctedInfo = FlagLsExplicit
          ? RunPowerLanczosIndependent(
                ismp + NDataIdxStart, comm_parent, comm_child1)
          : FlagGrandCanonical != 0
                ? RunPowerLanczosGC(ismp + NDataIdxStart, comm_parent,
                                    comm_child1)
                : RunPowerLanczosStabilized(
                      ismp + NDataIdxStart, comm_parent, comm_child1);
      CloseFilePhysCal(rank);
      if (correctedInfo != 0) return correctedInfo;
      continue;
    }
    StartTimer(3);
    if(FlagGrandCanonical != 0) {
      VMCMakeSampleGC(comm_child1);
    } else if(NProjBF ==0) {
      //if(AllComplexFlag==0 && iFlgOrbitalGeneral==0){//real & sz=0
      if(AllComplexFlag==0){//real
        // only for real TBC
        StartTimer(69);
#pragma omp parallel for default(shared) private(tmp_i)
        for(tmp_i=0;tmp_i<NQPFull*(2*Nsite)*(2*Nsite);tmp_i++) SlaterElm_real[tmp_i]= creal(SlaterElm[tmp_i]);
#pragma omp parallel for default(shared) private(tmp_i)
        for(tmp_i=0;tmp_i<NQPFull*(Nsize*Nsize+1);tmp_i++)     InvM_real[tmp_i]= creal(InvM[tmp_i]);
        StopTimer(69);
        // SlaterElm_real will be used in CalculateMAll, note that SlaterElm will not change before SR
        if(iFlgOrbitalGeneral==0){
          VMCMakeSample_real(comm_child1);
        }else{
          VMCMakeSample_fsz_real(comm_child1);
        }
        // only for real TBC
        StartTimer(69);
#pragma omp parallel for default(shared) private(tmp_i)
        for(tmp_i=0;tmp_i<NQPFull*(Nsize*Nsize+1);tmp_i++)     InvM[tmp_i]      = InvM_real[tmp_i]+0.0*I;
        StopTimer(69);
        // only for real TBC
      }else{
        if(iFlgOrbitalGeneral==0){
          VMCMakeSample(comm_child1);
        }else{
          VMCMakeSample_fsz(comm_child1);
        }
      }
    }else if(iFlgOrbitalGeneral==0){ // NProjBF != 0
      if(AllComplexFlag==0){
        StartTimer(69);
#pragma omp parallel for default(shared) private(tmp_i)
        for(tmp_i=0;tmp_i<NQPFull*(2*Nsite)*(2*Nsite);tmp_i++) SlaterElm_real[tmp_i]= creal(SlaterElm[tmp_i]);
#pragma omp parallel for default(shared) private(tmp_i)
        for(tmp_i=0;tmp_i<NQPFull*(Nsize*Nsize+1);tmp_i++)     InvM_real[tmp_i]= creal(InvM[tmp_i]);
        StopTimer(69);
        VMC_BF_MakeSample_real(comm_child1);
        StartTimer(69);
#pragma omp parallel for default(shared) private(tmp_i)
        for(tmp_i=0;tmp_i<NQPFull*(Nsize*Nsize+1);tmp_i++)     InvM[tmp_i]      = InvM_real[tmp_i]+0.0*I;
        StopTimer(69);
      }else{
        VMC_BF_MakeSample(comm_child1);
      }
    }else{
      VMC_BF_MakeSample_fsz(comm_child1);
    }

    StopTimer(3);
    StartTimer(4);
    if(rank==0) fprintf(stdout, "End  : Sampling.\n");

    if(rank==0) fprintf(stdout, "Start: Main calculation.\n");
    if(FlagGrandCanonical != 0) {
      VMCMainCalGC(comm_parent, comm_child1);
    } else if(NProjBF ==0) {
      if(iFlgOrbitalGeneral==0){
        VMCMainCal(comm_parent, comm_child1);
      }else{
        VMCMainCal_fsz(comm_parent, comm_child1);
      }
    }else if(iFlgOrbitalGeneral==0){
      VMC_BF_MainCal(comm_parent, comm_child1);
    }else{
      VMC_BF_MainCal_fsz(comm_parent, comm_child1);
    }
    if(rank==0) fprintf(stdout, "End  : Main calculation.\n");
    StopTimer(4);
    StartTimer(21);

    WeightAverageWE(comm_parent);
    if(FlagLanczosGuide) WeightAverageNearZeroGuide(comm_parent);
    const size_t lanczosSampleCount = WeightAverageGreenFunc(comm_parent);
    PhononCheckAcceptance(comm_child2, rank);
    ReduceCounter(comm_child2);

    StopTimer(21);
    StartTimer(22);
    /* output zvo_out and green functions */
    if(rank==0) outputData(lanczosSampleCount);
    CloseFilePhysCal(rank);

    StopTimer(22);
    StopTimer(5);
  }

  SamplerRepairFinalize();
  if(rank==0) OutputTime(NDataQtySmp);
  PhononReportWarnings(rank);

  return 0;
}


static void outputData(size_t lanczosSampleCount) {
  int i, k, offset;
  int lanczosStatus;

  /* zvo_out.dat */
//[s] MERGE BY TM
 // fprintf(FileOut, "% .18e % .18e % .18e \n", Etot, Etot2, (Etot2 - Etot*Etot)/(Etot*Etot));
 //   fprintf(FileOut, "% .18e % .18e  % .18e % .18e \n", creal(Etot),cimag(Etot), creal(Etot2), creal((Etot2 - Etot*Etot)/(Etot*Etot)));
   fprintf(FileOut, "% .18e % .18e  % .18e % .18e %.18e %.18e\n", creal(Etot),cimag(Etot), creal(Etot2), creal((Etot2 - Etot*Etot)/(Etot*Etot)),creal(Sztot),creal(Sztot2));
   if(FlagGrandCanonical != 0 && FileGC != NULL) {
     fprintf(FileGC, "% .18e % .18e % .18e\n",
             creal(Ntot), creal(Ntot2), creal(Ntot2 - Ntot*Ntot));
     fflush(FileGC);
   }
  // fprintf(FileOut, "% .18e % .18e % .18e \n", Etot, Etot2, (Etot2 - Etot*Etot)/(Etot*Etot));
 // fprintf(FileOut, "% .18e % .18e  % .18e % .18e \n", creal(Etot), cimag(Etot), creal(Etot2),
 //         creal((Etot2 - Etot * Etot) / (Etot * Etot)));
//[e] MERGE BY TM

  /* zvo_var.dat */
  if (FlagBinary == 0) { /* formatted output*/
    fprintf(FileVar, "% .18e % .18e 0.0 % .18e % .18e 0.0 ", creal(Etot), cimag(Etot), creal(Etot2), cimag(Etot2));
    for (i = 0; i < NPara; i++) fprintf(FileVar, "% .18e % .18e 0.0 ", creal(Para[i]), cimag(Para[i]));
    fprintf(FileVar, "\n");
    //for(i=0;i<NPara;i++)  printf("DEBUG:i=%d: % .18e % .18e  \n",i, creal(Para[i]),cimag(Para[i]));
  } else { /* binary output */
    fwrite(Para, sizeof(*Para), NPara, FileVar);
  }

  if (NVMCCalMode == 1) {
    /* zvo_phonon_x.dat, zvo_xinj.dat, zvo_xixj.dat */
    PhononOutputData();
    /* zvo_cisajs.dat */
    if (NCisAjs > 0) {
      for (i = 0; i < NCisAjs; i++)
        fprintf(FileCisAjs, "%d %d %d %d % .18e  % .18e \n", CisAjsIdx[i][0], CisAjsIdx[i][1], CisAjsIdx[i][2],
                CisAjsIdx[i][3], creal(PhysCisAjs[i]), cimag(PhysCisAjs[i]));
      fprintf(FileCisAjs, "\n");
    }
    /* zvo_cisajscktaltex.dat */
    if (NCisAjsCktAlt > 0) {
      for (i = 0; i < NCisAjsCktAlt; i++)
        fprintf(FileCisAjsCktAlt, "% .18e  % .18e ", creal(PhysCisAjsCktAlt[i]), cimag(PhysCisAjsCktAlt[i]));
      fprintf(FileCisAjsCktAlt, "\n");
    }

    /* zvo_cisajscktalt.dat */
    if (NCisAjsCktAltDC > 0) {
      for (i = 0; i < NCisAjsCktAltDC; i++) {
        fprintf(FileCisAjsCktAltDC, "%d %d %d %d %d %d %d %d % .18e % .18e\n",
                CisAjsCktAltDCIdx[i][0], CisAjsCktAltDCIdx[i][1], CisAjsCktAltDCIdx[i][2], CisAjsCktAltDCIdx[i][3],
                CisAjsCktAltDCIdx[i][4], CisAjsCktAltDCIdx[i][5], CisAjsCktAltDCIdx[i][6], CisAjsCktAltDCIdx[i][7],
                creal(PhysCisAjsCktAltDC[i]), cimag(PhysCisAjsCktAltDC[i]));
      }
      fprintf(FileCisAjsCktAltDC, "\n");
    }

    /* zvo_twist.dat */
    if (NTwist > 0) {
      for (i = 0; i < NTwist; i++){
        fprintf(FileTwist, "%.18e  %.18e  %.18e  %.18e \n", creal(PhysTwist[i]), cimag(PhysTwist[i]),cabs(PhysTwist[i]),carg(PhysTwist[i]));
        //fprintf(FileTwist, "% .18e  % .18e \n", creal(PhysTwist[i]), cimag(PhysTwist[i]));
      }
    }

    /* zvo_NBodyG.dat */
    if (NNBodyG > 0) {
      for (i = 0; i < NNBodyG; i++) {
        fprintf(FileNBodyG, "%d", NBodyGN[i]);
        offset = NBodyGOffset[i];
        for (k = 0; k < NBodyGN[i]; k++) {
          fprintf(FileNBodyG, " %d %d %d %d",
                  NBodyGIdx[offset+k][0], NBodyGIdx[offset+k][1],
                  NBodyGIdx[offset+k][2], NBodyGIdx[offset+k][3]);
        }
        fprintf(FileNBodyG, " % .18e  % .18e\n",
                creal(PhysNBodyG[i]), cimag(PhysNBodyG[i]));
      }
      fprintf(FileNBodyG, "\n");
    }

    if (NAnomalousG > 0) {
      for (i = 0; i < NAnomalousG; i++) {
        fprintf(FileAnomalousG,
                "%d %d %d %d %d % .18e % .18e\n",
                AnomalousG[i][0], AnomalousG[i][1], AnomalousG[i][2],
                AnomalousG[i][3], AnomalousG[i][4],
                creal(PhysAnomalousG[i]), cimag(PhysAnomalousG[i]));
      }
      fprintf(FileAnomalousG, "\n");
    }

    if (NLanczosMode > 0 && NLanczosEstimatorMode == 0) {
      if (NLanczosStep == 1) {
      if (FlagLanczosGuide) {
        fprintf(FileNZGuide,
                "% .18e % .0f % .0f % .0f % .0f % .18e % .18e % .18e % .18e\n",
                DLanczosGuideEps,
                NearZeroGuideStat[NZG_SAMPLES],
                NearZeroGuideStat[NZG_FLOORED],
                NearZeroGuideStat[NZG_EXACT_ZERO],
                NearZeroGuideStat[NZG_NUMERIC_SKIPPED],
                NearZeroGuideStat[NZG_SUM_W],
                NearZeroGuideStat[NZG_SUM_W2],
                NearZeroGuideStat[NZG_MIN_W],
                NearZeroGuideStat[NZG_MAX_RATIO]);
        if(NearZeroGuideStat[NZG_EXACT_ZERO] != 0.0 ||
           NearZeroGuideStat[NZG_NUMERIC_SKIPPED] != 0.0) {
          fprintf(stderr,
                  "warning: near-zero guide bin has %.0f exact-zero and "
                  "%.0f numerical-skip samples; do not use its Lanczos "
                  "moments\n",
                  NearZeroGuideStat[NZG_EXACT_ZERO],
                  NearZeroGuideStat[NZG_NUMERIC_SKIPPED]);
        }
      }
      if (AllComplexFlag == 0) { //real
        lanczosStatus = PhysCalLanczos_real(
          QQQQ_real, QCisAjsQ_real, QCisAjsCktAltQ_real, QCisAjsCktAltQDC_real,
          NLSHam, Nsite, NCisAjs, NCisAjs, iOneBodyGIdx, CisAjsIdx, NCisAjsCktAlt, NCisAjsCktAltDC, CisAjsCktAltDCIdx,
          NLanczosMode, lanczosSampleCount, FileLS, FileLSQQQQ, FileLSQCisAjsQ, FileLSQCisAjsCktAltQ,
          FileLSCisAjs, FileLSCisAjsCktAlt, FileLSCisAjsCktAltDC);
      }else { //complex
        lanczosStatus = PhysCalLanczos_fcmp(
          QQQQ, QCisAjsQ, QCisAjsCktAltQ, QCisAjsCktAltQDC,
          NLSHam, Nsite, NCisAjs, NCisAjs, iOneBodyGIdx, CisAjsIdx, NCisAjsCktAlt, NCisAjsCktAltDC, CisAjsCktAltDCIdx,
          NLanczosMode, lanczosSampleCount, FileLS, FileLSQQQQ, FileLSQCisAjsQ, FileLSQCisAjsCktAltQ,
          FileLSCisAjs, FileLSCisAjsCktAlt, FileLSCisAjsCktAltDC);
      }
      if (lanczosStatus != 0) {
        /* Preserve the ordinary measurements already written for this bin. */
        fflush(NULL);
        MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
      }
      } else {
        Lanczos2Result lanczos2Result = {0};
        Lanczos2SolveStatus lanczos2Status;
        if (AllComplexFlag == 0) {
          lanczos2Status = WriteLanczos2OutputReal(
              FileLS2, FileLS2Moment, LS2Moment_real,
              LS2MomentBasisShift, &lanczos2Result);
        } else {
          lanczos2Status = WriteLanczos2OutputComplex(
              FileLS2, FileLS2Moment, LS2Moment,
              LS2MomentBasisShift, &lanczos2Result);
        }
        if (lanczos2Status != LANCZOS2_SOLVE_OK) {
          fprintf(stderr, "Error: Lanczos2 output failed: %s (LAPACK info=%d).\n",
                  Lanczos2SolveError(lanczos2Status),
                  lanczos2Result.lapackInfo);
          MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
        }
      }
    }
  }
  return;
}

void printUsageError() {
  fprintf(stderr,"Usage: vmc.out [option] NameListFile [OptParaFile]\n");
  fprintf(stderr,"       vmc.out -m N [option] [--] DirListFile NameListFile [OptParaFile]\n");
  return;
}

void printOption() {
  fprintf(stderr,"  -b     binary mode\n");
  fprintf(stderr,"  -m N   multiDef mode\n");
  fprintf(stderr,"  -o     optTrans mode\n");
  fprintf(stderr,"  -F N   set interval of file flush\n");
  fprintf(stderr,"  -s     Standard mode\n");
  fprintf(stderr,"  -e     Expert mode\n");
  fprintf(stderr,"  -h     show this message\n");
  fprintf(stderr,"  -v, --version  print version\n");
  return;
}

/* Print the version once, also in a run with MPI */
void printVersionRank0() {
  int rank=0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  if(rank==0) MVMC_PrintVersion();
  return;
}

/* This function splits MPI communicator, reads DirName from fileDirList,
   and change current working directory */
void initMultiDefMode(int nMultiDef, char *fileDirList, MPI_Comm comm_parent, MPI_Comm *comm_child1) {
  char dirName[D_FileNameMax];
  char *dirNameList = NULL;
  FILE *fp;
  int i;
  int info=0, anyError=0;

  int rank, size;
  int group1, group2, rank1;
  int div, mod, threshold;
  MPI_Comm comm_child2;

  MPI_Comm_rank(comm_parent, &rank);
  MPI_Comm_size(comm_parent, &size);

  /* Validate before division, communicator splitting, or allocation. */
  if(nMultiDef<=0 || size<nMultiDef) {
    if (rank == 0) {
      fprintf(stderr,"error: -m: N must be between 1 and MPI size (%d).\n",size);
      fflush(stderr);
    }
    /* All ranks parsed the same command line. Finalize normally so the
     * launcher drains stderr. A single failing rank supplies the job status. */
    MPI_Finalize();
    exit(rank == 0 ? EXIT_FAILURE : EXIT_SUCCESS);
  } else if(size%nMultiDef!=0) {
    if(rank==0) fprintf(stderr,"warning: load imbalance. MPI_size=%d nMultiDef=%d\n",size,nMultiDef);
  }

  /* split MPI communicator */
  div = size / nMultiDef;
  mod = size % nMultiDef;
  threshold = mod ? (div+1)*mod : 0;
  if(rank < threshold) {
    group1 = rank / (div+1);
  } else {
    group1 = mod + (rank-threshold)/div;
  }
  MPI_Comm_split(comm_parent,group1,rank,comm_child1);
  MPI_Comm_rank((*comm_child1), &rank1);
  group2 = rank1;
  MPI_Comm_split(comm_parent,group2,rank,&comm_child2);

  /* read fileDirList (only at rank=0 process) */
  if(rank==0) {
    if((size_t)nMultiDef > SIZE_MAX / D_FileNameMax) {
      fprintf(stderr,"error: -m: directory list size overflows size_t.\n");
      info=1;
    } else {
      dirNameList = calloc((size_t)nMultiDef, D_FileNameMax);
      if(dirNameList == NULL) {
        fprintf(stderr,"error: -m: cannot allocate directory list.\n");
        info=1;
      }
    }
    if(info==0) {
      if( (fp=fopen(fileDirList, "r")) != NULL ) {
        for(i=0;i<nMultiDef;i++) {
          char *name = dirNameList + (size_t)i*D_FileNameMax;
          size_t length=0;
          int ch;
          /* Keep the whitespace-separated format, with room for the NUL. */
          do {
            ch=fgetc(fp);
          } while(ch!=EOF && isspace((unsigned char)ch));
          if(ch==EOF) {
            fprintf(stderr,"error: %s is incomplete or unreadable.\n",fileDirList);
            info=1;
            break;
          }
          while(ch!=EOF && !isspace((unsigned char)ch)) {
            if(length==D_FileNameMax-1) {
              fprintf(stderr,"error: -m: directory name is too long (maximum %d bytes).\n",
                      D_FileNameMax-1);
              info=1;
              break;
            }
            name[length++]=(char)ch;
            ch=fgetc(fp);
          }
          if(info!=0) break;
          if(ferror(fp)) {
            fprintf(stderr,"error: cannot read DirListFile.\n");
            info=1;
            break;
          }
        }
        fclose(fp);
      } else {
        fprintf(stderr,"error: DirListFile does not exist or cannot be opened.\n");
        info=1;
      }
    }
  }

  /* Every rank must know the read/allocation result before any scatter. */
  MPI_Bcast(&info,1,MPI_INT,0,comm_parent);
  if(info!=0) {
    free(dirNameList);
    MPI_Abort(comm_parent,EXIT_FAILURE);
    exit(EXIT_FAILURE);
  }

  if(group2==0) { /* rank1==0 */
    /* scatter and broadcast dirName */
#ifdef _mpi_use
    MPI_Scatter(dirNameList,D_FileNameMax,MPI_CHAR,dirName,D_FileNameMax,MPI_CHAR,0,comm_child2);
#else
    memcpy(dirName, dirNameList, D_FileNameMax);
#endif

    /* change current working directory */
    if( chdir(dirName) != 0) {
      /* error handle */
      fprintf(stderr,"error: chdir(): %s: ",dirName);
      perror("");
      info=1;
    }
  }
  free(dirNameList);

  /* A failure on any group root must stop all groups before input reading. */
  MPI_Allreduce(&info,&anyError,1,MPI_INT,MPI_MAX,comm_parent);
  MPI_Comm_free(&comm_child2);
  if(anyError!=0) {
    MPI_Abort(comm_parent,EXIT_FAILURE);
    exit(EXIT_FAILURE);
  }
  return;
}
