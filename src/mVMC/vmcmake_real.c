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
 * make sample
 *-------------------------------------------------------------
 * by Satoshi Morita
 *-------------------------------------------------------------*/
#include "vmcmake_real.h"
#ifndef _SRC_VMCMAKE_REAL
#define _SRC_VMCMAKE_REAL

#include "global.h"
#include "slater.h"
#include "matrix.h"
#include "pfupdate_real.h"
#include "qp_real.h"
#include "splitloop.h"
#include "vmcmake.h"
#include "rbm.h"
#include "near_zero_guide.h"

#ifdef _pf_block_update
// Block-update extension.
#include "../pfupdates/pf_interface.h"
#endif

/* Log of the square-root sampling weight without the correlation factor:
 * log|<phi|L|x>| in the legacy path, or
 * log max(|P|, sqrt(eps) A) with the near-zero guide. */
static double logSamplingWeightPf_real(double *const pfM, const int qpStart,
                                       const int qpEnd, MPI_Comm comm) {
  if (FlagLanczosGuide) {
    NearZeroGuide guide;
    if (NearZeroGuideEvaluate(QPFullWeight, pfM, qpStart, qpEnd,
                              LanczosGuideSqrtEps, comm, &guide) != 0) {
      fprintf(stderr,
              "Error: near-zero guide evaluation failed in "
              "VMCMakeSample_real.\n");
      MPI_Abort(comm, EXIT_FAILURE);
    }
    return guide.log_guide;
  }
  return CalculateLogIP_real(pfM, qpStart, qpEnd, comm);
}

void VMCMakeSample_real(MPI_Comm comm) {
  int outStep, nOutStep;
  int inStep, nInStep;
  UpdateType updateType;
  int mi, mj, ri, rj, s, t, i;
  int nAccept = 0;
  int recomputeInfo = 0;
  int accepted, rebuiltAccepted;
  double uniform;
  int sample;

  double logIpOld, logIpNew; /* logarithm of inner product <phi|L|x> */ // is this ok ? TBC
  int projCntNew[NProj > 0 ? NProj : 1];
  double complex rbmCntNew[
      NRBM_PhysLayerIdx + Nneuron > 0 ? NRBM_PhysLayerIdx + Nneuron : 1];
  double pfMNew_real[NQPFull];
  double x, w; // TBC x will be complex number

  int qpStart, qpEnd;
  int rejectFlag;
  int rank, size;
  MPI_Comm_size(comm, &size);
  MPI_Comm_rank(comm, &rank);

  SplitLoop(&qpStart, &qpEnd, NQPFull, rank, size);


  StartTimer(30);
  if (BurnFlag == 0) {
    makeInitialSample(TmpEleIdx, TmpEleCfg, TmpEleNum, TmpEleProjCnt,
                      qpStart, qpEnd, comm);
    if (FlagRBM) MakeRBMCnt(TmpRBMCnt, TmpEleNum);
  } else {
    copyFromBurnSample(TmpEleIdx, TmpEleCfg, TmpEleNum, TmpEleProjCnt);
    if (FlagRBM) MakeRBMCnt(TmpRBMCnt, TmpEleNum);
  }

#ifdef _pf_block_update
  /* PfM and InvM use local QP indices; SlaterElm uses global indices. */
  const int qpNum = qpEnd - qpStart;
  void *pfOrbital[qpNum > 0 ? qpNum : 1];
  void *pfUpdator[qpNum > 0 ? qpNum : 1];
  // Read block size from input.
  const char *optBlockSize = getenv("VMC_BLOCK_UPDATE_SIZE");
  if (optBlockSize)
    NBlockUpdateSize = atoi(optBlockSize);
  // Fall back to default if input is invalid.
  if (NBlockUpdateSize < 1 || NBlockUpdateSize > 100)
    if (NExUpdatePath == 0)
      NBlockUpdateSize = 2;
    else
      NBlockUpdateSize = 20;

  // Set one universal EleSpn.
  for (mi=0; mi<Ne;  mi++) EleSpn[mi] = 0;
  for (mi=Ne;mi<Ne*2;mi++) EleSpn[mi] = 1;
  // Initialize.
  updated_tdi_v_init_d(qpNum, Nsite, Nsite2, Nsize,
                       SlaterElm_real + (size_t)qpStart*Nsite2*Nsite2, Nsite2*Nsite2,
                       InvM_real, Nsize*Nsize,
                       TmpEleIdx, EleSpn,
                       NBlockUpdateSize,
                       pfUpdator, pfOrbital);
  updated_tdi_v_get_pfa_d(qpNum, PfM_real, pfUpdator);
#else
  recomputeInfo = CalculateMAll_real(TmpEleIdx, qpStart, qpEnd);
#endif
  // printf("DEBUG: maker1: PfM=%lf\n",creal(PfM[0]));
  logIpOld = logSamplingWeightPf_real(PfM_real, qpStart, qpEnd, comm);

  if (!isfinite(logIpOld)) {
    const double beforeRemake = logIpOld;
    SamplerRepairCurrent(-1, -1, 0, logIpOld, logIpOld, "remake-initial");
    if (rank == 0) fprintf(stderr, "waring: VMCMakeSample remakeSample logIpOld=%e\n", creal(logIpOld)); //TBC
    makeInitialSample(TmpEleIdx, TmpEleCfg, TmpEleNum, TmpEleProjCnt,
                      qpStart, qpEnd, comm);
    if (FlagRBM) MakeRBMCnt(TmpRBMCnt, TmpEleNum);
#ifdef _pf_block_update
    // Clear and reinitialize.
    updated_tdi_v_free_d(qpNum, pfUpdator, pfOrbital);
    updated_tdi_v_init_d(qpNum, Nsite, Nsite2, Nsize,
                         SlaterElm_real + (size_t)qpStart*Nsite2*Nsite2, Nsite2*Nsite2,
                         InvM_real, Nsize*Nsize,
                         TmpEleIdx, EleSpn,
                         NBlockUpdateSize,
                         pfUpdator, pfOrbital);
    updated_tdi_v_get_pfa_d(qpNum, PfM_real, pfUpdator);
#else
    recomputeInfo = CalculateMAll_real(TmpEleIdx, qpStart, qpEnd);
#endif
    //printf("DEBUG: maker2: PfM=%lf\n",creal(PfM[0]));
    logIpOld = logSamplingWeightPf_real(PfM_real, qpStart, qpEnd, comm);
    SamplerRepairCurrent(-1, -1, 0, beforeRemake, logIpOld, "check-after-remake");
    BurnFlag = 0;
  }
  SamplerRepairRequireCurrent(logIpOld, recomputeInfo, "abort-initial");
  StopTimer(30);
  SamplerRepairRecompute();
  PhononSamplerBegin(TmpEleNum, comm);

  nOutStep = (BurnFlag == 0) ? NVMCWarmUp + NVMCSample : NVMCSample + 1;
  nInStep = NVMCInterval * Nsite;

  for (i = 0; i < Counter_max; i++) Counter[i] = 0;  /* reset counter */

  for (outStep = 0; outStep < nOutStep; outStep++) {
    /* phonon coordinates first, then the electrons at fixed coordinates */
    PhononSamplerSweep(TmpEleNum);
    for (inStep = 0; inStep < nInStep; inStep++) {

      updateType = getUpdateType(NExUpdatePath);

      if (updateType == HOPPING || updateType == SPINHOPPING) { /* hopping or spin hopping */
        Counter[0]++;

        StartTimer(31);
        switch(updateType){
          case HOPPING:
            makeCandidate_hopping(&mi, &ri, &rj, &s, &rejectFlag, TmpEleIdx, TmpEleCfg);
            break;
          case SPINHOPPING:
            makeCandidate_spin_hopping(&mi, &ri, &rj, &s, &rejectFlag, TmpEleIdx, TmpEleCfg);
            break;
          default:
            if (rank == 0) fprintf(stderr, "error: strange updateType \n");
            exit(1);
        }
        StopTimer(31);

        if (rejectFlag) continue;

        StartTimer(32);
        StartTimer(60);
        /* The mi-th electron with spin s hops to site rj */
        updateEleConfig(mi, ri, rj, s, TmpEleIdx, TmpEleCfg, TmpEleNum);
        UpdateProjCnt(ri, rj, s, projCntNew, TmpEleProjCnt, TmpEleNum);
        if (FlagRBM) {
          UpdateRBMCnt(ri, rj, s, rbmCntNew, TmpRBMCnt, TmpEleNum);
        }
        StopTimer(60);

        StartTimer(61);
#ifdef _pf_block_update
        updated_tdi_v_push_d(qpNum, rj+s*Nsite, mi+s*Ne, 1, pfUpdator);
        updated_tdi_v_get_pfa_d(qpNum, pfMNew_real, pfUpdator);
#else
        //CalculateNewPfM2(mi,s,pfMNew,TmpEleIdx,qpStart,qpEnd);
        CalculateNewPfM2_real(mi, s, pfMNew_real, TmpEleIdx, qpStart, qpEnd);
#endif
        //printf("DEBUG: out %d in %d pfMNew=%lf \n",outStep,inStep,creal(pfMNew[0]));
        StopTimer(61);

        StartTimer(62);
        /* calculate inner product <phi|L|x> */
        //logIpNew = CalculateLogIP_fcmp(pfMNew,qpStart,qpEnd,comm);
        logIpNew = logSamplingWeightPf_real(pfMNew_real, qpStart, qpEnd, comm);
        StopTimer(62);

        /* Metroplis */
        x = LogProjRatio(projCntNew, TmpEleProjCnt);
        if (FlagRBM) {
          x += creal(LogRBMRatio(rbmCntNew, TmpRBMCnt));
        }
        if (NPhononMode > 0) x += PhononSamplerHopLogRatio(ri, rj);
        w = exp(2.0 * (x + (logIpNew - logIpOld)));
        uniform = genrand_real2();
        if (NPhononMode > 0) {
          /* Compare in log space: a large finite ratio is accepted even
           * when exp() overflows. */
          const double logW = 2.0 * (x + (logIpNew - logIpOld));
          accepted = isfinite(logW) && log(uniform) < logW;
        } else {
          accepted = Sr.enabled ? SamplerRepairLogAccept(logIpOld, logIpNew, x, uniform)
                                : (isfinite(w) && w > uniform);
        }
        SamplerRepairProposal(outStep, inStep, 1, logIpOld, logIpNew, x, w, accepted);

        if (accepted) { /* provisional accept; commit counts only after recovery */
          rebuiltAccepted = 0;
          SamplerRepairAcceptPre(pfMNew_real);
          StartTimer(63);
#ifdef _pf_block_update
          // Inv already updated. Only need to get PfM again.
          updated_tdi_v_get_pfa_d(qpNum, PfM_real, pfUpdator);
#else
          // UpdateMAll will change SlaterElm, InvM (including PfM)
          UpdateMAll_real(mi, s, TmpEleIdx, qpStart, qpEnd);
          //            UpdateMAll(mi,s,TmpEleIdx,qpStart,qpEnd);
#endif
          StopTimer(63);
          if (SamplerRepairAcceptPost(TmpEleIdx, qpStart, qpEnd)) {
            logIpNew = logSamplingWeightPf_real(PfM_real, qpStart, qpEnd, comm);
          }
          if (Sr.enabled && !isfinite(logIpNew)) {
            Sr.out_step = outStep; Sr.in_step = inStep; Sr.move = 1;
            accepted = SamplerRepairResolveAccepted(TmpEleIdx, TmpEleCfg, TmpEleNum,
                mi, -1, ri, rj, s, 1, qpStart, qpEnd, comm,
                &logIpNew, &logIpOld);
            rebuiltAccepted = 1;
            nAccept = 0; /* recovery rebuilt the current inverse from scratch */
          }

          if (accepted) {
            for (i = 0; i < NProj; i++) TmpEleProjCnt[i] = projCntNew[i];
            if (FlagRBM) {
              for (i = 0; i < NRBM_PhysLayerIdx + Nneuron; i++) {
                TmpRBMCnt[i] = rbmCntNew[i];
              }
            }
            logIpOld = logIpNew;
            if (!rebuiltAccepted) nAccept++;
            if (NPhononMode > 0) PhononSamplerHopCommit(ri, rj);
            if (Sr.logging) Sr.accepts++;
            Counter[1]++;
          }
        } else { /* reject */
#ifdef _pf_block_update
          StartTimer(61);
          updated_tdi_v_pop_d(qpNum, 0, pfUpdator);
          StopTimer(61);
#endif
          revertEleConfig(mi, ri, rj, s, TmpEleIdx, TmpEleCfg, TmpEleNum);
        }
        StopTimer(32);

      } else if (updateType == EXCHANGE) { /* exchange */
        Counter[2]++;

        StartTimer(31);
        makeCandidate_exchange(&mi, &ri, &rj, &s, &rejectFlag,
                               TmpEleIdx, TmpEleCfg, TmpEleNum);
        StopTimer(31);

        if (rejectFlag) continue;

        StartTimer(33);
        StartTimer(65);

        /* The mi-th electron with spin s exchanges with the electron on site rj with spin 1-s */
        t = 1 - s;
        mj = TmpEleCfg[rj + t * Nsite];

        /* The mi-th electron with spin s hops to rj */
        updateEleConfig(mi, ri, rj, s, TmpEleIdx, TmpEleCfg, TmpEleNum);
        UpdateProjCnt(ri, rj, s, projCntNew, TmpEleProjCnt, TmpEleNum);
        if (FlagRBM) {
          UpdateRBMCnt(ri, rj, s, rbmCntNew, TmpRBMCnt, TmpEleNum);
        }
        /* The mj-th electron with spin t hops to ri */
        updateEleConfig(mj, rj, ri, t, TmpEleIdx, TmpEleCfg, TmpEleNum);
        UpdateProjCnt(rj, ri, t, projCntNew, projCntNew, TmpEleNum);
        if (FlagRBM) {
          UpdateRBMCnt(rj, ri, t, rbmCntNew, rbmCntNew, TmpEleNum);
        }

        StopTimer(65);
        StartTimer(66);

#ifdef _pf_block_update
        updated_tdi_v_push_pair_d(qpNum,
                                  rj+s*Nsite, mi+s*Ne,
                                  ri+t*Nsite, mj+t*Ne,
                                  1, pfUpdator);
        updated_tdi_v_get_pfa_d(qpNum, pfMNew_real, pfUpdator);
#else
        CalculateNewPfMTwo2_real(mi, s, mj, t, pfMNew_real, TmpEleIdx, qpStart, qpEnd);
#endif
        StopTimer(66);
        StartTimer(67);

        /* calculate inner product <phi|L|x> */
        logIpNew = logSamplingWeightPf_real(pfMNew_real, qpStart, qpEnd, comm);

        StopTimer(67);

        /* Metroplis */
        x = LogProjRatio(projCntNew, TmpEleProjCnt);
        if (FlagRBM) {
          x += creal(LogRBMRatio(rbmCntNew, TmpRBMCnt));
        }
        w = exp(2.0 * (x + (logIpNew - logIpOld))); //TBC
        uniform = genrand_real2();
        accepted = Sr.enabled ? SamplerRepairLogAccept(logIpOld, logIpNew, x, uniform)
                              : (isfinite(w) && w > uniform);
        SamplerRepairProposal(outStep, inStep, 2, logIpOld, logIpNew, x, w, accepted);

        if (accepted) { /* provisional accept; commit counts only after recovery */
          rebuiltAccepted = 0;
          SamplerRepairAcceptPre(pfMNew_real);
          StartTimer(68);
#ifdef _pf_block_update
          // Inv already updated. Only need to get PfM again.
          updated_tdi_v_get_pfa_d(qpNum, PfM_real, pfUpdator);
#else
          UpdateMAllTwo_real(mi, s, mj, t, ri, rj, TmpEleIdx, qpStart, qpEnd);
#endif
          StopTimer(68);
          if (SamplerRepairAcceptPost(TmpEleIdx, qpStart, qpEnd)) {
            logIpNew = logSamplingWeightPf_real(PfM_real, qpStart, qpEnd, comm);
          }
          if (Sr.enabled && !isfinite(logIpNew)) {
            Sr.out_step = outStep; Sr.in_step = inStep; Sr.move = 2;
            accepted = SamplerRepairResolveAccepted(TmpEleIdx, TmpEleCfg, TmpEleNum,
                mi, mj, ri, rj, s, 2, qpStart, qpEnd, comm,
                &logIpNew, &logIpOld);
            rebuiltAccepted = 1;
            nAccept = 0; /* recovery rebuilt the current inverse from scratch */
          }

          if (accepted) {
            for (i = 0; i < NProj; i++) TmpEleProjCnt[i] = projCntNew[i];
            if (FlagRBM) {
              for (i = 0; i < NRBM_PhysLayerIdx + Nneuron; i++) {
                TmpRBMCnt[i] = rbmCntNew[i];
              }
            }
            logIpOld = logIpNew;
            if (!rebuiltAccepted) nAccept++;
            if (Sr.logging) Sr.accepts++;
            Counter[3]++;
          }
        } else { /* reject */
#ifdef _pf_block_update
          StartTimer(66);
          updated_tdi_v_pop_d(qpNum, 0, pfUpdator);
          updated_tdi_v_pop_d(qpNum, 0, pfUpdator);
          StopTimer(66);
#endif
          revertEleConfig(mj, rj, ri, t, TmpEleIdx, TmpEleCfg, TmpEleNum);
          revertEleConfig(mi, ri, rj, s, TmpEleIdx, TmpEleCfg, TmpEleNum);
        }
        StopTimer(33);

      } else if (updateType == PAIRHOPPING) { /* pair hopping (doublon-only) */
        Counter[2]++;

        StartTimer(31);
        makeCandidate_pairhopping(&mi, &mj, &ri, &rj, &rejectFlag,
                                  TmpEleIdx, TmpEleCfg);
        StopTimer(31);

        if (rejectFlag) continue;

        StartTimer(33);
        StartTimer(65);

        /* Up electron mi hops from ri to rj */
        updateEleConfig(mi, ri, rj, 0, TmpEleIdx, TmpEleCfg, TmpEleNum);
        UpdateProjCnt(ri, rj, 0, projCntNew, TmpEleProjCnt, TmpEleNum);
        /* Down electron mj hops from ri to rj */
        updateEleConfig(mj, ri, rj, 1, TmpEleIdx, TmpEleCfg, TmpEleNum);
        UpdateProjCnt(ri, rj, 1, projCntNew, projCntNew, TmpEleNum);

        StopTimer(65);
        StartTimer(66);

#ifdef _pf_block_update
        updated_tdi_v_push_pair_d(qpNum,
                                  rj+0*Nsite, mi+0*Ne,
                                  rj+1*Nsite, mj+1*Ne,
                                  1, pfUpdator);
        updated_tdi_v_get_pfa_d(qpNum, pfMNew_real, pfUpdator);
#else
        CalculateNewPfMTwo2_real(mi, 0, mj, 1, pfMNew_real, TmpEleIdx, qpStart, qpEnd);
#endif
        StopTimer(66);
        StartTimer(67);

        /* calculate inner product <phi|L|x> */
        logIpNew = logSamplingWeightPf_real(pfMNew_real, qpStart, qpEnd, comm);
        StopTimer(67);

        /* Metropolis */
        x = LogProjRatio(projCntNew, TmpEleProjCnt);
        w = exp(2.0 * (x + (logIpNew - logIpOld)));
        if (!isfinite(w)) w = -1.0; /* should be rejected */

        if (w > genrand_real2()) { /* accept */
          StartTimer(68);
#ifdef _pf_block_update
          updated_tdi_v_get_pfa_d(qpNum, PfM_real, pfUpdator);
#else
          UpdateMAllTwo_real(mi, 0, mj, 1, ri, ri, TmpEleIdx, qpStart, qpEnd);
#endif
          StopTimer(68);

          for (i = 0; i < NProj; i++) TmpEleProjCnt[i] = projCntNew[i];
          logIpOld = logIpNew;
          nAccept++;
          Counter[3]++;
        } else { /* reject */
#ifdef _pf_block_update
          StartTimer(66);
          updated_tdi_v_pop_d(qpNum, 0, pfUpdator);
          updated_tdi_v_pop_d(qpNum, 0, pfUpdator);
          StopTimer(66);
#endif
          revertEleConfig(mj, ri, rj, 1, TmpEleIdx, TmpEleCfg, TmpEleNum);
          revertEleConfig(mi, ri, rj, 0, TmpEleIdx, TmpEleCfg, TmpEleNum);
        }
        StopTimer(33);
      }

      if (nAccept > Nsite) {
        const double beforeFullRecompute = logIpOld;
        // Recalculate PfM and InvM.
        StartTimer(34);
#ifdef _pf_block_update
        // Clear and reinitialize.
        updated_tdi_v_free_d(qpNum, pfUpdator, pfOrbital);
        updated_tdi_v_init_d(qpNum, Nsite, Nsite2, Nsize,
                             SlaterElm_real + (size_t)qpStart*Nsite2*Nsite2, Nsite2*Nsite2,
                             InvM_real, Nsize*Nsize,
                             TmpEleIdx, EleSpn,
                             NBlockUpdateSize,
                             pfUpdator, pfOrbital);
        updated_tdi_v_get_pfa_d(qpNum, PfM_real, pfUpdator);
#else
        recomputeInfo = CalculateMAll_real(TmpEleIdx, qpStart, qpEnd);
#endif
        //printf("DEBUG: maker3: PfM=%lf\n",creal(PfM[0]));
        logIpOld = logSamplingWeightPf_real(PfM_real, qpStart, qpEnd, comm);
        SamplerRepairCurrent(outStep, inStep, 0, beforeFullRecompute, logIpOld, "check-after-full-recompute");
        SamplerRepairRequireCurrent(logIpOld, recomputeInfo, "abort-full-recompute");
        StopTimer(34);
        SamplerRepairRecompute();
        nAccept = 0;
      }
    } /* end of instep */

    StartTimer(35);
    /* save Electron Configuration */
    if (outStep >= nOutStep - NVMCSample) {
      sample = outStep - (nOutStep - NVMCSample);
      saveEleConfig(sample, logIpOld, TmpEleIdx, TmpEleCfg, TmpEleNum, TmpEleProjCnt);
      if (FlagRBM) saveRBMCnt(sample, TmpRBMCnt);
      PhononSamplerSave(sample);
    }
    StopTimer(35);

  } /* end of outstep */

  copyToBurnSample(TmpEleIdx, TmpEleCfg, TmpEleNum, TmpEleProjCnt);
  if (FlagRBM) copyToBurnSampleRBM(TmpRBMCnt);
  PhononSamplerEnd(comm);
  PhononSamplerToBurn();
  BurnFlag = 1;

#ifdef _pf_block_update
  // Free-up updator space.
  updated_tdi_v_free_d(qpNum, pfUpdator, pfOrbital);
#endif

  return;
}

int makeInitialSample_real(int *eleIdx, int *eleCfg, int *eleNum, int *eleProjCnt,
                           const int qpStart, const int qpEnd, MPI_Comm comm) {
  const int nsite2 = Nsite2;
  int flag = 1, flagRdc, loop = 0;
  int ri, mi, si, rsi;
  int rank, size;
  MPI_Comm_size(comm, &size);
  MPI_Comm_rank(comm, &rank);

  do {
    /* initialize and local spin */
    initSampleWithLocalSpin(eleIdx,eleCfg,NULL);

    /* itinerant electron */
    if (NExUpdatePath == 6) {
      /* doublon-only: place up and down electron at the same site */
      for (mi = 0; mi < Ne; mi++) {
        do {
          ri = gen_rand32() % Nsite;
        } while (eleCfg[ri] != -1 || LocSpn[ri] == 1);
        eleCfg[ri] = mi;
        eleIdx[mi] = ri;
        eleCfg[ri + Nsite] = mi;
        eleIdx[mi + Ne] = ri;
      }
    } else {
      for (si = 0; si < 2; si++) {
        for (mi = 0; mi < Ne; mi++) {
          if (eleIdx[mi + si * Ne] == -1) {
            do {
              ri = gen_rand32() % Nsite;
            } while (eleCfg[ri + si * Nsite] != -1 || LocSpn[ri] == 1);
            eleCfg[ri + si * Nsite] = mi;
            eleIdx[mi + si * Ne] = ri;
          }
        }
      }
    }

    /* EleNum */
#pragma omp parallel for default(shared) private(rsi)
#pragma loop noalias
    for (rsi = 0; rsi < nsite2; rsi++) {
      eleNum[rsi] = (eleCfg[rsi] < 0) ? 0 : 1;
    }

    MakeProjCnt(eleProjCnt, eleNum);

    flag = CalculateMAll_real(eleIdx, qpStart, qpEnd);
    //printf("DEBUG: maker4: PfM=%lf\n",creal(PfM[0]));
    if (size > 1) {
      MPI_Allreduce(&flag, &flagRdc, 1, MPI_INT, MPI_MAX, comm);
      flag = flagRdc;
    }

    loop++;
    if (loop > 100) {
      if (rank == 0) fprintf(stderr, "error: makeInitialSample: Too many loops\n");
      MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
    }
  } while (flag > 0);

  return 0;
}


#endif
