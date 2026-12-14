/*
mVMC - A numerical solver package for a wide range of quantum lattice models based on many-variable Variational Monte Carlo method
Copyright (C) 2016 The University of Tokyo, All rights reserved.

his program is developed based on the mVMC-mini program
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

#ifdef MVMC_SRCG_REAL
  #define fn_Rescale4SRCG Rescale4SRCG_real
  
  #define fn_StochasticOptCG StochasticOptCG_real
  #define fn_StochasticOptCG_Init StochasticOptCG_Init_real
  #define fn_StochasticOptCG_Main StochasticOptCG_Main_real
  #define fn_StochasticOptPreconCG_DiagScale_Main StochasticOptPreconCG_DiagScale_Main_real
  #define fn_operate_by_S operate_by_S_real
  #define fn_print_Smat_stderr print_Smat_stderr_real

  #define CREAL(x) (x)
  #define CIMAG(x) (0.0)

  #define OFFSET (1)
  #define USE_IMAG (0)
#else // MVMC_SRCG_REAL
  #define fn_Rescale4SRCG Rescale4SRCG_fcmp
  
  #define fn_StochasticOptCG StochasticOptCG_fcmp
  #define fn_StochasticOptCG_Init StochasticOptCG_Init_fcmp
  #define fn_StochasticOptCG_Main StochasticOptCG_Main_fcmp
  #define fn_StochasticOptPreconCG_DiagScale_Main StochasticOptPreconCG_DiagScale_Main_fcmp
  #define fn_operate_by_S operate_by_S_fcmp
  #define fn_print_Smat_stderr print_Smat_stderr_fcmp

  #define CREAL(x) creal(x)
  #define CIMAG(x) cimag(x)

  #define OFFSET (2)
  #define USE_IMAG (1)
#endif

/*
  layout of VecCG 
  x :: nSmat
  g :: nSmat
  sdiag :: nSmat
  stcO :: nSmat
  stcOs_real :: nSmat*NVMCSample
  stcOs_imag :: nSmat*NVMCSample (Complex) or 0 (Real)
  y_real :: NVMCSample
  y_imag :: NVMCSample (Complex) or 0 (Real)
  z_local :: nSmat
  q :: nSmat
  d :: nSmat
  r :: nSmat
*/

int fn_StochasticOptCG(MPI_Comm comm);
void fn_StochasticOptCG_Init(const int nSmat, int *const smatToParaIdx, double *VecCG, int vecSize);
int fn_StochasticOptCG_Main(const int nSmat, double *VecCG, MPI_Comm comm);
int fn_StochasticOptPreconCG_DiagScale_Main(const int nSmat, double *VecCG, MPI_Comm comm);
int fn_operate_by_S(const int nSmat, double *x, double *z, double *VecCG, MPI_Comm comm);
void fn_print_Smat_stderr(const int nSmat, double *VecCG, MPI_Comm comm);
void fn_Rescale4SRCG(MPI_Comm comm);

int fn_StochasticOptCG(MPI_Comm comm) {
  const int nPara=OFFSET*NPara;
  const int srOptSize=SROptSize;
#ifdef MVMC_SRCG_REAL
  const double *srOptO=SROptOO_real;
  const double *srOptOOdiag=SROptOO_real + srOptSize;
#else
  const double complex *srOptO=SROptOO;
  const double complex *srOptOOdiag=SROptOO + 2*srOptSize;
#endif

  double sDiagElm[nPara]; /* the parameter change */
  int nSmat;
  int smatToParaIdx[nPara];

  int cutNum=0,optNum=0;
  double sDiag,sDiagMax,sDiagMin;
  double diagCutThreshold;

  int si; /* index for matrix S */
  int pi; /* index for variational parameters */

  double rmax;
  int simax;
  int info=0;

  double complex *para=Para;
  double *VecCG;
  double *r;
  int alt_info;
  int fallback_iter;
  int alt_iter;
  int max_iter;
  const char *solver_name;
  const char *alt_solver_name;
  const char *failure_reason;
  static int fallback_info_printed = 0;
  static int no_active_printed = 0;


  int rank,size;
  MPI_Comm_rank(comm,&rank);
  MPI_Comm_size(comm,&size);

#ifdef _DEBUG_STCOPT_CG
  fprintf(stderr, "DEBUG in %s (%d): Start StochasticOptCG\n", __FILE__, __LINE__);
  fprintf(stderr, "DEBUG in %s (%d): nPara = %d, srOptSize = %d\n", __FILE__, __LINE__, nPara, srOptSize);
#endif

  StartTimer(50);

  #pragma omp parallel for default(shared) private(pi)
  #pragma loop noalias
  for(pi=0;pi<nPara;pi++) {
    /* calculate diagonal elements of S */
    /* S[pi][pi] = OO[pi+offset][pi+offset] - O[pi+offset] * O[pi+offset]; */
    sDiagElm[pi] = CREAL(srOptOOdiag[pi+OFFSET]) - CREAL(srOptO[pi+OFFSET]) * CREAL(srOptO[pi+OFFSET]);
  }
#ifdef _DEBUG_STCOPT_CG
  for(pi=0;pi<nPara;pi++) {
    fprintf(stderr, "DEBUG in %s (%d): sDiagElm[%d] = %lf\n", __FILE__, __LINE__, pi, sDiagElm[pi]);
  }
#endif

  sDiag = sDiagElm[0];
  sDiagMax=sDiag; sDiagMin=sDiag;
  for(pi=0;pi<nPara;pi++) {
    sDiag = sDiagElm[pi];
    if(sDiag>sDiagMax) sDiagMax=sDiag;
    if(sDiag<sDiagMin) sDiagMin=sDiag;
  }

  diagCutThreshold = sDiagMax*DSROptRedCut;
  si = 0;
  for(pi=0;pi<nPara;pi++) {
#ifdef MVMC_SRCG_REAL
    if(OptFlag[2*pi]!=1) { /* fixed by OptFlag */
      optNum++;
      continue;
    }
#else
    if(OptFlag[pi]!=1) { /* fixed by OptFlag */
      optNum++;
      continue;
    }
#endif

    sDiag = sDiagElm[pi];
    if(sDiag < diagCutThreshold) { /* fixed by diagCut */
      cutNum++;
    } else { /* optimized */
      smatToParaIdx[si] = pi;
      si += 1;
    }
  }
  nSmat = si;
  for(si=nSmat;si<nPara;si++) {
    smatToParaIdx[si] = -1;
  }
  PhononCheckSRCut(cutNum, nSmat, rank);

#ifdef _DEBUG_STCOPT_CG
  fprintf(stderr, "DEBUG in %s (%d): diagCutThreshold = %lg\n", __FILE__, __LINE__, diagCutThreshold);
  fprintf(stderr, "DEBUG in %s (%d): optNum, cutNum, nSmat, nPara == %d, %d, %d, %d\n", __FILE__, __LINE__, optNum, cutNum, nSmat, nPara);
#endif

  StopTimer(50);
  StartTimer(51);
  
  /* The active count is shared by all ranks and is known only after
   * applying OptFlag and the diagonal cut. Check the full sum before use. */
  const int vecSize = SRCGWorkspaceSize(nSmat, NVMCSample, OFFSET);
  if (vecSize < 0) {
    if (rank == 0) {
      fprintf(stderr, "Error: SR-CG workspace exceeds INT_MAX elements "
              "(active=%d, samples=%d, components=%d).\n", nSmat, NVMCSample, OFFSET);
      fflush(stderr);
    }
    MPI_Abort(comm, EXIT_FAILURE);
    return 1;
  }
  RequestWorkSpaceDouble(vecSize);
  VecCG = GetWorkSpaceDouble(vecSize);
  fn_StochasticOptCG_Init(nSmat, smatToParaIdx, VecCG, vecSize);
  max_iter = (NSROptCGMaxIter > 0 ? NSROptCGMaxIter : nSmat);
  solver_name = useDiagScale ? "CG-diag" : "CG";
  alt_solver_name = useDiagScale ? "CG" : "CG-diag";

#ifdef _DEBUG_STCOPT_CG_PRINT_SMAT
  fn_print_Smat_stderr(nSmat, VecCG, comm);
  abort();
#endif

  if (nSmat == 0) {
    /* Every parameter is fixed by OptFlag or removed by the diagonal cut, so
     * there is no linear system to solve.  Running CG with max_iter=0 would
     * report a spurious "did not converge" failure, NSRCG=2 would call DGEMV
     * with lda=0, and the SRinfo row would print r[0], which is then just
     * the first word of the workspace (in bounds but meaningless).  nSmat is
     * identical on every rank (OptFlag, DSROptRedCut and the reduced SROptOO
     * are shared), so all ranks skip the collective solver together. */
    if (rank == 0 && !no_active_printed) {
      fprintf(stderr,
              "warning: SR-CG has no active variational parameter "
              "(%d of %d parameter slots fixed by OptFlag, %d removed by "
              "DSROptRedCut); the parameter update is skipped.\n",
              optNum, nPara, cutNum);
      no_active_printed = 1;
    }
    info = 0;
  } else if (useDiagScale){
    info = fn_StochasticOptPreconCG_DiagScale_Main(nSmat, VecCG, comm);
  }else{
    info = fn_StochasticOptCG_Main(nSmat, VecCG, comm);
  }
  if (info < 0) {
    fallback_iter = -info - 1;
    if (fallback_iter < 0) fallback_iter = 0;
    failure_reason = (fallback_iter >= max_iter) ? "did not converge" : "became numerically unstable";
    if (rank == 0) {
      fprintf(stderr,
              "warning: SR-%s %s at iter=%d (max_iter=%d).\n",
              solver_name, failure_reason, fallback_iter, max_iter);
    }

    if (NSRCGFallback) {
      if (rank == 0) {
        if (!fallback_info_printed) {
          fprintf(stderr,
                  "remark: in zqp_SRinfo.dat, negative info means "
                  "SR-CG fallback at iteration (info=-(iter+1)).\n");
          fallback_info_printed = 1;
        }
        fprintf(stderr,
                "warning: fallback from SR-%s to SR-%s.\n",
                solver_name, alt_solver_name);
      }
      fn_StochasticOptCG_Init(nSmat, smatToParaIdx, VecCG, vecSize);
      alt_info = useDiagScale ?
        fn_StochasticOptCG_Main(nSmat, VecCG, comm) :
        fn_StochasticOptPreconCG_DiagScale_Main(nSmat, VecCG, comm);
      if (rank == 0 && alt_info >= 0) {
        fprintf(stderr,
                "remark: SR-%s after fallback converged at iter=%d.\n",
                alt_solver_name, alt_info);
      }
      info = -(fallback_iter + 1);
      if (alt_info < 0) {
        alt_iter = -alt_info - 1;
        if (alt_iter < 0) alt_iter = 0;
        failure_reason = (alt_iter >= max_iter) ? "did not converge" : "became numerically unstable";
        if (rank == 0) {
          fprintf(stderr,
                  "%s: fallback SR-%s %s at iter=%d (max_iter=%d). %s.\n",
                  NSRCGAbortOnFail ? "error" : "warning",
                  alt_solver_name, failure_reason, alt_iter, max_iter,
                  NSRCGAbortOnFail ? "Abort" : "Continue with the approximate solution");
        }
        if (NSRCGAbortOnFail) {
          MPI_Abort(comm, EXIT_FAILURE);
        }
      }
    } else {
      if (rank == 0) {
        fprintf(stderr,
                "%s: SR-CG fallback is disabled. %s.\n",
                NSRCGAbortOnFail ? "error" : "warning",
                NSRCGAbortOnFail ? "Abort" : "Continue with the approximate solution");
      }
      if (NSRCGAbortOnFail) {
        MPI_Abort(comm, EXIT_FAILURE);
      }
      info = -(fallback_iter + 1);
    }
  }
#ifdef _DEBUG_STCOPT_CG
  for(si=0; si<nSmat; ++si){
    fprintf(stderr, "%lg\n", VecCG[si]);
  }
#endif

  StopTimer(51);
  StartTimer(52);

  r = VecCG;
  /*** print zqp_SRinfo.dat ***/
  if(rank==0) {
    //if(info!=0) fprintf(stderr, "StcOpt: DPOSV info=%d\n",info);
    /* r has nSmat entries; with nSmat==0 report rmax=0 and index -1. */
    rmax = (nSmat > 0) ? r[0] : 0.0; simax=0;
    for(si=0;si<nSmat;si++) {
      if(fabs(rmax) < fabs(r[si])) {
        rmax = r[si]; simax=si;
      }
    }

    fprintf(FileSRinfo, "%5d %5d %5d %5d % .5e % .5e % .5e %5d %d\n",NPara,nSmat,optNum,cutNum,
            sDiagMax,sDiagMin,rmax,(nSmat > 0) ? smatToParaIdx[simax] : -1, info);
    //fprintf(FileSRinfo, "%5d %5d %5d %5d % .5e %5d %d\n",NPara,nSmat,optNum,cutNum,
    //        rmax,smatToParaIdx[simax], info);
  }
  info=0;

  /*** check inf and nan ***/
  if(rank==0) {
    for(si=0;si<nSmat;si++) {
      if( !isfinite(r[si]) ) {
        fprintf(stderr, "StcOpt: r[%d]=%.10lf\n",si,r[si]);
        info = 1;
        break;
      }
    }
  }
  MPI_Bcast(&info, 1, MPI_INT, 0, comm);
  if(info != 0) {
    if(rank==0) {
      fprintf(stderr,
              "%s: SR-CG produced non-finite parameter updates. %s.\n",
              NSRCGAbortOnFail ? "error" : "warning",
              NSRCGAbortOnFail ? "Abort" : "Skip this parameter update");
    }
    if(NSRCGAbortOnFail) {
      MPI_Abort(comm, EXIT_FAILURE);
    }
  }

  /* update variational parameters */
  if(info==0 && rank==0) {
#ifdef MVMC_SRCG_REAL
    #pragma omp parallel for default(shared) private(si,pi)
    #pragma loop noalias
    #pragma loop norecurrence para
    for(si=0;si<nSmat;si++) {
      pi = smatToParaIdx[si];
      para[pi]     += r[si];
    }
#else
    /* Complex real/imag entries may map to the same Para element. */
    for(si=0;si<nSmat;si++) {
      pi = smatToParaIdx[si];
      if(pi%2==0){
        para[pi/2]     += creal(r[si]);  // real
      }else{
        para[(pi-1)/2] += creal(r[si])*I; // imag
      }
    }
#endif
  }

#ifdef _DEBUG_STCOPT_CG
  for(si=0; si<nSmat; ++si){
      pi = smatToParaIdx[si];
      fprintf(stderr, "%d %d %lg\n", si, pi, r[si]);
  }
#endif

  StopTimer(52);
  ReleaseWorkSpaceDouble();

#ifdef _DEBUG_STCOPT_CG
  fprintf(stderr, "DEBUG in %s (%d): End StochasticOptCG\n", __FILE__, __LINE__);
#endif
  return info;
}

/* calculate the parameter change r[nSmat] from SOpt.
   Solve S*x = g */
int fn_StochasticOptPreconCG_DiagScale_Main(const int nSmat, double *VecCG, MPI_Comm comm) {
  int si;
  int rank, size;
  int iter;
  int max_iter = (NSROptCGMaxIter > 0 ? NSROptCGMaxIter : nSmat);
  double delta, beta;
  double alpha;
  double delta_new, dq;
  double cg_thresh = DSROptCGTol*DSROptCGTol * (double)nSmat * (double)nSmat;
  const double precon_factor = 1.0 + DSROptStaDel;
  const double precon_diag_eps = 1.0e-12;
  //double cg_thresh = DSROptRedCut;

  double *x, *g, *sdiag, *stcO, *stcOs_real;
  double *stcOs_imag, *y_real, *y_imag, *z_local;
  double *q, *d, *r;

#ifdef _DEBUG_STCOPT_CG
  fprintf(stderr, "DEBUG in %s (%d): Start stcOptCG_Main\n", __FILE__, __LINE__);
#endif
  
  x = VecCG;
  g = x + nSmat;
  sdiag = g + nSmat;
  stcO = sdiag + nSmat;
  stcOs_real = stcO + nSmat;
  stcOs_imag = stcOs_real + NVMCSample*nSmat;
  y_real = stcOs_imag + USE_IMAG*NVMCSample*nSmat;
  y_imag = y_real + NVMCSample;
  z_local = y_imag + USE_IMAG*NVMCSample;
  q = z_local + nSmat;
  d = q + nSmat;
  r = d + nSmat;
  
  MPI_Comm_rank(comm,&rank);
  MPI_Comm_size(comm,&size);

  fn_operate_by_S(nSmat, x, r, VecCG, comm);
  #pragma omp parallel for default(shared) private(si)
  #pragma loop noalias
  for(si=0;si<nSmat;++si) {
    r[si] = g[si]-r[si];
  }

  #pragma omp parallel for default(shared) private(si,dq)
  #pragma loop noalias
  for(si=0;si<nSmat;++si) {
    dq = precon_factor * sdiag[si];
    if (!isfinite(dq) || fabs(dq) < precon_diag_eps) {
      dq = (dq < 0.0 ? -precon_diag_eps : precon_diag_eps);
    }
    d[si] = r[si]/dq;
  }

  delta = xdot(nSmat, r, d);
  if (!isfinite(delta)) return -(0+1);

  for(iter=0; iter < max_iter; iter++){
    //check convergence 
    //if(rank==0) printf("%d: %d %.3e\n",rank, iter,delta);
#ifdef _DEBUG_STCOPT_CG
    fprintf(stderr, "delta = %lg, cg_thresh = %lg\n", delta, cg_thresh);
#endif
    if (!isfinite(delta)) return -(iter+1);
    if (fabs(delta) < cg_thresh) break;

    // compute vector q=S*d
    fn_operate_by_S(nSmat, d, q, VecCG, comm);
    dq = xdot(nSmat,d,q);
    if (!isfinite(dq) || fabs(dq) < 1.0e-20) return -(iter+1);
    alpha = delta/dq;
    if (!isfinite(alpha)) return -(iter+1);
  
    // update solution vector x=x+alpha*d
    #pragma omp parallel for default(shared) private(si)
    #pragma loop noalias
    for(si=0;si<nSmat;++si) {
      x[si] = x[si] + alpha*d[si];
    }
    // update residual vector r=r-alpha*q, q=S*d
    if((iter+1) % 20 == 0){
      fn_operate_by_S(nSmat, x, r, VecCG, comm);
      #pragma omp parallel for default(shared) private(si)
      #pragma loop noalias
      for(si=0;si<nSmat;++si) {
        r[si] = g[si] - r[si];
      }
    }else{
      #pragma omp parallel for default(shared) private(si)
      #pragma loop noalias
      for(si=0;si<nSmat;++si) {
        r[si] = r[si] - alpha*q[si];
      }
    }

    #pragma omp parallel for default(shared) private(si,dq)
    #pragma loop noalias
    for(si=0;si<nSmat;++si) {
      dq = precon_factor * sdiag[si];
      if (!isfinite(dq) || fabs(dq) < precon_diag_eps) {
        dq = (dq < 0.0 ? -precon_diag_eps : precon_diag_eps);
      }
      q[si] = r[si]/dq;
    }
    delta_new = xdot(nSmat,r,q);
    if (!isfinite(delta_new)) return -(iter+1);
    if (fabs(delta) < 1.0e-20) return -(iter+1);
    beta = delta_new/delta;
    if (!isfinite(beta)) return -(iter+1);

    //update the norm of residual vector r
    delta = delta_new;
    // update direction vector d
    #pragma omp parallel for default(shared) private(si)
    #pragma loop noalias
    for(si=0;si<nSmat;++si) {
      //d[si] = r[si] + beta*d[si];
      d[si] = q[si] + beta*d[si];
    }
  }
  if (iter == max_iter && fabs(delta) >= cg_thresh) return -(max_iter+1);

#ifdef _DEBUG_STCOPT_CG
  fprintf(stderr, "DEBUG in %s (%d): iter = %d\n", __FILE__, __LINE__, iter);
  fprintf(stderr, "DEBUG in %s (%d): End stcOptCG_Main\n", __FILE__, __LINE__);
#endif

  return iter;
}

/* calculate the parameter change r[nSmat] from SOpt.
   Solve S*x = g */
int fn_StochasticOptCG_Main(const int nSmat, double *VecCG, MPI_Comm comm) {
  int si;
  int rank, size;
  int iter;
  int max_iter = (NSROptCGMaxIter > 0 ? NSROptCGMaxIter : nSmat);
  double delta, beta;
  double alpha;
  double delta_new, dq;
  double cg_thresh = DSROptCGTol*DSROptCGTol * (double)nSmat * (double)nSmat;
  //double cg_thresh = DSROptRedCut;

  double *x, *g, *sdiag, *stcO, *stcOs_real;
  double *stcOs_imag, *y_real, *y_imag, *z_local;
  double *q, *d, *r;

#ifdef _DEBUG_STCOPT_CG
  fprintf(stderr, "DEBUG in %s (%d): Start stcOptCG_Main\n", __FILE__, __LINE__);
#endif
  
  x = VecCG;
  g = x + nSmat;
  sdiag = g + nSmat;
  stcO = sdiag + nSmat;
  stcOs_real = stcO + nSmat;
  stcOs_imag = stcOs_real + NVMCSample*nSmat;
  y_real = stcOs_imag + USE_IMAG*NVMCSample*nSmat;
  y_imag = y_real + NVMCSample;
  z_local = y_imag + USE_IMAG*NVMCSample;
  q = z_local + nSmat;
  d = q + nSmat;
  r = d + nSmat;
  
  MPI_Comm_rank(comm,&rank);
  MPI_Comm_size(comm,&size);

  #pragma omp parallel for default(shared) private(si)
  #pragma loop noalias
  for(si=0;si<nSmat;++si) {
    d[si] = r[si] = g[si];
  }

  delta = xdot(nSmat, r, r);
  if (!isfinite(delta)) return -(0+1);

  for(iter=0; iter < max_iter; iter++){
    //check convergence 
    //if(rank==0) printf("%d: %d %.3e\n",rank, iter,delta);
#ifdef _DEBUG_STCOPT_CG
    fprintf(stderr, "delta = %lg, cg_thresh = %lg\n", delta, cg_thresh);
#endif
    if (!isfinite(delta)) return -(iter+1);
    if (fabs(delta) < cg_thresh) break;

    // compute vector q=S*d
    fn_operate_by_S(nSmat, d, q, VecCG, comm);
    dq = xdot(nSmat,d,q);
    if (!isfinite(dq) || fabs(dq) < 1.0e-20) return -(iter+1);
    alpha = delta/dq;
    if (!isfinite(alpha)) return -(iter+1);
  
    // update solution vector x=x+alpha*d
    #pragma omp parallel for default(shared) private(si)
    #pragma loop noalias
    for(si=0;si<nSmat;++si) {
      x[si] = x[si] + alpha*d[si];
    }
    // update residual vector r=r-alpha*q, q=S*d
    if((iter+1) % 20 == 0){
      fn_operate_by_S(nSmat, x, r, VecCG, comm);
      #pragma omp parallel for default(shared) private(si)
      #pragma loop noalias
      for(si=0;si<nSmat;++si) {
        r[si] = g[si] - r[si];
      }
    }else{
      #pragma omp parallel for default(shared) private(si)
      #pragma loop noalias
      for(si=0;si<nSmat;++si) {
        r[si] = r[si] - alpha*q[si];
      }
    }
    delta_new = xdot(nSmat,r,r);
    if (!isfinite(delta_new)) return -(iter+1);
    if (fabs(delta) < 1.0e-20) return -(iter+1);
    beta = delta_new/delta;
    if (!isfinite(beta)) return -(iter+1);

    //update the norm of residual vector r
    /* Use delta=beta*delta (mathematically delta_new) to preserve the legacy
       FP order for SR-CG reference data; the DiagScale branch uses
       delta=delta_new directly. */
    delta = beta*delta;
    // update direction vector d
    #pragma omp parallel for default(shared) private(si)
    #pragma loop noalias
    for(si=0;si<nSmat;++si) {
      d[si] = r[si] + beta*d[si];
    }
  }
  if (iter == max_iter && fabs(delta) >= cg_thresh) return -(max_iter+1);

#ifdef _DEBUG_STCOPT_CG
  fprintf(stderr, "DEBUG in %s (%d): iter = %d\n", __FILE__, __LINE__, iter);
  fprintf(stderr, "DEBUG in %s (%d): End stcOptCG_Main\n", __FILE__, __LINE__);
#endif

  return iter;
}



/* calculate  z = S*x */
/* S is the overlap matrix*/
/* S[i][j] = OO[i+1][j+1] - OO[i+1][0] * OO[0][j+1]; */
int fn_operate_by_S(int nSmat, double *x, double *z, double *VecCG, MPI_Comm comm) {
  int rank,size,info=0;
  int si;
  int incx = 1, incy = 1;
  double coef;
  double one = 1.0, zero = 0.0;
  double invW = 1.0/Wc;
  char transT='T';
  char transN='N';

  double *sdiag, *stcO, *stcOs_real, *stcOs_imag;
  double *y_real, *y_imag;
  double *z_local;

  sdiag = VecCG + 2*nSmat;
  stcO = sdiag + nSmat;
  stcOs_real = stcO + nSmat;
  stcOs_imag = stcOs_real + NVMCSample*nSmat;
  y_real = stcOs_imag + USE_IMAG*NVMCSample*nSmat;
  y_imag = y_real + NVMCSample;
  z_local = y_imag + USE_IMAG*NVMCSample;

  MPI_Comm_rank(comm,&rank);
  MPI_Comm_size(comm,&size);

  MPI_Bcast(x, nSmat, MPI_DOUBLE, 0, comm);
  
  StartTimer(53);
  #pragma omp parallel for default(shared) private(si)
  #pragma loop noalias
  for(si=0;si<nSmat;++si) {
    z[si] = 0.0;
    z_local[si] = 0.0;
  }

  // y_real[sample] = sum{si} x[si] * O_real[si][sample]
  M_DGEMV(&transT, &nSmat, &NVMCSample, &one, stcOs_real, &nSmat, x, &incx, &zero, y_real, &incy);
#ifndef MVMC_SRCG_REAL
  // y_imag[sample] = sum{si} x[si] * O_imag[si][sample]
  M_DGEMV(&transT, &nSmat, &NVMCSample, &one, stcOs_imag, &nSmat, x, &incx, &zero, y_imag, &incy);
#endif

  // z_local[si] = sum{sample} O_real[si][sample] * y_real[sample] + O_imag[si][sample] * y_imag[sample]
  M_DGEMV(&transN, &nSmat, &NVMCSample, &one, stcOs_real, &nSmat, y_real, &incx, &zero, z_local, &incy);

#ifndef MVMC_SRCG_REAL
  M_DGEMV(&transN, &nSmat, &NVMCSample, &one, stcOs_imag, &nSmat, y_imag, &incx, &one, z_local, &incy);
#endif

  MPI_Barrier(comm);
  /* compute <OO>*x */
  SafeMpiAllReduce(z_local, z, nSmat, comm);
 
  /* compute <O>*x */
  coef = xdot(nSmat, stcO, x);

  /* y = S*x */
  #pragma omp parallel for default(shared) private(si)
  #pragma loop noalias
  for(si=0;si<nSmat;++si) {
    z[si] = invW*z[si] - coef*stcO[si];
    /* modify diagonal elements */
    // z[si] += DSROptStaDel * x[si];

    z[si] += sdiag[si]*DSROptStaDel*x[si];
  }

  StopTimer(53);

  return info;
}

void fn_StochasticOptCG_Init(const int nSmat, int *const smatToParaIdx, double *VecCG, int vecSize) {
  const double dt = 2.0*DSROptStepDt;
  int i;
  int si,pi,idx,offset;

  double *x, *g;
  double *sdiag, *stcO, *stcOs_real;

#ifdef MVMC_SRCG_REAL
  const double *srOptO=SROptOO_real;
  const double *srOptOOdiag=SROptOO_real + SROptSize;
  const double *srOptO_Store = SROptO_Store_real;
  const double *srOptHO=SROptHO_real;
#else
  double *stcOs_imag;
  const double complex *srOptO=SROptOO;
  const double complex *srOptOOdiag=SROptOO + 2*SROptSize;
  const double complex *srOptO_Store = SROptO_Store;
  const double complex *srOptHO=SROptHO;
#endif
  const double srOptHO_0 = CREAL(srOptHO[0]);

#ifdef _DEBUG_STCOPT_CG
  fprintf(stderr, "DEBUG in %s (%d): Start stcOptCG_Init\n", __FILE__, __LINE__);
#endif
  
  x = VecCG;
  g = x + nSmat;
  sdiag = g + nSmat;
  stcO = sdiag + nSmat;
  stcOs_real = stcO + nSmat;
#ifndef MVMC_SRCG_REAL
  stcOs_imag = stcOs_real + NVMCSample*nSmat;
#endif

  #pragma omp parallel for default(shared) private(si)
  #pragma loop noalias
  for(si=0;si<vecSize;si++) {
    VecCG[si] = 0.0;
  }

  for(i=0;i<NVMCSample;++i) {
    offset = i*OFFSET*SROptSize;
    #pragma omp parallel for default(shared) private(si,pi,idx)
    #pragma loop noalias
    for(si=0;si<nSmat;++si) {
      pi = smatToParaIdx[si];
      
      idx = si + i*nSmat; /* column major */
      stcOs_real[idx] = CREAL(srOptO_Store[offset+pi+OFFSET]);
#ifndef MVMC_SRCG_REAL
      stcOs_imag[idx] = CIMAG(srOptO_Store[offset+pi+OFFSET]);
#endif
    }
  }

  /* calculate the energy gradient * (-dt) */
  /* energy gradient = 2.0*( HO[i+1] - H * O[i+1]) */
  #pragma omp parallel for default(shared) private(si,pi)
  #pragma loop noalias
  for(si=0;si<nSmat;++si) {
    pi = smatToParaIdx[si];
    
    stcO[si] = CREAL(srOptO[pi+OFFSET]);
    g[si] = -dt*(CREAL(srOptHO[pi+OFFSET]) - srOptHO_0 * CREAL(srOptO[pi+OFFSET]));

    sdiag[si] = CREAL(srOptOOdiag[pi+OFFSET]) - CREAL(srOptO[pi+OFFSET]) * CREAL(srOptO[pi+OFFSET]);
  }

#ifdef _DEBUG_STCOPT_CG
  for(i=0; i<nSmat; ++i){
    fprintf(stderr, "%lg\n", g[i]);
  }

  fprintf(stderr, "DEBUG in %s (%d): End stcOptCG_Init\n", __FILE__, __LINE__);
#endif

  return;
}

void fn_print_Smat_stderr(const int nSmat, double *VecCG, MPI_Comm comm){
  int si, sj;
  double* S = (double*)calloc(nSmat*nSmat, sizeof(double));
  double* xs = (double*)calloc(nSmat, sizeof(double));

  for(si=0; si<nSmat; ++si){
    xs[si] = 1.0;
    fn_operate_by_S(nSmat, xs, S+si*nSmat, VecCG, comm);
    xs[si] = 0.0;
  }

  for(si=0; si<nSmat; ++si){
  for(sj=0; sj<nSmat; ++sj){
    fprintf(stderr, "%lg ", S[si+nSmat*sj]);
  }
  fprintf(stderr, "\n");
  }

  free(xs);
  free(S);
}

void fn_Rescale4SRCG(MPI_Comm comm) {
  int i, ismp;
  int pi; /* index for variational parameters */
  int rank;
  
  const int nPara=NPara;
  const int srOptSize=SROptSize;
  /* The rescale reparametrizes only the Slater block: Para is laid out as
     Proj | RBM | ProjBF | Slater | OptTrans (see SetMemory in setmemory.c).
     RBM/ProjBF/OptTrans parameters enter lnPsi non-linearly or are not
     divided below, so their O columns must not be scaled. */
  const int sltStart = NProj + FlagRBM*NRBM + NProjBF;
  const int sltEnd   = sltStart + NSlater;
  MPI_Comm_rank(comm, &rank);
  if (NProj <= 0 || NProj >= nPara || NSlater <= 0) {
    return;
  }
  #ifdef MVMC_SRCG_REAL
    double *srOptO=SROptOO_real;
    double *srOptHO=SROptHO_real;
    double *srOptOO=SROptOO_real + OFFSET*srOptSize;
    double *srOptO_Store=SROptO_Store_real;
  #else
    double complex *srOptO=SROptOO;
    double complex *srOptHO=SROptHO;
    double complex *srOptOO=SROptOO + OFFSET*srOptSize;
    double complex *srOptO_Store=SROptO_Store;
  #endif

  if (srOptO_Store == NULL) {
    if (rank == 0) {
      #ifdef MVMC_SRCG_REAL
      fprintf(stderr,
              "error: RescaleSmat requested but SROptO_Store_real is not allocated "
              "(NSRCG=%d, NStoreO=%d, AllComplexFlag=%d). "
              "Set NSRCG=1 or NStoreO!=0.\n",
              NSRCG, NStoreO, AllComplexFlag);
      #else
      fprintf(stderr,
              "error: RescaleSmat requested but SROptO_Store is not allocated "
              "(NSRCG=%d, NStoreO=%d, AllComplexFlag=%d). "
              "Set NSRCG=1 or NStoreO!=0.\n",
              NSRCG, NStoreO, AllComplexFlag);
      #endif
    }
    MPI_Abort(comm, EXIT_FAILURE);
  }

  double srOptOO_ProjMax,srOptOO_SlaterMax;
  double rescaleOO_SlaterRatio, rescaleO_SlaterRatio;
  double *r; /* the parameter change */
  
  RequestWorkSpaceDouble(OFFSET*nPara);
  r = GetWorkSpaceDouble(OFFSET*nPara);

  #pragma omp parallel for default(shared) private(pi)
  #pragma loop noalias
  for(pi=0;pi<OFFSET*nPara;pi++) {
    /* r[i] is temporarily used for diagonal elements of S */
    /* S[i][i] = OO[pi+1][pi+1] - OO[0][pi+1] * OO[0][pi+1]; */
    r[pi]   = CREAL(srOptOO[pi+OFFSET]) - CREAL(srOptO[pi+OFFSET]) * CREAL(srOptO[pi+OFFSET]);
#ifdef _DEBUG_STCOPT
  fprintf(stderr, "DEBUG in %s (%d): r[%d] = %lf\n", __FILE__, __LINE__, pi, r[pi]);
#endif
  }	
  
  srOptOO_ProjMax   = get_absmax(0,                OFFSET*NProj, r);
  srOptOO_SlaterMax = get_absmax(OFFSET*sltStart, OFFSET*sltEnd, r);
  if(srOptOO_ProjMax < 1e-10 ) {
     ReleaseWorkSpaceDouble();
     return;
  }
  if(srOptOO_SlaterMax < 1e-10 ) {
     srOptOO_SlaterMax = 1e-10 ; 
  }
  rescaleOO_SlaterRatio = srOptOO_ProjMax / srOptOO_SlaterMax ;
  rescaleO_SlaterRatio = sqrt(rescaleOO_SlaterRatio);
  
  #pragma omp parallel for default(shared) private(i)
  #pragma loop noalias
  for(i = OFFSET*sltStart; i < OFFSET*sltEnd; i ++ ) {
     srOptOO[i+OFFSET] *= rescaleOO_SlaterRatio;
     srOptO[i+OFFSET]  *= rescaleO_SlaterRatio;
     srOptHO[i+OFFSET] *= rescaleO_SlaterRatio;
  }

  #pragma omp parallel for default(shared) private(ismp, i)
  #pragma loop noalias
  for(ismp = 0; ismp < NVMCSample; ismp ++ ) {
    for(i = OFFSET*sltStart; i < OFFSET*sltEnd; i ++ ) {
     srOptO_Store[i+OFFSET + ismp*OFFSET*srOptSize] *= rescaleO_SlaterRatio;
    }
  }

  #pragma omp parallel for default(shared) private(i)
  #pragma loop noalias
  for(i = 0; i < NSlater; i ++ ) {
    Slater[i] /= rescaleO_SlaterRatio ; 
  } 

  ReleaseWorkSpaceDouble();

  return;
}



#undef fn_Rescale4SRCG

#undef fn_StochasticOptCG
#undef fn_StochasticOptCG_Init
#undef fn_StochasticOptCG_Main
#undef fn_StochasticOptPreconCG_DiagScale_Main
#undef fn_operate_by_S
#undef fn_print_Smat_stderr

#undef CREAL
#undef CIMAG
#undef OFFSET
#undef USE_IMAG
