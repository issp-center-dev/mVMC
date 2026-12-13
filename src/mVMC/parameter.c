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
 * Variational parameters
 *-------------------------------------------------------------
 * by Satoshi Morita
 *-------------------------------------------------------------*/
#include <ctype.h>
#include "parameter.h"
#include "backflow.h"
#include "phonon_mvmc.h"
#ifndef _SRC_PARAMETER
#define _SRC_PARAMETER

#define D_AmpMax             4.0

/* initialize variational parameters */
void InitParameter() {
  int i;
  //printf("AllComplexFlag=%d \n",AllComplexFlag);
  #pragma omp parallel for default(shared) private(i)
  for(i=0;i<NProj;i++) Proj[i] = 0.0;

  if (FlagRBM) {
    if(AllComplexFlag==0){
      for(i=0;i<NRBM;i++){
        if(OptFlag[2*i+2*NProj] > 0){ //TBC
          RBM[i]  =   0.01*(genrand_real2() -0.5)/(double)Nneuron; /* uniform distribution [0,1) */
        } else {
          RBM[i] = 0.0;
        }
      }
    }else{
      for(i=0;i<NRBM;i++){
        if(OptFlag[2*i+2*NProj] > 0){ //TBC
          RBM[i]  =   1e-2*genrand_real2()*cexp(2.0*I*M_PI*genrand_real2());
          //RBM[i]  =   1e-2*genrand_real2()*cexp(2.0*I*M_PI*genrand_real2())/(double)Nneuron;
        } else {
          RBM[i] = 0.0;
        }
      }
    }
  }

  BFInitParameters();

  if(AllComplexFlag==0){
    for(i=0;i<NSlater;i++){
      if(OptFlag[2*i+2*NProj + 2*FlagRBM*NRBM + 2*NProjBF] > 0){ //TBC
        Slater[i] =  2*(genrand_real2()-0.5); /* uniform distribution [-1,1) */
        //Slater[i] =  1*genrand_real2(); /* uniform distribution [0,1) */
        //Slater[i] += 1*I*genrand_real2(); /* uniform distribution [0,1) */
        //printf("DEBUG: i=%d slater=%lf %lf \n",i,creal(Slater[i]),cimag(Slater[i]));
      } else {
        Slater[i] = 0.0;
      }
    }
  }
  else{
    for(i=0;i<NSlater;i++){
      if(OptFlag[2*i+2*NProj + 2*FlagRBM*NRBM + 2*NProjBF] > 0){ //TBC
        Slater[i] =  2*(genrand_real2()-0.5); /* uniform distribution [-1,1) */
        Slater[i] += 2*I*(genrand_real2()-0.5); /* uniform distribution [-1,1) */
        Slater[i] /=sqrt(2.0);
        //printf("i=%d: %lf %lf \n",i,creal(Slater[i]),cimag(Slater[i]));
      } else {
        Slater[i] = 0.0;
      }
    }
  }

  for(i=0;i<NOptTrans;i++){
    OptTrans[i] = ParaQPOptTrans[i];
  }

  PhononInitParameter();

  return;
}

/* Para stores the same ordered sequence of parameters as the output writer. */
static int setRestartParameter(int i, double re, double im, const char *file, size_t line) {
  if (!isfinite(re) || !isfinite(im)) {
    fprintf(stderr, "Error in %s, line %zu: nonfinite value for parameter %d.\n", file, line, i);
    return 1;
  }
  if (im != 0.0 && i < NGutzwillerIdx + NJastrowIdx + NSpinJastrowIdx) {
    const char *factor = "Gutzwiller";
    int idx = i;
    if (i >= NGutzwillerIdx + NJastrowIdx) {
      factor = "SpinJastrow";
      idx -= NGutzwillerIdx + NJastrowIdx;
    } else if (i >= NGutzwillerIdx) {
      factor = "Jastrow";
      idx -= NGutzwillerIdx;
    }
    fprintf(stderr, "Error in %s, line %zu: %s[%d] requires a zero imaginary part.\n",
            file, line, factor, idx);
    return 1;
  }
  Para[i] = re + im*I;
  return 0;
}

int ReadInitParameter(char *initFile) {
  FILE *fp = fopen(initFile, "r");
  const size_t expected = 6 + 3 * (size_t)NPara;
  char *line = NULL;
  size_t size = 0, row = 0, field = 0;
  ssize_t length;
  double re = 0.0, im = 0.0;
  int info = 0, haveRecord = 0;
  if (fp == NULL) {
    perror(initFile);
    return 1;
  }
  while ((length = getline(&line, &size, fp)) >= 0) {
    char *cursor = line;
    row++;
    if (memchr(line, '\0', (size_t)length) != NULL) {
      fprintf(stderr, "Error in %s, line %zu: expected a text restart record.\n", initFile, row);
      info = 1;
      break;
    }
    while (*cursor != '\0') {
      char *end;
      double value;
      while (isspace((unsigned char)*cursor)) cursor++;
      if (*cursor == '\0') break;
      if (field == expected) {
        fprintf(stderr, "Error in %s, line %zu: extra fields after a complete restart record.\n",
                initFile, row);
        info = 1;
        break;
      }
      value = strtod(cursor, &end);
      if (end == cursor || (*end != '\0' && !isspace((unsigned char)*end))) {
        fprintf(stderr, "Error in %s, line %zu: invalid number at restart field %zu.\n",
                initFile, row, field + 1);
        info = 1;
        break;
      }
      /* The first two triplets hold energy moments. Each following triplet
       * contains the real part, imaginary part and uncertainty. */
      if (field >= 6) {
        switch (field % 3) {
          case 0: re = value; break;
          case 1: im = value; break;
          case 2: info = setRestartParameter((int)((field - 6) / 3), re, im, initFile, row); break;
        }
        if (info) break;
      }
      field++;
      cursor = end;
    }
    if (info) break;
    /* Writers put each record on one line. Hand-written initial states also
     * wrap long records, e.g. putting the last OptTrans triplet on a new line. */
    if (field == expected) {
      haveRecord = 1;
      field = 0;
    }
  }
  if (!info && (ferror(fp) || !feof(fp))) {
    fprintf(stderr, "Error reading restart file %s.\n", initFile);
    info = 1;
  } else if (!info && field != 0) {
    fprintf(stderr, "Error in %s: incomplete restart record (%zu of %zu fields).\n",
            initFile, field, expected);
    info = 1;
  } else if (!info && !haveRecord) {
    fprintf(stderr, "Error in %s: no restart records.\n", initFile);
    info = 1;
  }
  free(line);
  fclose(fp);
  return info;
}

/* sync and modify variational parameters */
void SyncModifiedParameter(MPI_Comm comm) {
  double gShift=0.0;
  double xmax,ratio;
  int i;

#ifdef _mpi_use
  int size;
  MPI_Comm_size(comm, &size);
  if(size>1) MPI_Bcast(Para, NPara, MPI_DOUBLE_COMPLEX, 0, comm);
#endif /* _mpi_use */

  /***** shift correlation factors *****/
  /* These shifts are gauge transformations only at fixed particle number.
   * In GC mode they change the relative weights of particle-number sectors,
   * just as an overall Slater rescale does, so preserve the raw parameters. */
  if(FlagGrandCanonical == 0) {
    /* shift the DH correlation factors */
    if(FlagShiftDH2==1) gShift += shiftDH2();
    if(FlagShiftDH4==1) gShift += shiftDH4();
    /* shift the Gutzwiller factors */
    for(i=0;i<NGutzwillerIdx;i++) Proj[i] += gShift;
    /* shift the Gutzwiller-Jastrow factors */
    if(FlagShiftGJ==1) shiftGJ();
  }

  /***** rescale Slater *****/
  xmax = cabs(Slater[0]);
  for(i=1;i<NSlater;i++){
    if(xmax < cabs(Slater[i])) xmax = cabs(Slater[i]);
  }
  /* The overall pairing scale is a physical fugacity in the GC wave function:
   * multiplying f changes the relative weights of the N=0,2,... sectors.
   * Preserve that degree of freedom (and the exactly-zero vacuum) while
   * retaining the canonical normalization byte-for-byte. */
  ratio = FlagGrandCanonical != 0 ? 1.0 : D_AmpMax/xmax;
  #pragma omp parallel for default(shared) private(i)
  for(i=0;i<NSlater;i++) Slater[i] *= ratio;

  /***** normalize OptTrans *****/
  if(FlagOptTrans>0){
    xmax = cabs(OptTrans[0]);
    for(i=1;i<NOptTrans;++i) {
      if(xmax < cabs(OptTrans[i])) xmax = cabs(OptTrans[i]);
    }
    //ratio = 1.0/copysign(xmax, OptTrans[0]);
    ratio = 1.0/xmax; //TBC
    #pragma omp parallel for default(shared) private(i)
    for(i=0;i<NOptTrans;++i) {
      OptTrans[i] *= ratio;
    }
  }

  BFRefreshRealLookupTables();
  PhononSyncParameter(comm);

  return;
}

/* shift Gutzwiller-Jastrow factor */
void shiftGJ() {
  double shift=0.0;
  const int n = NGutzwillerIdx+NJastrowIdx;
  int i;

  if(NGutzwillerIdx==0||NJastrowIdx==0) return;

  for(i=0;i<n;i++) {
    shift += creal(Proj[i]); // TBC
  }
  shift /= (double)n;

  for(i=0;i<n;i++) {
    Proj[i] -= shift;
  }

  return;
}

/* shift 2-site DH Correlation factor */
/* The return value is gutzwiller shift width */
double shiftDH2() {
  double gShift=0.0;
  double shift;
  int xn,n0,n1,n2,offset;

  if(NDoublonHolon2siteIdx==0) return 0.0;

  /* 2-site doublon-holon correlation factor */
  offset = NGutzwillerIdx + NJastrowIdx + NSpinJastrowIdx;
  for(xn=0;xn<2*NDoublonHolon2siteIdx;xn++) { /* factor 2: d or h */
    /* n = offset + xn + (xdh+2*xm)*xNDoublonHolon2siteIdx; */
    n0 = offset + xn;
    n1 = n0 + 2*NDoublonHolon2siteIdx;
    n2 = n0 + 4*NDoublonHolon2siteIdx;
    shift = (creal(Proj[n0])+creal(Proj[n1])+creal(Proj[n2]))/3.0; //TBC
    Proj[n0] -= shift;
    Proj[n1] -= shift;
    Proj[n2] -= shift;
    gShift += shift;
  }

  return gShift;
}

/* shift 4-site DH Correlation factor */
/* The return value is gutzwiller shift width */
double shiftDH4() {
  double gShift=0.0;
  double shift;
  int xn,n0,n1,n2,n3,n4,offset;

  if(NDoublonHolon4siteIdx==0) return 0.0;

  offset = NGutzwillerIdx + NJastrowIdx + NSpinJastrowIdx + 6*NDoublonHolon2siteIdx;
  for(xn=0;xn<2*NDoublonHolon4siteIdx;xn++) { /* factor 2: d or h */
    /* n = offset + xn + (xdh+2*xm)*xNDoublonHolon4siteIdx; */
    n0 = offset + xn;
    n1 = n0 + 2*NDoublonHolon4siteIdx;
    n2 = n0 + 4*NDoublonHolon4siteIdx;
    n3 = n0 + 6*NDoublonHolon4siteIdx;
    n4 = n0 + 8*NDoublonHolon4siteIdx;
    shift = (creal(Proj[n0])+creal(Proj[n1])+creal(Proj[n2])+creal(Proj[n3])+creal(Proj[n4]))/5.0; //TBC
    Proj[n0] -= shift;
    Proj[n1] -= shift;
    Proj[n2] -= shift;
    Proj[n3] -= shift;
    Proj[n4] -= shift;
    gShift += shift;
  }

  return gShift;
}

void SetFlagShift() {
  int i,start,end;

  /* Gutzwiller */
  FlagShiftGJ=0;
  FlagShiftDH2=0;
  FlagShiftDH4=0;
  if(NGutzwillerIdx==0) return; // no Gutz -> do nothing
  start = 0;
  end = start + NGutzwillerIdx;
  for(i=start;i<end;i++) {
    if(OptFlag[2*i]!=1) return;   // fixed Gutx -> do nothing
  }
  
  /* Jastrow */
  if(NJastrowIdx>0) {
    start = end;
    end   = start + NJastrowIdx;
    FlagShiftGJ=1; // unfixed J -> FlagShift on
    for(i=start;i<end;i++) {
      if(OptFlag[2*i]!=1) {       // fixed jast -> do nothing
        FlagShiftGJ=0;
        break;
      }
    }
  }

  /* Skip SpinJastrow (no shift needed) */
  end += NSpinJastrowIdx;

  /* 2-site Doublon-Holon */
  if(NDoublonHolon2siteIdx>0) {
    start = end;
    end   = start + 6*NDoublonHolon2siteIdx;
    FlagShiftDH2=1;         // unfixed D-H -> FlagShift on
    for(i=start;i<end;i++) {
      if(OptFlag[2*i]!=1) { // fixed D-H -> do nothing
        FlagShiftDH2=0;
        break;
      }
    }
  }
  
  /* 4-site Doublon-Holon */
  if(NDoublonHolon4siteIdx>0) {
    start = end;
    end   = start + 10*NDoublonHolon4siteIdx;
    FlagShiftDH4=1;         // unfixed D-H -> FlagShift on
    for(i=start;i<end;i++) { 
      if(OptFlag[2*i]!=1) { // fixed D-H -> do nothing
        FlagShiftDH4=0;
        break;
      }
    }
  }
  
  return;
}
#endif
