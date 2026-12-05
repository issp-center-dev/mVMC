#ifndef _SETMEMORY
#define _SETMEMORY

#include "mvmc_mpi.h"

void SetMemoryDef();
void FreeMemoryDef();
void SetMemory(MPI_Comm comm);
void FreeMemory();

#endif
