#ifndef _BACKFLOW
#define _BACKFLOW

#include <stdio.h>
#include "mvmc_mpi.h"

int BFComputeSizes(int nBackFlowIdx, int nrange, int nzBF,
                   int *nrangeIdx, int *nBFIdxTotal, int *nProjBF);
int BFValidateSettings(int hasBF, int hasBFRange, int backflowSupported);
int BFValidateFszDefinitionDetails(void);
int BFValidateSeamTransforms(void);
int BFUseCanonicalNonFszPath(void);
int BFDefIntCount(void);
int BFWorkIntCount(void);
int BFReadRange(FILE *fp, const char *defname);
int BFReadDefinition(FILE *fp, int *optFlag, int *countIdx, const char *defname);
void BFBindDefTables(int **pInt);
void BFFreeDefTables(void);
void BFAbortAfterDiagnostic(MPI_Comm reporters);
void BFAllocRuntime(MPI_Comm comm);
void BFFreeRuntime(void);
void BFInitParameters(void);
void BFSetupIndex(void);
void BFRefreshRealLookupTables(void);

#endif
