#ifndef DINVERT_H
#define DINVERT_H

#ifndef LAPACKE_H
#include "lapacke.h"
#endif

#ifndef SPINFLAVOUR_H
#include "spinflavour.h"
#endif

#ifndef QUTILS_H
#include "qutils.h"
#endif

void zgeTranspose(double complex *, double complex *, int);
void MatrixComplexInverse(double complex *, double complex *, int);
void _free2(double complex **);
void XSf_prop(qdata dat, _gammaF_ (*aptr)[dat.L][dat.L][dat.U][dat.U], int);
_gamma_ *****Sf_num(qdata);
void ChiSf_num(qdata dat, int, int, int, int, _gamma_ (*prop)[dat.U][2]);
_gammaF_ *****ChiSf_numneg(qdata);
_gamma_ prop(_gammaF_ *****, int, int, int, int, int, int);
void allocate2G_prop(qdata dat, double complex (**aptr)[4][dat.L][dat.L]);

#endif
