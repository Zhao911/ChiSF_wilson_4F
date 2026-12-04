#ifndef VUTILS_H
#define VUTILS_H

#ifndef ALLOC_H
#include "alloc.h"
#endif
#ifndef SPINFLAVOUR_H
#include "spinflavour.h"
#endif

#ifndef QUTILS_H
#include "qutils.h"
#endif

_gamma_ V1(_vector_, qdata, double, double, double, int);

_gamma_ V2(_vector_, qdata, double, double, double, int);

_gamma_ Sclover(_vector_, double, double, int);

_vector_ vector_sd(_vector_, _vector_, int);

_vector_ dsv_product(_vector_, double);

_gamma_ Va(_vector_, _vector_, _vector_, qdata, double, double, double, int);

_gamma_ Vab(_vector_, _vector_, _vector_, _vector_, qdata, double, double, double, double, int,
            int);

_gamma_ sigma1(qdata dat, int f, int i, int j, int k, int s0, int t0, int u0, int s01, int t01,
               int u01);
_gamma_ sigma1_precomp(qdata dat, int f, _gamma_ (*prop)[dat.U][2], _vector_ q, int s0, int t0,
                       int u0, int s01, int t01, int u01);
_gamma_ sigma2(qdata dat, int i, int j, int k, int s0, int t0, int u0, int u01);
_gamma_ Gamma1(qdata dat, _gamma_ GX, int f1, int f2, int i, int j, int k, int x0, int s0, int t0,
               int u0, int s01, int t01, int u01);
_gamma_ Gamma1_precomp(qdata dat, _gamma_ GX, int f1, int f2, _gamma_ (*prop)[dat.U][2], _vector_ q,
                       int x0, int s0, int t0, int u0, int s01, int t01, int u01);

_gammaF_ Gamma1i(qdata dat, int, int, int, int, int, int, int, int, int, int, int, int);
_gammaF_ Gamma1i_precomp(qdata dat, int f1, int f2, _gamma_ (*prop)[dat.U][2], _vector_ q, int x0,
                         int s0, int t0, int u0, int s01, int t01, int u01);
_gammaF_ Gamma1ki(qdata dat, int, int, int, int, int, int, int, int, int, int, int, int, int);
_gammaF_ Gamma1ki_precomp(qdata dat, int f1, int f2, int dir, _gamma_ (*prop)[dat.U][2], _vector_ q,
                          int i, int j, int k, int x0, int s0, int t0, int u0, int s01, int t01,
                          int u01);

double Dp(_vector_, qdata, int, int, int, int);

double D(qdata, int, int, int, int);

double vector(_vector_, int);
void D_prop(qdata, double ******);

void Glu_prop(qdata dat, double (*D)[dat.L][dat.L][dat.L][dat.L][4]);
double mu_min(qdata, int);
double mu_max(qdata, int);
#endif
