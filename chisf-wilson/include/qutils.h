#ifndef QUTILS_H
#define QUTILS_H

#ifndef ALLOC_H
#include "alloc.h"
#endif

#ifndef SPINFLAVOUR_H
#include "spinflavour.h"
#endif

#define Pi 3.14159265359

#define a 1.0

#define Crd 4.0
#define C2r 1.333333333
#define Nc 3.0
#define tau 0.0

_interval_ ext_q(int, qdata);
_interval_ ext_g(int, qdata);

double sign(int, int);
double delta(int, int);
double theta(int, int);

double A(_vector_, double);
double W(_vector_, double);
double M(_vector_, double);
double W_tilde(_vector_, double);
_pm_ G(_vector_, qdata, double, double);
_pm_ H(_vector_, qdata, double, double);

_gammaF_ S(_vector_, qdata, double, double);

_gamma_ ADs(_vector_, qdata);

_gamma_ Sf_Q5p_Sfp(qdata dat, int, _gamma_ (*S1)[dat.U][2], int, _gamma_ (*S2)[dat.U][2], int, int,
                   int);
_gamma_ Sf_Qkp_Sfp(qdata dat, int, _gamma_ (*S1)[dat.U][2], int, _gamma_ (*S2)[dat.U][2], int, int,
                   int, int);
_gamma_ Sf_GX_Sfp(qdata dat, _gamma_, int, _gamma_ (*S1)[dat.U][2], int, _gamma_ (*S2)[dat.U][2],
                  int, int, int);
_gammaF_ Sf_Ps_Sfp(qdata dat, int t0, _gamma_ (*S1)[dat.U][2], int x0, _gamma_ (*S2)[dat.U][2],
                   int s0, int f1, int f2);
_gammaF_ Sf_Pks_Sfp(qdata dat, int t0, _gamma_ (*S1)[dat.U][2], int x0, _gamma_ (*S2)[dat.U][2],
                    int s0, int f1, int f2, int i, int j, int k, int dir);

#endif
