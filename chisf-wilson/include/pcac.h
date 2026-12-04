#ifndef PCAC_H
#define PCAC_H

#ifndef ALLOC_H
#include "alloc.h"
#endif

#ifndef QUTILS_H
#include "qutils.h"
#endif

#ifndef VUTILS_H
#include "vutils.h"
#endif

#ifndef SPINFLAVOUR_H
#include "spinflavour.h"
#endif

_gamma_ nGamma(void);

_gamma_ Sn_G(_gamma_ *****, int, int, int, qdata, int, int, int);

double fnA_tree(_gamma_ *****, int, int, int, qdata, int);

double fnP_tree(_gamma_ *****, int, int, int, qdata, int);

double fnA_1ab(_gamma_ *****, double ******, int, int, int, qdata, int);

double fnA_2(_gamma_ *****, double ******, int, int, int, qdata, int);

double fnA_3ab(_gamma_ *****, double ******, int, int, int, qdata, int, int, int, int);

double fnA_4ab(_gamma_ *****, double ******, int, int, int, qdata, int, int, int, int);

_gamma_ nsigma1sf(_gamma_ *****, double ******, int, int, int, qdata, int, int, int, int, int, int);

_gamma_ nsigma2sf(double ******, int, int, int, qdata, int, int, int, int);

double fnA_5ab(_gamma_ *****, double ******, int, int, int, qdata, int, int, int, int, int, int,
               int);

double fnA_6ab(_gamma_ *****, double ******, int, int, int, qdata, int, int, int, int, int);

_gamma_ nGamma1sf(_gamma_ *****, double ******, int, int, int, qdata, int, int, int, int, int, int,
                  int);

double fnA_7(_gamma_ *****, double ******, int, int, int, qdata, int, int, int, int, int, int, int);

double fnA12_m0(_gamma_ *****, int, qdata, int);

double nParallel_Sum_pcac(_gamma_ *****, double ******, int, qdata, int, int);
double nParallel_Sum_SF(_gamma_ *****, double ******, int, qdata, int, int);

#endif
