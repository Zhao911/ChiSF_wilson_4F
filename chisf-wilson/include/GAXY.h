#ifndef GAXY_H
#define GAXY_H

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

_complex_ GA_XY_tree(qdata dat, int);

_complex_ GA_XY_1abcd(qdata dat, int, int, int);

_complex_ GA_XY_2ab(qdata dat, int, int, int);

_complex_ GA_XY_3abcd(qdata dat, int, int, int);

_complex_ GA_XY_4abcd(qdata dat, int, int, int);

_complex_ GA_XY_5abcd(qdata dat, int, int, int);

_complex_ GA_XY_6abcd(qdata dat, int, int, int);

_complex_ GA_XY_7ab(qdata dat, int, int, int);

_complex_ GA_XY_m0(qdata dat, int);

_complex_ GA_XY_zf(qdata dat, int);

_complex_ GA_XY_ds(qdata dat, int);

#endif
