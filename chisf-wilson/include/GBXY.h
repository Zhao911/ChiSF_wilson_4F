#ifndef GBXY_H
#define GBXY_H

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

_complex_ GB_XY_tree(qdata dat, int);

_complex_ GB_XY_1abcd(qdata dat, int, int, int);

_complex_ GB_XY_2ab(qdata dat, int, int, int);

_complex_ GB_XY_3abcd(qdata dat, int, int, int);

_complex_ GB_XY_4abcd(qdata dat, int, int, int);

_complex_ GB_XY_5abcd(qdata dat, int, int, int);

_complex_ GB_XY_6abcd(qdata dat, int, int, int);

_complex_ GB_XY_7ab(qdata dat, int, int, int);

_complex_ GB_XY_8ab(qdata dat, int, int, int);

_complex_ GB_XY_9ab(qdata dat, int, int, int);

_complex_ GB_XY_10abcd(qdata dat, int, int, int);

_complex_ GB_XY_11abcd(qdata dat, int, int, int);

_complex_ GB_XY_12ab(qdata dat, int, int, int);

_complex_ GB_XY_13ab(qdata dat, int, int, int);

_complex_ GB_XY_m0(qdata dat, int);

_complex_ GB_XY_zf(qdata dat, int);

_complex_ GB_XY_ds(qdata dat, int);

#endif
