#ifndef GV12_H
#define GV12_H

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

_flavourC_ gV12_tree(qdata dat, int);

_flavourC_ gV12_1ab(qdata dat, int, int, int);

_flavourC_ gV12_2(qdata dat, int, int, int);

_flavourC_ gV12_3ab(qdata dat, int, int, int);

_flavourC_ gV12_4ab(qdata dat, int, int, int);

_flavourC_ gV12_5ab(qdata dat, int, int, int);

_flavourC_ gV12_6ab(qdata dat, int, int, int);

_flavourC_ gV12_7(qdata dat, int, int, int);

_flavourC_ gV12_8ab(qdata dat, int, int, int);

_flavourC_ gV12_9ab(qdata dat, int, int, int);

_flavourC_ gV12_10ab(qdata dat, int, int, int);

_flavourC_ gV12_zf(qdata dat, int);

_flavourC_ gV12_ds(qdata dat, int);

_flavourC_ gV12_m0(qdata dat, int);

_flavourC_ lV12_tree(qdata dat, int);

_flavourC_ lV12_1ab(qdata dat, int, int, int);

_flavourC_ lV12_2(qdata dat, int, int, int);

_flavourC_ lV12_3ab(qdata dat, int, int, int);

_flavourC_ lV12_4ab(qdata dat, int, int, int);

_flavourC_ lV12_5ab(qdata dat, int, int, int);

_flavourC_ lV12_6ab(qdata dat, int, int, int);

_flavourC_ lV12_7(qdata dat, int, int, int);

_flavourC_ lV12_8(qdata dat, int, int, int);

_flavourC_ lV12_9ab(qdata dat, int, int, int);

_flavourC_ lV12_10ab(qdata dat, int, int, int);

_flavourC_ lV12_zf(qdata dat, int x0);

_flavourC_ lV12_ds(qdata dat, int x0);

_flavourC_ lV12_m0(qdata dat, int x0);

#endif
