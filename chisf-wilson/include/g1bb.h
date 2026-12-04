#ifndef G1BB_H
#define G1BB_H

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

_complex_ g12_tree(qdata dat);
_complex_ g12_1ab(qdata dat, int, int);
_complex_ g12_2(qdata dat, int);
_complex_ g12_3ab(qdata dat, int, int);
_complex_ g12_4ab(qdata dat, int);
_complex_ g12_5ab(qdata dat, int, int);
_complex_ g12_6ab(qdata dat, int, int);
_complex_ g12_7(qdata dat, int);
_complex_ g12_8ab(qdata dat, int, int);
_complex_ g12_9(qdata dat, int);
_complex_ g12_10ab(qdata dat, int, int);
_complex_ g12_11ab(qdata dat, int);
_complex_ g12_12ab(qdata dat, int, int);
_complex_ g12_13ab(qdata dat, int);

_complex_ g12_zf(qdata dat);
_complex_ g12_ds(qdata dat);
_complex_ g12_m0(qdata dat);

_complex_ l12_tree(qdata dat, int);
_complex_ l12_1ab(qdata dat, int, int);
_complex_ l12_2(qdata dat, int);
_complex_ l12_3ab(qdata dat, int, int);
_complex_ l12_4ab(qdata dat, int);
_complex_ l12_5ab(qdata dat, int, int);
_complex_ l12_6ab(qdata dat, int, int);
_complex_ l12_7(qdata dat, int);
_complex_ l12_8ab(qdata dat, int, int);
_complex_ l12_9(qdata dat, int);
_complex_ l12_10ab(qdata dat, int, int);
_complex_ l12_11ab(qdata dat, int);
_complex_ l12_12ab(qdata dat, int, int);
_complex_ l12_13ab(qdata dat, int);

_complex_ l12_zf(qdata dat);
_complex_ l12_ds(qdata dat);
_complex_ l12_m0(qdata dat);

#endif
