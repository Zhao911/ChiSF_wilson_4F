#ifndef GX12_H
#define GX12_H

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

_complex_ gX12_tree(qdata dat, _gamma_, int);

_complex_ gX12_1ab(qdata dat, _gamma_, int, int, int);

_complex_ gX12_2(qdata dat, _gamma_, int, int, int);

_complex_ gX12_3ab(qdata dat, _gamma_, int, int, int);

_complex_ gX12_4ab(qdata dat, _gamma_, int, int, int);

_complex_ gX12_5ab(qdata dat, _gamma_, int, int, int);

_complex_ gX12_6ab(qdata dat, _gamma_, int, int, int);

_complex_ gX12_7(qdata dat, _gamma_, int, int, int);

_complex_ gX12_m0(qdata dat, _gamma_, int);

_complex_ gX12_zf(qdata dat, _gamma_, int);

_complex_ gX12_ds(qdata dat, _gamma_, int);

#endif
