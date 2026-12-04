#ifndef XSF_WILSON_INTERNAL_H
#define XSF_WILSON_INTERNAL_H

#include <math.h>
#include <stdlib.h>
#include "alloc.h"
#include "dinvert.h"
#include "qutils.h"
#include "spinflavour.h"
#include "vutils.h"
#include "g1bb.h"
#include "gV12.h"
#include "gX12.h"
#include "GAXY.h"
#include "GBXY.h"
#include "GkAXY.h"
#include "GkBXY.h"

_gamma_ *wilson_contraction_workspace(size_t count);
_complex_ wilson_selfenergy_trace(qdata dat, _vector_ q, _gamma_ (*prop)[dat.U][2], int flavour,
                                  const _gamma_ *left, const _gamma_ *right, _gamma_ *workspace);
void wilson_vertex_chain(qdata dat, _vector_ q, int plus, const _gamma_ *left, const _gamma_ *right,
                         _gamma_ *chain);
_complex_ wilson_exchange_trace(qdata dat, _vector_ q, int reverse, const _gamma_ *left,
                                const _gamma_ *right);
_complex_ wilson_four_selfenergy(qdata dat, int x0, int p, int rank, int crossed, int spatial);
_complex_ wilson_four_exchange(qdata dat, int x0, int p, int rank, int crossed, int spatial,
                               int diagram);

#endif
