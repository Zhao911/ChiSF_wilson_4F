#ifndef SPINFLAVOUR_H
#define SPINFLAVOUR_H

#ifndef ALLOC_H
#include "alloc.h"
#endif

_complex_ Cproduct(_complex_, _complex_);
_complex_ Csum4(_complex_, _complex_, _complex_, _complex_);
_complex_ Csum8(_complex_, _complex_, _complex_, _complex_, _complex_, _complex_, _complex_,
                _complex_);
_complex_ Csum3(_complex_, _complex_, _complex_);
_complex_ Csum2(_complex_, _complex_);
_complex_ Cscalar_product(_complex_, double);
_complex_ Cdiff2(_complex_, _complex_);

_gamma_ gamma5(void);
_gamma_ gamma05(void);
_gamma_ gammamu(int);
_gamma_ Id(void);
_gamma_ sigma(int, int);
_gamma_ T(int, int);
_gamma_ Ttilde(int, int);
void gamma_init(_gamma_ *);

_gammaFpm_ Qtilde(void);
_gammapm_ P(void);
_gammapm_ Pk(int);

_gamma_ G12_O5(void);
_gamma_ G12_O5p(void);
_gamma_ G21_O5p(void);
_gamma_ G21_O5(void);

_gamma_ G12_Ok(int);
_gamma_ G21_Okp(int);
_gamma_ G21_Ok(int);
_gamma_ G12_Okp(int);

_gamma_ Q5(int, int);
_gamma_ Qk(int, int, int);
_gamma_ Q5p(int, int);
_gamma_ Qkp(int, int, int);

_gamma_ Dscalar_gamma_product(_gamma_, double);
_gamma_ Cscalar_gamma_product(_gamma_, _complex_);

_gamma_ gamma_product(_gamma_, _gamma_);
_gamma_ gamma_product3(_gamma_, _gamma_, _gamma_);
_gamma_ gamma_product4(_gamma_, _gamma_, _gamma_, _gamma_);
_gamma_ gamma_product5(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_);
_gamma_ gamma_product6(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_);
_gamma_ gamma_product7(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_);
_gamma_ gamma_product8(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_);
_gamma_ gamma_product9(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_,
                       _gamma_);
_gamma_ gamma_product10(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_,
                        _gamma_, _gamma_);
_gamma_ gamma_product11(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_,
                        _gamma_, _gamma_, _gamma_);
_gamma_ gamma_product12(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_,
                        _gamma_, _gamma_, _gamma_, _gamma_);

_complex_ gamma_trace(_gamma_);
_complex_ gamma_trace2(_gamma_, _gamma_);
_complex_ gamma_trace3(_gamma_, _gamma_, _gamma_);
_complex_ gamma_trace4(_gamma_, _gamma_, _gamma_, _gamma_);
_complex_ gamma_trace5(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_);
_complex_ gamma_trace6(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_);
_complex_ gamma_trace7(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_);
_complex_ gamma_trace8(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_);
_complex_ gamma_trace9(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_,
                       _gamma_);
_complex_ gamma_trace10(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_,
                        _gamma_, _gamma_);
_complex_ gamma_trace11(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_,
                        _gamma_, _gamma_, _gamma_);
_complex_ gamma_trace12(_gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_, _gamma_,
                        _gamma_, _gamma_, _gamma_, _gamma_);
_gamma_ gamma_sum(_gamma_, _gamma_);
_gamma_ gamma_sum3(_gamma_, _gamma_, _gamma_);
_gamma_ gamma_sum4(_gamma_, _gamma_, _gamma_, _gamma_);
_gamma_ bil_type(int);
_gammaF_ fer4_struct(int);
char *corr(int);
char *bil_name(int);
char *flav_type(int, int);
#endif
