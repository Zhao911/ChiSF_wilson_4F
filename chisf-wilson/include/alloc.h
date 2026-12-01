#ifndef ALLOC_H
#define ALLOC_H

typedef struct _complex_ {
    double re;
    double im;
} _complex_;

typedef struct _spinor_ {
    _complex_ c1;
    _complex_ c2;
    _complex_ c3;
    _complex_ c4;
} _spinor_;

typedef struct _gamma_ {
    _spinor_ c1;
    _spinor_ c2;
    _spinor_ c3;
    _spinor_ c4;
} _gamma_;

typedef struct _gammaF_ {
    _gamma_ u;
    _gamma_ d;
} _gammaF_;

typedef struct _gammapm_ {
    _gamma_ p;
    _gamma_ m;
} _gammapm_;

typedef struct _gammaFpm_ {
    _gammaF_ p;
    _gammaF_ m;
} _gammaFpm_;

typedef struct _flavour_ {
    double u;
    double d;
} _flavour_;

typedef struct _flavourC_ {
    _complex_ u;
    _complex_ d;
} _flavourC_;

typedef struct _vector_ {
    double x;
    double y;
    double z;
} _vector_;

extern _vector_ zero;

typedef struct _Cvector_ {
    _complex_ x;
    _complex_ y;
    _complex_ z;
} _Cvector_;

typedef struct _pm_ {
    double p;
    double m;
} _pm_;

typedef struct _qdata_ {

    _vector_ theta;
    double m;
    int L;
    int T;
    int U;
    double csw;
    double zf;
    double ds;
    int corr_type;
    int k_dir;
    int bil;
    int comp_g1;
    int comp_l1;
    int comp_gV;
    int comp_lV;
    int comp_gX;
    int comp_GA;
    int comp_GB;
    int comp_GkA;
    int comp_GkB;
    int comp_par;
    int f1;
    int f2;
    int f3;
    int f4;
    int diag_g;
    int read_f;

} qdata;
typedef struct _corrtype_ {
    char *first;
    char *second;
} _corrtype_;
typedef struct _interval_ {

    int xi;
    int xf;

} _interval_;

static inline int xsf_work_start(unsigned long long total, int p, int rank) {
    return (int)((total * (unsigned long long)rank) / (unsigned long long)p);
}

static inline int xsf_work_end(unsigned long long total, int p, int rank) {
    return (int)((total * (unsigned long long)(rank + 1)) / (unsigned long long)p);
}

_complex_ **calloc2(int, int);
_complex_ ***calloc3(int, int, int);
_complex_ ****calloc4(int, int, int, int);
_gamma_ *****calloc5(int, int, int, int, int);
_gammaF_ *****calloc5F(int, int, int, int, int);
double ******calloc6D(int, int, int, int, int, int);
_gamma_ *******calloc7(int, int, int, int, int, int, int);
_gamma_ ********calloc8(int, int, int, int, int, int, int, int);
void allocate2GF(qdata dat, _gamma_ (**aptr)[dat.U][2]);
void allocateG2(qdata dat, _gamma_ (**aptr)[dat.U]);
void allocate2D(qdata dat, _complex_ (**aptr)[4][dat.L][dat.L]);
void allocate5(qdata dat, _gamma_ (**aptr)[dat.L][dat.L][dat.U][dat.U]);
void allocate5F(qdata dat, _gammaF_ (**aptr)[dat.L][dat.L][dat.U][dat.U]);
void allocate6D(qdata dat, double (**aptr)[dat.L][dat.L][dat.L][dat.L][4]);
void free2(_complex_ **);
void free3(_complex_ ***);
void free4(_complex_ ****);
void free5(_gamma_ *****);
void free5F(_gammaF_ *****);
void free6D(double ******);
void free7(_gamma_ *******);
void free8(_gamma_ ********);

#endif
