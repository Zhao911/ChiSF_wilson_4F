#ifndef DINVERT_C
#define DINVERT_C

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <lapacke.h>
#include <complex.h>
#include <spinflavour.h>
#include <qutils.h>
#include <dinvert.h>

double complex **_calloc2(int N1, int N2) {

    int i;
    double complex **p = calloc(N1, sizeof(double complex *));
    *p = calloc(N1 * N2, sizeof(double complex));
    for (i = 0; i < N1; i++) {
        *(p + i) = *p + i * N2;
    }

    return p;
}
void _free2(double complex **p) {
    if (p == NULL)
        return;
    free(p[0]);
    free(p);
}
void allocate2G_prop(qdata dat, double complex (**aptr)[4][dat.L][dat.L]) {
    *aptr = calloc(4, sizeof(**aptr));
}
void zgeTranspose(double complex *Transposed, double complex *M, int n) {

    int i, j;
    for (i = 0; i < n; i++)

        for (j = 0; j < n; j++)
            Transposed[i + n * j] = M[i * n + j];
}

void MatrixComplexInverse(double complex *invA, double complex *A, int n) {

    double complex *tempA;

    tempA = (double complex *)malloc(n * n * sizeof(double complex));
    int *nu = malloc(n * sizeof(int));

    zgeTranspose(tempA, A, n);

    LAPACKE_zgetrf(LAPACK_ROW_MAJOR, n, n, tempA, n, nu);

    LAPACKE_zgetri(LAPACK_ROW_MAJOR, n, tempA, n, nu);

    zgeTranspose(invA, tempA, n);

    free(tempA);
    free(nu);
}

typedef struct _chisf_cache_ {
    int initialized;
    int L;
    int U;
    double m;
    double zf;
    double ds;
    _vector_ theta;
    size_t nkeys;
    size_t prop_bytes;
    size_t bytes_used;
    size_t byte_limit;
    _gamma_ **blocks;
} _chisf_cache_;

static _chisf_cache_ chisf_cache = {0};

static size_t chisf_cache_limit_bytes(void) {
    const char *env = getenv("XSF_CHISF_CACHE_MB");
    double mb = env == NULL ? 1024.0 : atof(env);
    if (mb <= 0.0) {
        return 0;
    }
    return (size_t)(mb * 1024.0 * 1024.0);
}

static void chisf_cache_clear(void) {
    if (chisf_cache.blocks != NULL) {
        for (size_t n = 0; n < chisf_cache.nkeys; n++) {
            free(chisf_cache.blocks[n]);
        }
        free(chisf_cache.blocks);
    }
    memset(&chisf_cache, 0, sizeof(chisf_cache));
}

static int chisf_cache_matches(qdata dat) {
    return chisf_cache.initialized && chisf_cache.L == dat.L && chisf_cache.U == dat.U &&
           chisf_cache.m == dat.m && chisf_cache.zf == dat.zf && chisf_cache.ds == dat.ds &&
           chisf_cache.theta.x == dat.theta.x && chisf_cache.theta.y == dat.theta.y &&
           chisf_cache.theta.z == dat.theta.z;
}

static int chisf_cache_prepare(qdata dat) {
    size_t limit = chisf_cache_limit_bytes();
    if (limit == 0) {
        chisf_cache_clear();
        return 0;
    }
    if (chisf_cache_matches(dat)) {
        return chisf_cache.blocks != NULL;
    }
    chisf_cache_clear();
    chisf_cache.L = dat.L;
    chisf_cache.U = dat.U;
    chisf_cache.m = dat.m;
    chisf_cache.zf = dat.zf;
    chisf_cache.ds = dat.ds;
    chisf_cache.theta = dat.theta;
    chisf_cache.nkeys = 2u * (size_t)dat.L * (size_t)dat.L * (size_t)dat.L;
    chisf_cache.prop_bytes = (size_t)dat.U * (size_t)dat.U * 2u * sizeof(_gamma_);
    chisf_cache.byte_limit = limit;
    chisf_cache.blocks = calloc(chisf_cache.nkeys, sizeof(chisf_cache.blocks[0]));
    if (chisf_cache.blocks == NULL) {
        chisf_cache_clear();
        return 0;
    }
    chisf_cache.initialized = 1;
    return 1;
}

static size_t chisf_cache_key(qdata dat, int i, int j, int k, int mom) {
    size_t sign = mom == 1 ? 0u : 1u;
    return (((sign * (size_t)dat.L + (size_t)i) * (size_t)dat.L + (size_t)j) * (size_t)dat.L +
            (size_t)k);
}

static int chisf_cache_fetch(qdata dat, int i, int j, int k, int mom, _gamma_ (*Prop)[dat.U][2]) {
    if ((mom != 1 && mom != -1) || i < 0 || j < 0 || k < 0 || i >= dat.L || j >= dat.L ||
        k >= dat.L) {
        return 0;
    }
    if (!chisf_cache_prepare(dat)) {
        return 0;
    }
    size_t key = chisf_cache_key(dat, i, j, k, mom);
    if (chisf_cache.blocks[key] == NULL) {
        return 0;
    }
    memcpy(Prop, chisf_cache.blocks[key], chisf_cache.prop_bytes);
    return 1;
}

static void chisf_cache_store(qdata dat, int i, int j, int k, int mom, _gamma_ (*Prop)[dat.U][2]) {
    if (!chisf_cache_matches(dat) || chisf_cache.blocks == NULL) {
        return;
    }
    size_t key = chisf_cache_key(dat, i, j, k, mom);
    if (chisf_cache.blocks[key] != NULL) {
        return;
    }
    if (chisf_cache.bytes_used + chisf_cache.prop_bytes > chisf_cache.byte_limit) {
        return;
    }
    _gamma_ *block = malloc(chisf_cache.prop_bytes);
    if (block == NULL) {
        return;
    }
    memcpy(block, Prop, chisf_cache.prop_bytes);
    chisf_cache.blocks[key] = block;
    chisf_cache.bytes_used += chisf_cache.prop_bytes;
}

_gamma_ *****Sf_num(qdata dat) {

    int i, j, k, i1, j1, t, s;
    int N = 4 * dat.T;

    _vector_ pp, ph, pt;
    double alpha, ph2;

    double complex Pp[4][4] = {
        {0.5, 0, 0.5, 0}, {0, 0.5, 0, 0.5}, {0.5, 0, 0.5, 0}, {0, 0.5, 0, 0.5}};
    double complex Pm[4][4] = {
        {0.5, 0, -0.5, 0}, {0, 0.5, 0, -0.5}, {-0.5, 0, 0.5, 0}, {0, -0.5, 0, 0.5}};

    double complex *Dt = malloc(N * N * sizeof(double complex)), Sf[N][N];
    double complex **Dop = _calloc2(N, N);
    double complex *S = calloc(N * N, sizeof(double complex));

    _gamma_ *****Sprop = calloc5(dat.L, dat.L, dat.L, dat.T, dat.T);

    for (i = 0; i < dat.L; i++) {
        for (j = 0; j < dat.L; j++) {
            for (k = 0; k < dat.L; k++) {

                pp.x = (2 * Pi * i + dat.theta.x) / dat.L;
                pp.y = (2 * Pi * j + dat.theta.y) / dat.L;
                pp.z = (2 * Pi * k + dat.theta.z) / dat.L;
                ph.x = 2 * sin(pp.x / 2.0);
                ph.y = 2 * sin(pp.y / 2.0);
                ph.z = 2 * sin(pp.z / 2.0);
                pt.x = sin(pp.x);
                pt.y = sin(pp.y);
                pt.z = sin(pp.z);
                ph2 = ph.x * ph.x + ph.y * ph.y + ph.z * ph.z;
                alpha = 1.0 + dat.m + 0.5 * ph2;
                double complex B[4][4] = {{alpha, 0, pt.z, pt.x - I * pt.y},
                                          {0, alpha, pt.x + I * pt.y, -pt.z},
                                          {-pt.z, -pt.x + I * pt.y, alpha, 0},
                                          {-pt.x - I * pt.y, pt.z, 0, alpha}};

                for (t = 0; t < dat.T; t++) {
                    for (i1 = 0; i1 < 4; i1++) {
                        for (j1 = 0; j1 < 4; j1++) {

                            Dop[4 * t + i1][4 * t + j1] = B[i1][j1];

                            if (t < dat.T - 1) {

                                Dop[4 * (t + 1) + i1][4 * t + j1] = -Pp[i1][j1];
                                Dop[4 * t + i1][4 * (t + 1) + j1] = -Pm[i1][j1];
                            }
                        }
                    }
                }

                for (i1 = 0; i1 < N; i1++) {
                    for (j1 = 0; j1 < N; j1++) {

                        Dt[i1 * N + j1] = Dop[i1][j1];
                    }
                }

                MatrixComplexInverse(S, Dt, N);

                for (i1 = 0; i1 < N; i1++) {
                    for (j1 = 0; j1 < N; j1++) {

                        Sf[i1][j1] = S[i1 * N + j1];
                    }
                }

                for (t = 1; t < dat.L; t++) {
                    for (s = 1; s < dat.L; s++) {

                        Sprop[i][j][k][t - 1][s - 1].c1.c1.re =
                            creal(Sf[(t - 1) * 4 + 0][(s - 1) * 4 + 0]);
                        Sprop[i][j][k][t - 1][s - 1].c2.c1.re =
                            creal(Sf[(t - 1) * 4 + 1][(s - 1) * 4 + 0]);
                        Sprop[i][j][k][t - 1][s - 1].c3.c1.re =
                            creal(Sf[(t - 1) * 4 + 2][(s - 1) * 4 + 0]);
                        Sprop[i][j][k][t - 1][s - 1].c4.c1.re =
                            creal(Sf[(t - 1) * 4 + 3][(s - 1) * 4 + 0]);

                        Sprop[i][j][k][t - 1][s - 1].c1.c2.re =
                            creal(Sf[(t - 1) * 4 + 0][(s - 1) * 4 + 1]);
                        Sprop[i][j][k][t - 1][s - 1].c2.c2.re =
                            creal(Sf[(t - 1) * 4 + 1][(s - 1) * 4 + 1]);
                        Sprop[i][j][k][t - 1][s - 1].c3.c2.re =
                            creal(Sf[(t - 1) * 4 + 2][(s - 1) * 4 + 1]);
                        Sprop[i][j][k][t - 1][s - 1].c4.c2.re =
                            creal(Sf[(t - 1) * 4 + 3][(s - 1) * 4 + 1]);

                        Sprop[i][j][k][t - 1][s - 1].c1.c3.re =
                            creal(Sf[(t - 1) * 4 + 0][(s - 1) * 4 + 2]);
                        Sprop[i][j][k][t - 1][s - 1].c2.c3.re =
                            creal(Sf[(t - 1) * 4 + 1][(s - 1) * 4 + 2]);
                        Sprop[i][j][k][t - 1][s - 1].c3.c3.re =
                            creal(Sf[(t - 1) * 4 + 2][(s - 1) * 4 + 2]);
                        Sprop[i][j][k][t - 1][s - 1].c4.c3.re =
                            creal(Sf[(t - 1) * 4 + 3][(s - 1) * 4 + 2]);

                        Sprop[i][j][k][t - 1][s - 1].c1.c4.re =
                            creal(Sf[(t - 1) * 4 + 0][(s - 1) * 4 + 3]);
                        Sprop[i][j][k][t - 1][s - 1].c2.c4.re =
                            creal(Sf[(t - 1) * 4 + 1][(s - 1) * 4 + 3]);
                        Sprop[i][j][k][t - 1][s - 1].c3.c4.re =
                            creal(Sf[(t - 1) * 4 + 2][(s - 1) * 4 + 3]);
                        Sprop[i][j][k][t - 1][s - 1].c4.c4.re =
                            creal(Sf[(t - 1) * 4 + 3][(s - 1) * 4 + 3]);

                        Sprop[i][j][k][t - 1][s - 1].c1.c1.im =
                            cimag(Sf[(t - 1) * 4 + 0][(s - 1) * 4 + 0]);
                        Sprop[i][j][k][t - 1][s - 1].c2.c1.im =
                            cimag(Sf[(t - 1) * 4 + 1][(s - 1) * 4 + 0]);
                        Sprop[i][j][k][t - 1][s - 1].c3.c1.im =
                            cimag(Sf[(t - 1) * 4 + 2][(s - 1) * 4 + 0]);
                        Sprop[i][j][k][t - 1][s - 1].c4.c1.im =
                            cimag(Sf[(t - 1) * 4 + 3][(s - 1) * 4 + 0]);

                        Sprop[i][j][k][t - 1][s - 1].c1.c2.im =
                            cimag(Sf[(t - 1) * 4 + 0][(s - 1) * 4 + 1]);
                        Sprop[i][j][k][t - 1][s - 1].c2.c2.im =
                            cimag(Sf[(t - 1) * 4 + 1][(s - 1) * 4 + 1]);
                        Sprop[i][j][k][t - 1][s - 1].c3.c2.im =
                            cimag(Sf[(t - 1) * 4 + 2][(s - 1) * 4 + 1]);
                        Sprop[i][j][k][t - 1][s - 1].c4.c2.im =
                            cimag(Sf[(t - 1) * 4 + 3][(s - 1) * 4 + 1]);

                        Sprop[i][j][k][t - 1][s - 1].c1.c3.im =
                            cimag(Sf[(t - 1) * 4 + 0][(s - 1) * 4 + 2]);
                        Sprop[i][j][k][t - 1][s - 1].c2.c3.im =
                            cimag(Sf[(t - 1) * 4 + 1][(s - 1) * 4 + 2]);
                        Sprop[i][j][k][t - 1][s - 1].c3.c3.im =
                            cimag(Sf[(t - 1) * 4 + 2][(s - 1) * 4 + 2]);
                        Sprop[i][j][k][t - 1][s - 1].c4.c3.im =
                            cimag(Sf[(t - 1) * 4 + 3][(s - 1) * 4 + 2]);

                        Sprop[i][j][k][t - 1][s - 1].c1.c4.im =
                            cimag(Sf[(t - 1) * 4 + 0][(s - 1) * 4 + 3]);
                        Sprop[i][j][k][t - 1][s - 1].c2.c4.im =
                            cimag(Sf[(t - 1) * 4 + 1][(s - 1) * 4 + 3]);
                        Sprop[i][j][k][t - 1][s - 1].c3.c4.im =
                            cimag(Sf[(t - 1) * 4 + 2][(s - 1) * 4 + 3]);
                        Sprop[i][j][k][t - 1][s - 1].c4.c4.im =
                            cimag(Sf[(t - 1) * 4 + 3][(s - 1) * 4 + 3]);
                    }
                }
            }
        }
    }
    free(S);
    free(Dt);
    _free2(Dop);
    return Sprop;
}

void ChiSf_num(qdata dat, int i, int j, int k, int mom, _gamma_ (*Prop)[dat.U][2]) {

    int i1, j1, t, s;
    int N = 4 * dat.U;

    if (chisf_cache_fetch(dat, i, j, k, mom, Prop)) {
        return;
    }

    _vector_ pp, ph, pt;
    double alpha, ph2, tau_;

    double complex Pp[4][4] = {
        {0.5, 0, 0.5, 0}, {0, 0.5, 0, 0.5}, {0.5, 0, 0.5, 0}, {0, 0.5, 0, 0.5}};
    double complex Pm[4][4] = {
        {0.5, 0, -0.5, 0}, {0, 0.5, 0, -0.5}, {-0.5, 0, 0.5, 0}, {0, -0.5, 0, 0.5}};
    double complex **Dop = _calloc2(N, N), *Dt = malloc(N * N * sizeof(double complex));
    double complex *S = calloc(N * N, sizeof(double complex)), Sf[N][N], Sfdagger[N][N];

    _gamma_(*Stempd)[dat.U];
    allocateG2(dat, &Stempd);

    if (mom == 1) {
        pp.x = (2 * Pi * i + dat.theta.x) / dat.L;
        pp.y = (2 * Pi * j + dat.theta.y) / dat.L;
        pp.z = (2 * Pi * k + dat.theta.z) / dat.L;
    } else if (mom == -1) {
        pp.x = (-2 * Pi * i + dat.theta.x) / dat.L;
        pp.y = (-2 * Pi * j + dat.theta.y) / dat.L;
        pp.z = (-2 * Pi * k + dat.theta.z) / dat.L;
    } else {
        printf("choose pm1 for momentum sign\n");
        exit(-1);
    }
    ph.x = 2 * sin(pp.x / 2.0);
    ph.y = 2 * sin(pp.y / 2.0);
    ph.z = 2 * sin(pp.z / 2.0);
    pt.x = sin(pp.x);
    pt.y = sin(pp.y);
    pt.z = sin(pp.z);
    ph2 = ph.x * ph.x + ph.y * ph.y + ph.z * ph.z;
    alpha = 1.0 + dat.m + 0.5 * ph2;
    tau_ = dat.m + dat.zf + dat.ds * 0.5 * ph2;

    double complex A[4][4] = {{alpha, 0, pt.z, pt.x - I * pt.y},
                              {0, alpha, pt.x + I * pt.y, -pt.z},
                              {-pt.z, -pt.x + I * pt.y, alpha, 0},
                              {-pt.x - I * pt.y, pt.z, 0, alpha}};

    double complex E[4][4] = {
        {tau_ - I * 0.5, 0, dat.ds * pt.z + I * 0.5, dat.ds * (pt.x - I * pt.y)},
        {0, tau_ - I * 0.5, dat.ds * (pt.x + I * pt.y), -dat.ds * pt.z + I * 0.5},
        {-dat.ds * pt.z - I * 0.5, dat.ds * (-pt.x + I * pt.y), tau_ + I * 0.5, 0},
        {dat.ds * (-pt.x - I * pt.y), dat.ds * pt.z - I * 0.5, 0, tau_ + I * 0.5}};

    double complex D[4][4] = {
        {tau_ - I * 0.5, 0, dat.ds * pt.z - I * 0.5, dat.ds * (pt.x - I * pt.y)},
        {0, tau_ - I * 0.5, dat.ds * (pt.x + I * pt.y), -dat.ds * pt.z - I * 0.5},
        {-dat.ds * pt.z + I * 0.5, dat.ds * (-pt.x + I * pt.y), tau_ + I * 0.5, 0},
        {dat.ds * (-pt.x - I * pt.y), dat.ds * pt.z + I * 0.5, 0, tau_ + I * 0.5}};

    for (t = 0; t < dat.U; t++) {
        for (i1 = 0; i1 < 4; i1++) {
            for (j1 = 0; j1 < 4; j1++) {

                if (t == 0) {

                    Dop[i1][j1] = E[i1][j1];
                }

                if (t == dat.L) {

                    Dop[4 * dat.L + i1][4 * dat.L + j1] = D[i1][j1];
                }

                if (t > 0 && t < dat.L) {

                    Dop[4 * t + i1][4 * t + j1] = A[i1][j1];
                }

                if (t < dat.L) {

                    Dop[4 * (t + 1) + i1][4 * t + j1] = -Pp[i1][j1];
                    Dop[4 * t + i1][4 * (t + 1) + j1] = -Pm[i1][j1];
                }
            }
        }
    }

    for (i1 = 0; i1 < N; i1++) {
        for (j1 = 0; j1 < N; j1++) {

            Dt[i1 * N + j1] = Dop[i1][j1];
        }
    }

    MatrixComplexInverse(S, Dt, N);

    for (i1 = 0; i1 < N; i1++) {
        for (j1 = 0; j1 < N; j1++) {

            Sf[i1][j1] = S[i1 * N + j1];
            Sfdagger[j1][i1] = conj(S[i1 * N + j1]);
        }
    }

    for (t = 0; t < dat.U; t++) {
        for (s = 0; s < dat.U; s++) {

            Prop[t][s][0].c1.c1.re = creal(Sf[t * 4 + 0][s * 4 + 0]);
            Prop[t][s][0].c2.c1.re = creal(Sf[t * 4 + 1][s * 4 + 0]);
            Prop[t][s][0].c3.c1.re = creal(Sf[t * 4 + 2][s * 4 + 0]);
            Prop[t][s][0].c4.c1.re = creal(Sf[t * 4 + 3][s * 4 + 0]);

            Prop[t][s][0].c1.c2.re = creal(Sf[t * 4 + 0][s * 4 + 1]);
            Prop[t][s][0].c2.c2.re = creal(Sf[t * 4 + 1][s * 4 + 1]);
            Prop[t][s][0].c3.c2.re = creal(Sf[t * 4 + 2][s * 4 + 1]);
            Prop[t][s][0].c4.c2.re = creal(Sf[t * 4 + 3][s * 4 + 1]);

            Prop[t][s][0].c1.c3.re = creal(Sf[t * 4 + 0][s * 4 + 2]);
            Prop[t][s][0].c2.c3.re = creal(Sf[t * 4 + 1][s * 4 + 2]);
            Prop[t][s][0].c3.c3.re = creal(Sf[t * 4 + 2][s * 4 + 2]);
            Prop[t][s][0].c4.c3.re = creal(Sf[t * 4 + 3][s * 4 + 2]);

            Prop[t][s][0].c1.c4.re = creal(Sf[t * 4 + 0][s * 4 + 3]);
            Prop[t][s][0].c2.c4.re = creal(Sf[t * 4 + 1][s * 4 + 3]);
            Prop[t][s][0].c3.c4.re = creal(Sf[t * 4 + 2][s * 4 + 3]);
            Prop[t][s][0].c4.c4.re = creal(Sf[t * 4 + 3][s * 4 + 3]);

            Prop[t][s][0].c1.c1.im = cimag(Sf[t * 4 + 0][s * 4 + 0]);
            Prop[t][s][0].c2.c1.im = cimag(Sf[t * 4 + 1][s * 4 + 0]);
            Prop[t][s][0].c3.c1.im = cimag(Sf[t * 4 + 2][s * 4 + 0]);
            Prop[t][s][0].c4.c1.im = cimag(Sf[t * 4 + 3][s * 4 + 0]);

            Prop[t][s][0].c1.c2.im = cimag(Sf[t * 4 + 0][s * 4 + 1]);
            Prop[t][s][0].c2.c2.im = cimag(Sf[t * 4 + 1][s * 4 + 1]);
            Prop[t][s][0].c3.c2.im = cimag(Sf[t * 4 + 2][s * 4 + 1]);
            Prop[t][s][0].c4.c2.im = cimag(Sf[t * 4 + 3][s * 4 + 1]);

            Prop[t][s][0].c1.c3.im = cimag(Sf[t * 4 + 0][s * 4 + 2]);
            Prop[t][s][0].c2.c3.im = cimag(Sf[t * 4 + 1][s * 4 + 2]);
            Prop[t][s][0].c3.c3.im = cimag(Sf[t * 4 + 2][s * 4 + 2]);
            Prop[t][s][0].c4.c3.im = cimag(Sf[t * 4 + 3][s * 4 + 2]);

            Prop[t][s][0].c1.c4.im = cimag(Sf[t * 4 + 0][s * 4 + 3]);
            Prop[t][s][0].c2.c4.im = cimag(Sf[t * 4 + 1][s * 4 + 3]);
            Prop[t][s][0].c3.c4.im = cimag(Sf[t * 4 + 2][s * 4 + 3]);
            Prop[t][s][0].c4.c4.im = cimag(Sf[t * 4 + 3][s * 4 + 3]);

            Stempd[t][s].c1.c1.re = creal(Sfdagger[t * 4 + 0][s * 4 + 0]);
            Stempd[t][s].c2.c1.re = creal(Sfdagger[t * 4 + 1][s * 4 + 0]);
            Stempd[t][s].c3.c1.re = creal(Sfdagger[t * 4 + 2][s * 4 + 0]);
            Stempd[t][s].c4.c1.re = creal(Sfdagger[t * 4 + 3][s * 4 + 0]);

            Stempd[t][s].c1.c2.re = creal(Sfdagger[t * 4 + 0][s * 4 + 1]);
            Stempd[t][s].c2.c2.re = creal(Sfdagger[t * 4 + 1][s * 4 + 1]);
            Stempd[t][s].c3.c2.re = creal(Sfdagger[t * 4 + 2][s * 4 + 1]);
            Stempd[t][s].c4.c2.re = creal(Sfdagger[t * 4 + 3][s * 4 + 1]);

            Stempd[t][s].c1.c3.re = creal(Sfdagger[t * 4 + 0][s * 4 + 2]);
            Stempd[t][s].c2.c3.re = creal(Sfdagger[t * 4 + 1][s * 4 + 2]);
            Stempd[t][s].c3.c3.re = creal(Sfdagger[t * 4 + 2][s * 4 + 2]);
            Stempd[t][s].c4.c3.re = creal(Sfdagger[t * 4 + 3][s * 4 + 2]);

            Stempd[t][s].c1.c4.re = creal(Sfdagger[t * 4 + 0][s * 4 + 3]);
            Stempd[t][s].c2.c4.re = creal(Sfdagger[t * 4 + 1][s * 4 + 3]);
            Stempd[t][s].c3.c4.re = creal(Sfdagger[t * 4 + 2][s * 4 + 3]);
            Stempd[t][s].c4.c4.re = creal(Sfdagger[t * 4 + 3][s * 4 + 3]);

            Stempd[t][s].c1.c1.im = cimag(Sfdagger[t * 4 + 0][s * 4 + 0]);
            Stempd[t][s].c2.c1.im = cimag(Sfdagger[t * 4 + 1][s * 4 + 0]);
            Stempd[t][s].c3.c1.im = cimag(Sfdagger[t * 4 + 2][s * 4 + 0]);
            Stempd[t][s].c4.c1.im = cimag(Sfdagger[t * 4 + 3][s * 4 + 0]);

            Stempd[t][s].c1.c2.im = cimag(Sfdagger[t * 4 + 0][s * 4 + 1]);
            Stempd[t][s].c2.c2.im = cimag(Sfdagger[t * 4 + 1][s * 4 + 1]);
            Stempd[t][s].c3.c2.im = cimag(Sfdagger[t * 4 + 2][s * 4 + 1]);
            Stempd[t][s].c4.c2.im = cimag(Sfdagger[t * 4 + 3][s * 4 + 1]);

            Stempd[t][s].c1.c3.im = cimag(Sfdagger[t * 4 + 0][s * 4 + 2]);
            Stempd[t][s].c2.c3.im = cimag(Sfdagger[t * 4 + 1][s * 4 + 2]);
            Stempd[t][s].c3.c3.im = cimag(Sfdagger[t * 4 + 2][s * 4 + 2]);
            Stempd[t][s].c4.c3.im = cimag(Sfdagger[t * 4 + 3][s * 4 + 2]);

            Stempd[t][s].c1.c4.im = cimag(Sfdagger[t * 4 + 0][s * 4 + 3]);
            Stempd[t][s].c2.c4.im = cimag(Sfdagger[t * 4 + 1][s * 4 + 3]);
            Stempd[t][s].c3.c4.im = cimag(Sfdagger[t * 4 + 2][s * 4 + 3]);
            Stempd[t][s].c4.c4.im = cimag(Sfdagger[t * 4 + 3][s * 4 + 3]);

            Prop[t][s][1] = gamma_product3(gamma5(), Stempd[t][s], gamma5());
        }
    }
    chisf_cache_store(dat, i, j, k, mom, Prop);
    _free2(Dop);
    free(Dt);
    free(S);
    free(Stempd);
    return;
}

#endif
