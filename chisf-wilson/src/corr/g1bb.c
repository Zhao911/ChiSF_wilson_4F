#include "wilson_internal.h"
#include <stdio.h>
#include <string.h>

static _gamma_ *boundary_workspace(size_t count) {
    _gamma_ *workspace = malloc(count * sizeof(*workspace));
    if (!workspace) {
        fprintf(stderr, "Wilson boundary contraction: workspace allocation failed\n");
        abort();
    }
    return workspace;
}
#define G1BB_C

#include <stdlib.h>
#include <math.h>
#include <dinvert.h>
#include <alloc.h>
#include <qutils.h>
#include <spinflavour.h>
#include <vutils.h>
#include <g1bb.h>

_vector_ zero = {.x = 0, .y = 0, .z = 0};

_complex_ g12_tree(qdata dat) {

    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    _complex_ z = {.re = 0, .im = 0};
    z = Cscalar_product(gamma_trace(gamma_product4(Q5(dat.f1, dat.f2), prop_0[1][dat.T][dat.f2],
                                                   Q5p(dat.f2, dat.f1), prop_0[dat.T][1][dat.f1])),
                        0.5 * Nc);
    free(prop_0);
    return z;
}

_complex_ g12_1ab(qdata dat, int p, int my_rank) {

    int i, i1, j, k;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _vector_ q;
    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);

    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        q.x = (2 * Pi * i1) / dat.L;
        q.y = (2 * Pi * j) / dat.L;
        q.z = (2 * Pi * k) / dat.L;
        z = Csum2(z, Cscalar_product(
                         gamma_trace(gamma_product4(Q5(dat.f1, dat.f2), prop_0[1][dat.T][dat.f2],
                                                    Q5p(dat.f2, dat.f1), prop_0[dat.T][1][dat.f1])),
                         2.0 * 0.5 * Nc * (-1.0 / (2.0 * dat.L * dat.L * dat.L)) * C2r *
                             Dp(q, dat, 0, 0, 0, 0)));
    }
    free(prop_0);
    return z;
}

_complex_ g12_2(qdata dat, int p) {

    _complex_ z = {.re = 0, .im = 0};
    _vector_ q = {.x = 0, .y = 0, .z = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);

    z = Csum2(z,
              Cscalar_product(
                  gamma_trace(gamma_product4(Q5(dat.f1, dat.f2), prop_0[1][dat.T][dat.f2],
                                             Q5p(dat.f2, dat.f1), prop_0[dat.T][1][dat.f1])),
                  (1.0 * Nc / (2.0 * p * dat.L * dat.L * dat.L)) * C2r * Dp(q, dat, 0, 0, 0, 0)));
    free(prop_0);
    return z;
}

_complex_ g12_3ab(qdata dat, int p, int my_rank) {

    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int i, i1, j, k, s0, t0, u0;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (s0 = 0; s0 < dat.U; s0++) {
            for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
                for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {

                    za = Csum2(za, Cscalar_product(
                                       gamma_trace6(Q5(dat.f1, dat.f2), prop_0[1][dat.T][dat.f2],
                                                    Q5p(dat.f2, dat.f1), prop_0[dat.T][s0][dat.f1],
                                                    Va(theta_l,
                                                       vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                                       q, dat, s0, t0, u0, 0),
                                                    prop[t0][1][dat.f1]),
                                       (-Crd) * (1.0 / (2.0 * dat.L * dat.L * dat.L)) *
                                           (Dp(q, dat, 0, u0, 0, 0))));

                    zb = Csum2(zb, Cscalar_product(
                                       gamma_trace6(Q5(dat.f1, dat.f2), prop[1][s0][dat.f2],
                                                    Va(vector_sd(q, theta_l, 1),
                                                       dsv_product(theta_l, -1.0),
                                                       dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                                    prop_0[t0][dat.T][dat.f2], Q5p(dat.f2, dat.f1),
                                                    prop_0[dat.T][1][dat.f1]),
                                       (-Crd) * ((-1.0) / (2.0 * dat.L * dat.L * dat.L)) *
                                           (Dp(q, dat, u0, 0, 0, 0))));
                }
            }
        }
    }
    free(prop_0);
    free(prop);
    return Csum2(za, zb);
}

_complex_ g12_4ab(qdata dat, int p) {

    int s0, t0, u0;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    _vector_ q = {.x = 0, .y = 0, .z = 0};
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (s0 = 0; s0 < dat.U; s0++) {

        for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
            for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
                za = Csum2(
                    za, Cscalar_product(
                            gamma_trace4(
                                Q5(dat.f1, dat.f2), prop_0[1][s0][dat.f2],
                                Va(theta_l, dsv_product(theta_l, -1.0), zero, dat, s0, t0, u0, 0),
                                Sf_Q5p_Sfp(dat, t0, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1)),
                            (-Crd) * ((1.0) / (2.0 * p * dat.L * dat.L * dat.L)) *
                                (Dp(q, dat, u0, 0, 0, 0))));

                zb = Csum2(
                    zb, Cscalar_product(
                            gamma_trace4(
                                Q5(dat.f1, dat.f2),
                                Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop_0, s0, dat.f2, dat.f1),
                                Va(theta_l, dsv_product(theta_l, -1.0), zero, dat, s0, t0, u0, 0),
                                prop_0[t0][1][dat.f1]),
                            (-Crd) * ((-1.0) / (2.0 * p * dat.L * dat.L * dat.L)) *
                                (Dp(q, dat, 0, u0, 0, 0))));
            }
        }
    }
    free(prop_0);
    return Csum2(za, zb);
}

_complex_ g12_5ab(qdata dat, int p, int my_rank) {
    const unsigned long long total = (unsigned long long)dat.L * dat.L * dat.L;
    const int start = xsf_work_start(total, p, my_rank);
    const int end = xsf_work_end(total, p, my_rank);
    const size_t count = (size_t)dat.L * 4 * dat.U;
    const _vector_ theta = dsv_product(dat.theta, 1.0 / dat.L);
    const _gamma_ Q = Q5(dat.f1, dat.f2);
    _complex_ z = {0, 0};
    if (start == end)
        return z;
    _gamma_(*prop_0)[dat.U][2], (*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    _gamma_ *outer = boundary_workspace(3 * (size_t)dat.U);
    _gamma_ *ba = outer, *bb = ba + dat.U, *cb = bb + dat.U;
    for (int s = 0; s < dat.U; ++s) {
        ba[s] = gamma_product(Q, Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop_0, s, dat.f2, dat.f1));
        bb[s] = gamma_product(Q, prop_0[1][s][dat.f2]);
        cb[s] = Sf_Q5p_Sfp(dat, s, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1);
    }
    _gamma_ *work = boundary_workspace(4 * count);
    _gamma_ *ea = work, *eb = ea + count, *ra = eb + count, *rb = ra + count;
    for (int i = start; i < end; ++i) {
        const int n1 = i % dat.L, n2 = (i / dat.L) % dat.L, n3 = i / (dat.L * dat.L);
        const _vector_ q = {2.0 * Pi * n1 / dat.L, 2.0 * Pi * n2 / dat.L, 2.0 * Pi * n3 / dat.L};
        const _vector_ qp = vector_sd(q, theta, 1);
        const _vector_ minus_q = dsv_product(q, -1.0);
        ChiSf_num(dat, n1, n2, n3, 1, prop);
        memset(work, 0, 4 * count * sizeof(*work));

        for (int s = 0; s < dat.U; ++s) {
            for (int t = ext_q(s, dat).xi; t <= ext_q(s, dat).xf; ++t) {
                for (int u = ext_g(s, dat).xi; u <= ext_g(s, dat).xf; ++u) {
                    for (int mu = 0; mu < 4; ++mu) {
                        const size_t base = ((size_t)u * 4 + mu) * dat.U;
                        const _gamma_ vp = Va(theta, dsv_product(qp, -1.0), q, dat, s, t, u, mu);
                        const _gamma_ vm =
                            Va(qp, dsv_product(theta, -1.0), minus_q, dat, s, t, u, mu);
                        const _gamma_ chain_a = gamma_product(ba[s], vp);
                        const _gamma_ chain_b = gamma_product(bb[s], vp);
                        for (int j = 0; j < dat.U; ++j) {
                            ea[base + j] =
                                gamma_sum(ea[base + j], gamma_product(chain_a, prop[t][j][dat.f1]));
                            eb[base + j] =
                                gamma_sum(eb[base + j], gamma_product(chain_b, prop[t][j][dat.f2]));
                        }
                        ra[base + s] =
                            gamma_sum(ra[base + s], gamma_product(vm, prop_0[t][1][dat.f1]));
                        rb[base + s] = gamma_sum(rb[base + s], gamma_product(vm, cb[t]));
                    }
                }
            }
        }
        for (int u = 0; u < dat.L; ++u) {
            for (int v = 0; v < dat.L; ++v) {
                for (int mu = 0; mu < 4; ++mu) {
                    {
                        const int nu = mu;
                        const double gluon = Dp(q, dat, v, u, nu, mu);
                        if (creal(gluon) == 0.0 && cimag(gluon) == 0.0)
                            continue;
                        _complex_ trace = {0, 0};

                        for (int j = (v > 0 ? v - 1 : 0); j <= v + 1; ++j) {
                            const size_t ia = ((size_t)u * 4 + mu) * dat.U + j;
                            const size_t ib = ((size_t)v * 4 + nu) * dat.U + j;
                            trace = Csum2(trace, Csum2(gamma_trace2(ea[ia], ra[ib]),
                                                       gamma_trace2(eb[ia], rb[ib])));
                        }
                        z = Csum2(z, Cscalar_product(trace, gluon));
                    }
                }
            }
        }
    }
    free(work);
    free(outer);
    free(prop_0);
    free(prop);
    return Cscalar_product(z, -0.5 * Crd / (dat.L * dat.L * dat.L));
}

_complex_ g12_6ab(qdata dat, int p, int my_rank) {

    int i, i1, j, k, s0, t0, u0, mu;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ q;
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (s0 = 0; s0 < dat.U; s0++) {
            for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
                for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
                    for (mu = 0; mu < 4; mu++) {

                        za = Csum2(za, Cscalar_product(
                                           gamma_trace4(Q5(dat.f1, dat.f2),
                                                        Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop_0,
                                                                   s0, dat.f2, dat.f1),
                                                        Vab(theta_l, dsv_product(theta_l, -1.0), q,
                                                            dsv_product(q, -1.0), dat, s0, t0, u0,
                                                            u0, mu, mu),
                                                        prop_0[t0][1][dat.f1]),
                                           1.0 / (2 * dat.L * dat.L * dat.L) * Crd *
                                               Dp(q, dat, u0, u0, mu, mu)));

                        zb = Csum2(zb, Cscalar_product(
                                           gamma_trace4(Q5(dat.f1, dat.f2), prop_0[1][s0][dat.f2],
                                                        Vab(theta_l, dsv_product(theta_l, -1.0), q,
                                                            dsv_product(q, -1.0), dat, s0, t0, u0,
                                                            u0, mu, mu),
                                                        Sf_Q5p_Sfp(dat, t0, prop_0, dat.T, prop_0,
                                                                   1, dat.f2, dat.f1)),
                                           1.0 / (2 * dat.L * dat.L * dat.L) * Crd *
                                               Dp(q, dat, u0, u0, mu, mu)));
                    }
                }
            }
        }
    }
    free(prop_0);
    return Csum2(za, zb);
}

_complex_ g12_7(qdata dat, int p) {
    const size_t count = (size_t)dat.L * 4;
    const _vector_ theta = dsv_product(dat.theta, 1.0 / dat.L);
    const _gamma_ Q = Q5(dat.f1, dat.f2), Qp = Q5p(dat.f2, dat.f1);
    _complex_ z = {0, 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    _gamma_ *work = boundary_workspace(2 * count);
    _gamma_ *left = work, *right = left + count;
    memset(work, 0, 2 * count * sizeof(*work));

    for (int s = 0; s < dat.U; ++s) {
        for (int t = ext_q(s, dat).xi; t <= ext_q(s, dat).xf; ++t) {
            for (int u = ext_g(s, dat).xi; u <= ext_g(s, dat).xf; ++u) {
                for (int mu = 0; mu < 4; ++mu) {
                    const size_t idx = (size_t)u * 4 + mu;
                    const _gamma_ vertex =
                        Va(theta, dsv_product(theta, -1.0), zero, dat, s, t, u, mu);
                    left[idx] = gamma_sum(left[idx], gamma_product3(prop_0[1][s][dat.f2], vertex,
                                                                    prop_0[t][dat.T][dat.f2]));
                    right[idx] =
                        gamma_sum(right[idx], gamma_product3(prop_0[dat.T][s][dat.f1], vertex,
                                                             prop_0[t][1][dat.f1]));
                }
            }
        }
    }
    for (size_t idx = 0; idx < count; ++idx)
        left[idx] = gamma_product3(Q, left[idx], Qp);
    for (int u = 0; u < dat.L; ++u) {
        for (int v = 0; v < dat.L; ++v) {
            for (int mu = 0; mu < 4; ++mu) {
                {
                    const int nu = mu;
                    const double gluon = Dp(zero, dat, v, u, nu, mu);
                    if (creal(gluon) == 0.0 && cimag(gluon) == 0.0)
                        continue;
                    z = Csum2(z, Cscalar_product(gamma_trace2(left[u * 4 + mu], right[v * 4 + nu]),
                                                 gluon));
                }
            }
        }
    }
    free(work);
    free(prop_0);

    return Cscalar_product(z, -0.5 * Crd / (p * dat.L * dat.L * dat.L));
}

_complex_ g12_8ab(qdata dat, int p, int my_rank) {

    int i, i1, j, k;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ z = {.re = 0, .im = 0};
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        z = Csum2(z, Cscalar_product(
                         gamma_trace2(Q5(dat.f1, dat.f2),
                                      Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1)),
                         -2.0 * 0.5 * Nc / (2.0 * dat.L * dat.L * dat.L) * C2r *
                             Dp(q, dat, dat.T, dat.T, 0, 0)));
    }
    free(prop_0);
    return z;
}

_complex_ g12_9(qdata dat, int p) {
    _complex_ z = {.re = 0, .im = 0};
    _vector_ q = {.x = 0, .y = 0, .z = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);

    z = Cscalar_product(gamma_trace2(Q5(dat.f1, dat.f2),
                                     Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1)),
                        (1.0 * 0.5 * Nc) / (p * dat.L * dat.L * dat.L) * C2r *
                            Dp(q, dat, dat.T, dat.T, 0, 0));

    free(prop_0);
    return z;
}

_complex_ g12_10ab(qdata dat, int p, int my_rank) {

    _vector_ q;
    int i, i1, j, k, s0, t0, u0;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (s0 = 0; s0 < dat.U; s0++) {
            for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
                for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {

                    za = Csum2(za,
                               Cscalar_product(
                                   gamma_trace4(
                                       Q5(dat.f1, dat.f2),
                                       Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop, s0, dat.f2, dat.f1),
                                       Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                          dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                       prop_0[t0][1][dat.f1]),
                                   (-Crd) * (1.0 / (2.0 * dat.L * dat.L * dat.L)) *
                                       Dp(q, dat, u0, dat.T, 0, 0)));

                    zb = Csum2(zb,
                               Cscalar_product(
                                   gamma_trace4(
                                       Q5(dat.f1, dat.f2), prop_0[1][s0][dat.f2],
                                       Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1), q,
                                          dat, s0, t0, u0, 0),
                                       Sf_Q5p_Sfp(dat, t0, prop, dat.T, prop_0, 1, dat.f2, dat.f1)),
                                   (-Crd) * ((-1.0) / (2.0 * dat.L * dat.L * dat.L)) *
                                       Dp(q, dat, dat.T, u0, 0, 0)));
                }
            }
        }
    }
    free(prop_0);
    free(prop);
    return Csum2(za, zb);
}
_complex_ g12_11ab(qdata dat, int p) {

    int s0, t0, u0;
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    _vector_ q = {.x = 0, .y = 0, .z = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (s0 = 0; s0 < dat.U; s0++) {
        for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
            for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {

                za = Csum2(
                    za, Cscalar_product(
                            gamma_trace4(
                                Q5(dat.f1, dat.f2), prop_0[1][s0][dat.f2],
                                Va(theta_l, dsv_product(theta_l, -1.0), zero, dat, s0, t0, u0, 0),
                                Sf_Q5p_Sfp(dat, t0, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1)),
                            (-Crd) * ((1.0) / (2.0 * p * dat.L * dat.L * dat.L)) *
                                Dp(q, dat, dat.T, u0, 0, 0)));

                zb = Csum2(
                    zb, Cscalar_product(
                            gamma_trace4(
                                Q5(dat.f1, dat.f2),
                                Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop_0, s0, dat.f2, dat.f1),
                                Va(theta_l, dsv_product(theta_l, -1.0), zero, dat, s0, t0, u0, 0),
                                prop_0[t0][1][dat.f1]),
                            (-Crd) * ((-1.0) / (2.0 * p * dat.L * dat.L * dat.L)) *
                                Dp(q, dat, u0, dat.T, 0, 0)));
            }
        }
    }
    free(prop_0);
    return Csum2(za, zb);
}

_complex_ g12_12ab(qdata dat, int p, int my_rank) {

    int i, i1, j, k;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        ChiSf_num(dat, i1, j, k, 1, prop);

        za = Csum2(za,
                   Cscalar_product(
                       gamma_trace2(Q5(dat.f1, dat.f2),
                                    Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop, 1, dat.f2, dat.f1)),
                       (-1.0 / (2.0 * dat.L * dat.L * dat.L)) * Crd * Dp(q, dat, 0, dat.T, 0, 0)));

        zb = Csum2(zb,
                   Cscalar_product(
                       gamma_trace2(Q5(dat.f1, dat.f2),
                                    Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop, 1, dat.f2, dat.f1)),
                       (-1.0 / (2.0 * dat.L * dat.L * dat.L)) * Crd * Dp(q, dat, dat.T, 0, 0, 0)));
    }
    free(prop_0);
    free(prop);
    return Csum2(za, zb);
}

_complex_ g12_13ab(qdata dat, int p) {

    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    _vector_ q = {.x = 0, .y = 0, .z = 0};
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    za =
        Cscalar_product(gamma_trace2(Q5(dat.f1, dat.f2),
                                     Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1)),
                        1.0 / (2.0 * p * dat.L * dat.L * dat.L) * Crd * Dp(q, dat, 0, dat.T, 0, 0));
    zb =
        Cscalar_product(gamma_trace2(Q5(dat.f1, dat.f2),
                                     Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1)),
                        1.0 / (2.0 * p * dat.L * dat.L * dat.L) * Crd * Dp(q, dat, dat.T, 0, 0, 0));

    free(prop_0);
    return Csum2(za, zb);
}

_complex_ g12_zf(qdata dat) {

    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    z = Cscalar_product(
        Csum4(gamma_trace3(Q5(dat.f1, dat.f2),
                           Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop_0, 0, dat.f2, dat.f1),
                           prop_0[0][1][dat.f1]),
              gamma_trace3(Q5(dat.f1, dat.f2),
                           Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop_0, dat.L, dat.f2, dat.f1),
                           prop_0[dat.L][1][dat.f1]),
              gamma_trace3(Q5(dat.f1, dat.f2), prop_0[1][0][dat.f2],
                           Sf_Q5p_Sfp(dat, 0, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1)),
              gamma_trace3(Q5(dat.f1, dat.f2), prop_0[1][dat.L][dat.f2],
                           Sf_Q5p_Sfp(dat, dat.L, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1))),
        -0.5 * Nc);
    free(prop_0);
    return z;
}

_complex_ g12_ds(qdata dat) {

    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    z = Cscalar_product(
        Csum4(gamma_trace4(Q5(dat.f1, dat.f2),
                           Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop_0, 0, dat.f2, dat.f1),
                           ADs(zero, dat), prop_0[0][1][dat.f1]),
              gamma_trace4(Q5(dat.f1, dat.f2),
                           Sf_Q5p_Sfp(dat, 1, prop_0, dat.T, prop_0, dat.L, dat.f2, dat.f1),
                           ADs(zero, dat), prop_0[dat.L][1][dat.f1]),
              gamma_trace4(Q5(dat.f1, dat.f2), prop_0[1][0][dat.f2], ADs(zero, dat),
                           Sf_Q5p_Sfp(dat, 0, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1)),
              gamma_trace4(Q5(dat.f1, dat.f2), prop_0[1][dat.L][dat.f2], ADs(zero, dat),
                           Sf_Q5p_Sfp(dat, dat.L, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1))),
        -0.5 * Nc);

    free(prop_0);
    return z;
}

_complex_ g12_m0(qdata dat) {

    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int s0;
    for (s0 = 0; s0 < dat.U; s0++) {

        z = Csum2(z,
                  Cscalar_product(Csum2(gamma_trace5(Q5(dat.f1, dat.f2), prop_0[1][dat.T][dat.f2],
                                                     Q5p(dat.f2, dat.f1), prop_0[dat.T][s0][dat.f1],
                                                     prop_0[s0][1][dat.f1]),
                                        gamma_trace5(Q5(dat.f1, dat.f2), prop_0[1][s0][dat.f2],
                                                     prop_0[s0][dat.T][dat.f2], Q5p(dat.f2, dat.f1),
                                                     prop_0[dat.T][1][dat.f1])),
                                  -0.5 * Nc));
    }

    free(prop_0);
    return z;
}

_complex_ l12_tree(qdata dat, int w) {

    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    z = Cscalar_product(
        gamma_trace(gamma_product4(Qk(dat.f1, dat.f2, w), prop_0[1][dat.T][dat.f2],
                                   Qkp(dat.f2, dat.f1, w), prop_0[dat.T][1][dat.f1])),
        Nc / 6.0);

    free(prop_0);
    return z;
}

_complex_ l12_1ab(qdata dat, int p, int my_rank) {

    int i, i1, j, k, w;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ z = {.re = 0, .im = 0};
    _complex_ tree[4];
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (w = 1; w < 4; w++) {
        tree[w] = Cscalar_product(
            gamma_trace(gamma_product4(Qk(dat.f1, dat.f2, w), prop_0[1][dat.T][dat.f2],
                                       Qkp(dat.f2, dat.f1, w), prop_0[dat.T][1][dat.f1])),
            Nc / 6.0);
    }

    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (w = 1; w < 4; w++) {
            z = Csum2(z, Cscalar_product(tree[w], 2.0 * (-1.0 / (2.0 * dat.L * dat.L * dat.L)) *
                                                      C2r * Dp(q, dat, 0, 0, 0, 0)));
        }
    }

    free(prop_0);
    return z;
}

_complex_ l12_2(qdata dat, int p) {

    int w;
    _complex_ z = {.re = 0, .im = 0};
    _vector_ q = {.x = 0, .y = 0, .z = 0};
    for (w = 1; w < 4; w++) {
        z = Csum2(z, Cscalar_product(l12_tree(dat, w), 1.0 / (p * dat.L * dat.L * dat.L) * C2r *
                                                           Dp(q, dat, 0, 0, 0, 0)));
    }

    return z;
}

_complex_ l12_3ab(qdata dat, int p, int my_rank) {

    _vector_ q;
    int i, i1, j, k, s0, t0, u0, w;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (s0 = 0; s0 < dat.U; s0++) {
            for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
                for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
                    for (w = 1; w < 4; w++) {
                        za = Csum2(za,
                                   Cscalar_product(
                                       gamma_trace4(Qk(dat.f1, dat.f2, w),
                                                    Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop_0, s0,
                                                               dat.f2, dat.f1, w),
                                                    Va(theta_l,
                                                       vector_sd(dsv_product(q, -1.0), theta_l, -1),
                                                       q, dat, s0, t0, u0, 0),
                                                    prop[t0][1][dat.f1]),
                                       (-Crd) * (1.0 / (6.0 * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, 0, u0, 0, 0)));

                        zb =
                            Csum2(zb, Cscalar_product(
                                          gamma_trace4(Qk(dat.f1, dat.f2, w), prop[1][s0][dat.f2],
                                                       Va(vector_sd(q, theta_l, 1),
                                                          dsv_product(theta_l, -1.0),
                                                          dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                                       Sf_Qkp_Sfp(dat, t0, prop_0, dat.T, prop_0, 1,
                                                                  dat.f2, dat.f1, w)),
                                          (-Crd) * ((-1.0) / (6.0 * dat.L * dat.L * dat.L)) *
                                              Dp(q, dat, u0, 0, 0, 0)));
                    }
                }
            }
        }
    }
    free(prop_0);
    free(prop);
    return Csum2(za, zb);
}

_complex_ l12_4ab(qdata dat, int p) {

    int s0, t0, u0, w;
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    _vector_ q = {.x = 0, .y = 0, .z = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (s0 = 0; s0 < dat.U; s0++) {

        for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
            for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
                for (w = 1; w < 4; w++) {
                    za = Csum2(za, Cscalar_product(
                                       gamma_trace4(Qk(dat.f1, dat.f2, w), prop_0[1][s0][dat.f2],
                                                    Va(theta_l, dsv_product(theta_l, -1.0), zero,
                                                       dat, s0, t0, u0, 0),
                                                    Sf_Qkp_Sfp(dat, t0, prop_0, dat.T, prop_0, 1,
                                                               dat.f2, dat.f1, w)),
                                       (-Crd) * ((1.0) / (6.0 * p * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, u0, 0, 0, 0)));

                    zb = Csum2(
                        zb, Cscalar_product(gamma_trace4(Qk(dat.f1, dat.f2, w),
                                                         Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop_0,
                                                                    s0, dat.f2, dat.f1, w),
                                                         Va(theta_l, dsv_product(theta_l, -1.0),
                                                            zero, dat, s0, t0, u0, 0),
                                                         prop_0[t0][1][dat.f1]),
                                            (-Crd) * ((-1.0) / (6.0 * p * dat.L * dat.L * dat.L)) *
                                                Dp(q, dat, 0, u0, 0, 0)));
                }
            }
        }
    }
    free(prop_0);
    return Csum2(za, zb);
}

_complex_ l12_5ab(qdata dat, int p, int my_rank) {
    const unsigned long long total = (unsigned long long)dat.L * dat.L * dat.L;
    const int start = xsf_work_start(total, p, my_rank), end = xsf_work_end(total, p, my_rank);
    if (start == end)
        return (_complex_){0, 0};
    _gamma_(*s0)[dat.U][2], (*sq)[dat.U][2];
    allocate2GF(dat, &s0);
    allocate2GF(dat, &sq);
    ChiSf_num(dat, 0, 0, 0, 1, s0);
    _gamma_ *workspace = wilson_contraction_workspace((size_t)8 * dat.L * dat.U);
    _gamma_(*left)[2][dat.U] = (void *)wilson_contraction_workspace((size_t)6 * dat.U);
    _gamma_(*right)[2][dat.U] = (void *)wilson_contraction_workspace((size_t)6 * dat.U);
    for (int w = 0; w < 3; ++w)
        for (int s = 0; s < dat.U; ++s) {
            left[w][0][s] =
                gamma_product(Qk(dat.f1, dat.f2, w + 1),
                              Sf_Qkp_Sfp(dat, 1, s0, dat.T, s0, s, dat.f2, dat.f1, w + 1));
            right[w][0][s] = s0[s][1][dat.f1];
            left[w][1][s] = gamma_product(Qk(dat.f1, dat.f2, w + 1), s0[1][s][dat.f2]);
            right[w][1][s] = Sf_Qkp_Sfp(dat, s, s0, dat.T, s0, 1, dat.f2, dat.f1, w + 1);
        }
    _complex_ sum = {0, 0};
    for (int i = start; i < end; ++i) {
        int ix = i % dat.L, iy = (i / dat.L) % dat.L, iz = i / (dat.L * dat.L);
        _vector_ q = {2.0 * Pi * ix / dat.L, 2.0 * Pi * iy / dat.L, 2.0 * Pi * iz / dat.L};
        ChiSf_num(dat, ix, iy, iz, 1, sq);
        for (int w = 0; w < 3; ++w)
            for (int term = 0; term < 2; ++term)
                sum = Csum2(sum, wilson_selfenergy_trace(dat, q, sq, term ? dat.f2 : dat.f1,
                                                         left[w][term], right[w][term], workspace));
    }
    free(right);
    free(left);
    free(workspace);
    free(sq);
    free(s0);
    return Cscalar_product(sum, -Crd / (6.0 * dat.L * dat.L * dat.L));
}

_complex_ l12_6ab(qdata dat, int p, int my_rank) {

    int i, i1, j, k, s0, t0, u0, mu, w;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ q;
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (s0 = 0; s0 < dat.U; s0++) {
            for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
                for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
                    for (mu = 0; mu < 4; mu++) {
                        for (w = 1; w < 4; w++) {
                            za =
                                Csum2(za, Cscalar_product(
                                              gamma_trace4(Qk(dat.f1, dat.f2, w),
                                                           Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop_0,
                                                                      s0, dat.f2, dat.f1, w),
                                                           Vab(theta_l, dsv_product(theta_l, -1.0),
                                                               q, dsv_product(q, -1.0), dat, s0, t0,
                                                               u0, u0, mu, mu),
                                                           prop_0[t0][1][dat.f1]),
                                              1.0 / (6.0 * dat.L * dat.L * dat.L) * Crd *
                                                  Dp(q, dat, u0, u0, mu, mu)));

                            zb = Csum2(
                                zb, Cscalar_product(
                                        gamma_trace4(Qk(dat.f1, dat.f2, w), prop_0[1][s0][dat.f2],
                                                     Vab(theta_l, dsv_product(theta_l, -1.0), q,
                                                         dsv_product(q, -1.0), dat, s0, t0, u0, u0,
                                                         mu, mu),
                                                     Sf_Qkp_Sfp(dat, t0, prop_0, dat.T, prop_0, 1,
                                                                dat.f2, dat.f1, w)),
                                        1.0 / (6.0 * dat.L * dat.L * dat.L) * Crd *
                                            Dp(q, dat, u0, u0, mu, mu)));
                        }
                    }
                }
            }
        }
    }
    free(prop_0);
    return Csum2(za, zb);
}

_complex_ l12_7(qdata dat, int p) {

    _gamma_(*s0)[dat.U][2];
    allocate2GF(dat, &s0);
    ChiSf_num(dat, 0, 0, 0, 1, s0);
    _gamma_ *workspace = wilson_contraction_workspace((size_t)4 * dat.U + 8 * dat.L);
    _gamma_ *left1 = workspace, *right1 = left1 + dat.U;
    _gamma_ *left2 = right1 + dat.U, *right2 = left2 + dat.U;
    _gamma_ *chain1 = right2 + dat.U, *chain2 = chain1 + 4 * dat.L;
    _vector_ q = {0, 0, 0};
    _complex_ sum = {0, 0};
    for (int w = 1; w <= 3; ++w) {
        for (int s = 0; s < dat.U; ++s) {
            left1[s] = gamma_product(Qk(dat.f1, dat.f2, w), s0[1][s][dat.f2]);
            right1[s] = gamma_product(s0[s][dat.T][dat.f2], Qkp(dat.f2, dat.f1, w));
            left2[s] = s0[dat.T][s][dat.f1];
            right2[s] = s0[s][1][dat.f1];
        }
        wilson_vertex_chain(dat, q, 1, left1, right1, chain1);
        wilson_vertex_chain(dat, q, 1, left2, right2, chain2);
        sum = Csum2(sum, wilson_exchange_trace(dat, q, 1, chain1, chain2));
    }
    free(workspace);
    free(s0);
    return Cscalar_product(sum, -Crd / (6.0 * p * dat.L * dat.L * dat.L));
}

_complex_ l12_8ab(qdata dat, int p, int my_rank) {

    int i, i1, j, k, w;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ z = {.re = 0, .im = 0};
    _complex_ tree[4];
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (w = 1; w < 4; w++) {
        tree[w] = Cscalar_product(
            gamma_trace(gamma_product4(Qk(dat.f1, dat.f2, w), prop_0[1][dat.T][dat.f2],
                                       Qkp(dat.f2, dat.f1, w), prop_0[dat.T][1][dat.f1])),
            Nc / 6.0);
    }
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (w = 1; w < 4; w++) {

            z = Csum2(z, Cscalar_product(tree[w], -2.0 / (2.0 * dat.L * dat.L * dat.L) * C2r *
                                                      Dp(q, dat, dat.T, dat.T, 0, 0)));
        }
    }

    free(prop_0);
    return z;
}

_complex_ l12_9(qdata dat, int p) {

    int w;
    _complex_ z = {.re = 0, .im = 0};
    _vector_ q = {.x = 0, .y = 0, .z = 0};
    for (w = 1; w < 4; w++) {
        z = Csum2(z, Cscalar_product(l12_tree(dat, w), 1.0 / (p * dat.L * dat.L * dat.L) * C2r *
                                                           Dp(q, dat, dat.T, dat.T, 0, 0)));
    }

    return z;
}

_complex_ l12_10ab(qdata dat, int p, int my_rank) {

    _vector_ q;
    int i, i1, j, k, s0, t0, u0, w;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        ChiSf_num(dat, i1, j, k, 1, prop);

        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        for (s0 = 0; s0 < dat.U; s0++) {
            for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
                for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
                    for (w = 1; w < 4; w++) {
                        za = Csum2(
                            za,
                            Cscalar_product(
                                gamma_trace4(
                                    Qk(dat.f1, dat.f2, w),
                                    Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop, s0, dat.f2, dat.f1, w),
                                    Va(vector_sd(q, theta_l, 1), dsv_product(theta_l, -1.0),
                                       dsv_product(q, -1.0), dat, s0, t0, u0, 0),
                                    prop_0[t0][1][dat.f1]),
                                (-Crd) * (1.0 / (6.0 * dat.L * dat.L * dat.L)) *
                                    Dp(q, dat, u0, dat.T, 0, 0)));

                        zb = Csum2(
                            zb,
                            Cscalar_product(
                                gamma_trace4(
                                    Qk(dat.f1, dat.f2, w), prop_0[1][s0][dat.f2],
                                    Va(theta_l, vector_sd(dsv_product(q, -1.0), theta_l, -1), q,
                                       dat, s0, t0, u0, 0),
                                    Sf_Qkp_Sfp(dat, t0, prop, dat.T, prop_0, 1, dat.f2, dat.f1, w)),
                                (-Crd) * ((-1.0) / (6.0 * dat.L * dat.L * dat.L)) *
                                    Dp(q, dat, dat.T, u0, 0, 0)));
                    }
                }
            }
        }
    }
    free(prop_0);
    free(prop);
    return Csum2(za, zb);
}

_complex_ l12_11ab(qdata dat, int p) {

    int s0, t0, u0, w;
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ theta_l = dsv_product(dat.theta, 1.0 / dat.L);
    _vector_ q = {.x = 0, .y = 0, .z = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (s0 = 0; s0 < dat.U; s0++) {

        for (t0 = ext_q(s0, dat).xi; t0 <= ext_q(s0, dat).xf; t0++) {
            for (u0 = ext_g(s0, dat).xi; u0 <= ext_g(s0, dat).xf; u0++) {
                for (w = 1; w < 4; w++) {
                    za = Csum2(za, Cscalar_product(
                                       gamma_trace4(Qk(dat.f1, dat.f2, w), prop_0[1][s0][dat.f2],
                                                    Va(theta_l, dsv_product(theta_l, -1.0), zero,
                                                       dat, s0, t0, u0, 0),
                                                    Sf_Qkp_Sfp(dat, t0, prop_0, dat.T, prop_0, 1,
                                                               dat.f2, dat.f1, w)),
                                       (-Crd) * ((1.0) / (6.0 * p * dat.L * dat.L * dat.L)) *
                                           Dp(q, dat, dat.T, u0, 0, 0)));

                    zb = Csum2(
                        zb, Cscalar_product(gamma_trace4(Qk(dat.f1, dat.f2, w),
                                                         Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop_0,
                                                                    s0, dat.f2, dat.f1, w),
                                                         Va(theta_l, dsv_product(theta_l, -1.0),
                                                            zero, dat, s0, t0, u0, 0),
                                                         prop_0[t0][1][dat.f1]),
                                            (-Crd) * ((-1.0) / (6.0 * p * dat.L * dat.L * dat.L)) *
                                                Dp(q, dat, u0, dat.T, 0, 0)));
                }
            }
        }
    }
    free(prop_0);
    return Csum2(za, zb);
}

_complex_ l12_12ab(qdata dat, int p, int my_rank) {

    int i, i1, j, k, w;
    unsigned long long work_total = ((unsigned long long)dat.L * dat.L * dat.L);
    int i_start = xsf_work_start(work_total, p, my_rank);
    int i_end = xsf_work_end(work_total, p, my_rank);
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ q;
    _gamma_(*prop_0)[dat.U][2];
    _gamma_(*prop)[dat.U][2];
    allocate2GF(dat, &prop_0);
    allocate2GF(dat, &prop);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (i = i_start; i < i_end; i++) {

        i1 = i % dat.L;
        j = (int)(i / dat.L) % dat.L;
        k = (int)(i / (dat.L * dat.L)) % dat.L;
        q.x = (2.0 * Pi * i1) / dat.L;
        q.y = (2.0 * Pi * j) / dat.L;
        q.z = (2.0 * Pi * k) / dat.L;

        ChiSf_num(dat, i1, j, k, 1, prop);
        for (w = 1; w < 4; w++) {
            za = Csum2(
                za, Cscalar_product(
                        gamma_trace2(Qk(dat.f1, dat.f2, w),
                                     Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop, 1, dat.f2, dat.f1, w)),
                        (-1.0 / (6.0 * dat.L * dat.L * dat.L)) * Crd * Dp(q, dat, 0, dat.T, 0, 0)));

            zb = Csum2(
                zb, Cscalar_product(
                        gamma_trace2(Qk(dat.f1, dat.f2, w),
                                     Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop, 1, dat.f2, dat.f1, w)),
                        (-1.0 / (6.0 * dat.L * dat.L * dat.L)) * Crd * Dp(q, dat, dat.T, 0, 0, 0)));
        }
    }
    free(prop_0);
    free(prop);
    return Csum2(za, zb);
}

_complex_ l12_13ab(qdata dat, int p) {

    int w;
    _complex_ za = {.re = 0, .im = 0}, zb = {.re = 0, .im = 0};
    _vector_ q = {.x = 0, .y = 0, .z = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (w = 1; w < 4; w++) {
        za = Csum2(
            za, Cscalar_product(
                    gamma_trace2(Qk(dat.f1, dat.f2, w),
                                 Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1, w)),
                    1.0 / (6.0 * p * dat.L * dat.L * dat.L) * Crd * Dp(q, dat, 0, dat.T, 0, 0)));
        zb = Csum2(
            zb, Cscalar_product(
                    gamma_trace2(Qk(dat.f1, dat.f2, w),
                                 Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1, w)),
                    1.0 / (6.0 * p * dat.L * dat.L * dat.L) * Crd * Dp(q, dat, dat.T, 0, 0, 0)));
    }
    free(prop_0);
    return Csum2(za, zb);
}

_complex_ l12_zf(qdata dat) {

    int w;
    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (w = 1; w < 4; w++) {
        z = Csum2(
            z,
            Cscalar_product(
                Csum4(gamma_trace3(Qk(dat.f1, dat.f2, w),
                                   Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop_0, 0, dat.f2, dat.f1, w),
                                   prop_0[0][1][dat.f1]),
                      gamma_trace3(
                          Qk(dat.f1, dat.f2, w),
                          Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop_0, dat.L, dat.f2, dat.f1, w),
                          prop_0[dat.L][1][dat.f1]),
                      gamma_trace3(Qk(dat.f1, dat.f2, w), prop_0[1][0][dat.f2],
                                   Sf_Qkp_Sfp(dat, 0, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1, w)),
                      gamma_trace3(
                          Qk(dat.f1, dat.f2, w), prop_0[1][dat.L][dat.f2],
                          Sf_Qkp_Sfp(dat, dat.L, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1, w))),
                -Nc / 6.0));
    }
    free(prop_0);
    return z;
}

_complex_ l12_ds(qdata dat) {

    int w;
    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    for (w = 1; w < 4; w++) {
        z = Csum2(
            z,
            Cscalar_product(
                Csum4(gamma_trace4(Qk(dat.f1, dat.f2, w),
                                   Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop_0, 0, dat.f2, dat.f1, w),
                                   ADs(zero, dat), prop_0[0][1][dat.f1]),
                      gamma_trace4(
                          Qk(dat.f1, dat.f2, w),
                          Sf_Qkp_Sfp(dat, 1, prop_0, dat.T, prop_0, dat.L, dat.f2, dat.f1, w),
                          ADs(zero, dat), prop_0[dat.L][1][dat.f1]),
                      gamma_trace4(Qk(dat.f1, dat.f2, w), prop_0[1][0][dat.f2], ADs(zero, dat),
                                   Sf_Qkp_Sfp(dat, 0, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1, w)),
                      gamma_trace4(
                          Qk(dat.f1, dat.f2, w), prop_0[1][dat.L][dat.f2], ADs(zero, dat),
                          Sf_Qkp_Sfp(dat, dat.L, prop_0, dat.T, prop_0, 1, dat.f2, dat.f1, w))),
                -Nc / 6.0));
    }
    free(prop_0);
    return z;
}

_complex_ l12_m0(qdata dat) {

    _complex_ z = {.re = 0, .im = 0};
    _gamma_(*prop_0)[dat.U][2];
    allocate2GF(dat, &prop_0);
    ChiSf_num(dat, 0, 0, 0, 1, prop_0);
    int s0, w;

    for (s0 = 0; s0 < dat.U; s0++) {
        for (w = 1; w < 4; w++) {
            z = Csum2(z, Cscalar_product(
                             Csum2(gamma_trace5(Qk(dat.f1, dat.f2, w), prop_0[1][dat.T][dat.f2],
                                                Qkp(dat.f2, dat.f1, w), prop_0[dat.T][s0][dat.f1],
                                                prop_0[s0][1][dat.f1]),
                                   gamma_trace5(Qk(dat.f1, dat.f2, w), prop_0[1][s0][dat.f2],
                                                prop_0[s0][dat.T][dat.f2], Qkp(dat.f2, dat.f1, w),
                                                prop_0[dat.T][1][dat.f1])),
                             -Nc / 6.0));
        }
    }
    free(prop_0);
    return z;
}
